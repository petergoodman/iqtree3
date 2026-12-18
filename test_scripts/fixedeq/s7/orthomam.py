"""S7's data (decision 048): the OrthoMaM v12 set and split of Wheeler et al. 2026 (doi:10.1093/molbev/msag182),
as deposited in github.com/phylowheeler/CLOAK, raw and read-only outside the repository.

  python test_scripts/fixedeq/s7/orthomam.py fetch --git git.exe [--raw DIR]
  python test_scripts/fixedeq/s7/orthomam.py inventory --git git.exe [--raw DIR] [--out DIR]

fetch: downloads Data/orthomam.tar.gz and Data/vertlife_mammal.nwk at the deposit's commit COMMIT into the raw
directory (default ~/iqtree3-data/raw/wheeler2026-cloak/), checks each against the git blob hash and size in
that commit's tree, makes it read-only and records it, with its SHA-256, in fetch.json there. A file already
present is checked, never overwritten.

inventory: reads the archive in place (nothing extracted) and the species tree, and checks them against the
paper's Methods: 6,769 loci across 190 species, 1,000 for training and 5,769 for testing, each locus with a
sequence in each of OrthoMaM's seven groups, the species tree restricted to the 190 species. The seven groups
are taken from the species tree's clades (GROUPS' anchor pairs), not from OrthoMaM's annotation. It writes
results.json, report.md and loci.tsv to a new run directory (default under ~/iqtree3-runs/s7/). It reads
alignment structure only: no amino-acid composition is computed (PLAN.md: the real target is computed only
after the confirmatory plan).
"""
import argparse
import datetime
import hashlib
import json
import os
import stat
import sys
import tarfile
import urllib.request
from collections import Counter, defaultdict
from pathlib import Path, PurePosixPath

import numpy as np
from scipy import stats

HERE = Path(__file__).resolve().parent
for _p in ("", "regression", "nqc", "sim"):
    sys.path.insert(0, str(HERE.parent / _p))
from oracle import readers  # noqa: E402
from regress import REPO, sha256, write  # noqa: E402
from nqcchecks import check  # noqa: E402
import common  # noqa: E402

SCRIPT = Path(__file__).resolve().relative_to(REPO).as_posix()
RAW = Path("~/iqtree3-data/raw/wheeler2026-cloak")
RUNS = Path("~/iqtree3-runs/s7")
DOI = "10.1093/molbev/msag182"
REPOSITORY = "phylowheeler/CLOAK"
COMMIT = "d846718c398b4a28ae6b4a542206df6852f5b216"     # main on 2026-12-17; the deposit's last upload, 2026-08-24
FILES = {   # name: (path in the deposit, git blob SHA-1 and size in COMMIT's tree)
    "orthomam.tar.gz": ("Data/orthomam.tar.gz", "20c38c395c1d8ff43ef18f155950e1ec7ecc4c07", 89216770),
    "vertlife_mammal.nwk": ("Data/vertlife_mammal.nwk", "61d2570177fb62537cbd2c641b3a7ffd2570cb89", 9045),
}
PAPER = {"loci": 6769, "species": 190, "train": 1000, "test": 5769}
SETS = {"train": "./orthomam_unfiltered/train/", "test": "./orthomam_unfiltered/test/"}
# OrthoMaM's seven groups, each the smallest species-tree clade holding its two anchors (recalled taxonomy)
GROUPS = {
    "monotremata": ("Ornithorhynchus_anatinus", "Tachyglossus_aculeatus"),
    "marsupialia": ("Monodelphis_domestica", "Phascolarctos_cinereus"),
    "xenarthra": ("Dasypus_novemcinctus", "Choloepus_didactylus"),
    "afrotheria": ("Loxodonta_africana", "Echinops_telfairi"),
    "glires": ("Mus_musculus", "Oryctolagus_cuniculus"),
    "euarchontes": ("Homo_sapiens", "Tupaia_chinensis"),
    "laurasiatheria": ("Bos_taurus", "Erinaceus_europaeus"),
}
AMINO = b"ACDEFGHIKLMNPQRSTVWY"
PROTEIN_ONLY = b"EFILPQ"            # amino-acid letters that are not IUPAC nucleotide codes
WRAPPER_STRIPS = set(b"Xx-.?*")     # what the deposit's realign_msa.py removes before Muscle5


def blob_sha1(data):
    """git's blob hash of the bytes, as git hash-object --no-filters gives it."""
    return hashlib.sha1(b"blob %d\0" % len(data) + data).hexdigest()


# ---------------------------------------------------------------- fetch

def cmd_fetch(a):
    prov = common.provenance(a, SCRIPT, "fetch", "raw data download", doi=DOI, repository=REPOSITORY,
                             commit=COMMIT)
    raw = Path(a.raw).expanduser().resolve()
    if raw.is_relative_to(REPO):
        sys.exit("raw data stay outside the repository")
    raw.mkdir(parents=True, exist_ok=True)
    record, problems = {}, []
    for name, (path, blob, size) in FILES.items():
        dest = raw / name
        url = f"https://raw.githubusercontent.com/{REPOSITORY}/{COMMIT}/{path}"
        downloaded = not dest.exists()
        if downloaded:
            part = raw / (name + ".part")
            with urllib.request.urlopen(url, timeout=600) as r:
                part.write_bytes(r.read())
            part.rename(dest)
        data = dest.read_bytes()
        found = blob_sha1(data)
        if found != blob or len(data) != size:
            problems.append(f"{name}: blob {found} ({len(data)} bytes) is not the deposit's {blob} ({size})")
        os.chmod(dest, stat.S_IRUSR | stat.S_IRGRP | stat.S_IROTH)
        record[name] = {"url": url, "downloaded": downloaded, "bytes": len(data), "git_blob_sha1": found,
                        "sha256": sha256(dest), "matches_deposit": found == blob and len(data) == size}
    log = raw / "fetch.json"
    previous = json.loads(log.read_text(encoding="utf-8")) if log.exists() else {"registrations": []}
    previous["registrations"].append({"provenance": prov, "files": record, "problems": problems,
                                      "finished_utc": datetime.datetime.now(datetime.timezone.utc).isoformat()})
    if log.exists():
        os.chmod(log, stat.S_IRUSR | stat.S_IWUSR | stat.S_IRGRP | stat.S_IROTH)
    write(log, json.dumps(previous, indent=1))
    os.chmod(log, stat.S_IRUSR | stat.S_IRGRP | stat.S_IROTH)
    for p in problems:
        print(f"  {p}")
    print(f"fetched {sorted(record)} into {raw}; {len(problems)} problems")
    sys.exit(1 if problems else 0)


# ---------------------------------------------------------------- reading

def parse_fasta(text):
    """[(name, sequence bytes)] in file order; raises on a sequence line before any header or an empty name."""
    records, name, parts = [], None, []
    for line in text.splitlines():
        if line.startswith(b">"):
            if name is not None:
                records.append((name, b"".join(parts)))
            name, parts = line[1:].strip().decode("ascii"), []
            if not name:
                raise ValueError("a header with no name")
        elif line.strip():
            if name is None:
                raise ValueError("a sequence line before any header")
            parts.append(line.strip())
    if name is not None:
        records.append((name, b"".join(parts)))
    return records


def unsafe(member):
    """Why a tar member could not be read safely in place, or None."""
    p = PurePosixPath(member.name)
    if p.is_absolute() or ".." in p.parts:
        return "path leaves the archive"
    if not (member.isfile() or member.isdir()):
        return "neither a regular file nor a directory"
    return None


def locus_summary(records):
    """Structure of one alignment, without amino-acid composition."""
    names = [n for n, _ in records]
    lengths = {len(s) for _, s in records}
    other = Counter()
    residues, ungapped, with_residue, seen = {}, {}, [], Counter()
    protein, stars_terminal, stars_internal = False, 0, 0
    for name, seq in records:
        terminal = int(seq.rstrip(b"-").endswith(b"*"))
        stars_terminal += terminal
        stars_internal += seq.count(b"*") - terminal
        rest = seq.translate(None, AMINO)
        residues[name] = len(seq) - len(rest)
        other.update(chr(c) for c in rest.translate(None, b"-"))
        protein = protein or any(c in seq for c in PROTEIN_ONLY)
        ungapped[name] = seq.translate(None, b"-")
        if residues[name]:
            with_residue.append(name)
            seen[ungapped[name]] += 1
    cells = sum(len(s) for _, s in records)
    return {"rows": len(records), "names_unique": len(set(names)) == len(names),
            "names_with_space": sum(any(ch.isspace() for ch in n) for n in names),
            "aligned": len(lengths) == 1, "columns": max(lengths) if lengths else 0,
            "with_residue": with_residue, "no_residue": len(records) - len(with_residue),
            "mean_ungapped": float(np.mean([residues[n] for n in with_residue])) if with_residue else 0.0,
            "gap_fraction": sum(s.count(b"-") for _, s in records) / cells if cells else 0.0,
            "other_chars": other, "protein_letters": protein,
            "stars_terminal": stars_terminal, "stars_internal": stars_internal,
            "identical_extra": sum(k - 1 for k in seen.values() if k > 1),
            "key": hashlib.sha256(repr(sorted(ungapped.items())).encode()).hexdigest()}


def clades(root):
    """[(node, frozenset of its tip names)] in preorder."""
    return [(nd, frozenset(x.name for x in nd.leaves())) for nd in root.preorder()]


def group_tips(root, groups=GROUPS):
    """{group: tip names}: the smallest clade holding each group's anchors."""
    cl = clades(root)
    out = {}
    for g, anchors in groups.items():
        holding = [tips for _, tips in cl if set(anchors) <= tips]
        if not holding:
            raise ValueError(f"{g}: anchors {anchors} not all in the tree")
        out[g] = min(holding, key=len)
    return out


def partition_problems(groups, tips):
    """Overlaps between groups and tips in no group."""
    problems = [f"{g} and {h} overlap" for i, g in enumerate(groups) for h in list(groups)[i + 1:]
                if groups[g] & groups[h]]
    covered = frozenset().union(*groups.values())
    if covered != tips:
        problems.append(f"{len(tips - covered)} tips in no group")
    return problems


def quartiles(values):
    v = np.asarray(values, dtype=float)
    return [float(x) for x in np.percentile(v, [0, 25, 50, 75, 100])] if v.size else []


# ---------------------------------------------------------------- inventory

def cmd_inventory(a):
    prov = common.provenance(a, SCRIPT, "inventory", "data check", doi=DOI, repository=REPOSITORY,
                             commit=COMMIT)
    raw = Path(a.raw).expanduser().resolve()
    files = {}
    for name, (_, blob, size) in FILES.items():
        data = (raw / name).read_bytes() if (raw / name).exists() else b""
        files[name] = {"present": bool(data), "matches_deposit": blob_sha1(data) == blob and len(data) == size}
    if not all(f["matches_deposit"] for f in files.values()):
        sys.exit(f"{raw}: {files}; run fetch first")
    prov["raw_sha256"] = {name: sha256(raw / name) for name in FILES}
    out = common.new_out(a.out, prov, runs=RUNS)
    rows = [check("both deposit files match the deposit commit's git blob hashes", True, files=files)]

    tree = readers.read_newick(raw / "vertlife_mammal.nwk")
    tips = [x.name for x in tree.leaves()]
    internal = [nd for nd in tree.preorder() if nd.children]
    depths, stack = [], [(tree, 0.0)]
    while stack:
        nd, d = stack.pop()
        if not nd.children:
            depths.append(d)
        stack += [(c, d + (c.length or 0.0)) for c in nd.children]
    tipset = frozenset(tips)
    rows.append(check(f"species tree: {PAPER['species']} distinct tips (paper: the vertlife tree restricted to "
                      f"the 190 species)", len(tips) == len(tipset) == PAPER["species"], tips=len(tips),
                      distinct=len(tipset)))
    rows.append(check("species tree: rooted (two root children), bifurcating, root-to-tip spread (ultrametric)",
                      None, root_children=len(tree.children),
                      bifurcating=all(len(nd.children) == 2 for nd in internal),
                      root_to_tip=[min(depths), max(depths)]))
    groups = group_tips(tree)
    gproblems = partition_problems(groups, tipset)
    rows.append(check("the seven groups, from the species tree's anchor clades, partition its tips",
                      not gproblems, problems=gproblems, sizes={g: len(t) for g, t in groups.items()}))
    group_of = {t: g for g, ts in groups.items() for t in ts}

    loci, bad_members, parse_errors, other, by_key = [], [], [], Counter(), defaultdict(list)
    with tarfile.open(raw / "orthomam.tar.gz", "r:gz") as tar:
        for m in tar:
            why = unsafe(m)
            if why:
                bad_members.append((m.name, why))
                continue
            if not m.isfile():
                continue
            kind = next((k for k, pre in SETS.items() if m.name.startswith(pre)), None)
            if kind is None or not m.name.endswith(".aln"):
                bad_members.append((m.name, "not an .aln file in train/ or test/"))
                continue
            try:
                records = parse_fasta(tar.extractfile(m).read())
            except (ValueError, UnicodeDecodeError) as e:
                parse_errors.append((m.name, str(e)))
                continue
            s = locus_summary(records)
            s.update(file=PurePosixPath(m.name).name, set=kind, n_records=len(records))
            s["not_tips"] = sorted({n for n, _ in records} - tipset)
            s["groups"] = sorted({group_of[n] for n in s["with_residue"] if n in group_of})
            other.update(s["other_chars"])
            by_key[s["key"]].append((kind, s["file"]))
            loci.append(s)

    count = Counter(s["set"] for s in loci)
    rows.append(check("archive members: relative paths, regular files and directories, .aln in train/ or test/",
                      not bad_members, problems=bad_members[:20]))
    rows.append(check("every alignment parses as FASTA", not parse_errors, problems=parse_errors[:20]))
    rows.append(check(f"{PAPER['loci']} alignments: {PAPER['train']} train, {PAPER['test']} test (paper's Methods)",
                      len(loci) == PAPER["loci"] and count["train"] == PAPER["train"]
                      and count["test"] == PAPER["test"], train=count["train"], test=count["test"]))
    names = {f"{k}_{i}.aln" for k, n in (("train", PAPER["train"]), ("test", PAPER["test"]))
             for i in range(1, n + 1)}
    rows.append(check("file names are train_1 to train_1000 and test_1 to test_5769", None,
                      as_expected={s["file"] for s in loci} == names))
    rows.append(check("names are unique within every alignment", all(s["names_unique"] for s in loci),
                      failing=[s["file"] for s in loci if not s["names_unique"]][:20]))
    rows.append(check("headers carry a name only (no whitespace)", None,
                      headers_with_space=sum(s["names_with_space"] for s in loci)))
    rows.append(check("every alignment's rows have one length (aligned input)", all(s["aligned"] for s in loci),
                      failing=[s["file"] for s in loci if not s["aligned"]][:20]))
    outside = sorted({n for s in loci for n in s["not_tips"]})
    rows.append(check("every sequence name is a species-tree tip", not outside, names=outside[:20]))
    used = frozenset(n for s in loci for n in s["with_residue"])
    rows.append(check(f"the alignments' taxa with a residue are the tree's {PAPER['species']} tips (paper: 190 "
                      f"species)", used == tipset, taxa=len(used), missing_from_data=sorted(tipset - used)[:20]))
    seven = [s["file"] for s in loci if len(s["groups"]) != len(GROUPS)]
    lacking = Counter(g for s in loci for g in set(GROUPS) - set(s["groups"]))
    rows.append(check("every locus has a sequence with a residue in each of the seven groups (paper's Methods)",
                      not seven, failing=len(seven), examples=seven[:20], groups_lacking=dict(lacking)))
    rows.append(check("every locus is protein: it uses one of E, F, I, L, P, Q, which no nucleotide code is",
                      all(s["protein_letters"] for s in loci),
                      failing=[s["file"] for s in loci if not s["protein_letters"]][:20]))
    rows.append(check("characters other than the 20 amino acids and '-' (whole archive)", None,
                      counts=dict(other.most_common()),
                      not_stripped_by_wrapper=sorted(c for c in other if ord(c) not in WRAPPER_STRIPS)))
    rows.append(check("'*': a sequence's last residue (a stop codon) or inside it; loci holding each character",
                      None, terminal=sum(s["stars_terminal"] for s in loci),
                      internal=sum(s["stars_internal"] for s in loci),
                      loci_with={c: sum(1 for s in loci if c in s["other_chars"]) for c in sorted(other)}))
    rows.append(check("loci lacking a group, by set and by number of groups lacking", None,
                      by_set=dict(Counter(s["set"] for s in loci if len(s["groups"]) != len(GROUPS))),
                      by_count=dict(sorted(Counter(len(GROUPS) - len(s["groups"]) for s in loci).items()))))
    dup = [v for v in by_key.values() if len(v) > 1]
    across = [v for v in dup if len({k for k, _ in v}) > 1]
    rows.append(check("no locus appears in both train and test (same names and ungapped sequences)", not across,
                      across=across[:20]))
    rows.append(check("loci repeated within a set", None, groups=len(dup) - len(across),
                      examples=[v for v in dup if v not in across][:10]))
    rows.append(check("taxa rows with no residue (all gap or missing), as the wrapper reinserts", None,
                      rows=sum(s["no_residue"] for s in loci),
                      loci=sum(1 for s in loci if s["no_residue"])))
    rows.append(check("identical sequences within a locus (beyond the first of each)", None,
                      sequences=sum(s["identical_extra"] for s in loci),
                      loci=sum(1 for s in loci if s["identical_extra"])))
    summary = {}
    for kind in SETS:
        ss = [s for s in loci if s["set"] == kind]
        summary[kind] = {"taxa_with_residue": quartiles([len(s["with_residue"]) for s in ss]),
                         "columns": quartiles([s["columns"] for s in ss]),
                         "mean_ungapped_length": quartiles([s["mean_ungapped"] for s in ss]),
                         "gap_fraction": quartiles([s["gap_fraction"] for s in ss])}
    rows.append(check("train and test: quartiles (min, 25%, median, 75%, max)", None, **summary))
    ks = {}
    for key, get in (("taxa_with_residue", lambda s: len(s["with_residue"])), ("columns", lambda s: s["columns"]),
                     ("mean_ungapped_length", lambda s: s["mean_ungapped"])):
        r = stats.ks_2samp([get(s) for s in loci if s["set"] == "train"],
                           [get(s) for s in loci if s["set"] == "test"])
        ks[key] = {"D": float(r.statistic), "p": float(r.pvalue)}
    rows.append(check("train against test, two-sample Kolmogorov-Smirnov (exploratory; a random split expects no "
                      "difference)", None, **ks))
    inside = sum(1 for s in loci if 100 <= s["mean_ungapped"] <= 2000)
    rows.append(check("loci whose mean ungapped length is 100 to 2,000 (PLAN.md risk 9: 'most')", None,
                      loci=inside, of=len(loci)))

    cols = ["file", "set", "rows", "taxa_with_residue", "no_residue", "columns", "mean_ungapped", "gap_fraction",
            "identical_extra", "groups", "other_chars"]
    lines = ["\t".join(cols)]
    for s in sorted(loci, key=lambda s: (s["set"], int(s["file"].split("_")[1].split(".")[0]))):
        lines.append("\t".join(str(v) for v in (
            s["file"], s["set"], s["rows"], len(s["with_residue"]), s["no_residue"], s["columns"],
            f"{s['mean_ungapped']:.1f}", f"{s['gap_fraction']:.4f}", s["identical_extra"], len(s["groups"]),
            ",".join(f"{c}:{k}" for c, k in sorted(s["other_chars"].items())))))
    write(out / "loci.tsv", "\n".join(lines) + "\n")
    common.finish(out, prov, "S7 OrthoMaM deposit inventory", rows,
                  {"groups": {g: sorted(t) for g, t in groups.items()}})


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="step", required=True)
    f = sub.add_parser("fetch")
    i = sub.add_parser("inventory")
    i.add_argument("--out", help="new directory outside the repository (default under ~/iqtree3-runs/s7/)")
    for p in (f, i):
        p.add_argument("--raw", default=str(RAW))
        p.add_argument("--git", default="git")
        p.add_argument("--allow-dirty", action="store_true")
    a = ap.parse_args()
    {"fetch": cmd_fetch, "inventory": cmd_inventory}[a.step](a)


if __name__ == "__main__":
    main()
