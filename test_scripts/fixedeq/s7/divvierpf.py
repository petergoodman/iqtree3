"""S7 step 3 (decision 048; CODE_PLAN.md section 4, S7): Divvier-pf on the 1,000 realigned training loci.

  python test_scripts/fixedeq/s7/divvierpf.py run --aligned TARBALL --divvier BIN --out RUNDIR [--shard I --shards K]
      [--cores N] [--loci a,b] --git git
  python test_scripts/fixedeq/s7/divvierpf.py collect --aligned TARBALL --out RUNDIR --git git [--tarball]

TARBALL is realign.py collect's aligned.tar.gz. Each locus is filtered as Wheeler et al.'s divvierpf.sh does,
`divvier -partial -divvygap FILE` with every other option at Divvier 1.01's default (threshold 0.857, which -h
misprints as 0.774; -mincol 2; -approx 10; the pair-HMM bound). Divvier has no threads, so `run` runs one locus
a core, `--cores` at a time, heaviest first (by sequences times columns); shards are balanced by that weight,
the same from every shard's job. Divvier writes FILE.PP beside its input and reads an existing one instead of
computing it, so each locus runs in a new work directory, removed after success (a failed locus's is kept until
its rerun). Each output is checked: the input's names in order, one width, every column holding at least two
residues and mapping to its own input column in order, every character its input's or a removed residue's gap.
`run` resumes: a locus with a filtered file is skipped. Per locus it logs wall and CPU seconds, peak memory, the
PP file's size and the residues kept (log/shard-I-of-K.jsonl). `collect` rechecks every filtered file against
the tarball and reports cost and what was removed.
"""
import argparse
import datetime
import json
import os
import shutil
import subprocess
import sys
import tarfile
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path, PurePosixPath

import numpy as np

HERE = Path(__file__).resolve().parent
for _p in ("", "regression", "nqc", "sim"):
    sys.path.insert(0, str(HERE.parent / _p))
sys.path.insert(0, str(HERE))
from regress import REPO, sha256  # noqa: E402
from nqcchecks import check  # noqa: E402
import common  # noqa: E402
import orthomam  # noqa: E402
from realign import shards, write_fasta  # noqa: E402

SCRIPT = Path(__file__).resolve().relative_to(REPO).as_posix()
DIVVIER = {   # binaries of Divvier 1.01 (github.com/simonwhelan/Divvier, tag v1.01 = 70ceca5b), 2026-12-18
    "09d796007ef142a82504af94d3290d8cc33cd574b11f436ffdff465fdd324c32": "1.01, bioconda h5ca1c30_5 (s7/divvier.lock)",
    "41472eed87beaed6458b949f6c99448f02f563076360c64afbac34ce0f1b077f": "1.01, from source, Debian 12 g++ 12.2",
}
OPTIONS = ["-partial", "-divvygap"]
TRAINING = {f"train_{i}" for i in range(1, 1001)}
GAP = ord("-")


def read_aligned(tar_path, wanted):
    """{locus: [(name, aligned row)]} for the wanted loci in realign.py collect's tarball."""
    out = {}
    with tarfile.open(tar_path, "r:gz") as tar:
        for m in tar:
            p = PurePosixPath(m.name)
            if m.isfile() and p.suffix == ".afa" and p.stem in wanted and not orthomam.unsafe(m):
                out[p.stem] = orthomam.parse_fasta(tar.extractfile(m).read())
    return out


def weight(rows):
    return len(rows) * len(rows[0][1])


def column_map(inp, out):
    """The input column of each output column under the leftmost order-preserving map in which every output
    character is its input character or a gap; raises ValueError unless the output is a partial filtering of
    the input (names in order, one width, at least two residues a column)."""
    if [n for n, _ in out] != [n for n, _ in inp]:
        raise ValueError("names or their order changed")
    if len({len(s) for _, s in out}) != 1 or len({len(s) for _, s in inp}) != 1:
        raise ValueError("rows of unequal length")
    a = np.array([np.frombuffer(s, dtype=np.uint8) for _, s in inp])
    b = np.array([np.frombuffer(s, dtype=np.uint8) for _, s in out])
    if b.shape[1] and (b != GAP).sum(axis=0).min() < 2:
        raise ValueError("a column with fewer than two residues")
    cols, c = [], 0
    for j in range(b.shape[1]):
        while c < a.shape[1] and not np.all((b[:, j] == a[:, c]) | (b[:, j] == GAP)):
            c += 1
        if c == a.shape[1]:
            raise ValueError(f"output column {j} matches no later input column")
        cols.append(c)
        c += 1
    return cols


def filter_one(divvier, locus, rows, rundir):
    """Run Divvier-pf on one locus in a new work directory; returns its log record."""
    if any(not s.strip(b"-") for _, s in rows) or any(any(ch.isspace() for ch in n) for n, _ in rows):
        raise ValueError("an all-gap row or a name with white space")
    work, final = rundir / "work" / locus, rundir / "filtered" / f"{locus}.fas"
    shutil.rmtree(work, ignore_errors=True)    # a failed run's PP file is never read
    work.mkdir(parents=True)
    write_fasta(work / f"{locus}.fas", rows)
    rec = {"locus": locus, "sequences": len(rows), "columns_in": len(rows[0][1]), "weight": weight(rows),
           "started_utc": datetime.datetime.now(datetime.timezone.utc).isoformat()}
    t0 = time.monotonic()
    with open(work / "stdout.txt", "wb") as fo:
        p = subprocess.Popen([str(divvier), *OPTIONS, f"{locus}.fas"], cwd=work, stdout=fo, stderr=subprocess.STDOUT)
        _, status, ru = os.wait4(p.pid, 0)
    rec.update(seconds=round(time.monotonic() - t0, 3), cpu_seconds=round(ru.ru_utime + ru.ru_stime, 3),
               max_rss_mb=round(ru.ru_maxrss / 1024, 1), exit_code=os.waitstatus_to_exitcode(status))
    try:
        if rec["exit_code"] != 0:
            raise ValueError(f"Divvier exit code {rec['exit_code']}")
        pp = work / f"{locus}.fas.PP"
        rec["pp_bytes"] = pp.stat().st_size
        out = orthomam.parse_fasta((work / f"{locus}.partial.fas").read_bytes())
        column_map(rows, out)
        write_fasta(final, out)
        rec.update(status="done", columns_out=len(out[0][1]), **residues(rows, out))
        shutil.rmtree(work)
    except (ValueError, OSError) as e:
        tail = (work / "stdout.txt").read_bytes()[-2000:].decode("ascii", "replace")
        rec.update(status="failed", error=str(e), stdout_tail=tail)
    return rec


def residues(inp, out):
    """Residues in and kept, and rows left with none."""
    count = [sum(len(s) - s.count(b"-") for _, s in r) for r in (inp, out)]
    return {"residues_in": count[0], "residues_kept": count[1],
            "rows_emptied": sum(1 for _, s in out if not s.strip(b"-"))}


def cmd_run(a):
    prov = common.provenance(a, SCRIPT, "run", "Divvier-pf shard", shard=a.shard, shards=a.shards)
    rundir = Path(a.out).expanduser().resolve()
    if rundir.is_relative_to(REPO):
        sys.exit("run directories stay outside the repository")
    divvier = Path(a.divvier).expanduser().resolve()
    digest = sha256(divvier)
    if digest not in DIVVIER:
        sys.exit(f"{divvier}: SHA-256 {digest} is not a recorded Divvier 1.01 binary ({sorted(DIVVIER.values())})")
    tar_path = Path(a.aligned).expanduser().resolve()
    cores = a.cores or int(os.environ.get("SLURM_CPUS_PER_TASK", 0)) or os.cpu_count()
    for d in ("filtered", "work", "log"):
        (rundir / d).mkdir(parents=True, exist_ok=True)
    wanted = set(a.loci.split(",")) if a.loci else TRAINING
    loci = read_aligned(tar_path, wanted)
    if set(loci) != wanted:
        sys.exit(f"{tar_path}: lacks {len(wanted - set(loci))} of the wanted loci, e.g. {sorted(wanted - set(loci))[:5]}")
    weights = {x: weight(r) for x, r in loci.items()}
    where = shards(weights, a.shards)
    mine = sorted((x for x in loci if where[x] == a.shard), key=lambda x: (-weights[x], x))
    todo = [x for x in mine if not (rundir / "filtered" / f"{x}.fas").exists()]
    prov.update(aligned=str(tar_path), aligned_sha256=sha256(tar_path), divvier=str(divvier), divvier_sha256=digest,
                divvier_build=DIVVIER[digest], options=OPTIONS, cores=cores, loci_in_shard=len(mine),
                loci_to_do=len(todo), shard_weight=sum(weights[x] for x in mine))
    with open(rundir / "provenance.jsonl", "a", encoding="utf-8") as fh:
        fh.write(json.dumps(prov) + "\n")
    log, lock = rundir / "log" / f"shard-{a.shard}-of-{a.shards}.jsonl", threading.Lock()
    print(f"shard {a.shard} of {a.shards}: {len(todo)} of {len(mine)} loci to filter on {cores} cores", flush=True)

    def work(locus):
        try:
            rec = filter_one(divvier, locus, loci[locus], rundir)
        except Exception as e:      # a worker never dies silently
            rec = {"locus": locus, "status": "failed", "error": repr(e)}
        with lock, open(log, "a", encoding="utf-8") as fh:
            fh.write(json.dumps(rec) + "\n")
        print(f"{rec['status']} {locus} {rec.get('seconds')} s", flush=True)
        return rec["status"]

    with ThreadPoolExecutor(max_workers=cores) as pool:
        status = list(pool.map(work, todo))
    failed = status.count("failed")
    print(f"shard {a.shard} finished; {failed} failed")
    sys.exit(1 if failed else 0)


def cmd_collect(a):
    rundir = Path(a.out).expanduser().resolve()
    prov = common.provenance(a, SCRIPT, "collect", "Divvier-pf check")
    tar_path = Path(a.aligned).expanduser().resolve()
    used = {(p["aligned_sha256"], p["divvier_sha256"]) for p in
            map(json.loads, (rundir / "provenance.jsonl").read_text(encoding="utf-8").splitlines())}
    stamp = datetime.datetime.fromisoformat(prov["started_utc"]).strftime("%Y%m%dT%H%M%SZ")
    out = common.new_out(rundir / f"collect-{stamp}", prov)
    recs = {}
    for f in sorted((rundir / "log").glob("shard-*.jsonl")):
        for line in f.read_text(encoding="utf-8").splitlines():
            r = json.loads(line)
            recs[r["locus"]] = r     # the last record of a locus wins (a rerun after a failure)
    files = {p.stem for p in (rundir / "filtered").glob("*.fas")}
    given = read_aligned(tar_path, TRAINING)
    bad, kept = [], []
    for x in sorted(files & set(given)):
        try:
            rows = orthomam.parse_fasta((rundir / "filtered" / f"{x}.fas").read_bytes())
            column_map(given[x], rows)
            kept.append(residues(given[x], rows))
        except (ValueError, OSError):
            bad.append(x)
    done = [r for x, r in recs.items() if x in files and r["status"] == "done"]
    frac = np.array([k["residues_kept"] / k["residues_in"] for k in kept]) if kept else np.array([np.nan])
    rows = [check("every one of the 1,000 training loci has a filtered file", files == TRAINING,
                  missing=len(TRAINING - files), extra=sorted(files - TRAINING)[:20]),
            check("every shard ran on this tarball with one recorded Divvier binary",
                  len(used) == 1 and next(iter(used))[0] == sha256(tar_path), used=sorted(used)),
            check("every filtered file is a partial filtering of its aligned locus", not bad, failing=bad[:20]),
            check("every filtered file has a 'done' log record", len(done) == len(files),
                  without=sorted(files - {r["locus"] for r in done})[:20]),
            check("failed log records (last record per locus)", None,
                  failed=[(x, r.get("error")) for x, r in recs.items() if r["status"] != "done"][:20]),
            check("residues kept, fraction per locus (0, 10, 50, 90, 100%); rows emptied", None,
                  quantiles=[float(np.nanpercentile(frac, q)) for q in (0, 10, 50, 90, 100)],
                  rows_emptied=sum(k["rows_emptied"] for k in kept),
                  loci_with_rows_emptied=sum(1 for k in kept if k["rows_emptied"])),
            check("cost", None, cpu_hours=round(sum(r["cpu_seconds"] for r in done) / 3600, 2),
                  longest=sorted(((r["seconds"], r["locus"]) for r in done), reverse=True)[:10],
                  max_rss_mb=max((r["max_rss_mb"] for r in done), default=None),
                  pp_gb=round(sum(r["pp_bytes"] for r in done) / 1e9, 2))]
    if a.tarball and not bad and files == TRAINING:
        with tarfile.open(out / "filtered.tar.gz", "w:gz") as tar:
            for x in sorted(files):
                tar.add(rundir / "filtered" / f"{x}.fas", arcname=f"filtered/{x}.fas")
        rows.append(check("filtered.tar.gz written", None, sha256=sha256(out / "filtered.tar.gz")))
    common.finish(out, prov, "S7 Divvier-pf check", rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="step", required=True)
    r = sub.add_parser("run")
    c = sub.add_parser("collect")
    r.add_argument("--divvier", required=True)
    r.add_argument("--shard", type=int, default=1)
    r.add_argument("--shards", type=int, default=1)
    r.add_argument("--cores", type=int)
    r.add_argument("--loci", help="comma-separated loci in place of the training set (tests and timing only)")
    c.add_argument("--tarball", action="store_true")
    for q in (r, c):
        q.add_argument("--aligned", required=True, help="realign.py collect's aligned.tar.gz")
        q.add_argument("--out", required=True, help="the run directory, outside the repository")
        q.add_argument("--git", default="git")
        q.add_argument("--allow-dirty", action="store_true")
    a = ap.parse_args()
    {"run": cmd_run, "collect": cmd_collect}[a.step](a)


if __name__ == "__main__":
    main()
