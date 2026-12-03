#!/usr/bin/env python3
"""CR's equivalence comparison (docs/agent/CODE_PLAN.md section 3.9; decision 021's CR rows): two
nqcchecks.py outputs, one made by the gate binary (the reference R) and one by a candidate build (C),
compared run by run; and the control build's check of two binaries.

  python equivalence.py compare --reference R --candidate C --out OUT [--message --h1 made|dropped] \
      [--git git.exe] [--allow-dirty]
  python equivalence.py control --reference BIN --candidate BIN --out OUT [--git git.exe] [--allow-dirty]

Premises, whose failure stops the work for Peter: the same runs with the same arguments (each side's
output root replaced by a placeholder) and thread counts; each run's binary named in its suite's
provenance; the same twopart and toy data; both suites from a clean tree, from one commit or from
commits whose diff touches nothing under test_scripts/fixedeq/. Each suite's asserted checks must
also have passed.

Every -T 1 run is compared on its exit code, layer 4's report items (REFERENCES included) and tree
file, the class's checkpoint keys in its final and numbered checkpoints, the .qmat bytes, the .info
first line and its fields apart from command, and the stdout lines matching STDOUT_PATTERNS, in
order, with the wall-clock time after the start log-likelihood masked (TOOK). In every report,
the weights and confidence flags of ModelFinder's per-partition table are masked (masked_weights),
since IQ-TREE never sets them; the rest of the table is compared. A run made by the same binary on
both sides is a determinism control: a difference there marks the command non-deterministic, which
stops for Peter. Threaded runs are not compared; their count and largest relative export_lnl
difference are reported.

--message: C holds section 4's message commit, and its expected differences, and no others, are
allowed in the compared runs; a control, made by one binary on both sides, is compared unchanged. An R
line holding M1, M2 or M3's old text must be C's new text; M4 applies to every .info's first line; W1's
two lines, as a pair, are removed from C's stdout wherever they begin, also after a print that ended
without a newline, as the tree IQ-TREE prints at -v does (counted per run). Then -h from the
two binaries, the build date masked, must differ by H1's lines with --h1 made and nowhere else, and
be identical with --h1 dropped. Without --message every difference counts, -h included.

control: a fresh build of C++ already tested (BIN, candidate) against the tested binary. Asserted:
.text disassembled by objdump, with addresses, rip-relative displacements, branch targets and
comments masked, the same instruction for instruction, which holds when only data moved. Reported,
not asserted: sizes, SHA-256, __DATE__ strings, source paths under the repository (ASSERT's
__FILE__) and the sections whose sizes differ, since a fresh build merges equal __DATE__ strings
and a build from another directory embeds other paths, and either moves every later data address.

Exit status 1 if any asserted row fails.
"""
import argparse
import datetime
import difflib
import json
import platform
import re
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE.parent / "probes"))
sys.path.insert(0, str(HERE.parent / "regression"))
from oracle import readers  # noqa: E402
from probes import PREFIX, Run, read_checkpoint  # noqa: E402
from regress import REPO, capture, first_difference, read, sha256, write  # noqa: E402
from nqcchecks import check, nqc_structs, numbered_checkpoints  # noqa: E402

SCRIPT = Path(__file__).resolve().relative_to(REPO).as_posix()
PLACEHOLDER = "<OUT>"
STDOUT_PATTERNS = (r"(WARNING: |ERROR: )?NQC", r"ERROR", r"1\. Initial log-likelihood:", r"Initial log-likelihood:",
                   r"Optimal log-likelihood:", r"BEST SCORE FOUND", r"Init pinv, alpha:", r"Optimal pinv,alpha:",
                   r"Partitions ordered by computation costs:", r"  charset ")
COMPARED = re.compile("^(?:" + "|".join(STDOUT_PATTERNS) + ")")
# the wall-clock time IQ-TREE prints after the start log-likelihood, masked before comparing
TOOK = re.compile(r" \(took [-+0-9.eE]+ wall-clock sec\)$")
DATA_KEYS = ("twopart", "toy", "short")

# the message commit's expected differences (CODE_PLAN.md section 4, CR), fixed before any run
MESSAGES = {
    "ERROR: NQC is not supported with unlinked partitions (-p, -q or -S without --model-joint or --link-model)":
        "ERROR: NQC is not supported with unlinked partitions (-p, -q, -Q or -S without --model-joint or --link-model)",
    "ERROR: NQC cannot be tested by ModelFinder; give it with -m":
        "ERROR: NQC cannot be tested by ModelFinder; give it with -m, or with --model-joint and a fixed -m such as "
        "LG+G4 rather than MFP, MF or TEST",
    "ERROR: NQC cannot simulate alignments; simulate from its fitted matrix instead":
        "ERROR: NQC cannot simulate alignments; simulate from its fitted matrix instead, with -m <prefix>.NQC.qmat",
}
M4 = re.compile(r"^(# NQC export record of .*) \(decisions 009 and 010\)$")
W1 = ("WARNING: NQC model will estimate 360 substitution rates that might be overfitting!",
      "WARNING: Please only use NQC with very large data and always test for model fit!")
INDENT = " " * 23
H1_OLD = INDENT + "distribution fixed to the target; <name> from --mdef)"
H1_NEW = [INDENT + "distribution fixed to the target; <name> from --mdef", INDENT + "or built in, such as C10pi1)"]
# printCopyright's build date (main/main.cpp), which a fresh build of unchanged code changes
BUILT = re.compile(r" built [A-Z][a-z]{2} [ \d]\d \d{4}")
# ModelFinder's per-partition table: getOrderedModels' partitioned branch never sets the weights or
# confidence flags that reportModelSelection prints there, so they are uninitialized memory
PER_PARTITION = "List of best-fit models per partition:"
SCORE_FLAG_WEIGHT = r"(\s+\S+) [+-] +\S+"
ROW = re.compile(r"^(\s*\d+\s+\S+\s+\S+)" + SCORE_FLAG_WEIGHT * 3 + "$")
# the control build: objdump's instruction text, and what in it moves when only data moves
INSTRUCTION = re.compile(r"^\s*[0-9a-f]+:\t(.*)$")
COMMENT = re.compile(r"\s*#.*$")
RIP = re.compile(r"-?0x[0-9a-f]+\(%rip\)")
ADDRESS = re.compile(r"\b[0-9a-f]{5,}\b( <[^>]*>)?")
DATE = re.compile(rb"[A-Z][a-z]{2} [ 0-9][0-9] [0-9]{4}\x00")
SECTION = re.compile(r"^\s*\[\s*\d+\]\s+(\S+)\s+\S+\s+[0-9a-f]+\s+[0-9a-f]+\s+([0-9a-f]+)\s")


# ---------------------------------------------------------------- reading a suite

def binaries(prov):
    """Path -> SHA-256 of every binary a suite's provenance names."""
    return {v["path"]: v["sha256"] for k in ("binary", "previous_binary", "alisim") if (v := prov.get(k))}


def masked_weights(text):
    """text with the weights and confidence flags of ModelFinder's per-partition table masked, and the
    number of rows masked. A row of another form ends the table unmasked, so it still counts."""
    lines, count, state = text.split("\n"), 0, None
    for k, line in enumerate(lines):
        if line == PER_PARTITION:
            state = "title"
        elif state == "title" and line.startswith("  ID  Model"):
            state = "rows"
        elif state == "rows":
            m = ROW.match(line)
            if not m:
                state = None
                continue
            lines[k] = m.group(1) + "".join(m.group(i) + " <conf> <weight>" for i in (2, 3, 4))
            count += 1
    return "\n".join(lines), count


def collect(rundir, rec, root):
    """A run's compared items as {name: str or bytes}, with the output root replaced, its stdout lines
    (all of them, also with the root replaced), and the number of report rows masked_weights masked."""
    run = Run(Path(rundir), rec["name"], rec["args"], rec["exit_code"], rec["wall_s"])
    sub = lambda text: text.replace(root, PLACEHOLDER)  # noqa: E731
    got, masked_rows = {}, 0
    for k, v in run.extract()["items"].items():
        got[f"report {k}"], n = masked_weights(sub(v))
        masked_rows += n
    checkpoints = {"final": run.file(".ckp.gz"), **{p.name: p for p in numbered_checkpoints(run)}}
    for name, path in checkpoints.items():
        if path.exists():
            structs = nqc_structs(read_checkpoint(path))
            got[f"checkpoint {name}"] = sub("\n".join(f"{prefix}ModelNonrevFixedEq!{k}: {v}"
                                                      for prefix, s in sorted(structs.items())
                                                      for k, v in sorted(s.items())))
    qmat, info = run.file(".NQC.qmat"), run.file(".NQC.info")
    if qmat.exists():
        got["qmat bytes"] = qmat.read_bytes()
    if info.exists():
        text = sub(read(info))
        got["info first line"] = text.split("\n", 1)[0]
        try:
            fields = readers.read_info(text)
            fields.pop("command", None)
            got["info fields"] = "\n".join(f"{k}: {v}" for k, v in sorted(fields.items()))
        except ValueError as e:
            got["info fields"] = f"unreadable: {e}"
    out = run.dir / "stdout.txt"
    return got, sub(read(out)).splitlines() if out.exists() else [], masked_rows


def expected_reference(got, lines):
    """R's items and stdout as C must show them once the message commit is in: M1 to M3 mapped on
    whole lines, M4 on the .info's first line."""
    got = dict(got)
    if "info first line" in got:
        got["info first line"] = M4.sub(r"\1", got["info first line"])
    return got, [MESSAGES.get(line, line) for line in lines]


def without_w1(lines):
    """C's stdout with every W1 pair removed as text, so that a pair following a print without a
    newline goes too, and the number of pairs removed."""
    text, pair = "".join(line + "\n" for line in lines), "\n".join(W1) + "\n"
    return text.replace(pair, "").splitlines(), text.count(pair)


def describe(name, a, b):
    if a is None or b is None:
        return f"{name}: only in {'C' if a is None else 'R'}"
    if isinstance(a, bytes) or isinstance(b, bytes):
        return f"{name}: bytes differ"
    return f"{name}: {first_difference(a, b)}"


def compare_run(r_dir, r_rec, r_root, c_dir, c_rec, c_root, message):
    """The differences between one run's two sides, each side's count of compared stdout lines and of
    masked report rows, and the W1 pairs removed from C."""
    r_got, r_lines, r_masked = collect(r_dir, r_rec, r_root)
    c_got, c_lines, c_masked = collect(c_dir, c_rec, c_root)
    pairs = 0
    if message:
        r_got, r_lines = expected_reference(r_got, r_lines)
        c_lines, pairs = without_w1(c_lines)
    r_got["stdout lines"] = "\n".join(TOOK.sub("", line) for line in r_lines if COMPARED.match(line))
    c_got["stdout lines"] = "\n".join(TOOK.sub("", line) for line in c_lines if COMPARED.match(line))
    differing = [describe(k, r_got.get(k), c_got.get(k)) for k in sorted(set(r_got) | set(c_got))
                 if r_got.get(k) != c_got.get(k)]
    counts = [len(x["stdout lines"].splitlines()) for x in (r_got, c_got)]
    return differing, counts, [r_masked, c_masked], pairs


def export_lnl(rundir):
    p = Path(rundir) / f"{PREFIX}.NQC.info"
    try:
        return float(readers.read_info(read(p))["export_lnl"]) if p.exists() else None
    except (ValueError, KeyError):
        return None


# ---------------------------------------------------------------- premises

def premises(ref, cand, changed):
    """The rows that make the comparison evidence; changed lists the files under test_scripts/fixedeq/
    that differ between the two suites' commits ([] when none, None when git could not tell)."""
    rp, cp = ref["provenance"], cand["provenance"]
    rr, cr = ({x["name"]: x for x in d["runs"]} for d in (ref, cand))
    common = [n for n in rr if n in cr]
    missing, extra = sorted(set(rr) - set(cr)), sorted(set(cr) - set(rr))
    args = lambda rec, prov: [a.replace(prov["out"], PLACEHOLDER) for a in rec["args"]]  # noqa: E731
    differ = [n for n in common if args(rr[n], rp) != args(cr[n], cp) or rr[n]["threads"] != cr[n]["threads"]]
    unlisted = [f"{side} {n}" for side, runs, prov in (("R", rr, rp), ("C", cr, cp))
                for n, rec in runs.items() if rec.get("binary") not in binaries(prov)]
    data = {k: [rp.get(k), cp.get(k)] for k in DATA_KEYS}
    rows = [
        check("premise: the same run names", bool(not missing and not extra), missing=missing, extra=extra),
        check("premise: the same arguments and thread counts in every run", not differ, count=len(differ),
              differing=differ[:20]),
        check("premise: every run's binary named in its suite's provenance", not unlisted, count=len(unlisted),
              unlisted=unlisted[:20]),
        check("premise: the same twopart and toy data (SHA-256)", all(a == b for a, b in data.values()),
              differing=[k for k, (a, b) in data.items() if a != b], present=[k for k, (a, b) in data.items() if a]),
        check("premise: both suites from a clean tree", bool(rp.get("git_clean") is True and cp.get("git_clean") is True),
              reference=rp.get("git_clean"), candidate=cp.get("git_clean")),
        check("premise: one commit, or commits differing outside test_scripts/fixedeq/",
              bool(rp["git_commit"] == cp["git_commit"] or changed == []), reference=rp["git_commit"],
              candidate=cp["git_commit"], changed=changed),
    ]
    for side, d in (("R", ref), ("C", cand)):
        failed = [row["check"] for case in d["results"].values() for row in case if row["passed"] is False]
        rows.append(check(f"suite: every asserted check of {side} passed", not failed, count=len(failed),
                          failed=failed[:20]))
    return rows


def changed_files(git, a, b):
    if a == b:
        return []
    text = capture(git, "diff", "--name-only", a, b, "--", "test_scripts/fixedeq/", cwd=REPO)
    return None if text.startswith("unavailable") else [line for line in text.splitlines() if line]


# ---------------------------------------------------------------- -h

def masked(text):
    return "\n".join(BUILT.sub(" built <date>", line) if line.startswith("IQ-TREE") else line
                     for line in text.splitlines())


def help_check(r_text, c_text, h1):
    """-h from the two binaries, dates masked: C must equal R with H1's line replaced when h1 is
    "made", and equal R otherwise."""
    r_lines, c_lines = masked(r_text).splitlines(), masked(c_text).splitlines()
    expected = r_lines
    if h1 == "made":
        expected = [new for line in r_lines for new in (H1_NEW if line == H1_OLD else [line])]
    diff = list(difflib.unified_diff(expected, c_lines, "expected", "candidate", lineterm="", n=0))
    return check(f"-h: identical {'apart from H1' if h1 == 'made' else 'to R'}, the build date masked",
                 bool(not diff and (h1 != "made" or H1_OLD in r_lines)), h1=h1, diff=diff[:40],
                 h1_line_in_reference=H1_OLD in r_lines)


def help_text(binary, cwd):
    cwd.mkdir()
    p = subprocess.run([binary, "-h"], cwd=cwd, capture_output=True, text=True, timeout=600)
    return p.returncode, p.stdout + p.stderr


# ---------------------------------------------------------------- the control build

def normalized(disassembly):
    """objdump -d text as one instruction per entry, with what moves when only data moves masked."""
    return [ADDRESS.sub("ADDR", RIP.sub("RIP", COMMENT.sub("", m.group(1)))).rstrip()
            for line in disassembly.splitlines() if (m := INSTRUCTION.match(line))]


def instructions(binary):
    p = subprocess.run(["objdump", "-d", "--no-show-raw-insn", "-j", ".text", str(binary)], capture_output=True,
                       text=True, check=True)
    return normalized(p.stdout)


def instruction_row(r_ins, c_ins):
    differ = [k for k, (x, y) in enumerate(zip(r_ins, c_ins)) if x != y]
    return check(".text: the same instructions, addresses masked (decision 021)",
                 bool(not differ and len(r_ins) == len(c_ins)), instructions=[len(r_ins), len(c_ins)],
                 differing=len(differ), first=[[k, r_ins[k], c_ins[k]] for k in differ[:10]])


def binary_facts(path):
    """What the control reports of one binary."""
    data = Path(path).read_bytes()
    sections = {m.group(1): int(m.group(2), 16) for line in capture("readelf", "-S", "-W", str(path)).splitlines()
                if (m := SECTION.match(line))}
    return {"sha256": sha256(path), "bytes": len(data),
            "dates": sorted({m.group()[:-1].decode() for m in DATE.finditer(data)}),
            "repository_paths": data.count(str(REPO).encode() + b"/"), "sections": sections}


def control(ref, cand, r_ins, c_ins):
    """The control build's rows for binaries ref and cand, whose normalized .text is r_ins and c_ins."""
    r, c = binary_facts(ref), binary_facts(cand)
    names = sorted(set(r["sections"]) | set(c["sections"]))
    return [instruction_row(r_ins, c_ins),
            check("binaries: SHA-256 and bytes, R and C (report)", None, reference=[r["sha256"], r["bytes"]],
                  candidate=[c["sha256"], c["bytes"]]),
            check("__DATE__ strings, R and C (report)", None, reference=r["dates"], candidate=c["dates"]),
            check(f"source paths under {REPO}, R and C (report)", None, counts=[r["repository_paths"],
                                                                                 c["repository_paths"]]),
            check("sections whose sizes differ, R and C (report)", None,
                  sections={k: [r["sections"].get(k), c["sections"].get(k)] for k in names
                            if r["sections"].get(k) != c["sections"].get(k)})]


# ---------------------------------------------------------------- comparison

def compare(ref_dir, cand_dir, message, h1, changed, help_texts):
    """All asserted and reported rows, and the per-run record. help_texts holds -h's (exit code,
    text) from R's and C's binaries."""
    ref, cand = (json.loads(read(Path(d) / "results.json")) for d in (ref_dir, cand_dir))
    rows = premises(ref, cand, changed)
    rp, cp = ref["provenance"], cand["provenance"]
    rmap, cmap = binaries(rp), binaries(cp)
    crecs = {x["name"]: x for x in cand["runs"]}
    record, threaded, lnl = {}, [], []
    for rec in ref["runs"]:
        name = rec["name"]
        other = crecs.get(name)
        if other is None:
            continue
        if rec["threads"] != 1 or other["threads"] != 1:
            threaded.append(name)
            a, b = export_lnl(Path(ref_dir) / name), export_lnl(Path(cand_dir) / name)
            if a is not None and b is not None:
                lnl.append(abs(a - b) / abs(a))
            continue
        sha = rmap.get(rec.get("binary"))
        kind = "control" if sha is not None and sha == cmap.get(other.get("binary")) else "compared"
        differing, counts, masked_rows, pairs = compare_run(Path(ref_dir) / name, rec, rp["out"], Path(cand_dir) / name,
                                                            other, cp["out"], message and kind == "compared")
        record[name] = {"class": kind, "differences": differing, "stdout_lines": counts, "masked_rows": masked_rows,
                        "w1_pairs": pairs}
    for kind, label in (("compared", "compared runs identical (decision 021)"),
                        ("control", "determinism control: runs by a binary common to both sides identical (stop "
                                    "for Peter)")):
        runs = [n for n, x in record.items() if x["class"] == kind]
        bad = [n for n in runs if record[n]["differences"]]
        rows.append(check(label, not bad, runs=len(runs), differing=bad[:40], count=len(bad)))
    rows.append(check("threaded runs, not compared bitwise (report)", None, count=len(threaded),
                      largest_relative_export_lnl=max(lnl) if lnl else None, with_exports=len(lnl)))
    rows.append(check("per-partition ModelFinder weights and flags masked, rows R and C (report)", None,
                      runs={n: x["masked_rows"] for n, x in record.items() if any(x["masked_rows"])}))
    rows.append(check("W1 pairs removed from C (report)", None,
                      runs={n: x["w1_pairs"] for n, x in record.items() if x["w1_pairs"]}))
    (r_code, r_text), (c_code, c_text) = help_texts
    row = help_check(r_text, c_text, h1 if message else "dropped")
    row["passed"] = bool(row["passed"] and r_code == c_code)
    row["exit_codes"] = [r_code, c_code]
    rows.append(row)
    return rows, record


def provenance(a, ref_dir, cand_dir):
    side = {}
    for label, d in (("reference", ref_dir), ("candidate", cand_dir)):
        res = json.loads(read(Path(d) / "results.json"))
        p = res["provenance"]
        side[label] = {"dir": str(d), "git_commit": p.get("git_commit"), "binary": p.get("binary"),
                       "started_utc": p.get("started_utc"), "finished_utc": p.get("finished_utc"),
                       "runs": len(res["runs"]), "run_wall_s": round(sum(r["wall_s"] or 0 for r in res["runs"]), 1)}
    return {"script": SCRIPT, "command": sys.argv,
            "started_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
            "git_commit": capture(a.git, "rev-parse", "HEAD", cwd=REPO),
            "git_clean": capture(a.git, "status", "--porcelain", cwd=REPO) == "",
            "message": a.message, "h1": a.h1, "python": sys.version, "platform": platform.platform(), **side}


def table(rows):
    lines = ["| Check | Result | Values |", "|---|---|---|"]
    for row in rows:
        verdict = {True: "pass", False: "FAIL", None: "report"}[row["passed"]]
        values = {k: v for k, v in row.items() if k not in ("check", "passed")}
        lines.append(f"| {row['check']} | {verdict} | `{json.dumps(values, default=str)[:600]}` |")
    return lines


def markdown(prov, rows, record):
    r, c = prov["reference"], prov["candidate"]
    lines = ["# CR equivalence", "",
             f"Generated by `{SCRIPT}` on {prov['started_utc']} at commit `{prov['git_commit']}` "
             f"(clean: {prov['git_clean']}); message commit expected: {prov['message']}, H1: {prov['h1']}.", "",
             "| Side | Commit | Binary SHA-256 | Runs | Run time (s) | Started | Finished |", "|---|---|---|---|---|---|---|"]
    for label, s in (("R", r), ("C", c)):
        lines.append(f"| {label} | `{s['git_commit']}` | `{(s['binary'] or {}).get('sha256')}` | {s['runs']} | "
                     f"{s['run_wall_s']} | {s['started_utc']} | {s['finished_utc']} |")
    lines += ["", *table(rows)]
    totals = [sum(x["stdout_lines"][i] for x in record.values()) for i in (0, 1)]
    lines += ["", f"Compared stdout lines: R {totals[0]}, C {totals[1]}, over {len(record)} runs.", ""]
    bad = {n: x for n, x in record.items() if x["differences"]}
    if bad:
        lines += ["## Differences", ""]
        for name, x in list(bad.items())[:50]:
            lines += [f"- `{name}` ({x['class']}): " + "; ".join(x["differences"][:5])]
        lines.append("")
    return "\n".join(lines) + "\n"


def new_directory(path):
    out = Path(path).expanduser().resolve()
    if out.exists() or out.is_relative_to(REPO):
        sys.exit(f"{out}: needs a new directory outside the repository")
    return out


def finish(rows, out):
    failed = [row["check"] for row in rows if row["passed"] is False]
    for row in rows:
        print(f"  {row['check']}: {({True: 'pass', False: 'FAIL', None: 'report'})[row['passed']]}")
    print(f"{len(failed)} asserted rows failed; wrote {out / 'report.md'}")
    sys.exit(1 if failed else 0)


def cmd_compare(a):
    out = new_directory(a.out)
    if bool(a.message) != bool(a.h1):
        sys.exit("--message and --h1 go together")
    ref_dir, cand_dir = (Path(d).expanduser().resolve() for d in (a.reference, a.candidate))
    prov = provenance(a, ref_dir, cand_dir)
    if not prov["git_clean"] and not a.allow_dirty:
        sys.exit(f"the repository is not clean ({prov['git_commit']}); commit first or pass --allow-dirty")
    out.mkdir(parents=True)
    changed = changed_files(a.git, prov["reference"]["git_commit"], prov["candidate"]["git_commit"])
    help_texts = [help_text(prov[s]["binary"]["path"], out / f"help-{s}") for s in ("reference", "candidate")]
    rows, record = compare(ref_dir, cand_dir, a.message, a.h1, changed, help_texts)
    prov["reference"]["binary"]["sha256_now"] = sha256(prov["reference"]["binary"]["path"])
    prov["candidate"]["binary"]["sha256_now"] = sha256(prov["candidate"]["binary"]["path"])
    prov["finished_utc"] = datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")
    write(out / "results.json", json.dumps({"provenance": prov, "rows": rows, "runs": record}, indent=1, default=str))
    write(out / "report.md", markdown(prov, rows, record))
    finish(rows, out)


def cmd_control(a):
    out = new_directory(a.out)
    ref, cand = (Path(b).expanduser().resolve() for b in (a.reference, a.candidate))
    utc = lambda: datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")  # noqa: E731
    prov = {"script": SCRIPT, "command": sys.argv, "started_utc": utc(),
            "git_commit": capture(a.git, "rev-parse", "HEAD", cwd=REPO),
            "git_clean": capture(a.git, "status", "--porcelain", cwd=REPO) == "",
            "objdump": capture("objdump", "--version").split("\n")[0], "python": sys.version,
            "platform": platform.platform()}
    if not prov["git_clean"] and not a.allow_dirty:
        sys.exit(f"the repository is not clean ({prov['git_commit']}); commit first or pass --allow-dirty")
    out.mkdir(parents=True)
    rows = control(ref, cand, instructions(ref), instructions(cand))
    prov["finished_utc"] = utc()
    write(out / "results.json", json.dumps({"provenance": prov, "rows": rows}, indent=1, default=str))
    write(out / "report.md", "\n".join(["# CR control build", "",
                                         f"Generated by `{SCRIPT}` on {prov['started_utc']} at commit "
                                         f"`{prov['git_commit']}` (clean: {prov['git_clean']}); reference `{ref}`, "
                                         f"candidate `{cand}`.", "", *table(rows)]) + "\n")
    finish(rows, out)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="command", required=True)
    p = sub.add_parser("compare", help="compare a candidate suite with the reference suite")
    p.add_argument("--reference", required=True, help="nqcchecks.py output made by the gate binary")
    p.add_argument("--candidate", required=True, help="nqcchecks.py output made by the candidate binary")
    p.add_argument("--out", required=True, help="new directory outside the repository")
    p.add_argument("--message", action="store_true", help="the candidate holds the message commit")
    p.add_argument("--h1", choices=("made", "dropped"), help="whether the message commit made the help fix H1")
    p.add_argument("--git", default="git", help="git executable (git.exe under WSL)")
    p.add_argument("--allow-dirty", action="store_true")
    p = sub.add_parser("control", help="check a fresh build of tested C++ against the tested binary")
    p.add_argument("--reference", required=True, help="the tested binary")
    p.add_argument("--candidate", required=True, help="the fresh build")
    p.add_argument("--out", required=True, help="new directory outside the repository")
    p.add_argument("--git", default="git", help="git executable (git.exe under WSL)")
    p.add_argument("--allow-dirty", action="store_true")
    a = ap.parse_args()
    {"compare": cmd_compare, "control": cmd_control}[a.command](a)


if __name__ == "__main__":
    main()
