"""S7 step 2 (decision 048; CODE_PLAN.md section 4, S7): Muscle5 realignment of the deposit's 6,769 loci.

  python test_scripts/fixedeq/s7/realign.py plan --tar TAR --shards K --cores N --model A,B --speedup S [--out DIR]
      [--threads-large K --large-cost C] --git git
  python test_scripts/fixedeq/s7/realign.py run --tar TAR --muscle BIN --out RUNDIR [--shard I --shards K]
      [--cores N] [--threads-small 1 --threads-large 8 --large-cost 2e11] [--loci a,b] --git git
  python test_scripts/fixedeq/s7/realign.py collect --out RUNDIR --git git [--tarball]
  python test_scripts/fixedeq/s7/realign.py compare --a RUNDIR --b RUNDIR --git git

Each sequence keeps only the 20 amino-acid letters (gaps, X, ?, *, . and ! removed; Peter, 2026-12-17), in
the raw file's order, and Muscle5 aligns them with `-align` at its defaults; the output is written in the raw
taxon order, after checking that each row, ungapped, is its input. A locus's cost is the dynamic-programming
area of all its sequence pairs, sum over pairs i < j of L_i L_j. `run` gives a locus `--threads-large` threads
when its cost is at least `--large-cost`, else `--threads-small`, from a pool of `--cores`; loci start heaviest
first. Shards are balanced by cost (longest processing time first), the same from every shard's job. `run`
resumes: a locus with an aligned file is skipped. Per locus it logs wall and CPU seconds and peak memory
(log/shard-I-of-K.jsonl). `plan` projects each shard's time from a model seconds = A * cost ** B at one thread
(fitted from timed runs), dividing a large locus's time by its measured speedup. `collect` checks that every
locus is aligned once and reports cost and failures; `compare` scores two runs' common loci by total column
(TC) and sum-of-pairs (SP) agreement.
"""
import argparse
import datetime
import json
import os
import tarfile
import threading
import time
from pathlib import Path, PurePosixPath
import subprocess
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
for _p in ("", "regression", "nqc", "sim"):
    sys.path.insert(0, str(HERE.parent / _p))
sys.path.insert(0, str(HERE))
from regress import REPO, sha256, write  # noqa: E402
from nqcchecks import check  # noqa: E402
import common  # noqa: E402
import orthomam  # noqa: E402

SCRIPT = Path(__file__).resolve().relative_to(REPO).as_posix()
RUNS = Path("~/iqtree3-runs/s7")
TAR_SHA256 = "1c46b540f6c5c80eca2b049f0c7ef606c58a726056c3f431ef4fca5838a49a2c"   # fetch.json, 2026-12-17
MUSCLE = {   # GitHub release binaries, downloaded 2026-12-17
    "318abeb951d786a3e2532714cc81ad3b3d8f79a2b517dc31316eeb5b694db2bc": "5.3 (muscle-linux-x86.v5.3)",
    "2bd82928a5cc72b5086b60928a3a820a0ce066ca9fbc0fecd1543eebca981e76": "5.1 (muscle5.1.linux_intel64)",
}
KEEP = set(orthomam.AMINO)


def strip(seq):
    """The 20 amino-acid letters of a sequence, upper-cased, in order."""
    return bytes(c for c in seq.upper() if c in KEEP)


def pair_cost(lengths):
    s = sum(lengths)
    return (s * s - sum(n * n for n in lengths)) // 2


def read_loci(tar_path, wanted=None):
    """{locus: (set, [(name, stripped sequence)])} from the deposit's archive, in archive order."""
    if sha256(tar_path) != TAR_SHA256:
        sys.exit(f"{tar_path}: SHA-256 is not the deposit's {TAR_SHA256}")
    out = {}
    with tarfile.open(tar_path, "r:gz") as tar:
        for m in tar:
            if not (m.isfile() and m.name.endswith(".aln")) or orthomam.unsafe(m):
                continue
            locus = PurePosixPath(m.name).stem
            if wanted is not None and locus not in wanted:
                continue
            kind = locus.split("_")[0]
            out[locus] = (kind, [(n, strip(s)) for n, s in orthomam.parse_fasta(tar.extractfile(m).read())])
    return out


def shards(costs, k):
    """{locus: shard index from 1}: longest processing time first, ties by name."""
    load, where = [0] * k, {}
    for locus in sorted(costs, key=lambda x: (-costs[x], x)):
        i = min(range(k), key=lambda j: (load[j], j))
        load[i] += costs[locus]
        where[locus] = i + 1
    return where


def write_fasta(path, records):
    part = path.with_name(path.name + ".part")
    part.write_text("".join(f">{n}\n{s.decode('ascii')}\n" for n, s in records), encoding="ascii", newline="\n")
    part.rename(path)


def checked_alignment(records, aligned):
    """The aligned rows in the input's order, empty inputs as all-gap rows; raises unless every row, ungapped,
    is its input and all rows have one length."""
    got = dict(orthomam.parse_fasta(aligned))
    filled = [n for n, s in records if s]
    if sorted(got) != sorted(filled):
        raise ValueError("Muscle5's names are not its input's")
    width = {len(s) for s in got.values()}
    if len(width) != 1:
        raise ValueError("rows of unequal length")
    (w,) = width
    out = []
    for n, s in records:
        row = got.get(n, b"-" * w)
        if row.replace(b"-", b"") != s:
            raise ValueError(f"{n}: residues changed")
        out.append((n, row))
    return out


class Pool:
    """Cores handed out to loci, several at a time."""

    def __init__(self, n):
        self.free, self.cond = n, threading.Condition()

    def take(self, k):
        with self.cond:
            self.cond.wait_for(lambda: self.free >= k)
            self.free -= k

    def give(self, k):
        with self.cond:
            self.free += k
            self.cond.notify_all()


def align_one(muscle, locus, records, threads, rundir):
    """Run Muscle5 on one locus; returns its log record."""
    inp, final = rundir / "input" / f"{locus}.fa", rundir / "aligned" / f"{locus}.afa"
    raw_out, err = rundir / "work" / f"{locus}.afa", rundir / "work" / f"{locus}.stderr"
    filled = [(n, s) for n, s in records if s]
    write_fasta(inp, filled)
    rec = {"locus": locus, "sequences": len(filled), "cost": pair_cost([len(s) for _, s in filled]),
           "threads": threads, "started_utc": datetime.datetime.now(datetime.timezone.utc).isoformat()}
    t0 = time.monotonic()
    with open(err, "wb") as fe:
        p = subprocess.Popen([str(muscle), "-align", str(inp), "-output", str(raw_out), "-threads", str(threads)],
                             stdout=subprocess.DEVNULL, stderr=fe)
        _, status, ru = os.wait4(p.pid, 0)
    rec.update(seconds=round(time.monotonic() - t0, 3), cpu_seconds=round(ru.ru_utime + ru.ru_stime, 3),
               max_rss_mb=round(ru.ru_maxrss / 1024, 1), exit_code=os.waitstatus_to_exitcode(status))
    try:
        if rec["exit_code"] != 0:
            raise ValueError(f"Muscle5 exit code {rec['exit_code']}")
        rows = checked_alignment(records, raw_out.read_bytes())
        write_fasta(final, rows)
        rec.update(status="done", columns=len(rows[0][1]))
        raw_out.unlink()
        err.unlink()
    except (ValueError, OSError) as e:
        tail = err.read_bytes()[-2000:].decode("ascii", "replace") if err.exists() else ""
        rec.update(status="failed", error=str(e), stderr_tail=tail)
    return rec


def cmd_run(a):
    prov = common.provenance(a, SCRIPT, "run", "realignment shard", shard=a.shard, shards=a.shards)
    rundir = Path(a.out).expanduser().resolve()
    if rundir.is_relative_to(REPO):
        sys.exit("run directories stay outside the repository")
    muscle = Path(a.muscle).expanduser().resolve()
    digest = sha256(muscle)
    if digest not in MUSCLE:
        sys.exit(f"{muscle}: SHA-256 {digest} is not a recorded Muscle5 release ({sorted(MUSCLE.values())})")
    version = subprocess.run([str(muscle), "-version"], capture_output=True, text=True).stdout.strip()
    cores = a.cores or int(os.environ.get("SLURM_CPUS_PER_TASK", 0)) or os.cpu_count()
    for d in ("input", "aligned", "work", "log"):
        (rundir / d).mkdir(parents=True, exist_ok=True)
    wanted = set(a.loci.split(",")) if a.loci else None
    loci = read_loci(Path(a.tar).expanduser().resolve(), wanted)
    costs = {x: pair_cost([len(s) for _, s in recs if s]) for x, (_, recs) in loci.items()}
    where = shards(costs, a.shards)
    mine = sorted((x for x in loci if where[x] == a.shard), key=lambda x: (-costs[x], x))
    todo = [x for x in mine if not (rundir / "aligned" / f"{x}.afa").exists()]
    prov.update(muscle=str(muscle), muscle_sha256=digest, muscle_release=MUSCLE[digest], muscle_version=version,
                cores=cores, threads_small=a.threads_small, threads_large=a.threads_large, large_cost=a.large_cost,
                loci_in_shard=len(mine), loci_to_do=len(todo), shard_cost=sum(costs[x] for x in mine))
    with open(rundir / "provenance.jsonl", "a", encoding="utf-8") as fh:
        fh.write(json.dumps(prov) + "\n")
    log, lock, pool, workers = rundir / "log" / f"shard-{a.shard}-of-{a.shards}.jsonl", threading.Lock(), Pool(cores), []
    print(f"shard {a.shard} of {a.shards}: {len(todo)} of {len(mine)} loci to align on {cores} cores, {version}",
          flush=True)

    def work(locus, k):
        try:
            rec = align_one(muscle, locus, loci[locus][1], k, rundir)
        except Exception as e:      # a worker never dies silently
            rec = {"locus": locus, "threads": k, "status": "failed", "error": repr(e)}
        finally:
            pool.give(k)
        with lock, open(log, "a", encoding="utf-8") as fh:
            fh.write(json.dumps(rec) + "\n")
        print(f"{rec['status']} {locus} {rec.get('seconds')} s at {k} threads", flush=True)

    for locus in todo:
        k = min(cores, a.threads_large if costs[locus] >= a.large_cost else a.threads_small)
        pool.take(k)
        t = threading.Thread(target=work, args=(locus, k))
        t.start()
        workers.append(t)
    for t in workers:
        t.join()
    failed = [json.loads(line)["locus"] for line in log.read_text(encoding="utf-8").splitlines()
              if json.loads(line)["status"] != "done"] if log.exists() else []
    print(f"shard {a.shard} finished; {len(failed)} failed log records")
    sys.exit(1 if failed else 0)


def log_records(rundir):
    recs = {}
    for f in sorted((rundir / "log").glob("shard-*.jsonl")):
        for line in f.read_text(encoding="utf-8").splitlines():
            r = json.loads(line)
            recs[r["locus"]] = r     # the last record of a locus wins (a rerun after a failure)
    return recs


def cmd_collect(a):
    rundir = Path(a.out).expanduser().resolve()
    prov = common.provenance(a, SCRIPT, "collect", "realignment check")
    stamp = datetime.datetime.fromisoformat(prov["started_utc"]).strftime("%Y%m%dT%H%M%SZ")
    out = common.new_out(rundir / f"collect-{stamp}", prov)
    recs = log_records(rundir)
    done = {x for x, r in recs.items() if r["status"] == "done"}
    files = {p.stem for p in (rundir / "aligned").glob("*.afa")}
    expected = {f"{k}_{i}" for k, n in (("train", 1000), ("test", 5769)) for i in range(1, n + 1)}
    bad = []
    for x in sorted(files):
        try:
            rows = orthomam.parse_fasta((rundir / "aligned" / f"{x}.afa").read_bytes())
            given = dict(orthomam.parse_fasta((rundir / "input" / f"{x}.fa").read_bytes()))
            if len({len(s) for _, s in rows}) != 1 or any(s.replace(b"-", b"") != given.get(n, b"")
                                                         for n, s in rows if s.strip(b"-")):
                bad.append(x)
        except (ValueError, OSError):
            bad.append(x)
    d = [r for x, r in recs.items() if x in done]
    cpu = sum(r["cpu_seconds"] for r in d) / 3600
    rows = [check("every one of the 6,769 loci has an aligned file", files == expected,
                  missing=len(expected - files), extra=sorted(files - expected)[:20]),
            check("every aligned file's rows have one length and, ungapped, equal their input", not bad,
                  failing=bad[:20]),
            check("every aligned file has a 'done' log record", files <= done, without=sorted(files - done)[:20]),
            check("failed log records (last record per locus)", None,
                  failed=[(x, r.get("error")) for x, r in recs.items() if r["status"] != "done"][:20]),
            check("cost", None, cpu_hours=round(cpu, 2),
                  core_hours_allotted=round(sum(r["seconds"] * r["threads"] for r in d) / 3600, 2),
                  longest=sorted(((r["seconds"], x, r["threads"]) for x, r in recs.items() if x in done),
                                 reverse=True)[:10],
                  max_rss_mb=max((r["max_rss_mb"] for r in d), default=None))]
    if a.tarball and not bad and files == expected:
        with tarfile.open(out / "aligned.tar.gz", "w:gz") as tar:
            for x in sorted(files):
                tar.add(rundir / "aligned" / f"{x}.afa", arcname=f"aligned/{x}.afa")
        rows.append(check("aligned.tar.gz written", None, sha256=sha256(out / "aligned.tar.gz")))
    common.finish(out, prov, "S7 realignment check", rows)


def plan_shards(costs, k, model, cores, small, large, large_cost, speedup):
    """Each shard's projected hours: its loci's core-seconds over the cores, and its longest locus's wall time.
    A large locus runs `speedup` times faster than at one thread on `large` cores; a small one at one thread."""
    a, b = model
    where = shards(costs, k)
    out = []
    for i in range(1, k + 1):
        mine = [x for x in costs if where[x] == i]
        wall = {x: a * costs[x] ** b / (speedup if costs[x] >= large_cost else 1) for x in mine}
        core = sum(wall[x] * (large if costs[x] >= large_cost else small) for x in mine)
        out.append({"shard": i, "loci": len(mine), "large": sum(1 for x in mine if costs[x] >= large_cost),
                    "core_hours": core / 3600, "spread_hours": core / cores / 3600,
                    "longest_hours": max(wall.values()) / 3600 if mine else 0.0})
    return out


def cmd_plan(a):
    prov = common.provenance(a, SCRIPT, "plan", "realignment projection")
    loci = read_loci(Path(a.tar).expanduser().resolve())
    costs = {x: pair_cost([len(s) for _, s in recs if s]) for x, (_, recs) in loci.items()}
    model = tuple(float(v) for v in a.model.split(","))
    rows = plan_shards(costs, a.shards, model, a.cores, a.threads_small, a.threads_large, a.large_cost, a.speedup)
    heavy = sorted(costs, key=lambda x: -costs[x])[:10]
    out = common.new_out(a.out, prov, runs=RUNS)
    write(out / "costs.tsv", "locus\tsequences\tcost\n" + "".join(
        f"{x}\t{sum(1 for _, s in loci[x][1] if s)}\t{costs[x]}\n" for x in sorted(costs)))
    common.finish(out, prov, "S7 realignment projection", [
        check("projection per shard (hours; model seconds = A cost^B at one thread)", None, model=model,
              cores=a.cores, shards=rows),
        check("cost quantiles (0, 50, 90, 99, 99.9, 100%)", None,
              quantiles=[float(np.percentile(list(costs.values()), q)) for q in (0, 50, 90, 99, 99.9, 100)],
              large=sum(1 for c in costs.values() if c >= a.large_cost)),
        check("heaviest loci, projected one-thread hours", None,
              loci=[(x, costs[x], round(model[0] * costs[x] ** model[1] / 3600, 2)) for x in heavy])])


def column_ids(rows):
    """Per sequence, the column index of each of its residues."""
    return [np.flatnonzero(np.frombuffer(s, dtype=np.uint8) != ord("-")) for _, s in rows]


def tc_sp(rows_a, rows_b):
    """Total column and sum-of-pairs agreement of alignment b with reference a (same names and residues)."""
    b = dict(rows_b)
    col_a = np.concatenate(column_ids(rows_a))
    col_b = np.concatenate(column_ids([(n, b[n]) for n, _ in rows_a]))
    per_b = np.bincount(col_b)
    order = np.argsort(col_a, kind="stable")
    groups = np.split(order, np.flatnonzero(np.diff(col_a[order])) + 1)
    pairs = shared = same = 0
    for g in groups:
        k = len(g)
        pairs += k * (k - 1) // 2
        vals, counts = np.unique(col_b[g], return_counts=True)
        shared += int(np.sum(counts * (counts - 1) // 2))
        same += int(len(vals) == 1 and per_b[vals[0]] == k)
    return {"tc": same / len(groups), "sp": shared / pairs if pairs else 1.0}


def cmd_compare(a):
    prov = common.provenance(a, SCRIPT, "compare", "alignment comparison")
    da, db = Path(a.a).expanduser() / "aligned", Path(a.b).expanduser() / "aligned"
    common_loci = sorted({p.stem for p in da.glob("*.afa")} & {p.stem for p in db.glob("*.afa")})
    out = common.new_out(a.out, prov, runs=RUNS)
    res = []
    for x in common_loci:
        ra = orthomam.parse_fasta((da / f"{x}.afa").read_bytes())
        rb = orthomam.parse_fasta((db / f"{x}.afa").read_bytes())
        r = {"locus": x, "identical": ra == rb, **tc_sp(ra, rb), "columns": [len(ra[0][1]), len(rb[0][1])]}
        res.append(r)
        print(json.dumps(r), flush=True)
    common.finish(out, prov, "S7 alignment comparison", [check("per locus: identical, TC, SP of b against a", None,
                                                                a=str(a.a), b=str(a.b), loci=res)])


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="step", required=True)
    p = sub.add_parser("plan")
    r = sub.add_parser("run")
    c = sub.add_parser("collect")
    m = sub.add_parser("compare")
    for q in (p, r):
        q.add_argument("--tar", required=True, help="the deposit's orthomam.tar.gz")
        q.add_argument("--shards", type=int, default=1)
        q.add_argument("--threads-small", type=int, default=1)
        q.add_argument("--threads-large", type=int, default=8)
        q.add_argument("--large-cost", type=float, default=2e11)
    p.add_argument("--cores", type=int, required=True)
    p.add_argument("--model", required=True, help="A,B: one-thread seconds = A * cost ** B")
    p.add_argument("--speedup", type=float, required=True, help="a large locus's speedup at --threads-large")
    r.add_argument("--muscle", required=True)
    r.add_argument("--shard", type=int, default=1)
    r.add_argument("--cores", type=int)
    r.add_argument("--loci", help="comma-separated loci (tests and timing only)")
    c.add_argument("--tarball", action="store_true")
    m.add_argument("--a", required=True)
    m.add_argument("--b", required=True)
    for q in (r, c):
        q.add_argument("--out", required=True, help="the run directory, outside the repository")
    for q in (p, m):
        q.add_argument("--out", help="new directory outside the repository (default under ~/iqtree3-runs/s7/)")
    for q in (p, r, c, m):
        q.add_argument("--git", default="git")
        q.add_argument("--allow-dirty", action="store_true")
    a = ap.parse_args()
    {"plan": cmd_plan, "run": cmd_run, "collect": cmd_collect, "compare": cmd_compare}[a.step](a)


if __name__ == "__main__":
    main()
