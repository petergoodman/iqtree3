"""SIM-2's analysis, run as `sim2.py analyze` (CODE_PLAN.md 3.8, "SIM-2's plan" and "SIM-2's seeded GTR20 arm";
archive SIM2_plan_2026-11-19.md, "Estimands and summaries"; decisions 021, 039, 041, 045, 046). It reads the
collected records of the five shards (--main) and of the seeded GTR20 arm (--seeded), each a collect tarball or a
run directory, and runs no IQ-TREE: the estimands are in the phase records.

Rows (report.md): the designs; the job-start rows; dataset copies across shards; decision 021's seeded rows (dataset
identity, frequencies, the fixed Tyr-Val), whose failure withholds cell D for Peter; the R0 training lnL row; the
per-phase rows re-collected; failures (039); the GTR20 rate metrics rebuilt against the recorded ones (021).
Summaries (analysis.md, cells.tsv, fits.tsv): per cell at P and B, mean, SD and their MCSEs; reference
distributions and power (041); data needs; paired arms; masking with the seeded arm primary; stopping (P against B).
Figures (figures/, PDF and SVG) are drawn by sim2_figures.py.
"""
import hashlib
import json
import math
import tarfile
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from scipy.stats import norm

import common
import pipeline as pl
import sim2
import sim2_gtr20
from nqcchecks import check
from oracle import chart
from regress import sha256, write

BOOT_SEED, BOOT_N = 20261125, 2000   # the MCSE bootstraps over replicates (seeded per sample size)
RECON_TOL = 1e-9                     # 021: GTR20 rate metrics rebuilt against the recorded ones
Z95 = float(norm.ppf(0.95))
POWER_LINE, RMS_LINE = 0.8, math.log(1.25)   # the plan's data-needs lines
SIZES = (30, 100, 300, 1000)
QUINTILE_KEYS = ("log_error_rms_by_flux_quintile", "pair_sum_log_error_by_quintile",
                 "direction_share_error_by_quintile")
RATE_KEYS = ("log_error_rms", "log_error_max", "twofold", "tenfold", "log_error_rms_flux_weighted")
METRIC_KEYS = ("C_fit", "C_truth", "C_error") + RATE_KEYS + ("net_flux_error_max", "net_flux_error_rms",
                                                              "heldout_difference", "training_excess")
NOFLOOR = ("log_error_rms", "log_error_max", "twofold", "tenfold", "log_error_rms_flux_weighted",
           "log_error_rms_by_flux_quintile", "pair_sum_log_error_by_quintile")
# arms pair every numeric estimand both fits have, except the task's keys and the reference's C; B's lnL only where
# the arm fits A's own data (F, H), and never G's training excess, which is on G's own tree and nuisances
NOT_PAIRED = {"genes", "taxa", "replicate", "s", "C_truth"}
SAME_DATA = ("F", "H")
FIXED_ROW = "seeded GTR20: the fixed Tyr-Val"
UNREADABLE_ROW = "seeded GTR20: the checkpoint's rates can be read"
SHORTFALLS = [
    "Known limits: CODE_PLAN.md section 4, SIM-2 (stage B 'highest found' unless certified; G conditional on IQ-TREE's "
    "Level 2 nuisances; GTR20 convergence checked on a relaxed subset; risk 30's default-seed arm; no discordance; "
    "n = 10 at 300 genes misses the null MCSE target by 3%; multi-thread fits not bitwise reproducible; "
    "--init-model under linked -q first run by the smoke run; CLOAK's rule carries over only column rarity).",
    "The seeded arm's shortfalls: CODE_PLAN.md section 4, SIM-2 3d (a different start and scale of free rates; a "
    "rate at the raised floor held there; Tyr-Val weakly identified, so free rates drift to the ceiling; p = 0.05 "
    "departs from the rule set before the calibration; the seed's reach shown by printed lines and checkpoints).",
    "P's last-round gain is not recorded (stdout is collected only for failed phases; Peter, 2026-11-25): P's ending "
    "rule and B's gain over P show how far P stopped short.",
    "The certified subset was not run (sim2.CERTIFY false; CODE_PLAN.md 3.8).",
    "Failed calibration variants, smoke runs and checks: CODE_PLAN.md 3.8 (laptop work; the seeded arm's laptop runs) "
    "and CHANGELOG.md, 2026-11-19 to 2026-11-25.",
]


# ---------------------------------------------------------------- inputs

class Run:
    """A run's JSON files by path relative to the run directory, from a collect tarball or a directory, with every
    file name (logs included) and the run's hash: the tarball's SHA-256, or a directory's design.json's."""

    def __init__(self, path):
        self.path = Path(path).expanduser().resolve()
        self.files, self.names = {}, set()
        if self.path.is_file():
            self.kind, self.sha256 = "tarball", sha256(self.path)
            with tarfile.open(self.path) as tar:
                for m in tar.getmembers():
                    if m.isfile():
                        self.names.add(m.name)
                        if m.name.endswith(".json"):
                            self.files[m.name] = tar.extractfile(m).read()
        else:
            self.kind = "directory"
            for p in self.path.rglob("*"):
                if p.is_file():
                    rel = p.relative_to(self.path).as_posix()
                    self.names.add(rel)
                    if p.suffix == ".json":
                        self.files[rel] = p.read_bytes()
            self.sha256 = None
        if "design.json" not in self.files:
            raise ValueError(f"{self.path}: no design.json")
        self.design = json.loads(self.files["design.json"])
        self.design_sha256 = hashlib.sha256(self.files["design.json"]).hexdigest()
        self._cache = {}

    def json(self, rel):
        if rel not in self._cache:
            b = self.files.get(rel)
            self._cache[rel] = None if b is None else json.loads(b)
        return self._cache[rel]

    def describe(self):
        return {"path": str(self.path), "kind": self.kind, "sha256": self.sha256, "design_sha256": self.design_sha256}


def phase_record(run, task_id, phase):
    k = run.design["assignment"][task_id]
    return run.json(f"shard-{k}/tasks/{task_id}/{phase}/record.json")


def dataset_copies(run, did):
    """Every shard's data.json and record.json of dataset did, by shard."""
    out = {}
    for k in range(1, run.design["shards"] + 1):
        man = run.json(f"shard-{k}/data/{did}/data.json")
        if man is not None:
            out[k] = (man, run.json(f"shard-{k}/data/{did}/record.json"))
    return out


def identity(man):
    """What 021's identity row compares: the genes' SHA-256 and, for a derived dataset, its files' hashes and the
    masking curve's."""
    return {"genes": [g.get("sha256") for g in man.get("genes", [])], "files": man.get("files") if man.get("source")
            else None, "curve_sha256": (man.get("masking") or {}).get("curve_sha256")}


# ---------------------------------------------------------------- per-fit rows

def truth_label(truth):
    return sim2.ds_label(truth)


def arm_of(task, seeded):
    return "NQC" if task["method"] == "nqc" else "seeded" if seeded else "default seed"


def floor_drop(exchangeabilities):
    """The pairs IQ-TREE's GTR20 holds at its floor (exchangeability <= pipeline.FLOOR_HELD), as a symmetric mask."""
    drop = np.zeros((20, 20), dtype=bool)
    drop[np.triu_indices(20, 1)] = np.asarray(exchangeabilities, dtype=float) <= pl.FLOOR_HELD
    return drop | drop.T


def rate_summary(Qh, Qt, pi, pi_fit=None, drop=None):
    """pipeline.rate_metrics' per-rate and pair-sum summaries with the pairs in drop (both rates of each) left out;
    quintiles keep their membership over all rates, so a quintile's value covers its kept rates (None if none).
    With drop None it equals rate_metrics' values bitwise."""
    pi = np.asarray(pi, dtype=float)
    pi_fit = pi if pi_fit is None else np.asarray(pi_fit, dtype=float)
    n = len(pi)
    off, iu = ~np.eye(n, dtype=bool), np.triu_indices(n, 1)
    F, Fh = pi[:, None] * Qt, pi_fit[:, None] * Qh
    e, f = np.log(Qh[off] / Qt[off]), F[off]
    S, Sh = (F + F.T)[iu], (Fh + Fh.T)[iu]
    pair_error = np.log(Sh / S)
    keep_r = np.ones(e.size, bool) if drop is None else ~drop[off]
    keep_p = np.ones(S.size, bool) if drop is None else ~drop[iu]

    def rms(v):
        return float(np.sqrt(np.mean(v ** 2))) if v.size else None

    by_flux = np.array_split(np.argsort(-f, kind="stable"), 5)
    by_pair = np.array_split(np.argsort(-S, kind="stable"), 5)
    ek, fk = e[keep_r], f[keep_r]
    return {"log_error_rms": rms(ek), "log_error_max": float(np.max(np.abs(ek))) if ek.size else None,
            "twofold": int(np.sum(np.abs(ek) > np.log(2))), "tenfold": int(np.sum(np.abs(ek) > np.log(10))),
            "log_error_rms_by_flux_quintile": [rms(e[k][keep_r[k]]) for k in by_flux],
            "log_error_rms_flux_weighted": float(np.sqrt(fk @ ek ** 2 / fk.sum())) if ek.size else None,
            "pair_sum_log_error_by_quintile": [rms(pair_error[k][keep_p[k]]) for k in by_pair]}


def flatten(d, keys=METRIC_KEYS, quintiles=QUINTILE_KEYS, suffix=""):
    out = {f"{k}{suffix}": d.get(k) for k in keys if k in d}
    for k in quintiles:
        if d.get(k) is not None:
            out.update({f"{k}{suffix}_q{q}": v for q, v in enumerate(d[k], start=1)})
    return out


class Truths:
    """Each at-target truth's Q at pi*, built once (truth.qmat is not collected)."""

    def __init__(self):
        self.cache = {}

    def __call__(self, name, pi):
        key = (name, tuple(pi))
        if key not in self.cache:
            self.cache[key] = pl.truth(name, np.asarray(pi, dtype=float))[0]
        return self.cache[key]


def gtr20_rebuilt(metrics, Qt, pi):
    """A GTR20 metrics record's rate metrics rebuilt from its exchangeabilities and frequencies, as sim2.metrics
    scored them ('fitted' at the fitted frequencies, 'replaced' at pi*): the largest absolute difference from the
    recorded values over every scalar (021's reconstruction row), and the floor-held split."""
    R = np.zeros((20, 20))
    R[np.triu_indices(20, 1)] = metrics["exchangeabilities"]
    R = R + R.T
    drop = floor_drop(metrics["exchangeabilities"])
    out, worst = {}, 0.0
    for stage, freq in (("fitted", np.asarray(metrics["frequencies"])), ("replaced", np.asarray(pi))):
        Qh = chart.reversible_seed(R, freq)
        full = pl.rate_metrics(Qh, Qt, pi, freq)
        for k, v in full.items():
            got = metrics[stage].get(k)
            a = np.atleast_1d(np.asarray(v, float))
            b = np.atleast_1d(np.asarray(np.nan if got is None else got, float))
            d = np.abs(a - b) if a.shape == b.shape else np.array([math.inf])
            worst = max(worst, float(d.max()) if np.all(np.isfinite(d)) else math.inf)   # a missing value fails
        out[stage] = rate_summary(Qh, Qt, pi, freq, drop)
    return out, worst, int(drop[np.triu_indices(20, 1)].sum())


def fit_rows(run, seeded, truths, truth_lnl):
    """One row per task and stage (NQC: P and B; GTR20: fitted and replaced) with the task's keys, its phases'
    status and every estimand; and the reconstruction differences of its GTR20 metrics."""
    rows, recon = [], []
    for t in run.design["tasks"]:
        ds = run.design["datasets"][t["dataset"]]
        keys = {"id": t["id"], "cell": t["cell"], "method": t["method"], "arm": arm_of(t, seeded),
                "truth": truth_label(ds["truth"]), "genes": ds["genes"], "taxa": t["taxa"],
                "replicate": ds["replicate"], "s": ds.get("s"), "init": t.get("init"), "relaxed": t["relaxed"],
                "level2": t["level2"], "dataset": t["dataset"]}
        recs = {p["name"]: phase_record(run, t["id"], p["name"]) for p in t["phases"]}
        status = {f"status_{k}": (r or {}).get("status", "missing") for k, r in recs.items()}
        met = (recs.get("metrics") or {}).get("record") if (recs.get("metrics") or {}).get("status") == "done" \
            else None
        if t["method"] == "nqc":
            p = (recs.get("P") or {}).get("record") or {}
            b = (recs.get("B") or {}).get("record") if (recs.get("B") or {}).get("status") == "done" else None
            ob = p.get("outside_box") or {}
            p_extra = {"ended_by": p.get("ended_by"), "rounds": p.get("rounds"), "evaluations": p.get("evaluations"),
                       "wall_h": hours(p.get("wall_s")), "cpu_h": hours(p.get("cpu_s")),
                       "peak_rss_mb": p.get("peak_rss_mb"), "at_cap": p.get("at_cap"),
                       "diagnostic_share": ratio(p.get("diagnostic_evaluations"), p.get("evaluations_key")),
                       "outside_below": len(ob.get("below") or {}), "outside_above": len(ob.get("above") or {}),
                       "start_outside_domain": p.get("start_outside_domain"), "init_reached": p.get("init_reached"),
                       "lnl": b["lnl_p_oracle"] if b else None}
            b_extra = {} if b is None else {
                "lnl": b["lnl_b"], "gain": b["gain"], "iterations": b["iterations"], "stop": b["stop"],
                "pg_max": b["pg_max"], "certificate_residual": b["certificate"]["residual"], "label": b["label"],
                "at_lower": b["at_lower"], "at_upper": b["at_upper"], "b_hours": hours(b["seconds"]),
                "lnl_rise": (b.get("window") or {}).get("lnl_rise"), "c_move": (b.get("window") or {}).get("c_move"),
                "low_flux_move": (b.get("window") or {}).get("low_flux_move"), "rescore_gap": b.get("rescore_gap")}
            for stage, extra in (("P", p_extra), ("B", b_extra)):
                m = (met or {}).get(stage) or {}
                if stage == "B" and b is None:
                    continue
                rows.append({**keys, "stage": stage, **status, **flatten(m), **extra})
            continue
        f = (recs.get("fit") or {}).get("record") or {}
        lnl_t = truth_lnl.get(t["dataset"])
        excess = f["final_lnl"] - lnl_t if f.get("final_lnl") is not None and lnl_t is not None else None
        extra = {"ended_by": f.get("ended_by"), "rounds": f.get("rounds"), "wall_h": hours(f.get("wall_s")),
                 "cpu_h": hours(f.get("cpu_s")), "peak_rss_mb": f.get("peak_rss_mb"), "at_cap": f.get("at_cap"),
                 "final_lnl": f.get("final_lnl")}
        split = {}
        if met is not None:
            free = np.asarray(met["exchangeabilities"][:-1], dtype=float)
            extra.update({"above_99": int(np.sum(free > 0.99 * pl.MAX_RATE)),
                          "at_floor": int(np.sum(free <= pl.FLOOR_HELD)), "largest_free": float(free.max())})
            if ds_at_target(ds):
                pi = target_of(run, t)
                split, worst, pairs = gtr20_rebuilt(met, truths(ds["truth"], pi), pi)
                extra["floor_pairs"] = pairs
                recon.append((t["id"], worst))
        for stage in ("fitted", "replaced"):
            if met is None:
                rows.append({**keys, "stage": stage, **status, **extra})
                continue
            m = dict(met[stage])
            if stage == "fitted":
                m["training_excess"] = excess
            rows.append({**keys, "stage": stage, **status, **flatten(m), **extra,
                         **flatten(split.get(stage, {}), NOFLOOR[:5], NOFLOOR[5:], "_nofloor")})
    return rows, recon


def hours(seconds):
    return None if seconds is None else seconds / 3600


def ratio(a, b):
    return None if a is None or not b else a / b


def ds_at_target(ds):
    return pl.at_target(ds["truth"])


def target_of(run, task):
    """pi* as the dataset's manifest gives it (what sim2.metrics scored at)."""
    k = run.design["assignment"][task["id"]]
    man = run.json(f"shard-{k}/data/{task['dataset']}/data.json")
    text = man["target"] if man else common.target_text()
    return np.array([float(v) for v in text.split(",")])


def truth_lnls(run):
    """The oracle's training lnL at the truth by dataset, from the Level 1 NQC B records (A, D, E, F, H share it per
    dataset; G's is on its own tree and nuisances and is left out)."""
    out = {}
    for t in run.design["tasks"]:
        if t["method"] == "nqc" and not t["level2"]:
            r = phase_record(run, t["id"], "B")
            if r and r.get("status") == "done" and r["record"].get("truth_lnl") is not None:
                out.setdefault(t["dataset"], r["record"]["truth_lnl"])
    return out


# ---------------------------------------------------------------- rows (pass lines and counts)

def design_rows(main, seeded, smoke):
    rows = [check("--main: the run's design.json is this commit's sim2.design", main.files["design.json"].decode()
                  == sim2.design_body(sim2.design(smoke)), **main.describe())]
    if seeded is not None:
        rows.append(check("--seeded: the run's design.json is this commit's sim2_gtr20.design",
                          seeded.files["design.json"].decode() == sim2.design_body(sim2_gtr20.design(smoke)),
                          **seeded.describe()))
    return rows


def run_dirs(run):
    """Every shard's run-N directories, in shard and run number order."""
    found = {tuple(n.split("/")[:2]) for n in run.names
             if n.startswith("shard-") and n.count("/") >= 2 and n.split("/")[1].startswith("run-")}
    return [f"{s}/{r}" for s, r in sorted(found, key=lambda p: (int(p[0][6:]), int(p[1][4:])))]


def stopped_phases(run):
    """Phases a job's stop left unfinished: directories named .partial (a running phase; the next run would rename
    it .interrupted-N), from any collected file inside them."""
    out = set()
    for n in run.names:
        p = n.split("/")
        if n.startswith("shard-") and p[1] == "tasks" and len(p) > 4 and p[3].endswith(".partial"):
            out.add(f"{p[2]}/{p[3].removesuffix('.partial')}")
        elif n.startswith("shard-") and p[1] == "data" and len(p) > 3 and p[2].endswith(".partial"):
            out.add(f"data/{p[2].removesuffix('.partial')}")
    return sorted(out)


def job_start_rows(run, name):
    """021's job-start rows per shard and run (CODE_PLAN 3.8): from run-N/results.json, the rows before the shard's
    phases row; where a job was stopped before writing it, AliSim's from checks/alisim/results.json, the
    cross-machine row recomputed from checks/crossmachine-*/data.json against the committed fixture, and the rest
    passed by inference, since sim2.cmd_run starts no phase after a failed check."""
    rows, fixture = [], json.loads(sim2.FIXTURE.read_text())["genes"] if sim2.FIXTURE.exists() else None
    for rd in run_dirs(run):
        res = run.json(f"{rd}/results.json")
        started = any(n.startswith(f"{rd}/") and n.endswith(".log") for n in run.names)
        if res is not None:
            if res["provenance"].get("skip_checks"):
                rows.append(check(f"{name} {rd}: job-start checks skipped (development run)", None))
                continue
            found = []
            for r in res["results"]:
                if r["check"].startswith("shard ") and r["check"].endswith(": phases"):
                    break
                found.append(r)
            bad = [r["check"] for r in found if r["passed"] is False]
            rows.append(check(f"{name} {rd}: job-start rows (AliSim, pipeline, wiring, cross-machine; 021)",
                              bool(found) and not bad, rows=len(found), failed=bad, source="results.json"))
            continue
        ali = run.json(f"{rd}/checks/alisim/results.json")
        if not any(n.startswith(f"{rd}/checks/") for n in run.names):   # sim2.cmd_run makes checks/ first
            rows.append(check(f"{name} {rd}: no job-start checks (run with --skip-checks, stopped before its "
                              "results.json)", None, phases_started=started))
            continue
        if not started:
            rows.append(check(f"{name} {rd}: job stopped during its checks; no phase ran", None,
                              alisim_results=ali is not None))
            continue
        ali_bad = None if ali is None else [r["check"] for r in ali["results"] if r.get("passed") is False]
        genes = {k: [g["sha256"] for g in (run.json(f"{rd}/checks/crossmachine-{k}/data.json") or {}).get("genes", [])]
                 for k in ("R0", "profiles")}
        rows.append(check(f"{name} {rd}: job-start rows, job stopped before its results.json (021)",
                          ali is not None and not ali_bad and fixture is not None and genes == fixture,
                          alisim_failed=ali_bad, crossmachine_equal=genes == fixture, phases_started=started,
                          pipeline_and_wiring="passed by inference: sim2.cmd_run starts no phase after a failed check"))
    return rows


def copies_rows(run, name):
    """A dataset made in two shards from the same seeds (CODE_PLAN 3.8, Shards): identical copies."""
    differ, shared = [], 0
    for did in run.design["datasets"]:
        cps = dataset_copies(run, did)
        if len(cps) > 1:
            shared += 1
            if len({json.dumps(identity(m), sort_keys=True) for m, _ in cps.values()}) > 1:
                differ.append(did)
    return [check(f"{name}: datasets made in more than one shard are identical (gene and file SHA-256)", not differ,
                  shared=shared, differ=differ)]


def seeded_identity_rows(main, seeded):
    """021's seeded rows in analyze: datasets against round 1's; gtr20f frequencies against round 1's and gtr20pi's
    against pi* at the checkpoint's 10 digits. A seeded fit without metrics (failed or stopped at its cap) leaves
    its frequency row not checkable, counted; a gtr20f fit whose round 1 metrics are missing cannot be shown
    identical, so it fails the row, listed apart from a difference."""
    diff, missing = [], []
    for did in seeded.design["datasets"]:
        mine, theirs = dataset_copies(seeded, did), dataset_copies(main, did)
        if not mine or not theirs:
            missing.append(did)
        elif identity(next(iter(mine.values()))[0]) != identity(next(iter(theirs.values()))[0]):
            diff.append(did)
    pi_text = [f"{v:.10g}" for v in common.target_values()]
    bad_f, bad_pi, unchecked, no_round1, checked = [], [], [], [], 0
    for t in seeded.design["tasks"]:
        r = phase_record(seeded, t["id"], "metrics")
        if not r or r.get("status") != "done":
            unchecked.append(t["id"])
            continue
        mine = [f"{v:.10g}" for v in r["record"]["frequencies"]]
        checked += 1
        if t["method"] == "gtr20pi":
            if mine != pi_text:
                bad_pi.append(t["id"])
            continue
        old = t["id"].removesuffix("-seeded")
        o = phase_record(main, old, "metrics") if old in main.design["assignment"] else None
        if not o or o.get("status") != "done":
            no_round1.append(t["id"])
        elif [f"{v:.10g}" for v in o["record"]["frequencies"]] != mine:
            bad_f.append(t["id"])
    return [check("seeded GTR20 in analyze: datasets against round 1's (gene SHA-256; masked, file hashes and "
                  "curve_sha256; 021)", not diff and not missing, datasets=len(seeded.design["datasets"]),
                  differ=diff, missing=missing),
            check("seeded GTR20 in analyze: gtr20f frequencies against round 1's, gtr20pi's against pi*, at the "
                  "checkpoint's 10 digits (021)", not bad_f and not bad_pi and not no_round1, checked=checked,
                  gtr20f_differ=bad_f, gtr20pi_differ=bad_pi, round1_metrics_missing=no_round1,
                  not_checkable=unchecked)]


def phase_rows(run, name):
    """The per-phase rows (data, B, seeded fits) re-collected and totalled by check: asserted if the phase asserted
    them, except G's "B not below P", which lies outside 021's row (Level 2) and is reported; with the rows, failures
    and flags by cell. Records inside .partial or .interrupted-N directories (a stopped phase) are not read."""
    tally = defaultdict(lambda: {"asserted": 0, "failed": [], "reported": 0, "flagged": 0,
                                 "rows_by_cell": Counter(), "failed_by_cell": Counter(), "flagged_by_cell": Counter()})
    cell_of = {t["id"]: t.get("cell") for t in run.design["tasks"]}
    level2 = {t["id"] for t in run.design["tasks"] if t.get("level2")}
    for rel in sorted(run.files):
        if not rel.startswith("shard-") or not rel.endswith("/record.json") or "/run-" in rel or \
                ".partial/" in rel or ".interrupted-" in rel:
            continue
        rec = run.json(rel)
        parts = rel.split("/")
        task = parts[2] if len(parts) > 3 and parts[1] == "tasks" else None
        cell = cell_of.get(task) or "data"
        for r in rec.get("rows", []):
            label = r["check"] + (" [G: Level 2, outside 021's row]" if task in level2 and "B not below P" in r["check"]
                                  else "")
            e = tally[label]
            e["rows_by_cell"][cell] += 1
            if r["passed"] is None or task in level2:
                e["reported"] += 1
                e["flagged"] += bool(r.get("flagged"))
                e["flagged_by_cell"][cell] += bool(r.get("flagged"))
            else:
                e["asserted"] += 1
                if not r["passed"]:
                    e["failed"].append(task or parts[2])
                    e["failed_by_cell"][cell] += 1
    out = []
    for label, e in sorted(tally.items()):
        passed = None if e["asserted"] == 0 else not e["failed"]
        out.append(check(f"{name} phase rows: {label}", passed, asserted=e["asserted"], failed=e["failed"][:50],
                         n_failed=len(e["failed"]), reported=e["reported"], flagged=e["flagged"],
                         rows_by_cell=dict(e["rows_by_cell"]), failed_by_cell=dict(+e["failed_by_cell"]),
                         flagged_by_cell=dict(+e["flagged_by_cell"])))
    return out


def failure_rows(run, name):
    """039's failures by kind and cell, counted and never rerun; phases without a record (blocked, never started, or
    running when their job stopped: the .partial directories a stopped job leaves, listed, so that a killed job
    cannot shrink a cell unseen); phases interrupted and rerun, and each shard's last run's phases row."""
    kinds, cells, missing = Counter(), defaultdict(Counter), defaultdict(list)
    for t in run.design["tasks"]:
        for p in t["phases"]:
            kind = failure_kind(phase_record(run, t["id"], p["name"]))
            if kind:
                kinds[kind] += 1
                cells[t["cell"]][kind] += 1
                if kind == "missing":
                    missing[t["cell"]].append(f"{t['id']}/{p['name']}")
    interrupted, last = [], {}
    for rd in run_dirs(run):
        res = run.json(f"{rd}/results.json")
        for r in (res or {}).get("results", []):
            if r["check"].startswith("shard ") and r["check"].endswith(": phases"):
                interrupted += r.get("interrupted", [])
                last[rd.split("/")[0]] = {"run": rd.split("/")[1], **{k: r.get(k) for k in
                                                                     ("done", "failed", "blocked", "not_started")}}
    real = {k: v for k, v in kinds.items() if k != "missing"}
    return [check(f"{name}: failures (039), counted, never rerun", None, by_kind=dict(kinds),
                  by_cell={c: dict(v) for c, v in sorted(cells.items())}, failed=sum(real.values())),
            check(f"{name}: phases without a record (blocked, not started, or stopped with their job), by cell", None,
                  n=sum(len(v) for v in missing.values()), by_cell={c: v[:40] for c, v in sorted(missing.items())},
                  stopped_with_job=stopped_phases(run)),
            check(f"{name}: each shard's last run with a phases row, and phases interrupted (rerun, 039)", None,
                  last_run=last, interrupted=sorted(set(interrupted)))]


def failure_kind(r):
    """039's kinds: a phase that raised, a dead phase process, a non-zero exit, a P or fit at its cap, an ASSERT or
    abort, 'Tree logl gets worse', data not matching their manifest; None when done."""
    if r is None:
        return "missing"
    if r.get("status") == "done":
        return None
    if "error" in r:
        return "raised"
    rec = r.get("record")
    if rec is None:
        return "process died"
    for key, kind in (("at_cap", "at cap"), ("assertion_or_abort", "ASSERT or abort"),
                      ("logl_worse", "Tree logl gets worse")):
        if rec.get(key):
            return kind
    if rec.get("exit_code") not in (0, None):
        return "non-zero exit"
    if rec.get("data_match") is False:
        return "data mismatch"
    return "failed"


def d_gate(rows):
    """Whether cell D may be analysed: no failed identity, frequency, fixed-rate or unreadable-checkpoint row."""
    keys = ("seeded GTR20 in analyze", FIXED_ROW, UNREADABLE_ROW)
    return [r["check"] for r in rows if r["passed"] is False and any(k in r["check"] for k in keys)]


def r0_lnl_row(rows):
    """021's R0 row: unmasked gtr20pi training lnL minus the truth's per replicate (IQ-TREE's printed final_lnl
    against the oracle's truth_lnl), the seeded relaxed refit's beside it; reported."""
    pick = {(r["cell"], r["replicate"]): r.get("training_excess") for r in rows
            if r["arm"] == "seeded" and r["method"] == "gtr20pi" and r["truth"] == "R0" and r["s"] is None
            and r["stage"] == "fitted"}
    capped = {k: v for (c, k), v in pick.items() if c == "D"}
    relaxed = {k: v for (c, k), v in pick.items() if c == "Dr"}
    return check("seeded GTR20 in analyze: R0 unmasked gtr20pi training lnL minus the truth's (IQ-TREE's printed "
                 "score against the oracle's; reported, 021)", None, capped=capped, relaxed=relaxed,
                 below_truth=sorted(k for k, v in capped.items() if v is not None and v < 0))


# ---------------------------------------------------------------- summaries

_INDEX = {}


def boot_index(n):
    """BOOT_N resamples of n replicate positions, seeded by (BOOT_SEED, n), so a cell's MCSEs do not depend on
    which other cells exist."""
    if n not in _INDEX:
        _INDEX[n] = np.random.default_rng(np.random.SeedSequence([BOOT_SEED, n])).integers(0, n, size=(BOOT_N, n))
    return _INDEX[n]


def numeric(v):
    return isinstance(v, (int, float)) and not isinstance(v, bool) and math.isfinite(v)


def order(key, stage=None):
    """A sort key for table rows: numbers by value before text, None first; key[stage], a stage, P before B."""
    key = list(key)
    if stage is not None:
        key[stage] = {"P": 0, "B": 1, "fitted": 2, "replaced": 3}.get(key[stage], 9)
    return tuple((0, v, "") if numeric(v) else (1, 0, "" if v is None else str(v)) for v in key)


def summary(values):
    """n, mean, SD (ddof 1), the mean's MCSE (SD/sqrt(n)) and the SD's (a seeded bootstrap over replicates)."""
    x = np.array([v for v in values if numeric(v)], dtype=float)
    if x.size == 0:
        return {"n": 0}
    out = {"n": int(x.size), "mean": float(x.mean())}
    if x.size >= 2:
        sd = float(x.std(ddof=1))
        out.update({"sd": sd, "mcse_mean": sd / math.sqrt(x.size),
                    "mcse_sd": float(x[boot_index(x.size)].std(axis=1, ddof=1).std(ddof=1))})
    return out


GROUP = ("cell", "method", "arm", "truth", "genes", "taxa", "s", "init", "relaxed", "stage")


def cell_summaries(rows):
    """Per cell group and estimand: summary() of numbers, counts of labels (ending rules, stops, B labels)."""
    groups = defaultdict(list)
    for r in rows:
        groups[tuple(r.get(k) for k in GROUP)].append(r)
    out = []
    for key, rs in sorted(groups.items(), key=lambda kv: order(kv[0], len(GROUP) - 1)):
        est = sorted({k for r in rs for k in r if k not in GROUP and k not in ("id", "replicate", "dataset", "level2")
                      and not k.startswith("status_")})
        for k in est:
            vals = [r.get(k) for r in rs]
            if any(isinstance(v, str) for v in vals):
                out.append({**dict(zip(GROUP, key)), "estimand": k, "n": len(vals),
                            "counts": dict(Counter(str(v) for v in vals))})
            elif any(numeric(v) for v in vals):
                out.append({**dict(zip(GROUP, key)), "estimand": k, **summary(vals)})
    return out


def fitted_normal(c):
    """A normal fitted to log C: mean and SD (ddof 1); None below two values."""
    x = np.log(np.asarray([v for v in c if numeric(v) and v > 0], dtype=float))
    return None if x.size < 2 else (float(x.mean()), float(x.std(ddof=1)))


def exceed(mu, sd, q):
    """P(X > q) for X ~ N(mu, sd); at sd 0 the limit (1, 0, or 1/2 at q)."""
    if sd == 0:
        return 1.0 if mu > q else 0.0 if mu < q else 0.5
    return float(norm.sf((q - mu) / sd))


def lognormal_power(c0, c1):
    """041's power: P(log C1 > q95(log C0)) under normals fitted to each; None if either has under two values."""
    n0, n1 = fitted_normal(c0), fitted_normal(c1)
    if n0 is None or n1 is None:
        return None
    return exceed(n1[0], n1[1], n0[0] + Z95 * n0[1])


def paired_power(c0, c1):
    """Power with its MCSE from bootstrapping replicate numbers jointly for the null and the alternative (they are
    paired by replicate); c0 and c1 map replicate to C. Also the empirical share of c1 above c0's empirical 95th
    percentile, descriptive."""
    point = lognormal_power(list(c0.values()), list(c1.values()))
    if point is None:
        return {"power": None, "n0": len(c0), "n1": len(c1)}
    reps = sorted(set(c0) | set(c1))
    boots = []
    for row in boot_index(len(reps)):
        picked = [reps[i] for i in row]
        p = lognormal_power([c0[r] for r in picked if r in c0], [c1[r] for r in picked if r in c1])
        if p is not None:
            boots.append(p)
    q = float(np.quantile(list(c0.values()), 0.95))
    return {"power": point, "mcse": float(np.std(boots, ddof=1)) if len(boots) > 1 else None, "n0": len(c0),
            "n1": len(c1), "empirical": float(np.mean([v > q for v in c1.values()]))}


def reference(c0):
    """A null's reference distribution: the fitted normal's 95th percentile on C's scale with a bootstrap MCSE;
    the empirical 95th percentile and maximum, descriptive."""
    fit = fitted_normal(list(c0.values()))
    if fit is None:
        return {"n": len(c0)}
    vals = np.asarray(list(c0.values()))
    boots = [math.exp(f[0] + Z95 * f[1]) for f in (fitted_normal(vals[row]) for row in boot_index(len(vals)))
             if f is not None]
    return {"n": len(c0), "mu_log": fit[0], "sd_log": fit[1], "q95": math.exp(fit[0] + Z95 * fit[1]),
            "q95_mcse": float(np.std(boots, ddof=1)), "empirical_q95": float(np.quantile(vals, 0.95)),
            "max": float(vals.max())}


def by_rep(rows, stage, key="C_fit", **where):
    return {r["replicate"]: r[key] for r in rows if r["stage"] == stage and numeric(r.get(key))
            and all(r.get(k) == v for k, v in where.items())}


def power_tables(rows):
    """Reference distributions of R0 and QB (aim 2) and power at D1 (aim 3) in cell A per gene count, at P and B;
    the exploratory exceedance of R0's q95 by each aim 4 null (B's shifts, C's profiles, E's R0)."""
    ref, power, exceedance = [], [], []
    a = [r for r in rows if r["cell"] == "A"]
    for genes in sorted({r["genes"] for r in a}):
        for stage in ("P", "B"):
            for truth in ("R0", "QB"):
                c = by_rep(a, stage, truth=truth, genes=genes)
                if c:
                    ref.append({"truth": truth, "genes": genes, "stage": stage, **reference(c)})
            r0, d1 = by_rep(a, stage, truth="R0", genes=genes), by_rep(a, stage, truth="D1", genes=genes)
            if r0 and d1:
                power.append({"genes": genes, "stage": stage, **paired_power(r0, d1)})
            for cell in ("B", "C", "E"):
                for truth in sorted({r["truth"] for r in rows if r["cell"] == cell and r["genes"] == genes}):
                    if cell == "E" and truth != "R0":
                        continue
                    c = by_rep(rows, stage, cell=cell, truth=truth, genes=genes)
                    if c and r0:
                        p = paired_power(r0, c)
                        exceedance.append({"cell": cell, "truth": truth, "genes": genes, "stage": stage,
                                           "exceedance": p["power"], "mcse": p.get("mcse"),
                                           "empirical": p.get("empirical")})
    return ref, power, exceedance


def data_needs(rows, power):
    """The smallest gene count with power >= 0.8 at B; per truth and flux quintile, the smallest whose cell-mean RMS
    log error at B is at most log 1.25 (None: not reached by the largest size)."""
    pw = {p["genes"]: p["power"] for p in power if p["stage"] == "B"}
    out = {"power": smallest(pw, lambda v: v >= POWER_LINE), "rms": {}}
    a = [r for r in rows if r["cell"] == "A" and r["stage"] == "B"]
    for truth in sorted({r["truth"] for r in a}):
        for q in range(1, 6):
            k = f"log_error_rms_by_flux_quintile_q{q}"
            means = {g: summary([r.get(k) for r in a if r["truth"] == truth and r["genes"] == g]).get("mean")
                     for g in sorted({r["genes"] for r in a if r["truth"] == truth})}
            out["rms"][f"{truth} q{q}"] = smallest(means, lambda v: v <= RMS_LINE)
    return out


def smallest(by_genes, ok):
    for g in sorted(by_genes):
        if by_genes[g] is not None and ok(by_genes[g]):
            return g
    return None


def partner(r):
    """The cell A fit an arm is paired with, by replicate (CODE_PLAN 3.8: seeds do not depend on the truth, and
    masked and pruned data derive from A's): B and C against R0, the others against their own truth."""
    truth = "R0" if r["cell"] in ("B", "C") else r["truth"]
    return f"A-nqc-{truth}-g{r['genes']}-r{r['replicate']}"


def arms(rows):
    """Paired differences arm minus A, per cell, truth, s, start and stage, for every estimand both have (B lnL only
    where the arm fits A's own data, F and H; never G's training excess, which is on G's own tree)."""
    index = {(r["id"], r["stage"]): r for r in rows}
    diffs = defaultdict(lambda: defaultdict(list))
    for r in rows:
        if r["method"] != "nqc" or r["cell"] == "A":
            continue
        base = index.get((partner(r), r["stage"]))
        if base is None:
            continue
        group = (r["cell"], r["truth"], r["genes"], r["taxa"], r["s"], r["init"], r["stage"])
        skip = NOT_PAIRED | ({"lnl"} if r["cell"] not in SAME_DATA else set()) | \
            ({"training_excess"} if r["cell"] == "G" else set())
        for k in r.keys() & base.keys() - skip:
            if numeric(r.get(k)) and numeric(base.get(k)):
                diffs[group][k].append(r[k] - base[k])
    out = []
    for group, est in sorted(diffs.items(), key=lambda kv: order(kv[0], 6)):
        for k, v in sorted(est.items()):
            out.append({**dict(zip(("cell", "truth", "genes", "taxa", "s", "init", "stage"), group)), "estimand": k,
                        **summary(v), "max_abs": float(np.max(np.abs(v)))})
    return out


MASK_METHODS = (("NQC P", "nqc", "P"), ("NQC B", "nqc", "B"), ("GTR20+F{pi*}", "gtr20pi", "fitted"),
                ("frequency replacement", "gtr20f", "replaced"), ("GTR20+F as fitted", "gtr20f", "fitted"))
MASK_KEYS = ("heldout_difference", "training_excess", "log_error_rms", "log_error_rms_flux_weighted",
             "C_fit") + tuple(f"log_error_rms_by_flux_quintile_q{q}" for q in range(1, 6)) + \
    ("log_error_rms_nofloor",) + tuple(f"log_error_rms_by_flux_quintile_nofloor_q{q}" for q in range(1, 6)) + \
    ("floor_pairs", "above_99", "at_floor")


def masking(rows):
    """Aim 5 on cell D's data (100 genes, unmasked = A's fit for NQC): each method's estimands by truth and strength
    for the seeded and default-seed arms; NQC B minus each seeded GTR20 method, paired on the same masked data; the
    seeded and default relaxed refits (Dr) against the capped fits on the same data."""
    d = [r for r in rows if r["cell"] == "D"]
    genes, truths = (d[0]["genes"], {r["truth"] for r in d}) if d else (None, set())
    pick = defaultdict(dict)
    for r in rows:
        beside = r["cell"] == "D" or (r["cell"] == "A" and r["genes"] == genes and r["truth"] in truths)
        if not beside:
            continue
        for label, method, stage in MASK_METHODS:
            if r["method"] == method and r["stage"] == stage:
                arm = "NQC" if method == "nqc" else r["arm"]
                pick[(label, arm, r["truth"], r["s"] or 0.0)][r["replicate"]] = r
    table = []
    for (label, arm, truth, s), reps in sorted(pick.items(), key=lambda kv: order(kv[0])):
        for k in MASK_KEYS:
            sm = summary([r.get(k) for r in reps.values()])
            if sm["n"]:
                table.append({"method": label, "arm": arm, "truth": truth, "s": s, "estimand": k, **sm})
    paired = []
    for (label, arm, truth, s), reps in sorted(pick.items(), key=lambda kv: order(kv[0])):
        if arm != "seeded":
            continue
        nqc = pick.get(("NQC B", "NQC", truth, s), {})
        for k in ("heldout_difference", "log_error_rms", "training_excess"):
            d = [nqc[i][k] - reps[i][k] for i in reps if i in nqc and numeric(nqc[i].get(k)) and numeric(reps[i].get(k))]
            if d:
                paired.append({"comparison": f"NQC B minus {label}", "truth": truth, "s": s, "estimand": k, **summary(d)})
    index = {(r["id"], r["stage"]): r for r in rows}
    relaxed = []
    for r in rows:
        if r["cell"] == "Dr" and r["stage"] == "fitted":
            cap = index.get((r["id"].replace("Dr-", "D-", 1), "fitted"))
            if cap:
                relaxed.append({"id": r["id"], "arm": r["arm"], **{
                    f"{k}_relaxed_minus_capped": (r[k] - cap[k] if numeric(r.get(k)) and numeric(cap.get(k)) else None)
                    for k in ("final_lnl", "heldout_difference", "log_error_rms")},
                    "rounds": r.get("rounds"), "ended_by": r.get("ended_by")})
    return table, paired, relaxed


def stopping(rows):
    """Aim 7: B minus P per fit, summarized by cell, truth and genes (gain, C, rate errors by quintile, risk 28's
    split); B's stops and labels; the low-flux movement of climbs stopped at their cap against the stall rule's
    0.01."""
    index = {(r["id"], r["stage"]): r for r in rows}
    groups = defaultdict(lambda: defaultdict(list))
    stops = defaultdict(Counter)
    for r in rows:
        if r["stage"] != "B":
            continue
        p = index.get((r["id"], "P"))
        g = (r["cell"], r["truth"], r["genes"], r["taxa"], r["s"], r["init"])
        stops[g][f"{r.get('stop')} / {r.get('label')}"] += 1
        groups[g]["gain"].append(r.get("gain"))
        if r.get("stop") == "time cap" and numeric(r.get("low_flux_move")):
            groups[g]["low_flux_move_at_cap"].append(r["low_flux_move"])
            # the share of capped climbs whose low-flux rates still moved more than the stall rule's 0.01
            groups[g]["low_flux_move_at_cap above 0.01 (share)"].append(float(r["low_flux_move"] > 0.01))
        for k in ("C_fit", "log_error_rms", "heldout_difference") + tuple(f"{q}_q{i}" for q in QUINTILE_KEYS
                                                                           for i in range(1, 6)):
            if p is not None and numeric(r.get(k)) and numeric(p.get(k)):
                groups[g][f"{k} B-P"].append(r[k] - p[k])
    out = []
    for g, est in sorted(groups.items(), key=lambda kv: order(kv[0])):
        keys = dict(zip(("cell", "truth", "genes", "taxa", "s", "init"), g))
        out.append({**keys, "estimand": "B stop / label", "counts": dict(stops[g])})
        for k, v in sorted(est.items()):
            sm = summary(v)
            if sm["n"]:
                out.append({**keys, "estimand": k, **sm})
    return out


def core_hours(runs):
    """Exploratory, for S7's cost: measured core-hours (cores x seconds) and median hours by study, phase kind and
    size."""
    acc = defaultdict(list)
    for name, run in runs.items():
        for t in run.design["tasks"]:
            for p in t["phases"]:
                r = phase_record(run, t["id"], p["name"])
                if r and "seconds" in r:
                    acc[(name, p["name"], t["size"], t["method"])].append((r.get("cores", p["cores"]), r["seconds"]))
    return [{"study": k[0], "phase": k[1], "size": k[2], "method": k[3], "n": len(v),
             "core_h": sum(c * s for c, s in v) / 3600, "median_h": float(np.median([s for _, s in v])) / 3600}
            for k, v in sorted(acc.items(), key=lambda kv: order(kv[0]))]


# ---------------------------------------------------------------- output

def fmt(v, digits=4):
    if v is None:
        return ""
    if isinstance(v, float):
        return f"{v:.{digits}g}"
    return str(v)


def pm(sm, key="mean", err="mcse_mean"):
    if not sm or sm.get(key) is None:
        return ""
    return fmt(sm[key]) + (f" ± {fmt(sm[err], 2)}" if sm.get(err) is not None else "")


def md_table(header, body):
    return ["| " + " | ".join(header) + " |", "|" + "---|" * len(header)] + \
        ["| " + " | ".join(fmt(c) for c in row) + " |" for row in body]


def write_tsv(path, rows):
    cols = list(dict.fromkeys(k for r in rows for k in r))
    lines = ["\t".join(cols)] + ["\t".join("" if r.get(c) is None else
                                           json.dumps(r[c]) if isinstance(r[c], (dict, list)) else str(r[c])
                                           for c in cols) for r in rows]
    write(path, "\n".join(lines) + "\n")


def lookup(cells, **where):
    return next((c for c in cells if all(c.get(k) == v for k, v in where.items())), None)


def analysis_md(res, label, gate, seeded_given):
    """The tables, each aim with its summaries; MCSEs after ±."""
    L = [f"# SIM-2 analysis ({label})", "",
         "Confirmatory summaries as fixed in CODE_PLAN.md 3.8 and the archived SIM-2 plan, unless marked "
         "exploratory. Mean ± MCSE (SD/√n); SD with its bootstrap MCSE in cells.tsv. Implementation choices fixed in "
         f"commit 4: SD with ddof 1; {BOOT_N} bootstrap resamples seeded by ({BOOT_SEED}, n); data needs from cell "
         "means; floor-held pairs dropped with both rates, quintiles keeping their all-rates membership.", ""]
    cells = res["cells"]
    L += ["## Reference distributions under the reversible truths (aim 2; decision 041)", ""]
    L += md_table(["truth", "genes", "stage", "n", "q95 of Ĉ (fitted normal)", "MCSE", "empirical q95", "max"],
                  [[r["truth"], r["genes"], r["stage"], r["n"], r.get("q95"), r.get("q95_mcse"), r.get("empirical_q95"),
                    r.get("max")] for r in res["reference"]])
    L += ["", "## Power at C = 0.00577 (aim 3; D1 against R0's q95, fitted log-normals)", ""]
    L += md_table(["genes", "stage", "n R0", "n D1", "power", "MCSE", "empirical (descriptive)"],
                  [[r["genes"], r["stage"], r["n0"], r["n1"], r.get("power"), r.get("mcse"), r.get("empirical")]
                   for r in res["power"]])
    dn = res["data_needs"]
    L += ["", "## How much data the fit needs", "",
          f"- Smallest gene count with power ≥ {POWER_LINE} at B: {dn['power'] or 'none up to the largest size'}.",
          f"- Smallest gene count whose cell-mean RMS log error at B is ≤ log 1.25, by truth and true-flux quintile "
          "(q1 the highest flux): " + "; ".join(f"{k} {v or 'none'}" for k, v in dn["rms"].items()) + ".",
          "- Sizes are nested (replicate k at 30 genes is the first 30 genes of replicate k at 100, 300, 1000), so "
          "trends across sizes are paired by replicate, not independent.", ""]
    L += ["## Recovery in cell A (aim 1)", ""]
    body = []
    for c in cells:
        if c["cell"] == "A" and c["estimand"] == "C_fit":
            k = {x: c[x] for x in ("cell", "truth", "genes", "stage")}
            g = lambda e: lookup(cells, **k, estimand=e)  # noqa: E731
            body.append([c["truth"], c["genes"], c["stage"], c["n"], pm(c), pm(g("log_error_rms")),
                         *[pm(g(f"log_error_rms_by_flux_quintile_q{q}")) for q in range(1, 6)],
                         pm(g("heldout_difference")), pm(g("training_excess"))])
    L += md_table(["truth", "genes", "stage", "n", "Ĉ", "RMS log error", "q1", "q2", "q3", "q4", "q5",
                   "held-out lnL − truth's", "training excess"], body)
    L += ["", "## Arms paired with cell A (aims 4 and 6)", "",
          "Arm minus A on the same replicate. B and C pair with R0, E, F, G, H with their own truth; B lnL only for "
          "F and H, fitted to A's data; G's B is conditional on its Level 2 nuisances.", ""]
    L += md_table(["cell", "truth", "genes", "taxa", "s", "start", "stage", "estimand", "n", "mean ± MCSE",
                   "max |diff|"],
                  [[r["cell"], r["truth"], r["genes"], r["taxa"], r["s"], r["init"], r["stage"], r["estimand"], r["n"],
                    pm(r), r["max_abs"]] for r in res["arms"]
                   if r["estimand"] in ("C_fit", "heldout_difference", "log_error_rms", "lnl", "training_excess")])
    L += ["", "Exploratory: each aim 4 null's exceedance of R0's q95 under the fitted normals (a false-circulation "
          "rate; not in the plan's list).", ""]
    L += md_table(["cell", "truth", "genes", "stage", "exceedance", "MCSE", "empirical"],
                  [[r["cell"], r["truth"], r["genes"], r["stage"], r["exceedance"], r["mcse"], r["empirical"]]
                   for r in res["exceedance"]])
    L += ["", "Cell F's starts (CODE_PLAN 3.8: whether the three starts' B endpoints coincide; the 'gtr20' start "
          "is round 1's default-seed fit, held by risk 30's limit):", ""]
    L += md_table(["truth", "start", "replicate", "B lnL − A's", "Ĉ_B − A's", "start coordinates outside the "
                   "domain", "init reached"], res["starts"])
    L += ["", "## Masking (aim 5)", ""]
    if gate:
        L += [f"Withheld for Peter: {gate} (CODE_PLAN 3.8, the seeded arm's pass lines).", ""]
    else:
        if not seeded_given:
            L += ["The seeded arm (D's primary reversible arm, decision 046) is pending: run with --seeded. The "
                  "default-seed arm below failed by risk 30's range limit.", ""]
        L += ["Seeded arm primary; the default-seed arm failed (risk 30). The floor-held split is declared for the "
              "seeded arm and exploratory for the default-seed arm.", ""]
        body = []
        for r in res["masking"]:
            if r["estimand"] in ("heldout_difference", "log_error_rms", "log_error_rms_nofloor", "training_excess",
                                 "above_99", "floor_pairs"):
                body.append([r["truth"], r["s"], r["method"], r["arm"], r["estimand"], r["n"], pm(r)])
        L += md_table(["truth", "s", "method", "arm", "estimand", "n", "mean ± MCSE"], body)
        L += ["", "Paired on the same masked data:", ""]
        L += md_table(["comparison", "truth", "s", "estimand", "n", "mean ± MCSE"],
                      [[r["comparison"], r["truth"], r["s"], r["estimand"], r["n"], pm(r)] for r in res["mask_paired"]])
        L += ["", "Relaxed refits against the capped fits on the same data (039's convergence check):", ""]
        L += md_table(["task", "arm", "training lnL", "held-out", "RMS log error", "rounds", "ended by"],
                      [[r["id"], r["arm"], r["final_lnl_relaxed_minus_capped"],
                        r["heldout_difference_relaxed_minus_capped"], r["log_error_rms_relaxed_minus_capped"],
                        r["rounds"], r["ended_by"]] for r in res["relaxed"]])
    L += ["", "## What stopping costs (aim 7): B minus P", ""]
    L += md_table(["cell", "truth", "genes", "taxa", "s", "start", "estimand", "n", "mean ± MCSE or counts"],
                  [[r["cell"], r["truth"], r["genes"], r["taxa"], r["s"], r["init"], r["estimand"], r.get("n"),
                    json.dumps(r["counts"]) if "counts" in r else pm(r)] for r in res["stopping"]
                   if r["estimand"] in ("B stop / label", "gain", "C_fit B-P", "log_error_rms B-P",
                                        "low_flux_move_at_cap", "low_flux_move_at_cap above 0.01 (share)",
                                        "heldout_difference B-P")])
    L += ["", "## Measured cost (exploratory, for S7)", ""]
    L += md_table(["study", "phase", "size", "method", "n", "core-hours", "median hours"],
                  [[r["study"], r["phase"], r["size"], r["method"], r["n"], r["core_h"], r["median_h"]]
                   for r in res["core_hours"]])
    L += ["", "## Stated with the results", ""] + [f"- {s}" for s in SHORTFALLS]
    return "\n".join(L) + "\n"


def starts(rows):
    index = {(r["id"], r["stage"]): r for r in rows}
    out = []
    for r in rows:
        if r["cell"] == "F" and r["stage"] == "B":
            a = index.get((partner(r), "B"))
            p = index.get((r["id"], "P"), {})
            out.append([r["truth"], r["init"], r["replicate"],
                        r["lnl"] - a["lnl"] if a and numeric(r.get("lnl")) and numeric(a.get("lnl")) else None,
                        r["C_fit"] - a["C_fit"] if a and numeric(r.get("C_fit")) and numeric(a.get("C_fit")) else None,
                        p.get("start_outside_domain"), p.get("init_reached")])
    return sorted(out, key=order)


def analyze(main_path, seeded_path, smoke, out, prov):
    """Every row and summary; writes the outputs into out and returns the rows and the results."""
    main = Run(main_path)
    seeded = Run(seeded_path) if seeded_path else None
    prov["inputs"] = {"main": main.describe(), "seeded": seeded.describe() if seeded else None}
    prov["bootstrap"] = {"seed": BOOT_SEED, "resamples": BOOT_N}
    truths = Truths()
    lnl = truth_lnls(main)
    rows, recon = fit_rows(main, False, truths, lnl)
    if seeded is not None:
        more, recon2 = fit_rows(seeded, True, truths, lnl)
        rows += more
        recon += recon2
    checks = design_rows(main, seeded, smoke)
    for name, run in (("main", main), ("seeded", seeded)):
        if run is not None:
            checks += job_start_rows(run, name) + copies_rows(run, name) + phase_rows(run, name) + \
                failure_rows(run, name)
    if seeded is not None:
        checks += seeded_identity_rows(main, seeded)
    worst = max((w for _, w in recon), default=None)
    checks.append(check(f"GTR20 rate metrics rebuilt from the metrics records against the recorded ones, every scalar "
                        f"within {RECON_TOL:g} (021)", None if worst is None else worst <= RECON_TOL, fits=len(recon),
                        largest=worst, over=[i for i, w in recon if w > RECON_TOL][:20]))
    gate = d_gate(checks)
    if seeded is not None:   # D's per-fit values stay out of the report while D is withheld
        checks.append(r0_lnl_row(rows) if not gate else check("seeded GTR20 in analyze: R0 unmasked gtr20pi training "
                                                              "lnL row withheld with cell D", None))
    checks.append(check("cell D's analysis: withheld for Peter if an identity, frequency, fixed-rate or "
                        "unreadable-checkpoint row failed (CODE_PLAN 3.8)", None, withheld=bool(gate), because=gate,
                        seeded_arm="given" if seeded else "pending"))
    shown = [r for r in rows if not (gate and r["cell"] in ("D", "Dr"))]
    ref, power, exceedance = power_tables(shown)
    table, paired, relaxed = masking(shown)
    res = {"cells": cell_summaries(shown), "reference": ref, "power": power, "exceedance": exceedance,
           "data_needs": data_needs(shown, power), "arms": arms(shown), "starts": starts(shown), "masking": table,
           "mask_paired": paired, "relaxed": relaxed, "stopping": stopping(shown),
           "core_hours": core_hours({"main": main, **({"seeded": seeded} if seeded else {})})}
    write_tsv(out / "fits.tsv", shown)
    write_tsv(out / "cells.tsv", res["cells"])
    write(out / "analysis.md", analysis_md(res, prov["label"], gate, seeded is not None))
    from sim2_figures import figures   # matplotlib only here, never on Puma
    res["figures"] = figures(res, shown, out / "figures")
    return checks, res
