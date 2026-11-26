"""SIM-2's analysis (sim/sim2_analysis.py, `sim2.py analyze`; CODE_PLAN.md 3.8) on constructed inputs, without a
binary or downloaded data: the run reader, log-normal power and its paired bootstrap, data needs, decision 021's
seeded rows and cell D's gate, the floor-held split and the reconstruction row, failure kinds and job-start rows."""
import json
import math
import sys
import tarfile
from pathlib import Path

import numpy as np
import pytest

FIXEDEQ = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(FIXEDEQ))
sys.path.insert(0, str(FIXEDEQ / "sim"))
import common  # noqa: E402
import pipeline as pl  # noqa: E402
import sim2  # noqa: E402
import sim2_analysis as an  # noqa: E402
from oracle import chart  # noqa: E402


def make_run(root, files, design=None):
    """A run directory with design.json and the given files (dicts as JSON, strings as text)."""
    root.mkdir(parents=True)
    files = {"design.json": design or {"shards": 1, "assignment": {}, "datasets": {}, "tasks": []}, **files}
    for rel, body in files.items():
        p = root / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(body if isinstance(body, str) else json.dumps(body))
    return an.Run(root)


def test_run_reads_a_directory_and_its_tarball_alike(tmp_path):
    run = make_run(tmp_path / "run", {"shard-1/tasks/t/P/record.json": {"status": "done"},
                                      "shard-1/run-1/t__P.log": "started\n"})
    with tarfile.open(tmp_path / "collect.tar.gz", "w:gz") as tar:
        for p in sorted((tmp_path / "run").rglob("*")):
            if p.is_file():
                tar.add(p, arcname=p.relative_to(tmp_path / "run").as_posix())
    tarred = an.Run(tmp_path / "collect.tar.gz")
    assert tarred.files == run.files and tarred.names == run.names and tarred.design_sha256 == run.design_sha256
    assert tarred.kind == "tarball" and len(tarred.sha256) == 64 and run.sha256 is None
    assert tarred.json("shard-1/tasks/t/P/record.json") == {"status": "done"}


def test_lognormal_power_is_one_half_when_the_alternative_sits_at_the_nulls_q95():
    c0 = [math.exp(-1.0), math.exp(1.0)]               # log mean 0, SD sqrt(2)
    q95 = an.Z95 * math.sqrt(2.0)
    c1 = [math.exp(q95 - 0.3), math.exp(q95 + 0.3)]
    assert an.lognormal_power(c0, c1) == pytest.approx(0.5, abs=1e-12)
    assert an.lognormal_power(c0[:1], c1) is None


def test_exceed_takes_the_limit_at_sd_zero_and_power_survives_a_constant_null():
    assert (an.exceed(1.0, 0.0, 0.0), an.exceed(-1.0, 0.0, 0.0), an.exceed(0.0, 0.0, 0.0)) == (1.0, 0.0, 0.5)
    assert an.lognormal_power([1.0, 1.0], [2.0, 3.0]) > 0.5     # q95 = log 1 = 0 when the null's SD is 0


def test_paired_bootstrap_resamples_null_and_alternative_by_the_same_replicates(monkeypatch):
    calls = []

    def fake(a, b):
        calls.append((list(a), list(b)))
        return 0.5

    monkeypatch.setattr(an, "lognormal_power", fake)
    c0 = {r: float(r) for r in range(1, 11)}
    c1 = {r: 100.0 + r for r in range(1, 11)}
    out = an.paired_power(c0, c1)
    assert len(calls) == an.BOOT_N + 1 and out["power"] == 0.5
    assert all([x + 100.0 for x in a] == b for a, b in calls)


def test_boot_index_depends_only_on_n():
    assert np.array_equal(an.boot_index(7), np.random.default_rng(np.random.SeedSequence([an.BOOT_SEED, 7])).integers(
        0, 7, size=(an.BOOT_N, 7)))
    s = an.summary([1.0, 2.0, 3.0, None, float("nan")])
    assert s["n"] == 3 and s["mean"] == 2.0 and s["sd"] == 1.0 and s["mcse_mean"] == pytest.approx(1 / math.sqrt(3))
    assert an.summary([5.0]) == {"n": 1, "mean": 5.0}


def test_data_needs_report_none_when_not_reached():
    assert an.smallest({30: 0.5, 100: 0.7}, lambda v: v >= 0.8) is None
    assert an.smallest({300: 0.95, 30: 0.5, 100: 0.9}, lambda v: v >= 0.8) == 100
    rows = [{"cell": "A", "stage": "B", "truth": "NQ", "genes": g, "replicate": k,
             **{f"log_error_rms_by_flux_quintile_q{q}": (0.1 if q < 5 else 1.0) * 30 / g for q in range(1, 6)}}
            for g in (30, 100) for k in (1, 2)]
    out = an.data_needs(rows, [{"genes": 30, "stage": "B", "power": 0.4}, {"genes": 100, "stage": "B", "power": 0.85}])
    assert out["power"] == 100 and out["rms"]["NQ q1"] == 30 and out["rms"]["NQ q5"] is None


def test_r0_row_reads_capped_and_relaxed_fits_and_survives_a_fit_without_metrics():
    base = {"arm": "seeded", "method": "gtr20pi", "truth": "R0", "s": None, "stage": "fitted"}
    rows = [{**base, "cell": "D", "replicate": 1, "training_excess": -2.0},
            {**base, "cell": "D", "replicate": 2},                       # stopped at its cap: no metrics
            {**base, "cell": "Dr", "replicate": 1, "training_excess": 1.5},
            {**base, "cell": "D", "replicate": 3, "s": 1.0, "training_excess": -9.0}]
    row = an.r0_lnl_row(rows)
    assert row["passed"] is None and row["capped"] == {1: -2.0, 2: None} and row["relaxed"] == {1: 1.5}
    assert row["below_truth"] == [1]


def test_partner_pairs_shifts_and_profiles_with_r0_and_the_rest_with_their_truth():
    assert an.partner({"cell": "B", "truth": "shift-LG-0.06", "genes": 300, "replicate": 4}) == "A-nqc-R0-g300-r4"
    assert an.partner({"cell": "E", "truth": "NQ", "genes": 300, "replicate": 2}) == "A-nqc-NQ-g300-r2"
    assert an.partner({"cell": "D", "truth": "R0", "genes": 100, "replicate": 9}) == "A-nqc-R0-g100-r9"


# ---------------------------------------------------------------- 021's seeded rows and D's gate

PI_TEXT = [f"{v:.10g}" for v in common.target_values()]
GENES = [{"sha256": "a" * 64}, {"sha256": "b" * 64}]
MASKED = {"genes": GENES, "source": "x", "files": {"alignment.phy": "c" * 64}, "masking": {"curve_sha256": "d" * 64}}
FREQS = [0.05] * 20


def pair(tmp_path, seeded_changes=None, main_freq=FREQS):
    """A main and a seeded run sharing two datasets (simulated and masked) and their GTR20 metrics."""
    ds = {"R0-g3-r1": {"kind": "simulate", "source": None}, "R0-g3-r1-s1": {"kind": "mask", "source": "R0-g3-r1"}}

    def design(tasks):
        return {"shards": 1, "datasets": ds, "tasks": [{"id": t, "method": m} for t, m in tasks],
                "assignment": {t: 1 for t, _ in tasks}}

    main = make_run(tmp_path / "main", {
        "shard-1/data/R0-g3-r1/data.json": {"genes": GENES}, "shard-1/data/R0-g3-r1-s1/data.json": MASKED,
        "shard-1/tasks/D-gtr20f-R0-g3-r1-s1/metrics/record.json": {"status": "done", "record": {"frequencies": main_freq}}},
        design([("D-gtr20f-R0-g3-r1-s1", "gtr20f")]))
    files = {"shard-1/data/R0-g3-r1/data.json": {"genes": GENES}, "shard-1/data/R0-g3-r1-s1/data.json": MASKED,
             "shard-1/tasks/D-gtr20f-R0-g3-r1-s1-seeded/metrics/record.json":
                 {"status": "done", "record": {"frequencies": FREQS}},
             "shard-1/tasks/D-gtr20pi-R0-g3-r1-seeded/metrics/record.json":
                 {"status": "done", "record": {"frequencies": [float(v) for v in PI_TEXT]}}}
    files.update(seeded_changes or {})
    seeded = make_run(tmp_path / "seeded", files, design([("D-gtr20f-R0-g3-r1-s1-seeded", "gtr20f"),
                                                          ("D-gtr20pi-R0-g3-r1-seeded", "gtr20pi")]))
    return main, seeded


def test_seeded_rows_pass_on_matching_runs(tmp_path):
    rows = an.seeded_identity_rows(*pair(tmp_path))
    assert [r["passed"] for r in rows] == [True, True] and an.d_gate(rows) == []


@pytest.mark.parametrize("change", [
    {"shard-1/data/R0-g3-r1/data.json": {"genes": [{"sha256": "a" * 64}, {"sha256": "e" * 64}]}},
    {"shard-1/data/R0-g3-r1-s1/data.json": {**MASKED, "masking": {"curve_sha256": "f" * 64}}},
    {"shard-1/data/R0-g3-r1-s1/data.json": {**MASKED, "files": {"alignment.phy": "0" * 64}}},
])
def test_a_dataset_differing_from_round_1s_fails_and_withholds_d(tmp_path, change):
    rows = an.seeded_identity_rows(*pair(tmp_path, change))
    assert rows[0]["passed"] is False and an.d_gate(rows) == [rows[0]["check"]]


def test_a_frequency_differing_at_the_tenth_digit_fails_and_withholds_d(tmp_path):
    v = float(PI_TEXT[3]) * (1 + 3e-9)
    assert f"{v:.10g}" != PI_TEXT[3]
    bad = [float(x) for x in PI_TEXT]
    bad[3] = v
    rows = an.seeded_identity_rows(*pair(tmp_path, {
        "shard-1/tasks/D-gtr20pi-R0-g3-r1-seeded/metrics/record.json": {"status": "done", "record": {"frequencies": bad}}}))
    assert rows[1]["passed"] is False and rows[1]["gtr20pi_differ"] == ["D-gtr20pi-R0-g3-r1-seeded"]
    assert an.d_gate(rows) == [rows[1]["check"]]
    rows = an.seeded_identity_rows(*pair(tmp_path / "f", main_freq=[0.05] * 19 + [0.0500000004]))
    assert rows[1]["gtr20f_differ"] == ["D-gtr20f-R0-g3-r1-s1-seeded"]


def test_round_1s_missing_gtr20f_metrics_fail_the_row_listed_apart(tmp_path):
    main, seeded = pair(tmp_path)
    (tmp_path / "main/shard-1/tasks/D-gtr20f-R0-g3-r1-s1/metrics/record.json").write_text('{"status": "failed"}')
    rows = an.seeded_identity_rows(an.Run(tmp_path / "main"), seeded)
    assert rows[1]["passed"] is False and rows[1]["gtr20f_differ"] == []
    assert rows[1]["round1_metrics_missing"] == ["D-gtr20f-R0-g3-r1-s1-seeded"]


def test_a_seeded_fit_without_metrics_is_counted_not_checkable(tmp_path):
    rows = an.seeded_identity_rows(*pair(tmp_path, {
        "shard-1/tasks/D-gtr20pi-R0-g3-r1-seeded/metrics/record.json": {"status": "failed"}}))
    assert rows[1]["passed"] is True and rows[1]["not_checkable"] == ["D-gtr20pi-R0-g3-r1-seeded"]


def test_a_failed_fixed_rate_or_unreadable_checkpoint_withholds_d(tmp_path):
    for row in ({"check": "seeded GTR20: the fixed Tyr-Val's checkpoint text equals p's (046, 021)", "passed": False},
                {"check": "seeded GTR20: the checkpoint's rates can be read (046)", "passed": False}):
        tid = "D-gtr20pi-R0-g3-r1-seeded"
        run = make_run(tmp_path / str(len(row["check"])), {f"shard-1/tasks/{tid}/fit/record.json":
                                                           {"status": "done", "rows": [row]}},
                       {"shards": 1, "assignment": {tid: 1}, "datasets": {}, "tasks": [{"id": tid, "level2": False}]})
        rows = an.phase_rows(run, "seeded")
        assert rows[0]["passed"] is False and an.d_gate(rows) == [rows[0]["check"]]
    reported = [{"check": "seeded phase rows: seeded GTR20: free rates above 99 ...", "passed": None}]
    assert an.d_gate(reported) == []


def test_g_rows_are_reported_outside_021s_b_row(tmp_path):
    rows = [{"check": "B not below P (021)", "passed": False}]
    run = make_run(tmp_path / "g", {"shard-1/tasks/G-nqc-R0-g100-r1/B/record.json": {"status": "done", "rows": rows}},
                   {"shards": 1, "assignment": {"G-nqc-R0-g100-r1": 1}, "datasets": {},
                    "tasks": [{"id": "G-nqc-R0-g100-r1", "level2": True}]})
    out = an.phase_rows(run, "main")
    assert out[0]["passed"] is None and "outside 021's row" in out[0]["check"] and out[0]["reported"] == 1


# ---------------------------------------------------------------- the floor-held split and the reconstruction row

def gtr20_metrics(floor_pairs):
    """A GTR20 metrics record as sim2.metrics writes it, at R0's exchangeabilities perturbed, with some pairs at
    IQ-TREE's floor."""
    pi = common.target_values()
    Qt = pl.truth("dial:0", pi)[0]
    iu = np.triu_indices(20, 1)
    x = (Qt / pi[None, :])[iu] * np.exp(np.random.default_rng(3).normal(0, 0.3, 190))
    x[list(floor_pairs)] = 1e-4
    R = np.zeros((20, 20))
    R[iu] = x
    R = R + R.T
    freq = pi * np.exp(np.random.default_rng(4).normal(0, 0.05, 20))
    freq /= freq.sum()
    met = {"exchangeabilities": x.tolist(), "frequencies": freq.tolist()}
    for stage, f in (("fitted", freq), ("replaced", pi)):
        met[stage] = pl.rate_metrics(chart.reversible_seed(R, f), Qt, pi, f)
    return met, Qt, pi, R


def test_rate_summary_without_a_drop_is_rate_metrics():
    met, Qt, pi, R = gtr20_metrics(())
    Qh = chart.reversible_seed(R, pi)
    full, mine = pl.rate_metrics(Qh, Qt, pi), an.rate_summary(Qh, Qt, pi)
    assert mine == {k: full[k] for k in mine}


def test_floor_held_pairs_are_dropped_with_both_rates_and_the_rebuild_matches():
    met, Qt, pi, R = gtr20_metrics((5, 77))
    split, worst, pairs = an.gtr20_rebuilt(met, Qt, pi)
    assert worst <= an.RECON_TOL and pairs == 2
    Qh = chart.reversible_seed(R, pi)
    off = ~np.eye(20, dtype=bool)
    iu = np.triu_indices(20, 1)
    drop = np.zeros((20, 20), bool)
    drop[iu[0][[5, 77]], iu[1][[5, 77]]] = True
    drop |= drop.T
    e = np.log(Qh[off] / Qt[off])[~drop[off]]
    assert e.size == 380 - 4
    assert split["replaced"]["log_error_rms"] == pytest.approx(math.sqrt(np.mean(e ** 2)), rel=1e-14)
    assert split["replaced"]["twofold"] == int(np.sum(np.abs(e) > math.log(2)))


def test_the_rebuild_row_catches_a_wrong_or_missing_record():
    met, Qt, pi, _ = gtr20_metrics(())
    met["fitted"]["log_error_rms"] += 1e-6
    assert an.gtr20_rebuilt(met, Qt, pi)[1] > an.RECON_TOL
    met, Qt, pi, _ = gtr20_metrics(())
    del met["fitted"]["net_flux_error_max"]
    assert an.gtr20_rebuilt(met, Qt, pi)[1] == math.inf


def test_arms_pair_every_shared_estimand_and_b_lnl_only_on_as_own_data():
    a = {"id": "A-nqc-R0-g100-r1", "cell": "A", "method": "nqc", "truth": "R0", "genes": 100, "taxa": 52,
         "replicate": 1, "s": None, "init": None, "stage": "B", "pg_max": 1.0, "lnl": -10.0, "training_excess": 5.0}
    f = {**a, "id": "F-nqc-R0-g100-r1-transposed", "cell": "F", "init": "transposed", "pg_max": 3.0, "lnl": -9.0}
    d = {**a, "id": "D-nqc-R0-g100-r1-s1", "cell": "D", "s": 1.0, "lnl": -50.0}
    g = {**a, "id": "G-nqc-R0-g100-r1", "cell": "G", "training_excess": 99.0}
    est = {(r["cell"], r["estimand"]): r["mean"] for r in an.arms([a, f, d, g])}
    assert est[("F", "pg_max")] == 2.0 and est[("F", "lnl")] == 1.0 and ("D", "lnl") not in est
    assert ("D", "pg_max") in est and ("G", "training_excess") not in est and ("D", "training_excess") in est
    assert not any(k in ("genes", "taxa", "replicate", "s") for _, k in est)


# ---------------------------------------------------------------- failures and job-start rows

def test_failure_kinds():
    assert an.failure_kind(None) == "missing"
    assert an.failure_kind({"status": "done"}) is None
    assert an.failure_kind({"status": "failed", "error": "Traceback"}) == "raised"
    assert an.failure_kind({"status": "failed", "exit_code": -9}) == "process died"
    assert an.failure_kind({"status": "failed", "record": {"at_cap": True, "exit_code": "timeout"}}) == "at cap"
    assert an.failure_kind({"status": "failed", "record": {"assertion_or_abort": True}}) == "ASSERT or abort"
    assert an.failure_kind({"status": "failed", "record": {"logl_worse": True, "exit_code": 2}}) == \
        "Tree logl gets worse"
    assert an.failure_kind({"status": "failed", "record": {"exit_code": 1}}) == "non-zero exit"


def test_job_start_rows_from_results_and_inferred_for_a_stopped_job(tmp_path):
    fixture = json.loads(sim2.FIXTURE.read_text())["genes"]
    ok = [{"check": "AliSim exact (021's three AliSim rows)", "passed": True},
          {"check": "R0: wiring", "passed": True}, {"check": "shard 1: phases", "passed": None},
          {"check": "x/B: B not below P (021)", "passed": False}]
    stopped = {"shard-2/run-1/checks/alisim/results.json": {"results": [{"check": "a", "passed": True}]},
               "shard-2/run-1/x__P.log": "",
               **{f"shard-2/run-1/checks/crossmachine-{k}/data.json": {"genes": [{"sha256": h} for h in v]}
                  for k, v in fixture.items()}}
    run = make_run(tmp_path / "r", {"shard-1/run-1/results.json": {"provenance": {}, "results": ok}, **stopped})
    rows = an.job_start_rows(run, "main")
    assert [r["passed"] for r in rows] == [True, True] and rows[0]["rows"] == 2
    bad = dict(stopped)
    bad["shard-2/run-1/checks/crossmachine-R0/data.json"] = {"genes": [{"sha256": "0" * 64}]}
    rows = an.job_start_rows(make_run(tmp_path / "s", bad), "main")
    assert rows[0]["passed"] is False and rows[0]["crossmachine_equal"] is False
    rows = an.job_start_rows(make_run(tmp_path / "t", {"shard-1/run-2/x__P.log": ""}), "main")
    assert rows[0]["passed"] is None and "no job-start checks" in rows[0]["check"]
    rows = an.job_start_rows(make_run(tmp_path / "u", {"shard-1/run-1/checks/alisim/report.md": ""}), "main")
    assert rows[0]["passed"] is None and "no phase ran" in rows[0]["check"]


def test_a_stopped_job_leaves_its_running_phases_listed_and_their_records_unread(tmp_path):
    tid = "D-gtr20pi-R0-g100-r1-s1-seeded"
    design = {"shards": 1, "assignment": {tid: 1}, "datasets": {},
              "tasks": [{"id": tid, "cell": "D", "level2": False, "phases": [{"name": "fit"}, {"name": "metrics"}]}]}
    run = make_run(tmp_path / "r", {f"shard-1/tasks/{tid}/fit.partial/fit/seed.paml": "",
                                    f"shard-1/tasks/{tid}/fit.partial/record.json":
                                        {"status": "done", "rows": [{"check": "x", "passed": False}]},
                                    "shard-1/data/R0-g100-r1-s1.partial/gene0001/g0001.phy": ""}, design)
    assert an.stopped_phases(run) == [f"{tid}/fit", "data/R0-g100-r1-s1"]
    assert an.phase_rows(run, "seeded") == []
    rows = an.failure_rows(run, "seeded")
    assert rows[0]["by_kind"] == {"missing": 2} and rows[0]["failed"] == 0
    assert rows[1]["by_cell"] == {"D": [f"{tid}/fit", f"{tid}/metrics"]}
    assert rows[1]["stopped_with_job"] == [f"{tid}/fit", "data/R0-g100-r1-s1"]
    assert [d for d in an.run_dirs(make_run(tmp_path / "n", {"shard-2/run-10/a.log": "", "shard-2/run-2/a.log": "",
                                                             "shard-10/run-1/a.log": ""}))] == \
        ["shard-2/run-2", "shard-2/run-10", "shard-10/run-1"]
