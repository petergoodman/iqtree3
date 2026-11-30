"""Exploratory: the measurements behind SIM-2's independent audit (docs/agent/archive/SIM2_audit_2026-11-28.md),
from SIM-2's collected records (extracted run directories, since the fitted matrices and .info files are read), the
checks run's independent genes and the oracle. No IQ-TREE or AliSim. Sections:

  1 masking: masked fraction and composition shift by strength s; the simulated columns' rarity distribution
    against BAliBASE's and the masked fraction each implies at s;
  2 held-out set: cell A's 100-gene stage B fits and the seeded GTR20+F{pi*} fits on the same data, re-scored gene
    by gene on 20 independent genes (the checks run's, base 20261117, used by no fit), giving the SD a randomly
    drawn 10-gene held-out set adds to every held-out difference;
  3 cleaning: masked R0 fits at B above unmasked R0's q95 at 100 genes, the paired rise in C, and each aim 4 and
    masking arm's mean C as an equivalent true C on cell A's ladder, two variants: quadrature, mean C =
    sqrt(C^2 + F^2) with F the reversible floor; linear between R0 (C 0) and D1 at the same size and stage;
  4 thresholds: the plug-in q95's false-alarm rate at n; power with a predictive threshold
    mu + t(0.95, n-1) sqrt(1 + 1/n) sd beside 041's plug-in; a pooled normality screen of log C under the
    reversible truths (within-group standardized; log and raw scales); the 1000-gene separation;
  5 climbs: stage B endpoints ended by the time cap, by cell and size (and masking strength);
  6 theory: training excess and held-out difference against k/2 and -(k/2) x held-out/training columns (NQC
    k = 360 at P and B; seeded GTR20+F{pi*} on unmasked R0, k = 189);
  7 floor: cell A's B coordinates at the domain's lower bound (from B.qmat and P's references), their flux
    quintiles and their share of the lowest quintile's squared log error;
  8 start: LG at pi* (stage P's start) against each truth.

  python test_scripts/fixedeq/explore/sim2_audit.py --git git.exe \\
      --main ~/iqtree3-runs/sim2/round2-collect-20261124T164042Z \\
      --seeded ~/iqtree3-runs/sim2-gtr20/puma-collect-20261128T210047Z \\
      --checks ~/iqtree3-runs/sim2/20261120T122920Z-700ceafb-checks [--out DIR]
"""
import argparse
import json
import math
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy import stats

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "sim"))
import pipeline as pl  # noqa: E402  (also puts the drivers on sys.path)
import common  # noqa: E402
import sim2_analysis as an  # noqa: E402
from oracle import chart, nqc, readers, simulate  # noqa: E402
from nqcchecks import check  # noqa: E402
from regress import REPO, read, write  # noqa: E402

SCRIPT = Path(__file__).resolve().relative_to(REPO).as_posix()
K_NQC, K_GTR20 = 360, 189
TRUTHS = (("R0", "dial:0"), ("D1", "dial:0.1"), ("NQ", "NQ.bird"), ("QB", "Q.bird"))
BOUND_TOL = 1e-9


def f(v, d=6):
    return None if v is None else float(round(float(v), d))


def sel(rows, **where):
    return [r for r in rows if all(r.get(k) == v for k, v in where.items())]


def vals(rows, key="C_fit"):
    return [r[key] for r in rows if an.numeric(r.get(key))]


def msd(x):
    x = np.asarray(x, dtype=float)
    return {"n": int(x.size), "mean": f(x.mean()), "sd": f(x.std(ddof=1)) if x.size > 1 else None}


def task_dir(run, task_id):
    return run.path / f"shard-{run.design['assignment'][task_id]}" / "tasks" / task_id


def dataset_man(run, did):
    return next(iter(an.dataset_copies(run, did).values()))[0]


def columns(run, did):
    return int(sum(g["length"] for g in dataset_man(run, did)["genes"]))


# ---------------------------------------------------------------- 1 masking

def masking(main, seeded, pi, checks):
    rows = []
    per = defaultdict(list)
    for did, ds in main.design["datasets"].items():
        if ds.get("s") is not None:
            m = dataset_man(main, did)["masking"]
            per[(an.truth_label(ds["truth"]), ds["s"])].append((m["masked_fraction"], m["composition_tv"]))
    tv_pi = defaultdict(list)    # IQ-TREE's counted, pooled +F frequencies of the seeded GTR20+F fits against pi*
    for t in seeded.design["tasks"]:
        if t["method"] == "gtr20f" and t["cell"] == "D":
            ds = seeded.design["datasets"][t["dataset"]]
            rec = an.phase_record(seeded, t["id"], "metrics")["record"]
            tv_pi[(an.truth_label(ds["truth"]), ds.get("s") or 0.0)].append(
                simulate.total_variation(rec["frequencies"], pi))
    for key in sorted(per):
        fr, tv = zip(*per[key])
        rows.append(check(f"masking: {key[0]} s = {key[1]}", None, masked_fraction=msd(fr), tv_masked_vs_unmasked=msd(tv),
                          tv_vs_pi=msd(tv_pi[key])))
    for truth in ("R0", "NQ"):
        rows.append(check(f"masking: {truth} unmasked, composition against pi*", None, tv_vs_pi=msd(tv_pi[(truth, 0.0)])))
    # rarity r over the 51 other residues of each column, binned as simulate.rarity_mask bins it
    curve = REPO / "test_scripts/fixedeq/sim/masking/cloak_curve.tsv"
    edges, p = pl.read_curve(curve)
    body = [line.split("\t") for line in read(curve).splitlines() if line and not line.startswith("#")]
    bb = np.array([float(r[body[0].index("residues")]) for r in body[1:]])
    bb /= bb.sum()
    data = Path(checks) / "crossmachine-R0"
    man = json.loads(read(data / "data.json"))
    order = pl.leaf_order(read(data / pl.TREE_RATE1).strip())
    sim = np.zeros(len(p))
    for aln in pl.gene_alignments_of(data, len(man["genes"])):
        st = np.array([[pl.STATES.index(c) for c in aln[t]] for t in order])
        taxa, sites = st.shape
        counts = np.zeros((20, sites), dtype=int)
        np.add.at(counts, (st, np.broadcast_to(np.arange(sites), st.shape)), 1)
        r = (counts[st, np.arange(sites)] - 1) / (taxa - 1)
        k = np.minimum(np.searchsorted(edges, r, side="right") - 1, len(p) - 1)
        sim += np.bincount(k.ravel(), minlength=len(p))
    sim /= sim.sum()
    implied = {s: {"simulated_r": f(sim @ np.minimum(1, s * p), 5), "balibase_r": f(bb @ np.minimum(1, s * p), 5)}
               for s in (0.5, 1.0, 2.0)}
    m1 = sim * np.minimum(1, p)
    rows.append(check("masking: rarity r of simulated columns (R0, replicate 1, 30 genes) against BAliBASE's", None,
                      bins=[[f(edges[i], 4), f(edges[i + 1], 4)] for i in range(len(p))],
                      p=[f(v, 5) for v in p], share_simulated=[f(v, 4) for v in sim],
                      share_balibase=[f(v, 4) for v in bb], implied_masked_fraction=implied,
                      share_of_masked_at_s1_from_r_ge_0_9=f(m1[edges[:-1] >= 0.9].sum() / m1.sum(), 3),
                      share_of_masked_at_s1_from_r_ge_0_5=f(m1[edges[:-1] >= 0.5].sum() / m1.sum(), 3),
                      share_of_masked_at_s1_from_first_bin=f(m1[0] / m1.sum(), 3)))
    return rows


# ---------------------------------------------------------------- 2 held-out set

def heldout_set(main, seeded, pi, checks):
    rows = []
    ref = nqc.lg_seed(pi)[1]
    for label, truth in (("NQ", "NQ.bird"), ("R0", "dial:0")):
        data = Path(checks) / f"pipeline-{label}" / "first"
        man = json.loads(read(data / "data.json"))
        if man["truth"] != truth:
            raise ValueError(f"{data}: truth {man['truth']}, expected {truth}")
        tree = read(data / pl.TREE_RATE1).strip()
        objs = [nqc.Objective(a, readers.parse_newick(pl.scale_tree(tree, g["rate"])), pi, ref, shape=g["shape"])
                for a, g in zip(pl.gene_alignments_of(data, len(man["genes"])), man["genes"])]

        def lnls(Q):
            return np.array([o.log_likelihood(Q) for o in objs])

        lt = lnls(pl.truth(truth, pi)[0])
        nq, gt = [], []
        for r in range(1, 11):
            nq.append(lnls(readers.read_qmat(read(task_dir(main, f"A-nqc-{label}-g100-r{r}") / "B" / "B.qmat"))[0]))
            rec = an.phase_record(seeded, f"D-gtr20pi-{label}-g100-r{r}-seeded", "metrics")["record"]
            R = np.zeros((20, 20))
            R[np.triu_indices(20, 1)] = rec["exchangeabilities"]
            gt.append(lnls(chart.reversible_seed(R + R.T, np.asarray(rec["frequencies"], dtype=float))))
        nq, gt = np.array(nq), np.array(gt)
        genes = len(lt)
        for name, d in (("NQC B - truth", nq - lt), ("seeded GTR20+F{pi*} - truth", gt - lt),
                        ("NQC B - seeded GTR20+F{pi*}", nq - gt)):
            dbar = d.mean(axis=0)
            common_var = max(dbar.var(ddof=1) - d.var(axis=0, ddof=1).mean() / d.shape[0], 0.0)
            totals = d.sum(axis=1) * 10 / genes
            rows.append(check(f"held-out set: {label}, {name}", None, genes=genes, sites=int(sum(g["length"] for g in
                              man["genes"])), mean_per_10_genes=f(dbar.mean() * 10, 3),
                              replicate_mcse_per_10_genes=f(totals.std(ddof=1) / math.sqrt(len(totals)), 3),
                              heldout_set_sd_per_10_genes=f(math.sqrt(10 * common_var), 3)))
    return rows


# ---------------------------------------------------------------- 3 cleaning and equivalent C

def mean_c(rows, **where):
    v = vals(sel(rows, **where))
    return float(np.mean(v)) if v else None


def cleaning(rows):
    out = []
    a0 = {r["replicate"]: r["C_fit"] for r in sel(rows, cell="A", truth="R0", genes=100, stage="B")}
    a1 = {r["replicate"]: r["C_fit"] for r in sel(rows, cell="A", truth="D1", genes=100, stage="B")}
    mu0, sd0 = an.fitted_normal(list(a0.values()))
    q95 = math.exp(mu0 + an.Z95 * sd0)
    d1 = [a1[k] - a0[k] for k in a0]
    out.append(check("cleaning: D1 minus R0 at 100 genes, stage B, paired (the smallest effect's signal)", None,
                     **msd(d1), se=f(np.std(d1, ddof=1) / math.sqrt(len(d1)))))
    for s in (0.5, 1.0, 2.0):
        m = {r["replicate"]: r["C_fit"] for r in sel(rows, cell="D", method="nqc", truth="R0", s=s, stage="B")}
        fit = an.fitted_normal(list(m.values()))
        rise = [m[k] - a0[k] for k in m]
        out.append(check(f"cleaning: masked R0 at s = {s}, 100 genes, stage B, against unmasked R0's q95 {q95:.5f}",
                         None, above_q95=int(sum(v > q95 for v in m.values())), n=len(m),
                         lognormal_exceedance=f(an.exceed(fit[0], fit[1], math.log(q95)), 3),
                         paired_rise=f(np.mean(rise)), paired_rise_se=f(np.std(rise, ddof=1) / math.sqrt(len(rise)))))
    c_d1 = sel(rows, cell="A", truth="D1")[0]["C_truth"]
    c_nq = sel(rows, cell="A", truth="NQ")[0]["C_truth"]
    for stage in ("P", "B"):
        ladder = []
        for g in an.SIZES:
            F = mean_c(rows, cell="A", truth="R0", genes=g, stage=stage)
            ladder.append({"genes": g, "floor": f(F), "D1": f(mean_c(rows, cell="A", truth="D1", genes=g, stage=stage)),
                           "D1_quadrature": f(math.hypot(c_d1, F)),
                           "NQ": f(mean_c(rows, cell="A", truth="NQ", genes=g, stage=stage)),
                           "NQ_quadrature": f(math.hypot(c_nq, F))})
        out.append(check(f"cleaning: does mean C = sqrt(C^2 + F^2) hold on cell A's ladder, stage {stage}", None,
                         ladder=ladder))
        arms = [("B", t, 300, None) for t in ("shift-LG-0.06", "shift-Q.INSECT-0.06", "shift-Q.MAMMAL-0.06",
                                               "shift-Q.MAMMAL-own", "shift-WAG-0.06")]
        arms += [("C", "profiles-C20", 300, None)] + [("D", "R0", 100, s) for s in (0.5, 1.0, 2.0)]
        eq = []
        for cell, truth, g, s in arms:
            m = mean_c(rows, cell=cell, method="nqc", truth=truth, genes=g, s=s, taxa=52, stage=stage)
            F = mean_c(rows, cell="A", truth="R0", genes=g, stage=stage)
            d1m = mean_c(rows, cell="A", truth="D1", genes=g, stage=stage)
            quad = math.sqrt(max(m * m - F * F, 0.0))
            eq.append({"arm": f"{cell} {truth}" + (f" s={s}" if s else ""), "genes": g, "mean_C": f(m),
                       "floor": f(F), "excess": f(m - F), "C_eq_quadrature": f(quad),
                       "C_eq_linear": f(c_d1 * (m - F) / (d1m - F)), "quadrature_over_smallest": f(quad / c_d1, 2)})
        out.append(check(f"cleaning: equivalent true C of each arm, stage {stage} (exploratory, two variants)", None,
                         arms=eq))
    return out


# ---------------------------------------------------------------- 4 thresholds and power

def thresholds(rows):
    out = []
    for n in (5, 10):
        out.append(check(f"thresholds: false-alarm rate of a plug-in q95 from n = {n} null replicates", None,
                         rate=f(stats.t.sf(an.Z95 / math.sqrt(1 + 1 / n), n - 1), 4)))
    table = []
    for g in an.SIZES:
        for stage in ("P", "B"):
            c0, c1 = vals(sel(rows, cell="A", truth="R0", genes=g, stage=stage)), \
                vals(sel(rows, cell="A", truth="D1", genes=g, stage=stage))
            (mu0, sd0), (mu1, sd1) = an.fitted_normal(c0), an.fitted_normal(c1)
            qpred = mu0 + stats.t.ppf(0.95, len(c0) - 1) * math.sqrt(1 + 1 / len(c0)) * sd0
            table.append({"genes": g, "stage": stage, "n": len(c0), "power_plugin": f(an.lognormal_power(c0, c1), 4),
                          "power_predictive": f(an.exceed(mu1, sd1, qpred), 4), "min_D1": f(min(c1)),
                          "max_R0": f(max(c0))})
    out.append(check("thresholds: power at D1, plug-in (041) against predictive threshold; smallest D1 and largest R0",
                     None, table=table))
    groups = defaultdict(list)
    for r in sel(rows, cell="A"):
        if r["truth"] in ("R0", "QB") and an.numeric(r.get("C_fit")):
            groups[(r["truth"], r["genes"], r["stage"])].append(r["C_fit"])
    for scale, tf in (("log", np.log), ("raw", lambda x: x)):
        z = []
        for v in groups.values():
            x = tf(np.asarray(v, dtype=float))
            z.extend((x - x.mean()) / x.std(ddof=1))
        w, pval = stats.shapiro(z)
        out.append(check(f"thresholds: pooled normality screen of {scale} C, cell A R0 and QB, P and B", None,
                         groups=len(groups), n=len(z), shapiro_w=f(w, 4), shapiro_p=f(pval, 3),
                         max_abs_z=f(np.max(np.abs(z)), 2)))
    return out


# ---------------------------------------------------------------- 5 climbs at the time cap

def climbs(rows):
    b = [r for r in rows if r["stage"] == "B" and r["method"] == "nqc"]
    cap = defaultdict(lambda: [0, 0])
    for r in b:
        key = f"{r['cell']} {r['genes']}" + (f" s={r['s']}" if r.get("s") is not None else "")
        cap[key][1] += 1
        cap[key][0] += r.get("stop") == "time cap"
    return [check("climbs: stage B endpoints ended by the time cap (of all B endpoints)", None,
                  total=int(sum(v[0] for v in cap.values())), of=len(b),
                  by_cell={k: f"{v[0]} of {v[1]}" for k, v in sorted(cap.items()) if v[0]})]


# ---------------------------------------------------------------- 6 theory

def theory(main, rows):
    held = {an.truth_label(ds["truth"]): columns(main, did) for did, ds in main.design["datasets"].items()
            if ds["replicate"] == 1000 and ds["kind"] == "simulate"}
    table = []
    for label, _ in TRUTHS:
        for g in an.SIZES:
            for stage in ("P", "B"):
                rs = sel(rows, cell="A", truth=label, genes=g, stage=stage)
                if not rs:
                    continue
                tcols = [columns(main, r["dataset"]) for r in rs]   # each replicate draws its own genes
                table.append({"truth": label, "genes": g, "stage": stage, "training_columns_mean": f(np.mean(tcols), 1),
                              "training_excess": msd(vals(rs, "training_excess")),
                              "heldout": msd(vals(rs, "heldout_difference")),
                              "expected_heldout": f(np.mean([-K_NQC / 2 * held[label] / c for c in tcols]), 3)})
    out = [check(f"theory: NQC training excess (expected {K_NQC / 2:g}) and held-out difference against "
                 f"-(k/2) x held-out/training columns, cell A", None, heldout_columns=held, table=table)]
    rs = sel(rows, cell="D", method="gtr20pi", arm="seeded", truth="R0", s=None, relaxed=False, stage="fitted")
    tcols = [columns(main, r["dataset"]) for r in rs]
    out.append(check(f"theory: seeded GTR20+F{{pi*}}, unmasked R0, 100 genes (expected excess {K_GTR20 / 2:g})", None,
                     training_excess=msd(vals(rs, "training_excess")), heldout=msd(vals(rs, "heldout_difference")),
                     expected_heldout=f(np.mean([-K_GTR20 / 2 * held["R0"] / c for c in tcols]), 3),
                     at_floor=msd(vals(rs, "at_floor")), above_99=msd(vals(rs, "above_99"))))
    return out


# ---------------------------------------------------------------- 7 floor-held rates

def floor(main, rows, truths):
    per = defaultdict(list)
    mismatches = []
    for r in sel(rows, cell="A", stage="B"):
        td = task_dir(main, r["id"])
        info = readers.read_info(read(td / "P" / "fit" / f"{pl.PREFIX}.NQC.info"))
        refs = [int(v) for v in info["references"].split(",")]
        lo = float(info["domain"].split(",")[0])
        Qh = readers.read_qmat(read(td / "B" / "B.qmat"))[0]
        ds = main.design["datasets"][r["dataset"]]
        pi = an.target_of(main, {"id": r["id"], "dataset": r["dataset"]})
        Qt = truths(ds["truth"], pi)
        z = chart.inverse(Qh, refs)
        pos = [(i, j) for i, free in enumerate(chart.free_destinations(refs)) for j in free]
        bound = np.zeros((20, 20), dtype=bool)
        for c in np.flatnonzero(z <= lo + BOUND_TOL):
            bound[pos[c]] = True
        if int(bound.sum()) != r["at_lower"]:
            mismatches.append(r["id"])
        off = ~np.eye(20, dtype=bool)
        e, fl, bnd = np.log(Qh[off] / Qt[off]), (pi[:, None] * Qt)[off], bound[off]
        quint = np.array_split(np.argsort(-fl, kind="stable"), 5)
        q5 = quint[4]
        sse = float(np.sum(e[q5] ** 2))
        per[r["genes"]].append({"at_lower": int(bnd.sum()), "by_quintile": [int(bnd[q].sum()) for q in quint],
                                "q5_rms": math.sqrt(sse / q5.size),
                                "q5_rms_without": math.sqrt(float(np.mean(e[q5][~bnd[q5]] ** 2))),
                                "q5_share": float(np.sum(e[q5][bnd[q5]] ** 2)) / sse})
    table = [{"genes": g, "fits": len(v), "at_lower": msd([x["at_lower"] for x in v]),
              "by_quintile_total": np.sum([x["by_quintile"] for x in v], axis=0).tolist(),
              "q5_rms": f(np.mean([x["q5_rms"] for x in v]), 3),
              "q5_rms_without_bound": f(np.mean([x["q5_rms_without"] for x in v]), 3),
              "q5_share_from_bound": msd([x["q5_share"] for x in v])} for g, v in sorted(per.items())]
    return [check("floor: cell A stage B coordinates at the domain's lower bound and the lowest flux quintile's error",
                  None, table=table, count_differs_from_record=mismatches)]


# ---------------------------------------------------------------- 8 the start

def start(pi):
    Qs = nqc.lg_seed(pi)[0]
    out = {}
    for label, name in TRUTHS:
        m = pl.rate_metrics(Qs, pl.truth(name, pi)[0], pi)
        out[label] = {"log_error_rms": f(m["log_error_rms"], 3), "twofold": m["twofold"],
                      "by_flux_quintile": [f(v, 3) for v in m["log_error_rms_by_flux_quintile"]]}
    return [check("start: LG at pi* (stage P's start) against each truth", None, **out)]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--main", required=True, help="the main study's extracted collect directory")
    ap.add_argument("--seeded", required=True, help="the seeded GTR20 arm's extracted collect directory")
    ap.add_argument("--checks", required=True, help="the laptop checks run (sim2.py checks) with its datasets")
    ap.add_argument("--out")
    ap.add_argument("--git", default="git")
    ap.add_argument("--allow-dirty", action="store_true")
    a = ap.parse_args()
    prov = common.provenance(a, SCRIPT, "sim2-audit", "exploratory", main=a.main, seeded=a.seeded, checks=a.checks)
    out = common.new_out(a.out, prov)
    main_run, seeded_run = an.Run(a.main), an.Run(a.seeded)
    if main_run.kind != "directory" or seeded_run.kind != "directory":
        sys.exit("--main and --seeded must be extracted run directories (fitted matrices are read)")
    prov["inputs"] = {"main": main_run.describe(), "seeded": seeded_run.describe()}
    truths = an.Truths()
    lnl = an.truth_lnls(main_run)
    rows = an.fit_rows(main_run, False, truths, lnl)[0] + an.fit_rows(seeded_run, True, truths, lnl)[0]
    pi = common.target_values()
    results = []
    for name, step in (("masking", lambda: masking(main_run, seeded_run, pi, a.checks)),
                       ("held-out set", lambda: heldout_set(main_run, seeded_run, pi, a.checks)),
                       ("cleaning", lambda: cleaning(rows)), ("thresholds", lambda: thresholds(rows)),
                       ("climbs", lambda: climbs(rows)), ("theory", lambda: theory(main_run, rows)),
                       ("floor", lambda: floor(main_run, rows, truths)), ("start", lambda: start(pi))):
        part = step()
        results += part
        print(f"{name}: {len(part)} rows", flush=True)
        common.save(out, prov, "SIM-2 audit: measurements", results)
    common.finish(out, prov, "SIM-2 audit: measurements", results)


if __name__ == "__main__":
    main()
