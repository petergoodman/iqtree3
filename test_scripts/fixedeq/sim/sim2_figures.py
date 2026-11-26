"""SIM-2's figures for sim2_analysis.py (CODE_PLAN.md 3.8): vector PDF and SVG, one y-axis per panel, a validated
colour-blind-safe categorical palette (the dataviz skill's reference light palette, slots 1 to 5: every hard check
passed by its validate_palette.js on 2026-11-25; contrast below 3:1 for slots 3 to 5, relieved by marker shapes,
legends and analysis.md's tables). Means carry MCSE bars; replicates are the small points behind them."""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

SERIES = ("#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4")
MARKERS = ("o", "s", "^", "D", "v")
MUTED, INK, INK2 = "#8a8985", "#0b0b0b", "#52514e"
TRUTHS = ("R0", "D1", "NQ", "QB")
plt.rcParams.update({"font.size": 9, "axes.titlesize": 9, "axes.labelsize": 9, "legend.fontsize": 8,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": INK2,
                     "axes.labelcolor": INK, "text.color": INK, "xtick.color": INK2, "ytick.color": INK2,
                     "axes.grid": True, "grid.color": "#e5e5e2", "grid.linewidth": 0.6, "lines.linewidth": 1.5,
                     "lines.markersize": 5, "legend.frameon": False, "svg.fonttype": "none", "pdf.fonttype": 42})


def stat(cells, estimand, **where):
    return next((c for c in cells if c["estimand"] == estimand and all(c.get(k) == v for k, v in where.items())), None)


def save(fig, out, name):
    out.mkdir(parents=True, exist_ok=True)
    paths = []
    for ext in ("pdf", "svg"):
        fig.savefig(out / f"{name}.{ext}", bbox_inches="tight")
        paths.append(str(out / f"{name}.{ext}"))
    plt.close(fig)
    return paths


GENES_LABEL = "Genes in the training data (count)"


def genes_axis(ax, genes, label=True):
    ax.set_xscale("log")
    ax.set_xticks(genes)
    ax.set_xticklabels([str(g) for g in genes])
    ax.minorticks_off()
    if label:
        ax.set_xlabel(GENES_LABEL)


def mean_line(ax, xs, sms, color, marker, label, dashed=False, offset=1.0):
    pts = [(x * offset, s["mean"], s.get("mcse_mean") or 0.0) for x, s in zip(xs, sms) if s and "mean" in s]
    if not pts:
        return
    x, y, e = map(np.array, zip(*pts))
    ax.errorbar(x, y, yerr=e, color=color, marker=marker, ls="--" if dashed else "-", capsize=2, label=label,
                mfc="white" if dashed else color, lw=1.2 if dashed else 1.5)


def fig_circulation(res, rows, out):
    """1. C-hat against gene count in cell A, by truth, P and B; the dial truths' C marked."""
    a = [r for r in rows if r["cell"] == "A"]
    genes = sorted({r["genes"] for r in a})
    if not genes:
        return []
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.2), sharey=True)
    for ax, stage in zip(axes, ("P", "B")):
        for i, truth in enumerate(t for t in TRUTHS if any(r["truth"] == t for r in a)):
            pts = [(r["genes"] * (1 + 0.04 * (i - 1.5)), r["C_fit"]) for r in a
                   if r["truth"] == truth and r["stage"] == stage and r.get("C_fit")]
            if pts:
                ax.scatter(*zip(*pts), s=6, color=SERIES[i], alpha=0.35, lw=0)
            mean_line(ax, genes, [stat(res["cells"], "C_fit", cell="A", truth=truth, genes=g, stage=stage)
                                  for g in genes], SERIES[i], MARKERS[i], truth, offset=1 + 0.04 * (i - 1.5))
        for c, name in ((0.00577, "D1's C"), (0.0577, "NQ's C")):
            ax.axhline(c, color=MUTED, ls=":", lw=1)
            ax.text(genes[-1], c * 1.08, name, color=INK2, ha="right", fontsize=7)
        genes_axis(ax, genes)
        ax.set_yscale("log")
        ax.set_title(f"Stage {stage}" + (" (IQ-TREE, 20 rounds)" if stage == "P" else " (oracle climb)"))
    axes[0].set_ylabel("Fitted circulation Ĉ (unitless)")
    axes[1].legend(title="Truth", loc="lower left")
    return save(fig, out, "fig1_circulation")


def fig_power(res, out):
    """2. Power at C = 0.00577 against gene count, P and B, with MCSE bars and the 0.8 line."""
    pw = [p for p in res["power"] if p.get("power") is not None]
    if not pw:
        return []
    fig, ax = plt.subplots(figsize=(3.6, 3.0))
    genes = sorted({p["genes"] for p in pw})
    for i, stage in enumerate(("P", "B")):
        sel = sorted((p for p in pw if p["stage"] == stage), key=lambda p: p["genes"])
        mean_line(ax, [p["genes"] for p in sel], [{"mean": p["power"], "mcse_mean": p.get("mcse")} for p in sel],
                  SERIES[i], MARKERS[i], f"stage {stage}", dashed=stage == "P", offset=1 + 0.03 * (i - 0.5))
    ax.axhline(0.8, color=MUTED, ls=":", lw=1)
    genes_axis(ax, genes)
    ax.set_ylim(-0.02, 1.02)
    ax.set_ylabel("Power at C = 0.00577 (probability)")
    ax.legend(loc="lower right")
    return save(fig, out, "fig2_power")


def fig_quintiles(res, rows, out):
    """3. RMS log error by true-flux quintile against gene count at B (P dashed), per truth; log 1.25 marked."""
    a = [r for r in rows if r["cell"] == "A"]
    truths = [t for t in TRUTHS if any(r["truth"] == t for r in a)]
    genes = sorted({r["genes"] for r in a})
    if not truths:
        return []
    ramp = plt.get_cmap("Blues")(np.linspace(0.95, 0.4, 5))   # quintile 1, the highest flux, darkest
    fig, axes = plt.subplots(1, len(truths), figsize=(1.9 * len(truths) + 0.6, 3.0), sharey=True, squeeze=False)
    for ax, truth in zip(axes[0], truths):
        for q in range(5):
            for stage in ("B", "P"):
                sms = [stat(res["cells"], f"log_error_rms_by_flux_quintile_q{q + 1}", cell="A", truth=truth, genes=g,
                            stage=stage) for g in genes]
                mean_line(ax, genes, sms, ramp[q], "o", f"q{q + 1}" if stage == "B" else None, dashed=stage == "P")
        ax.axhline(np.log(1.25), color=MUTED, ls=":", lw=1)
        genes_axis(ax, genes, label=False)
        ax.set_yscale("log")
        ax.set_title(truth)
    axes[0][0].set_ylabel("RMS log error of the rates (natural log)")
    axes[0][-1].legend(title="True-flux\nquintile", loc="upper left", bbox_to_anchor=(1.02, 1), fontsize=7)
    fig.supxlabel(GENES_LABEL, fontsize=9, y=0.0)
    fig.text(0.5, -0.07, "Solid: stage B; dashed, open: stage P; dotted: log 1.25 (rates within 25%)", ha="center",
             color=INK2, fontsize=7)
    return save(fig, out, "fig3_quintiles")


def fig_robustness(res, rows, out):
    """4. C-hat at B for R0 and the aim 4 arms at their gene count, R0's q95 marked, D1 and NQ for scale."""
    b = [r for r in rows if r["cell"] in ("B", "C", "E") and r["stage"] == "B"]
    if not b:
        return []
    genes = b[0]["genes"]
    cats = [("R0", lambda r: r["cell"] == "A" and r["truth"] == "R0"),
            ("QB", lambda r: r["cell"] == "A" and r["truth"] == "QB")]
    cats += [(t.replace("shift-", "shift ").replace("-", " TV ", 1), (lambda t: lambda r: r["cell"] == "B" and
                                                                       r["truth"] == t)(t))
             for t in sorted({r["truth"] for r in b if r["cell"] == "B"})]
    cats += [("C20 profiles", lambda r: r["cell"] == "C"), ("R0, 26 taxa", lambda r: r["cell"] == "E" and
                                                             r["truth"] == "R0"),
             ("D1", lambda r: r["cell"] == "A" and r["truth"] == "D1"),
             ("NQ", lambda r: r["cell"] == "A" and r["truth"] == "NQ")]
    fig, ax = plt.subplots(figsize=(6.4, 3.2))
    for i, (name, sel) in enumerate(cats):
        vals = [r["C_fit"] for r in rows if r["stage"] == "B" and r["genes"] == genes and sel(r) and r.get("C_fit")]
        if not vals:
            continue
        color = SERIES[1] if name in ("D1", "NQ") else SERIES[0]
        ax.scatter(np.full(len(vals), i), vals, s=8, color=color, alpha=0.4, lw=0)
        m, e = np.mean(vals), (np.std(vals, ddof=1) / np.sqrt(len(vals)) if len(vals) > 1 else 0.0)
        ax.errorbar([i + 0.25], [m], yerr=[e], color=color, marker="o", capsize=2)
    q = next((r for r in res["reference"] if r["truth"] == "R0" and r["genes"] == genes and r["stage"] == "B"), None)
    if q and q.get("q95"):
        ax.axhline(q["q95"], color=MUTED, ls=":", lw=1)
        ax.text(len(cats) - 0.5, q["q95"] * 1.06, "R0's 95th percentile", color=INK2, ha="right", fontsize=7)
    ax.set_xticks(range(len(cats)))
    ax.set_xticklabels([c[0] for c in cats], rotation=35, ha="right")
    ax.set_yscale("log")
    ax.set_ylabel(f"Ĉ at stage B, {genes} genes (unitless)")
    ax.grid(axis="x", visible=False)
    ax.scatter([], [], color=SERIES[0], label="reversible truths (nulls)")
    ax.scatter([], [], color=SERIES[1], label="non-reversible truths, for scale")
    ax.legend(loc="upper left")
    return save(fig, out, "fig4_robustness")


MASK_SERIES = (("NQC P", "NQC"), ("NQC B", "NQC"), ("GTR20+F{pi*}", "seeded"), ("frequency replacement", "seeded"),
               ("GTR20+F as fitted", "seeded"))


def fig_masking(res, out):
    """5. Held-out lnL minus the truth's and RMS log error against masking strength, by method; seeded arm in colour,
    the default-seed GTR20+F{pi*} (failed, risk 30) in grey."""
    m = res["masking"]
    truths = [t for t in ("R0", "NQ") if any(r["truth"] == t for r in m)]
    if not truths:
        return []
    fig, axes = plt.subplots(2, len(truths), figsize=(3.4 * len(truths), 5.4), sharex=True, squeeze=False)
    for col, truth in enumerate(truths):
        for row, (est, ylabel) in enumerate((("heldout_difference", "Held-out lnL − truth's (lnL units)"),
                                             ("log_error_rms", "RMS log rate error (natural log)"))):
            ax = axes[row][col]
            series = [(lab, arm, SERIES[i], MARKERS[i]) for i, (lab, arm) in enumerate(MASK_SERIES)] + \
                [("GTR20+F{pi*}", "default seed", MUTED, "x")]
            for lab, arm, color, marker in series:
                sel = sorted((r for r in m if r["method"] == lab and r["arm"] == arm and r["truth"] == truth
                              and r["estimand"] == est), key=lambda r: r["s"])
                if sel:
                    mean_line(ax, [r["s"] for r in sel], sel, color, marker,
                              f"{lab} ({arm})" if arm != "NQC" else lab, dashed=arm == "default seed")
            ax.set_xticks([0, 0.5, 1, 2])
            if row == 1:
                ax.set_xlabel("Masking strength s (0 = unmasked)")
            if col == 0:
                ax.set_ylabel(ylabel)
            if row == 0:
                ax.set_title(truth)
    handles, labels = axes[0][0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(0.5, 0.0), ncol=3, fontsize=7)
    return save(fig, out, "fig5_masking")


def fig_stopping(res, out):
    """6. B minus P in cell A against gene count (lnL gain; change in C-hat), by truth; risk 28's split for NQ at P
    and B by pair-flux quintile."""
    st = [r for r in res["stopping"] if r["cell"] == "A"]
    if not st:
        return []
    genes = sorted({r["genes"] for r in st})
    fig, axes = plt.subplots(1, 3, figsize=(9.6, 3.0))
    for i, truth in enumerate(t for t in TRUTHS if any(r["truth"] == t for r in st)):
        for ax, est in zip(axes[:2], ("gain", "C_fit B-P")):
            sms = [next((r for r in st if r["truth"] == truth and r["genes"] == g and r["estimand"] == est), None)
                   for g in genes]
            mean_line(ax, genes, sms, SERIES[i], MARKERS[i], truth, offset=1 + 0.04 * (i - 1.5))
    for ax, ylabel in zip(axes[:2], ("B's lnL gain over P (lnL units)", "Ĉ at B minus Ĉ at P (unitless)")):
        genes_axis(ax, genes)
        ax.set_ylabel(ylabel)
    axes[0].set_yscale("log")
    axes[1].axhline(0, color=MUTED, lw=1)
    axes[0].legend(title="Truth", loc="upper left")
    ramp = plt.get_cmap("Blues")(np.linspace(0.45, 0.95, len(genes)))
    ax = axes[2]
    for j, g in enumerate(genes):
        for stage in ("P", "B"):
            ys = [stat(res["cells"], f"pair_sum_log_error_by_quintile_q{q}", cell="A", truth="NQ", genes=g,
                       stage=stage) for q in range(1, 6)]
            mean_line(ax, list(range(1, 6)), ys, ramp[j], "o", f"{g} genes" if stage == "B" else None,
                      dashed=stage == "P")
    ax.set_xticks(range(1, 6))
    ax.set_xlabel("True pair-flux quintile (1 = highest)")
    ax.set_ylabel("RMS log error of pair-sum flux, NQ")
    ax.set_yscale("log")
    ax.legend(loc="upper left", fontsize=7)
    fig.text(0.83, -0.04, "Solid: stage B; dashed, open: stage P", ha="center", color=INK2, fontsize=7)
    fig.tight_layout()
    return save(fig, out, "fig6_stopping")


def figures(res, rows, out):
    """Every figure, with the paths written; a figure without data is skipped."""
    out = Path(out)
    made = {}
    for name, fn in (("circulation", lambda: fig_circulation(res, rows, out)), ("power", lambda: fig_power(res, out)),
                     ("quintiles", lambda: fig_quintiles(res, rows, out)),
                     ("robustness", lambda: fig_robustness(res, rows, out)), ("masking", lambda: fig_masking(res, out)),
                     ("stopping", lambda: fig_stopping(res, out))):
        made[name] = fn()
    return made
