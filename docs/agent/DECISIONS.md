# Decisions

The active rules for this project's code, tests and method. Each entry states its rule as it
stands now. A superseded rule is rewritten in place and its "Since" line updated; the earlier
wording is in git and in `docs/agent/archive/DECISIONS_2026-09-23_to_2026-10-22.md`, which also
keeps the full reasoning, evidence and source anchors of every entry up to that date. Numbers are
permanent and never reused; the number map at the end gives the home of each retired number.

An entry is added only when Peter chooses between real alternatives and the choice constrains
later code, tests or method (CLAUDE.md, "Records"). Where the code does not yet meet a rule, the
gap is listed in `CODE_PLAN.md` section 4 under the slice that closes it, not here.

The D entries carry the IDs of the design synthesis
(`design/project2_unified_discrepancy_synthesis.md`, section 1). A change to one names, in its
"Since" line, the items of the synthesis's section 13: the affected ID, the evidence, whether the
estimand or only the implementation changes, the regression implications, and whether finished
comparisons must be rerun.

Entry format: **Rule**, **Why**, **Not chosen** or **Retained**, **Since**; at most 12 lines,
with symbol names rather than line numbers (`CODE_PLAN.md` section 5 holds the anchors). The
family throughout: 20-state generators with positive off-diagonal rates, zero row sums, π*Q = 0
and unit mean rate at π*, 360 free parameters, containing the 189-parameter reversible family.

## Principles

### 001. Develop on the fork's `nq-constrained-pi` branch, for an eventual upstream pull request

**Rule.** All work happens on `nq-constrained-pi` of `petergoodman/iqtree3`, or on a side branch
off it for work kept apart from the code a study uses, merged back by merge or fast-forward, never
rebased or squashed; code for the maintainers goes on branches off `master` as new commits (047),
which squash nothing, and nothing is committed to `master` or pushed to `iqtree/iqtree3`. The work
is to be offered upstream after testing, so every change to a shared IQ-TREE file is opt-in or
behaviour-preserving.
**Why.** Peter's intent. A `master` that mirrors upstream keeps syncing a fast-forward, and opt-in
changes keep the pull request reviewable. A side branch keeps `nq-constrained-pi` at the code a
running study uses and the side work easy to drop; the records cite commit hashes.
**Not chosen.** A permanent private fork, which would allow invasive edits but forfeit
contribution.
**Since** 2026-09-23; side branches 2026-11-20, code-only branches 2026-11-29 (Peter, CR). Git: `CLAUDE.md`.

### 047. CR keeps outputs bitwise; the maintainers get a code-only branch

**Rule.** CR (`CODE_PLAN.md` section 4; test in 3.9) ran on the side branch `nqc-consolidate`, since merged
back, making only changes that keep outputs bitwise at `-T 1` to the latest gate binary (now `25d78d6e`),
and one labelled commit of the review's message and help fixes and `.NQC.info`'s decision citation; the
chart joins the class's files (012); NQC's comments take IQ-TREE's style, citing none of the fork's
records. Tier B waits for the final stage before the upstream merge; the review's section 1.3 copies stay,
unoffered. The maintainers get a code-only branch off `master`, source diffs only, its message saying so
and that a PR branch follows.
**Why.** Validation covers submitted code only while its outputs match the validated binary. IQ-TREE has
no unit tests and no comments citing design records; the copies (about 85 lines) weigh less than its edits.
**Not chosen.** A pull request from `nq-constrained-pi`; an emailed diff; tier B in CR; offering the copies'
removal (the review's advice); comments citing the records, with or without a pointer to them.
**Since** 2026-11-29 (CR step 2), comments and `.info` line 2026-11-30 (CR plan), merged back 2026-12-07 (Peter).

### D06. Change only the map from coordinates to generator, and no other IQ-TREE behaviour

**Rule.** IQ-TREE's likelihood engine, transition matrices, pruning, and branch, rate and tree
algorithms are reused. The substantive change is the map from 360 optimizer variables to a valid
Q in nQMaker's shared-matrix update (step 3a), with π* as the root distribution. Target, chart
metadata and references survive construction, linking, checkpoint and export, and linked objects
agree on them before optimization. No IQ-TREE behaviour changes beyond what the constraint
requires, even where a change would improve IQ-TREE. Outer reselection is orchestrated explicitly.
**Why.** Synthesis section 7; the maintainers' advice of caution with `ModelMarkov` and to leave
the optimizer unchanged; a small pull request. ModelFinder rejects sets that mix reversible and
non-reversible models (`mixRevNonrev`).
**Retained.** A thin external driver for the outer loop first, native integration later.
**Since** 2026-09-23; revised 2026-10-22 to state the rule Peter set on 2026-10-05 and applied in
027 and 029 (wording only; estimand unchanged, no regression or rerun).

## Method

### D01. Parameterize the family by jump-chain log-ratios, the only compiled chart

**Rule.** Per row, 18 log-ratios against a fixed reference destination; a stable row softmax
gives the jump matrix K; one stationary solve νK = ν; exit rates ν_i/π*_i. References are the
row maxima of LG rebuilt at π*, ties to the lower amino-acid index, shared by every linked object
and start (011). No positive-ratio or T3 chart, benchmark or chart selector is compiled; the
oracle's positive-ratio and T3 code stays as a Python test reference.
**Why.** Both charts cover the family one-to-one (synthesis section 3.1); log coordinates scored
higher in three of four eight-state fits (sections 10.3, 10.4), evidence for a starting choice,
not a theorem. The decks the maintainers accepted present this chart only.
**Not chosen.** Compiled positive weights as a benchmark; T3 as a second backend (former D04).
**Since** 2026-09-23; revised 2026-10-07 by 028 (D01 and D04; Peter's direction; implementation
only, estimand unchanged; no regression or rerun).

### D02. Use a scale-aware finite-difference step

**Rule.** NQC's derivative step is h_k = η max(s_k, |x_k|) with s_k = 1 and η = 1e-4 (a
reproducible starting setting, not a validated constant), reached from both the single-model and
the linked path (005). Existing models keep the legacy step.
**Why.** IQ-TREE's step 1e-4 |x_k| collapses near zero for signed coordinates: one logit's
relative derivative error was about 9.6e-2 at z = 1e-6 and 6.4 at z = 1e-8 (synthesis section
10.2). Linked training optimizes the `PartitionModel` object, which a class override misses.
**Retained.** The legacy rule as a diagnostic control; analytic gradients later.
**Since** 2026-09-23.

### D03. Declare numerical domains explicitly and report their effect

**Rule.** Coordinate bounds are explicit and recorded for every run (default and option: 007);
the default was chosen from converged peaks (S3c's first part). Bound activity is reported,
final scientific runs include a domain-expansion sensitivity check, and an imported matrix is
never clipped to a box. A start is not checked against the box.
**Why.** A finite box restricts the family, and boxes in different charts are different sets of
matrices (synthesis section 4.2).
**Retained.** Wider limits when bounds are active or sensitivity checks move the solution; a
boundary-capable method if exact zero rates are needed (D10).
**Since** 2026-09-23; start clause removed 2026-10-05 by 027 (implementation only); default
chosen 2026-10-25 (D03; S3c's first part; the default estimand widens to [log 1e-5, log 1e5]; no
regression effect, legacy models never read it; finished comparisons keep their recorded box).

### D05. Build the first seed and the guide candidates at the target

**Rule.** The default start is LG rebuilt at the target, q_ij = R_ij π*_j at unit mean rate. The
fitted `GTR20+F{π*}`, seeded per 046, is an additional start and the nesting incumbent (025). Guide
candidates are LG, WAG and JTT rebuilt at π*, with empirical and optimized frequency variants
suppressed (S6).
**Why.** One composition convention across every stage; guide candidates only select models and
trees per alignment (synthesis section 6.2). LG normalized at its own frequencies is a valid
start whose exchangeabilities are not LG's.
**Retained.** Empirical guide candidates and transported starts, as sensitivity arms.
**Since** 2026-09-23; the GTR20 fit's seed 2026-11-24 (046).

### D07. Take one explicit, immutable target and never floor it silently

**Rule.** The fitter consumes one explicit, strictly positive, normalized π* in IQ-TREE's state
order, and never re-estimates, floors, renormalizes after construction or replaces it. Its
provenance is the pooled composition of the original training data through IQ-TREE's estimator,
computed once and held fixed across cleaning treatments, with estimator, ambiguity and gap
treatment, smoothing and exact values recorded. An estimator floor is a declared procedural
choice; values the backend cannot support (below `min_state_freq` or `ZERO_FREQ`) are refused.
**Why.** Synthesis section 8.
**Retained.** Other declared estimators, and supported small positive targets.
**Since** 2026-09-23.

### D08. Plan reversible, unrestricted and transport comparison arms

**Rule.** The scientific comparison includes original-data and cleaned-data reversible and
unrestricted fits, the cleaned reversible fit with frequency replacement, the reversible refit at
π*, the general refit at π* (this project's estimate), and the cleaned unrestricted fit
transported to π* by fixed flux and by T3 without refitting. Frozen matrices are evaluated on the
same held-out data. The transport arms need no compiled T3 and do not block the implementation.
**Why.** Since π* e^{tQ} = π*, every tip marginal is fixed and a wrong target can produce
apparent circulation; simulations at correct and perturbed targets come before circulation is
read as biology (synthesis section 9.1).
**Since** 2026-09-23.

### D09. Adopt the corrected mathematical qualifications

**Rule.** These override conflicting prose in the older design documents. (1) With raw rates in
[l, u], the gauge-fixed T3 triangle tilt satisfies |h'| ≤ (3/2) log(u/l), 20.72 for [1e-4, 100],
so a bound of 12 does not contain that box. (2) q_ij ≤ 1/(2 π*_i). (3) Suprema over nested
domains are ordered but independently attained local fits need not be, so the smaller model's fit
and nuisances are imported as an incumbent. (4) An interior true parameter does not imply an
interior sample maximum. (5) The root-split singularity under reversibility means the 171 and
19 parameter differences need not give chi-square references. (6) Frequency replacement in
asymmetric factors can give a valid generator but loses target stationarity; fixing root
frequencies alone is not the constraint. (7) No global optimum is claimed; the BFGS inverse
Hessian is not a covariance.
**Why.** Synthesis section 9.2.
**Since** 2026-09-23.

### D10. Keep direct balanced flux as an independent reference and defer EM

**Rule.** Direct balanced-flux fitting, f = f0 + Zy with a feasible constrained solver, is a
small-problem reference (S5) and a possible boundary-capable backend. Constrained
substitution-history EM is deferred; if built, the normalized M step is preferred. Penalty and
projection methods do not substitute for the constrained maximum-likelihood estimate.
**Why.** Synthesis section 9.3.
**Retained.** EM, for persistent optimization failures, exact boundary fits, or gradient
infrastructure.
**Since** 2026-09-23.

### 039. Fit with NONREV's optimization process; compare fits under one declared protocol

**Rule.** NQC's matrix fit uses NONREV's optimization process (IQ-TREE's optimizer and round rules)
unless there is a clear reason to depart; problems in it are noted for the maintainers, not fixed.
Each compared fit in SIM-2 and S7 has one declared stopping setting, its ending rule and a check that
conclusions survive relaxed settings or a reference fit. In SIM-2 every NQC fit runs IQ-TREE capped at
20 linked rounds (stage P), then the oracle's z climb from P's endpoint (stage B, stall rule and caps
in `CODE_PLAN.md` 3.8); B is a peak only where `flux.certificate` passes (021), else "highest found";
GTR20 fits are capped at 20, seeded per 046, checked by relaxed refits; default rounds compared at 300. S7's setting: reopened by 048.
**Why.** S3c: endpoints up to 4.2 below converged peaks; where fits stop reversed two of three
comparisons. The cap moved Ĉ ≤ 0.0005 at 30 genes; at 100 the capped fit sat ≥ 90 below B, Ĉ 0.0017 off.
**Not chosen.** IQ-TREE's L-BFGS-B for NQC, revisited if SIM-2 shows arm differences the size of the
stopping shortfall; relaxed settings alone; z climbs read as certified peaks (risk 27's false peak).
**Since** 2026-10-25; SIM 2026-11-07; certificate 2026-11-16, threshold 2026-11-17; cap 2026-11-18; P and B 2026-11-19; GTR20 seed 2026-11-24 (Peter).

### 040. Validate the estimator by simulation in two slices after S5

**Rule.** Two simulation slices follow S5 (contents: PLAN.md's slice table, `CODE_PLAN.md`
section 4): SIM-1, then SIM-2, whose cluster runs may overlap S6 if S6 changes no code NQC's fits
use; both close before S7; SIM-2 runs only once Peter approves its plan (section 3.8; arms in 045).
Trees, per-gene settings, truths (NQ.bird, Q.bird, LG) and composition (NQ.bird's) come from bird
data, removal statistics from outside the mammal study data. S7 adds 041's null bootstrap and a
recovery bootstrap from the real NQC fit.
**Why.** QMaker and nQMaker validate only on held-out data; no source found measures circulation
under a wrong target (archive, SIM plan); the slices need nothing from S6; exact fits pick SIM-2's
scenarios. Mammal-derived truths would presuppose the answer; S7's bootstraps carry the study data.
**Not chosen.** Simulation inside S7; simulating root placement, non-stationary lineages or CLOAK
realignment; a second simulator; an estimated-target arm; full-workflow recovery; mammal or Pfam data.
**Since** 2026-11-07 (Peter); bird data 2026-11-16 (Peter).

### 041. Judge non-reversibility by its size against simulated distributions

**Rule.** Non-reversibility is claimed from one primary circulation statistic, fixed before any
real data are read: C = Σ_{i<j} |f_ij − f_ji| / Σ_{i≠j} f_ij, f_ij = π*_i q_ij, 0 when reversible.
C is compared with its distribution under reversible truths: SIM-2's false-circulation scenarios
and, decisively, S7's parametric bootstrap from the real cleaned data's reversible fit. The
likelihood-ratio statistic is reported, not used as the test. The smallest effect of interest is
C = 0.00577, a tenth of NQ.bird's 0.0577; SIM-2 measures power at it directly (045).
**Why.** At about a million columns any misspecification makes the test significant, a 5% tail needs
hundreds of full-scale replicates and chi-square references need not hold (D09 item 5); held-out
likelihood cannot catch a wrong target, which shifts training and test data alike. C is scale-free.
**Not chosen.** A likelihood-ratio test calibrated by parametric bootstrap at 5%; chi-square
references; per-pair net fluxes as the primary statistic; the smallest effect read as a rise in Ĉ.
**Since** 2026-11-07 (Peter); C 2026-11-16, smallest effect 2026-11-18 (Peter, on the agent's advice).

### 043. Fit the study with `-p` at Level 2 on a fixed, rooted species tree

**Rule.** The study's empirical fits (S7; about 1,000 training alignments, OrthoMaM v12 expected)
use the edge-linked partition model (`-p`) at Level 2, the matrix alternated with branch lengths
and rate parameters, on a fixed, rooted species tree; SIM-2's fits use `-p` on the true rooted
tree (Level 1, one size at Level 2). This is 016's root policy for scientific runs: the species
tree's root, not searched.
**Why.** QMaker and nQMaker fitted clade data with `-p`; IQ-TREE recommends `-p` for typical
analyses; a non-reversible likelihood needs one defensible root, which `-S` gene trees rooted one
by one (016) lack. Level 2 is nQMaker's step 3, the step NQC changes. Accepted cost: about 31% of
mammal ortholog gene trees disagree with the species tree (Wheeler et al.), which `-p` ignores.
**Not chosen.** `-S` (a sensitivity arm is S7's to decide); Level 1 (branch lengths from another
model); Level 3 (S6's driver, up to three rounds); a topology estimated within the study.
**Since** 2026-11-16 (Peter); S7's training setting reopened by 048 (2026-12-17).

### 044. Move a truth to another composition by T3 transport

**Rule.** A simulation that needs a truth at a composition other than its own moves it by T3
transport: its T3 strengths and cycle affinities are kept and its potentials re-balanced at the new
composition (`t3.inverse`, `t3.build`), which for a reversible truth is frequency replacement. This
covers SIM-1's screen (global shift, per-gene composition, site profiles) and SIM-2's perturbed targets.
**Why.** One rule for reversible and non-reversible truths that reduces to the usual reversible
convention, with code in the oracle. Transport alone moves C (NQ.bird 0.0577 to 0.0527 at a total
variation of 0.062 toward LG's composition), so circulation is compared with the transported truth's.
**Not chosen.** T1, fixed flux (`chart.transfer_seed`, which is also the jump-chain transfer): it keeps
C but gives a reversible truth non-standard exchangeabilities.
**Since** 2026-11-16 (Peter; SIM-1 plan).

### 045. SIM-2 measures recovery and circulation in these arms

**Rule.** SIM-2 measures recovery (per-rate log error with high- and low-flux rates apart and risk
28's cause; net-flux error; held-out lnL), Ĉ under reversible truths, and power from dial truths near
041's smallest effect at each gene count. Arms: targets off by up to total variation 0.06 (044) toward
built-in model compositions, used only as directions, never as truths or data (the one exception to
040's mammal and Pfam data); SIM-1's site profiles (S3) at 52 taxa; masking likelier the rarer a
residue is in its column, at several strengths, one from CLOAK v0.3.0 on BAliBASE 3.0; 26 against 52.
**Why.** Pilot: Ĉ is not the reversible Ĉ plus C. Screen: false C 0.0051 at a target off by 0.062; S3
0.0071; column masking 0.034 at a 13.3% 52 taxa cannot reach. Bird-locus axes move rare residues 7-fold.
**Not chosen.** A 190-taxon arm (S7's bootstrap runs at 190); discordance (it cut NQ.bird's C by
0.0027, so real-data power may fall below SIM-2's); CLOAK on simulated alignments; 4-taxon repeats;
directions along per-locus bird composition axes.
**Since** 2026-11-18 (Peter, risk 25); directions 2026-11-19 (Peter, SIM-2's plan).

### 046. SIM-2 adds a seeded GTR20 arm; every later GTR20 fit uses its seed rule

**Rule.** Every GTR20 fit from SIM-2's seeded arm on (D05's start and incumbent, 025's carry, S7's
reversible arm) starts from `--init-model` with every exchangeability 10 and Tyr–Val p: IQ-TREE then
fixes Tyr–Val at p and allows [1e-4/p, 100/p] × it; p = 0.05, chosen by Peter against the laptop rule's
0.02 (`CODE_PLAN.md` 3.8). A rate above 99 is reported, flagged and counted, never refitted. SIM-2's new
arm, "GTR20 seeded", fits cell D's 176 GTR20 tasks (Dr's included) on round 1's data, binaries and
settings as its own study (`sim2_gtr20.py`, sbatch, run directory, three jobs) and is D's primary
reversible arm; round 1's "default seed" arm is kept and reported as failed by risk 30; cell F stands.
**Why.** The default seed fixes Tyr–Val at 10 within [1e-4, 100] (risk 30): on R0 the fits sat 339 below
the truth's lnL. At 30 genes seeded fits beat it by 99 to 100, I–V drifting to 100 at under 1 lnL's cost.
**Not chosen.** The default-seed arm alone; no reversible comparison in D; `--init-exchange LG` (at most
427 ×); seeding at the truth; editing IQ-TREE's bounds; p = 0.1; p = 0.02 (1.43 × the time, round cap).
**Since** 2026-11-24 (Peter; p and the reported ceiling after the laptop calibration, the same day).

### 048. S7's primary analysis follows Wheeler et al.'s pipeline, with this study's matrices

**Rule.** S7's primary analysis takes the main steps of Wheeler et al. 2026's best-model pipeline (doi:10.1093/molbev/msag182,
Fig. 3's top row), the same software but this study's versions and settings: their deposited OrthoMaM v12 loci and split
(github.com/phylowheeler/CLOAK at `d846718c`); Muscle5 realignment of every locus at its defaults; Divvier-pf on the
training loci only; training; frequency replacement or NQC's counterpart; one gene tree per unfiltered test locus;
Lin–Rajan–Moret distance to the deposited species tree, paired per locus against the unfiltered-trained baseline. Training
and stopping settings (039 and 043 reopened for S7), arms, π*'s source and the criterion stay open (PLAN.md, next step).
**Why.** Timing; gene-tree accuracy is the practical claim; SIM-2's audit found masking alone can raise Ĉ.
**Not chosen.** A new subset or split; Wheeler et al.'s exact versions and QMaker settings; filtering the test loci
(CLOAK); held-out likelihood as the primary endpoint.
**Since** 2026-12-17 (Peter).

## Model class

### 002. NQC is a `ModelProtein` subclass built through a protected constructor

**Rule.** The model is `ModelNonrevFixedEq` (`model/modelnonrevfixedeq.{h,cpp}`), public name
"NQC", held in one constant. `createModel` dispatches the name at the top of its
chain, so non-protein data reach NQC's own refusal. The base is built through a protected
`ModelProtein` constructor that reads no model; NQC then reads its seed as NONREV's branch of
`ModelProtein::init` does (the `--init-model` name or file, else LG, tree adaptation off), without
`rescaleRates`. `NONREV` and `ModelProtein::init` are unchanged.
**Why.** Tip likelihoods for B, Z and J must match NONREV and GTR20 for nesting; `createModel`
holds the models block. The public constructor reads a named model with tree adaptation on, which
unroots a rooted `-te` tree (against 016). A common seed scale changes nothing beyond rounding.
**Not chosen.** A name branch in `ModelProtein::init`; a `ModelMarkov` subclass; a base built
under the name NONREV.
**Since** 2026-09-23; revised 2026-10-20 (031, 034 item 6), 2026-10-21 (035 item 1); name kept 2026-12-06 (Peter).

### 003. The 360 coordinates are the model's state, checkpointed losslessly

**Rule.** NQC's 360 log-ratio coordinates are its authoritative state; `rates[]` and
`rate_matrix` are derived. The class saves under its own keys, at 17 digits: chart and version,
target (from `state_freq` from S3a), references, coordinates, domain, derivative policy, fixed
status, and the accepted fit's scores, bounds and residuals with fit and evaluation counts (S3a).
Restore verifies target, references, chart and domain, rejects a mismatch, recomputes the derived
bounds and residuals and keeps the larger count; with none of the keys it leaves the model as is.
**Why.** The pinned quantity is a jump weight, not a rate (synthesis section 7.1). IQ-TREE writes
checkpoint doubles at 10 digits, and the default +I+G path saves and restores the model during
ordinary fits, so without these keys the restored Q would not match the restored nuisances.
**Not chosen.** Coordinates inside `rates[]`; a global rise of `CKP_PRECISION`; waiting for S3.
**Since** 2026-09-23; brought into S2 by 033 (2026-10-20); fit record 2026-10-22 (S3 plan).

### 005. Reach the scaled derivative step through both optimizer paths

**Rule.** NQC overrides `derivativeFunk` for single-model fits; `PartitionModel` gains one that calls
NQC's linked derivative when a checked cast finds the linked model is NQC, and
`Optimization::derivativeFunk` for every other model (S3b). The step is D02's, backward when the
forward probe would leave the domain; a central stencil is for validation only. `optimizeLinkedModel`
also calls NQC's start, which builds the linked list (one helper, shared with the report) and checks
compatibility, and its end, which runs the post-fit check (009).
**Why.** Linked optimization runs `minimizeMultiDimen` on the `PartitionModel` object, which no model
override reaches; delegating leaves `utils/optimization.cpp` untouched, and only `optimizeLinkedModel`
knows when a linked fit ends and what it returned. An interface would have one user (CR review).
**Not chosen.** A step hook in `Optimization::derivativeFunk` (`-jointopt` is refused, 008); reporting
linked fits only at export; the `LinkedModelHooks` interface (S3b to CR); defaulted virtuals on `ModelSubst`.
**Since** 2026-09-23; end call 2026-10-22 (S3 plan); direct cast and linked list 2026-11-29 (Peter, CR).

### 006. Take the target through the existing `+F` routes and validate it strictly in the model

**Rule.** π* arrives as `NQC+F{p1,...,p20}` or as `NQC+F<NAME>` defined in an `--mdef` file. NQC
parses it itself: exactly 20 finite entries, each above 0 and at least D07's minimum; a sum
within 1e-6 of 1 is normalized once and both vectors reported; anything else is refused, and
nothing is floored or substituted. Every `+F` form without a vector, and a missing `+F`, is
refused with a pointer to `NONREV`. Reports and exports print π* at 17 significant digits. The
target never reaches `ModelMarkov::readStateFreq`.
**Why.** Both routes reach the model with no shared change. IQ-TREE's reader accepts NaN, draws
random values for a token naming a distribution and renormalizes with a warning. The 1e-6 line accepts
IQ-TREE's 8-decimal print; Peter accepted the departure because it lives only in NQC's code.
**Not chosen.** A `--target-freq FILE` option, since `+F<NAME>` with `--mdef` already reads the target
from a file (Peter, 2026-12-06); `NQC{...}` braces.
**Since** 2026-09-23; sum line confirmed 2026-10-05 (026); target option declined 2026-12-06 (Peter).

### 007. Domain: [log 1e-5, log 1e5] by default, a parse-only option, no start check

**Rule.** The default box is z in [log 1e-5, log 1e5]. `--nqc-domain LO,HI` (in ratio
units) sets it per run; a step option is added only if a step study needs it. Both are
parse-only and read through `Params`. The start is not compared with the box: it is evaluated as
given, and the line search clamps later trial points.
**Why.** D03 needs explicit, variable domains; the chart is total on R^360, so a start outside
the box still gives a valid Q (D06). At converged peaks (S3c's first part, cases A to C) the
first default cost 0.187 to 0.245 in log-likelihood, all at its upper edge; this box lies within
0.022 of the best peak found in every case and is the narrowest tested that does.
**Not chosen.** Compiled constants; a domain per start; a start margin; the first default
[log 1e-5, log 10], the per-row form of IQ-TREE's rate bounds [1e-4, 100], kept as the benchmark
box of the records made in it; [log 1e-6, log 1e6], NONREV's ratio range; [log 1e-8, log 1e7].
**Since** 2026-09-23; start check removed by 027 (2026-10-05); default widened 2026-10-25, name kept 2026-12-06 (Peter).

### 008. Refuse every combination the first release does not support

**Rule.** NQC stops with a message for every input outside the first release (`CODE_PLAN.md` 2.2):
non-protein data, untargeted `+F`, `-optfromgiven`, `-jointopt`, mixtures, tree mixtures and HMM,
GHOST `+H`, site-specific frequencies, `--link-exchange-rates`, `--eigen`, `--lie-markov`, ModelFinder
in any form, AliSim, unlinked partitions, `-mstore`, `--runs` above 1, `--root-test`, a joint rate model.
**Why.** Each path bypasses the invariants, is undesigned or ends wrongly: `-optfromgiven` releases π
(015), `-jointopt` clamps coordinates, an `--mdef` mixture never shows "MIX", the export would reuse
`-mstore`'s matrices (009), fail on the tree `--runs` restores and describe the branch lengths
`--root-test` re-fits (`-blfix` too), `--lie-markov` hits an `ASSERT`, IQ-TREE drops a joint rate model.
**Not chosen.** Allowing them silently; supporting them now (Peter: testing unlinked partitions,
readying `--runs`'s tree, NONREV's `ASSERT`, moving the export); detecting mixtures from the string.
**Since** 2026-09-23; 032 and 034 items 2, 4 and 5 merged 2026-10-20; `--lie-markov`, reversing 034 item 5, and
the joint rate model 2026-10-29; last revised 2026-10-30 (`--root-test`).

### 009. Check every fit afterwards, report a fall below the start, restore nothing

**Rule.** After each fit NQC re-evaluates the returned point, checks the invariants, records bound
activity and reports any fall below the start, keeping the optimizer's point as every IQ-TREE
model does. At export, central differences of −lnL in log-ratio coordinates (step 1e-3 max(1,
|x_k|)), projected at active bounds, meet dfpmin's scaled gradient test at its gtol 1e-4 or the
stop is "unclassified"; a pass with no coordinate outside the domain is "first-order stationary at
the optimizer's tolerance", which certifies no peak (039). `utils/optimization.{h,cpp}` is never
edited. A linked round losing more than 0.1 stops at IQ-TREE's `ASSERT`, as for NONREV.
**Why.** A return from `dfpmin` does not certify convergence (synthesis section 5); the test is
the optimizer's own, so a pass separates its gradient stop from a failed line search.
**Not chosen.** Restoring the start; status fields in the shared optimizer; repairing the line
search (a maintainer question); gtol 1e-6; numbers without a label (Peter, 2026-10-26).
**Since** 2026-09-23; restore and optimizer fields removed by 029 (2026-10-07); test 2026-10-26.

### 010. Export the fitted matrix at 17 digits in the `-m FILE` format

**Rule.** After the final model optimization, one call at the top of `reportPhyloAnalysis`, active
only when an NQC model exists, prints NQC's summary (S3a) and writes `<prefix>.NQC.qmat` (normalized
Q and the π* row at 17 significant digits, before 009's diagnostic) and `<prefix>.NQC.info` (target,
state order, chart, references, domain, derivative policy, coordinates, scores, residuals, bounds,
stop classification and gradient, start, seed, command, IQ-TREE's version) (S4). Re-import uses
the existing `-m FILE` path, tested at Level 1; the `.iqtree` block is unchanged.
**Why.** The report prints Q at 6 decimals; re-import from it matched only to 4e-4. The reader
re-solves π from a full Q, using the file's π row only for a 1e-3 warning, so re-import matches to
rounding. At Level 1 `accepted_score` is the state's score.
**Not chosen.** Raising the report's precision for every model; a NEXUS block; a line per fit; a
final-score key (Peter, 2026-10-22); the commit in the binary (2026-10-26: drivers record it).
**Since** 2026-09-23; summary and test level 2026-10-22 (S3 plan); contents 2026-10-26 (Peter).

### 011. Every NQC object recomputes its reference destinations

**Rule.** Each NQC object computes its references from LG rebuilt at π*, read from the built-in
models block, as row maxima with ties to the lower index, whatever its start. References go into
the checkpoint, export and report, and are verified on restore and across linked objects before
optimization. User-supplied references are deferred.
**Why.** D01 needs one definition for every object and start; a function of π* gives it without
shared mutable state inside the OpenMP loop.
**Not chosen.** Copying references from a first object.
**Since** 2026-09-23.

### 015. Build Q in the class's decomposition override and call the unchanged base

**Rule.** NQC's `decomposeRateMatrixNonrev` override builds Q from the trial coordinates in
per-object workspace, validates it, writes the 380 off-diagonal rates into `rates[]` and calls
the unchanged `ModelMarkov::decomposeRateMatrixNonrev`, then stops with an error unless
`state_freq` is bitwise π*. A failed build writes nothing and makes `targetFunk` return 1e30.
`getStateFrequency` returns π* without the base's renormalization. `ModelMarkov` is not edited.
**Why.** With `FREQ_USER_DEFINED` and `-optfromgiven` refused, the base skips the π reset and
solve. Every decomposition passes through the override, so a 10-digit restore of `rates[]` never
becomes Q. The maintainers advised caution with changes to `ModelMarkov`.
**Not chosen.** A shared helper split out of the base (former 004); building Q in `getVariables`.
**Since** 2026-10-03, replacing 004; root guard added 2026-10-20 (034 item 1).

### 016. Root the tree by IQ-TREE's conversion and do not search the root in S0 to S4

**Rule.** Root frequencies: π*. An unrooted input tree is rooted by IQ-TREE's conversion
(midpoint of the longest path, or the `-o` outgroup's branch); a rooted one keeps its root. No
root-edge search: fits run under `-te` without tree search or `--root-find`, and `--root-test` is
refused (008). The root split is fixed in Level 1 (`-blfix`) and left to IQ-TREE's branch-length
optimization in Level 2. The policy for scientific runs is 043's.
**Why.** A non-reversible likelihood depends on the root, so comparisons need a stated policy
(synthesis section 7.5); this inherits nQMaker's practice under `-te`. S0 probe (f) found the
root unchanged.
**Not chosen.** Searching the root; requiring an outgroup; fixing the split in Level 2.
**Since** 2026-10-03; the `--root-test` reference 2026-10-30 (wording only); scientific runs 043.

### 024. Run Level 1 with existing options

**Rule.** A Level 1 fit uses no new option. One alignment and `-S`: `-te` with the input trees,
`-blfix` and braced rate parameters. Edge-proportional: `-q` in place of `-p`, with `-te`,
`-blfix` and a partition file giving each partition its braced rate model and its rate as `{x}`,
taken from the preceding `-p` fit's checkpoint (`PartitionModelPlen!part_rates`). Level 2 keeps
`-p` and `-S`.
**Why.** S0 probe (c): under `-p` the partition rates are refitted even with `-blfix`; under `-q`
with given rates every nuisance stayed fixed, on the same edge-proportional tree.
**Not chosen.** A new option that freezes partition rates under `-p`.
**Since** 2026-10-05.

### 025. Carry the GTR20 incumbent from a fixed-tree fit's checkpoint

**Rule.** The `GTR20+F{π*}` incumbent is fitted on fixed trees (`-te`), seeded per 046, never after
a tree search, and carried from its checkpoint (190 rates and gamma shape at 10 digits) as a PAML-format
`-m` file with `+F{π*}` exact. The test evaluates it with `--show-lh` on the same trees and rates
and starts NQC from it with `--nqc-domain` widened to contain the start (`CODE_PLAN.md` section
3.5): NQC's first log-likelihood equals the evaluation within 1e-8 × |lnL|, and its final one
falls below it by no more than that. The domain is a test setting only (007 is unchanged); the
same fit in the default box is reported.
**Why.** A tree search leaves the checkpoint's model stale (S0 probe (g)). The 10-digit carry
moves the log-likelihood by about 3e-12 relative, kept out by re-evaluation. In the first
default box the first line search clamped the start's 146 of 360 outside coordinates (`aa_example`).
**Not chosen.** Carrying from the report; the printed log-likelihood; the default box alone.
**Since** 2026-10-05; domain 2026-10-22 (Peter); the default box widened 2026-10-25 (007); seed 2026-11-24 (046).

## Tests

### 021. Pass lines are set before their tests and loosened only by Peter

**Rule.** Lines are fixed before the tests that use them are written; no agent loosens one, only
Peter, by an explicit decision on recorded evidence noted in its row. State is read from 17-digit
checkpoint keys and export files, not the log; IQ-TREE's printed final score is reported, not
compared; the seed Q (`-v`) and first gradient (`-vv`) are printed only because no file holds them.

| Check | Line | Set by |
|---|---|---|
| Oracle Q on ordinary cases: ‖π*Q‖∞, \|mean rate − 1\|, scaled row sums | ≤ 1e-10 | 021 |
| Oracle round trips Q → z → Q; log chart against T3 | ≤ 1e-10 relative per entry | 021 |
| Oracle builder derivative against a central difference | ≤ 1e-7 relative to max(1, max\|dQ\|) | 021 |
| Oracle hard cases (near-reducible, skewed π*, wide rates) | recorded, not asserted | 021 |
| Documented numbers | 360, 189, 171 exact; 20.72 and 0.015378 to printed digits (019) | 021 |
| Pruning against enumeration; sum over all patterns against 1 | ≤ 1e-12 relative | 021 |
| Reversible Q under a moved root | ≤ 1e-10 relative | 021 |
| Ported gamma rates against SciPy | ≤ 1e-5 relative | 021 |
| Initial lnL (`--show-lh`, precision 17) against the oracle, legacy models or NQC | ≤ 1e-8 × \|lnL\| | 021, 030 |
| Estimator port against IQ-TREE's "Mean state frequencies" | equal at the 8 printed digits | 021 |
| Compiled residuals | ≤ 1e-10; diagnostics only, never a rejection in a fit | 026 |
| Compiled Q against fixtures and the oracle; round trips | relative max(1e-12, 1e-14 κ) per entry, κ the 2-norm condition number of [1ᵀ; (K − I)ᵀ] | 026, 030 |
| Gradient against the oracle's, same step rule | \|g_k − g_k^oracle\| ≤ 2 × 1e-12 × \|lnL\| / \|h_k\| | 030 |
| Gradient against the central reference (steps 1e-2, 1e-3, 1e-4 × max(1, \|x_k\|); reference and curvature at 1e-3) | \|g_k − g_ref\| ≤ 2 [(\|h_k\|/2)\|f″_kk\| + 2 × 1e-12 × \|lnL\| / \|h_k\|] | 030 |
| NQC at a fixed point, more threads against `-T 1` (`CODE_PLAN.md` 3.5): log-likelihood; gradient | ≤ 1e-8 × \|lnL\|; \|g_k − g_k(`-T 1`)\| ≤ 2 × 1e-12 × \|lnL\| / \|h_k\| | 038 |
| Toy problem (`CODE_PLAN.md` 3.3): compiled final score against the oracle's port (017) | max(10 × spread, 1e-8 × \|lnL\|); spread is the largest final-score difference among oracle fits differing only by rounding (every start coordinate moved one unit in the last place; an LU solve for ν in place of the pivoted QR), measured by a kept script before the comparison runs | 030 |
| Level 1 accepted score against the oracle's re-evaluation of the checkpointed coordinates | ≤ 1e-8 × \|lnL\| | 030 |
| π* in the checkpoint after every fit | bitwise equal to the parsed, normalized vector | 030 |
| Export re-imported at Level 1 (`--show-lh`; `-S` partition lines summed; `-q` through the oracle's `file_model`) against `accepted_score` | ≤ 1e-8 × \|lnL\| | S4 (Peter) |
| Export against the checkpoint: `.qmat` π row, `.info` fields shared with its keys; an `--undo` run's `.qmat` | bitwise; identical strings; byte-identical | S4 |
| Export diagnostic: statistic, coordinate and label against the oracle's `first_order_test` of the C++ gradient | identical | S4 |
| Export diagnostic: label against the oracle's from its own gradient | equal, unless \|s − 1e-4\| ≤ max_k 2 × 1e-12 × \|f\| / (h⁺_k + h⁻_k) × max(\|x_k\|, 1) / max(\|f\|, 1), then reported | S4 |
| NQC outputs of a build against the previous build (at S4, the S3c binary), same commands at `-T 1`, same toolchain | identical: layer 4's report sections, tree files, NQC checkpoint keys; from 2026-10-29 also `.qmat` bytes and `.info` apart from `command` | S4, 038 |
| Export recheck in one run (the C++ `ASSERT`): rate matrix; −lnL at the restored point against f0 | bitwise; ≤ 1e-8 × \|lnL\| | 038 |
| Export at more threads against `-T 1`, same command or same staged checkpoint: `.qmat`; `.info` apart from `command`, `export_lnl`, `stop_statistic`, `stop_gradient`; `export_lnl`; `stop_gradient`; `stop` | byte-identical; identical; ≤ 1e-8 × \|lnL\|; the same-rule line; equal, unless the reference's statistic lies within the band of the label row above, then reported | 038 |
| `+I+G` restore: the score printed after the restore against the best start's (10 printed decimals) | ≤ min(5e-4, 1e-8 × \|lnL\|); NaN fails | 021 (5e-4 until 2026-10-29, tightened by Peter) |
| Default domain: a default run's `domain` key | bitwise [log 1e-5, log 1e5] | 007, 2026-10-29 |
| Options case (`CODE_PLAN.md` 3.5): exit code; report and both export files | 0; present | 2026-10-29 (Peter) |
| Permuted partition order at `-T 1`, charsets reversed (`CODE_PLAN.md` 3.5; a check of file order, not of threads): seed −lnL, first gradient, twopart's final coordinates | bitwise, since IQ-TREE sums in the same order (derived, not observed) | 2026-10-30 (Peter) |
| S5 flux reference (`CODE_PLAN.md` 3.1, 3.3): rank C = n and dim ker C = n(n − 2) at n = 3, 4, 20 | exact | 042 |
| S5 round trips: scaled basis Q → u → Q near its centre; canonical f → y → f; NQC endpoint → flux → z | ≤ 1e-10 relative per entry; ≤ 1e-14 absolute per flux (rounding estimate 3e-16); ≤ 1e-10 absolute in z | 042 |
| S5 box map: NQC box points against the ratio inequalities; matched-polytope points against the box | slack ≥ −1e-12 × the bound's coefficient × the reference flux; z within 1e-10 of [lo, hi] | 042 |
| S5 residuals at every accepted reference point | ≤ 1e-10 | 042 |
| S5 same objective: the reference's −lnL at LG at π* against the Level 1 run's first −lnL (`-vv`), and at its default and relaxed endpoints against `accepted_score` | ≤ 1e-8 × \|lnL\| | 042 |
| S5 analytic gradients, flux and z, against central differences at h and 2h, h = 1e-4 | \|g − D(h)\| ≤ 2 [\|D(2h) − D(h)\|/3 + 2 × 1e-12 × \|lnL\| / h] | 042 |
| S5 convergence of every compared oracle fit | analytic projected z-gradient ≤ 1e-6; central-difference projected z-gradient (step 1e-4 max(1, \|z\|)) ≤ 1e-3; reference fits m·μ ≤ 1e-6 | 042 |
| S5 same peak: from NQC's relaxed endpoint, the reference against the z climb; the reference from NQC's start against from its endpoint; NQC's default and relaxed endpoints not above the reference's peak from its start | L = max(1e-3, 10 × s), s the spread of two z climbs (L-BFGS-B memory 20 and 5) from NQC's relaxed endpoint, recorded before any flux fit | 042 (Peter) |
| S5 validation, concave flux problems, open and with binding ratio constraints at a known optimum | duality gap D(η, ν) − F(f̂) ≤ 1e-9 × \|F\|, D the Lagrangian dual at any η and ν ≥ 0 with C^T η − A^T ν > 0, which bounds f̂'s optimality gap | 042 (Peter, 2026-11-07) |
| S5 validation, exact pattern frequencies at N = 10⁶ sites | lnL deficit against the truth ≤ 1e-3 | 042 |
| Flux-space certificate at an oracle endpoint read as a peak, from SIM-1 (`flux.certificate`, active rows at normalized slack ≤ 1e-6, the m·μ threshold; 1e-12 until 2026-11-17) | residual ≤ 1e-9 × max(1, \|lnL\|) | 039 (Peter, 2026-11-16; threshold widened by Peter 2026-11-17 after the screen's probe found barrier endpoints leaving bound rows at slacks 4e-11 to 1e-6) |
| SIM-1 AliSim joint law on two taxa, each configuration (`CODE_PLAN.md` 3.8) | Pearson X² over the 400 cells against the oracle's exact law (expected counts below 5 pooled), p ≥ 1e-3 | SIM-1 (Peter, 2026-11-16) |
| SIM-1 AliSim root composition, tip on a zero-length branch | X² over 20 cells against π*, p ≥ 1e-3 | SIM-1 |
| SIM-1 AliSim, gate binary against the frozen binary, same commands | byte-identical | SIM-1 |
| SIM-1 exact recovery R1 to R6: lnL deficit against the truth, N = 10⁶ | ≤ 1e-3 | SIM-1 |
| SIM-1 exact recovery: every rate | \|q̂ − q\|/q ≤ max(1e-3, 10 p_r), p_r = 1e-6 Σ_k \|(J H⁻¹)_rk\| at the truth (J = ∂log q/∂z, H the Hessian of −lnL in z), recorded before the fit | SIM-1 |
| SIM-1 pipeline: same seed; AliSim on 2 against 12 CPUs | byte-identical | SIM-1 |
| SIM-1 wiring: IQ-TREE `--show-lh` under `-q` at the true Q against `LinkedObjective` built from the trees AliSim used | ≤ 1e-8 × \|lnL\|, with \|lnL\| ≥ 5e4 | SIM-1 |
| SIM-2 cross-machine: genes Puma simulates for the committed fixture replicates against the laptop's (frozen AliSim, same seeds), at every job start | byte-identical | SIM-2 (Peter, 2026-11-19) |
| SIM-2 stage B against stage P, Level 1 cells (039): B's lnL against the oracle's re-score of P's checkpointed coordinates | not lower | SIM-2 (Peter, 2026-11-19) |
| SIM-2 seeded GTR20 (046), laptop demonstration: default-seed fits on the frozen and the gate binary | identical checkpoint rates text and final lnL | 046 (Peter, 2026-11-24) |
| SIM-2 seeded GTR20, every seeded fit (laptop and Puma): the fixed Tyr–Val; the largest free rate | checkpoint's 10-digit text equal to p's; reported, a rate above 99 (IQ-TREE's 0.99 × `MAX_RATE`) flagged and counted (asserted until the laptop calibration, where seeded fits drifted to it at under 1 lnL's cost) | 046 (Peter, 2026-11-24; loosened by Peter the same day) |
| SIM-2 seeded GTR20, laptop demonstration: a seeded fit's training lnL against the truth's (oracle) | not lower | 046 (Peter, 2026-11-24) |
| SIM-2 seeded GTR20 in `analyze`: datasets against round 1's (gene SHA-256; masked, `data.json`'s file hashes and `curve_sha256`); gtr20f frequencies against round 1's; gtr20pi frequencies against π* | identical; equal at the checkpoint's 10 digits; equal at 10 digits | 046 (Peter, 2026-11-24) |
| SIM-2 seeded GTR20 in `analyze`: R0 unmasked gtr20pi training lnL against the truth's | reported; a shortfall read against the same data's relaxed refit; the check of range limitation since the ceiling row became reported | 046 (Peter, 2026-11-24) |
| SIM-2 `analyze`: GTR20 rate metrics rebuilt from the metrics record's exchangeabilities and frequencies (truth from `pipeline.truth`) against the recorded ones, which the floor-held split rests on | every scalar within 1e-9 absolute | SIM-2 commit 4 (Peter, 2026-11-25, with its plan) |
| CR control build (`CODE_PLAN.md` 3.9): a fresh build of tested C++ against the tested binary: `.text` disassembled with addresses, displacements and branch targets masked; then the suite pair on it against R | the same instructions; every compared run identical | CR plan (Peter, 2026-11-30); rewritten by Peter 2026-12-02, since the byte line (differences only inside the `__DATE__` strings and the build-id note) failed on string merging alone |
| CR equivalence (`CODE_PLAN.md` 3.9): the candidate suite against the reference suite, every `-T 1` run: exit code; layer 4's items with REFERENCES, the weights and flags of ModelFinder's per-partition table masked; NQC checkpoint keys, final and numbered; `.qmat` bytes; `.info` apart from `command`, and its first line; 3.9's stdout lines, the start line's wall-clock time masked; runs by a binary common to both sides likewise | identical, apart from the message commit's differences listed in section 4 before any run | CR plan (Peter, 2026-11-30); time mask 2026-12-01 (Peter); per-partition weight mask 2026-12-02 (Peter; maintainer question 20) |
| CR `entry-points` (`CODE_PLAN.md` 3.9): seed −lnL and first gradient of `-S` and `-p` with a folder, and of `-p --link-model`, against the concatenated or `--model-joint` run's; the folder and joint-step fits: exit code, both export files, `linked_partitions`; named `--init-model` seeds by the compiled-Q and initial-lnL rows above | ≤ 1e-8 × \|lnL\|; the same-rule line (the gradient row above); 0, present, 2 | CR plan (Peter, 2026-11-30) |

h_k is the step's displacement (`CODE_PLAN.md` section 2.1); for the export's central differences,
h⁺_k + h⁻_k. S4 applies the compiled-Q row to the exported Q and the residual row to its file. The
step-size line cannot show that a small step fails, so D02's point is measured by |g − g_ref| /
max(1, |g_ref|), reported at a near-zero start; the oracle reports its central differences' spread.
**Why.** A line chosen after seeing results is not a test; each rests on a measurement or derivation
in the archive (1e-10: the synthesis's goal, section 4.3; the κ-scaled Q line: two correct routes).
**Since** 2026-10-04, merging 026, 030, 034 item 7 and 036's measure; later rows in the Set by column;
Peter's loosening clause 2026-11-18, used twice (certificate row 2026-11-17, seeded GTR20 ceiling 2026-11-24).

### 012. The chart's googletest suite in a standalone CMake project, retired by CR

**Rule.** C++ unit tests lived in `unittest/`, a standalone CMake project that compiled
`model/fixedeqchart.cpp` directly and fetched googletest at cmaple's pinned commit, until CR moved the
chart into the class's files (047) and retired them, on `nq-constrained-pi` from CR's merge back
(2026-12-07); they are kept in git history: the C++ project, its driver, the driver's test and the CI
job went. The class is tested through the binary. The fixtures stay, since an oracle test reads them:
plain text at 17 significant digits, written by the oracle with a provenance header, and never
regenerated to make a test pass.
**Why.** The pure module needs only Eigen, and a standalone project changes no shared build file;
cmaple's test targets do not exist on Windows. IQ-TREE's own code has no unit tests.
**Not chosen.** cmaple's googletest targets; an opt-in test directory in the main build; the chart
kept as a second file pair, or merged only on the delivery branch.
**Since** 2026-09-23; retirement chosen 2026-11-29, its scope 2026-11-30, done 2026-12-07 (Peter).

### 017. Port IQ-TREE's optimizer into the oracle from the C++ source

**Rule.** The oracle's optimizer ports `minimizeMultiDimen`, `dfpmin`, `lnsrch`, `fixBound` and
the legacy `derivativeFunk` from `utils/optimization.cpp` at `63c330d9`, with IQ-TREE's constants
and control flow, the failed-line-search path included, called as
`ModelMarkov::optimizeParameters` calls it. The scaled step is a separate function, and the
stationary solve is a column-pivoted QR as in the C++. Floating-point identity is not expected.
**Why.** The design script's port returns the old objective on a failed line search and solves by
least squares, so a disagreement with it could come from the port, not the new code.
**Not chosen.** Reusing the design port; editing the design script.
**Since** 2026-10-03.

### 018. Judge baseline run 11 by its fixed parts, and add run 12

**Rule.** Run 11 (`--model-joint NONREV`, `-p`, `-T 4`) is compared on the exit code, the
REFERENCES and SEQUENCE ALIGNMENT sections exactly, and the SUBSTITUTION PROCESS section and tree
file with every number removed; its tree drawing is not compared. Run 12, run 10 at `-T 4`, is
recorded five times from the frozen binary and compared by `CODE_PLAN.md` section 3.4's rules.
**Why.** Five repeats of run 11 ended at different log-likelihoods, none equal to `-T 1`, while
wording and topology never changed; run 12 fixes tree and matrix and exercises the threaded
likelihood.
**Not chosen.** Holding run 11's numbers to their spread; dropping run 11.
**Since** 2026-10-03.

### 038. Compare thread counts at a fixed point, not after a fit

**Rule.** Above one thread NQC is held to 021's lines against `-T 1` at a fixed point, never
bitwise, in repeated runs: the linked seed lnL and first gradient with one thread per partition
(turtle, `-p` at `-T 4`, `-S` at `-T 3`), and exports where threads share one likelihood (one
alignment; twopart's two partitions at `-T 4`). The export's recheck of −lnL holds to the lnL line,
its matrix bitwise. Threaded runs must finish with their exports; fits' scores are reported.
**Why.** The non-reversible kernel adds packets in thread order: at a fixed point evaluations were
exact at `-T 1` and within 1.3e-16 relative at `-T 4` (2026-10-22), 18 joint NONREV fits at `-T 4`
spread 0.27 to 0.66, and a bitwise export recheck aborted 3 of 8 runs at `-T 4` (2026-10-29 audit).
**Not chosen.** Fit equality or a line from the fits' spread; no test; dropping the recheck; an
in-order kernel sum (an upstream edit, maintainer question 12); bitwise at `-T 1` alone (two rules
for one check); ThreadSanitizer, the fallback for a race, not for explained rounding.
**Since** 2026-10-22, retiring risk 19 (`explore/thread_counts.py`); exports 2026-10-29 (Peter).

### 023. Use the turtle pooled composition as the S1 to S4 test target

**Rule.** The named test target of S1 to S4 is the pooled composition of
`test_scripts/test_data/turtle_aa.fasta` over the charsets of `turtle_aa.nex`, computed by
`oracle/target.py` under `-p` conventions and recorded at 17 digits in the G0 manifest. It serves
the `aa_example` and turtle tests; random targets in the oracle's tests and fixtures are separate
and recorded by seed. S3 adds one reported, not asserted, fit at this target cubed and
renormalized, whose LG start has 1 of 360 coordinates below the default box.
**Why.** The port reproduces IQ-TREE's printed pooled vector for this data, and a pooled
composition is the kind of target the study uses (D07).
**Not chosen.** `aa_example`'s own composition; an asserted skewed-target test.
**Since** 2026-10-04; skewed case 2026-10-22 (`explore/skewed_targets.py`).

### 042. S5's flux reference: exact gradients, a barrier Newton method, NQC anchored at its start

**Rule.** S5's reference (`CODE_PLAN.md` 3.1), no data set added, fits f = f0 + Zy over NQC's box as
exact linear ratio constraints with analytic likelihood gradients (oracle only): a log-barrier Newton
method with an active-set finish ending only at the declared stop or a stalled or zero decrement,
validated on known answers first; the z climbs are L-BFGS-B with a projected Newton finish; both
finishes take central Hessians. It climbs from NQC's start and relaxed endpoint; 021's L; NQC not above.
**Why.** Fluxes at NQC's peaks span 1e-13 to 1e-1, too wide for finite differences at the tight stop
needed (S3c's climbs at `pgtol` 1e-3 ended up to 0.303 apart); endpoint-only checks cannot fail.
Failed: `trust-constr`; a forward Hessian on V3; L-BFGS-B's own stop on toy; an early finish exit on
SIM-1's R4 (`explore/v3_diagnosis.py`, `z_climb_diagnosis.py`, `r4_finish_diagnosis.py`).
**Not chosen.** Finite differences; `trust-constr`, SLSQP, cyipopt; a fixed 1e-3 line; 1e-8 × |lnL|;
endpoint-anchored checks only; risk 9's small real set; a smaller N or relative stop (V3); looser A5(i).
**Since** 2026-11-07 (Peter); finishes 2026-11-08, 2026-11-09, 2026-11-16 (Peter, R4); survey archived.

## Tooling

| No. | Rule | Since |
|---|---|---|
| 013 | The oracle, drivers and fixture generator live in `test_scripts/fixedeq/` and run in the conda environment `iqtree3-fixedeq` in WSL, built from `environment.yml` (conda-forge, pinned) with an exported lock, and on Puma for SIM-2 and S7, built there by Peter from the lock. The system Python is never used. | 2026-09-23; Puma 2026-11-19 |
| 014 | Drivers are Python files; one-off `wsl.exe` command scripts use LF endings. The new directories carry their own `.gitattributes`; there is no root `.gitattributes` and `core.autocrlf` is unchanged. | 2026-09-23 |
| 019, 020 | The design scripts are rerun from copies by `test_scripts/fixedeq/design_rerun.py`, each documented value matched in one of four classes fixed before any run: exact (counts, ranks, labels: equal), digits (rounded to the printed digits: equal), zero (both below 1e-12) and bound (the printed inequality holds). The 2026-10-04 rerun is the reproduced record: 109 of 133 values reproduced; the other 24 are platform-sensitive, stay "reported" and are not test targets. | 2026-10-04 |
| 022 | Sanitizer builds use IQ-TREE's `Mem` build type with clang 14 and AddressSanitizer plus UndefinedBehaviorSanitizer, in a new directory for each slice; fallbacks are a build without cmaple, then UndefinedBehaviorSanitizer alone. Findings in upstream code are recorded, not fixed. Flags and run options: `CODE_PLAN.md` section 3.6. | 2026-10-04; per-slice directory 2026-10-21 (035 item 2) |

## Number map

Retired and merged numbers, so that every citation in code, tests and records still resolves.

| Number | Now |
|---|---|
| 004 | replaced by 015 |
| 026 | pass lines in 021; target sum in 006 |
| 027 | 007, and D03's start clause |
| 028 | D01 |
| 029 | 009 |
| 030 | pass lines in 021; S2's gradient points and toy problem in `CODE_PLAN.md` section 3.3 |
| 031 | 002 |
| 032 | 008 |
| 033 | 003 |
| 034 | item 1 in 015; items 2, 4, 5 in 008; item 3 (matrix setters stop with an error) in `CODE_PLAN.md` section 2.2; item 6 in 002; item 7 in 021 |
| 035 | item 1 in 002; item 2 in 022 |
| 036 | 021 (the withdrawn claim is gone; its measure is kept) |
| 037 | not a rule: S2's shortfalls, S3-1, listed in full in `CODE_PLAN.md` section 4 at `4749f222` and closed for one alignment in S3a and for linked fits in S3b |
| D04 | dropped by 028; see D01. The T3 gauge the oracle's test reference uses ("the D04 gauge") is a_{19,20} = 0 and h_{i,20} = 0 for i < 20 (189 strength and 171 tilt coordinates, 19 balancing potentials by damped Newton), synthesis section 6.1 |
