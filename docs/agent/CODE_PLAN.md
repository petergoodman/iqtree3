# Code plan: π-constrained non-reversible amino-acid models

> **Read `docs/agent/PLAN.md` first.** This document is its subordinate companion and is never
> read on its own. It holds only the file-level change map, the specifications of the new code,
> the test specification, and the per-slice file and test lists for the slices PLAN.md defines.
> It records no decisions: every choice it relies on is a numbered entry in
> `docs/agent/DECISIONS.md`, cited here by number, and its options and reasoning are stated only
> there. Where this document disagrees with PLAN.md or DECISIONS.md, those win and this document
> is corrected. It is overwritten as the plan moves; history goes in `CHANGELOG.md`.

Labels are those of PLAN.md. Source anchors refer to `63c330d9` and were verified on 2026-09-23
(section 5).

## 1. Change map

### 1.1 New files

| File | Slice | Content |
|---|---|---|
| `model/modelnonrevfixedeq.{h,cpp}` | S1 to S4, CR | Class `ModelNonrevFixedEq : public ModelProtein`, public name "NQC" held in one constant (decision 002; section 2.2), and ahead of it the chart, free functions in namespace `fixedeq` (section 2.1). The chart was the separate pair `fixedeqchart.{h,cpp}` from S1 until CR's commit 7 (decision 012), and S3b's header `linkedmodelhooks.h` held the linked-fit interface until CR's commit 4 (decision 005) |
| `unittest/fixtures/` | S1 | 27 chart cases and `targets.txt` in plain text at 17 significant digits with a provenance header (section 3.2), with the directory's own `.gitattributes` (decision 014); `tests/test_oracle_target.py` reads `targets.txt`. The standalone CMake project beside them, S1's C++ unit tests of the chart, was retired by CR's commit 7 (decision 012) |
| `test_scripts/fixedeq/` | S0 onward | `environment.yml` and lock (decision 013); `oracle/`; `tests/`; drivers `regression/`, `differential/`, `probes/`, `sanitizer/`, `nqc/` and `design_rerun.py`; `manifest/` (G0 manifest); `explore/` (exploratory measurements behind decisions 007, 021, 023, 025 and 038); `make_fixtures.py`; `.gitattributes` and `.gitignore`. Added in S3: `nqc/twopart.py`, the two-partition data (S3b); `explore/convergence.py`, the stopping study and risk 22's converged evidence, with `oracle/optimize.py`'s reference climber `lbfgsb_fit` (S3c's first part); `profile/profiling.py`, the profiling driver (S3c). Added in S4: the oracle's export functions (`chart.first_order_test`, `nqc.export_gradient`, `readers.read_qmat`, `readers.read_info`) and `tests/test_export.py`. Added in S5: `oracle/flux.py`, the balanced-flux reference (section 3.1), with `likelihood.log_likelihood_gradient`, `nqc.Objective.from_patterns`, the analytic gradients and `nqc.z_gradient`, `lbfgsb_fit`'s analytic pass, and `tests/test_oracle_flux.py`; the driver `reference/reference.py` with `tests/test_reference.py`; `explore/v3_diagnosis.py`, the exploratory diagnosis of validation's V3, `explore/z_climb_diagnosis.py`, that of the z climbs' unmet A5(i) on toy, and `explore/z_face_check.py`, the check of aa_example's z climb endpoint on the lower face. Added after S5: `flux.certificate` with its test, and `explore/risk27_probe.py`, the exploratory probe behind decision 039's revision (PLAN.md retired risk 27). Added in SIM-1: `oracle/simulate.py` (section 3.1), `builtin.frequency_profiles`, `likelihood.tip_arrays` with the objectives' cache, and `tests/test_oracle_simulate.py`; `sim/` (section 3.8): `common.py` (run directories, provenance, reports, π*'s writer), `target.txt` (π* at 17 digits), `alisim_check.py`, `exact.py` (`recover`, `screen`), `birddata.py` (`fetch`, `inventory`, `scaffold`), `pipeline.py` (`simulate`, `fit`, `metrics`, `checks`, `pilot`), `scaffold/` (`compositions.tsv`, `tree.nwk`, `loci.tsv`) and `.gitattributes`, with `tests/test_sim.py`; `explore/r4_finish_diagnosis.py`, the exploratory diagnosis behind decision 042's finish revision, with its test in `tests/test_oracle_flux.py`; `explore/screen_certificate_probe.py`, the exploratory diagnosis of the screen's not-evaluable fits; `explore/screen_endpoint_certificate.py`, the certificate at a screen run's saved endpoints; `explore/pilot_round_endings.py`, the pilot's fits' round endings relabelled. Added in SIM-2: `simulate.shift_to_tv`, `rarity_mask` and `transposed`; `nqc.GeneParallel` and `climb_watch`; `optimize.stage_b_climb` and `low_flux`; each tested in the oracle's test file for its module. Commit 3a: `sim/sim2.py` (`design`, `checks`, `run`, `collect`, and the internal `phase`), `sim/cloak.py` (`run`, `curve`), `sim/slurm/sim2.sbatch`; `pipeline.py`'s additions (shifted and profile truths, `matrix_metrics` and `rate_metrics`, GTR20 with counted frequencies, `gtr20_state`, `gtr20_paml`, `level2_state`, `--init-model`, `checks_rows`, `two_cpus`, masked and pruned datasets, `read_curve`); `explore/stage_b_calibration.py`, the calibration; and `tests/test_sim2.py`. Commits 3b and 3c, derived data from those drivers: `sim/fixtures/sim2_crossmachine.json` and CLOAK's curve, `sim/masking/cloak_curve.tsv`. Commit 3d (decision 046): `sim/sim2_gtr20.py` (`design`, `run`, `collect`, `phase`), `sim/slurm/sim2_gtr20.sbatch`, `pipeline.gtr20_seed` and `rate_bounds`, `sim2.seeded_rows`, `explore/gtr20_window.py` (`fits`, `smoke`), and `tests/test_sim2_gtr20.py`. Commit 4: `sim/sim2_analysis.py` and `sim/sim2_figures.py` (`sim2.py analyze`), `tests/test_sim2_analysis.py`, and matplotlib-base in the environment (laptop only). The audit: `explore/sim2_audit.py` (exploratory). Added in CR's session A (section 3.9): `nqc/equivalence.py` (`compare`, `control`) with `tests/test_equivalence.py`; `nqcchecks.py`'s case `entry-points`; the binary of each run in `probes.Run.record()`. Added in S7: `s7/orthomam.py` (`fetch`, `inventory`), `s7/realign.py` (`plan`, `run`, `collect`, `compare`), `s7/slurm/realign.sbatch` and `s7/.gitattributes`, with `tests/test_s7.py`; `s7/divvierpf.py` (`run`, `collect`), `s7/slurm/divvierpf.sbatch` and `s7/divvier.lock` (Divvier 1.01's environment), tested in the same file. Removed by CR's commit 7 (decision 012): the unit-test driver `unittests/unittests.py` and `tests/test_unittests.py` |
| `.github/workflows/fixedeq.yaml` | S1 | Fork-only workflow that runs the oracle's tests on Linux, and from S2 a short NQC run; it also ran the C++ unit tests until CR's commit 7 |

Run outputs never go into the working copy; they go under `~/iqtree3-runs/` in WSL. Fixtures and
the summarized regression baseline are derived data kept in the repository with provenance
headers, each produced by a kept script, and are never regenerated to make a test pass.

### 1.2 Existing files touched

| File and anchor (verified) | Slice | Change (proposed) | Why the file must change | How it stays opt-in or behaviour-preserving |
|---|---|---|---|---|
| `model/CMakeLists.txt` | S2, done; CR | add `modelnonrevfixedeq`; `fixedeqchart` (S2) and `linkedmodelhooks.h` (S3b) were listed until CR removed them | the source list is explicit, with no glob | additive |
| `model/modelmixture.cpp`, `createModel`, 3230-3257 | S2, done | at the top of the dispatch chain, before the PoMo branch, dispatch the NQC name to `new ModelNonrevFixedEq(..., models_block)`, stopping with a message for non-protein data (decision 002) | the dispatcher that holds a `ModelsBlock`; non-protein data never reach the protein branch | reached only by the NQC name |
| `model/modelmixture.cpp`, `initMixture`, 3441-3445 and 3518 | S2, done | stop with an error when a component just created is an NQC model (decision 008) | `createModel` has no mixture flag, and `initMixture` writes component fields directly | fires only for NQC |
| `model/modelprotein.{h,cpp}`, beside the constructor at 1079-1088 | S2, done | a protected constructor that builds `ModelMarkov(tree, true, false)`, stores the models block and reads no model (decision 002) | the public constructor's `init` unroots a rooted tree when it reads a named model | called only by NQC; `ModelProtein::init` is unchanged |
| `utils/tools.{h,cpp}`, `parseArg` and `usage_iqtree` | S2 (domain, done); S4 (help line) | a parse-only option, read at the point of use through `Params` (decision 007); `--nqc-domain LO,HI`, in ratio units, default `1e-5,1e5`. No step option: decision 007 adds one only for a step study, and S3 has none. S4: lines in `usage_iqtree`'s model list for `NQC+F{...}` and `+F<name>`, naming built-in vectors from CR's help fix H1 | domain expansion needs a run-time setting; the model needs a help entry for the release | unused unless NQC is used; help text only |
| `model/partitionmodel.{h,cpp}`, `derivativeFunk` (declared at the orphan comment 160-165) and `optimizeLinkedModel` 753-840 | S3b, done; CR | `derivativeFunk` calls NQC's `linkedDerivative` when `dynamic_cast<ModelNonrevFixedEq*>` finds an NQC model, else `Optimization::derivativeFunk`. In `optimizeLinkedModel`, for an NQC model: `startLinkedFit(*this)` after the `ndim == 0` return and before `minimizeMultiDimen` (786), where NQC builds the list of partition models with the linked name in `part_order`; keep the optimizer's score before 824 overwrites it; `endLinkedFit(optimizer_score)` after the `if (changed)` block (818-825), so before the save at 862 and the round's `ASSERT` (938; `partitionmodelplen.cpp:135`). Done in 17 added lines, with comments, and one in the header (decisions 005, 009); S3b's 27 lines through `LinkedModelHooks` became the checked cast in CR's commit 4 | linked optimization runs `minimizeMultiDimen` on the `PartitionModel` object, which no model override reaches, and only this function knows when a linked fit starts and ends and what the optimizer returned | for a legacy model the cast fails and every call takes the unchanged path; `minimizeMultiDimen` runs on `PartitionModel` only in this function (verified), and the cast only ever sees a `linked_models` entry, and RTTI is on (no `-fno-rtti`; the class already uses `dynamic_cast`) |
| `main/phyloanalysis.cpp`, `reportPhyloAnalysis` 1409-1416; citation block 164-179 | S3a (call); S4 (export, citation) | S3a: one call to `ModelNonrevFixedEq::reportRun` at the top of `reportPhyloAnalysis`, after its master-only return and before its `OUT_IQTREE` early return (Q1 of the S3 plan). S4: the export files and diagnostic at the same call (decisions 009, 010), only its comment changed; in `reportReferences` one flag so that `--model-joint` with an NQC model takes the nQMaker block rather than QMaker's (Peter, 2026-10-26: `--model-joint` only, NONREV's rule) | IQ-TREE prints no model details on the `+I+G` path at default verbosity, so S3-1's summary needs a print site outside the fit; `reportPhyloAnalysis` runs once per analysis on the master, after `--runs` has restored the best run, whereas `runTreeReconstruction` (3544) runs once per bootstrap replicate; the report prints Q at 6 decimals (633, in the fixed mode set at 1528-1529); the citation test matches only the substring "NONREV" | the call does nothing when the run has no NQC model |
| `main/phylotesting.cpp`, `mixRevNonrev` 448-489 | S6 | mixed-family guard and fixed learned candidates | Level 3 | deferred |

Not touched in any slice: `model/modelmarkov.{h,cpp}` (decision 015),
`utils/optimization.{h,cpp}` (decision 009), `ModelProtein::init`, the likelihood kernels, the `PartitionModel`
constructor's frequency-pooling block (NQC's
`FREQ_USER_DEFINED` already skips it, verified `model/partitionmodel.cpp:118-119`), and every
vendored directory.

## 2. Specifications

### 2.1 The chart, namespace `fixedeq`

Free functions in namespace `fixedeq` over Eigen types of dynamic size, declared in
`modelnonrevfixedeq.h` ahead of the class and defined in `modelnonrevfixedeq.cpp` (the separate
pair `fixedeqchart.{h,cpp}` from S1 until CR's commit 7; decision 012). They use nothing of
IQ-TREE's, share the class file's 17-digit formatter (the classic locale), have no process exit
and keep no static mutable state. A function that can fail returns a `Status` (`ok`,
`invalidInput`, `nonFiniteCoordinate`, `softmaxUnderflow`, `nonPositiveNu`, `nonFiniteRate`,
`nonPositiveRate`, `invalidTarget`) and writes its outputs only on `ok`. Every function works for
any n ≥ 3; the C++ unit tests ran n = 3, 4 and 20 until their retirement.

- Coordinates: row-major; within row i, the destinations other than i and r(i) in increasing
  index (the G0 manifest's `chart.order`). This is the checkpoint layout, from S2.
- Target (`parseTarget`): strict parse of a frequency string with commas, ASCII whitespace or
  slashes as separators, a run of them counting as one; exactly the requested number of entries,
  each an ASCII decimal (`[+-]?(d+(.d*)?|.d+)([eE][+-]?d+)?`) read in the classic locale, finite,
  greater than 0 and at least a caller-supplied minimum; a sum, taken left to right, within 1e-6
  of 1, then each entry divided by that sum once, with the sum returned (decision 006). It
  rejects NaN, infinities, hexadecimal and the non-numeric tokens that IQ-TREE's own reader turns
  into random draws (verified, `model/modelmarkov.cpp:1761-1796`, `utils/tools.cpp:408-428`). It
  is stricter than the oracle's `parse_target`, which through Python also accepts non-ASCII
  digits, underscores and Unicode separators.
- Log-ratio jump build (D01; `jumpMatrix`, `solveStationary`, `generatorFromJump`, `build`): per
  row, a stable softmax over the n − 1 off-diagonal destinations with the reference logit fixed
  at 0, rejecting a jump probability that is exactly 0 after the exponential or after the
  division by the row sum (PLAN.md constraint 2; the oracle checks only the first); ν from the
  augmented system [1ᵀ; (K − I)ᵀ] ν = e₁ by column-pivoted Householder QR, the approach of
  `computeStateFreqFromQMatrix` (verified, `model/modelmarkov.cpp:2119-2131`) with the transpose
  formed explicitly, and ν required finite and positive; q_ij = (ν_i / π*_i) K_ij; the diagonal
  completed from the off-diagonal row sums; every off-diagonal rate required finite and strictly
  positive.
- Inverse: K_ij = q_ij / (−q_ii) and z_ij = log(K_ij / K_{i,r(i)}), with no box applied.
- References: row maxima of a seed matrix, ties to the lower amino-acid index (D01, decision
  011).
- Seeds: a reversible seed becomes q_ij = R_ij π*_j normalized to unit mean rate
  (`reversibleSeed`); a non-reversible seed keeps its jump chain, which is the flux-preserving
  transfer of synthesis section 6.3 (`transferSeed`).
- Diagnostics: ‖π*Q‖∞, scaled row residuals, |mean rate − 1|, minimum rate and flux, the
  residual of the ν solve, and the mismatch of the exit rates with ν_i / π*_i. They are reported
  and never used to reject a proposal (decision 021).
- Finite-difference step (`scaledStep`): signed h₀ = η max(s, |x|), negative when x + h₀ would
  leave the upper bound (decision 005), returned as the probe's displacement (x + h₀) − x,
  IQ-TREE's own idiom (verified, `utils/optimization.cpp:930-931`). When |x| ≥ h₀ the
  subtraction is exact (Sterbenz), so the step is exactly the distance the probe moved; it can
  still differ from h₀ in the last bits, because x + h₀ rounds.
- First-order test (`firstOrderTest`, S4): decision 009's export label from coordinates x, a
  gradient g of −lnL, the box, the objective f and gtol, as section 2.2 item 4 states it. It
  returns the statistic, its coordinate (the lowest index on a tie), the counts at each bound and
  outside, and whether it passed; non-finite x, g, f or gtol, a lower bound above the upper (or
  either bound NaN), unequal or empty sizes, or gtol ≤ 0 are `invalidInput`. The oracle's
  `chart.first_order_test` repeats it operation for operation.
- No other chart: no positive-ratio or T3 build is compiled (D01).

### 2.2 NQC model class

Construction (decisions 002, 006, 011):

1. Construct the `ModelProtein` base through its protected constructor, which reads no model
   (the public constructor's `init` unroots a rooted tree when it reads a named model; verified,
   `model/modelprotein.cpp:1121`, `model/modelmarkov.cpp:1856`, `97-101`). Then read the seed as
   the NONREV branch of `init` does (verified, `model/modelprotein.cpp:1214-1231`): the
   `--init-model` name from the models block, or the `--init-model` file, otherwise LG, each with
   tree adaptation off, and without `rescaleRates` (decision 002). The target never reaches
   `ModelMarkov::readStateFreq` (decision 006).
2. Reject unsupported combinations (decision 008).
3. Parse and validate π* from `freq_params` with the pure module, under decision 006's rules,
   with the minimum max(`min_state_freq`, `ZERO_FREQ`), so that D07's check against both holds.
   Report both the raw and the normalized vector. Then, unless `link_model` is set (NONREV's
   condition), print NONREV's two overfitting warnings worded for NQC through `outWarning` (CR's
   message commit, W1).
4. Build the seed Q from the seed read (`reversibleSeed`, or for a non-reversible seed
   `transferSeed`, which keeps its jump chain), then set `state_freq = π*` and call
   `setReversible(false)` for every seed, which roots an unrooted tree and keeps a rooted one
   (verified, `model/modelmarkov.cpp:145-149`); nothing else roots the tree for a model read with
   adaptation off. What the call does to `rates[]` (it converts or zeroes them, verified, lines
   112-119 and 133-137) is harmless: the seed has already been read out of `rates[]`, and the
   constructor's decomposition rewrites them from the coordinates (CR reuse review, section 1.2;
   CR's A1).
5. Build LG at π* from the built-in models block and take the references from it, whatever the
   start (decision 011).
6. Encode the start through the inverse chart. The start is not checked against the domain; as
   for every IQ-TREE model, the line search clamps trial points into it (decision 007).
7. Set `num_params = 360` and the name, then call `ModelMarkov::init(FREQ_USER_DEFINED)`, which
   sets the frequency type and decomposes; it is qualified because `ModelProtein::init` hides it
   (CR's A3).

Optimizer interface: `getNDim` returns 0 when fixed and 360 otherwise; `getNDimFreq` returns 0;
`setVariables` copies the accepted coordinates out; `getVariables` compares exactly with the
trial coordinates, copies them in, and returns whether anything changed; `setBounds` sets the
declared domain with `bound_check` false, so there are no random restarts at dimension 360
(synthesis section 5).

Two coordinate arrays. The *trial* array holds the coordinates `getVariables` last received; the
*accepted* array holds the last coordinates that built successfully, and is what `setVariables`,
the checkpoint and the report use, so a proposal that failed to build is never saved or reported
(PLAN.md constraint 2). A failed build leaves the accepted array, `rates[]` and the eigensystem as
they were and sets a flag tied to the trial array. The next `getVariables` call with different
coordinates rebuilds, and the flag clears once a build succeeds; the array is never reverted on
failure, so a return to the last good point always compares as a change.

Decomposition (decision 015, which states the override's steps): the base then unpacks `rates[]`
into `rate_matrix`, skips the π reset and solve, rescales by a factor equal to 1 up to rounding,
and eigendecomposes. The class never writes `state_freq` after construction.

`targetFunk` repeats the base routine's statements (verified, `model/modelmarkov.cpp:1091-1118`)
and returns 1e30 when the flag is set. `optimizeParameters` repeats the base routine's statements
in order (verified, `model/modelmarkov.cpp:1166-1244`), except that it leaves out the second vector
`variables2`, which only the base's commented-out L-BFGS-B block reads, and adds the start flag
(`fit_starting`) and `checkFit`, which takes the optimizer's own returned score, discarded by the
base routine, for the post-fit checks.

Derivatives (decision 005): one loop, `scaledDerivative(Optimization &objective, x, dfx)`,
runs the scaled, bounds-aware forward difference on any objective (S3b; in S2 it is
`derivativeFunk`'s body). The single-model `derivativeFunk` passes the model itself, and
`linkedDerivative` passes the `PartitionModel` object. The loop keeps the start-score capture and
the `-vv` first-gradient print. A central stencil exists only for validation.

Post-fit checks (decision 009, which states what they do) run in `checkFit` after every
single-model fit, in `endLinkedFit` after every linked fit (S3b), and at export (S4):
- `state_freq` is compared bitwise with the parsed target after every fit, stopping with
  `outError` on a mismatch. This is the decomposition guard's rule, applied where no
  decomposition may follow: between NQC fits IQ-TREE updates rates and branches without
  decomposing Q.
- Under `-v` the record is printed once per fit, as three lines in S2's wording (scores; bounds;
  residuals), so `nqc/fitrecords.py` still parses it. It replaces S2's `writeInfo(cout)` call,
  which IQ-TREE's `-v` round loop repeated.
- A re-scored lnL below the start is printed after those lines with `outWarning`: in the log at
  every verbosity, on screen except under `-quiet`.
- `checkFit` runs only outside parallel regions, because unlinked partitions are refused; a
  comment records that.

Guards: `getStateFrequency` returns π* unchanged, without the base's renormalization (decision
015); `setStateFrequency` and `adaptStateFrequency` accept only a vector bitwise equal to π*;
`setRateMatrix` and `setFullRateMatrix` stop with an error rather than re-encode, until a
reachable caller exists: their only callers (rate-linking in mixtures, site-specific
frequencies) are refused.

Refusals (decision 008; this is the full list):
- non-protein data, in `createModel`;
- `+F`, `+FQ`, a bare `+FU`, no `+F`, and `NQC{...}`;
- `-optfromgiven`; `-jointopt`; `--link-exchange-rates`;
- `+T` tree mixtures and the HMM options (`-hmmster` requires `+T`, `utils/tools.cpp:5544-5549`);
- GHOST `+H`, read from the partition's own model string (`aln->model_name`) as well as
  `params.model_name`, because a charset written `NQC+F{...}+H4` never reaches the latter;
- site-specific frequencies (`-fs`, `-ft`), checked second, after ModelFinder, because the
  site-specific path builds each model without the `+F` string (`model/modelfactory.cpp:655`);
  ModelFinder is checked first, since a candidate's string may also lack it;
- `--eigen` and `--lie-markov`: the non-reversible transition matrix has no
  `--lie-markov` branch and stops at an `ASSERT`, for NONREV and UNREST too (PLAN.md maintainer
  question 14); `--scaling-squaring` behaves as for NONREV;
- a rate model inside `--model-joint`, detected as a component other than `+F`
  outside braces in a joint string that names NQC: IQ-TREE drops a braced one such as `+G4{0.5}`
  under `-S`, `-Q` and `-p` (maintainer question 13); a bare `+G4` under `-p` stops in IQ-TREE's
  own parsing first ("File not found NQC+G4");
- ModelFinder in any form, detected when `Params::dating_mf` is set. Matching TEST or MF at the
  start of `-m` (S2's method) misses an omitted `-m` with `-mset NQC+F<name>` and a partition
  file with a partition lacking a model. `runModelFinder` sets the flag before it builds
  any candidate (`main/phylotesting.cpp:1389`, ahead of the fast tree at 1433 and of the candidate
  tests; MixtureFinder also reaches it), and no NQC model is built before ModelFinder runs. So it
  is the run-time signal, without editing ModelFinder, although named for dating; a comment says
  so. Not covered: IQ-TREE's library build, which copies `Params` (`main/main.cpp:3627`); NQC is
  not offered there;
- AliSim (simulate from the exported matrix);
- unlinked partitioned use: a partition file (`-p`, `-q`, `-Q`, `-S`) without `--model-joint` or
  `--link-model`. The check comes after the AliSim check, which also sets
  `partition_file` (`main/main.cpp:3233`), so AliSim keeps its own message;
- `-mstore`: from the end of each model optimization `ModelFactory` serves transition
  matrices from a cache keyed by branch length, which the export's probes would reuse, and which
  linked fits may reuse after each partition's own update (not verified; maintainer question 9);
- `--runs` above 1: `runMultipleTreeReconstruction` restores the best run into a tree whose
  likelihood kernel it never sets, and the export's diagnostic computes likelihoods there (S4's
  binary crashed). The model is first built in run 1, after its starting tree and
  before any fit; under `-S` with a tree search, upstream's crash in that starting tree comes
  first (PLAN.md maintainer question 11);
- `--root-test`: `testRootPosition` re-optimizes every branch length after the last fit, `-blfix`
  included, before `reportPhyloAnalysis`, so the export's `export_lnl`, label and gradient would
  describe that state rather than the fit's (aa_example Level 1: −6955.4930 against
  `accepted_score` −6960.2163, "unclassified"; the `.qmat` unchanged; PLAN.md maintainer question
  16);
- in `initMixture`, any mixture component.

IQ-TREE's parser rewrites `+FO{...}` and `+FU{...}` to `+F{...}` for every model (verified,
`model/modelfactory.cpp:484-485`), so those spellings carry a target as `+F{...}` does.

Checkpoint (decision 003; implemented in S2): chart identifier and version, target,
references, coordinates as 17-digit strings, domain, derivative policy, fixed or fitted status,
and accepted score, under the class's own keys. The accepted score is the re-scored
log-likelihood after the model's last accepted fit, under the rate parameters and branch lengths
of that moment, so in Level 2 it is not the run's final score: IQ-TREE's later updates in the
round raise the final score above it. S4's re-import equality therefore runs at Level 1, where
nothing moves after the last fit, and no final-score key is added (Peter, 2026-10-22). For a
linked model the scores are those of the linked objective, the sum over its NQC partitions.

S2's keys also include `fits`, the number of fits made. From S3a the keys add `start_score` and
`optimizer_score` (17 digits, beside `accepted_score`), `accepted_fit` (the fit that produced the
accepted state), `bounds` (lower, upper, outside), `residuals` (the seven diagnostics of section
2.1 at 17 digits) and `evaluations` (calls of `targetFunk`, for S3c's profiling), and `target` is
written from `state_freq` rather than the class's copy. Restore:
- coordinates, the three scores and `accepted_fit` come back; a score missing from an older
  checkpoint becomes NaN, printed as unknown;
- bounds and residuals are recomputed from the rebuilt Q, because they are derived; otherwise the
  `+I+G` restore of the best start brings back its coordinates but leaves the last start's bounds,
  residuals and start and optimizer scores (S2's behaviour, found in the S3 survey);
- `fits` and `evaluations` are counters, so restore keeps the larger of the current and saved
  values. The `+I+G` restore (`model/modelfactory.cpp:1503-1505`) then no longer winds them back
  past the starts made after the best one, and a resumed run, starting from 0, continues from the
  saved counts.

Restore verifies the target, references, chart and domain against the constructed object,
rejects any mismatch, then rebuilds, decomposes and clears partial likelihoods. A restore that finds none of the class's
keys leaves the model unchanged, as IQ-TREE's own restores do: the +I+G path copies the checkpoint before any model
state is saved (verified, `tree/iqtree.cpp:2365`, `2389`). If the class's restore chains to
`ModelProtein::restoreCheckpoint`, that routine restores `rates[]` at 10 significant digits and
decomposes (verified, `model/modelprotein.cpp:1265-1276`); the decomposition goes through the
override and builds from the coordinates held at that moment, so the class decomposes again
after restoring its own.

Verbose output (decision 021): under `-v` the class prints the seed Q after the base routine's
rescaling at 17 significant digits, and each fit's record (post-fit checks, above); under `-vv`
it prints the first gradient of its first fit with the steps taken, which in a linked run is the
representative's first linked fit. None appears in a normal run. In a linked fit the
`VB_DEBUG` "proposal rejected" print runs inside `PartitionModel::targetFunk`'s parallel loop,
so it is under `#pragma omp critical`, the idiom at `model/partitionmodel.cpp:911-915`.

Linked-compatibility signature (S3b). Every object with the linked name must be an NQC object
and must equal the representative in:
- target and `state_freq`, bitwise;
- references, domain (bitwise), chart and version, and derivative policy;
- accepted coordinates, bitwise (state consistency, synthesis section 7.3).

Otherwise `startLinkedFit` stops with `outError` naming what differs. It checks before every
linked fit, so the first check comes after round 1's per-partition nuisance updates but before
the shared matrix moves; "before optimization" in D06 and decision 011 means before the shared
matrix is optimized. Refusing before those updates would need a second hook call in the
`PartitionModel` constructor. They compute nothing wrong, since each partition uses its own
target, so that extra shared edit was not made.

Linked calls (S3b, decision 005; through `LinkedModelHooks` in `linkedmodelhooks.h` until CR's
commit 4): `PartitionModel` casts its `model` member with `dynamic_cast<ModelNonrevFixedEq*>` and,
for an NQC model, calls three members.
- `startLinkedFit(PartitionModel&)` builds the list of partition models with the linked name in
  `part_order`, with one helper shared with `reportRun` that returns `ModelSubst*` so that a
  partition whose model is not NQC is refused; it keeps the list for `endLinkedFit`, checks the
  signature above and sets the start flag.
- `linkedDerivative(Optimization &objective, double x[], double dfx[])` runs `scaledDerivative`
  on `objective`.
- `endLinkedFit(double optimizer_lnl)`, on the list `startLinkedFit` kept:
  - re-scores by summing each linked object's partition lnL directly, in the list's `part_order`
    order, which is bitwise the sum `PartitionModel::targetFunk` forms, without counting an
    evaluation. Re-scoring through `targetFunk` would record K × 1e30 at a point whose build
    failed. A failed build is warned about, and the last valid state is scored, as `checkFit`
    does;
  - records the fit in every linked object, so every partition's checkpoint struct agrees, each
    object computing its own bounds and residuals and checking its own `state_freq`;
  - has the representative print the `-v` record and any fall, once, before the round's `ASSERT`.
- Without the end call the class cannot learn that a linked fit ended, or the optimizer's score,
  so decision 009's post-fit check could not run for linked fits (decision 005).

Thread safety (constraint 7) of the linked path:
- per object, `targetFunk` touches only its own trial and accepted arrays, Q, ν, `rates[]` and
  eigen arrays;
- `fixedeq::build` is pure;
- the base decomposition already runs in this loop for NONREV;
- the linked calls run outside the parallel region, and the class has no static mutable state.

Report and export (decision 010). NQC has no `writeInfo` override, so it prints
nothing from IQ-TREE's own call sites, as NONREV does (`ModelMarkov::writeInfo` prints nothing for
a 20-state non-reversible model, `model/modelmarkov.cpp:368-376`). Those sites are the `-v` round
loop (S2's duplicate), the default-verbosity print at the end of a fit
(`model/modelfactory.cpp:1747-1749`), the linked representative's default print
(`model/partitionmodel.cpp:953-956`, `model/partitionmodelplen.cpp:186-189`) and the kernels'
numerical-failure dumps.

In their place, the static `ModelNonrevFixedEq::reportRun(IQTree&, ostream&)` prints one block
per NQC model at default verbosity:
- target as given with its sum, target normalized from `state_freq` at 17 digits, references,
  domain;
- fits, the accepted fit's three scores, bounds, residuals, likelihood evaluations;
- for a linked model (S3b), one block per linked model, from its representative and with the
  number of partitions, not one per partition object.

It is called once per analysis from the top of `reportPhyloAnalysis` (section 1.2). In a run
without an NQC model it only reads and returns; for a partitioned run it builds the partition
order only after finding an NQC model, since at `-v` building the order prints it. With `-b 1`
IQ-TREE reports only the single replicate, since `-b 1` turns off the original-alignment analysis
(caller 4678, section 5); with `-b N` it reports the original once (caller 4738). A run that
stops at the linked `ASSERT` never reaches it; for that case the fall line printed before the
`ASSERT` and the checkpoint keys are the record (accepted).

S4 adds the export and the stop classification to `reportRun`, in this order (decisions 009,
010):
1. **`<prefix>.NQC.qmat`**, written first so that an abort inside a probe cannot lose the fit:
   the 20 rows of `rate_matrix`, the normalized Q the likelihood used, then `state_freq`, bitwise
   π*; each value `%.17g`, separated by single spaces, LF line ends, and no header, since the
   reader chooses a full matrix from the first token's sign. IQ-TREE's reader re-solves π from Q
   and applies `rescaleRates`, so a re-import matches the fit to rounding, not bitwise.
2. **One line at default verbosity** announcing the diagnostic and its evaluations. It also
   bounds the parsers that count switch and rejection lines: those after it come from probes.
3. **The diagnostic**, on the objective the fits used: the model for one alignment; for a linked
   model the `PartitionModel`, whose public `model` member is set to the representative for the
   diagnostic and restored after, the swap `optimizeLinkedModels` makes (outside it the member is
   a dummy "JC", and `targetFunk` matches partitions by its name and unfixes each per call, keeping
   partitions parallel as in fits).
   - Before: copy x0, the accepted coordinates (sized by `accepted.size()`, since `getNDim` is 0
     for a fixed model), and every linked object's `evaluations`; check that every linked object
     holds x0 bitwise; rebuild each at x0, then `initializeAllPartialLh` and `clearAllPartialLH` on
     the tree, because `-b N`'s report follows `copyTree` and `readTreeString` with no
     reinitialization (`optimizeConTree` reinitializes after the same re-read).
   - f0 = targetFunk(x0). For each k, probes at x0 ± h with h = 1e-3 max(1, |x_k|), 021's
     central-reference step; g_k = (f⁺ − f⁻) / (h⁺ + h⁻), h± the probes' displacements. A probe
     that returns 1e30 is a failed probe.
   - After: targetFunk(x0), then the counters are put back, so `evaluations` counts fits only.
     An `ASSERT` checks that `rate_matrix` equals its earlier copy bitwise (the `.iqtree` prints
     that matrix and `-z` reuses the model) and that this value lies within decision 038's line of
     f0. It is bitwise equal at one thread; at more, the non-reversible kernel adds its packets'
     sums in the order threads finish them, so it can differ by rounding (PLAN.md maintainer
     question 12).
   - 722 evaluations: 6 to 14 percent of a first linked fit's.
4. **The label**, from `fixedeq::firstOrderTest` with gtol `TOL_RATE` (1e-4), the smallest gtol
   NQC's fits receive, since they receive max(`gradient_epsilon`, `TOL_RATE`) and
   `gradient_epsilon` defaults to 1e-4 (CR's A9 replaced the chart's own constant of the same
   value). Per coordinate the usable part
   of g, the derivative of −lnL, is |g_k| inside the box, max(0, −g_k) at the lower bound and
   max(0, g_k) at the upper; s_k = that × max(|x_k|, 1) / max(|f0|, 1), dfpmin's scaling. "first-order
   stationary at the optimizer's tolerance" when max s_k < 1e-4, no coordinate lies outside and no
   probe failed; otherwise "unclassified", with the reason. It certifies no peak (039).
5. **The summary** gains the label and both file paths, and says that the fit is re-used with
   `-m <prefix>.NQC.qmat`.
6. **`<prefix>.NQC.info`**, after the line `# NQC export record of <qmat>` (CR's M4), one
   `key: value` per line.
   - Written with the checkpoint's own strings: `target`, `chart`, `chart_version`,
     `references`, `domain`, `derivative`, `coordinates`, `fixed`, `fits`, `evaluations`,
     `accepted_fit`, `start_score`, `optimizer_score`, `accepted_score` ("unknown" where the
     checkpoint has no key), `bounds`, `residuals`.
   - Also: `model` (the model's name); `state_order`; `target_as_given` and `target_sum`;
     `reference_letters`; `start` (LG rebuilt at the target, or the `--init-model` name or file and
     whether it was rebuilt or transferred, recorded at construction); `random_seed`; `command`
     (the checkpoint's `iqtree` struct); `linked_partitions` (0 for one alignment); `residual_names`
     (the order of `residuals`); `export_lnl` (f0, the log-likelihood of the exported state under
     the run's final nuisances, not a checkpoint key); `stop`,
     `stop_reason`, `stop_statistic`, `stop_coordinate` (1-based, as the `-vv` gradient print),
     `stop_line`, `stop_step`, `stop_failed_probes`, `stop_gradient` (360 values);
     `diagnostic_evaluations`; `qmat`; `iqtree_version`.
   - No source commit: the binary does not know it, and the drivers record commit, clean-tree
     status and the binary's SHA-256 beside every run (Peter, 2026-10-26).

The `.iqtree` Q block stays as it is. So do the `.iqtree` "Model of substitution" line, a
partitioned run's `.best_model.nex` and the `.iqtree` AliSim command, none of which carries the
target or the fitted matrix, so none re-runs the fit; the summary points to the export instead
(Peter, 2026-10-26; maintainer question 8).

## 3. Test specification

### 3.1 Layer 1: Python oracle

The package is `test_scripts/fixedeq/oracle/`, and its tests use the pass lines of decision 021.

- Charts (log-ratio, positive-ratio, T3 in the D04 gauge, and conversion from P-positive's star
  gauge), seeds, residuals, and κ of the augmented ν system (`chart.nu_condition`). The positive-ratio and T3 charts are test references only
  (D01).
- Reproductions of the documented numbers: dimensions 360, 189 and 171; round trips; reversible
  reduction; the T3 triangle bound 20.72; the non-concavity curvature 0.01538 (P-log Appendix B;
  `verify_constrained_nq.py`).
- The three design scripts rerun from copies outside the repository, with their outputs compared
  against the values the design documents report, by `design_rerun.py` under decision 019. The
  24 values the 2026-10-04 rerun did not reproduce are not test targets (decision 020).
- Rooted likelihood: Newick, PHYLIP and FASTA readers; ambiguity as IQ-TREE treats it (B as N or
  D, Z as Q or E, J as I or L, verified `model/modelprotein.cpp:1350-1366`; other unknown
  characters as all states); discrete Gamma with IQ-TREE's mean categories (`gamma_median`
  defaults to false, verified `utils/tools.cpp:7276`); +I; sums in log space with scaling.
- Derivative rules: IQ-TREE's legacy step and the scaled step, with a central reference checked
  over several step sizes.
- IQ-TREE's optimizer, ported from `utils/optimization.cpp` with its failed-line-search path, for
  the S2 toy comparison (decision 017).
- A linked objective (S3b, `nqc.LinkedObjective`): the partitions' `Objective`s at the same
  coordinates, summed from 0 in partition order, each with its sites, the run's input tree text
  (never the run's own `.treefile` or a checkpoint newick) and its rate model, and a partition
  rate (`-p`, `-q`) folded into the rate categories; `normalize_part_rates` repeats
  `PhyloSuperTreePlen::normalizePartRate`'s operations in order, for `-q`'s `{x}` rates.
- A port of the target estimator (PLAN.md, "Where π* comes from"). The oracle's port of the
  estimator, `test_scripts/fixedeq/oracle/target.py`, reproduces IQ-TREE's "Mean state
  frequencies" line, printed at 8 decimals, for the turtle data under both `-p` and `-S` (verified
  2026-10-05).
- The target parser (`target.parse_target`), summing left to right as `fixedeq::parseTarget` does
  (NumPy's pairwise sum normalized 2,140 of 5,000 random targets to other bits),
  so the drivers' bitwise target checks hold for any target. A test holds it to the compiled
  parser's fixture, `unittest/fixtures/targets.txt`.
- The direct balanced-flux reference of S5 (D10, decision 042), `oracle/flux.py`:
  - Chart. Fluxes f_ij = π*_i q_ij in `t3._edges` order; C = [D; 1ᵀ] (balance rows and unit mean
    rate), b = e_n, rank n, so n(n − 2) free directions, 360 at n = 20; the polytope does not
    depend on π*. The canonical form (f0 uniform, Z = `null_space(C)`) serves the map tests. The
    solver works in a re-centred scaled basis f = f_c ⊙ (1 + N_c u), N_c = `null_space(C diag(f_c))`,
    because fluxes at NQC's peaks span about 1e-13 to 1e-1; it restarts at its endpoint until a
    restart gains less than 1e-4 over the previous endpoint, at most 10 times, with no projection at
    a restart. A non-finite
    or non-positive flux is refused before any likelihood; Q = f/π* off the diagonal, diagonal from
    row sums, never renormalized. Fitting uses only `t3._edges`, `cases.generator_from_flux`, the
    likelihood and SciPy.
  - Domains. Matched: NQC's box for the same references and bounds, written exactly as
    e^lo f_i,r(i) ≤ f_ij ≤ e^hi f_i,r(i), 720 inequalities that with Cf = b imply strict positivity,
    so one set in two charts (D03). Open (reported only): f > 0, kept interior by the barrier, with
    no flux floor, since P_box's fluxes reach about 1e-13; no active-set finish, since its faces
    f = 0 lie outside it, so a fit not stopped by μ = 1e-10 ends unconverged at the barrier floor.
  - Gradient. `likelihood.log_likelihood_gradient` returns lnL and G = ∂lnL/∂Q from an upward and a
    downward pass per rate category and, per branch and category, the adjoint of `expm_frechet`;
    ∂lnL/∂f_ij = (G_ij − G_ii)/π*_i; the z-gradient through `chart.derivative`. It refuses `+I` and
    a nonzero root-branch length.
  - Solver (decision 042). A log-barrier Newton method, `flux.fit`: barrier subproblems
    min −V − μ Σ log s over the normalized slacks, μ from 0.1 down by 0.1, each ended when its Newton
    decrement λ²/2 ≤ 0.1 μ (or after 100 steps, or when the line search finds no decrease above
    rounding); below the objective's rounding (λ²/2 ≤ 1e-12 |φ|) the Newton step is taken whole if φ
    rises by no more than that rounding, until a step stops halving λ²; a restart that ends more than
    1e-4 lower is unconverged and the higher endpoint kept; the Hessian of −V by forward differences
    of the analytic gradient (`flux.difference_hessian`; central in the finish; step 1e-6 in u,
    probes over a process pool, kept at positive fluxes and so up to 1e-6 relative outside the box),
    the barrier's exactly; the step from the least-squares form [Lᵀ; √μ S⁻¹G], −V's Hessian damped
    only when not positive definite; an Armijo line search inside 0.995 of every slack, so no
    evaluation ever leaves the domain; the basis re-centred once a flux moves 50% from its centre.
    Every start is strictly feasible: coordinates within 1e-9 of a bound are moved 1e-9 inside in
    z (restarts too), and the lnL change is recorded. Stopping, decision 039's declared setting: μ ≤
    1e-10 and the analytic projected z-gradient ≤ 1e-6, checked after every step; caps of 50,000
    Newton steps and 4 h per fit; any other ending is unconverged. Active-set finish (Peter,
    2026-11-08), entered when the subproblem at μ = 1e-10 ends without that stop: a primal
    active-set Newton method with no barrier (μ recorded as 0); working set first the rows within
    1e-6 of their bound, or within 1e-2 with a slack that fell to at most 0.6 of its value one level
    earlier; each step solves Newton, its Hessian by central differences (forward ones are indefinite
    along directions the data barely constrain and stalled V3, `explore/v3_diagnosis.py`), with the
    working rows as equalities, closing their slacks in the same step; the rows that block a step
    join, tied rows together and with no step when one is at its bound; a step cut short resets the
    halving test; at a stationary point rows with multiplier below −1e-7 leave, moved 1e-9 off their
    face; with every multiplier kept, a decrement below 1e-6 of the rounding ends the finish only once
    it stops halving or is zero, the step taken meanwhile, since a gradient along stiff directions can
    hide below it while the declared stop fails (SIM-1's R4, `explore/r4_finish_diagnosis.py`; decision
    042, 2026-11-16); the basis re-centred as in the barrier; at most 300 steps; without the stop, the finish
    returns its entry point if that is higher (the 2026-11-08 review's fixes). SciPy's
    `trust-constr`, planned first, failed in development (decision 042). Recorded per fit: the KKT
    residual with bounded-least-squares multipliers, m·μ, evaluations, Hessian gradients, steps,
    backtracks, dampings, re-centrings, the ending and wall time. That residual (`flux.kkt`)
    minimizes over active thresholds, an all-rows fit included, so it is a record; the test is
    `flux.certificate`, the same residual with the active rows fixed at normalized slack ≤ 1e-6, the
    m·μ threshold (decision 039, line in 021; 1e-12 until 2026-11-17, when barrier endpoints meeting the
    declared stop with bound rows at slacks 4e-11 to 1e-6 failed it, `explore/screen_certificate_probe.py`).
  - Certificate of the concave validation problems (decision 021): the Lagrangian duality gap
    D(η, ν) − F(f̂), D = bᵀη + Σ N_e(log(N_e/w_e) − 1), w = Cᵀη − Aᵀν > 0, ν ≥ 0, smallest over the
    barrier's multipliers ν = μ/(Af) and bounded least squares at several active sets, each weighted
    by √N_e / f_e (`flux.duality_gap`).
  - Around it: `nqc.Objective.from_patterns` (tip-vector columns, real weights as counts; refuses
    `+I`); gradients on `Objective` and `LinkedObjective`, which gains `log_likelihood(Q)`; an
    optional analytic pass in `lbfgsb_fit`, its default unchanged (decision 017's port is not
    touched), which, when L-BFGS-B ends above `pgtol`, ends with a projected Newton finish: the
    Hessian by central differences of the analytic gradient on the free coordinates (those not at a
    bound the gradient pushes against), spread over the driver's pool; a coordinate the step would
    push out of the box held for that step; the step cut at the first bound; `flux.py`'s finish's
    acceptance; at most 20 steps, its entry point kept if lower without the stop (decision 042,
    `explore/z_climb_diagnosis.py`). SIM-1 reuses the gradients and the flux reference, not the z
    climb (decision 039), on exact pattern frequencies.
- SIM-1's additions (specification in section 3.8): `oracle/simulate.py` (π*, truths, the dial, T3 and
  T1 transports, C, exact weights over all columns for a mixture of components, which covers
  composition, profile and topology mixtures, and masking); `builtin.frequency_profiles` (C20's
  `frequency` lines and weights); tip arrays (`likelihood.tip_arrays`) built once in both `Objective`
  constructors, where `site_log_likelihoods` and the gradient rebuilt them on every call (about 20% of
  a 160,000-pattern gradient), with values bitwise equal to the per-call path, tested; the SIM-1 plan's
  planning numbers reproduced to their printed digits (`tests/test_oracle_simulate.py`).
- SIM-2's additions (specification in section 3.8, "SIM-2's plan"):
  - `simulate.shift_to_tv`: s solved for a TV, at the first crossing on brackets doubling from [0, 1].
  - `simulate.rarity_mask`: decision 045's masking of simulated alignments. CLOAK's curve is given as
    bin edges and probabilities; one uniform draw per residue, shared across strengths, nests the masks.
  - `simulate.transposed`: `dial` at −1, the time reversal.
  - `nqc.GeneParallel`: the linked lnL and gradient over forked workers, each partition's terms added in
    partition order, so bitwise the serial sum; and `nqc.climb_watch`.
  - `optimize.stage_b_climb`, stage B: the stall rule, the time cap and SciPy's endings, returning the
    lowest iterate; and `optimize.low_flux`.
  - Each is tested in its module's test file.

### 3.2 Layer 2: C++ unit tests

Retired by CR's commit 7 (decision 012), on `nq-constrained-pi` since CR's merge back (2026-12-07).
`unittest/test_fixedeqchart.cpp`, built by its standalone CMake project and run by
`test_scripts/fixedeq/unittests/unittests.py` in the Release and sanitizer variants, tested the
chart against the fixtures under decision 021's lines: Q built from z and from the inverse, the
residuals, seeds and references, the rejections, the target parser, the step, the diagnostics and
the first-order test. Its full description is this section as it stood before commit 7, and its
last recorded run, at commit 6, is in CR's close entry in `CHANGELOG.md`. Since the move, the chart
is tested only through the binary; the tests' contrived chart inputs are not reached (section 3.9,
"Cannot show").

The fixtures stay, since `tests/test_oracle_target.py` reads `targets.txt`. They are written by
`test_scripts/fixedeq/make_fixtures.py` from the oracle and committed from a clean tree (in S1,
commit `c349e41a`, seed 20261019).
- **27 chart cases** at n = 3, 4 and 20.
  - 17 have ground truth built without the chart's ν solve: random balanced fluxes from directed
    cycles (9), reversible seeds of random exchangeabilities (6), two exact 3-state cases (one
    with a non-uniform ν, which a transposed solve gets wrong, and a reference tie), and LG
    rebuilt at the decision 023 target.
  - 10 are built by the oracle's chart: NQ.pfam's jump chain transferred to that target, skewed
    targets with 19 entries at 1e-4, near-reducible chains at n = 4 and 20, coordinates across the
    first default box and beyond it, and one logit near the exponential's underflow.
- **Headers.** Each records the condition number κ of the case's augmented ν system
  (`chart.nu_condition`) and the oracle's own error against the pass line.
- **Self-check.** The generator writes nothing if any case fails decision 021's lines in the
  oracle itself, and it refuses a non-empty output directory.
- **`targets.txt`.** 25 target strings with the oracle's verdicts, and each accepted vector
  normalized as the compiled parser does it.

### 3.3 Layer 3: differential likelihood

Against the unmodified binary first: `-m <Q file> -te <rooted tree> --show-lh`, or `-blfix
-keep-ident` if `--show-lh` gives too few digits, for NQ.pfam and for a random non-reversible Q
written at 17 digits; with and without a fixed +G4 and +I; on `example/aa_example.phy` and on
one partition of `turtle_aa`. `-blfix` also switches off the +I+G restart path (verified,
`utils/tools.cpp:3389-3395`). From S2: the Q the class builds at its seed equals the oracle's,
and IQ-TREE's first log-likelihood at the seed equals the oracle's. The output compared is the
initial log-likelihood that `--show-lh` prints at precision 17 (S0 probe (d)), and the tolerance
is 1e-8 relative (decision 021). The comparison against the unmodified binary is
`test_scripts/fixedeq/differential/differential.py`. The S2 seed runs add `-nparam 2`, which skips
the fitting loop (verified, `utils/tools.cpp:2860-2867`, `model/modelfactory.cpp:1636`), since
`--show-lh` alone does not stop a model with free parameters from being fitted; the class's Q is
read from its `-v` output (decision 021). The S2 checks, with decision 021's further lines, are
`test_scripts/fixedeq/nqc/nqcchecks.py`, at these points (formerly decision 030):
- **Gradient.** `example/aa_example.phy`, decision 023's target, `+G4{0.5}`, the rooted tree of
  baseline run 2 with branch lengths fixed; at the LG seed, and at a start built by the oracle
  from the seed's coordinates with one free coordinate per row set to 1e-9, written at 17
  significant digits and passed by `--init-model`. The legacy step there is reported, not
  asserted.
- **Toy problem (decision 017).** 8 taxa, 3000 sites, no rate variation, simulated from NQ.pfam's
  jump chain transferred to the target on a rooted tree with branch lengths uniform on
  [0.05, 0.3], by the frozen binary's AliSim (or a seeded simulator in the oracle if AliSim
  refuses the Q file), every seed recorded. IQ-TREE makes exactly one
  Level 1 fit (`-te -blfix -nparam 3`); the oracle's port makes one `optimize_model` call with
  the scaled step, the same bounds and gradient tolerance; both start at LG rebuilt at the
  target. Asserted: the start scores, the first gradients and the final scores (decision 021).

Independent reference (S5; decision 042; lines in decision 021's S5 rows). The driver is
`test_scripts/fixedeq/reference/reference.py`, with steps `validate`, `calibrate` and `compare`, one
problem per invocation; it writes results.json and report.md with provenance and exits 1 on any
asserted failure. Confirmatory.
- **Problems**, all Level 1 with every nuisance fixed and no identical sequences: toy (`nqc/toy.py`,
  SHA-256 against the toy calibration's results), toy-300 (its first 300 sites), aa_example (baseline
  run02's rooted tree, `+G4{0.5}`), twopart under `-S` (`+G4{0.5}`).
- **Validation**, before any comparison and never compared with NQC: the concave problem
  max Σ N_e log f_e at n = 3, 4 and 20, open (also solved by the technical plan's dual Newton
  iteration) and with NQC's ratio constraints binding at a known optimum (n = 4, 20: f* with chosen
  coordinates at the bounds, N = f* ⊙ (Cᵀη − Aᵀν) for ν > 0 on those rows); exact pattern frequencies on a
  rooted three-taxon tree at n = 20, N = 10⁶ sites, from an interior cycle-flux truth and from an
  extreme one (LG at π* with about 160 coordinates at the lower bound). pytest runs n = 3 and 4.
- **Fits per problem**: NQC at defaults (`-vv`) and relaxed (`-me 1e-6`, `-nparam 302` and
  `--loop-model 300`: 301 linked rounds on the single path, 300 under `-S`), both with
  `--nqc-domain 1e-5,1e5`, ending rule recorded; z climbs from the relaxed endpoint by `lbfgsb_fit`'s
  analytic pass at L-BFGS-B memory 20 and 5, which calibrate L and are written before any flux fit;
  the reference from LG at π* and from the relaxed endpoint. Reported only: two seeded random starts
  on toy and toy-300, and an open-domain fit from the reference's endpoint.
- **Outcomes.** Each fit is converged, unconverged or failed, and every fit is tabled and counted.
  With a compared fit unconverged, the same-peak rows are "not evaluable". When a same-peak row
  fails, each fitter of the pair restarts from the other's endpoint, and the pair is labelled: the
  lower stopped short; the higher not at a peak; distinct stationary points, then one ridge or
  distinct peaks by lnL along the feasible segment between them; cross-start unconverged; or
  undetermined. The row stays failed; the label is the diagnosis.
- **Reported**: NQC's shortfall below the peak with its ending rule; random-start peaks; z and Q
  differences (largest |Δz|; relative Q difference above a rate floor of 1e-3); active sets; segment
  profiles; the open fit's gain and smallest flux; decision 009's label at every endpoint; counts and
  times.

### 3.4 Layer 4: regression baseline

The binary is `~/iqtree3-baseline/iqtree3`, copied from the unmodified build with its SHA-256
recorded. Every run starts in its own new directory under `~/iqtree3-runs/baseline/`, uses
`-seed 1` and `-T 1` except runs 11 and 12, and is repeated twice; runs 11 and 12 are repeated
five times to measure their spread:

1. `-s example/aa_example.phy -m LG+G4`
2. `-s example/aa_example.phy -m NONREV`
3. `-s example/aa_example.phy -m "NONREV+F{0.08,0.06,0.04,0.05,0.02,0.04,0.07,0.07,0.02,0.05,0.10,0.06,0.02,0.04,0.05,0.07,0.05,0.01,0.03,0.07}"`
4. `-s example/aa_example.phy -m NQ.pfam`
5. `-s example/aa_example.phy -m GTR20`
6. `-s example/example.phy -m UNREST`
7. `-s example/example.phy -m 12.12`, a valid Lie-Markov name (verified,
   `model/modelliemarkov.cpp:217-225`)
8. `-s test_scripts/test_data/turtle_aa.fasta -p test_scripts/test_data/turtle_aa.nex --model-joint NONREV`
9. run 8 with `-S` in place of `-p` (`-S` takes a partition file, verified
   `utils/tools.cpp:2107-2116`)
10. `-s test_scripts/test_data/turtle_aa.fasta -p test_scripts/test_data/turtle_aa.nex -m run08.Q.txt -te run08.treefile`,
    with the same repeat's run 8 Q block and tree file copied under these relative names,
    because the report prints the Q file's path
11. run 8 with `-T 4`
12. run 10 with `-T 4` (decision 018)
13. `-s example/aa_example.phy -m LG+C10 -n 0`
14. `-s example/aa_example.phy -m "MIX{LG,WAG}" -n 0`
15. `-s test_scripts/test_data/turtle_aa.fasta -p test_scripts/test_data/turtle_aa.nex --model-joint GTR20 -n 0`

Runs 13 to 15 reach the shared-file hooks no earlier run reaches: `initMixture`'s
`+FMIX` loop (run 13) and its component branch (run 14), and `reportReferences` with a
`--model-joint` model other than NONREV (run 15). Building and reporting the model reaches them,
so they run with `-n 0` and no tree search.

Compared per run: every section of the `.iqtree` report except the opening header, "ALISIM
COMMAND" and "TIME STAMP", which hold paths, the build date and clock times; the tree file; and
the exit code. These contain the log-likelihood, the number of free parameters, the tree length
and the Q block. Wall time is recorded, not compared. The runs use default verbosity and no
`--runs`, so the baseline cannot show output printed only at `-v` or under `--runs`. An item
identical in every baseline repeat must reproduce exactly; one whose repeats differ only in their
numbers is held to the observed spread; one whose text differs otherwise cannot be compared. Run 11 is judged by decision 018
instead; the driver applies that rule when comparing, so the stored baseline keeps run 11's items
as recorded. The driver is `test_scripts/fixedeq/regression/regress.py`. The baseline of runs 1 to
11 and its provenance are in `test_scripts/fixedeq/regression/baseline/`; run 12's, recorded
later from the same frozen binary with run 8 rerun in each repeat to supply its inputs, is in
`baseline/run12/`; runs 13 to 15's, recorded from the same frozen binary on 2026-10-29, in
`baseline/run13/`. A comparison reads all three files (`compare --baseline` given once for each),
and fails on any baseline run missing from the new extract.

### 3.5 Layer 5: invariants and nesting

- Nesting: fit `GTR20+F{π*}`, then seed NQC at that fit with its trees and rate parameters.
  IQ-TREE roots the GTR20 tree through its own conversion, and the reversible likelihood does not
  depend on the root, so NQC's first log-likelihood must equal the GTR20 fit's and its final one
  must not be lower. The fit, its transfer into the NQC run, the reference log-likelihood and
  the tolerance are those of decision 025: a fixed-tree fit carried from its checkpoint, compared
  with a `--show-lh` evaluation of the carried values within 1e-8 × |lnL|. In S3a the GTR20 fit
  is `GTR20+F{π*}+G4` on aa_example with `-te` the unrooted topology of baseline run 2, and the
  evaluation uses that fit's tree file. The NQC run is a Level 1 fit from `--init-model` the PAML
  file, on the same tree file and α, with `-blfix -vv`. Its first log-likelihood is −lnL at the
  first-gradient print, the first fit's start; the `start_score` key holds the last fit's start,
  and a Level 1 run makes several fits. Its final one is `accepted_score`. The NQC fit runs with
  `--nqc-domain LO,HI` computed by the driver from the carried start before the run: one decade
  beyond the start's smallest and largest jump-weight ratios, rounded outward to powers of ten,
  and never inside the default box (LO at most 1e-5, HI at least 1e5); for `aa_example`'s start,
  ratios of 1.19e-7 and 1.13e5 (S3a's gate) give 1e-8 and 1e7. This is a test setting; decision 007's
  default, with no start margin, is unchanged. The same fit in the default box is reported, not
  asserted.
- Target immutability: π* compared bitwise after construction, linking, each linked update,
  checkpoint, restart and export.
  - A single-alignment run dumps no checkpoint between fits, so "after every fit" is the
    class's post-fit guard, observed as exit 0, plus the final key from `state_freq`.
  - A linked fit run uses `-cptime 0 --all-checkpoint` and reads every numbered checkpoint.
    Otherwise a linked checkpoint is dumped at most once a minute (`utils/checkpoint.cpp:150`),
    so per-fit checks would see nothing.
- Counting: 360 plus IQ-TREE's own count of rate, branch and partition-rate parameters, with the
  matrix counted once for linked partitions. IQ-TREE already counts a linked matrix once, by
  unfixing it while it counts (`model/partitionmodel.cpp:250-254`), so no code changes. The
  formulas, read in `ModelFactory`, `PartitionModel` and `PartitionModelPlen::getNParameters`
  and set here before the tests:
  - single alignment and `-S`: per partition, rate dimensions plus branches (none under
    `-blfix`, else the rooted tree's branch count less one);
  - `-p` and `-q`: the super tree's `branchNum`, which counts the root-leaf edge and ignores
    `-blfix`; plus P − 1 partition rates under `-p` and none under `-q`.
  - Rate dimensions: `+G4` 1, `+I+G4` 2, free `+R4` 6 (2 × 4 − 2), braced 0.
  - Expected:

    | Run | Count |
    |---|---|
    | aa_example, Level 1 / Level 2 `+G4` / `+I+G4` / `+R4` | 360 / 395 / 396 / 400 |
    | two-partition data (12 taxa), `-S` Level 1 | 360 |
    | two-partition data, `-S` Level 2 `+G4` / `+I+G4` / `+R4` | 406 / 408 / 416 |
    | two-partition data, `-p` with `-blfix` | 384 |
    | two-partition data, `-p` Level 2 `+G4` / `+I+G4` / `+R4` | 386 / 388 / 396 |
    | two-partition data, `-q` Level 1 | 383 |

  - The count is read from the report, as in S2. S3c also reports NONREV's count minus NQC's, 19
    in every configuration.
- Linked fits (S3b), on `nqc/twopart.py`'s data: one seeded rooted 12-taxon tree; partition A
  simulated by the frozen binary's AliSim from NQ.pfam's jump chain at decision 023's target, B at
  that target cubed and renormalized; 600 sites each, with a two-charset NEXUS file; no missing
  taxon and no identical sequences in a partition (`-p` removes identical sequences), so `-p`'s
  partition trees equal the shared tree. It reuses `nqc/toy.py`'s tree and AliSim helpers, whose
  defaults keep the toy data byte-identical, since the toy case checks its SHA-256 against the
  calibration.
  - Seed and gradient: `-S` and `-p`, `+G4{0.5}` and the given `+R4`, `-te -blfix -vv`, one round
    (`--loop-model 1`; `-nparam 2`); nothing moves before the first linked gradient. Asserted:
    −lnL there against the oracle's linked objective (1e-8); printed steps equal
    fl(fl(x + d) − x) bitwise, d by decision 005's rule with `upper` from the `domain` key; the
    same-rule and central-reference lines (021); at least one coordinate where the legacy step
    differs (0 < |x| < 1; at the LG seed every coordinate is at most 0), so that the bitwise check
    tells the rules apart (had the legacy path run, there would be no print); free parameters.
    Also a `-S` start with the first free coordinate of each row at 1e-9 (`--init-model`),
    asserted to hold 20 coordinates within 1e-8 of zero.
  - Level 1: `-S -te -blfix` with braced rates; `-q` by decision 024, its tree, gamma shapes and
    `{x}` rates from the `-p` Level 2 `+G4` fit; `--link-model` under `-S`, a charpartition giving
    both charsets `NQC+F{π*}+G4{0.5}`. Level 2: `-S` and `-p`
    with `+G4`, `+I+G4` and free `+R4`. All with `-cptime 0 --all-checkpoint`; the Level 2 `+G4`
    runs use `-vv`, since the restart test reads them. Asserted at every numbered checkpoint (a run
    given `--all-checkpoint` that wrote none fails): π* bitwise in the linked
    struct and every partition struct, coordinates bitwise equal across them, references, residual
    keys; at the end, free parameters and the bound keys; at Level 2, the export's content rows; at
    Level 1, the accepted score against the oracle (1e-8). Under `-S`, `+I+G4` takes IQ-TREE's multi-start
    in every round, so its restore is asserted block by block. Reported: `--link-model` against
    `--model-joint`; falls, `ASSERT`, the "BUG" abort, scaling-squaring, bounds. No oracle score at
    Level 2, since no file holds the branch lengths in force at a fit.
  - Refused: `--link-model` with charsets at two targets, or at the same target written to 8
    decimals, at the first linked fit; a charset without a model and no `-m` (ModelFinder runs;
    with `--model-joint` it would not); a charset `NQC+F{...}+H4`;
    `--model-joint NQC+F{π*}+G4{0.5}` under `-S`, `-Q` and `-p`, refused for its rate model.
- `--runs`: `--runs 2` refused, with no `.NQC.qmat` written, on aa_example
  (also with `-b 2`, refused at the first replicate) and on the two-partition data with
  `--model-joint -te -blfix` under `-p`, `-q`, `-Q` and `-S`. The Level 1 fit with `--runs 1`
  has the same `.qmat` bytes, `.info` apart from its command, report sections, tree file and
  checkpoint keys as without it.
- Determinism (decision 038), on turtle: the linked log-likelihood at the seed and the first
  gradient at `-T 1` against `-p` at `-T 4` and `-S` at `-T 3`, 10 runs of each, within decision
  021's lines, never bitwise. Under `-p`, `SuperAlignment(Params&)` caps the threads at the sum
  over partitions of max(1, patterns × states / 4000), which on turtle is 3, one per partition,
  and prints the change; other data can allow more threads per partition. Under `-S` with fewer
  partitions than threads, `PhyloSuperTree::setNumThreads` gives each partition all the threads
  and runs the partitions one at a time, so NQC's code never runs concurrently; `-S` at `-T 3`
  gives one thread per partition, as read in that function (confirmed in S3b by the CPU-to-wall
  ratio). Fits at more than one thread are reported beside NONREV's spread (decision 038): in
  S3b, 5 `-p` Level 2 fits on turtle at `-T 4` without rate variation, the setup of NONREV's
  measured spread (`explore/thread_counts.py`'s pL2), beside one at `-T 1`.
  - The runs use the turtle trees of baseline runs 8 (`-p`) and 9 (`-S`), `-te -blfix`,
    `+G4{0.5}`, `-vv`, and one round (`-nparam 2` under `-p`, `--loop-model 1` under `-S`). The
    seed lnL and gradient are those of the first-gradient print.
  - The driver's runner must pass the thread count, since it appends `-T 1` last and the last
    `-T` wins.
  - Nothing logs the allocation under `-S`, so it is reported as the CPU-to-wall ratio.
- Permuted partition order, the charsets reversed (trees reversed for `-S`). IQ-TREE sums the
  partitions in order of cost (`PhyloSuperTree::computePartitionOrder`, `part_order`), not file
  order, so the reversal leaves the summation order unchanged, and at `-T 1` the runs are bitwise
  equal (decision 021): on the two-partition data at Level 1 the seed lnL, first gradient and final
  coordinates, on turtle at the seed the seed lnL and first gradient. The order IQ-TREE prints at
  `-v` is reported, not asserted. The case tests independence from file order through the
  representative (the first partition in file order) and the checkpoint structs; rounding from a
  different summation order is not exercised. `part_order_by_nptn`,
  which `-p`'s branch-length sums use, is not printed and does not run before the first gradient
  under `-blfix`; a tie in cost would make the order follow file order, which the reported order
  would show.
- Export and re-import (S4; pass lines in decision 021). Asserted from files; printed output
  (the citation, IQ-TREE's "does not match" line on re-import, the summary's lines) is reported
  (Peter, 2026-10-26).
  - Re-import at Level 1 against `accepted_score`: aa_example's `fit-level1` export with
    `-m probe.NQC.qmat+G4{0.5} -te input.tree --show-lh`, by this build and by the frozen v3.1.4
    binary; the two-partition `-S` export with `-S tp.nex -m probe.NQC.qmat+G4{0.5} -te
    partition.trees --show-lh`, its per-partition 17-decimal lines summed; the `-q` export through
    the oracle's `file_model` at the `-q` fit's nuisances, since `-q` and `-p` print the initial
    log-likelihood to 3 decimals and no file holds more.
  - Content: the `.qmat` holds 20 rows of 20 and a π row, a negative first entry, positive
    off-diagonals and the target key's values bitwise; its Q against the oracle's build from the
    checkpointed coordinates; the residuals of its Q, computed by the oracle; every `.info` field
    present with its value count, and the fields shared with the checkpoint identical to its keys.
    Applied to the exports of the `export`, `linked-export`, `short` and `linked-short` cases and
    of the Level 2 fits of `fits` and `linked-fits`. The `.info` row compares two
    serializations of the same members, so it catches a stale or missing field, not a wrong value;
    values are checked by the Q and residual rows.
  - Diagnostic at the one-alignment, `-S` and `-q` Level 1 exports: the gradient against the
    oracle's central differences; the statistic, coordinate and label recomputed by the oracle's
    `first_order_test` from the C++ gradient; the label against the oracle's own. The no-fit export
    at the LG start (a run of its own, with the `root` case's command) is "unclassified", the
    oracle's label checked first.
    If no export is "first-order stationary", that is reported, and S5 revisits a positive
    control (Peter, 2026-10-26). The expected label takes the failed-probe condition from the
    C++'s own `stop_failed_probes`; the oracle does not count failed probes independently.
  - Restore: an `--undo` rerun of `fit-level1`'s copied checkpoint writes a byte-identical
    `.qmat` and the same `.info` apart from `command`, with `export_lnl`, `stop_statistic` and
    `stop_gradient` allowed to differ within decision 021's lnL and same-rule lines (the restored
    tree is read back from the checkpoint); a build and the previous build (at S4, the S3c
    binary) give identical outputs on `fit-level1`, `linked-fit-s-level1`, the `-q` Level 1 fit and
    a one-alignment Level 1 run with `-z`, the only likelihood computed after `reportRun`, export
    files included (`.qmat` bytes, `.info` apart from `command`); a `-b 2` Level 1
    run on the short data exits 0 with its export.
- Export at more threads (decision 038; the fix of `6b69c125`, which holds the export's −lnL
  recheck to decision 038's line), case `export-threads`, after `linked-export` and reusing its
  fits:
  - aa_example's no-fit export (the `export` case's command) at `-T 2`, `-T 4` and `-T 8`, 20, 100
    and 20 runs, against the same command at `-T 1`; the fitted Level 1 export by `--undo` of its
    copied checkpoint at `-T 4`, 10 runs; twopart's `-S` and `-q` Level 1 exports the same way. Each
    `--undo` reference is a `-T 1` `--undo` of the same copy, so the checkpoint's read-back is common
    to both sides. Asserted per configuration by decision 021's thread-export row; aborts counted.
  - Premises, asserted first, a failure stopping for Peter: each `-T 1` reference exits 0 with its
    export; under `-q` IQ-TREE's thread cap, computed from twopart's distinct columns per charset as
    `SuperAlignment` does, is at least 4, so each of the two partitions runs on all four threads
    (`PhyloSuperTree::setNumThreads`). `-S` has no cap.
  - Five aa_example Level 2 `+G4` fits at `-T 4`: exit 0 with both export files asserted; scores,
    labels, falls, `ASSERT` and "BUG" lines reported.
  - Reported: the largest relative `export_lnl` deviation, the distinct `export_lnl` values among
    same-`-T` runs (the rounding exercised), runs bitwise equal to the reference, CPU-to-wall ratios
    and IQ-TREE's kernel line.
  - 100 runs at `-T 4`: before the fix 2 of 5 aborted (95% interval 0.053 to 0.853), so the unfixed
    build passes all 100 with probability about 0.004.
  - Reported: the citation; the "does not match" line, beside the oracle's max |π̂ − π*|; a
    `+F{π*}` re-import, whose root is π*/Σπ* through `getStateFrequency`; IQ-TREE's 3-decimal `-q`
    re-import; every export's label; export_lnl against the printed final score; the diagnostic's
    time.
- Options, case `options`, after `export-threads`: on aa_example at `NQC+F{π*}+G4`,
  a tree search with `-B 1000`, and `-te` with `-alrt 1000 -abayes`, with `-asr`, and at `-T AUTO
  --threads-max 4`; turtle `-p --model-joint` with `-m LG+G4 --link-alpha -te` (run 8's tree), and
  `-Q --model-joint` with `-m "LG+G4{0.5}" -te -blfix` (run 9's trees). Asserted per run (decision
  021): exit 0, with the report and both export files. Reported: the label, `export_lnl` beside the
  printed score, crash lines, wall time. Tree search is not a validation target, so no value is
  asserted.
- Domain (decision 007): the default Level 1 run's `domain` key equals [log 1e-5, log 1e5]
  bitwise; `--nqc-domain 1e-6,100` sets [log 1e-6, log 100] in the checkpoint.
- Restart (S3b):
  - a `-p` and a `-S` Level 2 run with `-cptime 0 --all-checkpoint`;
  - its checkpoint #1, written after the first linked fit (under `-p` before any branch update,
    under `-S` after round 1's per-partition updates), is copied with the inputs into a new
    directory as `<prefix>.ckp.gz`, and the same command is rerun; that #1 holds `fits` 1 is
    asserted first, since the test relies on it, and a failure there stops for Peter rather than
    picking another checkpoint;
  - asserted: the first linked gradient is at #1's coordinates bitwise; `fits` continues from
    #1's value (the first resumed checkpoint whose coordinates differ from #1's holds #1's count
    plus 1, where a reset counter would hold 1); π* is bitwise unchanged; exit 0.
  - Checkpoint #1 only, because the restarted run re-reads the `-te` tree before restoring.
    No likelihood comparison, because α is refitted before the first linked fit.
  - `--undo` on a finished `-te` run is checked by exit 0 only: IQ-TREE re-saves no model
    after that restore, so its keys cannot show it.
- An incompatible restart, with a different target or domain, is rejected (`--undo`, since a
  changed command line only warns, `main/main.cpp:2476-2494`).
- Single alignment (S3a), from a finished Level 1 run's copied checkpoint and inputs: `--undo`
  with another target and with another domain each refused by NQC's restore; `--undo` with the
  same command exits 0 (reported: its summary against the original's); and S2's gate run
  `~/iqtree3-runs/s2-gate/20261021-35d4a1bf/nqc/fit-level1`, whose checkpoint lacks S3a's keys,
  rerun with `--undo` in S2's domain (`--nqc-domain 1e-5,10`, decision 007's first default),
  since the restore's domain check, from `0e9fb159`, refuses it in the default domain (reported: exit 0, scores unknown, bounds and
  residuals recomputed). The driver's `restart` case needs that directory as `--older-run`.

### 3.6 Layer 6: sanitizers

`test_scripts/fixedeq/sanitizer/sanitize.py` builds and runs it (decision 022), in a new
directory for each build (`~/iqtree3-build-asan` for S0, then `~/iqtree3-build-asan-<name>`; the
names are in commit messages, among them `589658e9`, `5c108536` and `7a3ed7f6`, and for S3a and
S3b in `docs/agent/archive/S3_plan_2026-10-22.md`). S3c built none, since its only C++ change was
a default value and a help string (Peter, 2026-10-25); the `36a43711` gate ran none (Peter).
Expected reports, all upstream: maintainer question 4 in every run; question 10 in every run with
`-b` (since S4, the `short` case's `-b 2`); an `-S` run at `-v` or above is stopped by question 6, so
sanitizer runs of `-S` stay at default verbosity. Build durations, for compute estimates: S2's
about 30 minutes of compute alone, 4.2 hours of wall time beside other checks; S3a's 15 minutes
beside the gate's other checks.
- **Build.** `-DCMAKE_BUILD_TYPE=Mem` (`-g -O1`) with clang 14;
  `-fsanitize=address,undefined -fno-omit-frame-pointer` in both `CMAKE_C_FLAGS` and
  `CMAKE_CXX_FLAGS`, and `-fsanitize=address,undefined` in `CMAKE_EXE_LINKER_FLAGS`; `-j 2`.
  Fallbacks, in order: the same build with `-DUSE_CMAPLE=OFF` if the build or link runs out of
  memory, then UndefinedBehaviorSanitizer alone.
- **Run.** `ASAN_OPTIONS=detect_leaks=0:allow_user_segv_handler=0` and
  `UBSAN_OPTIONS=print_stacktrace=1`.
- **Coverage.** At the end of S2 to S4, the slice's own short NQC runs at `-T 1` (in S2: the seed
  case, the refusals, and Level 1 and `+I+G4` Level 2 fits on a cut-down toy alignment), since
  the build runs about 20 times slower than Release and a full `aa_example` fit would take hours.
  S0 ran, on the unmodified tree, baseline runs 2 and 4, the 16 differential cases and probe
  (a)'s five runs (a single NONREV fit, fixed-matrix evaluation with +G and +I, linked fits under
  `-p` and `-S`, the `--mdef` target route); S2 repeated that list on its binary. S3a and S3b
  repeat it and add their own short cases: S3a the new refusals and the short runs reading keys;
  S3b a cut-down two-partition Level 1 `-S` and Level 2 `-p` run (150 sites per partition; the
  `-S` run at default verbosity, since at `-v` IQ-TREE's closing NNI print overflows on an `-S`
  tree, PLAN.md maintainer question 6). S4 adds the export checks and `short`'s `-b 2` run; the
  builds for the 2026-10-29 fixes ran S4's coverage, the threaded-export fix's adding three no-fit
  exports at `-T 4`.
- **Unit tests.** Until CR's commit 7 retired them (section 3.2), `unittests.py run --variant
  asan-ubsan` built them with the same flags at `-g -O1` and ran them with the same options; since
  the move the chart is in the class's file, so this build compiles it.

### 3.7 Continuous integration

Upstream's workflow gives portability checks only and never runs NQC. The fork workflow runs
layer 1, and a short NQC run from S2; it ran layer 2 from S1 until CR's commit 7. Bitwise
regression comparison stays local.

The fork workflow is `.github/workflows/fixedeq.yaml`:
- **Trigger.** It runs on pushes to `nq-constrained-pi`, and to a side branch while it is open (`CLAUDE.md`,
  Git), guarded by `github.repository == 'petergoodman/iqtree3'`.
- **Oracle tests.** In the environment created by micromamba from `environment.lock.txt`. OpenBLAS
  picks its kernels by CPU, and GitHub's runners vary: from 2026-11-20 the oracle's π* there differed
  from `sim/target.txt` in its last bits, with the image and lock unchanged. On the laptop the
  SandyBridge, Nehalem and Prescott kernels move it by up to 1.1e-16 (16 ulps).
  `test_committed_target_is_the_oracles` therefore checks agreement to a relative 1e-13, which a
  1e-12 change fails, and bitwise identity is checked only in the Puma preflight (section 3.8). The
  tolerance cannot tell kernel noise from a file rewritten at 15 significant digits. Pinning CI to
  the Haswell kernels instead crashed SciPy's `null_space` on GitHub's runner (2026-11-20).
- **NQC run, from S2.** Builds IQ-TREE on Linux and runs the S2 seed case.
- **Upstream.** The file is left out of the upstream pull request.

### 3.8 Simulation

SIM-1's checks, exact fits, scaffold, pipeline and pilot (decisions 039 to 041, 043, 044; lines in
decision 021's SIM-1 rows), then SIM-2's plan (decision 045). π* here is NQ.bird's stationary distribution: the solution
of πQ = 0 for NQ.bird's stored matrix with its diagonal rebuilt from the row sums (the stored frequency
row differs by up to 6.2e-7), committed at 17 digits with provenance under `test_scripts/fixedeq/sim/`.
The drivers live in `test_scripts/fixedeq/sim/`; each writes results.json and report.md with provenance
(script, commit, clean flag, binaries' SHA-256, seeds, versions) into a new directory
`~/iqtree3-runs/sim1/<YYYYmmddTHHMMSSZ>-<commit>-<step>/`, takes its binaries as arguments, and exits 1 on
an asserted failure. Failures are counted, never rerun with a new seed. The pytest tests use constructed
inputs and committed fixtures only, so CI runs them without a binary or downloaded data. AliSim's
behaviour as read at `63c330d9` is anchored in section 5.

**AliSim exact check** (`sim/alisim_check.py`, confirmatory).
- Matrices: M1, NQ.bird at π* written by `differential.write_matrix`, the file the pipeline simulates
  from; M2, the `.NQC.qmat` of an NQC Level 1 fit on `example/aa_example.phy` at π* (baseline run02's
  rooted tree, `+G4{0.5}`, `-blfix`, defaults, gate binary), the format S7's recovery bootstrap uses. File
  names start `sim_`, since a file named like a built-in model loads the built-in.
- Trees: T_joint `(a:0.2,b:0.6);` and T_root `(a:0,b:0.6);`; a zero-length branch copies its parent, so
  T_root's tip a is the root sequence.
- Runs, frozen `~/iqtree3-baseline/iqtree3`, each in a new directory with its own `-pre` and seed:
  `--seqtype AA --length 10000000 -af phy -nt 1 --simulation-thresh 0` for (M1, T_joint),
  (M1 `+G4{0.5}`, T_joint), (M2, T_joint) and (M1, T_root); then the same commands with the gate binary.
- Exact law: J_xy = Σ_k w_k [P(r_k t_a)ᵀ Π P(r_k t_b)]_xy, with π and Q from `likelihood.file_model` of
  the same file, through `site_log_likelihoods` on the 400 tip-pair columns.
- Asserted: 021's three AliSim rows; only the 20 residues appear. Family-wise false failure about 4e-3.
- Reported, computed before any simulation: noncentralities and power at N = 10⁷ for named alternatives
  (start at either tip, tips swapped, reversed process, reversible part, scale ±1% and ±3%, median and
  continuous gamma, shape ±10%). At N = 10⁶ on these lengths every root alternative exceeded 630 against
  a critical value of 492 and a 1% scale error reached 44 (440 at 10⁷); equal lengths missed the reversed
  process (SIM-1 plan, measured while planning).
- Fallback (PLAN.md): a failing configuration is rerun with `+F{π*}` and the same seed, as a diagnosis;
  it should change nothing, since AliSim already roots at and normalizes by π solved from Q. A failure
  stops SIM-1's simulation steps for Peter.

**Exact fits** (`sim/exact.py`, steps `recover` and `screen`). N = 10⁶ nominal weights over all 20^k
columns (21^k with gaps); the matched default box with references from LG at π* (decision 011); the flux
reference with decision 042's declared stop, 50,000 Newton steps, and a cap of 4 h a fit at 3 taxa and
8 h at 4 taxa; pool workers chosen from the peak memory of one gradient measured first (10 for R5 at 4
taxa in the 6.9 GB VM). Trees: 3 taxa `((a:0.2,b:0.3):0.1,c:0.4);`, 4 taxa
`((a:0.2,b:0.3):0.1,(c:0.25,d:0.35):0.15);`.
- Recovery (confirmatory): R1 NQ.bird, 3 taxa; R2 Q.bird at π*; R3 LG at π*, started at NQ.bird (LG at
  π* is NQC's own start); R4 NQ.bird with `+G4{0.5}` in data and fit; R5 NQ.bird at 4 taxa, timed first by
  one Hessian; R6 NQ.bird with every residue masked at random with probability 0.133, gaps as unknown, a
  known answer since the marginal likelihood stays exact. Every other start is LG at π*. Recorded before
  each fit: the truth inside the box (asserted); the Hessian of −lnL in z at the truth (central
  differences of the analytic gradient, step 1e-5) and p_r for every rate (021's row). Asserted:
  converged; `flux.certificate`; residuals; 021's two recovery rows. Reported: |Ĉ − C|, net-flux error,
  times. Generating and fitting share one likelihood, so recovery tests chart, solver and
  identifiability; S2 to S5 tested the likelihood against IQ-TREE.
- Screen (exploratory; every variant tried is logged): NQC at π* from LG at π*, 3 taxa, no rate
  variation. Base truths Q.bird at π* (C = 0) and NQ.bird (C = 0.0577); a truth changes composition by T3
  transport (decision 044). Scenarios, each on both base truths (14 fits):
  - S1 global shift: π_d = π* ⊙ (π_LG/π*)^s normalized, s = 0.25 and 1 (total variation 0.016 and
    0.062; bird to mammal is 0.020);
  - S2 per-gene composition: a mixture over all bird loci weighted by length, each locus at
    π_g' = π* + λ(π_g − π̄), π_g from its counts plus 1 normalized, λ the largest value up to 1 keeping
    every entry at least 1e-4 (recorded);
  - S3 site profiles: a mixture over C20's profiles π_k' = π* + λ(π_k − π̄) with C20's weights, λ half
    the positivity limit;
  - S4a residue-dependent masking: A R G Q S P E K masked with probability 0.2, W C F I Y V L N 0.05,
    the rest 0.1 (a declared disorder-tendency proxy; 13.3% masked);
  - S4b column-context masking: a residue matching no other taxon in its column masked with the
    probability that masks 13.3% overall;
  - S5 gene-tree discordance: the three rooted topologies with weights 0.69, 0.155 and 0.155 (decision
    043's 31%), the same branch lengths, fitted on ((a,b),c).
- Screen outcomes. Reported per fit: status (a fit failing the declared stop or the certificate is "not
  evaluable", counted); Ĉ; ΔC against the base truth and against the generating reference (S1 the
  transported truth; S2 and S3 the mean flux Σ_k w_k f_k, balanced and so a generator at π*; S4 and S5
  the base truth); KL per site from data to fit; the largest net-flux errors; bound activity; masked
  fraction and composition shift (S4). Flag (Peter): |ΔC against the generating reference| ≥ 0.1 ×
  0.0577 = 0.00577, as `exact.FLAG` applies it (S4b NQ.bird's 0.0057999 flags at it, not at the rounded
  0.0058). Follow-ups: each flagged fit restarted from its generating reference; 4-taxon repeats
  of the two flagged scenarios with the largest ΔC on the reversible truth, or of the single largest if
  none flags. Flags recommend SIM-2's scenarios; SIM-2's plan decides. Not done: a reversible refit in
  the oracle (SIM-2 has the GTR20 arm), rate variation in the screen, more shift directions.

**Bird data and scaffold** (`sim/birddata.py`, steps `fetch`, `inventory`, `scaffold`). Raw data are
read-only and outside the repository; derived data come only from this script.
- fetch: nQMaker's Dryad deposit (doi:10.5061/dryad.3tx95x6hx: `05_clades.zip`, `ASTRAL_trees.zip`,
  `README.txt`) into `~/iqtree3-data/raw/nqmaker-dryad/`, each checked against the SHA-256 Dryad
  publishes, made read-only. Dryad refuses scripted downloads (API 401, file stream 403), so Peter
  downloads in a browser and `fetch --register` records the files (done 2026-11-17, all three matching).
- The deposit's bird set: one concatenated alignment (`05_clades/bird/alignment.nex.zip`, 52 taxa,
  4,519,041 columns) with 1,000 training and 6,295 test loci as charsets; its 52 taxa are 48 birds and the
  outgroups HUMAN, ALLIG, ANOCA and CHEMY; ASTRAL trees `ASTRAL_NEW` and `ASTRAL_REV`, differing in topology.
- inventory: every locus's length, taxa and residue counts (7,295 loci, mean 543 columns, 537 for training
  loci, against QMaker's reported 545; 1,174 with all 52 taxa, at least 42 in every locus), written to the
  committed `sim/scaffold/compositions.tsv` for the screen's S2 (SIM-2's planning measured its
  composition axes and rejected them as shift directions).
- scaffold: `ASTRAL_NEW` rooted on HUMAN, since the outgroups make Palaeognathae the wrong root for this
  taxon set (the plan's "rooted on Palaeognathae" assumed birds only; the HUMAN root confirmed by Peter on
  2026-11-17, `ASTRAL_NEW` the agent's default, which he left); branch lengths, per-locus `+G4` shapes and partition rates (from the
  checkpoint) of one `-p` fit of NQ.bird+G4 under `-te` on a seeded random 100 of all loci (frozen binary).
  Written with provenance headers to `test_scripts/fixedeq/sim/scaffold/` and committed; `sim/.gitattributes`
  sets `* text eol=lf` (decision 014), so a cluster checkout has the same bytes.

**Pipeline** (`sim/pipeline.py`, steps `simulate`, `fit`, `metrics`, `pilot`; one replicate per
invocation, with paths, binaries and threads as arguments, so it runs unchanged on a cluster).
- Truths, written at 17 digits: NQ.bird, Q.bird at π*, LG at π*, and the dial f(λ) = S + λA, S and A the
  symmetric and antisymmetric parts of NQ.bird's flux, C(λ) = 0.0577 λ for λ in [0, 1] (positive up to
  λ = 1.444, and inside the box on [0, 1] since each z is monotone in λ).
- simulate: each gene's length n_k, shape and rate ρ_k drawn with replacement from the scaffold table;
  m = Σ ρ_k n_k / Σ n_k; gene k simulated on T·ρ_k, the fit given `-te` T·m and `-q` rates ρ_k/m at 17
  digits, which IQ-TREE's site-weighted renormalization (`normalize_part_rates`) leaves unchanged to
  rounding (asserted; `profiling.set_rates`'s plain mean holds only for equal lengths). One AliSim call
  per gene (`--simulation-thresh 0`, `-nt 1`, its own directory and `-pre`; `--num-alignments` would
  chain the streams). Seeds from `numpy.random.SeedSequence(base, replicate, gene)` in [1, 2³¹ − 1025]
  (AliSim reads a signed 32-bit seed and adds up to twice the CPU count), recorded and checked against
  AliSim's report. Draws and seeds do not depend on the truth, so a replicate's truths share genes and
  seeds, as do the held-out replicates (one per truth, shared by its fits). Leaf names checked; identical sequences counted; concatenation and charsets for unequal
  lengths in the tree's leaf order; the `-q` file with true shapes and rates; a manifest with every
  file's SHA-256. Refused: an existing directory, a stale `.ckp.gz` (it aborts AliSim or overrides
  `--seed`), an unrooted tree and a root stem (AliSim simulates a stem as a branch).
- fit: NQC Level 1 (decisions 024, 043): `-q`, `--model-joint NQC+F{π*}`, `-te` T·m, `-blfix`,
  `-keep-ident` (under `-te` IQ-TREE would otherwise drop sequences identical across the concatenation),
  default domain; options for `-p` Level 2, relaxed settings (`-me 1e-6`, `-nparam 302`: 301 linked
  rounds on `-q`, as S3c's relaxed `-q` fits ran),
  `GTR20+F{π*}` on the tree unrooted (on a rooted `-te` tree IQ-TREE's `GTR20` segfaults, maintainer
  question 17) and a cap on the linked rounds. The ending rule comes from the printed rounds and the
  cap that `-nparam` set.
- metrics: Ĉ; per-rate log error (RMS, maximum, twofold counts, as Tinh et al. 2024 count them);
  net-flux error; held-out lnL of the fitted against the true Q on a held-out replicate of 10 genes
  (`--show-lh` under `-q`, whose 3-decimal total suffices for a difference); ending rule, evaluations,
  wall and CPU time, the export diagnostic's share of evaluations.
- Asserted: 021's reproducibility row (same seed; AliSim under `taskset` on 2 CPUs, confirmed by
  `-vvv`'s seed list, against 12) and its wiring row, once per truth, the oracle side built from the trees
  AliSim used (T·ρ_k at partition rate 1) so that a normalization error cannot cancel.

**Pilot** (`pipeline.py pilot`, exploratory). Gate binary, one fit at a time at `-T 6`, caps of 3 h a fit,
fits at a cap counted. Cut by Peter on 2026-11-17 to finish within a day: one default fit took 2.1 h
(beside the screen's certificate probe; 3.2 times its capped fit's evaluations), 99 linked rounds of which rounds 14 to 99 gained 9 lnL units of 217,500, so every fit but one has its
linked rounds capped at 20 (`--rounds 20`, `-nparam 21`). Main cell: 52 taxa, 30 genes, Q.bird at π* and
NQ.bird, 3 replicates each, capped. Replicate 1 of each truth also at IQ-TREE's default rounds, so that a
capped and a default fit of the same data show what the cap costs (Q.bird's from the first pilot run,
NQ.bird's the `default1` cell). Single NQ.bird replicates, capped: 26 taxa (a clade-preserving prune keeping
a taxon on each side of the root, degree-2 nodes merged), 30 genes; 52 taxa, 100 genes; `GTR20+F{π*}` on
main replicate 1. `-p` Level 2 and the relaxed fit are dropped (S3c measured the relaxed gain). At 300 and
1000 genes IQ-TREE's `-memcheck` estimate. Outputs for SIM-2: cost per fit (evaluations, time, memory)
against taxa × columns; the SDs of Ĉ, per-rate log error and held-out lnL, with replicate counts
n = (SD / target MCSE)² from each SD's upper 80% confidence bound; ending rules and failures; the round
cap's effect; the export diagnostic's share (section 4, "Known and left alone").

**SIM-2's plan** (approved by Peter on 2026-11-19; decisions 039 to 041 and 043 to 045; done 2026-11-29, gate
record in `CHANGELOG.md`, SIM-2 close; the procedure below is the one that ran). The approved
plan, with its planning measurements, their commands and two read-only reviews, is frozen in
`docs/agent/archive/SIM2_plan_2026-11-19.md`. The form is ADEMP (Morris et al. 2019,
doi:10.1002/sim.8086). The estimands, cells, checks and summaries below are confirmatory; anything added
later is exploratory and logged with every variant tried. Each step writes into the run directory it is
given: on Puma, one under Peter's xdisk directory; on the laptop,
`~/iqtree3-runs/sim2/<stamp>-<commit8>-<step>/`. No IQ-TREE source change.

- **Aims.**
  1. Recovery and data needs at 30, 100, 300 and 1000 genes (52 taxa), with high- and low-flux rates
     apart.
  2. Reference distributions of Ĉ under reversible truths (decision 041).
  3. Power at C = 0.00577.
  4. Robustness of Ĉ to wrong targets, site profiles and 26 taxa.
  5. Masking: NQC at π* against frequency replacement and the GTR20 refit at π*.
  6. Procedure: starts, Level 2, and default rounds against 20.
  7. What stopping costs (stage P against stage B), and risk 28's cause.

  Gene-tree discordance is not simulated; decision 045 records the power loss this may hide.
- **Truths at π\*.**
  - R0 = dial:0, the reversible null.
  - D1 = dial:0.1, C 0.00577.
  - NQ = NQ.bird, C 0.0577.
  - QB = Q.bird at π*.

  Seeds are `SeedSequence(base, replicate, gene)` and do not depend on the truth, so replicate k of
  every truth shares gene draws and AliSim seeds, and cells are paired by replicate. `draw` is
  prefix-stable, so sizes are nested: replicate k at 30 genes is the first 30 genes of replicate k at
  100, 300 and 1000.
- **Mechanisms.** AliSim from the frozen binary through `pipeline.simulate_genes` on the bird scaffold;
  genes drawn from `scaffold/loci.tsv`.
  - **B, shifted targets.** R0 is T3-transported, which for a reversible truth is frequency replacement,
    to π_d = normalize(π* ⊙ exp(s v)), with v = log(π_M/π*) and π_M a built-in model's composition
    (`builtin.exchangeabilities`):
    - LG, Q.mammal, Q.insect and WAG at TV 0.06, with s solved;
    - Q.mammal at its own TV, 0.020.

    Fitted at π*. Reference C 0. Held-out data come from the transported truth. These compositions are
    directions only (decision 045); Q.mammal's comes from QMaker's mammal data, not the study's
    OrthoMaM. The four are the most distinct of nine built-in compositions (log-ratio cosines at most
    0.67); per-locus bird composition axes were rejected, since they moved rare residues up to 7-fold.
  - **C, site profiles.** The C20 profiles are recentred, π_k' = π* + λ(π_k − π̄), with λ half the
    positivity limit and C20's weights, and R0 is transported to each.
    - Per gene, the component counts are multinomial(n_g, w), with one AliSim call per component, seeded
      by `SeedSequence(base, replicate, gene, component)`. So C shares gene draws with R0, not AliSim
      draws.
    - The mean-flux generator at π* (C 0) is both C's reference and the matrix held-out data are scored
      against, since `heldout_lnl` scores one Q per partition.
    - Held-out data come from the same mechanism.
  - **D, masking.** A residue is masked to `-` with probability min(1, s · p(r)), where r is the share
    of the other 51 residues in its unmasked column identical to it, and p is CLOAK's binned removal
    curve (`sim/masking/cloak_curve.tsv`).
    - s = 0.5, 1 and 2, with one uniform draw per residue shared, so the masks are nested.
    - Applied to the ladder's 100-gene replicates 1 to 10 of R0 and NQ.
    - The masked fraction and composition shift are recorded.
    - Held-out data are unmasked, from the truth.
  - **E, 26 taxa.** The ladder's 300-gene R0 and NQ data are cut down to the pilot's seeded 26-taxon set
    (`pipeline.pruned_taxa`), with degree-2 nodes merged.
  - **Held-out data.** One replicate per mechanism: 10 genes, replicate 1000. E uses its pruned copy.
- **Cells:**

  | Cell | Truths and methods | Genes | n | Fits |
  |---|---|---|---|---|
  | A ladder | R0, D1, NQ, QB | 30, 100, 300 | 10 | 120 NQC |
  | A ladder | R0, D1, NQ | 1000 | 5 | 15 NQC |
  | B shifted targets | R0 at 5 targets | 300 | 10 | 50 NQC |
  | C site profiles | R0 | 300 | 10 | 10 NQC |
  | D masking | R0 and NQ × 3 strengths: NQC, GTR20+F, GTR20+F{π*}; unmasked: GTR20+F, GTR20+F{π*} | 100 | 10 | 60 NQC, 160 GTR20 |
  | D convergence check (039) | GTR20 relaxed (`-me 1e-6`, 300 rounds): both GTR20 methods, unmasked and s = 1, both truths | 100 | 2 | 16 GTR20 |
  | E 26 taxa | R0, NQ | 300 | 10 | 20 NQC |
  | F starts | R0, NQ: from D's unmasked GTR20+F{π*} fit; from NQ.bird's transposed flux | 100 | 5 | 20 NQC |
  | G Level 2 | R0, NQ | 100 | 5 | 10 NQC |
  | H default rounds | R0, D1, NQ, replicate 1 | 300 | 1 | 3 NQC |

  The MCSE of the null's mean Ĉ, from the pilot's Q.bird SD scaled by √(30/G), point value then upper
  80% bound, against a target of 0.000577. The NQ Ĉ, log-rate RMS and held-out rows are in the
  archive's table:
  - 300 genes: 0.0003 (0.0006). The upper bound misses the target by 3%; the rule n = (SD/target)²
    would give n = 11; n = 10 is kept and the shortfall stated.
  - 1000 genes: 0.0002 (0.0005).
  - 30 and 100 genes serve the trends, since the null's floor (0.047 at 30 genes) dwarfs the smallest
    effect.
- **Methods.** The gate binary `~/iqtree3-binaries/25d78d6e/iqtree3`, the default domain, and seeds
  fixed per task. Fits at more than one thread are not bitwise reproducible (decision 038; maintainer
  question 12).
  - **Stage P, every NQC fit.** Level 1 through `pipeline.fit_args`: `-q parts.nex --model-joint
    NQC+F{π*} -te T·m -blfix -keep-ident -nparam 21`, from LG at π*. This is decision 043's `-p` Level 1
    in decision 024's form: `-q` with the true partition rates fixed.
    - Threads: 1 at 30 and 100 genes, 4 at 300 (2 at 26 taxa), 16 at 1000.
    - Wall caps: 8, 30, 40 and 40 h. A P at its cap is a counted failure.
  - **Stage B, every NQC fit** (decision 039). `optimize.stage_b_climb`;
    `lbfgsb_fit` and `_analytic_lbfgsb` are unchanged.
    - SciPy L-BFGS-B, memory 20, ftol 0, pgtol 1e-6 (S5's analytic line; Peter), from P's checkpointed
      coordinates in the default domain.
    - The analytic linked gradient runs over W gene-parallel workers (`nqc.GeneParallel`, bitwise the
      serial sum): 1, 4, 8 and 32 by size.
    - It stalls when, between the current iterate and the one 100 iterations earlier (Peter), all three
      hold: lnL rises less than 0.1; Ĉ moves less than 1e-4; and no rate among the 152 of 380 with the
      smallest fitted flux at the current iterate (the two lowest quintiles) moves by more than 0.01 in
      log. Low-flux rates lie in flat directions (risk 28), and their last-window movement is recorded.
    - Time caps 2, 4, 6 and 6 h. Under the calibration no climb stalled within its cap (the low-flux
      condition), so Peter's cap rule found no stall time to project, and the scheduler estimates each B
      at its cap. Peter kept the rule and the caps for round 1 (2026-11-20). The caps cut 68 of 308 climbs
      short, each still moving a low-flux rate by more than 0.01 (gate record). SciPy's endings are recorded.
    - No projected Newton finish and no central-difference gradient.
    - Then `flux.certificate`: "certified peak", otherwise "highest found". B is deterministic given P when
      it stalls; an endpoint at its time cap depends on the machine's speed (68 of 308 in SIM-2).
  - **Certified subset, not run.** It would be `flux.fit` from B's endpoint on replicates 1 to 3 of R0
    and NQ at 30 genes, giving the gap from "highest found" to the certified peak. Peter's rule
    (2026-11-19): run it only if the calibration's probe projects each fit within 8 h on Puma and all 6
    within 500 charged core-hours. The probe ended unconverged at its 1 h cap, with no projection, so
    `sim2.CERTIFY` stays false.
  - **H.** P without `-nparam`, 16 threads, then B. The B endpoints from the capped and the default
    starts are compared.
  - **GTR20+F{π*}.** Unrooted tree (maintainer question 17), `-q`, capped at 20 rounds. Convergence is
    checked by the relaxed refits. Both GTR20 methods ran in round 1 from IQ-TREE's default POISSON seed,
    which allows no exchangeability above 10 × Tyr–Val (PLAN.md risk 30): that "default seed" arm is
    kept and reported as failed, and "SIM-2's seeded GTR20 arm" below (decision 046) refits both methods
    and is D's primary reversible arm.
  - **GTR20+F.** Frequencies are counted as IQ-TREE does under `--model-joint`, pooled over partitions:
    the smoke run found every partition holding the linked model's frequencies. The checkpoint names
    that model `GTR20+F`, against `GTR20` for GTR20+F{π*}. The rates come from the checkpoint and are
    scored as fitted (fluxes at the fitted frequencies) and with frequencies replaced
    (`chart.reversible_seed`). Reversible arms have Ĉ 0 and are compared on rates and held-out lnL.
  - **F.** `--init-model` from D's unmasked GTR20+F{π*} fit (decision 025's carry, checkpoint to PAML;
    the default box's clamping is reported) or from NQ.bird's transposed flux
    (`differential.write_matrix`); then B. Whether the three starts' B endpoints coincide is reported.
    F shares a shard with D. If the smoke run finds that `--init-model` does not reach the linked `-q`
    fit, F is reported as not run and Peter decides. Its "gtr20" start came from round 1's default-seed
    fit, held by risk 30's limit; F stands and is not refitted, because all three starts' B endpoints
    coincided on all 10 datasets (lnL within 0.003, Ĉ within 1e-5; `~/iqtree3-runs/sim2/
    20261124-round2-read/extra.txt`).
  - **G.** `pipeline` `--level2`, capped at 20. B runs at G's final tree (at the highest precision IQ-TREE
    stores it) and at its per-partition rates and shapes from the checkpoint, so it is conditional on
    them. The re-score gap is reported. G is outside 021's B-against-P row (section 3.5: no oracle
    score at Level 2).
- **Estimands, at P and at B.**
  - **Per fit:**
    - Ĉ, and ΔC against the cell's reference C.
    - For cells whose truth is at π* (A, D, E, F, G, H): per-rate log error (RMS, RMS by true-flux
      quintile, flux-weighted, counts off twofold and tenfold); risk 28's split (pair-sum flux error by
      quintile, and direction-share error); net-flux error; and the training excess over the truth.
    - For B and C, Ĉ and held-out lnL only.
    - Held-out lnL minus the reference's.
    - Bound activity.
    - At P: the ending rule, rounds, last-round gain, evaluations, time and memory.
    - At B: iterations, the stop reason, gain over P, projected gradient, and the certificate residual
      and label.
  - **Per cell:** mean and SD with MCSEs: SD/√n, and a seeded bootstrap over replicates for the SD.
  - **Reference distributions and power:**
    - Normals fitted to log Ĉ give each null's 95th percentile, with a bootstrap MCSE. Empirical
      extreme quantiles at n = 10 are descriptive only.
    - Power at C = 0.00577 = P(log Ĉ_D1 > q95(log Ĉ_R0)) under the fitted normals, the primary estimate.
      The empirical proportion is descriptive.
    - MCSEs come from bootstrapping replicates jointly across R0 and D1.
  - **How much data the fit needs:**
    - the smallest gene count with power at least 0.8 at B;
    - for each flux quintile, the smallest gene count whose RMS log error at B is at most log 1.25.
  - **Arms:** paired differences against R0 or NQ at the same size. Masking methods are compared on the
    same masked data.
  - **Failures** are counted, never rerun with a new seed (Mendes et al. 2024): a non-zero exit, a P cap,
    an `ASSERT` or abort, "Tree logl gets worse", or a climb that cannot build Q.
    - A B endpoint at its cap or stalled uncertified is "highest found".
    - A phase stopped by its job's deadline is rerun and recorded as interrupted.
    - Every failed calibration variant, smoke run and check is reported.
- **Pass lines (decision 021).** The two SIM-2 rows: the cross-machine identity, and B not below P.
  Reused:
  - Level 1 accepted score against the oracle's re-evaluation, for every P;
  - the certificate row, which labels B;
  - at every job start: the three AliSim rows, the pipeline row (same seed; 2 against 12 CPUs) and the
    wiring row, for R0, D1, NQ and QB.
- **Puma execution.**
  - **`sim/slurm/sim2.sbatch`**, one shard per submission:
    - `--nodes=1 --ntasks=1 --time=48:00:00 --mem-per-cpu=5gb`.
    - Arguments: the shard, the shard count, the run directory, the frozen and gate binaries, and the
      clone. Slurm runs a copy of the script, so the script cannot find the clone from its own path.
    - The core count is set by `sbatch --cpus-per-task`, 94 by default, fewer for leftovers.
    - The account is given on the command line.
    - It sets `OMP_NUM_THREADS`, `OPENBLAS_NUM_THREADS` and `MKL_NUM_THREADS` to 1.
    - It loads conda as `CLAUDE.md`'s Puma bullet gives, before `set -euo pipefail`, and stops if
      the environment is not active.
    - It is submitted from the run directory, never from inside the clone (`CLAUDE.md`, Puma:
      nothing written into the clone).
  - **`sim/sim2.py`:**
    - `design`: tasks, seeds, estimates and the charged-cost projection; deterministic.
    - `checks`: AliSim exact; `pipeline` checks for R0, D1, NQ and QB, with taskset's two CPUs taken
      from `os.sched_getaffinity(0)`; the cross-machine row against `sim/fixtures/sim2_crossmachine.json`.
    - `run`:
      - checks first, stopping on a failure;
      - then phases longest first under `--cores` (IQ-TREE `-T`, AliSim `-nt 1`, B's workers), each
        phase in its own process;
      - EASY backfilling: the first phase in line that does not fit the free cores reserves the
        earliest time enough cores free up, and later phases start only if they end before then or
        use spare cores. Without it the projection starved the 16-core 1000-gene fits;
      - a phase starts only if 1.5 × its estimate fits before `--deadline-hours 46`;
      - one record per phase, so B resumes from a finished P. A phase works in `.partial` and is
        renamed on success; a leftover `.partial` becomes `.interrupted-N` and reruns. A phase that
        raises, or whose process dies, is a counted failure, and its dependents are blocked;
      - estimates are corrected by the median measured-to-estimated ratio per phase kind and size,
        counting fits stopped at their cap, and seeded from earlier rounds' records;
      - IQ-TREE's threads and B's workers are capped at `--cores`, for leftover shards given fewer;
      - a task's metrics need its P (or GTR20 fit) and wait for its B to finish, done or failed, so P's
        estimands survive a failed B;
      - a shard holding cell D stops at the start while CLOAK's curve is missing.
    - Settings fixed at implementation:
      - seed base 20261119, so SIM-2's data are independent of the pilot's (base 20261117, whose SDs
        set n);
      - cell E keeps the pilot's 26-taxon set (seed 20261117);
      - cell C's component counts use key 1000 and its AliSim components keys 1 to 20;
      - cell D's uniform draws use key 99 (`SeedSequence` pads short entropy with zeros, so key 0 would
        repeat a gene's own seed);
      - cell F records whether its start reached the linked fit: the start's `--show-lh` total against
        the first linked fit's start lnL, which IQ-TREE prints only at `-v`, so only the smoke run
        decides it;
      - the log-normal power test is in commit 4's `analyze`.
    - `collect`: one small tarball.
    - `analyze` (commit 4; `sim/sim2_analysis.py`, figures `sim/sim2_figures.py`), on the laptop only, so
      matplotlib-base (3.11.2, added to the environment 2026-11-25 by Peter; the lock only gained lines) is
      imported only there and Puma's environment is not rebuilt:
      - `sim2.py analyze --main RUN [--seeded RUN] [--smoke] [--out DIR] --git git.exe`; RUN is a collect tarball
        (recorded by SHA-256) or a run directory. Confirmatory with both runs, development otherwise. No IQ-TREE:
        every estimand is in the phase records.
      - Output in `~/iqtree3-runs/sim2/<stamp>-<commit8>-analyze/`: report.md (rows), analysis.md (tables),
        cells.tsv (every cell summary), fits.tsv (one row per fit and stage), results.json, `figures/` (six, PDF
        and SVG, the dataviz skill's validated palette).
      - Rows: each run's design.json against the commit's design; job-start rows from each run's results.json,
        or, for a job stopped before writing it, AliSim's results and the cross-machine genes against the fixture,
        the rest inferred from phases started (`cmd_run` starts none after a failed check); dataset copies across
        shards identical; the per-phase rows re-collected (G's B row reported, outside 021's); 039's failures by
        kind and cell; the seeded rows below; the GTR20 rate metrics rebuilt against the recorded ones (021).
      - Choices fixed in commit 4: SD with ddof 1; MCSEs of SDs and q95s from 2,000 bootstrap resamples seeded by
        (20261125, n); a resample with SD 0 takes the limiting value; data needs from cell means; a GTR20 pair at
        IQ-TREE's floor (exchangeability ≤ 1.0001e-4) dropped with both rates, quintiles keeping their all-rates
        membership; GTR20's training excess is IQ-TREE's printed final lnL minus the oracle's truth lnL from the
        NQC B record on the same data; G's training excess is never paired with A's (its own tree).
      - Exploratory, labelled: each aim 4 null's exceedance of R0's q95; measured core-hours by phase kind and
        size; the floor-held split of the default-seed arm.
      - Not recorded, stated with the results: P's last-round gain (stdout is collected only for failed phases;
        Peter, 2026-11-25).
  - **Shards.** Cells D, its GTR20 convergence check and F are alone in shard 5, so that waiting for
    CLOAK's curve delays nothing else. The other cells are balanced over shards 1 to 4 by estimated
    core-hours. A dataset two shards need is simulated in each from the same seeds, and the manifests'
    SHA-256 hashes show the copies agree.
  - **Budget.** Charged = cores × job wall time. After each round the agent projects the total from
    measured times, and stops for Peter only above his ceiling (PLAN.md risk 26).
  - **Round 2.** A 1000-gene P that reaches its 40 h cap leaves its B for round 2.
  - **CLOAK contingency** (not needed: the curve was committed before round 1). If CLOAK's curve is not
    committed when the rest is ready, shards 1 to 4 go first. Shard 5, holding D and F, follows once the
    curve is committed.
- **Peter's runbook.** The account and paths are placeholders; the real values never appear in
  committed files.
  `S` below stands for `python <clone>/test_scripts/fixedeq/sim/sim2.py`, run with the conda block
  loaded (`CLAUDE.md`, Puma). `interactive`'s flags are `-a` (account, which selects the standard
  partition), `-n` (CPUs) and `-t` (hh:mm:ss) (hpcdocs.hpc.arizona.edu, "Interactive jobs", read
  2026-11-20).
  1. **Login node** (`ssh hpc.arizona.edu`, then `shell`): clone or pull the fork into the xdisk
     directory, then `git checkout <commit>`. The tree must be clean, since the drivers refuse an
     unclean one. The binaries are already there (verified 2026-11-18).
  2. **Compute node, once** (`interactive -a <account> -n 4 -t 01:00:00`): `conda create -n
     iqtree3-fixedeq --file test_scripts/fixedeq/environment.lock.txt`. Modules exist only on compute
     nodes.
  3. **Compute node, preflight** (`interactive -a <account> -n 12 -t 00:30:00`): `S checks --frozen
     <frozen> --gate <gate> --out <run dir>/preflight --git git`. It asserts the AliSim, pipeline, wiring
     and cross-machine rows. Go on only if every row passes; otherwise send its `report.md`. Then, from
     outside the clone, whether Puma's OpenBLAS gives the laptop's π* bitwise (section 3.7); False,
     with every row passing, is reported, not a stop:

     ```bash
     python -c "import sys; c='<clone>/test_scripts/fixedeq'; sys.path[:0]=[c, c+'/sim']; import numpy as np, common; from oracle import simulate; print('pi* bitwise as the laptop:', np.array_equal(common.target_values(), simulate.target()))"
     ```
  4. **Login node, a test job** (a scratch directory outside the clone and the run directory):
     `sbatch --account=<account> --partition=standard --cpus-per-task=4 --time=00:40:00
     <clone>/test_scripts/fixedeq/sim/slurm/sim2.sbatch 1 5 <scratch>/test <frozen> <gate> <clone>`.
     - Its `slurm-*.out` should show the checks passing and phases starting before the time limit stops
       it. Two `flatpak … OPENSSL_3.4.0` lines from the shell's start are harmless.
     - This tests the conda block in a batch shell, which the interactive preflight does not, at about
       2.7 charged core-hours.
     - Delete `<scratch>/test` afterwards.
  5. **Login node, from the run directory** (outside the clone, so that Slurm's log files stay out of
     it): for k = 1 to 4, `sbatch --account=<account> --partition=standard
     <clone>/test_scripts/fixedeq/sim/slurm/sim2.sbatch k 5 <run dir> <frozen> <gate> <clone>`. The
     script asks for 94 CPUs; `--cpus-per-task` overrides that for leftovers. Then k = 5 once CLOAK's
     curve is in the checked-out commit; `run` refuses shard 5 without it.
  6. **Login node:** watch with `squeue -u $USER` and each job's `slurm-*.out`.
  7. **After each round:** run `S collect --out <run dir>` (compute node, since conda loads only there),
     download the tarball through the HPC web GUI into Windows Downloads (the agent moves it into
     `~/iqtree3-runs/sim2/`; CLAUDE.md, Puma, "Moving files"), and tell the agent. Resubmit only the
     shards it names, with the core counts it names. Finished phases are skipped.
- **Laptop work before submission,** in this order:
  1. **Calibration.** An engineering measurement, recorded here with its commands, about 3 to 5 h, run
     alone because it times the climb. `stage_b_climb` runs from the pilot's capped 30-gene and
     100-gene NQ.bird endpoints, recording:
     - iterations against gain and Ĉ;
     - when the stall rule fires;
     - the certificate;
     - the gene-parallel speed-up;
     - a `flux.fit` probe at 30 genes.

     It sets B's caps and the scheduler's estimates. If a 100-gene climb has not stalled by 4 h, stop
     for Peter.

     **Done 2026-11-19 to 20; the stop fired.** Command: `explore/stage_b_calibration.py --pilot
     ~/iqtree3-runs/sim1/20261117T165446Z-3719111d-pilot --git git.exe --allow-dirty`; output
     `~/iqtree3-runs/sim2/20261120T042039Z-05413d2b-calibration/` (uncommitted code at `05413d2b`).
     - **Gradient on 100 genes,** laptop: 13.2 s at W = 1, 7.2 s at 2, 4.1 s at 4, 3.6 s at 8. Each W
       gave values equal to W = 1's.
     - **30 genes, W = 1, cap 1.54 h:** time cap at 1,655 iterations (3.35 s each), gain 16.35 over P.
       Over the last 100 iterations lnL rose 0.0002 and Ĉ moved 1.3e-6, but the low-flux rates moved 0.18
       in log; 35 coordinates ended at the lower bound.
     - **100 genes, W = 4, cap 4 h:** time cap at 3,517 iterations (4.1 s each), gain 133.7. Over the last
       100 iterations lnL rose 1.8e-5 and Ĉ moved 8.9e-8; the low-flux movement was 0.0175, against the
       line of 0.01.
     - **Without the low-flux condition,** the lnL and Ĉ conditions alone would have stopped the climbs
       at iteration 322 (30 genes; 0.06 below the endpoint) and 642 (100 genes; 7.0 below it, since lnL
       rose 3.9 and 2.8 over iterations 800 to 1,000).
     - **Certificate** at both endpoints: "highest found" (residuals 2.2e4 and 225).
     - **`flux.fit` probe** from the 30-gene endpoint, 8 workers: unconverged at its 1 h cap, after 12
       Newton steps with μ still 0.1.
     - **Pass lines:** in both climbs P's accepted score matched the oracle's re-score to 1e-12 relative,
       and B was not below P.
  2. **CLOAK measurement** (`sim/cloak.py`, overnight, under the keep-awake helper; it measures a
     setting):
     - BAliBASE 3.0's 218 full-length BB cases are extracted by the script into
       `~/iqtree3-data/derived/balibase/`.
     - Per case: `-align BBc.tfa -stratified`, then `cloak_residue_map.py`.
     - Residues are joined to `.msf` columns by the label's first token and the ungapped position; a
       mismatched case is excluded and counted.
     - Output: removal frequency by r bin with case-bootstrap intervals, the overall fraction, and
       core columns beside it, written to `sim/masking/cloak_curve.tsv` with CLOAK's SHA-256.
     - Estimated 3 to 30 h; largest cases first.

     **Done 2026-11-20.**
     - `cloak.py run` from `36fc6bc8`'s clean tree, 3 jobs of 4 threads, about 6.7 h:
       `~/iqtree3-runs/sim2/20261120T121706Z-36fc6bc8-cloak-run`. All 218 cases aligned and mapped (exit
       0); the four largest took about an hour each.
     - `cloak.py curve` from `be3451c9`'s clean tree. Results:
       - 218 cases used, none excluded; 57,448 residues alone in their column excluded;
       - removed overall 12.7%, in core columns 1.7%;
       - by r: 34.5% at r below 1/51 (95% interval 29.5 to 39.2%), 11.8 to 14.8% up to r 0.2, then
         falling to 0.6 to 1.6% above r 0.8, with small bumps rather than a steady decline.
     - The curve's header carries the commit, the run, and CLOAK's, the mapper's and BAliBASE's SHA-256.
  3. **Smoke run:** every task type at 5 genes and 2 rounds with short climbs, in minutes. It covers
     `--init-model` under linked `-q`, Level 2, GTR20+F with frequency replacement, masking, profiles,
     shifts, pruning, the deadline and resume, and `collect`.

     **Done 2026-11-20** at 3 genes. At 5 genes a GTR20 fit, or NQC's first linked round from LG, took
     over 15 min on two threads, and the 15-minute cap killed every fit. The first two attempts were
     stopped by hand and are kept: `~/iqtree3-runs/sim2/20261120T105750Z-smoke` and `…T111705Z-smoke`.
     The run kept is `~/iqtree3-runs/sim2/20261120T114049Z-smoke`; its script is the "smoke run" block
     in this commit's message.
     - The 0.02 h deadline started only the dataset phases. The run killed after 150 s left 9 phases in
       `.partial`, which the next run renamed `.interrupted-1` and reran.
     - All 53 phases ended done except the two GTR20+F metrics phases, whose checkpoint key (`GTR20+F`)
       the reader missed. Fixed, and rerun on those checkpoints.
     - `--init-model` reaches the linked fit: for the transposed NQ.bird start, `--show-lh` matched the
       first linked fit's start lnL. The GTR20 start had 78 coordinates outside the default domain, which
       the box clamps.
     - G re-scored 5.57 above IQ-TREE's accepted Level 2 score at 3 genes. This is consistent with Level
       2 refitting the nuisances after NQC's last linked fit (unverified); it is reported, outside 021's
       row.
     - `collect` wrote its tarball.
  4. **Cross-machine fixture:** replicate 1 of R0 and of the profile mechanism at 30 genes, with the
     genes' SHA-256 written to `sim/fixtures/sim2_crossmachine.json`.

     **Done 2026-11-20** by `sim2.py checks --frozen ~/iqtree3-baseline/iqtree3 --gate
     ~/iqtree3-binaries/25d78d6e/iqtree3 --write-fixture --git git.exe`, from `700ceafb`'s clean tree
     (`~/iqtree3-runs/sim2/20261120T122920Z-700ceafb-checks`). Every asserted row passed: AliSim exact, and
     the pipeline and wiring rows for R0, D1, NQ and QB. Two earlier attempts:
     - at `36fc6bc8` the write failed, because `sim/fixtures/` did not exist (fixed at `90029321`);
     - at `90029321` the fixture lacked its commit and date, so it was deleted uncommitted (fixed at
       `700ceafb`).

     The laptop's `sim2.py checks` against the fixture is recorded in `CHANGELOG.md`.

  `analyze` was written while Puma ran (commit 4).
- **Cost** (planning estimates). The model is built from S3c's 2.55 ms per 500 columns at 20 taxa (T1),
  scaled by branches. It reproduces the pilot to 12%. Assumed, not measured: Puma 1.3 times slower per
  core than the laptop; thread efficiencies; evaluation counts at 300 and 1000 genes; 520 columns a
  gene; 1,000 to 2,500 climb iterations; gene-parallel efficiency 0.8.

  Stage P per fit on Puma:

  | Genes | Threads | Core-h | Wall |
  |---|---|---|---|
  | 30 | 1 | 2.3 | 2.3 h |
  | 100 | 1 | 10.4 | 10.4 h |
  | 300 | 4 | 54 | 13.6 h (27 h if the evaluations double, as S3c's round counts allow) |
  | 1000 | 16 | 290 | 18 h |

  Charged core-hours:
  - about 19,700 in one round with 1,000-iteration climbs;
  - at least 26,300 with 2,500;
  - at least 31,200 if the estimates are 1.5 times low;
  - at least 39,900 if both, in up to three rounds.

  With every B at its cap, as the calibration found, `sim2.design`'s projection (the scheduler on the
  estimates, 5 shards of 94 cores, 46 h) gives:
  - 19,718 charged plus 7,161 core-hours left for round 2, total 26,879, at the estimates;
  - 21,098 plus 19,296, total 40,394, at 1.5 times them, above the 40,000 ceiling. Peter approved round
    1 as designed, with round 2 decided on the measured times (2026-11-20).

  Measured charges after each round: PLAN.md risk 26.

**SIM-2's seeded GTR20 arm (decision 046; approved 2026-11-24; its jobs done and read by 2026-11-28,
`CHANGELOG.md`'s sixteenth session; the plan, with its independent review, frozen in
`docs/agent/archive/SIM2_gtr20_seeded_plan_2026-11-24.md`).**

- **Why.** Round 1's cell D and Dr GTR20 fits, from IQ-TREE's default POISSON seed, were held by
  GTR20's range limit: no exchangeability above 10 × Tyr–Val (PLAN.md risk 30; evidence
  `UPSTREAM_FINDINGS.md`, Q19 and Risk 30; source anchors in section 5).
- **The arm.** "GTR20 seeded" is a new arm, not a rerun: the rule above against rerunning a failed fit
  with a new seed still holds.
  - Fits: cell D's 160 GTR20 fits (GTR20+F{π*} and GTR20+F; R0 and NQ; 100 genes; replicates 1 to 10;
    unmasked and s = 0.5, 1, 2) and Dr's 16 relaxed refits.
  - Unchanged from round 1: datasets, held-out replicates, data seeds, the frozen and gate binaries,
    `-q`, the unrooted `-te` tree, `-blfix`, `-keep-ident`, the 20-round cap; relaxed `-me 1e-6`, 300
    rounds, 2 threads. Only the exchangeability start changes.
  - Declared before any refit: "GTR20 seeded" is D's primary reversible arm; round 1's "default seed"
    arm stays in round 1's run directory and is reported beside it as failed by risk 30; a seeded fit
    with a rate at the upper bound is flagged and counted, never refitted (reported, not asserted, since
    Peter's change after the laptop calibration; range limitation is judged by decision 021's `analyze` R0
    lnL row).
  - Not run again: NQC fits; cell F (see F above).
- **Seed and window.**
  - `--init-model seed.paml`, an existing option. For GTR20, `ModelProtein::init` calls `readParameters`
    and then `rescaleRates`; `+F{π*}`, or counting and pooling for `+F`, then replaces the file's
    frequencies, and `readParameters` leaves the frequency type alone. Under `--model-joint` each
    partition builds its own `ModelFactory`, so every partition's GTR20 reads the file (read in source
    by the review).
  - The seed is a PAML lower triangle with every exchangeability written as 10 and Tyr–Val as p, then
    π*. Its largest entry is already 10, so `rescaleRates` scales by exactly 1 and Tyr–Val is fixed at
    exactly p; the free rates start at 10, as POISSON does today. Window: [1e-4/p, 100/p] × Tyr–Val.
  - p = 0.05, window [0.002, 2000] × Tyr–Val, chosen by Peter on 2026-11-24 against the calibration
    rule's 0.02, a departure recorded with both fits (laptop runs below). The rule's headroom test could
    not separate them: both fits ended with one rate (I–V) at 100. 0.05 met its lnL test (+1.34), stopped
    by its gain test in 17 rounds and took 1.01 × the default fit's time; 0.02 ran to the 20-round cap at
    1.43 ×, which would put round 1's longest fit at 39.4 h against the 40 h cap.
    - The planning case for 0.02, kept for the record: round 1's largest rate off the bound had medians
      of 343 to 560 × the true Tyr–Val by masking strength, at most 622, R0's truth needs 498; a floor at
      0.005 × Tyr–Val would hold at most 0.3 more rates a fit than IQ-TREE's
      (`~/iqtree3-runs/sim2/20261124-round2-read/floors.txt`). The calibration showed the ceiling is
      reached by drift, not by the data: at 30 genes the likelihood barely constrains Tyr–Val's level
      (scaling it alone 0.01 to 10 × moved lnL by at most 0.63), and the free rates rise until I–V is at
      100 in either fit.
  - Caveat: IQ-TREE's BFGS is not scale-free (`dfpmin` and `lnsrch` test against max(|x|, 1)), so rounds,
    convergence and time depend on p; the calibration measured it at 30 genes, and Dr's relaxed refits
    check convergence at 100.
  - Not chosen: `--init-exchange LG` (at most 427 ×, below 498; `--init-exchange` takes a model name,
    built-in or from `-mdef`, so a custom start would also need a NEXUS file); seeding at the truth (an
    unfair start); editing IQ-TREE's bounds (no change to existing inference); p = 0.1 (1,000 ×, under
    2 × headroom at s = 2); p = 0.02 (above).
- **Code: SIM-2 commit 3d** (section 4).
  - New driver `sim/sim2_gtr20.py`, its own `SCRIPT` and runs root `~/iqtree3-runs/sim2-gtr20`, with
    `design`, `run`, `phase` and `collect`.
    - `design(smoke)` takes `sim2.design(smoke)`'s D and Dr GTR20 tasks unchanged except: ids suffixed
      `-seeded`; a field `gtr20_start = {"p": P}` (not "seed", which names the random seeds); a fit wall
      cap of 40 h (the longest default-seed GTR20 fit, over rounds 1 and 2, took 27.5 h against 30; the
      cap is a resource limit, not the 20-round setting); estimates from the default-seed fits' medians
      (GTR20+F{π*} 13.26 h, GTR20+F 16.01 h, relaxed 13.67 and 15.13 h at 2 threads;
      `~/iqtree3-runs/sim2/20261124-round2-read/window_checks.txt`) times the calibration's
      seeded-to-default wall ratio (`P` and `RATIO`, constants in the driver). The smoke design keeps the main
      smoke's phases.
    - `design.json` carries `study`, p, the ratio and the seed text's SHA-256.
    - Three shards, one wave each: shard 1 R0's 80 D fits (about 84 cores), shard 2 NQ's 80 D fits
      (about 84), shard 3 the 16 Dr refits (about 34). `sim2.assign` is not used: it reserves the last
      shard for cells D and F.
    - It refuses a frozen or gate binary whose SHA-256 differs from round 1's (`9a72950b…`,
      `25d78d6e…`), so the seed is the only change.
    - `design` projects charged core-hours by `sim2.project` at 1 and 1.5 times the estimates and checks the
      cumulative total against 40,000: the five shards' 19,614 plus this arm. It also checks that every fit
      starts in the first wave under `sim2.startable`'s rule (1.5 × the corrected estimate within the 46 h
      deadline), by one `startable` call with every core free once the data are made (`first_wave`); a
      calibration ratio that rules this out (above about 1.9, where GTR20+F's 16.0 h × 1.5 passes 46) stops
      the work for Peter. Reported: the charge if every fit took round 1's longest (27.5 h) times the ratio,
      and if every job ran to the cap; and that longest fit times the ratio against the 40 h cap, which the
      agent also treats as a stop for Peter, since a capped fit counts as failed.
    - `collect` names its tarball `collect-gtr20-<stamp>.tar.gz`.
  - `sim/sim2.py`, behaviour-preserving changes only, guarded by a test that the main design's
    `design_body` SHA-256 equals round 1's `design.json` (`f1556f0d…`):
    - `cmd_run` and `cmd_phase` take the design function and the driver's path as parameters, defaulting
      to the main study, so that a `phase` subprocess calls the right driver (without them a phase
      raises before its `try` and is counted as failed); `cmd_collect` takes the tarball's prefix;
    - `do_phase` passes `gtr20_start` through `fit_into`'s existing `init_model` on its own path, never
      through `start_matrix` or `init_check`, and after a seeded fit that left a checkpoint (one stopped at
      its cap included) adds rows from it
      (`gtr20_state`, in `seeded_rows`): the fixed rate's 10-digit text equals p's (asserted); the free rates
      above 99, IQ-TREE's own 0.99 × `MAX_RATE` in `isUnstableParameters`, flagged and counted (reported);
      the count at the floor, ≤ 1.0001e-4 (reported); and, from the fit's stdout, reported and never
      asserted (printed output): the lines beginning "Reading model parameters from file" (the path is
      printed as given) against the gene count, and IQ-TREE's boundary warning ("Estimated model
      parameters are at boundary"). A failed fixed-rate row, or a checkpoint that cannot be read, fails that
      row in the shard's report, while the phase stays done so its metrics run; never refitted;
    - `COLLECT` gains `seed.paml`.
  - `sim/pipeline.py`: `gtr20_seed(p, target_text)` through `gtr20_paml` (so `paml_rows`); `rate_bounds(state)`.
  - `sim/slurm/sim2_gtr20.sbatch`: `sim2.sbatch`'s copy, job name `sim2-gtr20`, arguments
    `SHARD RUNDIR FROZEN GATE CLONE`, running `sim2_gtr20.py run`.
  - Tests, no binary (`tests/test_sim2.py`, new `tests/test_sim2_gtr20.py`): the main design's hash; the
    arm's design (176 tasks, 160 D and 16 Dr, GTR20 only, round 1's datasets, unique `-seeded` ids, the
    three shards, every fit started in the first wave by `first_wave`, which fails above a ratio of about
    1.9); `gtr20_seed` (Tyr–Val the last PAML entry and equal to p, the largest entry 10); `rate_bounds` on
    a constructed state; `do_phase` with a stand-in `fit_into`: `init_model` set only for seeded fits, a
    rate at 99.5 flagged and a wrong fixed rate failing its row, with the phase done; the binary check
    refusing a wrong hash; the rule for p.
  - `explore/gtr20_window.py`, in the same commit so that both laptop runs start from a clean tree: `fits`
    (the demonstration and calibration below) and `smoke` (the smoke run against round 1's).
  - The same commit adds the driver, sbatch and window script to `CLAUDE.md`'s Puma SIM-2 commands.
- **Laptop runs before Puma,** from the committed clean tree.
  - Smoke run: `sim2_gtr20.py run --smoke --skip-checks …` at 3 genes and 2 rounds, from the main smoke
    design's GTR20 tasks, end to end, with round 1's smoke curve
    (`~/iqtree3-runs/sim2/20261120T114049Z-smoke-curve.tsv`, a flat placeholder) so that its masked data are
    round 1's; it passes with every phase done. `gtr20_window.py smoke` shows the fixed rate at p, the
    seed read once per gene, GTR20+F{π*}'s frequencies equal to π* and GTR20+F's equal to round 1's smoke run
    (`~/iqtree3-runs/sim2/20261120T114049Z-smoke`) on the same data.
  - Demonstration and calibration, `gtr20_window.py fits` (exploratory, with provenance; under the
    keep-awake helper; measured 3.0 h for the default and p = 0.05 fits, 4.3 h for p = 0.02). Data: R0, 30 genes,
    replicate 1, which the committed cross-machine fixture shows the laptop simulates byte-identically
    to Puma. Four GTR20+F{π*} fits at 1 thread, run at the same time so that they share one load (12 h cap
    each): default seed on the frozen unmodified binary; default
    seed on the gate binary; seeded at p = 0.02 and at p = 0.05 on the gate binary. Recorded for each:
    training lnL against the truth's (the oracle's `wiring_objective` at R0); the fixed rate, the
    largest rate and headroom (100 / largest), the floor count; rounds, ending rule and wall time.
  - Rule for p, set before the run: 0.02, unless the 0.05 fit's training lnL is higher by more than 1
    and its headroom is at least 4; then 0.05. The seeded-to-default wall ratio scales the estimates.
  - `P` and `RATIO` are then set in the driver, and `sim2_gtr20.py design` records the projection before
    submission: run on the tree being committed for the records, then repeated from the clean commit, whose
    `design.json` and projection must be identical. If p becomes 0.05 the smoke run is not repeated: the 0.05
    calibration fit shows the seed reaching the fit at p.
  - Done 2026-11-24 at `182a0dd7` (measurements in `CHANGELOG.md` and the commit message that follows it):
    - smoke run (`~/iqtree3-runs/sim2-gtr20/20261124T190342Z-182a0dd7-smoke`): every phase done, the seed
      read once per gene, Tyr–Val at "0.02", data and frequencies as round 1's; its five fits had 3 to 5
      rates at 100, the then-asserted bound row failing in each (3 genes; diagnosis in
      `~/iqtree3-runs/sim2-gtr20/20261124-smoke-diagnosis/`);
    - calibration (`…/20261124T192220Z-182a0dd7-window`): frozen and gate default fits identical, 32.09
      below the truth; seeded fits 98.76 (p = 0.02) and 100.10 (0.05) above it, each with I–V at 100;
      the rule gave 0.02; Peter loosened the bound row to reported and chose p = 0.05 (above), ratio
      1.0141. The other project's jobs shared the laptop for about 40 min of the fits' first 1.8 h, all
      four fits alike, so the ratio may be a few percent nearer 1 than unloaded.
- **Pass lines:** decision 021's five "SIM-2 seeded GTR20" rows, set by Peter 2026-11-24 (the rate above
  99 reported since his change that day). How each acts:
  - the laptop rows (the demonstration and the smoke run): a failure stops the work for Peter before
    any Puma job. The default fits' limit is reported; if it does not bind at 30 genes, that is
    reported and the 100-gene evidence stands;
  - the Puma row (the fixed rate; the rate above 99 is flagged and counted): handled as in `do_phase`
    above, and the jobs go on,
    since stopping running jobs would waste their other fits; the agent reports any failed row when it
    reads the tarball, and the analysis of D waits for Peter (the approved plan's "a failure stops the
    work for Peter", applied at the read, not mid-job); none failed (`CHANGELOG.md`, 2026-11-28);
  - the `analyze` rows: a failed identity or frequency row stops the analysis of D for Peter; the R0
    lnL row is reported, a shortfall read against the same data's relaxed refit.
- **Peter's runbook** (placeholders as above):
  1. After the agent's push of 3d and its laptop record (with Peter's approval), on the login node: in
     the clone `git pull`, staying on `nq-constrained-pi` at its head, 3d's second commit ("SIM-2 commit 3d,
     step 2", which sets P = 0.05; the first, `182a0dd7`, still has 0.02); the tree must be clean.
  2. A test job, 40 min at 4 cores, from a scratch directory outside the clone:
     `sbatch --account=<account> --partition=standard --cpus-per-task=4 --time=00:40:00
     <clone>/test_scripts/fixedeq/sim/slurm/sim2_gtr20.sbatch 3 <scratch>/test <frozen> <gate> <clone>`;
     its `slurm-*.out` should show the checks passing and fits starting, and `<scratch>/test/design.json`
     should hold `"p": 0.05` and `"ratio": 1.0141`. Delete `<scratch>/test` after.
  3. From a new run directory outside the clone (for example `…/sim2-gtr20-run`), for K = 1, 2, 3:
     `sbatch --account=<account> --partition=standard --cpus-per-task=<84, 84, 34>
     <clone>/test_scripts/fixedeq/sim/slurm/sim2_gtr20.sbatch K <run dir> <frozen> <gate> <clone>`.
  4. After the jobs end, on a compute node with the conda block: `python
     <clone>/test_scripts/fixedeq/sim/sim2_gtr20.py collect --out <run dir>`; download
     `collect-gtr20-*.tar.gz` through the HPC web GUI (the agent moves it into `~/iqtree3-runs/sim2-gtr20/`);
     tell the agent.
- **Cost:** `sim2_gtr20.py design` at p = 0.05 and ratio 1.0141, its numbers in PLAN.md risk 26; every fit
  starts in its shard's first wave, and round 1's longest fit times the ratio is 27.9 h, inside the 40 h cap.
- **`analyze`** (commit 4; "SIM-2's plan" above) takes both runs: D's reversible comparison uses the seeded
  arm, with the default-seed arm beside it as failed; rate metrics with and without floor-held pairs, for
  both arms; the pass lines above. A failed identity, frequency or fixed-rate row, or a seeded checkpoint that
  could not be read, withholds all of cell D's summaries and figure for Peter; a gtr20f fit whose round 1
  metrics are missing fails the frequency row (identity cannot be shown); a seeded fit at its cap has no
  metrics and is counted "not checkable".

### 3.9 CR equivalence

CR's consolidation (section 4, CR) is shown to keep outputs by comparison with the gate binary `25d78d6e`,
not by re-validation (decision 047): if the consolidated binary reproduces its outputs bitwise at `-T 1` on
every command the validated suite runs, plus the entry points no test had run, the consolidated code keeps
the evidence of S1 to S5, SIM-1 and SIM-2. That is equivalence on a probe set, not a proof, so the probe set
is the whole suite. Pass lines are decision 021's CR rows; the approved plan, with the facts it rests on, is
`docs/agent/archive/CR_plan_2026-11-30.md`.

- **Control build (toolchain).** A fresh build of C++ already tested is checked against the tested binary by
  `equivalence.py control --reference TESTED --candidate FRESH --out OUT --git git.exe`: `.text` disassembled
  (`objdump -d --no-show-raw-insn`), with addresses, rip-relative displacements, branch targets and comments
  masked, must be the same instruction for instruction. Sizes, SHA-256, `__DATE__` strings, source paths under
  the repository and the sections whose sizes differ are reported, not asserted: a fresh build's equal
  `__DATE__` strings are merged by the linker, and a build from another directory embeds other paths
  (`ASSERT`'s `__FILE__`), and either moves every later data address. Then the suite pair runs on the control
  binary against R, and any compared difference stops the work for Peter. On `nqc-consolidate` the control is
  the first commit's build, from a fresh configure in `~/iqtree3-build-nqc-consolidate`, timed, against
  `25d78d6e`. For the code-only branch it is the `git archive` build against the side branch's last frozen
  binary while `master` is still `63c330d9`; once upstream has moved, its C++ is not the tested code and only
  the suite pair applies.
- **Suite pair.** From one clean commit, `nqcchecks.py` with every case runs twice at once into two new
  directories: the reference R with `--binary ~/iqtree3-binaries/25d78d6e/iqtree3`, the candidate C with the
  consolidated binary frozen under `~/iqtree3-binaries/<sha8>/`, both with the same `--alisim` (the frozen
  v3.1.4 binary), `--calibration`, `--older-run` and `--previous-binary 25d78d6e`, so both make the same runs
  under the same names. Each suite's own asserted checks must pass; both times are recorded (342 runs took
  5687 s at the `36a43711` gate).
- **Comparison,** `test_scripts/fixedeq/nqc/equivalence.py compare --reference R --candidate C --out OUT
  --git git.exe`, with `--message --h1 made|dropped` once C holds section 4's message commit, writing
  `results.json` and `report.md` with provenance (script, commit, both binaries' SHA-256, both suites' commits
  and run times, date) and exiting 1 on any asserted difference, which stops the work for diagnosis:
  - premises, a failure stopping for Peter: the same run names, arguments and thread counts; every run's
    binary named in its suite's provenance (`binary`, `previous_binary`, `alisim`); the same toy and twopart
    data (the provenance's `twopart`, `toy` and `short` SHA-256); both suites from a clean tree, from one
    commit or from commits whose diff touches nothing under `test_scripts/fixedeq/`; and each suite's
    asserted checks all passed;
  - every `-T 1` run, after each side's output root is replaced by a placeholder: exit code; layer 4's items
    (every `.iqtree` section except the header, "ALISIM COMMAND" and "TIME STAMP", REFERENCES included; the
    tree file); the class's checkpoint keys in the final and every numbered checkpoint; `.NQC.qmat` bytes;
    `.NQC.info` fields apart from `command`, and its first line; and the stdout lines matching
    `^(WARNING: |ERROR: )?NQC`, `^ERROR`, `^1\. Initial log-likelihood:`, `^Initial log-likelihood:`,
    `^Optimal log-likelihood:`, `^BEST SCORE FOUND`, `^Init pinv, alpha:`, `^Optimal pinv,alpha:`,
    `^Partitions ordered by computation costs:` or `^  charset `, in order (each side's line count reported),
    with the ` (took T wall-clock sec)` that ends the start log-likelihood line masked, since its time differs
    on every run (Peter, 2026-12-01); in every report, the weights and confidence flags of ModelFinder's
    "List of best-fit models per partition" masked, since IQ-TREE never sets them (PLAN.md maintainer
    question 20), the rest of the table compared and the masked rows counted (Peter, 2026-12-02);
  - determinism control: runs made by a binary that is the same on both sides (the frozen v3.1.4 binary, and
    `25d78d6e` as previous binary) are compared by the same rules; a difference marks the command
    non-deterministic and stops for Peter;
  - threaded runs (`threads`, `export-threads`, the `options` run at `-T AUTO`) are not compared bitwise:
    each suite's decision 038 rows hold them against its own `-T 1`; their count and largest relative
    `export_lnl` difference are reported;
  - expected differences, with `--message` only and in compared runs only (a control's runs come from one
    binary, so they are compared unchanged), those of section 4's message commit and no others: an R
    stdout line equal to the old text of M1, M2 or M3 (each written in full there, `ERROR: ` included) must be
    C's new text exactly; M4 on every `.info`; W1's two lines, as a pair, removed from C before comparing
    wherever they begin, also after a print without a newline (IQ-TREE's tree print at `-v`; Peter,
    2026-12-02), their count per run reported; H1 by a diff of `-h` from both binaries, the build date on its
    banner line masked (`printCopyright` prints `__DATE__`, as the control build allows), which must differ
    in H1's lines and nowhere else with `--h1 made`, and not at all with `--h1 dropped`. Without `--message`
    (session B's development comparisons) every difference counts, `-h` included. None is added after a run
    without Peter.
  - `probes.Run.record()` records the path of the binary that made each run, mapped to its SHA-256 through
    the provenance. pytest (`tests/test_equivalence.py`) covers each rule: a differing item, a missing or
    extra run, each expected difference, the placeholder, the per-partition mask, the determinism control,
    threaded runs excluded, and the control build's masking and its detection of a changed instruction.
- **Case `entry-points`** (`nqcchecks.py`, runs named `entry-*`), on `nqc/twopart.py`'s data unless named, run
  first on `25d78d6e`:
  - `-S` with a folder (the two partitions as PHYLIP files in `parts/`; `linked-fit-s-level1`'s command
    with `-s tp.phy -S tp.nex` replaced by `-S parts`): seed −lnL and first gradient (`-vv`) against
    `linked-fit-s-level1`'s within decision 021's lnL and same-rule lines; exit 0 with both export files and
    `linked_partitions: 2`; reported: bitwise equality, final coordinates and `accepted_score` beside the
    concatenated run's. `-p` with the folder, at the seed (one round), against the `linked-seed` case's `-p`
    `+G4` run, the same way, exports included;
  - the published joint step: the frozen v3.1.4 binary runs `-S parts -m MFP -mset LG`; premise asserted:
    `<p>.best_model.nex`'s charsets name the two files; then `-S <p>.best_model.nex -te <p>.treefile
    --model-joint NQC+F{π*} --init-model LG`: exit 0 with both export files and `linked_partitions: 2`;
    reported: the rate models applied, the scores;
  - `-p` with `--link-model` (charsets each `NQC+F{π*}+G4{0.5}`) at the seed, against `-p --model-joint`'s
    seed within the same lines;
  - `--init-model WAG` (reversible, rebuilt at π*) and `--init-model NQ.PFAM` (non-reversible, its jump
    chain transferred) on aa_example at the seed (`-nparam 2 --show-lh -v`,
    baseline run 2's rooted tree, `+G4{0.5}`): seed Q against the oracle's (the κ-scaled Q line) and first
    lnL against the oracle (1e-8 × |lnL|). `--init-model` finds a built-in model by its exact name in the
    models block, where `-m` ignores case, for NONREV as for NQC, so `NQ.pfam` stops with "File not found";
    one run with that spelling is reported (Peter, 2026-12-01);
  - `--init-model NQ.PFAM` on the `root` case's unrooted and rooted trees, and the `gradient` case's
    non-reversible `.qmat` start on the unrooted one, at `-v`: an unrooted tree rooted at the midpoint, a
    rooted one keeping its root, as the `root` case asserts;
  - refusals no case ran, each by its reason: unlinked `-Q` ("unlinked partitions"); `-m MFP --model-joint
    NQC+F{π*}` ("ModelFinder"); targets with 19 entries, a non-decimal token, `nan`, `inf`, a hexadecimal
    number and a zero ("invalid target"); `--nqc-domain` with one number, with LO ≥ HI and with LO ≤ 0
    (non-zero exit asserted; IQ-TREE's parse error reported);
  - `NQC+FC10pi1` at the seed, reported (exit code, error line): whether a built-in frequency vector
    resolves, which decides the help fix H1.
- **Other checks.** `regress.py run` and `compare` against the three baselines; pytest; `unittests.py run`
  in both variants at the last commit before the chart moves; a comment-only commit checked by stripping
  comments with the preprocessor's comment-removal mode (`cpp -fpreprocessed -dD -P`, or clang's equivalent)
  from the old and new version of each touched file and comparing them ignoring whitespace, the stripping
  first shown to flag a known one-token change; one sanitizer build
  (`~/iqtree3-build-asan-nqc-consolidate`) and run with the `743b6eab` gate's coverage (`--regression-runs
  run02,run04 --probes a --nqc-cases root,seed,target,refusals,short,linked-short`) and that gate's separate
  `-S` joint-rate refusal run on turtle (baseline run 9's trees; `auditfollowup_gate.sh`, step 6, in
  `~/iqtree3-runs/audit-followup/20261030-gate-743b6eab/`), expecting
  maintainer questions 4 and 10 only; a fresh read-only agent's review of `git diff
  nq-constrained-pi...nqc-consolidate` (moves exact, IQ-TREE's comment style, nothing outside the change
  list).
- **Development comparisons** after each code commit up to the last before the move, not recorded: an
  incremental build in the control build's directory, frozen, and the subset
  `root,seed,gradient,refusals,fits,export,linked-seed,linked-fits,linked-export,entry-points` by C, against
  R's subset run once at the branch's first commit. The move's commit changes `test_scripts/fixedeq/`, so
  from it on R and C run from one commit (the recorded pair).
- **Cannot show:** behaviour with other compilers and targets (with GCC's default FMA contraction on a CPU
  with FMA, inlining across the old file boundary could move last bits); paths no case reaches (`-b N` with
  partitions, MPI, a failed build mid-fit); threaded runs beyond decision 038's lines; the unit tests'
  contrived chart inputs after the move.

## 4. Per-slice lists

The working rules for every slice come first, then each slice's list. A closed slice keeps one
line pointing to its gate record. S0 also keeps its runtime checks, which define the probes that
decisions and records cite, and SIM-2 its known limits, with which its results are stated.

Working rules for every slice:
- **Implementation, one new session per slice,** started in plan mode with the prompt in
  PLAN.md's next step.
  - Where a slice's list below is complete (as S3's were), the session's own plan is short (its
    commits and gate steps), and Peter can accept it and switch to auto.
  - Commits within a slice, as in S2: oracle additions with their tests; C++; driver cases; the
    close.
  - Each slice ends with its close commit and CHANGELOG entry, which is the hand-off to the next
    session. A slice that runs long stops after any commit, and the next session resumes from
    the CHANGELOG entry. The gate's long runs leave their outputs on disk and can be checked in
    a later session.
  - Before any run expected to last more than a few minutes (each gate's sanitizer step, S3c's
    profiling), the agent gives the compute estimate, starts the keep-awake helper (CLAUDE.md)
    and monitors the run.
  - Read-only subagents help twice: a code review before the gate (S2's plan review found the
    rooting defect), and the records-against-gate check at the close.
  - Not used: parallel agents or worktrees, because CLAUDE.md allows one working copy and the
    WSL build and run directories are shared; a multi-agent workflow, because each slice
    depends on the previous gate.
- **Checks that read output text,** as in S2.
  - Print behaviour, meaning whether and how often something is printed (the record once per
    fit, the summary, the fall line), is read and reported, not asserted. That follows Peter's
    rule against asserting on printed output.
  - Asserted values come from the class's checkpoint keys, except these, the first set in S2:
    - the printed values decision 021 names, because no file holds them: the seed Q (`-v`) and
      the first gradient with its −lnL and steps (`-vv`);
    - `--show-lh`'s 17-digit first lnL;
    - a refusal, asserted as a non-zero exit with an error line matched only as NQC writes it
      (`^ERROR: NQC[ :]`) and naming its reason: every refusal in the driver's
      `REFUSAL_REASONS`, `--root-test` included; the linked refusals ("linked partitions must
      share one model", "ModelFinder", "heterotachy"); the `--runs` refusals ("--runs", checked
      by `runs_refused`); and a restart refusal, which also needs the restore's own error ("the
      checkpoint was written with a different"), the only sign that the restore refused it;
    - the free-parameter count, read from the report;
    - CR's equivalence (section 3.9), which asserts listed stdout lines identical between two binaries
      on the same command: a test of sameness between binaries, not of a print against an expected
      content or count;
    - the `+I+G` restore check: the restored model, re-scored after the restore, scores as the
      best start, from the start scores IQ-TREE prints at 10 decimals, within decision 021's
      restore row (S2's `restore_check`; Peter kept it asserted on 2026-10-22, as the only test
      of the restore in an ordinary fit). Under `-S` each partition takes the multi-start in
      every round, so the linked run is checked block by block (Peter, 2026-10-23). It is
      informative only where the best start is not the last, which the driver reports: in
      `short`'s `+I+G4` run and most `-S` blocks, not on aa_example's.

S0 (done 2026-10-05, no IQ-TREE source; G0 manifest, `CHANGELOG.md` 2026-10-05):

- Runtime checks: (a) whether `NONREV+F<name>` with an `--mdef` file defining
  `frequency <name> = ...;` (syntax verified, `model/modelmixture.cpp:724`) reaches the model
  under `-m` and `--model-joint`; (b) whether a number such as `1e+00` inside `+F{...}` breaks
  parsing; (c) whether `-S -te <trees> -blfix` with fixed rate parameters freezes every
  nuisance; (d) which output carries 10 or more significant digits of the log-likelihood; (e)
  whether `-S` with the turtle NEXUS partition file behaves as `-p` does apart from tree linkage;
  (f) whether the root moves in a Level 1 and a Level 2 fit under `-te`, run once from an unrooted
  tree and once from a rooted one, comparing the root edge and the two branch lengths beside the
  root in the input and output trees (decision 016); (g) how precisely a fitted `GTR20+F{π*}`
  matrix on `example/aa_example.phy` carries into a new run through each route that needs no
  source change (the `.iqtree` block at 6 decimal places, and the 10-digit checkpoint values written as a
  `-m FILE`), with the tree and rate parameters fixed, recording the log-likelihood difference.

S1 (done 2026-10-19, gate at `6c8d3af4`; `CHANGELOG.md` 2026-10-19): the pure module, its unit
tests and fixtures, and the fork workflow (sections 2.1, 3.2, 3.7).

S2 (done 2026-10-22, gate at `35d4a1bf`; gate record in `CHANGELOG.md`, S2 entry): the NQC class
with its checkpoint, its hooks in shared files and the domain option; the oracle's NQC objective
and toy problem; the check driver `test_scripts/fixedeq/nqc/nqcchecks.py`; the sanitizer step and
the CI job. Its known shortfalls are S3-1.

S3, approved 2026-10-22 as three slices, each with its own gate. The approved plan, with the
reasons for three slices and the survey and review findings behind it, is frozen in
`docs/agent/archive/S3_plan_2026-10-22.md`; read it only where these lists are unclear.

S3a (done 2026-10-22, gate at `4749f222`; gate record in `CHANGELOG.md`, S3a entry): S3-1, the
S2 build's shortfalls (report once, default visibility, checkpoint record, ModelFinder and other
refusals, unlinked partitions, final score), closed for one alignment; the oracle's FreeRate
categories; the driver's `+R4`, nesting, skewed, restart and risk22 cases (sections 2.2, 3.5,
3.6). S3-1's linked half was closed in S3b.

S3b (done 2026-10-23, gate at `054914de`, the cases its fixes changed rerun at `fb5bf76d`; gate
record in `CHANGELOG.md`, S3b entry): linked training through `LinkedModelHooks` and two calls in
`PartitionModel`, with the refusal of `--model-joint` and `--link-model` lifted and each linked
fit checked and reported once; the oracle's linked objective, `nqc/twopart.py`, and the driver's
linked, thread, permuted, restart, risk 22 and warm-start cases (sections 1.2, 2.2, 3.1, 3.5,
3.6).

Known and left alone:
- `-b 1` reports, and so exports, the single bootstrap replicate's model; `-b N` exports the
  original's at the re-read tree's rounded branch lengths, and is untested with `-p`, `-q` or
  `-S`;
- the report lines that cannot re-run an NQC fit (PLAN.md maintainer question 8);
- the export diagnostic's evaluations (section 2.2), with no switch to skip them unless S7
  needs one (SIM-2's 308 NQC fits each paid them; in SIM-1's pilot 722 evaluations,
  0.8 to 2.8% of a fit's);
- decision 009's label reads "first-order stationary" far from flux stationarity, at aa_example's
  N_r (1.35 below the peak) and the z climb's Z_e (0.30 below; `explore/risk27_probe.py`), as a
  z-gradient test certifies no peak;
- `--link-alpha`, and `-Q` with `--model-joint` (which takes `-S`'s `PartitionModel` path), are
  tested by exit code and export files only (the `options` case);
- after a tree search IQ-TREE checkpoints no final model (anchors in section 5), so `--undo`
  restores pre-final state, for every model; NQC's restart tests use `-te`. So after a tree search
  NQC's checkpoint holds an earlier fit than its export records (fit 6 against fit 12 on
  aa_example, 2026-10-30; PLAN.md maintainer question 5), and the export is checked against the
  checkpoint only under `-te`;
- a one-alignment `-te` run that stops after its model fit and before the end-of-run dump resumes
  with the fitted model on the input tree's branch lengths, reports it and exits 0, for every model
  (PLAN.md maintainer question 15; anchors in section 5). Linked runs also dump after each linked
  fit, at most once a minute, so whether they resume this way depends on timing; untested;
- PLAN.md risk 23, reported by the S3 review and not verified, outside S3's paths;
- at `-v` and above, a Release `-S` run ends by printing meaningless NNI counts (PLAN.md
  maintainer question 6);
- no test alignment holds B, Z or J, so those codes, with `+I`, are
  never compared with IQ-TREE; no test data set has identical sequences (none of the 36a43711
  gate's 350 logs notes one), whose removal by IQ-TREE the oracle, scoring the full tree, does
  not model;
- the oracle accepts zero rates the C++ rejects (unreachable inside the domain), and its fixtures
  check its own build (their residuals against π\* are the independent check);
- the linked checkpoint struct and partition A's come from one object, so the "every struct" rows
  compare only A with B; the `--undo` export rows do not assert that the restore happened; the
  `hmm` row duplicates `tree-mixture`; the `--alisim` binary's hash is not recorded; CI downloads
  micromamba unpinned;
- `*H4`, `*G4` and `*R4` are refused with the mixture message; by reading, not run, `--no-outfiles`
  still writes `.NQC.*` and runs the diagnostic; `--root-find` is not refused, though decision 016
  excludes it;
- verdicts built into a variable before `check()` (`ok`, `finished`, `same`, `ref_ok`) are outside
  `test_nqcchecks_audit.py`'s AST test; every operand is a bool today;
- the CR reuse review's side findings (its section 3), not acted on:
  - `ModelMarkov::computeTrans` with derivatives has no non-reversible branch, unlike the three-argument
    version, so for a non-reversible model it would read complex eigen storage as real. Pairwise ML distances
    reach it only through site-specific rates, which no option creates (`-mh` and `+M` are commented out), or
    through `ModelSet` at vector size 1 (`-lk x86`, by reading). Checked 2026-12-07 on the unmodified binary
    (`~/iqtree3-runs/computetrans/20261208T052431Z-b18324ed-nonrev-pmsf`): in an LG `-fs` run's distances, AVX
    kernel, gdb counted 274,276 calls of `ModelSet`'s version and none of this one; `-lk x86` with `-fs` stopped
    at a null pointer before the distances; NONREV with `-fs` overruns a heap buffer before them (PLAN.md
    question 26); NQC refuses `-fs` and `-ft`. No run reached it;
  - IQ-TREE's boundary warning (`isUnstableParameters`, a rate above 0.99 × `MAX_RATE`) could print for NQC
    when some π*_i < 1/198, since a unit-mean-rate generator has q_ij ≤ 1/(2π*_i), and would mean nothing in
    NQC's coordinates; it only prints (its other calls are commented out), and whether NQC's `rates[]` reach
    it was not traced;
  - NQC's `restoreCheckpoint` parses its scores and coordinates with `convert_double` and
    `convert_double_vec`, which throw a `string`; what catches it was not traced, so a malformed key may end
    without an `outError` message;
  - the MrBayes block names "gtr" for NONREV and NQC: IQ-TREE's fallback for any protein model MrBayes
    lacks, stated in a note in the file.

Monitoring, reported for every S3a and S3b fit and not asserted:
- whether a linked round reaches IQ-TREE's `ASSERT` on a fall of more than 0.1 (formerly risk 7;
  decision 009), and IQ-TREE's "BUG: Tree logl gets worse after model optimization!" abort
  (`tree/iqtree.cpp:2346-2351`), a second hard stop for single-model, `-p` and `-q` runs;
- the number of "INFO: Switch to scaling-squaring" lines under `-v` (formerly risk 12): the
  non-reversible transition matrix leaves the eigen path when P's row sums deviate by more than
  1e-4, and the decomposition flags a singular eigenvector matrix, both shared with NONREV
  (anchors in section 5). S2: none in the 183 fits of its three `aa_example` runs;
- falls below the start, and the optimizer's score against the re-scored one.

S3c (done 2026-10-26; first part 2026-10-24 to 2026-10-25, profiling gate at `0b0048af`; gate
record in `CHANGELOG.md`, S3c entry, and the entries of 2026-10-24 and 2026-10-25): the stopping
study and risk 22's converged evidence (`explore/convergence.py`, the oracle's `lbfgsb_fit`); the
default domain [1e-5, 1e5] (decision 007); profiling against NONREV by `profile/profiling.py`, with
gdb-timed windows of 1000 evaluations and counted full fits, under the scaled design Peter
approved on 2026-10-25 (its departures and checks are in `0b0048af`'s commit message and this
section at that commit). S-3 stays recorded as failed (case B).

Evidence for PLAN.md risk 22 (S3a's and S3b's single fits and warm starts, S3c's first part's
converged peaks; `CHANGELOG.md`): settled by decision 007's revision on 2026-10-25. The
`nqcchecks.py` cases `risk22`, `risk22-turtle` and `warm-starts` still report the default against
`1e-8,1e7`.

S4 (done 2026-10-27, gate at `a0ebf5cf`; gate record and release audit in `CHANGELOG.md`, S4
entry): the export, its first-order diagnostic and label, the `-mstore` refusal, the nQMaker
citation and the help line, with the oracle's export functions and the driver's `export` and
`linked-export` cases (sections 2.1, 2.2, 3.5); ten choices by Peter, recorded in decisions 008 to
010 and 021 and in sections 1.2, 2.2 and 3.5; printed output reported, not asserted.

S5 (done 2026-11-09, gate at `13799127`; gate record in `CHANGELOG.md`, S5 close entry; the approved
plan with its survey and review frozen in `docs/agent/archive/S5_plan_2026-11-07.md`): the
balanced-flux reference with its active-set finish, the analytic gradients, `lbfgsb_fit`'s analytic
pass with its projected Newton finish, and `reference/reference.py` (sections 1.1, 3.1, 3.3; decision
042); exploratory `explore/v3_diagnosis.py`, `z_climb_diagnosis.py` and `z_face_check.py`.
aa_example's A6 failed, labelled "W stopped short", counted (PLAN.md risk 27). Known shortfalls: no
unit test reaches the flux finish's tie, zero-step join, re-centring and entry-point branches, the
z finish's near-bound move, stall and kept-entry branches, or the z finish's wiring in
`_analytic_lbfgsb` (the gate runs both finishes end to end); by the read-only review, the z finish
may declare a stall after its held set changes (its decrement test is not reset then) or spend
steps on coordinates within rounding of a bound, either ending it above `pgtol`, and its `steps`
counts iterations begun. By SIM-1's review of `sim/exact.py` (2026-11-16): `flux.fit`'s cap messages
print the module's `MAX_SECONDS` and `MAX_ITER`, not the caps passed in (the record's `seconds` and the
driver's provenance hold the real ones).

SIM-1 and SIM-2 run in decision 040's order, with gates in PLAN.md; the simulation scope's reasons
and literature are frozen in `docs/agent/archive/SIM_plan_2026-11-07.md`. In both, π* denotes the
simulated composition, NQ.bird's stationary distribution (decision 040), never the real target.

SIM-1 (done 2026-11-18; gate record in `CHANGELOG.md`, SIM-1 close; the approved plan, with its planning
measurements and review, frozen in `docs/agent/archive/SIM1_plan_2026-11-16.md`): the oracle's simulation
additions, `sim/alisim_check.py`, `sim/exact.py`, `sim/birddata.py` with the committed scaffold,
`sim/pipeline.py` and exploratory scripts in `explore/` (sections 3.1, 3.8); no IQ-TREE source change.
SIM-2's plan, listed in SIM-1's close, moved to its own session (Peter). Known shortfalls: no unit
test reaches `exact.screen_data`'s S1 and S4a branches or `simulate.context_mask`'s "alone" rule on its
own; the mixture-weights test cannot catch a wrong root composition; `screen_fit` and the held-out
`parts.nex` are exercised only by runs.

SIM-2 (done 2026-11-29 on Puma; gate record in `CHANGELOG.md`, SIM-2 close; decisions 039 to 041 and 043 to
046; design, runbooks and cost in section 3.8; the approved plans, with their planning measurements and reviews,
frozen in `docs/agent/archive/SIM2_plan_2026-11-19.md` and `SIM2_gtr20_seeded_plan_2026-11-24.md`; the
independent audit in `SIM2_audit_2026-11-28.md`): the oracle's additions, `pipeline.py`'s additions,
`sim/sim2.py`, `sim/cloak.py` with CLOAK's curve, the cross-machine fixture, `sim/sim2_gtr20.py`, the two sbatch
scripts, `sim/sim2_analysis.py` and `sim/sim2_figures.py` (`analyze`), and exploratory
`explore/stage_b_calibration.py`, `gtr20_window.py` and `sim2_audit.py`, with their tests (sections 1.1, 3.1,
3.8); no IQ-TREE source change, so no rebuild, regression or sanitizer run. Not met as listed: S6's and S7's
lists, which wait for the collaborative planning in PLAN.md's next step (Peter). Known shortfalls: no unit test
reaches `cmd_run`'s loop, a dead phase process, `do_phase`'s failure classification or `cmd_collect`'s filter,
nor `fit_rows`, the summaries' tables or the figures on records other than the development runs';
`nqc_state`, `stage_b` and the GTR20 and Level 2 checkpoint readers are tested only by the calibration and smoke
runs; the figures are checked by eye; P's last-round gain is not recorded.

SIM-2 3d, the seeded GTR20 arm. Known shortfalls, to state with the results: the seeded arm's start differs from
IQ-TREE's default and its fits run on a different scale of free rates (section 3.8's caveat); a rate at the raised
floor is held there, as at IQ-TREE's floor in round 1; the fixed Tyr–Val is weakly identified, so the free rates
can drift to the ceiling (at 30 genes, I–V at 100 in every seeded fit, at under 1 lnL's cost); p = 0.05 departs
from the rule set before the calibration; no unit test runs IQ-TREE, so the seed's reach into every partition is
shown by the smoke run's printed lines and checkpoint.

Known limits, stated with the results:
- stage B is "highest found" unless certified;
- G's B is conditional on IQ-TREE's final Level 2 nuisances;
- the GTR20 fits' convergence is checked on a relaxed subset only;
- round 1's GTR20 arms were held by IQ-TREE's range limit (PLAN.md risk 30); the seeded arm replaces
  them as D's reversible arm, and cell F's "gtr20" start was such a held fit;
- discordance is not simulated;
- at 300 genes n = 10 misses the null-Ĉ MCSE target by 3% at the SD's upper bound;
- fits at more than one thread are not bitwise reproducible;
- `--init-model` under linked `-q` is first exercised by the smoke run;
- CLOAK removes residues where alternative alignments disagree, and simulated alignments have no
  indels, so the masking rule carries over only CLOAK's dependence on column rarity.

Further limits from SIM-2's independent audit (2026-11-28; exploratory; findings, sources and the raw work in
`docs/agent/archive/SIM2_audit_2026-11-28.md`; numbers from `explore/sim2_audit.py`, run
`~/iqtree3-runs/sim2/20261130T013540Z-3f48bcab-sim2-audit/`):
- **Masking strength.** s = 0.5, 1 and 2 masked 1.35%, 2.71% and 5.41% of R0's residues, not CLOAK's 12.7%.
  - Simulated columns are mostly conserved: 77.5% of residues have r ≥ 0.9, against 6.6% in BAliBASE. At
    s = 1, 47% of the masked residues come from that bin.
  - Composition moved by total variation at most 0.0024; R0's unmasked data sit 0.0064 from π*.
- **Held-out uncertainty.** Held-out differences are conditional on one 10-gene held-out set per mechanism.
  - A random set adds an SD of about 9.0 to NQC B minus seeded GTR20+F{π*} on NQ, and 2.0 on R0.
  - The stated MCSEs are 1.7 and 0.9.
- **Thresholds and power.** A plug-in q95 from n replicates has a false-alarm rate of 7.6% at n = 10 and
  10.4% at n = 5.
  - With a predictive threshold, power at B at 300 genes is 0.334, against the plug-in method's 0.445.
  - At 1000 genes the result is complete separation in n = 5 (smallest D1 Ĉ 0.00971, largest R0 0.00809),
    not a power of 1.000 ± 0.0002.
- **analyze's own rows.**
  - Its exploratory exceedance row for E compares 26-taxon fits with the 52-taxon q95, so it shows a floor
    shift, not a false-circulation rate.
  - Its data-needs answers ignore MCSE: quintile 3 at 100 genes and B is 0.2302 ± 0.0081 for R0, against a
    line of 0.2231.
- **The "B not below P" row.** Decision 021's row cannot fail, since `stage_b_climb` returns its lowest iterate,
  the start included. That the oracle scores IQ-TREE's likelihood is shown by the accepted-score row.
- **Time-capped climbs.** 68 of 308 B endpoints stopped at the time cap: all 40 at 30 genes, and in D 3, 5 and
  12 of 20 at s = 0.5, 1 and 2. Their low-flux rates are not converged values.
- **Low-flux rates.** At 30 and 100 genes, coordinates held at the domain floor carry 65% and 68% of the lowest
  flux quintile's squared log error, so unweighted and low-quintile rate errors there measure the floor.
  - P's start is off by RMS 1.33 in log rate, so P's lower error at 30 genes reflects early stopping.
- **Masking and Ĉ.** Masking raised R0's Ĉ at B and 100 genes by 0.0017 at s = 1, with 3 of 10 fits above the
  unmasked q95 (8 of 10 at s = 2). D1's signal at that size is 0.0009.
- **Not simulated.**
  - SIM-2 inferred no gene trees and barely moved composition between the training data and the target.
  - It had no unconstrained (NONREV) arm, and its frequency-replacement arm is reversible, where replacement is
    exact.
  - The seeded GTR20 arm was added after round 1's arm failed (decision 046), so it is post hoc.

CR, the code consolidation and reuse review (a side excursion, not a slice: no row in PLAN.md's slice
table and no gate). It answers the maintainers' two comments (PLAN.md risk 29). Its reasons and evidence are
frozen in `docs/agent/archive/`: the brief (`CR_brief_2026-11-20.md`), the reuse review with its appendix
(`CR_reuse_review_2026-11-21.md`) and the approved plan with the facts it rests on (`CR_plan_2026-11-30.md`).
The code work was done on the side branch `nqc-consolidate` (decisions 001, 047; procedure in `CLAUDE.md`, Git),
merged back on 2026-12-07, and changes nothing SIM-2 used. Steps:
1. **Reuse review,** done 2026-11-21.
2. **Peter's choices,** done 2026-11-29 (decisions 005, 012, 047; the message and help fixes, 2026-11-21) and
   2026-11-30: NQC's C++ comments in IQ-TREE's style (PLAN.md constraint 10; 047); the retirement keeps the
   fixtures (012); the whole suite compared (section 3.9); NONREV's overfitting warnings added; the code-only
   branch made and built without a checkout (`CLAUDE.md`, Git).
3. **The CR plan,** done 2026-11-30; its test procedure is section 3.9.
4. **The consolidation,** done 2026-12-03 in three sessions, each started in plan mode with PLAN.md's next step.
   - Change list, tier A (outputs bitwise at `-T 1`; review items in brackets; why each stays bitwise:
     the archived plan's section 1 table):
     - A1 `readSeed` calls `setReversible(false)` for every seed, replacing the hand-copied rooting of a
       non-reversible seed (1.2.1); A2 `isName` through `iEquals` (1.2.4); A3 the constructor's `freq_type`
       assignment and decomposition become `ModelMarkov::init(FREQ_USER_DEFINED)`, qualified since
       `ModelProtein::init` hides it (1.2.5); A4 the `models` member replaced by a `readSeed` parameter (1.2.9);
     - A5 one per-row exit-rate helper (finite, positive) for `inverse` and `transferSeed`, rows checked in
       today's order; `diagnostics`' unchecked division left alone, since it must never fail (1.2.3);
       A6 `freeDestinations` deleted, and the header comment that names it keeps only the order's
       description (1.2.3);
     - A7 `linkedmodelhooks.h` deleted: NQC's `startLinkedFit(PartitionModel&)` builds the linked list with one
       helper, shared with `reportRun`, returning `ModelSubst*` so that the "not NQC" refusal still fires
       (same name filter, same `part_order`), at today's place (after `setBounds`, before
       `minimizeMultiDimen`), and keeps it for `endLinkedFit(double)`; the three calls lose `virtual`; NQC's
       header forward-declares `PartitionModel`; `PartitionModel` casts with `dynamic_cast<ModelNonrevFixedEq*>`
       and includes NQC's header; the build list loses the hooks header (1.2.2; decision 005);
     - A8 every comment in NQC's files rewritten to IQ-TREE's style (PLAN.md constraint 10), with no reference
       to the fork's records, the review's section 1.6 corrections made in the rewrite; the fork's comment
       lines in shared files changed only where they cite records or exceed IQ-TREE's density;
     - A9 the move, CR's last code change: the chart's declarations into `modelnonrevfixedeq.h` ahead of the
       class and its definitions into `modelnonrevfixedeq.cpp`, in `namespace fixedeq`; `fixedeqchart.{h,cpp}`
       deleted from the tree and the build list; one 17-digit formatter, the classic-locale one (1.2.7);
       `FIRST_ORDER_GTOL` replaced by `TOL_RATE`, also 1e-4, at the label call and its two prints (1.2.6).
   - Left out: 1.2.8 (`symbols_protein` is 21 letters, so `state_order` would gain an `X`); 1.2's two items
     not recommended; the section 1.3 copies and tier B (047, listed below); the review's section 3 side
     findings, now in "Known and left alone" above, item 1 checked on 2026-12-07.
   - The labelled message commit, its expected differences fixed before any run (section 3.9). The error
     lines are written in full, with the `ERROR: ` that IQ-TREE prefixes; each text is on one line:
     - M1, old:
       `ERROR: NQC is not supported with unlinked partitions (-p, -q or -S without --model-joint or --link-model)`
     - M1, new:
       `ERROR: NQC is not supported with unlinked partitions (-p, -q, -Q or -S without --model-joint or --link-model)`
     - M2, old: `ERROR: NQC cannot be tested by ModelFinder; give it with -m`
     - M2, new:
       `ERROR: NQC cannot be tested by ModelFinder; give it with -m, or with --model-joint and a fixed -m such as LG+G4 rather than MFP, MF or TEST`
     - M3, old: `ERROR: NQC cannot simulate alignments; simulate from its fitted matrix instead`
     - M3, new: `ERROR: NQC cannot simulate alignments; simulate from its fitted matrix instead, with -m <prefix>.NQC.qmat`
     - M4, `.NQC.info`'s first line, old: `# NQC export record of <qmat> (decisions 009 and 010)`; new:
       `# NQC export record of <qmat>`
     - H1, made: the help line `distribution fixed to the target; <name> from --mdef)` becomes two lines at
       the help's indent, `distribution fixed to the target; <name> from --mdef` and
       `or built in, such as C10pi1)`, since `entry-points`' `NQC+FC10pi1` run exits 0 on `25d78d6e` and
       resolves the built-in vector (session A); the comparison takes `--h1 made`;
     - W1, new, NONREV's two overfitting warnings worded for NQC, through `outWarning` under NONREV's condition
       (`!link_model`), once the target has parsed:
       `NQC model will estimate 360 substitution rates that might be overfitting!` and
       `Please only use NQC with very large data and always test for model fit!`
     Each refusal keeps the reason `REFUSAL_REASONS` matches, so no test changes.
   - **Session A,** done 2026-12-01 on `nq-constrained-pi` (`147531aa`, `1aaeff83`; CHANGELOG): the tools of
     section 3.9, and `entry-points` passing on `25d78d6e`.
   - **Session B,** done 2026-12-02 on `nqc-consolidate` (`098e1a5b` to `8773e98d`; CHANGELOG): A1 to A7, each
     compared with `25d78d6e` at the development subset with every compared run identical; its two findings
     settled by Peter (`97fb08a1`; CHANGELOG).
   - **Session C,** done 2026-12-03 on `nqc-consolidate` (`c346578d` to `5e720ec3`; CHANGELOG, the equivalence
     record): A8, the message commit, A9 with the C++ unit tests retired (`unittest/fixtures/`, its
     `.gitattributes` and `make_fixtures.py` kept), the review's nits, and an `equivalence.py` fix; the recorded
     chain from `5e720ec3` found binary `4a9b596e` equal to `25d78d6e` in every compared run.
   - A bitwise difference stops the work for diagnosis: rebuild the commits in order with the subset until the
     first differing commit is found; fix forward (no rebase, 001), the cause recorded.
5. **The merge,** done 2026-12-07 by `CLAUDE.md`'s procedure (Git; CHANGELOG, the merge back's record), Peter
   choosing not to wait for S6 and S7: `05c6efd0` merges `nq-constrained-pi` into the branch; from it, binary
   `f94ca7f6` matched `4a9b596e` by the control build and `25d78d6e` by section 3.9's suite pair, with
   regression, pytest and the sanitizer as in session C; the branch's last commit removed it from
   `fixedeq.yaml`'s trigger, and `nq-constrained-pi` fast-forwarded to it, retiring the C++ unit tests there
   (decision 012).
6. **One sanitizer run** (section 3.9) before code reaches the maintainers, done in session C's chain:
   maintainer questions 4 and 10 only.
7. **The code-only branch** `nqc-review`, done 2026-12-05 in session D (CHANGELOG), by `CLAUDE.md`'s procedure
   (Git; decision 047): `cc6f500a` on `master` `6100a5f0`, its message naming `872c7992` for tests and records;
   built from an LF `git archive` as `1fecac49` and equal to R by its suite pair; no control build, since `master`
   had moved past `63c330d9`. Pushed to the fork with `master` and `nqc-consolidate`.

Changes that would alter numbers or the user interface (tier B) are kept as options for the final stage
before the upstream merge, when little validation work remains (decision 047). Those known (the reuse review's
section 1.4, and session C's review for the last):
- the reversible seed built by IQ-TREE's `computeRateMatrix`, which multiplies by the mean rate's reciprocal
  where `reversibleSeed` divides by the mean rate: the seed's last bits change, and with them the start, every
  fit, the `.qmat` and the checkpoint (about 23 lines);
- NQC's checkpoint keys written through `Checkpoint::putVector` and `getVector`, whose separator is ", " where
  NQC's is ",";
- the `+H` refusal through `posRateHeterotachy`, which changes which edge-case strings are refused;
- the export label "at the optimizer's tolerance" tested at the fits' own gtol, max(`gradient_epsilon`,
  `TOL_RATE`), rather than at `TOL_RATE`: they differ only when `gradient_epsilon` exceeds 1e-4, and the label's
  test is then the stricter, so it can call "unclassified" a fit the optimizer accepted.

Not tier B: the chart's stationary solve through `computeStateFreqFromQMatrix` sets up the same system and the
same column-pivoted QR (by reading), but that function's `ASSERT`, compiled into Release builds (its text is in
`f94ca7f6`), would abort where NQC rejects a proposal, so it stays one of the copies decisions 009 and 015 keep
(the review's section 1.3, item 3). The option names are settled (decisions 002 and 007).

S6: its list waits for the collaborative planning in PLAN.md's next step, which gives the reason (Peter,
at SIM-2's close); cell F and decision 046 bear on its start and incumbent items. The workflow probe of
2026-12-04 (PLAN.md current state; maintainer questions 21 to 23) found that the later rounds' driver needs no
NQC code, and needs upper-case matrix file names and, under `-p`, `--nonrev-model`.

D05's guide candidates (checked 2026-12-05; maintainer question 24, evidence in `UPSTREAM_FINDINGS.md`):
`-mset LG,WAG,JTT -mfreq "F{π*}"`, π* slash-separated, or `-mdef` with an upper-case `frequency` name and
`-mfreq F<NAME>`, chooses at π* with no other frequency variant; the chosen model then reverts to the matrix's
own frequencies for the tree search, the final fit and `best_model.nex`, with nothing printed. What the joint
fit inherits depends on the partition file: the documented recipe's `best_model.nex` passes the guide topology
and its rate values in braces, held fixed; rate models without values on a fixed tree (decision 043's setting,
as SIM-2's Level 2 wrote them) pass only the rate-model choice, made at π*. The choice for the planning
(Peter's), each option checked by log-likelihood since the reports print "State frequencies: (model)" either way:
- accept guide fits at the matrix's own frequencies, π* entering only the choice: a revision of D05's "one
  composition convention across every stage", which needs a measure of how far it moves the joint matrix;
- the driver restores π*: insert `+F{π*}` after each matrix name in `best_model.nex` and rerun the guide tree
  search, one more run per alignment or round (tested on the refit, not the search);
- the driver passes rate models without values and a fixed tree, so nothing from the guide fits reaches the
  joint fit (S7 under decision 043; not for `-S` gene trees, which D05's guides also select);
- an upstream fix, after which none of this is needed.

The user documentation block, run end to end on turtle (2026-12-05, `-T AUTO`, gate and CR binaries,
`~/iqtree3-runs/s6probe/20261206T035436Z-71e75961-nqcblock`; draft, π* given literally or through `--mdef`):
```
iqtree3 --seed 1 -T AUTO -s alignment.nex -p train.nex --model-joint LG+F -n 0 --prefix plant_target
grep "Mean state frequencies" plant_target.log
iqtree3 --seed 1 -T AUTO -s alignment.nex -p train.nex -m MFP -mset LG,WAG,JTT -cmax 4 --prefix train_plant
iqtree3 --seed 1 -T AUTO -s alignment.nex -p train_plant.best_model.nex -te train_plant.treefile \
        --model-joint "NQC+F{p1,...,p20}" --prefix plant_NQC
cp plant_NQC.NQC.qmat NQC.plant
```
Every step exited 0. Step 0's 8-decimal vector matched decision 023's target within 4.6e-9 and NQC normalized
its sum (0.99999999) once, reporting both; `frequency TARGET = ...;` with `--model-joint NQC+FTARGET --mdef
target.nex` equalled the literal route bitwise at `-T 1`; `-m NQC.plant+G4` read the file back (only the name
"NQC" itself, in any case, means the model). The binaries agreed through step 1 and, both on 3 threads, differed in step 2's
matrix near the ninth digit at equal lnL (decision 038's thread-order rounding). Unquoted, the shell
brace-expands `NQC+F{a,b,...}`.

S7, in part: decision 048's primary analysis, Wheeler et al. 2026's best-model pipeline with this study's
matrices; the rest of its list waits for the planning in PLAN.md's next step. Their deposit's scripts
(github.com/phylowheeler/CLOAK at `d846718c`, read 2026-12-17) give the reference commands quoted below. Steps:
1. **Data.** The deposit's `Data/orthomam.tar.gz` (6,769 raw OrthoMaM v12 alignments in `train/` and `test/`) and
   `Data/vertlife_mammal.nwk`, fetched and checked by `s7/orthomam.py` (`fetch`, `inventory`; done 2026-12-17,
   findings in PLAN.md's current state).
2. **Realignment** of all 6,769 loci with the current Muscle5 release, `-align` at its defaults (theirs: v5.1).
   Every character but the 20 amino acids is removed first (Peter, 2026-12-17): their `realign_msa.py` removes
   X, ?, *, . and gaps, but not `!`. `s7/realign.py run` aligns one shard (cost-balanced by Σ_{i<j} L_i L_j,
   heaviest first) on a job's cores, checks that each output holds the input's residues in its rows, and
   resumes; `collect` checks all 6,769; Puma runs it through `s7/slurm/realign.sbatch`. Layout: three shards of
   94 cores, one thread a locus, eight for the 39 loci of cost at least 2e11 (the defaults), from laptop timings
   on 2026-12-17 (`~/iqtree3-runs/s7-bench/`, `realign.py run --loci`; v5.3): test_108 (cost 5.5e8) 47 s and
   test_351 (3.5e9) 379 s on one thread, so seconds ≈ 7.45e-9 cost^1.12; test_351 on four threads 137 s, 502 CPU
   s, and byte-identical output; test_3723 (2.3e10) on four 882 s, 644 MB, faster than that fit predicts.
   `realign.py plan --shards 3 --cores 94 --speedup 3.9` (eight threads' speedup extrapolated by Amdahl's law
   from four) projects 17.6 h a job at Puma 1.3 times slower than the laptop (assumed, as SIM-2) and 28 to 33 h
   with cost^1.2 at 1.6 times; test_1631 alone needs about 67 laptop-equivalent hours on one thread. Puma's
   preflight then ran test_108 in 36.0 s on one core, 0.76 of the laptop's time; reprojected with that factor
   (`plan-puma-central`, `plan-puma-pessimistic` in `~/iqtree3-runs/s7-bench/`): 10.3 h a job, or 16.5 h and
   19.4 h for the longest locus with cost^1.2 and the factor raised by a quarter for a full node. Muscle5
   v5.1 on test_351 (two threads, 719 CPU s) differs from v5.3: sum-of-pairs 0.998, total column 0.913.
   **Done** on Puma at `3a0d9fc0` (jobs 25080409 to 25080411, 2026-12-18; run files in
   `~/iqtree3-runs/s7/realign-puma-3a0d9fc0/`): `collect` passed every row (6,769 aligned, every row's residues
   its input's, none failed); `aligned.tar.gz` SHA-256 `4957fbed...`; test_108, test_351 and test_3723
   byte-identical to the laptop's v5.3 alignments. The 39 large loci ran on one core each though given eight
   (CPU over wall 0.99 to 1.00; Puma's batch jobs set `OMP_NUM_THREADS=1`, `CLAUDE.md`, Puma, not diagnosed
   further), so 2,275 CPU hours cost 6,220 charged core-hours and the longest locus, train_404, took 24.4 h on
   one core; thread count does not change Muscle5's output (test_351, above).
3. **Divvier-pf** on the 1,000 realigned training loci: `divvier -partial -divvygap` (their `divvierpf.sh`), every
   other option at its default, as theirs (threshold 0.857, which `-h` misprints as 0.774; `-mincol 2`). Divvier
   1.01 (tag v1.01, `70ceca5b`, the repository's last commit, 2019) is the only version on GitHub and bioconda;
   Wheeler et al. name none and took it unpinned from bioconda (`cloak_env.yml`), build unrecorded. S7 runs
   bioconda's build `h5ca1c30_5` from `s7/divvier.lock`; the backup, built from source (`~/iqtree3-data/tools/
   divvier-v1.01/README.md`), gives byte-identical outputs on the release's example and on three loci, as does a
   rerun. Divvier has no threads and reads any `.PP` file beside its input in place of computing it, so
   `s7/divvierpf.py run` filters one locus a core in a new work directory, checks each output as a partial
   filtering of its input and resumes; `collect` checks all 1,000, reports rows emptied (step 4 decides their
   handling; their `scripts.tar.gz` holds `fasta_drop.py`, which drops all-gap rows, used where is not shown) and
   writes `filtered.tar.gz`; Puma runs it through `s7/slurm/divvierpf.sbatch`, after a preflight in an
   `interactive` session (`run --loci test_108`, 16.3 s on the laptop). Layout: one shard of 32 cores,
   `--time=04:00:00` (a timed-out shard resumes), from laptop timings on 2026-12-18 (`divvierpf.py run
   --loci`, one core a locus, three at once; `~/iqtree3-runs/s7-bench/divvier-20261218T213952Z-*`):
   test_108 (cost 5.5e8; 181 rows, 234 columns) 16.3 s, test_351 (3.5e9; 185, 543) 47.6 s, test_3723 (2.3e10;
   185, 1,681) 148 s and 208 MB, so seconds ≈ 1.12e-4 cost^0.59. Over the training loci's costs
   (`plan-central/costs.tsv`) that is 19.7 core-hours, and the longest locus, train_404 (7.9e11), 20 min, or
   85 min if time grows linearly in cost beyond test_3723's (99 training loci exceed it): about 40 to 90 min on
   32 cores. **Done** on Puma at `e317c77c` (job 25090918, 32 cores, 2026-12-19, after a preflight of test_108 in
   16.8 s, the laptop's speed; run files in `~/iqtree3-runs/s7/divvierpf-puma-e317c77c/`): Divvier exited 0 on
   every locus, one core each; `collect` found all 1,000 filtered files partial filterings of their aligned loci,
   on `aligned.tar.gz` `4957fbed...` with the recorded binary; `filtered.tar.gz` SHA-256 `56f75842...`. Residues
   kept per locus: median 0.986, 10th percentile 0.934, least 0.418 (train_939); one row emptied (train_310).
   `collect`'s row "every filtered file has a 'done' log record" failed for train_36, 202, 271, 339 and 653,
   logged failed with a bare `FileNotFoundError` though their files had been written and checked: removing the
   work directory after success failed on Puma, cause not established (the five directories left there would
   show it), and the error handler's read of `stdout.txt`, which the removal had already deleted, raised past it,
   losing their timings. Not fixed, as no further Divvier run is planned; fix before any: the handler reads
   `stdout.txt` unguarded, and a failed removal fails a finished locus. The five, rerun on the laptop at
   `e332d7b1` with the same binary (`~/iqtree3-runs/s7/20261219T174927Z-e332d7b1-divvierpf-rerun5/`,
   `compare.txt`), are byte-identical to Puma's. The projection was low: 35.3 CPU hours for the other 995 loci,
   and train_404 took 2.98 h on one core at 8.7 GB peak (more than the laptop's VM holds), so the log spans
   2.98 h, about 95 charged core-hours at 32 cores (sacct not read), an hour inside the job's limit.
4. **Training** on the unfiltered and on the Divvier-pf training loci, settings open. Theirs, one pass under
   `-S`: `-mset LG,WAG,JTT -cmax 4`, then `--model-joint GTR20+FO --init-model LG` on those trees (`qmaker.sh`).
5. **Composition at inference**, open: theirs is each test locus's own, `-mfreq F`; NQC keeps π*.
6. **Gene trees**, one per unfiltered realigned test locus and matrix; theirs: `-m MATRIX -mfreq F -mrate
   E,I,G,I+G,R -seed 42 -keep-ident` (`tree_inference.sh`).
7. **Lin–Rajan–Moret distance** to the species tree, both pruned to the locus's taxa and unrooted (cogent3,
   `calculate_lrm_distance.py`), paired per locus against the baseline: the matrix trained on unfiltered loci.
Earlier outline items, now open: decision 039's convergence protocol, the parametric bootstraps of decisions 040
and 041 and the gene resampling of π*.

## 5. Source anchors

Every anchor refers to `63c330d9`. Verified there on 2026-09-23; anchors added later were read
at `63c330d9` or at a HEAD identical to it in that file (HEAD `4c5f061f`, used on 2026-10-03,
matched it outside documentation). The branch has changed `model/CMakeLists.txt`,
`model/modelmixture.cpp`, `model/modelprotein.{h,cpp}` and `utils/tools.{h,cpp}` (since S2,
`cd4c6823`), `main/phyloanalysis.cpp` (since S3a, `bb89e2d9`) and `model/partitionmodel.{h,cpp}`
(since S3b, `7388dd52`); anchors in those files still give `63c330d9`'s lines. To find one at
HEAD, read the hunk headers of `git diff -U0 63c330d9 HEAD -- <file>`: the offset at a line is
the sum, over the hunks above it, of lines added minus lines removed.

| Anchor | Fact |
|---|---|
| `utils/optimization.cpp:23` | `ERROR_X = 1.0e-4` |
| `utils/optimization.cpp:149-156` | `fixBound` clamps trial points |
| `utils/optimization.cpp:645-718` | `lnsrch`; on a step below `alamin` it restores `xold`, sets `check = 1` and leaves `*f` at the last trial (687-690) |
| `utils/optimization.cpp:750-778` | `minimizeMultiDimen`; restarts only for `bound_check` |
| `utils/optimization.cpp:793-900` | `dfpmin`; `check` is never read; small-step return at 843-846 |
| `utils/optimization.cpp:916-939`; `utils/optimization.h:145` | legacy forward difference; declared virtual |
| `tree/phylotreemixlen.h:165` | the only other `derivativeFunk` override |
| `model/modelmarkov.h:30-32, 345` | `MIN_RATE`, `TOL_RATE`, `MAX_RATE`; virtual `decomposeRateMatrixNonrev` |
| `model/modelmarkov.cpp:112-119, 145-149` | `setReversible` converts with the current `state_freq`, and roots the tree |
| `model/modelmarkov.cpp:204-206, 241-245` | `freqTypeString` returns "" for protein `FREQ_USER_DEFINED`, which `getName` appends, so a `+F{...}` protein model is named as its matrix (maintainer question 24) |
| `model/modelmarkov.cpp:914-930` | `adaptStateFrequency` frequency swap |
| `model/modelmarkov.cpp:964-1000` | `getNDim`, `getNDimFreq` |
| `model/modelmarkov.cpp:1018-1118` | `setVariables`, `getVariables`, `targetFunk` with the `min_state_freq` guard at 1103-1108 |
| `model/modelmarkov.cpp:1139-1164, 1199` | `setBounds` with `bound_check` false; the single-model optimizer call |
| `model/modelmarkov.cpp:1246-1387` | `decomposeRateMatrixNonrev`: reset and solve guards at 1252 and 1266, normalization 1269-1282, `--eigen` branch 1284-1289, Eigen path 1292-1386 |
| `model/modelmarkov.cpp:1761-1796, 1798-1879` | `readStateFreq(string)`; `readParameters`, with sign detection at 1809-1812 and the π check at 1834-1843 |
| `model/modelmarkov.cpp:1954-1968` | `getModelByName` and `validModelName`, with no `ModelsBlock` |
| `model/modelmarkov.cpp:2119-2131` | `computeStateFreqFromQMatrix` |
| `model/modelprotein.cpp:1079-1088, 1107-1249` | the constructor calls `init`; `init`, with the NONREV branch at 1207-1233 |
| `model/modelprotein.cpp:1333-1348, 1350-1366` | `getNameParams`; two-state tip likelihoods for B, Z and J |
| `model/modelprotein.cpp:1256-1276`; `model/modelfactory.cpp:1504, 1550` | `ModelProtein` checkpoints `rates[]` and decomposes on restore; the +I+G optimization restores the model on each restart and at the end |
| `tree/phylotree.cpp:2804` | `PhyloTree::optimizeAllBranches`'s `ASSERT(tree_lh-new_tree_lh < max_delta_lh)`, where `-m GTR20` on a rooted `-te` tree stops (maintainer question 17), and NONREV from `--init-model FILE` on unrooted `-te` trees under `-S` (question 23) |
| `tree/phylotree.cpp:5906`; `tree/iqtree.cpp:3257-3259`; `model/modelfactory.cpp:1733-1734`; `utils/tools.cpp:4699-4706, 7117-7118` | `convertToRooted` (midpoint or `-o` outgroup); root search inside NNI; `--root-find` after model optimization; `-te` sets no search iterations; `root_move_dist` 2 and `root_find` false by default |
| `model/modelsubst.cpp:199-209`; `tree/phylotreesse.cpp:366-373` | base tip likelihoods; tip partials come from `computeTipLikelihood` |
| `model/modelmixture.cpp:724, 3122-3267` | `frequency NAME = ...;` syntax; `createModel` |
| `model/modelfactory.cpp:259, 284-305, 489-509, 599-605` | `+F` tokenization; `model_joint`; `+F{...}`; `+F<name>` lookup |
| `model/modelfactory.cpp:1253-1257, 1331-1377, 1395-1505, 1931-1938` | `getNParameters`; the `-jointopt` path with fixed bounds; the +I+G checkpoint save and restore; the factory's `targetFunk` |
| `model/partitionmodel.cpp:35-169` | constructor: linking by name 78-82, DIVMAT `ASSERT` 96, pooling 116-168 with the skip at 118-119 |
| `model/partitionmodel.cpp:182-256, 299-338, 733-868, 883-958` | checkpoints and counting; `targetFunk`; linked optimization; outer loop with the `ASSERT` at 938 |
| `model/partitionmodelplen.cpp:75-194` | edge-proportional loop; partition rates 150-157; `ASSERT` at 135 |
| `main/phyloanalysis.cpp:164-179, 581-663, 1388-1402, 3903-3907` | citations; `reportModel`, precision set at 633; linked report; `.best_model.nex` |
| `main/phylotesting.cpp:165, 448-489, 1095, 1153-1156, 1158-1159, 1380-1382` | non-reversible names; `mixRevNonrev`; comma split; `getModelSubst` upper-cases the candidates (maintainer question 21); mixing guard; `model_joint` skips ModelFinder |
| `main/phylotesting.cpp:1162-1220, 1546, 1614-1637, 1928, 1967-1971`; `model/modelprotein.cpp:1246-1253`; `tree/phylotree.cpp:710-712` | `getStateFreqs` upper-cases `-mfreq` and adds `+`; `runModelFinder` sets `aln->model_name` from the best candidate; `CandidateModelSet::generate` gives each candidate each frequency suffix; `CandidateModel::evaluate` (1928) renames the candidate from the fitted tree's `getSubstName()`, the model's `getName()`; a `+F{...}` vector and a named matrix's own both set `FREQ_USER_DEFINED` (maintainer question 24) |
| `model/partitionmodel.cpp:117-156`; `model/modelnonrevfixedeq.cpp:532` | linking a `+F` or `+FO` model across partitions pools the counts and prints "Mean state frequencies" at 8 decimals, step 0 of the NQC documentation block; NQC is recognized only by the exact name "NQC" |
| `main/phyloanalysis.cpp:3739-3741` | `runTreeReconstruction` stops a tree search from a multifurcating initial tree (maintainer question 22) |
| `utils/tools.cpp:588, 2107-2116, 2896, 2918-2933, 3156-3164` | comma split; `-S`; `--init-model`; `-mset` and `-madd`; `--min-freq` |
| `utils/tools.cpp:3315-3318, 3381-3382, 3389-3395, 3428-3437, 5023-5030` | `-optfromgiven`; `-jointopt`; `-blfix`; `--show-lh`; `--model-joint` |
| `utils/tools.cpp:7082, 7263, 7276, 7284` | `opt_gammai` default true; `min_state_freq` default; `gamma_median` default false; `optimize_from_given_params` default false |
| `utils/checkpoint.h:22, 328, 352` | checkpoint precision of 10 significant digits |
| `alignment/alignment.cpp:4886-4933, 5882-5909` | ambiguity fixed point; `convfreq` |
| `utils/eigendecomposition.h:24, 81` | `ZERO_FREQ = 1e-10`; `total_num_subst` |
| `cmaple/CMakeLists.txt:281-293`; `CMakeLists.txt:255-258` | googletest fetch; CMAPLE not an option on Windows |
| `CMakeLists.txt:420, 711-718, 984`; `utils/optimization.cpp:930-931` | clang Release flags `-O3 -ffunction-sections -fdata-sections`, no fast-math; SSE flags `-D__SSE3 -msse3`, set on the `model` target; the derivative step taken as the probe's displacement |
| `.github/workflows/ci.yaml` | upstream workflow, run on every branch push |
| `model/modelprotein.cpp:1108, 1121, 1208-1211, 1214-1231`; `model/modelmarkov.h:179`; `model/modelmarkov.cpp:97-101, 133-137, 1856` | `init` asserts 20 states; a named model is read with tree adaptation on; NONREV's warnings; NONREV reads its seed with adaptation off; `setReversible(true, true)` unroots a rooted tree; `setReversible(false)` on a non-reversible model zeroes `rates[]` |
| `model/modelmarkov.cpp:886-891`; `tree/phylokernelnonrev.h:647, 1123` | `getStateFrequency` renormalizes its copy; the non-reversible kernel takes root frequencies from it |
| `model/modelmarkov.cpp:465-479, 501-502`; `utils/tools.cpp:5093-5094, 5105-5106` | scaling and squaring for non-reversible models; `ASSERT(0)` for other techniques, which `--lie-markov` reaches for every non-reversible model |
| `model/modelfactory.cpp:484-485, 1441-1550, 1519, 1636-1704`; `utils/tools.cpp:2860-2867, 7409` | `+FO{...}`, `+FU{...}` rewritten to `+F{...}`; the +I+G checkpoint loop and its final `ASSERT`; the round loop and its stale printed score; `-nparam`; `modelEps` 0.01 |
| `tree/iqtree.cpp:2333, 2365, 2389` | +I+G path chosen by `opt_gammai`; the model restore before optimization and the first save after it |
| `model/modelmixture.cpp:3230-3257, 3441-3448, 3518-3525, 4374-4391`; `main/phyloanalysis.cpp:190, 3568, 3586` | `createModel`'s dispatch chain; `initMixture`'s component creation and direct writes; the linked-GTR `setRateMatrix`; the `+H` test; the tree read before the model |
| `utils/optimization.cpp:680-690, 832-855` | `lnsrch`'s failure path; `dfpmin` returns on zero displacement before its next gradient, and its scaled-gradient stop |
| `utils/tools.cpp:7262`; `model/partitionmodel.cpp:132-133, 155-160` | `keep_zero_freq` true by default, so `convfreq` returns at once; missing sequences counted as unknown states except under `-S`; "Mean state frequencies" printed at precision 8 |
| `model/modelmarkov.cpp:72, 76, 489-500, 1330-1336`; `main/phyloanalysis.cpp:3880, 3895-3899` | the constructor's `setReversible` call and the read of unset `is_reversible`; the switch to scaling and squaring on row sums off by more than 1e-4; `nondiagonalizable` on a singular eigenvector matrix; no final optimization on a fixed tree; the post-search save that writes the search state, not the model |
| `main/phylotesting.cpp:1340-1389, 1433`; `main/main.cpp:3233, 3627` | `runModelFinder`'s early returns, then `dating_mf` set at 1389, before the fast tree (1433) and any candidate; AliSim sets `partition_file`; the library build copies `Params` |
| `main/phyloanalysis.cpp:1409-1416, 3544, 3867-3870`; callers 4259, 4678, 4738, 4751, 5377, 5720 | `reportPhyloAnalysis` with its master-only and `OUT_IQTREE` returns; `runTreeReconstruction` and its MPI-worker return; `reportPhyloAnalysis` is called once per analysis |
| `model/partitionmodel.cpp:786, 818-825, 862-863, 888, 911-915, 953-956`; `model/partitionmodelplen.cpp:97, 100, 135, 186-189` | the linked `minimizeMultiDimen`; the re-decomposition after it; the save and dump after each linked fit; `-S`'s round count `model_opt_steps` (`--loop-model`); the critical-section print idiom; the default-verbosity linked `writeInfo`; under `-p`, the low-precision "Initial log-likelihood", the round count `num_param_iterations` (`-nparam`), the linked `ASSERT` and the linked `writeInfo` |
| `model/modelfactory.cpp:1379-1538, 1487-1489, 1503-1505, 1585-1597, 1678-1680, 1747-1749` | `optimizeParametersGammaInvar`, its save of the best start and its final restore; the initial likelihood timed as one evaluation with Q already decomposed; the `-v` per-round and default end-of-fit `writeInfo` |
| `model/modelmarkov.cpp:361-376`; `utils/tools.cpp:110-112` | `ModelMarkov::writeInfo` prints nothing for a 20-state non-reversible model; `outWarning` writes to `cout` |
| `model/ratefree.cpp:31-77, 286-296, 629-657` | FreeRate given values: rates divided by Σw·r, proportions renormalized when their sum is off by more than 1e-5, `fix_params = 2`; `getNDim`; the EM loop, which reaches the substitution model only through `setTree` and the base transition matrices |
| `tree/phylosupertreeplen.cpp:45-77, 101-119`; `tree/phylosupertree.cpp:229-233`; `alignment/superalignmentunlinked.cpp:25-34` | `-q`'s `{x}` rates and `normalizePartRate`; `setNumThreads`; no thread cap under `-S` |
| `utils/checkpoint.cpp:146-216`; `utils/tools.cpp:5050, 5060, 5068, 5544-5549`; `main/main.cpp:2268-2295, 2476-2494`; `tree/iqtree.cpp:2346-2351, 2363-2394` | the dump interval and `--all-checkpoint`'s numbered files; `--undo`, `-cptime`, `--all-checkpoint`, and HMM set only with `+T`; a finished run refused without `--undo`; a changed command line only warns; the "BUG: Tree logl gets worse" abort; `ensureModelParametersAreSet` restores the model, then skips or runs the fit |
| `tree/iqtree.cpp:659-661, 2366-2373`; `main/phyloanalysis.cpp:2421, 3568, 3574, 3729, 5408-5409`; `model/partitionmodel.cpp:863` | a `-te` run's start saves the input tree into the checkpoint (`computeInitialTree`, from `initializeParams`) before `runTreeReconstruction` restores the tree from it; with `finishedModelInit` and no saved candidate tree the fit is skipped on that tree; the fitted tree enters the candidate set only after the fit's dump; the end-of-run forced dump; a linked fit's throttled dump (PLAN.md maintainer question 15) |
| `tree/phylosupertreeunlinked.cpp:20-26`; `tree/mtree.cpp:687-701` | `-S` reads one `-te` tree per partition; `-p` and `-q` read only the first |
| `model/modelfactory.cpp:643-670` | the site-specific frequency path (`-fs`, `-ft`) builds each model with an empty frequency string |
| `utils/tools.cpp:2083-2100, 3389-3395`; `model/partitionmodel.cpp:901-904, 961-966` | `-p`, `-q` and `-blfix` set `opt_gammai` false, `-S` does not; `PartitionModel::optimizeParametersGammaInvar` sets `opt_gamma_invar`, so under `-S` each partition's `ModelFactory::optimizeParametersGammaInvar` runs its `+I+G` starts in every round; `ModelFactory`'s fallback for a plain `RateHeterogeneity` (`model/modelfactory.cpp:1380-1381`) applies only to the super tree's own call, which `PartitionModel` overrides |
| `tree/iqtree.cpp:3248-3254`; `model/modelfactory.cpp:1395-1398` | in `IQTree::doNNISearch`, the save of each re-optimized model to the top level of the checkpoint; the copy of the checkpoint the `+I+G` starts restore from (PLAN.md risk 23, unverified) |
| `model/modelprotein.cpp:1236-1237, 1247`; `model/modelmarkov.cpp:1252-1267, 1834-1843` | a user model file is read, then `rescaleRates`; an unknown frequency type becomes user-defined; the decomposition inside `readParameters` runs while the type is still unknown, so π is re-solved from Q, and the file's row only feeds the 1e-3 print |
| `utils/tools.cpp:3428-3438`; `model/modelfactory.cpp:1596-1599`; `model/partitionmodelplen.cpp:97`; `main/main.cpp:2469-2470` | `--show-lh` (fixed branch lengths, `VB_DEBUG`, no checkpoint, keeps identical sequences, does not stop the run); the "1. Initial log-likelihood" line, once per partition under `-S`; the 3-decimal total under `-p` and `-q`; `cout` in fixed mode, so 17 decimals |
| `main/phyloanalysis.cpp:86-267, 164, 172`; `main/phyloanalysis.cpp:3532, 4677-4678, 4730-4738`; `utils/tools.cpp:3507-3510` | `reportReferences`, written to the `.iqtree` only, and its QMaker and nQMaker conditions; `optimizeConTree` reinitializing after a re-read; the `-b 1` report of the single replicate; the `-b N` report after `copyTree` and `readTreeString` with no reinitialization; `-b 1` turns off the original-alignment tree |
| `model/partitionmodel.cpp:842-868`; `model/modelfactory.h:224`; `main/main.cpp:2473, 2494-2500` | `optimizeLinkedModels` sets the public `model` member to the linked model, unfixes, fits, refixes and restores it; the `iqtree` checkpoint struct and its `command` record |
| `utils/tools.cpp:3064, 7254`; `model/modelfactory.cpp:1582, 1756, 1800-1817` | `-mstore`, off by default; transition-matrix storing stopped at the start of each model optimization and started at its end; the cache keyed by branch length |
| `main/phylotesting.h:46-58, 187-188`; `main/phylotesting.cpp:370-419, 372-384`; `main/phyloanalysis.cpp:307-420, 335, 356-385` | `CandidateModel`'s constructor leaves the weights and confidence flags unset; `getOrderedModels` sets them only for an unpartitioned tree, its partitioned branch never; `reportModelSelection` prints them, for a partitioned tree under "List of best-fit models per partition" (PLAN.md maintainer question 20) |
| `alignment/alignment.cpp:4125`; `main/phyloanalysis.cpp:4598` | `createBootstrapAlignment` copies the source alignment's unset `pomo_sampling_method`; `runStandardBootstrap` calls it for each `-b` replicate (PLAN.md maintainer question 10) |
| `tree/phylokernelnonrev.h:1180, 1330`; `tree/phylokernelnew.h:3151-3160`; `tree/phylotreesse.cpp:43-49`; `alignment/superalignment.cpp:68-85`; `utils/tools.h:51-57` | the non-reversible tree likelihood adds packets' sums under `schedule(dynamic,1)` with a `reduction`, the reversible one stores them and adds them in packet order; 2 packets per thread above one thread; `-p` and `-q` cap the threads at the sum over partitions of max(1, patterns × states / `mf_thread_factor`, 4000); `ASSERT` calls `abort()` (PLAN.md maintainer question 12) |
| `tree/phylosupertree.cpp:657-697, 690`; `model/partitionmodel.cpp:314-334` | `computePartitionOrder` sorts partitions by cost (sequences × patterns × states) into `part_order`, prints it at `-v`, and sorts `part_order_by_nptn` by patterns; `PartitionModel::targetFunk` sums in `part_order` |
| `simulator/alisimulator.cpp:604-668, 1416-1443, 3338-3371`; `tree/mtree.cpp:741-753`; `model/modelmarkov.cpp:1252-1282`; `utils/tools.cpp:2618-2622, 6537-6559, 7624-7626` | AliSim (SIM-1, section 3.8): the root drawn from `getStateFrequency` for `FREQ_USER_DEFINED`, which for `-m FILE` holds π solved from Q, Q normalized at it; transition matrices on a branch longer than `alisim_simulation_thresh`, otherwise the Gillespie path; a zero-length branch cloned from its parent; the threshold replaced by a/L unless `--simulation-thresh` is given; a degree-2 top node read as rooted, under a pseudo-root leaf; seeds `ran_seed + 1000 × rank + i + 1`, listed at `-vvv`, the Gillespie generators offset by `omp_get_num_procs()` |
| `utils/tools.cpp:1308-1309`; `main/phyloanalysis.cpp:3957`; `tree/phylotree.cpp:3130, 3175-3178, 3198` | `--root-test` sets `root_test`; `runTreeReconstruction` calls `testRootPosition`, its only caller, after the final fit and before the report; it re-optimizes every branch length for each root, ending at the original root, `-blfix` notwithstanding, then `ASSERT`s against the starting score (PLAN.md maintainer question 16) |
| `model/modelprotein.cpp:1090-1105, 1178-1206, 1207-1233`; `model/modelmarkov.h:30-32`; `model/modelmarkov.cpp:112-131, 1120-1137, 1139-1147, 1802`; `tree/iqtree.cpp:2342-2344`; `model/partitionmodel.cpp:975-979`; `utils/tools.cpp:1261-1268, 2896, 7290` | `rescaleRates` scales the seed's largest rate to 10 (`AA_SCALE`); GTR20's branch seeds from `--init-model` (a model name or a file) or `gtr20_model`, then frees 189 rates, so `rates[189]` (Tyr–Val) keeps the seed's value; NONREV's branch keeps `rates[379]` from its LG or `--init-model` seed, converted by `setReversible(false)` with `state_freq` (q_ij = R_ij π_j); `isUnstableParameters` flags a rate above 0.99 × `MAX_RATE`, and `IQTree::optimizeModelParameters` prints the boundary warning when `PartitionModel::isUnstableParameters` holds for any partition; `setBounds` holds every free rate in [`MIN_RATE`, `MAX_RATE`]; `readParameters` prints "Reading model parameters from file"; `--init-exchange` (alias `--gtr20-model`) sets `gtr20_model`, default POISSON; `--init-model` (PLAN.md risk 30, decision 046) |
| `utils/optimization.cpp:654-660, 829, 840, 852`; `model/partitionmodel.cpp:73-74` | `lnsrch` scales the step down to `stpmax` and tests it against max(\|x\|, 1); `dfpmin` sets `stpmax` and tests its step and gradient against max(\|x\|, 1), so a fit is not scale-free (decision 046's caveat); each partition builds its own `ModelFactory`, so `--init-model` seeds every partition's GTR20 under `--model-joint` |
