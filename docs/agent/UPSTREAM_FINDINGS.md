# Upstream findings

Evidence behind the questions for the maintainers in `docs/agent/PLAN.md` and behind the
upstream-behaviour risks 23, 24 and 30: what was run or read, on unmodified binaries and, where a
question compares them, on NQC builds. It describes and never prescribes. Entries are keyed by
PLAN.md's numbers, which stay the citation; questions 1 to 3 and 8 carry no evidence and live
only in PLAN.md. Not read at session start; read when relaying a question or rechecking an
upstream behaviour. Source anchors are in `CODE_PLAN.md` section 5, named here by symbol.

## Q4

Upstream finding: `ModelMarkov`'s constructor calls `setReversible`, which reads
`is_reversible` before anything sets it (UndefinedBehaviorSanitizer: "load of value 190, which is
not a valid value for type 'bool'"). It appears once in every IQ-TREE sanitizer run, the
unmodified binary's included; its effect on results was not investigated.

Anchors: the `ModelMarkov` constructor's `setReversible` call and the read of unset
`is_reversible`.

## Q5

Upstream observation, S0 probe (g): after a tree search the checkpoint keeps the model from
before the final model optimization, and a restart from it prints "Final model parameters
restored" (the restart itself was not tested). NQC avoids it by decision 025.

Anchors: the post-search save that writes the search state, not the model (`runTreeReconstruction`).

## Q6

Upstream finding, S3b's sanitizer run: at `-v` and above, `runPhyloAnalysis` ends every
partitioned run whose partition type is not edge-unlinked (`-Q`) by casting the tree to
`PhyloSuperTreePlen` and printing its NNI counts. An `-S` tree is not one, so `printNNIcasesNUM`
reads past the object: AddressSanitizer reports a heap-buffer-overflow and stops IQ-TREE, and a
Release build prints meaningless counts. Reproduced on the unmodified sanitizer binary with
turtle, `-S`, `LG+G4{0.5}`, `-te -blfix -v`.

## Q7

Upstream observation, S0 probe (c2), unmodified binary: NONREV's turtle `-S` Level 1 fit
(`--model-joint NONREV -te -blfix -m LG+G4{0.5}`) ends at the default 10-round cap
(`--loop-model`) still gaining 3.51 per round, at −4815.29, while NQC, whose unbounded family
lies inside NONREV's, reaches −4806.09 on the same setup (risk 24). With the round rules relaxed
(`-me 1e-6`, 300 rounds; S3c's first part, S3b's binary, NONREV's path unchanged), NONREV's
turtle `-S` and `-q` fits stopped at rounds 41 and 47 on a round that gained exactly nothing,
after rounds gaining 2.9e-3 and 5.1e-3; on `aa_example` it ran to the cap still gaining. In
S3c's profiling (binary `81729f4b`, NONREV's path unchanged) its `-S` fits ended at the 10-round
cap in all six turtle and 10-set configurations. Cause not investigated.

Anchors: `dfpmin`, `lnsrch` and their failure and stopping paths; the round counts
`model_opt_steps` (`--loop-model`) and `num_param_iterations` (`-nparam`).

## Q9

Not verified: with `-mstore`, `ModelFactory` serves transition matrices cached by branch length
from the end of each model optimization, so a linked fit that follows a partition's own update
may evaluate stale matrices, for NONREV as for any linked model. NQC refuses `-mstore`
(decision 008).

Anchors: `-mstore`; transition-matrix storing stopped and started around each model
optimization; the cache keyed by branch length.

## Q10

Upstream finding, S4's sanitizer run: `Alignment::createBootstrapAlignment`, which
`runStandardBootstrap` calls for each `-b` replicate, copies a `pomo_sampling_method` the source
alignment never set (UndefinedBehaviorSanitizer: "load of value 3200171710, which is not a valid
value for type 'SamplingType'", reported once per run). Reproduced on the unmodified sanitizer
binary with `-m LG -b 2`; its effect on results was not investigated.

Anchors: `createBootstrapAlignment`; `runStandardBootstrap`.

## Q11

Upstream finding, 2026-10-28, unmodified binary: `--runs` with `-S` crashes. On the
two-partition data with `NONREV -te -blfix --runs 2` both runs finish and the crash comes as the
best run is restored; a backtrace of the same crash with NQC shows
`PhyloSuperTreeUnlinked::printResultTree`, called by `runMultipleTreeReconstruction`. On turtle
with `LG+G4 --runs 2` and a tree search it comes in run 1's parsimony start tree
(`PhyloTree::computeParsimonyTree`). By reading, not verified: `runMultipleTreeReconstruction`
builds each run's tree as a `PhyloSuperTreePlen` for every partition type but `-p`, `-S`
included.

## Q12

Upstream observation, 2026-10-29 audit: at more than one thread the non-reversible tree
log-likelihood is not bitwise reproducible from one call to the next, for NONREV as for NQC.
`computeNonrevLikelihoodBranchSIMD` adds its packets' sums under `schedule(dynamic,1)` with an
OpenMP `reduction`, while the reversible kernel stores each packet's sum and adds them in packet
order. The differences are rounding (1.3e-16 relative at `-T 4`, decision 038), but a bitwise
recheck in NQC's export aborted 3 of 8 runs at `-T 4`; NQC now compares within decision 038's
line. Would the maintainers want the non-reversible kernel to add its packets in order?

Anchors: the non-reversible and reversible packet sums; packets per thread; the `-p` and `-q`
thread cap.

## Q13

Upstream observation, 2026-10-29, unmodified binary: a rate model written inside
`--model-joint` is not applied. On turtle with `-te -blfix`, `--model-joint "NONREV+G4{0.5}"`
fits `NONREV+FO` with no rate model under `-S`, `-Q` and `-p`, exit 0, while a bare
`"NONREV+G4"` stops `-p` with "File not found NONREV+G4"; the rate model takes effect only
through `-m`. NQC now refuses one (decision 008). Should `--model-joint` reject a rate model, or
apply it?

Anchors: `model_joint` in `ModelFactory` and `--model-joint`'s parsing.

## Q14

Upstream finding, 2026-10-29, unmodified binary: `--lie-markov` with a non-reversible model
(NONREV on aa_example, UNREST on `example.phy`) stops at `ASSERT(0 && "this line should not be
reached")` in `ModelMarkov::computeTransMatrixNonrev`; LG runs. NQC now refuses it (decision
008). Should it be refused for non-reversible models, or fall back to scaling and squaring?

Anchors: scaling and squaring for non-reversible models; the `ASSERT(0)` for other techniques.

## Q15

Upstream finding, 2026-10-29, unmodified binary: a one-alignment `-te` run that stops after its
model fit and before its end-of-run dump (killed at `reportPhyloAnalysis`) resumes with "Model
parameters restored", reports the fitted model on the input tree's branch lengths and exits 0:
aa_example on baseline run 2's tree, `LG+G4` −7330.3269 against −7302.3888 for the run that
finished, `NONREV+G4` −6820.0884 against −6811.2908; NQC the same. By reading,
`computeInitialTree` saves the `-te` tree into the checkpoint before `runTreeReconstruction`
restores the tree from it, and the fitted tree reaches the candidate set only after the fit's
dump; resuming with the fitted tree as `-te` gives the finished run's score. Linked runs not
tested. Script and outputs: `~/iqtree3-audit/followup-20261030T054825Z/`. Should the restore keep
the fitted tree?

Anchors: `computeInitialTree` and `initializeParams`; the candidate set after the fit's dump;
the end-of-run forced dump.

## Q16

Upstream finding, 2026-10-30, unmodified binary: `--root-test` re-optimizes every branch length
after the model fit, `-blfix` included, and the report then mixes two states. On aa_example with
baseline run 2's tree, `NONREV+G4{0.5} -te -blfix --root-test` ends with tree length 3.4968
against 3.0282 without the option, its root test reaching −6819.462 at the original root, while
the `.iqtree` prints the pre-test −6825.6805 beside the re-optimized tree. With a reversible model
on an unrooted tree (`LG+G4{0.5}`) `testRootPosition` writes no `.roottest.trees` and the run
stops with "File not found" (exit 2). NQC refuses `--root-test` (decision 008), since its export
would describe the re-optimized state. Script and outputs:
`~/iqtree3-audit/rootfix-20261030T174542Z/step0a/`. Should the root test honour `-blfix` and
leave the tree as it found it?

Anchors: `root_test`; `testRootPosition`, its only caller and its branch-length re-optimization.

## Q17

Upstream finding, 2026-11-17, unmodified binary (`~/iqtree3-baseline/iqtree3`, v3.1.4): `GTR20` on a
rooted `-te` tree fails. On turtle (`turtle_aa.fasta`, the `-m LG -n 0` tree rooted at the midpoint of
Anolis's pendant edge), `-p turtle_aa.nex --model-joint GTR20 -te rooted.nwk` segfaults at "Estimate model
parameters" (exit 139, printed by the script, not saved; the log shows the segmentation fault), and the same
tree unrooted runs to completion; `NONREV` on both trees passes that point and was still optimizing when the
script's 20 s timeout stopped it. A first turtle attempt (`gtr20-turtle-20261117T194343/`) used a tree whose
taxa did not match the alignment and ran nothing. A single model, `-m GTR20
-te rooted.nwk`, stops at `ASSERT(tree_lh-new_tree_lh < max_delta_lh)` in `PhyloTree::optimizeAllBranches`
(new_tree_lh −12638.85 against tree_lh −9639.93), Anolis's root edge grown from 0.027 to 2.36. On SIM-1's
52-taxon bird data (30 genes) the segfault reproduces under `-q` and `-p`, with and without `+F{π*}` and
`-blfix`, at `-T 1` and `-T 6`, on the NQC gate binary as on the unmodified one; on the rooted tree
`LG+F{π*}` (no free parameters) runs to completion, and `NONREV+F{π*}`, like `GTR20` on the tree unrooted,
passes the crash point and was still optimizing at the script's 30 s timeout (`GTR20` on the bird tree
unrooted later ran to completion in SIM-1's pipeline). The scripts call their helpers by a path in another
session's scratchpad; copies sit beside them (`unroot_tree.py`, `turtle_rooted.py`). Scripts and outputs:
`~/iqtree3-scratch/gtr20-turtle-20261117T194402/`, `gtr20-narrow-20261117T194153/`,
`gtr20-crash-20261117T194123/`. Cause not investigated. SIM-1's pipeline gives `GTR20` the tree unrooted,
on which a reversible likelihood is the same. Should a reversible model unroot a rooted `-te` tree, or
refuse it?

Anchors: `PhyloTree::optimizeAllBranches`'s assertion; the segfault's site not located.

## Q19 and Risk 30

Read in source at `63c330d9`: `ModelProtein::init`'s GTR20 branch seeds `rates[]` from `--init-model` (a
model name, or a file through `readParameters`) or from `Params::gtr20_model` (`--init-exchange`, default
POISSON), calls `rescaleRates`, which scales the largest rate to 10 (`AA_SCALE`), and frees 189 rates, so
`ModelMarkov::setVariables` leaves `rates[189]`, Tyr–Val, at the seed's value. `ModelMarkov::setBounds`
holds every free rate in [`MIN_RATE`, `MAX_RATE`] = [1e-4, 100], with `bound_check` false, so without
restarts. From POISSON every rate starts at 10, so Tyr–Val is fixed at 10 and every other exchangeability
lies in [1e-5, 10] × Tyr–Val. `ModelMarkov::isUnstableParameters` flags a rate above 0.99 × `MAX_RATE`;
after the model fit `IQTree::optimizeModelParameters` prints "Estimated model parameters are at boundary
that can cause numerical instability!" when it is true for any partition (`PartitionModel::
isUnstableParameters`) and leaves the fit as it is. In SIM-2's seeded arm (decision 046; 176 fits on the
gate binary `25d78d6e`) it printed in exactly the 173 fits with a free rate above 99, I–V in each, and in
none of the other 3; flag and warning disagreed in no fit (exploratory read of each fit's collected stdout
and checkpoint, `~/iqtree3-runs/sim2-gtr20/20261128-seeded-read/status.py` and `extra.py`, outputs
`status.txt` and `extra.txt` beside them, from tarball SHA-256 `be861349`). Round 1's default-seed fits
are unchecked: their stdout was not collected. NONREV's branch, by reading only, converts its rescaled LG
seed with LG's frequencies (`setReversible(false)`, q_ij = R_ij π_j) and keeps `rates[379]` (Val→Tyr), about 0.0080,
so its window is 0.0125 to 12,500 times that rate: NQ.bird's rates span 0.33 to 2,840 times its own
Val→Tyr, inside it, and LG's 0.0053 to 86.5, the lowest below the floor (computed from the built-in
matrices, not from a NONREV run). Under `--model-joint` each partition builds its
own `ModelFactory` (`PartitionModel`'s constructor), so a seed file reaches every partition (traced by a
read-only review on 2026-11-24, which also found that `readParameters` leaves the frequency type alone).
IQ-TREE's BFGS tests its step and gradient against max(|x|, 1) (`dfpmin`, `lnsrch`), so where the fixed
rate sits also changes the free rates' scale for the optimizer.

Seen in SIM-2's round 1 (gate binary `25d78d6e`, whose GTR20 code is upstream's; `-q --model-joint`,
unrooted `-te`, `-blfix`, `-keep-ident`, 20-round cap; cell D, 100 genes, 52 taxa):
- Every one of cell D's 160 fits (R0 and NQ, every masking strength): checkpoint Tyr–Val 10 exactly and
  exactly one rate above 99 (at 100 in the 40 unmasked fits checked for it); 0 to 11 rates a fit at
  the floor on R0, 1 to 12 on NQ.
- The 20 unmasked R0 fits, fitted over true exchangeability, the truth scaled by the fit's median ratio:
  Tyr–Val 43.7 to 46.7; the other 189 with 5th percentiles 0.48 to 0.66 and 95th 1.33 to 1.46 a fit.
  Over all 80 R0 fits, masked included, Tyr–Val 43.7 to 78.2.
- Unmasked R0, training lnL minus the truth's (the oracle's; the truth lies in GTR20+F{π*}'s family),
  n = 10: GTR20+F{π*} mean −339.33 (−397.11 to −270.20), GTR20+F −339.17; relaxed refits (`-me 1e-6`,
  300 rounds, n = 2) −338.70 and −334.05; NQC on the same data +18.22 at P and +171.52 at B.
- Held-out lnL minus the truth's, unmasked R0: GTR20+F{π*} −55.57; NQC at B −18.48.
- Largest exchangeability over Tyr–Val in the built-in matrices (the oracle's
  `builtin.exchangeabilities`): LG 42.7, WAG 24.9, JTT 60.1, Q.pfam 34.9, Q.bird 224.7, Q.mammal 103.6,
  Q.insect 57.2, Q.plant 82.0, Q.yeast 47.0, mtREV 643.7, HIVb 498.1; R0's truth 497.7.
- Round 1's fits on the true Tyr–Val's scale: the largest rate off the bound had medians 343 to 560 by
  masking strength, at most 622; 1.3 to 6.0 rates a fit sat at IQ-TREE's floor, rising with masking.

Scripts and outputs (each `.txt` headed by its command, commit and date):
`~/iqtree3-runs/sim2/20261124-round2-read/` (`extra.py`, `bounds.py`, `ranges.py`, `floors.py`,
`window_checks.py`, `firstlook.py`, `status2.py`), on round 2's collect (`collect-20261124T164042Z.tar.gz`, SHA-256
`c10cd93b…`).

Reproduced on the unmodified binary (decision 046's laptop demonstration, 2026-11-24, `explore/gtr20_window.py
fits` at `182a0dd7`; R0, 30 genes, replicate 1, the same settings, 1 thread): the default-seed GTR20+F{π*} fits on
the frozen binary `9a72950b` and the gate binary gave identical checkpoint rates and final lnL (−234155.85); Tyr–Val
10, exactly one rate (I–V) at 100, 8 at the floor; training lnL 32.09 below the truth's (oracle). Seeded fits on the
gate binary (Tyr–Val fixed at p): p = 0.02 and 0.05 gave 98.76 and 100.10 above the truth's, each with I–V at 100
too; with Tyr–Val alone scaled by 0.01 to 10 the oracle's lnL moved by at most 0.63, so that rate is weakly
identified at 30 genes and the free rates drift to the ceiling at little cost. Outputs:
`~/iqtree3-runs/sim2-gtr20/20261124T192220Z-182a0dd7-window/`; diagnosis
`~/iqtree3-runs/sim2-gtr20/20261124-smoke-diagnosis/` (`window_bounds.py`, `bounds.py` for the 3-gene smoke fits).

Anchors: `rescaleRates`; `ModelProtein::init`'s GTR20 and NONREV branches; `ModelMarkov::setBounds`,
`isUnstableParameters`, `readParameters`, `setReversible`'s conversion; `IQTree::optimizeModelParameters`'s
boundary warning; `PartitionModel::isUnstableParameters`; `--init-exchange` and `--init-model` parsing;
`dfpmin`, `lnsrch`; `PartitionModel`'s per-partition `ModelFactory`.

## Q20

Upstream finding, 2026-12-02, unmodified v3.1.4 binary (`~/iqtree3-baseline/iqtree3`), case `entry-points`'
run `entry-joint-mfp-frozen`: `-S parts -m MFP -mset LG` on `nqc/twopart.py`'s two partitions. Its
`.iqtree` table "List of best-fit models per partition" printed, over ten runs of the same command
(`~/iqtree3-runs/cr/2026120[12]T*/**/entry-joint-mfp-frozen`, sessions A and B of CR): w-AIC between
4.64e-310 and 4.69e-310 (five values), the AIC confidence flag `-` once and `+` nine times, w-AICc `-nan` and
w-BIC `0` every time. Log-likelihoods, AIC, AICc and BIC scores and `probe.best_model.nex` (SHA-256 prefix
`9c0f374381e4b82d`) were identical in all ten, so model selection was unaffected in these runs. Read in
source: `CandidateModel`'s constructor sets the scores but not the weights or the confidence flags;
`ModelCheckpoint::getOrderedModels` computes them only for an unpartitioned tree, and its partitioned branch
returns each partition's best model without them; `reportModelSelection` prints them. By reading, `-p` and
`-q` reports print the same table the same way; not run. The unpartitioned table "List of models sorted
by" computes its weights. Recorded by the determinism control of CR's equivalence test (`CODE_PLAN.md`
3.9), which now masks that table's weights and flags.

Anchors: `CandidateModel`'s constructor and weight members; `ModelCheckpoint::getOrderedModels`;
`reportModelSelection`.

## Q21

Upstream finding, 2026-12-04, unmodified v3.1.4 binary (`~/iqtree3-baseline/iqtree3`), the S6 workflow probe
(exploratory; `~/iqtree3-runs/s6probe/20261205T031203Z-258e914a/`, every command and exit code in
`commands.tsv`, logs in `logs/`, scripts in `script/`). Data: turtle (`turtle_aa.fasta` with `turtle_aa.nex`
for `-p`, and split one file per locus for `-S`), `-T 1 --seed 1`. With round 1's matrices as candidates,
`-S folder -mset LG,WAG,JTT,s2S_nonrev.grep.mat -cmax 4` stopped with "ERROR: File not found
S2S_NONREV.GREP.MAT" (exit 2), and so did the same with `--nonrev-model`, under `-p` (`-s turtle.fa -p
turtle.nex -m MFP`), and with NQC's `.NQC.qmat` (eight runs, `s4S_*` and `s4p_*`). Copies under upper-case
names (`MAT1_S.TXT` and so on) ran (`p2_s4*`). Read in source: `getModelSubst` upper-cases every candidate name
before the mixing check, both added in commit `935e312e` (2024-10-10). The QMaker authors' driver (`QMaker.py`,
dated 2020-11-01, in `sample_training_10alignments.zip` of doi:10.6084/m9.figshare.9768101; read, not run)
names its matrices `Q.1`, `Q.2` and so on, which upper-casing leaves unchanged. A case-insensitive file system
would find the lower-case name (not run).

Anchors: `getModelSubst`'s upper-casing loop.

## Q22

Upstream finding, 2026-12-04, same probe, binary and data. Round 1's matrices (NONREV's from the documented
`grep` of the `.iqtree` report, NQC's `.NQC.qmat`) as candidates under upper-case names:
- `-S folder -mset LG,WAG,JTT,MAT1_S.TXT -cmax 4` ran with and without `--nonrev-model`; every locus chose the
  file matrix and its tree was rooted (two top-level branches). The same with NQC's matrix, and with the
  authors' two-candidate form `-mset MAT1_S.TXT,LG`.
- `-s turtle.fa -p turtle.nex -m MFP -mset LG,WAG,JTT,MAT1_P.TXT -cmax 4` chose the file matrix for all three
  partitions, then stopped with "ERROR: Tree search does not work with initial multifurcating tree. Please
  specify `-n 0` to avoid this." (exit 2); with `--nonrev-model` it ran, every partition on the file matrix and
  the tree rooted. The same with NQC's matrix.
- Built-in names: `-mset LG,WAG,JTT,NQ.pfam` stopped with "Add an option '--nonrev-model' when using
  non-reversible models in ModelFinder."; with `--nonrev-model`, with "The input models cannot contain
  reversible and non-reversible models"; `-mset NQ.pfam,NQ.bird --nonrev-model` ran.

Read in source: `mixRevNonrev` matches names against the built-in lists only, so a file passes it; the stop
is `runTreeReconstruction`'s check that the initial tree is bifurcating. IQ-TREE's page "Estimating amino-acid
substitution models" (fetched 2026-12-04, last update 2026-05-26) gives one pass of three commands for QMaker
and nQMaker and mentions neither `--nonrev-model` nor later rounds. Not examined: whether BIC compares a
reversible candidate on an unrooted tree fairly with a non-reversible one on a rooted tree.

Anchors: `mixRevNonrev`; `getModelSubst`'s mixing error; `runTreeReconstruction`'s multifurcating-tree stop.

## Q23

Upstream finding, 2026-12-04, same probe, binary and data. Round 1 under `-S`: `s1S` (`-S folder -mset
LG,WAG,JTT -cmax 4`) gave unrooted trees; `s2S_nonrev` (`-S s1S.best_model.nex -te s1S.treefile --model-joint
NONREV+FO --init-model LG`) rooted them, −4794.843. Round 2's joint fit on the same trees started from round 1's
extracted matrix (`--init-model s2S_nonrev.grep.mat`) stopped at `ASSERT(tree_lh-new_tree_lh < max_delta_lh)` in
`PhyloTree::optimizeAllBranches` (new_tree_lh −1705.0438, tree_lh −1690.9337; exit 134) in both runs
(`s5S_nonrev`, `p2_s5S_nonrev_rerun`). Under `-p` (`-s turtle.fa -p s1p.best_model.nex -te s1p.treefile
--model-joint NONREV+FO --init-model s2p_nonrev.grep.mat`) it ran and returned an unrooted tree (three top-level
branches) at −4871.102, against −4866.151 for the same trees' fit from the default LG start (`s2p_nonrev`,
rooted). From round 2's rooted trees (`p2_s4S_nonrev`) the same start ran, rooted, at −4785.922. NQC (gate
binary `25d78d6e`) started from its own `.NQC.qmat` on the same unrooted trees rooted them and ran: −4789.173
under `-S`, −4866.650 under `-p`. Cause not investigated. Not run: a later round in which a locus keeps a
reversible model, and with it an unrooted tree, which the authors' loop would meet.

Anchors: `PhyloTree::optimizeAllBranches`'s assertion (as question 17); NONREV's `--init-model` file path, not
located.

## Q24

Upstream finding, 2026-12-05: ModelFinder fits protein candidates at a frequency vector the user types, then
names the winner without it, so the rest of the run uses the matrix's own frequencies. Three exploratory runs,
each directory holding `commands.tsv` (every command and exit code), `logs/`, `script/` and `provenance.txt`:
- the guide-candidate check, `~/iqtree3-runs/s6probe/20261205T051057Z-48f950ea-guide/` (turtle, three loci; the S6
  probe's π*, the pooled turtle composition of decision 023; `-T 1 --seed 1`), on the unmodified v3.1.4 binary
  and the gate binary `25d78d6e`, whose `.model.gz` files differed only in wall-clock stamps and whose trees were
  identical (the refits ran on the unmodified binary only);
- the minimal reproduction, `~/iqtree3-runs/s6probe/20261206T040655Z-71e75961-repro/` (IQ-TREE's
  `example/aa_example.phy`, unmodified binary, `-T 1 --seed 1`);
- the NQC documentation block run end to end, `~/iqtree3-runs/s6probe/20261206T035436Z-71e75961-nqcblock/`
  (`CODE_PLAN.md` section 4, S6), for what the joint step takes from the guide step.

**What happens** (read in source; each step seen in the runs below).
1. `getStateFreqs` splits `-mfreq` on commas, upper-cases each entry and prefixes `+`. A typed vector must
   therefore be slash-separated, which `readStateFreq` accepts: `-mfreq "F{0.05/0.05/...}"` is one suffix. A
   vector named in an `-mdef` file works as `-mfreq F<NAME>` when the name is upper case, the models-block
   lookup being case-sensitive.
2. ModelFinder appends the suffix to every candidate (`LG+F{...}`, then the rate variants) and builds each.
   `ModelProtein::init` reads the vector and sets `FREQ_USER_DEFINED`, the type it also gives a named matrix's
   own vector when no `+F` is given (`AA_MODEL_INFERENCE.md`'s frequency table).
3. `CandidateModel::evaluate` then replaces the candidate's name with `getSubstName()`, the fitted model's
   `ModelMarkov::getName()`: the matrix name plus `freqTypeString` of its frequency type, which is "" for
   protein `FREQ_USER_DEFINED`. `LG+F{...}` is renamed `LG`.
4. The candidate's likelihood and BIC are the vector's. But `runModelFinder` sets the alignment's model from the
   winner's renamed string, and IQ-TREE rebuilds it as plain `LG`, with LG's frequencies, for the tree search,
   the final fit, the `.iqtree` report, `best_model.nex` and `best_scheme.nex`.
5. Nothing says so. The ModelFinder table and "Best-fit model" read `LG+G4`, and every report prints "State
   frequencies: (model)", an explicit `-m "LG+F{...}+G4"` fit's included.

**Minimal reproduction** (`U` is twenty `0.05` joined by `/`):
```
iqtree3 -s aa_example.phy -m MFP -mset LG -mfreq "F{$U}" -mrate G -T 1 --seed 1 --prefix repro1
iqtree3 -s aa_example.phy -m "LG+F{$U}+G4" -te repro1.treefile -T 1 --seed 1 --prefix repro2
iqtree3 -s aa_example.phy -m LG+G4 -te repro1.treefile -T 1 --seed 1 --prefix repro3
```
ModelFinder scored its one candidate at −7412.507984 (`repro1.model.gz`) and printed "Best-fit model: LG+G4";
the same run's final tree reports −7301.8799. On that tree the typed vector gives −7412.5076 (`repro2`) and LG's
own frequencies −7301.8799 (`repro3`): within one run, the model selected and the model used differ by 110.6
log-likelihood units. `-m MF` (selection only) printed the same name and, for one alignment, wrote no
`best_model.nex`.

**At a target, on partitioned data** (turtle).
- Selection is at π*: `-mset LG,WAG,JTT -mfreq "F{π*}"` and `-mdef pistar.nex -mfreq FPISTAR` both ran under
  `-p -m MFP` and `-S`, testing frequency-free names only (`JTT+G4`, `LG+I`, ...), with no `+F` or `+FO`
  variant, and gave the same scores. On locus ENSGALG00000010671, `JTT+G4` scored −2300.181268 against
  −2308.004679 in the S6 probe's plain run `s1p` (same data and seed; its fast initial tree search printed the
  same likelihoods), `LG+G4` −2323.964146 against −2333.177277.
- The run then drops it: `best_scheme.nex` and `best_model.nex` name `JTT+G4`, `JTT+I+R2`. On locus
  ENSGALG00000016122, ModelFinder with the one candidate `LG+F{π*}+G4` ended at −932.3427 (α 0.4234); on its
  tree `-m "LG+F{π*}+G4"` gave −931.3366 (α 0.4341) and `-m LG+G4` −932.3427 (α 0.4232). The `-p` run's final
  −5037.9842 and the `-S` run's −4959.9573 equal refits of their own `best_model.nex` on their own trees
  (`r_p_plain`, `r_S_plain`).
- Inserting `+F{π*}` after each matrix name in those files restores it: they parse and give −5021.8542 and
  −4942.1427 (`r_p_pi2`, `r_S_pi2`; the first attempts, `r_p_pi` and `r_S_pi`, failed on the agent's `sed`
  delimiter, exit 2).

**What a training run takes from it.** In IQ-TREE's documented recipe (`AA_MODEL_INFERENCE.md` section 8) the
joint step reads the first command's `best_model.nex` and tree, keeps the topology and the rate-heterogeneity
values written in braces, and re-estimates the matrix, partition rates and branch lengths (observed in the NQC
block run and the S6 probe: every α, `+I` and `+R` value unchanged to six digits through NONREV's and NQC's
joint fits). With a typed vector in the first command, the rate models are chosen at the vector, but the
topology, the starting branch lengths and the fixed rate values all come from fits at the matrix's own
frequencies. A partition file whose rate models carry no values (`LG+G4`, as SIM-2's Level 2 writes) takes only
the choice of rate model, which is made at the vector. How much the jointly estimated matrix moves was not
measured.

**Reach.** Every ModelFinder run whose protein candidates carry a typed vector: by `-mfreq`, or by `+F{...}`
inside an `-mset` name (the same rename, by reading; not run). Not reached: a model named with `-m` or
`--model-joint` (the vector stays, `repro2`), protein `+F`, `+FO` and `+FQ` (their names keep the suffix), and
NQC, which refuses ModelFinder. Not run: `-m TEST`, `+MERGE`, a checkpoint resume, DNA (whose name prints `+FU`
without the vector, by reading `freqTypeString`).

**Where a change could go.** ModelFinder could keep the candidate's own string when it carries a vector, instead
of renaming it from the fitted model (`CandidateModel::evaluate`), which would carry the vector to the final
model and `best_model.nex` and leave the report's frequency line as it is. Or a protein model could record that
its vector was typed, which `FREQ_USER_DEFINED` alone cannot tell, so that its name and report print it; that
reaches every place that rebuilds a model from its name, and changes the printed name of every such model.

Anchors: `getStateFreqs`; the suffix loop of `CandidateModelSet::generate`; `CandidateModel::evaluate`'s rename; `runModelFinder`'s `aln->model_name` from the best model; `freqTypeString`
and `ModelMarkov::getName`; `ModelProtein::init`'s frequency type.

## Q25

Published method, 2026-12-06, read (no run). Sources:
- QMaker, Minh et al. 2021 (doi:10.1093/sysbio/syab010, PMC8357343), and nQMaker, Dang et al. 2022
  (doi:10.1093/sysbio/syac007, PMC9366462): full text from PubMed Central, the step lists read and the text
  searched for "0.999", "iteration", "converge", "round", "repeat" and "loop"; supplementary files not read.
- QMaker's figshare deposit, doi:10.6084/m9.figshare.9768101 (version 12, published 2020-12-24): file list from
  figshare's API; three files downloaded, checked against its MD5s and not kept: `Table S1 (Correlations).docx`
  (`f9139c64...`), `Matrices-normalized.zip` (`0fa03b10...`), `sample_training_10alignments.zip` (`5d5a1f63...`).
- nQMaker's Dryad deposit, doi:10.5061/dryad.3tx95x6hx: file list from Dryad's API (version 167087) and its README.

**The papers.** QMaker's step 4: "let ρ be the Pearson correlation coefficient between Q^BEST and Q^NEW. If
ρ > 0.999, report Q^NEW as the best replacement matrix for the database D and stop. Otherwise, go to Step 5",
whose step 5 sets Q^BEST := Q^NEW, adds Q^NEW to the candidates and returns to step 2; its Figure 1 legend
agrees. nQMaker's step 4: "Assign Q^BEST := Q^NEW. If the Pearson correlation coefficient between Q^BEST and
Q^NEW is less than 0.999, add Q^BEST to the set of candidate matrices Q, repeat from step 2. Otherwise, return
Q^BEST as the final matrix", which, read literally, compares Q^NEW with itself and stops after one pass;
QMaker's order, compare then assign, is presumably meant. nQMaker: "Experiments on large data sets show that the
estimation process usually stops after three iterations." Neither paper gives a round count or a final
correlation per data set. QMaker's run times: Q.LG about 28 h on 36 cores; the clade matrices 68 h (plant) to
385 h (insect) on 15 cores.

**The deposits.** QMaker's `Table S1 (Correlations)` holds correlations (×1000) between the six new matrices and
20 existing ones, frequencies above the diagonal and exchangeabilities below, none between rounds;
`Matrices-normalized.zip` holds the six Q.* matrices and Q.LG; `sample_training_10alignments.zip` holds ten
alignments, a README and `QMaker.py` (dated 2020-11-01). `QMaker.py` takes the number of rounds as an argument
(usage `nIterations(3)`), computes no correlation and fits `GTR20+FO` only. Round 1 runs `-S folder -m MFP -mset
<matrices> -cmax 4`, then `--model-joint GTR20+FO --init-model LG` on its trees. Each later round runs ModelFinder
on each alignment over two candidates, the previous round's matrix and that alignment's previous choice, writes
the partition file and trees itself, and refits from `--init-model` the previous matrix. nQMaker's deposit lists
`05_clades.zip`, `ASTRAL_trees.zip`, `matrices_for_pca.zip` (38,842 bytes; README: "matrices to produce the PCA
figure"), `non_reversible_matrices.zip` (README: the six NQ.* matrices), `Pfam_datasets.zip` and `README.txt`; no
driver. Not checked: `matrices_for_pca.zip`, which needs a browser download (Dryad refuses scripts); matrices of
successive rounds in it would show the rule by their correlations.

**Why a rerun would not settle it** (reasoning, not tested). The two rules give the same matrix whenever the
correlation first exceeds 0.999 at the round a fixed count stops at, the usual case by nQMaker's account, and
the published matrix does not record the count. A rerun on IQ-TREE 3 would differ from the original runs (an
earlier IQ-TREE, ModelFinder's 2024 changes behind questions 21 and 22, seeds, fits stopping short as under risk
24) by an amount not measured, plausibly more than one round changes a matrix once ρ > 0.999, so it could not
place a published matrix at a round. Cost, by QMaker's times: 68 to 385 h on 15 cores per clade matrix.

## Q26

Upstream finding, 2026-12-07, unmodified v3.1.4 binary (`~/iqtree3-baseline/iqtree3`, `9a72950b`) and its frozen
sanitizer build (`~/iqtree3-baseline-asan/iqtree3`, `323dce82`); exploratory, in
`~/iqtree3-runs/computetrans/20261208T052431Z-b18324ed-nonrev-pmsf/` (scripts `ct_check*.sh` and the gdb scripts
`ct_gdb.py`, `ct_count.py` kept there, every step and result in `steps.txt`). Data: `example/aa_example.phy`,
`-T 1 --seed 1`. A guide tree from `-m LG+G4`, then IQ-TREE's PMSF step, `-m LG+C10+G4 -ft guide.treefile -te
guide.treefile`, wrote `pmsf.sitefreq` (697 sites, 407 distinct vectors).
- `-m NONREV+G4 -fs pmsf.sitefreq` printed NONREV's two overfitting warnings 407 times, once per site model,
  then aborted with "free(): invalid next size (normal)" (exit 134); under gdb, after the first model, with
  "malloc(): unaligned tcache chunk detected" in `ModelMarkov::decomposeRateMatrixNonrev`, called from
  `ModelMarkov::init`. The sanitizer binary stopped at the first model with a heap-buffer-overflow: a 3,040-byte
  write (380 doubles) by `ModelMarkov::getRateMatrix`, called from `ModelFactory::ModelFactory`, into a
  1,520-byte block (190) allocated in the same constructor. Read in source:
  the site-specific branch sizes its `rates` buffer by the `ModelSet`'s `getNumRateEntries()`, then copies the
  first site model's rate matrix into it; that the set reports the reversible count was not traced.
- `-m LG+G4 -fs pmsf.sitefreq` ran (exit 0, −6667.017).
- The same LG run with `-lk x86` stopped at address 0, called from `PhyloTree::computeLikelihood` during the
  first model optimization (gdb). Not investigated.
- Read in source, for what would follow the setup: pairwise ML distances (`AlignmentPairwise::computeFuncDerv`)
  with a site-specific model call `ModelSet::computeTrans`, which at vector size above 1 uses the set's joined
  eigen arrays as real values and at vector size 1 calls each site model's `ModelMarkov::computeTrans` with
  derivatives, which has no non-reversible branch. In the LG run (AVX kernel) gdb counted 951 calls of
  `computeFuncDerv`, 274,276 of `ModelSet::computeTrans` and none of `ModelMarkov`'s. Whether the site-specific
  likelihood kernels support a non-reversible model was not examined.

Anchors: `ModelFactory`'s site-specific frequency branch (the `rates` buffer, `getRateMatrix`, `joinEigenMemory`);
`ModelSet::computeTrans`; `ModelMarkov::computeTrans` with derivatives; `AlignmentPairwise::computeFuncDerv`.

## Risk 23

Reported by the S3 plan's review, not verified: resuming an `-S` tree search with `+I+G` may
restore stale top-level model keys, for every model, because per-partition refits during the
search save to the top level (the model re-optimization in `IQTree::doNNISearch`) and the resumed
process keeps `opt_gammai` on, so the `+I+G` starts restore from a copy of the checkpoint
(`ModelFactory::optimizeParametersGammaInvar`; anchors in `CODE_PLAN.md` section 5). Outside S3's
validation paths, which use `-te`.

## Risk 24

Fits stop short of their peaks under IQ-TREE's stopping rules, for every model. `dfpmin` tests
its gradient relative to the log-likelihood with gtol fixed at 1e-4 and starts each call with no
curvature memory; the round loops stop at a gain below `-me` (0.01; ten times that under `-S`)
or at a cap (10 rounds under `-S`, 99 under `-p` and `-q`). On turtle's `-q` warm start each
round was one step gaining about 0.01, so where a fit stops is close to chance; NONREV's turtle
`-S` Level 1 fit hit its cap still gaining 3.5 per round (maintainer question 7). Comparing two
fits' scores (box against wide, NQC against NONREV, D08's arms) therefore needs a convergence
protocol. IQ-TREE's optimizer stays unchanged (decision 009). S3c's first part: NQC's endpoints
lie 0.77 to 4.2 below the converged peaks at default settings and 0.67 to 2.5 after 300 relaxed
rounds, more than the box costs; its later rounds average 724 evaluations, one step each. S3c's
profiling: NONREV's `-S` fits all ended at the 10-round cap, NQC's 10-set `-q` and `-p` fits at
the 99-round cap, so time per fit mostly follows where fits stop (NQC to NONREV 0.26 to 1.09)
while time per evaluation is equal.

SIM-1's pilot, measured while planning SIM-2 on 2026-11-19 (exploratory; commands in
`docs/agent/archive/SIM2_plan_2026-11-19.md`). An NQC Level 1 `-q` fit of 100 simulated genes (52 taxa,
NQ.bird truth), capped at 20 linked rounds (`-nparam 21`), still gained 1.06 in its last round. The
oracle evaluates the same objective and re-scored the accepted endpoint exactly (−852797.834). From that
endpoint, its L-BFGS-B with analytic gradients rose 90.2 in 90 iterations (20 minutes) and was still
rising. The capped fit's training lnL exceeded the true matrix's by 42.6 against 132.8 after the climb,
and Ĉ moved from 0.0610 to 0.0592 (truth 0.0577). At 30 genes the climb rose 15.6 in 124 iterations.
This is NONREV's process at scale, which bears on maintainer question 7.

SIM-2 measured it for every NQC fit (decision 039; confirmatory `analysis.md` of
`~/iqtree3-runs/sim2/20261128T211700Z-5ac0dbd1-analyze/`, "What stopping costs"). In cell A (52 taxa, Level
1 `-q`, 20-round cap) the oracle's climb from IQ-TREE's endpoint gained 48.5 to 394.6 in training lnL (cell
means, 30 to 1000 genes), and moved Ĉ by −0.0017 to −0.0036 at 100 and 300 genes. In cell H (300 genes,
one replicate a truth) IQ-TREE at its default rounds (no `-nparam`) gained 51 to 85 over the capped fit and
still ended 118 to 525 below the climb's endpoint, so the 20-round cap is not what stops it short. Whether this
becomes a maintainer question is Peter's choice (PLAN.md, next step).

Anchors: `dfpmin`'s scaled-gradient stop; the round loops, `modelEps` and the round counts.
