# AI disclosure

Record of substantive contributions by AI tools to this repository, kept so that the Methods or
Acknowledgements section of any resulting manuscript, and its cover letter, can state them
accurately. Newest first.

One entry per milestone (a finished slice, or a manuscript draft), summarized from git history,
in which commits made with an AI agent carry a `Co-Authored-By: Claude` line. Entries record the
tool and model version, what it did, and which files or sections it touched, in at most 15
lines: tool and model, operator, up to five "what it did" bullets, files touched.
No AI-generated scientific claim, numerical result, or citation in this project has been accepted
without human verification against source.

## 2026-12-03: CR milestone, NQC's code consolidated on `nqc-consolidate` (sessions A to C; D on 2026-12-05)

**Tool:** Claude Code (VS Code extension). **Model:** Claude Opus 5.5, model id `claude-opus-5-5`
(commit trailers). **Operator:** Peter Goodman.

**What it did.**
- **Review and plan.** It wrote the reuse review (three fresh reviewers) and the CR plan; the operator chose the tier,
  the side branch, the message and help fixes, the comment rule and the unit tests' retirement.
- **Code.** On the side branch it made tier A's changes A1 to A9 to NQC's C++ (reuse of IQ-TREE's routines, the chart
  joined to NQC's files, comments in IQ-TREE's style) and the message commit, and retired the C++ unit tests.
- **Tooling and records.** It wrote `equivalence.py`, its tests and case `entry-points`, fixed two of its bugs (operator
  approved), and wrote the plan records, the equivalence records and this entry.
- **Validation and delivery.** It compared each commit with the gate binary, ran the unit tests and a fresh subagent's
  code review, and from a clean commit the recorded comparison, regression, tests and sanitizer run; it made the
  maintainers' code-only branch `nqc-review` on upstream's `master` and compared its build the same way.

**Files touched.** `model/modelnonrevfixedeq.{h,cpp}`, `model/{CMakeLists.txt,partitionmodel.cpp,CLAUDE.md}`,
`utils/tools.cpp`; deleted `model/{fixedeqchart.{h,cpp},linkedmodelhooks.h}` and the `unittest/` C++ project;
`test_scripts/fixedeq/` (`nqc/`, `tests/`, `unittests/` removed); `.github/workflows/fixedeq.yaml`; `CLAUDE.md`;
`docs/agent/` records; the branch `nqc-review`.

## 2026-11-29: SIM-2 milestone, simulation study (gate G6 in part)

**Tool:** Claude Code (VS Code extension). **Model:** Claude Opus 5.5, model id `claude-opus-5-5`
(commit trailers). **Operator:** Peter Goodman.

**What it did.**
- **Plan.** It planned SIM-2 and, after round 1's GTR20 arm failed, a seeded GTR20 arm, each with a fresh
  review; the operator chose every input, the stall rule and caps, p and the ceiling row's status.
- **Code.** It wrote the oracle's stage B climb and simulation additions, the two studies' drivers and sbatch
  scripts, CLOAK's curve driver, and the analysis with its figures, with their tests.
- **Cluster.** Under UA's agentic AI policy it never connected to Puma: it wrote the scripts and runbooks, and
  the operator submitted, watched and downloaded every job.
- **Validation.** It ran the laptop calibrations, smoke runs and checks (the stage B calibration, first smoke run and checks
  from development trees, as recorded), the confirmatory analysis from a clean commit, and an audit by four fresh subagents.
- **Records.** It wrote the plan records and decisions, the gate record and this entry.

**Files touched.** `test_scripts/fixedeq/`: `oracle/{simulate,nqc,optimize}.py`, `sim/` (drivers, `slurm/`,
`masking/`, `fixtures/`), `explore/`, `tests/`, `environment.{yml,lock.txt}`; `.github/workflows/fixedeq.yaml`;
`CLAUDE.md`; `docs/agent/` records.

## 2026-11-18: SIM-1 milestone, simulation support (gate G5's simulation part, G6 in part)

**Tool:** Claude Code (VS Code extension). **Model:** Claude Opus 5.5, model id `claude-opus-5-5`
(commit trailers). **Operator:** Peter Goodman.

**What it did.**
- **Plan.** It planned SIM-1 with a fresh review and, at the close, gave a recommendation for each
  of SIM-2's open inputs; the operator chose the threshold, the root, the pilot's cut and every input.
- **Code.** It wrote the oracle's simulation module, the AliSim check, exact recovery and screen, the
  bird-data and scaffold driver, the pipeline and exploratory scripts, with their tests.
- **Validation.** It ran the checks, recovery, screen and pilot from clean commits under a keep-awake
  helper, counted the failures and had subagents review the code and audit the records against outputs.
- **Records.** It wrote the plan records, decisions 044 and 045, the gate record and this entry.

**Files touched.** `test_scripts/fixedeq/`: `oracle/{simulate,builtin,likelihood,flux,nqc}.py`,
`sim/` (drivers, `scaffold/`, `target.txt`), `explore/`, `tests/`; `CLAUDE.md`; `docs/agent/` records.

## 2026-11-09: S5 milestone, gate G4 as reduced by D01

**Tool:** Claude Code (VS Code extension). **Model:** Claude Opus 5.5, model id `claude-opus-5-5`
(commit trailers). **Operator:** Peter Goodman.

**What it did.**
- **Plan.** It surveyed and planned the independent reference with a fresh review; the operator
  chose the analytic gradients, the solver and both finishes, the same-peak line and the anchoring.
- **Code.** It wrote the balanced-flux reference, the analytic gradients, `lbfgsb_fit`'s analytic
  pass and its Newton finish, and the reference driver, with their tests. IQ-TREE's C++ unchanged.
- **Validation.** It ran validation and the gate from clean commits under a keep-awake helper,
  diagnosed each unmet stop with kept exploratory scripts before the operator chose a remedy, and
  had subagents review the finishes. One patch in an earlier session ran in Windows Python.
- **Records.** It wrote the plan records, the gate record with aa_example's counted failure, risk 27
  and this entry.

**Files touched.** `test_scripts/fixedeq/`: `oracle/{flux,likelihood,nqc,optimize}.py`,
`reference/reference.py`, `tests/{test_oracle_flux,test_reference}.py`,
`explore/{v3_diagnosis,z_climb_diagnosis,z_face_check}.py`; `docs/agent/` records.

## 2026-10-27: S4 milestone, gate G3 and the first release candidate

**Tool:** Claude Code (VS Code extension). **Model:** Claude Opus 5.5, 1M context, model id
`claude-opus-5-5[1m]`. **Operator:** Peter Goodman.

**What it did.**
- **Plan.** It planned S4 after three read-only surveys and an adversarial review against the
  source; the operator made ten choices, among them the stop label's test and the re-import line.
- **Code.** It wrote the export, its diagnostic and `fixedeq::firstOrderTest`, the citation and help
  changes, the oracle's mirrors and readers, and the export check cases, with their tests.
- **Validation.** It ran the gate from a clean commit under a keep-awake helper; a subagent reviewed
  the code before the gate, and its findings were fixed. Two stray commands ran a system Python on
  empty or no-op input; no project code ran.
- **Records.** It corrected decision 010's reason and a check the domain default had changed, and
  wrote the plan records, the changelog with the release audit, and this entry.

**Files touched.** `model/fixedeqchart.{h,cpp}`, `model/modelnonrevfixedeq.{h,cpp}`,
`main/phyloanalysis.cpp`, `utils/tools.cpp`, `unittest/test_fixedeqchart.cpp`, `model/CLAUDE.md`;
`test_scripts/fixedeq/`: `nqc/nqcchecks.py`, `oracle/{chart,nqc,readers}.py`, `tests/test_export.py`.

## 2026-10-26: S3c milestone

**Tool:** Claude Code (VS Code extension). **Model:** Claude Opus 5.5, 1M context, model id
`claude-opus-5-5[1m]`. **Operator:** Peter Goodman.

**What it did.**
- **Plan.** It planned the stopping study and the profiling. The operator chose the default domain,
  decision 039, and the profiling's scaled design, measurement and simulation model.
- **Code.** It wrote `explore/convergence.py`, the oracle's reference climber, the domain change in
  `utils/tools.{h,cpp}` and the oracle, and `profile/profiling.py`, with their tests.
- **Validation.** It ran each study and gate from clean commits under a keep-awake helper. Subagents
  reviewed the profiling plan and driver, and their findings were fixed before the gate.
- **Records.** It updated the plan documents, the changelog and CLAUDE.md. A stray command opened
  the Windows system Python as an empty prompt; no code ran.

**Files touched.** `utils/tools.{h,cpp}`, `unittest/test_fixedeqchart.cpp`;
`test_scripts/fixedeq/`: `explore/convergence.py`, `explore/skewed_targets.py`, `make_fixtures.py`,
`nqc/{nqcchecks,toy}.py`, `oracle/{nqc,optimize}.py`, `profile/profiling.py`,
`tests/test_{lbfgsb,profiling}.py`.

## 2026-10-23: S3b milestone

**Tool:** Claude Code (VS Code extension). **Model:** Claude Opus 5.5, 1M context, model id
`claude-opus-5-5[1m]`. **Operator:** Peter Goodman.

**What it did.**
- **Plan.** It wrote the session's commit and gate plan from the approved S3 records, with eight
  interpretations the operator approved, and asked before each long run (keep-awake helper).
- **Code.** It wrote the linked hooks and NQC's linked fits, the oracle's linked objective, the
  two-partition data and the check driver's linked cases.
- **Validation.** A subagent reviewed the code before the gate. The gate failed three driver
  checks (two outdated refusals; one run stopped by an upstream sanitizer bug it reproduced on
  unmodified code); the operator chose the fixes and a rerun of those cases.
- **Records.** It updated the plan documents, the changelog and both CLAUDE.md files, and
  corrected a wrong S3a-close record. In chat it overstated the gate's pause as 43 min (about 9).

**Files touched.** `model/`: `linkedmodelhooks.h`, `CMakeLists.txt`, `partitionmodel.{h,cpp}`,
`modelnonrevfixedeq.{h,cpp}`; `test_scripts/fixedeq/`: `oracle/nqc.py`, `nqc/nqcchecks.py`,
`nqc/toy.py`, `nqc/twopart.py`, `probes/probes.py`, `tests/test_oracle_nqc.py`.

## 2026-10-22: S3a milestone

**Tool:** Claude Code (VS Code extension). **Model:** Claude Opus 5.5, 1M context, model id
`claude-opus-5-5[1m]`. **Operator:** Peter Goodman.

**What it did.**
- **Plan.** It wrote the session's commit and gate plan from the approved S3 records, and asked
  the operator before each long run (keep-awake helper).
- **Code.** It wrote the S3a C++ in the NQC class and one call in `main/phyloanalysis.cpp`, the
  oracle's FreeRate port, and the check driver's S3a cases.
- **Validation.** A subagent reviewed the code before the gate; it fixed the findings, ran the
  gate from a clean tree. Two of its commit messages miscount development checks (corrected in
  `17737325` and the changelog).
- **Records.** It updated the plan documents, the changelog and both CLAUDE.md files.

**Files touched.** `model/modelnonrevfixedeq.{h,cpp}`, `main/phyloanalysis.cpp`;
`test_scripts/fixedeq/`: `oracle/likelihood.py`, `oracle/nqc.py`, `nqc/nqcchecks.py`,
`nqc/fitrecords.py`, `probes/probes.py`, `tests/test_oracle_likelihood.py`.

## 2026-10-22: S2 milestone

**Tool:** Claude Code (VS Code extension).
**Model:** Claude Opus 5.5, 1M context, model id `claude-opus-5-5[1m]`.
**Operator:** Peter Goodman.

**What it did.**
- **Plan.**
  - It drafted the S2 plan. A review of the plan found the rooting defect behind decision 031,
    and the operator approved the plan as decisions 030 to 034.
  - After the gate, it checked the slice's records against the gate outputs and the code.
  - It had a subagent review the close-out plan, and recorded the operator's choices as
    decision 035.
- **Code.** It wrote:
  - the NQC class `model/modelnonrevfixedeq.{h,cpp}` and its hooks in shared IQ-TREE files;
  - the oracle's NQC objective, the toy problem and its calibration;
  - the S2 check driver, the sanitizer driver's NQC step and the CI NQC job.
- **Validation.**
  - It ran the gate from a clean tree.
  - Standby froze the sanitizer step; it reran that step with a keep-awake helper.
  - It recorded corrections to values its own check driver had reported.
- **Records.** It updated the plan documents, the decisions, the changelog and both CLAUDE.md
  files.

**Files touched.**
- New: `model/modelnonrevfixedeq.h` and `model/modelnonrevfixedeq.cpp`.
- Changed shared IQ-TREE files: `model/CMakeLists.txt`, `model/modelmixture.cpp`,
  `model/modelprotein.h`, `model/modelprotein.cpp`, `utils/tools.h` and `utils/tools.cpp`.
- New in `test_scripts/fixedeq/`: `oracle/nqc.py`, `nqc/nqcchecks.py`, `nqc/toy.py`,
  `explore/toy_calibration.py` and `tests/test_oracle_nqc.py`.
- Changed: `test_scripts/fixedeq/oracle/likelihood.py`, `test_scripts/fixedeq/sanitizer/sanitize.py`,
  `test_scripts/fixedeq/tests/test_sanitize.py` and `.github/workflows/fixedeq.yaml`.
- `docs/agent/DECISIONS.md` (entries 030 to 035), `docs/agent/CODE_PLAN.md`, `docs/agent/PLAN.md`,
  `CLAUDE.md`, `model/CLAUDE.md`, `CHANGELOG.md`, and this file.

## 2026-10-19 (seventh session): S1 milestone

**Tool:** Claude Code (VS Code extension).
**Model:** Claude Opus 5.5, 1M context, model id `claude-opus-5-5[1m]`.
**Operator:** Peter Goodman.

**What it did.**
- **Explanation and plan.**
  - It explained the goal of slice S1 to the operator.
  - It drafted the S1 plan and had a subagent review it against the plan documents and the
    code. It revised the plan, and the operator approved it.
- **Code.** It wrote:
  - the C++ module `model/fixedeqchart.{h,cpp}`;
  - its googletest project `unittest/`;
  - the fixture generator, with the oracle's κ function;
  - the unit-test driver and two driver tests;
  - the fork workflow.
- **Validation.**
  - It generated the fixtures from a clean tree.
  - It ran both unit-test variants and the Python suite, and recorded the gate.
  - Two test assertions that rested on a false claim of its own failed. It reported them and
    corrected them with the operator's approval.
- **Records.** It updated the plan documents and the changelog.

**Files touched.**
- New: `model/fixedeqchart.h`, `model/fixedeqchart.cpp`, and `.github/workflows/fixedeq.yaml`.
- New: `unittest/` (`CMakeLists.txt`, `test_fixedeqchart.cpp`, `.gitattributes`, `fixtures/`).
- New in `test_scripts/fixedeq/`: `make_fixtures.py`, `unittests/unittests.py`,
  `tests/test_make_fixtures.py` and `tests/test_unittests.py`.
- Changed: `test_scripts/fixedeq/oracle/chart.py` (`nu_condition`).
- `docs/agent/CODE_PLAN.md`: sections 1.1, 2.1, 2.2, 3.1, 3.2, 3.6, 3.7, 4 and 5.
- `docs/agent/PLAN.md`: status, change map, risk 20, current state, next step.
- `CHANGELOG.md`, and this file.

No file that the IQ-TREE binary compiles was changed; the new module enters the build in S2.

## 2026-10-07 (sixth session, continued)

**Tool:** Claude Code (VS Code extension).
**Model:** Claude Opus 5.5, 1M context, model id `claude-opus-5-5[1m]`.
**Operator:** Peter Goodman.

**What it did.**
- **Comparison.** It compared the operator's statement of the project goal, and his two slide
  decks, with the plan and decisions. It reported where they agreed, where the plan went beyond
  the goal, and where it deferred part of it, checking two points in IQ-TREE source.
- **Records.** It recorded the operator's choices as decisions 028 and 029, updated the plan
  documents and two strings of the manifest generator, and regenerated the G0 manifest.

**Files touched.**
- `docs/agent/DECISIONS.md`: entries 028 and 029, the status preamble, and entry 009's status
  line.
- `docs/agent/PLAN.md`.
- `docs/agent/CODE_PLAN.md`: sections 1.1, 1.2, 2.1, 2.2, 3.1 and 3.2.
- `test_scripts/fixedeq/manifest/manifest.py`, and `g0_manifest.{json,md}` (regenerated).
- `CHANGELOG.md`, and this file.

No IQ-TREE source file was changed.

## 2026-10-07 (sixth session)

**Tool:** Claude Code (VS Code extension).
**Model:** Claude Opus 5.5, 1M context, model id `claude-opus-5-5[1m]`.
**Operator:** Peter Goodman.

**What it did.**
- **Review.** At the operator's request it reviewed whether slice S0 was complete, and listed the
  gaps in its records.
- **Commits.** With the operator's approval it committed the fifth session's work and registered
  the operator's slide decks.
- **Kept evidence.** It reran the exploratory measurement behind decisions 026 and 027 from a clean
  tree and kept the output; every recorded number reproduced.
- **Manifest.** It extended the G0 manifest generator to record decisions 026 and 027, the
  incumbent's placement and the frozen sanitizer binary, added one test, and regenerated the
  manifest.

**Files touched.** `docs/agent/design/README.md` (slide-deck section, a note on one citation),
`docs/agent/CODE_PLAN.md` (one table row), `docs/agent/PLAN.md` (labels line, status, current
state), `test_scripts/fixedeq/manifest/manifest.py`, `test_scripts/fixedeq/tests/test_manifest.py`,
`test_scripts/fixedeq/manifest/g0_manifest.{json,md}` (regenerated), `CHANGELOG.md`, and this file.
No IQ-TREE source file was changed.

## 2026-10-05 (fifth session)

**Tool:** Claude Code (VS Code extension).
**Model:** Claude Opus 5.5, 1M context, model id `claude-opus-5-5[1m]`.
**Operator:** Peter Goodman.

**What it did.**
- **Audit.** At the operator's request it audited slice S0's completion. It reran the oracle's
  tests, the 16 differential cases and all 12 regression runs, checked the binaries' checksums,
  the environment lock and the raw outputs, and read risk 20's source.
- **Sanitizer binary.** It froze the unmodified sanitizer binary at `~/iqtree3-baseline-asan/`,
  outside the repository.
- **Measurement and decisions.** It explained the compiled pass lines, the coordinate domain and
  the start margin, measured the numbers behind them in an exploratory script, and recorded the
  operator's choices as decisions 026 and 027. One recommendation (a start margin of 1.0) was
  withdrawn when the operator set the principle that IQ-TREE's behaviour changes only where the
  constraint requires it.

**Files touched.** `docs/agent/DECISIONS.md` (entries 026 and 027, the status preamble, and entry
007's status line), `docs/agent/PLAN.md`, `docs/agent/CODE_PLAN.md` (sections 1.1, 2.1, 2.2 and
3.2), `CLAUDE.md` (sanitizer bullet), `CHANGELOG.md`, and the new
`test_scripts/fixedeq/explore/thresholds.py`. No IQ-TREE source file was changed.

## 2026-10-04 to 2026-10-05 (fourth session)

**Tool:** Claude Code (VS Code extension).
**Model:** Claude Opus 5.5, 1M context, model id `claude-opus-5-5[1m]`.
**Operator:** Peter Goodman.

**What it did.** On a plan the operator approved, the agent finished slice S0.
- **Decisions.** It recorded the operator's choices as decisions 022 to 025: the sanitizer build
  type, the test target, the Level 1 flags, and the GTR20 incumbent route.
- **Correction.** It corrected a precision statement in the planning and reference documents.
- **Probe driver.** It wrote a driver for the S0 runtime probes (`test_scripts/fixedeq/probes/`),
  with source-predicted outcomes and tests. It ran the driver on the frozen unmodified binary,
  revised probe (g) after its dry run found a bug and a stale model checkpoint, and recorded the
  run from a clean tree. One prediction did not hold and was reported as written.
- **Sanitizer driver.** It wrote a sanitizer build and run driver (`test_scripts/fixedeq/sanitizer/`)
  with tests. It built the unmodified code with AddressSanitizer and UndefinedBehaviorSanitizer,
  measured a slowdown of about 20 times, and ran the set the operator chose. The one upstream
  finding was recorded and not fixed.
- **Manifest.** It wrote the G0 manifest generator (`test_scripts/fixedeq/manifest/`) with tests,
  and generated the manifest.
- **Diagnosis.** It diagnosed an apparent 10-hour stall as Windows Modern Standby pausing WSL.

**Files touched.** `docs/agent/DECISIONS.md`, `docs/agent/PLAN.md`, `docs/agent/CODE_PLAN.md`,
`docs/agent/ARCHITECTURE.md` (sections 6, 11 and 12), `docs/agent/AA_MODEL_INFERENCE.md` (sections
2.3 and 14), `CLAUDE.md` (Commands), `CHANGELOG.md`, and new files under
`test_scripts/fixedeq/probes/`, `sanitizer/`, `manifest/` and `tests/`. No IQ-TREE source file was
changed.

## 2026-10-04 (third session)

**Tool:** Claude Code (VS Code extension).
**Model:** Claude Opus 5.5, 1M context, model id `claude-opus-5-5[1m]`.
**Operator:** Peter Goodman.

**What it did.** On a plan the operator approved, implemented decision 018 in the S0 regression
driver (the comparison rule for run 11 and the added run 12), wrote tests for it, recorded run 12
five times from the frozen unmodified binary, and wrote run 12's baseline to its own file without
changing the existing baseline. Then, on the operator's choice, recorded decision 019, wrote a
driver that reruns the three design scripts from fingerprint-checked copies outside the
repository and compares 133 values transcribed from the design documents, with tests, and ran
it. Twenty-four values were not reproduced, which were reported to the operator without
investigation. On the operator's acceptance of the rerun as the reproduced record, recorded
decision 020. Then, on an oracle plan the operator approved, recorded decision 021 (the oracle's
test thresholds) and corrected PLAN.md's description of IQ-TREE's frequency floor. It then wrote
the oracle in pieces: piece A is the chart core (`test_scripts/fixedeq/oracle/cases.py`,
`chart.py`, `t3.py`, `builtin.py`, with tests `test_oracle_chart.py`, `test_oracle_t3.py` and
`test_oracle_documented.py`). Piece B is the port of IQ-TREE's optimizer and the derivative rules
(`oracle/optimize.py`, `tests/test_oracle_optimize.py`). Piece C is the rooted likelihood with
IQ-TREE's conventions (`oracle/readers.py`, `gamma.py`, `likelihood.py`,
`tests/test_oracle_likelihood.py`). Piece D is a driver that compares the oracle's log-likelihood
with the unmodified IQ-TREE binary's in 16 cases (`test_scripts/fixedeq/differential/differential.py`);
it ran the frozen binary, and every reported likelihood comes from that run's output. Piece E is
the port of IQ-TREE's frequency estimator and the target parser (`oracle/target.py`,
`tests/test_oracle_target.py`), checked against the frequencies the baseline runs printed.

**Verification.** At the end of the session, the 147 tests in `test_scripts/fixedeq/tests/`
passed in the project environment. The oracle's ports were written from IQ-TREE source read in
this session. Its likelihood agreed with the unmodified binary to within rounding error in 16
cases, and its estimator reproduced the printed frequencies. The tests' thresholds were fixed
(decision 021) before the tests were written. The new regression rule was checked on the five
recorded run 11 repeats (failing before the change, passing after). Every log-likelihood and count reported was produced by the
regression driver from IQ-TREE's output files, and every rerun value by the design scripts
themselves, compared by the rerun driver. The transcription of the 133 documented values was
done by the tool and has not been checked by the operator. IQ-TREE was run only from the
unmodified binary; no source code was changed.

**Files created.** `test_scripts/fixedeq/regression/baseline/run12/baseline.json` and
`baseline.md` (written by the driver), `test_scripts/fixedeq/design_rerun.py`,
`test_scripts/fixedeq/tests/test_design_rerun.py`, `test_scripts/fixedeq/oracle/` (`__init__.py`,
`cases.py`, `chart.py`, `t3.py`, `builtin.py`, `optimize.py`, `readers.py`, `gamma.py`,
`likelihood.py`, `target.py`), `test_scripts/fixedeq/differential/differential.py`, and the tests
`test_oracle_chart.py`, `test_oracle_t3.py`, `test_oracle_documented.py`,
`test_oracle_optimize.py`, `test_oracle_likelihood.py`, `test_oracle_target.py`.

**Files modified.** `test_scripts/fixedeq/regression/regress.py`,
`test_scripts/fixedeq/tests/test_regress.py`, `docs/agent/DECISIONS.md`, `docs/agent/CODE_PLAN.md`,
`docs/agent/PLAN.md`, `CLAUDE.md`, `CHANGELOG.md`, `AI_DISCLOSURE.md`.

**Source code modified.** None.

## 2026-10-03 (second session)

**Tool:** Claude Code (VS Code extension).
**Model:** Claude Opus 5.5, 1M context, model id `claude-opus-5-5[1m]`.
**Operator:** Peter Goodman.

**What it did.** Explained the plan, its open items and slice S0 in chat. On the operator's three
choices, recorded decisions 016 (root policy for S0 to S4) and 017 (the oracle's port of IQ-TREE's
optimizer), added two S0 probes and four risks to the planning documents, and committed the
documentation work of the three preceding sessions unchanged. Wrote the conda environment file
for the oracle and created the environment in WSL, with its lock file. Then, on a plan the
operator approved, wrote the S0 regression driver and its tests, froze the unmodified IQ-TREE
binary, ran the 11 baseline runs (twice, and run 11 five times) and wrote the baseline summary.
Finally, on the operator's choice, recorded decision 018 (the comparison rule for run 11 and an
added run 12), audited the record for a handoff, and added the test setup's facts to
`CLAUDE.md`.

**Verification.** Every source anchor cited in the new text was read in this session at HEAD
`4c5f061f`. The package versions reported were printed by the created environment. Every
log-likelihood and count reported was produced by the driver from IQ-TREE's output files; the
driver's tests passed, and a dry run reproduced two values from the 2026-09-23 smoke tests. IQ-TREE
was run only from the unmodified binary; no source code was changed.

**Files created.** `test_scripts/fixedeq/environment.yml`, `test_scripts/fixedeq/environment.lock.txt`
(written by conda), `test_scripts/fixedeq/.gitattributes`, `test_scripts/fixedeq/.gitignore`,
`test_scripts/fixedeq/regression/regress.py`, `test_scripts/fixedeq/tests/test_regress.py`,
`test_scripts/fixedeq/regression/baseline/baseline.json` and `baseline.md` (written by the driver).

**Files modified.** `docs/agent/DECISIONS.md`, `docs/agent/CODE_PLAN.md`, `docs/agent/PLAN.md`,
`CLAUDE.md`, `CHANGELOG.md`, `AI_DISCLOSURE.md`.

**Source code modified.** None.

## 2026-10-03

**Tool:** Claude Code (VS Code extension).
**Model:** Claude Opus 5.5, 1M context, model id `claude-opus-5-5[1m]`.
**Operator:** Peter Goodman.

**What it did.** Compared three placements of the coordinate-to-matrix build against the source,
recommended one, and on the operator's decision recorded it as programming decision 015, which
supersedes decision 004, with the matching updates to the plan and code plan. Explained C++
overriding and the nQ inference call path in chat.

**Verification.** Every source anchor cited was read in this session at HEAD `4c5f061f`. Only
read-only commands were run. IQ-TREE was not built or run, and no numerical result was produced.

**Files modified.** `docs/agent/DECISIONS.md`, `docs/agent/PLAN.md`, `docs/agent/CODE_PLAN.md`,
`CHANGELOG.md`, `AI_DISCLOSURE.md`.

**Source code modified.** None.

## 2026-10-01

**Tool:** Claude Code (VS Code extension).
**Model:** Claude Opus 5.5, 1M context, model id `claude-opus-5-5[1m]`.
**Operator:** Peter Goodman.

**What it did.** Mapped the functions and advice from the operator's notes of a meeting with the
IQ-TREE maintainers to the source, compared them with the approved plan, and recorded the
comparison and three new risks (a transition-matrix method switch as a continuity source,
whether decision 004 is still needed, and the deferred optimizer edit of S5).

**Verification.** Every source anchor cited was read in this session at HEAD `4c5f061f`. Only
read-only commands were run. IQ-TREE was not built or run, and no numerical result was produced.

**Files modified.** `CHANGELOG.md`, `docs/agent/PLAN.md`, `AI_DISCLOSURE.md`.

**Source code modified.** None.

## 2026-09-23 (second session)

**Tool:** Claude Code (VS Code extension).
**Model:** Claude Opus 5.5, 1M context, model id `claude-opus-5-5[1m]`, with one read-only search
subagent that stalled and contributed nothing.
**Operator:** Peter Goodman.

**What it did.** Wrote the project's code plan from the design documents and a reading of the
IQ-TREE source: the completed `docs/agent/PLAN.md`; a new companion, `docs/agent/CODE_PLAN.md`
(change map, class specification, test specification, per-slice lists, source anchors); and
thirteen programming decisions, entries 002 to 014 in `docs/agent/DECISIONS.md`, each with its
options, trade-offs and recommendation, all approved by the operator. Drafted the plan's
scientific motivation and success criteria for the operator's confirmation. Added to `CLAUDE.md`,
on the operator's instruction, the rule that agents never contact the IQ-TREE maintainers, and
added the companion document to its reading order. Later in the session, on the operator's
instruction, applied five minimal corrections of fact to the reference documents: a nonexistent
option name, two stale statements that the build had not been run, a missing Windows
qualification, and line anchors that pointed at the wrong code.

**Verification.** Every source anchor cited in the new text was read in this session in the
source at HEAD `4c5f061f`, which matches `63c330d9` outside documentation. Only read-only checks
were run (git state; conda and Python in WSL). IQ-TREE was not built or run, and no numerical
result was produced. Statements taken from documents are labelled as reported, and plan choices
as proposed.

**Files created.** `docs/agent/CODE_PLAN.md`.

**Files modified.** `docs/agent/PLAN.md`, `docs/agent/DECISIONS.md`, `CLAUDE.md`, `CHANGELOG.md`,
`AI_DISCLOSURE.md`, and, for the corrections of fact, `docs/agent/ARCHITECTURE.md`,
`docs/agent/AA_MODEL_INFERENCE.md` and `docs/agent/FILE_INDEX.md`.

**Source code modified.** None.

## 2026-09-23

**Tool:** Claude Code (VS Code extension).
**Model:** Claude Opus 5.5, 1M context, model id `claude-opus-5-5[1m]`.
**Operator:** Peter Goodman.

**What it did.** Imported three AI-generated design documents into `docs/agent/design/` without
modification, and wrote a README recording their provenance. Their authorship, as stated in the
files: `constrained_nq_plan_agent.md` was prepared by Claude, model `claude-fable-5-1`, on
2026-09-22; `project2_iqtree3_technical_plan.md` (2026-09-22) and
`project2_unified_discrepancy_synthesis.md` (2026-09-23) do not name their generating tool or
model, which is to be supplied by the operator. Recorded one programming decision and the
synthesis's ten mathematical and methodological decisions in `docs/agent/DECISIONS.md`, on the
operator's instruction. Wrote the goal section of `docs/agent/PLAN.md` from those documents.
Corrected `docs/agent/ARCHITECTURE.md`, `docs/agent/FILE_INDEX.md` and
`docs/agent/AA_MODEL_INFERENCE.md` so that they describe current code without prescribing design,
and corrected statements of fact in them against source at commit `63c330d9`. Updated the reading
order and build section of `CLAUDE.md`.

**Verification.** Every source statement added or changed was read in the source at `63c330d9`
in this session. The operator built the unmodified branch in WSL2 with the procedure now in
`CLAUDE.md`; the tool then ran smoke tests of that binary (recorded in `CHANGELOG.md`, 2026-09-23)
and confirmed from the configure output that the Release build does not define `NDEBUG`. The
tool also changed the project's `.claude/settings.json` permission rule, on the operator's
instruction, so that it can run `git push origin nq-constrained-pi`.

**Files created.** `docs/agent/design/README.md`, the three copied design documents, and three
copied check scripts in `docs/agent/design/scripts/` (`verify_constrained_nq.py`, whose
docstring names the same Claude session as `constrained_nq_plan_agent.md`;
`check_builtin_matrices.py`, cited by that document but carrying no provenance line; and
`chart_fd_bfgs_compare.py`, whose generating tool is not recorded in the file). The scripts were
copied unmodified and not rerun.

**Files modified.** `CLAUDE.md`, `docs/agent/PLAN.md`, `docs/agent/DECISIONS.md`,
`docs/agent/ARCHITECTURE.md`, `docs/agent/FILE_INDEX.md`, `docs/agent/AA_MODEL_INFERENCE.md`,
`CHANGELOG.md`, `AI_DISCLOSURE.md`, `.claude/settings.json`.

**Source code modified.** None.

## 2026-09-15 (second session)

**Tool:** Claude Code (VS Code extension).
**Model:** Claude Opus 5, 1M context, model id `claude-opus-5[1m]`, with eight subagent readers
of the same model family.
**Operator:** Peter Goodman.

**What it did.** Read the IQ-TREE 3 source tree and wrote `docs/agent/AA_MODEL_INFERENCE.md`, a
complete description of every method IQ-TREE 3 uses to infer amino-acid substitution matrices,
reversible and non-reversible, stated as mathematics alongside the implementing code. The
document covers the parameterisations and their identifiability, the likelihood as the kernels
compute it for unrooted reversible and rooted non-reversible models, rate heterogeneity, the
seven estimation procedures (fixed empirical matrix, `GTR20`, `NONREV`, QMaker and nQMaker joint
estimation across partitions, profile mixtures and GTRpmix, PMSF, MUTSEL), the optimiser and
eigendecomposition machinery, ModelFinder, parameter counting, output formats, and a list of
defects and dead code.

**How the reading was organised.** Eight subagents read separate subsystems in parallel and
returned reports with file and line anchors and verbatim code. The main agent read the core model
layer directly (`model/modelmarkov.{cpp,h}`, `model/modelprotein.cpp`, `model/modelunrest.cpp`,
`model/modelfactory.cpp`, `model/modelmixture.cpp` dispatcher and bounds,
`utils/eigendecomposition.cpp` rate-matrix construction, `utils/optimization.cpp`
`minimizeMultiDimen` / `derivativeFunk` / `restartParameters`, `alignment/alignment.cpp`
frequency computation, `tree/phylotree.cpp` parameter counting and root optimisation,
`tree/iqtree.cpp` orchestration, `main/phyloanalysis.cpp` reporting, and `utils/tools.cpp`
defaults and option parsing). Section 16 of the document records explicitly which claims were
read directly by the main agent, which rest on delegated reading, which are derivations, and
which were not verified at all.

**Independent checks performed on delegated claims.** Four claims that contradicted existing
project documentation or that were load-bearing were re-read directly and confirmed: the absence
of any `--matrix-exp` option; the size of `mutsel_rust/` (9 files, 10,839 lines, against the 13
files and ~13k lines recorded in `ARCHITECTURE.md`); the forward-difference gradient in
`Optimization::derivativeFunk` with `ERROR_X = 1e-4`; and the protein-specific
`bound_check = true` override in `ModelMixture::setBounds`.

**Claims that are derivations, not code facts, and are labelled as such in the document.** That
`pi^T Q = 0` has rank `n - 1` given zero row sums, and hence that a pi-constrained non-reversible
amino-acid model would have 360 free parameters nested inside the 379 of `NONREV`. That the
Halpern-Bruno fitness definition used in `mutsel_rust` makes the per-site frequency vector the
exact stationary distribution of the per-site Q; this one is corroborated by a symmetry assertion
in the Rust unit tests.

**Not verified.** No claim in the document rests on running IQ-TREE. The build was not exercised
in this session, so no numerical output was checked.

**Files created.** `docs/agent/AA_MODEL_INFERENCE.md`.

**Files modified.** `CHANGELOG.md` (new session entry), `AI_DISCLOSURE.md` (this entry).

**Source code modified.** None. No file under `model/`, `tree/`, `alignment/`, `utils/`, `main/`,
`mutsel_rust/`, or any vendored directory was altered.

## 2026-09-15

**Tool:** Claude Code (VS Code extension).
**Model:** Claude Opus 5, 1M context, model id `claude-opus-5[1m]`.
**Operator:** Peter Goodman.

**What it did.** Read the IQ-TREE 3 source tree and wrote reference documentation describing the
substitution-model layer, with emphasis on non-reversible model inference. Located and verified
the code paths by which a rate matrix is parameterized, optimized, normalized, and
eigendecomposed, and by which a stationary frequency vector is derived from a rate matrix.
Identified `ModelLieMarkov::setBasis` as an existing implementation of frequency-constrained
non-reversible estimation for 4-state DNA. Derived the parameter counts for constrained and
unconstrained 20-state non-reversible models. Advised on repository documentation structure and
on git remote and branch topology, and diagnosed a build failure as a PowerShell argument-quoting
problem.

All source-level claims were verified by reading the named files at commit `63c330d9`; line
references were re-checked against that commit. The mathematical statement that πᵀQ = 0 has rank
n-1 given zero row sums is a derivation, presented as such, and has not been independently
checked. The `mutsel_rust` subproject was identified but not read, and is labelled unverified in
the documentation.

**Files created.**

- `docs/agent/ARCHITECTURE.md`
- `docs/agent/FILE_INDEX.md`
- `docs/agent/PLAN.md` (placeholder, to be written by the operator)
- `docs/agent/DECISIONS.md` (placeholder, candidate decisions unratified)
- `CLAUDE.md`
- `model/CLAUDE.md`
- `CHANGELOG.md`
- `AI_DISCLOSURE.md`

**Files modified.** `.gitignore` (ignore rules for personal configuration files only).

**Source code modified.** None. No file under `model/`, `tree/`, `alignment/`, `utils/`,
`main/`, or any vendored directory was altered, apart from the addition of `model/CLAUDE.md`,
which is documentation and is not compiled.

**Commands run by the operator on the tool's recommendation.** Git remote reconfiguration, a
fast-forward sync of `master` to upstream tag `v3.1.4`, creation of branch `nq-constrained-pi`,
and a merge of upstream into that branch. No commits were pushed to the upstream IQ-TREE
repository, and the upstream push URL was deliberately disabled.
