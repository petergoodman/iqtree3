# Changelog

Session history for the π-constrained non-reversible amino-acid model project, newest first.
Each entry is about ten lines: what was done, what failed and why, and what is next, with detail
left to commit messages and the planning documents. An entry that closes a slice also holds its
gate record and may run to 25 lines. The next session starts from the top entry.

This is a fork of `iqtree/iqtree3`. Entries here describe work on the fork, not upstream
development.

## 2026-12-19 (thirty-second session): S7's Divvier-pf done and checked

- **Done.** Peter's Puma job 25090918 (`e317c77c`, 32 cores, 2.98 h) and `collect`; run files moved from Downloads,
  each SHA-256 checked, to `~/iqtree3-runs/s7/divvierpf-puma-e317c77c/`. All 1,000 filtered files are partial filterings
  of their loci; every exit code 0; median 98.6% of residues kept, least 41.8%; one row emptied (train_310).
- **Failed.** `collect`'s "done log record" row, for five loci: a work directory's removal failed on Puma after their
  outputs were written, and `divvierpf.py`'s handler then raised past itself (`CODE_PLAN.md` section 4, S7, step 3; not
  fixed). Rerun on the laptop at `e332d7b1`, the five are byte-identical to Puma's. The projection was low: 35.3 CPU h
  for 995 loci against 19.7, train_404 2.98 h against 20 to 85 min.
- **Next.** S7's collaborative planning (PLAN.md, next step), step 4's training settings and train_310's empty row first.

## 2026-12-18 (thirty-first session): S7's realignment checked; Divvier-pf ready for Puma

- **Divvier.** v1.01 (`70ceca5b`, 2019) is the only version on GitHub and bioconda; Wheeler et al. name none and took it
  unpinned from bioconda, build unrecorded; settings theirs. Bioconda's build (`s7/divvier.lock`) and a source backup agree
  byte for byte. `s7/divvierpf.py`, `s7/slurm/divvierpf.sbatch` (`e317c77c`), 19.7 core-hours by laptop timing (step 3).
- **Realignment** (step 2): Peter's `collect` on Puma passed every row; three loci equal the laptop's. The large loci ran on
  one core though given eight (`OMP_NUM_THREADS=1`; now in CLAUDE.md, Puma): 6,220 charged core-hours for 2,275 CPU hours.
- **Rules from Peter:** files move through the HPC web GUI and Windows Downloads, never WinSCP (CLAUDE.md, Puma).
- **Failed.** Upstream Makefile under g++ 12; my first example check omitted `-mincol 4`; a JSON read in Debian's system
  Python; I told Peter to use WinSCP and left `<clone>` for him to fill in.
- **Next.** Peter's Divvier-pf preflight and job, then `divvierpf.py collect`; then S7's collaborative planning.

## 2026-12-17 (thirtieth session): S7's primary analysis set (decision 048); OrthoMaM deposit checked; realignment ready for Puma

- **Done.** Read Wheeler et al. 2026 and their deposit's scripts (`d846718c`). Peter set S7's primary analysis to that pipeline
  with our matrices (decision 048; 039 and 043 reopened for S7). `s7/orthomam.py` fetched and checked the deposit (`b02727c3`,
  `802bd41d`): as the paper says, except the seven-group rule (720 loci lack a group) and `!` (4,049 loci), which their wrapper
  keeps. Peter kept the 720 loci and the split, and had every non-amino-acid character stripped before realignment.
- **Realignment.** `s7/realign.py` and `s7/slurm/realign.sbatch`: Muscle5 v5.3 (and v5.1, for later) downloaded; laptop timings
  set three 94-core jobs, eight threads for cost ≥ 2e11 (CODE_PLAN.md section 4, S7, step 2). v5.1 differs from v5.3 on the
  median locus (SP 0.998, TC 0.913). Tests 11 passed. A design-only scratch scan counted every character; its output was not read.
- **Puma, at `3a0d9fc0`.** Preflight (interactive): both downloads' SHA-256 as recorded; test_108 in 36.0 s on one core (laptop
  47.4 s). Submitted 2026-12-17: jobs 25080409 to 25080411 are shards 1 to 3, logs `<run dir>/slurm-<jobid>.out`.
- **Next.** After the jobs, `realign.py collect`; the agent writes Divvier-pf's script; then S7's collaborative planning.

## 2026-12-07 (twenty-ninth session): CR's records checked; tier B and the review's side findings recorded; question 26 (exploratory)

- **Done.** Checked CR's records against git, the frozen binaries, the chains' run files and CI: all true. CI on
  `b18324ed` passed (47804919058); `~/iqtree3-build`, rebuilt from it, matches `f94ca7f6` instruction for instruction
  (`~/iqtree3-runs/cr/20261207T105552Z-b18324ed-main-build-control`). Commit 5's comment-only check rerun with GNU `cpp`.
- **Recorded** (`CODE_PLAN.md` section 4): the tier B list, the stationary solve moved to the copies 009 and 015 keep;
  the reuse review's four side findings in "Known and left alone", since CR's list held only one, and may be cut.
- **Check** (`~/iqtree3-runs/computetrans/20261208T052431Z-b18324ed-nonrev-pmsf`, unmodified binaries): no run reached
  the derivative `computeTrans` (gdb: 0 calls, 274,276 of `ModelSet`'s, LG `-fs`); NONREV with `-fs` overruns a heap
  buffer at setup (question 26). **Failed:** my clang comment strip printed nothing (no `-fpreprocessed`); the
  `-lk x86` control hit a null pointer; the keep-awake pattern matched no process (short jobs, no sleep).
- **Next.** Peter sends the `nqc-review` link; question 26 for his deck if he wants it; S6/S7 planning.

## 2026-12-07 (twenty-eighth session): CR step 5, `nqc-consolidate` merged back into `nq-constrained-pi`

- **Done.** Peter chose to merge now rather than near S7's end. `05c6efd0` merges `d1bae96c` into the branch (three
  record conflicts, a fresh agent's check found the resolutions right); this commit drops the branch from `fixedeq.yaml`'s
  trigger and `nq-constrained-pi` fast-forwards to it: tier A, the message commit, the chart in NQC's files, unit tests retired.
- **Chain** (`~/iqtree3-runs/cr/20261207T062356Z-05c6efd0-merge-chain`, clean at `05c6efd0`, 4.4 h on an idle machine):
  only records and one docstring changed since `5e720ec3`; fresh build 248 s, no warning in NQC's files, binary `f94ca7f6`,
  `.text` equal to `4a9b596e`'s; each suite 473 asserted checks passed; all 158 compared runs equal to `25d78d6e`'s once the
  message commit's differences are applied, 6 control runs equal, `-h` apart from H1; 201 threaded runs within 5.2e-11
  relative (reported); regression 15 of 15; pytest 517; sanitizer (Peter's choice) as session C: questions 4 and 10 only.
- **Failed:** nothing. **Departure:** a new build directory, `~/iqtree3-build-cr-merge`. It started after 1.6 h waiting for other jobs.
- **Next.** CI on the push; `~/iqtree3-build` rebuilt from the main line; Peter sends the `nqc-review` link; S6/S7 planning.

## 2026-12-06 (twenty-seventh session): maintainer questions 1 and 2 withdrawn, 8 left open

- **Done.** Explained questions 1, 2 and 8 to Peter: files each touches, and no effect on the fitted matrix for
  any likely answer (the one path into computation is `getName`, the key IQ-TREE links partitions by). Peter
  withdrew 1 (`NQC` and `--nqc-domain` kept) and 2 (`+F<name>` with `--mdef` already reads π* from a file):
  PLAN.md questions 1 and 2 and scope, decisions 002, 006 and 007, `CODE_PLAN.md` 1.2.
- **Found.** NONREV's joint-fit `best_model.nex` carries no fitted matrix either (`NONREV+FO+G4{...}`); the
  recipe's matrix step works for NQC by the documented grep or `.NQC.qmat` (2026-12-05 probe outputs).
- **Not changed.** A comment in `nq-constrained-pi`'s `modelnonrevfixedeq.h` still calls the name provisional;
  CR's branches already drop it. No source change, no run. **Next.** Question 8, Peter's call; else as below.

## 2026-12-06 (twenty-sixth session): the outer loop's stopping rule, maintainer question 25 (exploratory)

- **Done.** Answered Peter on S6's open items (question 24's four options; the later rounds). Checked whether the
  published Q.* and NQ.* matrices came from the papers' ρ > 0.999 rule or a fixed round count: both papers' full
  text (PMC), QMaker's figshare deposit (`QMaker.py` reread), nQMaker's Dryad file list. Question 25 in PLAN.md;
  evidence, with the reasoning why a rerun cannot separate the rules, in `UPSTREAM_FINDINGS.md` Q25.
- **Results.** Neither paper gives a round count per data set; neither deposit holds intermediate-round matrices;
  nQMaker's printed step 4 assigns Q^BEST := Q^NEW before comparing them. No run, no source change.
- **Corrected:** "confirmed not what the authors did" holds only for QMaker's sample driver; nQMaker deposits none.
- **Next.** Peter: download nQMaker's `matrices_for_pca.zip` (browser only) for one check; questions 24 and 25 in
  his slide deck; S6's options at the planning.

## 2026-12-05 (twenty-fifth session): CR session D, the code-only branch `nqc-review`

- **Done.** `master` fast-forwarded to upstream's `6100a5f0` (3 commits: a README note; FASTA `;` comment lines, 9 lines);
  `872c7992` merges `nq-constrained-pi` (records only); `nqc-review` is `cc6f500a`, one commit on `master` holding exactly
  the 11 source paths, differing from the side branch only by upstream's 6 `tools.cpp` lines; its message names `872c7992`.
- **Chain** (`~/iqtree3-runs/cr/20261206T052737Z-872c7992-review-chain`, clean at `872c7992`, 2.0 h): an LF `git archive`
  with submodules, every file checked against its blob; fresh build 270 s, no warning in the delivered files; binary
  `1fecac49` against `25d78d6e`: each suite 473 asserted checks passed, all 158 compared runs identical once the message
  commit's differences are applied, 6 control runs identical, `-h` apart from H1; 201 threaded runs within 2.7e-11
  relative (reported); regression 15 of 15 (added in planning, for upstream's lines and the LF build).
- **Found:** the working copy, so every tested binary's source, is CRLF (Git for Windows' system `core.autocrlf=true`),
  as a default `git archive` is; the LF review build, as a maintainer's clone compiles, gave the same outputs.
- **Failed:** the first chain (`20261206T050025Z`) stopped at its export check on two bugs of mine: `git.exe` read the
  loop's input, so `lsd2` was skipped, and `terraphast/appveyor.yml`, which its tree's `.gitattributes` writes CRLF,
  failed blob equality. Peter approved both fixes. **Departure:** no control build, since `master` had moved (3.9).
- **Next.** Pushes on Peter's approval: `master`, `nqc-consolidate`, `nqc-review`; he sends the link. Then the working
  copy returns to `nq-constrained-pi`, whose PLAN.md CR paragraph its next commit updates; the merge back is his call.

## 2026-12-05 (twenty-fourth session, second part): guide candidates at π*, maintainer question 24 (exploratory)

- **Done.** Checked D05's guide candidates (LG, WAG, JTT at π*), the S6 item the probe left untested, on turtle
  (`~/iqtree3-runs/s6probe/*-guide`), with a reproduction on `aa_example` (`*-repro`); ran the draft NQC user block
  end to end (`*-nqcblock`, gate and CR, `-T AUTO`). Write-up: `UPSTREAM_FINDINGS.md` Q24; options, block: CODE_PLAN 4, S6.
- **Results.** ModelFinder chooses at π* with no code, then silently rebuilds the winner at the matrix's own
  frequencies for the tree search, final fit and `best_model.nex` (question 24; 110.6 lnL apart on `aa_example`).
  The documented recipe's joint step keeps the guide tree and holds its rate values fixed, so both carry the loss.
  No completed result took this path. The NQC block ran clean; its π* matched decision 023's within 4.6e-9.
- **Corrected:** I told Peter Level 2 re-estimates the guide's rate values; the documented recipe holds them fixed.
- **Failed:** two refits on my `sed` delimiter, rerun. **Next.** Peter's choice among S6's four options; question 24
  in his maintainer slide deck; then CR's merge back and session D.

## 2026-12-04 (twenty-fourth session): the nQMaker workflow probe, for S6's scope (exploratory)

- **Done.** Walked Peter through CR, its delivery and S6. Read both papers (PubMed), IQ-TREE's page and the QMaker
  authors' `QMaker.py`: the documented recipe is one pass, the loop a fixed-round outside driver (`AA_MODEL_INFERENCE.md` 8).
  Probe on turtle from `258e914a` (`~/iqtree3-runs/s6probe/20261205T031203Z-258e914a`, 49 runs, 51 min, scripts in
  `script/`): the documented pass and the paper's round 2, NONREV on v3.1.4, NQC on `25d78d6e` and `4a9b596e` (equal).
- **Results.** NQC ran every step NONREV ran, `-p` and `-S`: the `grep` extraction; its matrix as fixed model,
  candidate and start; `-B 1000`; it refuses `--root-test` (008). Upstream gaps, maintainer questions 21 to 23: `-mset`
  upper-cases file names; `-p` needs `--nonrev-model` with a non-reversible file; NONREV from a file start crashes under `-S`.
- **Failed:** 11 runs on my test design, kept and rerun as `p2_*`: an all-gap taxon in step 3's locus, lower-case names
  in step 4 (which found question 21). I first called the paper's later rounds "not handled" for NONREV; corrected.
- **Next.** Peter's choice on S6 (its driver into S7, or kept); then CR's merge back and session D.

## 2026-12-03 (twenty-third session): CR session C, A8, the message commit and A9; the equivalence record

- **Done.** On `nqc-consolidate`: `c346578d` merges `nq-constrained-pi` in (forward only; Peter holds the merge back),
  `bd499d6b` A8 (comments only), `46c77cd3` the message commit (M1 to M4, H1 made, W1), `b35f1d39` A9 with the C++ unit
  tests retired and the code records, `7e483f31` the review's three nits, `5e720ec3` the tool fix below.
- **Checks** (`~/iqtree3-runs/cr/2026120[23]T*`): A8's comment check flagged a one-token change, passed a comment-only
  one, and found all four files' tokens identical. Development subsets against R, rerun from commit 5: C5 (`f4670e59`)
  89 compared and 6 control runs identical, `-h` identical; C6 (`b55c0884`) the same with `--message --h1 made`, after
  the fix below. Unit tests at commit 6, release and asan-ubsan: exit 0, 27 fixture rows each, residuals identical to
  `3164762c`'s, no sanitizer report. A fresh agent's review of the branch's diff found no defect, the move exact and
  nothing outside the change list; its three nits fixed in `7e483f31`, binary byte-identical.
- **Equivalence record** (CR step 4; `~/iqtree3-runs/cr/20261203T033624Z-5e720ec3-chain`, clean at `5e720ec3`, 4.6 h):
  candidate `4a9b596e` against `25d78d6e`: each suite 473 asserted checks passed, 0 failed; all 158 compared runs
  identical once the message commit's differences are applied, all 6 control runs identical, `-h` identical apart from
  H1; 201 threaded runs' `export_lnl` within 3.5e-11 relative (reported). Regression 15 of 15; pytest 517 passed.
  Sanitizer (CR step 6; build `b896dd57`, the `743b6eab` gate's coverage): maintainer questions 4 and 10 only; the `-S`
  joint-rate run refused with NQC's message.
- **Failed:** C6's first comparison (from `7e483f31`), two rows, both bugs in `equivalence.py`, not in the binary: it
  applied the message changes to the control runs, which one binary made, and missed a W1 pair after the unterminated
  tree print at `-v`. Peter approved the fix here (`5e720ec3`, two tests; 3.9 rewritten); the rerun passed.
- **Departures:** the tool fix is on the side branch, so the main line's `equivalence.py` lacks it until the merge back;
  R's subset rerun from commit 5, since the merge changed `test_scripts/fixedeq/`; the A1 to A7 code records written at
  commit 7; the untracked `test_scripts/fixedeq/unittests/__pycache__/` left for Peter, its deletion denied. For tier B
  (047): the export label "at the optimizer's tolerance" tests `TOL_RATE`, the fits' gtol only when `gradient_epsilon`
  ≤ 1e-4. The close fixed five stale statements in `CODE_PLAN.md` and a test docstring (commit message).
- **Next.** CR session D, the code-only branch `nqc-review` (PLAN.md's next step). The merge back stays Peter's call.

## 2026-12-02 (twenty-second session, second part): CR, session B's two findings settled

- **Done.** Peter took both of session B's recommendations (`nqc-consolidate`'s top entry), with the details found in
  planning (`97fb08a1`): `equivalence.py compare` masks the weights and flags of ModelFinder's per-partition table, which
  v3.1.4 never sets (maintainer question 20, cause read in source); `equivalence.py control` asserts `.text` with
  addresses masked and reports `.rodata` (decision 021's control row and 3.9 rewritten).
- **Checks from `97fb08a1`** (`~/iqtree3-runs/cr/20261202T220557Z-97fb08a1-*`): session B's dev and full suite pairs
  recompared, exit 0, 89 and 158 compared runs and 6 control runs each identical, 2 rows masked a side; control
  `25d78d6e` against `514f9901` passes (2,315,889 instructions, 0 differing; `.rodata` 32 bytes shorter), against
  commit 4's `9c01939a` fails, as it must. **Departures:** two commits, not one, so the lines precede their checks;
  pytest 517 of 518 before a one-line fix the audit test caught, the 78 affected tests after. **Next.** CR session C.

## 2026-12-02 (twenty-second session): CR session B, tier A changes A1 to A7 on `nqc-consolidate`

- **Done.** `nqc-consolidate` from `359c2b0b`: `098e1a5b` CI trigger, `78742c69` A1 to A4, `3164762c` A5 and A6, `8773e98d`
  A7. Each build's development subset (3.9; `~/iqtree3-runs/cr/20261202T*`) passed its checks and, against `25d78d6e`'s
  from `098e1a5b`, had all 89 compared runs and `-h` identical; regression at A7 15 of 15; release unit tests at A6 pass.
- **Failed:** the control build's byte check (3.9; 021). Its three `__DATE__` strings are equal, so the linker merges them
  and every byte after `.rodata`'s 32-byte shrink moves; masked `.text` is identical, `.rodata` differs only by the merge
  (`…-control-diag`). The fallback, the full suite pair on the control binary `514f9901`: 473 checks pass a side, all 158
  compared runs and `-h` identical, threaded `export_lnl` within 3.4e-11. **Stop for Peter:** every comparison failed its
  determinism control on one run, the unmodified binary's `-S -m MFP` step, whose report prints an uninitialized AIC weight
  (4.64e-310 to 4.69e-310, ten runs; session A's pair matched by chance). Departures: R beside the control build, commits
  3 and 4 before commit 2's comparison, unit tests added; code records stale until commit 7. **Next.** Peter's two choices.

## 2026-12-01 (twenty-first session): CR session A, the equivalence tool and case `entry-points`

- **Done.** `nqc/equivalence.py compare` with its tests, case `entry-points`, the binary in run records (`147531aa`,
  3.9). The clean run on `25d78d6e` (`~/iqtree3-runs/cr/20261201T172350Z-147531aa-entry-points`) passed every
  asserted row: `-S` and `-p` folders bitwise equal to the concatenated runs at the seed, the joint step after
  ModelFinder, `-p --link-model`, WAG and NQ.PFAM seeds, rooting, 8 refusals, 3 domain errors. H1 is made.
- **Smoke:** a repeat run compared with it, from `1aaeff83`: exit 0, 25 control runs identical, `-h` identical.
- **Failed:** `--init-model NQ.pfam` (3.9's spelling) stops with "File not found", as it does for unmodified NONREV, since
  the lookup is case-sensitive; Peter chose `NQ.PFAM` plus one reported run, no maintainer question. The first smoke
  comparison failed on the start line's wall-clock time, which 3.9's patterns compared; Peter chose to mask it
  (`1aaeff83`, decision 021's row). Departures: three commits, not one, and the added smoke check. **Next.** CR session B.

## 2026-11-29 to 30 (twentieth session): CR step 3, the CR plan

- **Done.** Peter approved the CR plan (`docs/agent/archive/CR_plan_2026-11-30.md`): tier A changes A1 to A9 and the
  message commit's exact texts (`CODE_PLAN.md` 4, CR); the equivalence (3.9: a control build's bytes, then the whole
  `nqcchecks.py` suite run by `25d78d6e` and the candidate, every `-T 1` run compared; case `entry-points`); sessions A
  to D; records on two branches; the code-only branch, made and built without a checkout (`CLAUDE.md`, Git).
- **Peter decided** (2026-11-30): NQC's comments in IQ-TREE's style, citing no record in code or output (constraint 10,
  047; 39 citations now, and `.info`'s first line); 012 stands, fixtures kept; NONREV's overfitting warnings added.
- **Reviews:** a fresh design agent found 1.2.8 not bitwise, the build-id, and that checking out a branch off `master`
  deletes the fork's files (CLAUDE.md's sync line fixed); a records check found 4 must-fix and 8 minor gaps, fixed.
- **Failed:** two shell commands (a `wsl.exe bash -c` losing `$d`, a heredoc's quoting), rerun another way; my first
  question on comments was too thin, and Peter asked for a fuller explanation. **Next.** CR session A (PLAN.md).

## 2026-11-29 (nineteenth session): CR step 2, Peter's choices

- **Done.** Peter's CR choices, after a ground-up walk-through: decision 047 (new: tier A only, tier B held for the
  final stage, the review's copies kept and not offered, a code-only branch off `master`, side branch `nqc-consolidate`);
  012 (the chart joins the class's files; the C++ unit tests retire at CR's merge back, which may wait for S6 and S7);
  005 (a checked cast to NQC replaces `linkedmodelhooks.h`; NQC builds its own linked list); 001 ("short-lived" dropped).
  PLAN.md risk 29, current state, next step, question 18 withdrawn; `CODE_PLAN.md` section 4's CR steps.
- **Read:** IQ-TREE's `master` (`6100a5f0`) has no unit tests of its own code; its CI checks 24 log-likelihoods from 28
  commands within 1 unit, and two of three 2026 pull requests that added test commands had them removed within days.
  Our `master` is 3 commits behind it.
- **Failed:** I quoted the copied lines as about 75; the review's items sum to about 65 (PLAN.md corrected). One `git show`
  path was rewritten by Git Bash until `MSYS_NO_PATHCONV=1` was set.
- **Next.** The CR plan session, in plan mode (`CODE_PLAN.md` section 4, CR, step 3); S7's planning, in either order.

## 2026-11-29 (eighteenth session): SIM-2 closed (gate G6 in part)

Gate record (PLAN.md's SIM-2 row; confirmatory `analyze`, `~/iqtree3-runs/sim2/20261128T211700Z-5ac0dbd1-analyze/`, clean at
`5ac0dbd1`, tarballs `c10cd93b` and `be861349`). Met, with the departures below named (Peter):
- **Cells run:** 1,640 phases of the five shards (`22ef0db7`) and 444 of the seeded arm (`e5cc945c`) done, none failed; 1 interrupted, rerun.
- **P and B:** 308 NQC fits; the accepted-score row asserted on 298, passed; "B not below P" passed 298 but cannot fail (audit); G's 10
  reported. 68 of 308 B endpoints at the time cap, each still moving a low-flux rate; none certified.
- **MCSEs** on every summary except cell H (n = 1), the data-needs answers and the measured cost; the held-out MCSEs omit the held-out set's SD.
- **For S7:** q95 of Ĉ at P and B (R0 at 30 to 1000 genes, QB at 30 to 300); power ≥ 0.8 at B first at 1000 genes; the gene count each flux
  quintile needs (the lowest at none). The audit's qualifications of all three: `CODE_PLAN.md` section 4, SIM-2's known limits.
- **Stopping (039; cell H, 300 genes, n = 1):** P at IQ-TREE's default rounds gained 51 to 85 over the cap yet ended 118 to 525 below
  its own B; the two B endpoints agree within 0.0052 lnL and 4.1e-7 in Ĉ, R0's RMS log error differing by 0.10.
- **039's revisit clause** (exploratory; Peter: to S7's planning): met for software stopping at P (cell A held-out B−P −0.8 to 28.5, Ĉ
  B−P −0.0017 to −0.0036 at 100 and 300 genes, the size of the arm effects); not where B stalled (cell F's starts reach A's B within
  0.0031); open where B was capped (D, s = 2, NQ: NQC B minus seeded GTR20+F{π*} held-out 6.0, 6 of 10 capped).
- **Risk 28** (exploratory): answered at 100 genes and up (R0 third quintile RMS 1.40 at P, 0.23 at B); kept open, narrowed (Peter).
- **Departures, counted:** round 1's default-seed GTR20 arm (risk 30); the ceiling row failed in 5 smoke and 2 calibration fits, then
  made reported (Peter, 021); p = 0.05, not the rule's 0.02; the calibration's stop fired (no climb stalled) and its probe gave no
  projection, so no certified subset; masking at s = 1 removed 2.71% (R0), not CLOAK's 12.7%; P's last-round gain not recorded.
- **Not met as listed:** S6's and S7's lists, both to the collaborative planning (Peter). **Smaller failures:** the 2026-11-19 to 28 entries.
- **Records:** PLAN.md (status, rows, risks 11, 24, 26, 28 to 30, question 19, current state, next step); CODE_PLAN.md (section 4's
  SIM-2 list cut to a paragraph, 3d's shortfalls and the known limits kept, the audit's labelled exploratory; its closed-slice rule and
  export line; 3.8's status; inventory; CR; S6); UPSTREAM_FINDINGS.md Q19 and Risk 24; AI_DISCLOSURE; 021 and 3 entries to budget.
- **Check** (fresh read-only agent; a plan review before): 10 findings fixed, among them "every confirmatory number" (the audit
  recomputed the headline ones), "from clean commits", cell H's "uncapped", missing labels; its re-check passed. pytest 456.
- **Failed:** one read-only listing of a JSON file's keys ran in Debian's system `python3` (CLAUDE.md: conda only). **Next.** The push,
  with Peter's approval; S7's collaborative planning (PLAN.md next step).

## 2026-11-28 to 29 (seventeenth session): SIM-2's independent audit

- **Done.** Read-only audit for Peter: four fresh reviewers (analysis code, pipeline, recomputation from raw records, referee) and
  the lead's checks. Headline numbers recomputed (Ĉ, q95s, power, MCSEs, B's ΔĈ, D's held-out); no code defect changes a reported
  one; B's training excess 171.5 to 191.5 against 180.
- **Found** (`docs/agent/archive/SIM2_audit_2026-11-28.md`; `CODE_PLAN.md` 4, SIM-2's known limits): masking removed 1.35 to 5.41%,
  not CLOAK's 12.7%; held-out-set SD about 9 on NQ; plug-in q95 false alarm 7.6% at n = 10; "B not below P" cannot fail; 68 of 308
  climbs time-capped; masking at s = 1 raised R0's Ĉ by twice D1's signal; no gene trees, composition drift or NONREV arm.
- **Kept:** `explore/sim2_audit.py` (`3f48bcab`), clean run `~/iqtree3-runs/sim2/20261130T013540Z-3f48bcab-sim2-audit`; raw work in
  `~/iqtree3-runs/sim2/20261128-sim2-audit-reviews/`. PLAN.md: S7 paused for collaborative planning (Peter); risk 31, a proposed study.
- **Failed:** the first clean run wrote under `~/iqtree3-runs/sim1/` (the default root; kept), rerun under sim2; the development run's
  expected held-out used replicate 1's columns for all, fixed before the commit. **Next.** Commit 5, SIM-2's close; S7's planning.

## 2026-11-28 (sixteenth session): the seeded GTR20 arm read; SIM-2's confirmatory analysis

- **Done.** Pushed `e5cc945c..5ac0dbd1` (commit 4; Peter's approval). Jobs 24819256 to 58 COMPLETED, exit 0, 24.74, 19.01,
  21.29 h (sacct); Peter's tarball (`be861349`) read in `~/iqtree3-runs/sim2-gtr20/20261128-seeded-read/` (exploratory):
  444 phases done, none failed, at `e5cc945c` clean; fixed Tyr–Val row passed 176 of 176; 173 fits flagged with one rate
  above 99, always I–V, exactly the fits that printed IQ-TREE's boundary warning (question 19); 164 with a rate at the
  floor. Fits 0.73 to 0.87 of their estimates (medians); charged 4,398, SIM-2 about 24,012 of 40,000 (risk 26).
- **Confirmatory `analyze`** (`~/iqtree3-runs/sim2/20261128T211700Z-5ac0dbd1-analyze`, clean): no asserted row failed,
  identity and frequency rows passed, cell D not withheld. R0 unmasked seeded GTR20+F{π*} training lnL 70.7 to 95.0 above
  the truth's. NQC B minus seeded GTR20+F{π*} held-out: NQ 29.3 ± 1.7, R0 −9.0 ± 0.9 unmasked; power ≥ 0.8 at B from 1000 genes.
- **Failed:** a first extraction through `wsl.exe bash -c` lost its variables (CLAUDE.md) and did nothing; rerun from a script.
- **Next.** Commit 5, SIM-2's close, in its own session in plan mode; this entry and PLAN.md's update ride with it.

## 2026-11-25 (fifteenth session): SIM-2 commit 4, `sim2.py analyze`

- **Done.** `sim/sim2_analysis.py`, `sim/sim2_figures.py`, `sim2.py analyze`, 24 tests (pytest 456); matplotlib-base 3.11.2
  in the environment (Peter; the lock gained 54 lines, none changed); decision 021's rebuild row. Fresh-agent reviews of
  the plan (13 items) and the code (8 items), all taken but one (core-hours use the design's cores; no phase exceeded its job's).
- **Development runs** (`~/iqtree3-runs/sim2/20261126T001135Z-e5cc945c-analyze`, dirty tree): round 2's tarball
  (`c10cd93b`), 17 s, every row passed, 1,640 phases none failed, GTR20 rebuild exact, cell means as round 2's first look.
  Preview, seeded arm pending: power at C = 0.00577 at B 0.03, 0.04, 0.45 ± 0.22, 1.00 at 30, 100, 300, 1000 genes; every
  capped B still moving low-flux rates above 0.01. Smoke pair: 3 rows failed as its inputs predict, so D was withheld.
- **Failed, fixed:** a missing round 1 record named a difference; a killed `--skip-checks` run failed its job-start row;
  the R0 row raised on a fit without metrics; tables sorted gene counts as text.
- **Next.** Push when Peter asks; no pull on Puma until the seeded jobs are collected; then PLAN step 1 (read, confirmatory `analyze`).

## 2026-11-25 (fourteenth session): SIM-2 3d pushed; the seeded GTR20 arm's Puma jobs submitted

- **Done.** Peter pushed `22ef0db7..e5cc945c` (3d's two commits, four records commits); CI 45694412123 passed. Puma's
  clone: `git switch nq-constrained-pi` made the local branch, fast-forwarded to `e5cc945c`, tree clean.
- **Puma.** Test job 24818850 (shard 3, 4 cores) cancelled by Peter at 21.6 min after runbook step 2. Submitted
  2026-11-25 from `<run dir>`: 24819256 shard 1 (84 cores, r6u28n1), 24819257 shard 2 (84, r4u40n2), 24819258
  shard 3 (34, r3u35n1); logs `<run dir>/slurm-<jobid>.out`. At 21 to 31 min: wiring checks exit 0; 201, 201 and 42
  phases, none finished; 121, 121 and 26 started (every data phase and fit, the first wave projected); no FAIL line.
- **Failed:** nothing. The runbook told Peter the checks print nothing; they print one line a case.
- **Next.** Commit 4 (`analyze`) in its own session, in plan mode; when the jobs end, runbook step 4 and the read.
  This entry and PLAN.md's update are uncommitted (Peter: no records-only commit); commit 4's first commit carries them.

## 2026-11-24 (thirteenth session): SIM-2 commit 3d, the seeded GTR20 arm, coded and calibrated

- **Done.** `182a0dd7`: `sim/sim2_gtr20.py`, its sbatch, `sim2.py`'s parameters and seeded rows (main design's hash
  tested unchanged), `pipeline.gtr20_seed`, `rate_bounds`, `explore/gtr20_window.py`; a review's items fixed. Smoke
  run: every phase done, seed read once a gene, data and frequencies as round 1's. Calibration (R0, 30 genes):
  default fits identical on frozen and gate binaries, 32.09 below the truth; seeded p = 0.02, 0.05 98.76, 100.10 above.
- **Failed, counted:** the then-asserted ceiling row, in all five smoke fits (3 to 5 rates at 100) and both seeded
  calibration fits (I–V at 100; Tyr–Val scaled alone 0.01 to 10 × moved lnL at most 0.63).
- **Peter decided:** that row reported, flagged and counted (021, 046); p = 0.05 against the rule's 0.02 (ratio
  1.0141; 0.02 took 1.43 × and hit the round cap). The second commit sets both (pytest 432); projection in risk 26.
- **Next.** `design` repeated from the second commit; the push with Peter's approval; his runbook; commit 4.

## 2026-11-24 (twelfth session, continued): round 2 read; GTR20's range limit; the seeded arm decided (046)

- **Done.** Round 2's tarball (SHA-256 `c10cd93b`) read: all 1,640 phases of the five shards done, none failed,
  every check row passed; round 2 took 22.93 h at 48 cores; SIM-2 charged about 19,600 so far (cores × wall).
- **Failed: cell D's GTR20 arms (round 1, kept as the "default seed" arm).** IQ-TREE's GTR20 fixes Tyr–Val at the
  seed's rescaled value, 10 from POISSON, and bounds every rate to [1e-4, 100], so none exceeds 10 × Tyr–Val; R0
  needs 498, LG 43. All 160 D fits had Tyr–Val at 10 and one rate above 99; on unmasked R0 Tyr–Val was 44 to 47
  times too high and the fits sat 339 below the truth's training lnL, relaxed refits alike (risk 30, question 19).
- **Peter decided (046):** a "GTR20 seeded" arm, Tyr–Val fixed at p = 0.02 unless the laptop rule picks 0.05, as
  its own driver, sbatch and three jobs; F stands. Two read-only reviews (plan; records) found gaps, all fixed.
- **Next.** SIM-2 commit 3d in a new session (PLAN.md next step), then `analyze`.

## 2026-11-23 to 24 (twelfth session): SIM-2 round 1 read; round 2, shard 5's leftovers, run

- **Done.** Round 1's tarball (SHA-256 `73a405cf`) read in `~/iqtree3-runs/sim2/round1-collect-20261123T144149Z`:
  shards 1 to 4 finished all 966 phases; shard 5 (D, Dr, F) hit its 48 h limit with 528 of 674 done. No phase
  failed and all 1,100 check rows passed. Shard 5's GTR20 fits took 1.37 times their estimate (median).
- **Round 2:** shard 5 alone at 48 cores, job 24779693 from `22ef0db7`, ended 2026-11-24 (Peter). The driver's
  scheduler replayed on round 1's durations (seed 20261123) gave a median 22.4 h and 1,076 charged core-hours at
  48 cores, against 21.3 h and 2,001 at 94. Round 1 charged about 18,500 (94 × wall, shard 5 at 48 h).
- **First look,** exploratory (scripts, commands and outputs: `~/iqtree3-runs/sim2/20261124-round1-read/`): every B
  "highest found"; 207 of 225 climbs at 100 genes or more stalled before their caps. For commit 4: on R0 at 100
  genes GTR20+F{π*}'s held-out lnL is 56 below the truth's (relaxed refits 55), NQC's at B 18; its scoring is checked.
- **Failed:** nothing. **Next.** Peter collects round 2; the agent reads it; then commit 4 (`analyze`).

## 2026-11-21 (eleventh session): CR step 1, the reuse review; Peter's answers recorded

- **Done.** CR's read-only reuse review by three fresh reviewers (model class and shared edits; chart;
  user-facing), not given the brief, their claims checked against the source; frozen in
  `docs/agent/archive/CR_reuse_review_2026-11-21.md` with an appendix. Records: CODE_PLAN 4 (CR), PLAN.
- **Peter decided:** message and help fixes come into CR as one labelled commit. Open, leaning no:
  offering the copies that decisions 009 and 015 force to the maintainers as a proposal.
- **Corrected:** `CODE_PLAN.md` 2.2 item 4's reason for the hand-copied rooting; decision 006's Why.
- **Failed:** www.iqtree.org's certificate had expired (the github.io mirror was read); nothing run.
- **Next.** In a new session: Peter's open risk 29 choices, then the CR plan in plan mode.

## 2026-11-20 (tenth session): CR prepared as a side excursion; decision 001 amended

- **Done.** Read-only investigation of the maintainers' two comments (one file for NQC; reuse of
  IQ-TREE's code and commands), frozen in `docs/agent/archive/CR_brief_2026-11-20.md`. Records: PLAN.md
  risk 29 and maintainer question 18 (proposed), current state, next step; `CODE_PLAN.md` section 4, CR;
  decision 001 and `CLAUDE.md` (Git) allow side branches (Peter). CR is not a slice and has no gate.
- **Failed:** nothing; nothing was built or run.
- **Next.** In either order, in new sessions: SIM-2 commit 4 (`analyze`), and CR's read-only reuse
  review. Peter's choices on risk 29 come before CR's plan. SIM-2 round 1 runs on Puma.

## 2026-11-20 (ninth session): 3c pushed; CI's π* test to rounding; Peter's decisions; round 1 submitted

- **Done.** Checked 3c (`909e8c05`: curve and records, no Python) and pushed it. Peter kept stage B's stall
  rule and caps, and approved round 1 as designed (round 2 on measured times). Runbook: a bitwise π* check.
- **Failed:** CI's oracle job since `3dfe9c3b` at `test_committed_target_is_the_oracles`: OpenBLAS's kernel,
  chosen by the CPU, moves π* by up to 1.1e-16 (laptop: SandyBridge, Nehalem, Prescott; GitHub's CPU not
  logged). Pinning Haswell (`c0526f0e`) segfaulted SciPy's `null_space` on the runner and was reverted; the
  test now checks a relative 1e-13 (Peter), pytest 422 under four kernels, CI 44836292757 passed.
- **Puma, round 1 at `22ef0db7`.** Preflight: every row passed, π* bitwise the laptop's. Test job 24743837
  (40 min, raised from the runbook's 20 for margin; checks took about 2 min) started phases. Submitted
  2026-11-20: jobs 24744962 to 24744966 are shards 1 to 5, logs `<run dir>/slurm-<jobid>.out`.
- **Next.** Commit 4 (`analyze`) while Puma runs; after the round, runbook steps 6 and 7, then the projection.

## 2026-11-19 to 20 (eighth session, overnight unattended): SIM-2 commits 2 and 3 (3a to 3c)

- **Done.** Commit 2, the oracle additions (`05413d2b`). 3a (`36fc6bc8`): the pipeline additions,
  `sim2.py`, `cloak.py`, the sbatch script and the calibration script, with 23 new tests (pytest 422).
  3b (`be3451c9`): the fixture (laptop checks pass), the runbook. 3c: CLOAK's curve, 218 cases in 6.7 h.
- **Peter decided:** the stall rule's net-change reading and pgtol 1e-6; commit 3 split into 3a and 3b; rules for the
  certified subset and B's caps; CLOAK's r and bins. **Calibration:** no climb stalled (the low-flux condition); no
  certified subset. The stop fired: Peter's decisions in PLAN. **Smoke run** passed after one fix; **review:** 13 items, 12 fixed.
- **Failed:** the scheduler starved wide phases (EASY backfilling added); seed key 0 would repeat gene
  seeds (key 1000); the first calibration crashed writing its record (rerun); two smoke runs stopped
  (5 genes too slow); the fixture's first write (no directory) and second (no commit in it).
- **Next.** Peter's two decisions, a push, his runbook (all 5 shards); then commit 4, `analyze`.

## 2026-11-19 (seventh session): SIM-2 planned and approved (decisions 013, 021, 039, 045)

- **Done.** SIM-2 planned and approved after two read-only reviews; records in CODE_PLAN 3.8 and 4, PLAN,
  UPSTREAM_FINDINGS, CLAUDE.md (Puma); archive `SIM2_plan_2026-11-19.md`. pytest 386 passed.
- **Measured while planning** (exploratory): the 100-gene pilot fit, capped at 20 rounds, sat at least
  90 lnL below the oracle's climb from its endpoint, Ĉ 0.0017 apart; risk 28 has two parts.
- **Peter decided:** 30 to 1000 genes; every NQC fit at stage P, then stage B, "highest found" unless
  certified (039); built-in compositions as shift directions only (045); 40,000 charged core-hours;
  account and path out of committed files; S6's list at SIM-2's close.
- **Failed.** My first packing model reserved climb cores for whole fits, corrected; my first two oracle
  climbs printed nothing (a key mismatch; a pkill that killed the pipe); standby paused the VM.
- **Next.** SIM-2's commits 2 and 3 in a new session (PLAN.md next step).

## 2026-11-18 (sixth session): SIM-1 closed; SIM-2's inputs settled (decisions 039, 041, 045)

Gate record (PLAN.md's SIM-1 row; outputs `~/iqtree3-runs/sim1/`; frozen and gate `25d78d6e` binaries):
- **AliSim exact check** (confirmatory, `b6ad2070`): every row passed; X² p 0.93, 0.60, 0.89; root 0.83.
- **Exact recovery** (confirmatory): R4 failed at `49635fae`, counted (the flux finish's early exit,
  decision 042 revised); the rerun at `4ef10188` passed R1 to R6 on every row.
- **Screen** (exploratory, `84be73e4`): 10 of 14 fits not evaluable at the certificate's 1e-12, all at the
  1e-6 Peter set (021's one loosening); flagged S3 Q.bird (C 0.0071), S4b Q.bird (0.0343), S4b NQ.bird (ΔC −0.0058),
  peaks reproduced from the generating references (`3719111d`); 4-taxon S4b Q.bird C 0.0378, certified;
  the 4-taxon repeats of S3 Q.bird and S4b NQ.bird not run (Peter).
- **Scaffold** (run `5a299751`, committed `ec462978`); **pipeline checks** passed, 4 truths (`ec462978`).
- **Pilot** (exploratory, `3719111d`, cut by Peter): every capped NQC fit at its 20 rounds, the default fit
  at 99, which the records first misread (fixed at `1ab3b1a1`); the first run's NQ.bird r1 at its 3 h
  cap, counted; GTR20 crashed upstream (maintainer question 17), rerun unrooted.
- **Not met as listed:** SIM-2's plan, moved by Peter to its own session; S6's list moved there too.
- **Settled (Peter, on the agent's recommendations and the audit's caveats):** smallest effect C 0.00577
  with power measured directly (041); targets off up to TV 0.06 in several directions, site profiles,
  column-context masking at several strengths (one from CLOAK v0.3.0 on BAliBASE 3.0, the CLOAK paper's
  benchmark), 26 against 52 taxa, recovery split by flux; no 190-taxon or discordance arm (045); the
  20-round cap provisional, checked at full size first (039); only Peter loosens a pass line (021).
- **Records:** risk 25 retired, risk 28 (low-flux rates) opened, risk 9 holds the study data's size;
  CLOAK in CLAUDE.md, checked against its README's SHA-256. pytest 386 passed.
- **Next.** Peter downloads BAliBASE (PLAN.md next step); SIM-2's plan in a new session, in plan mode.

## 2026-11-18 (fifth session, unattended): SIM-1 loose ends cleared; SIM-1 audited

- **Loose ends** (`1ab3b1a1`, `f0c61a7d`): `run_state` reads endings from printed rounds; rechecked from a clean commit,
  every NQC fit of both pilot runs ended at its cap, S3c's and S5's labels stand. GTR20 rerun (`ddf0c395`): 9 rounds,
  threshold, lnL 289 below NQC's capped fit on identical inputs. `compositions.tsv` reproduces at clean `1ab3b1a1`.
- **100 genes' rate error** (`explore/pilot_rate_errors.py`): a few mid- and low-flux rates fall toward the domain
  floor, always underestimated, the same pairs across replicates; the top two flux quintiles improved (RMS 0.04, 0.09).
- **Audit** (read-only reviews of code, records against outputs, plan and conclusions): no gate result or SIM-2 input
  wrong; corrections made in their homes (commit message); tests for the certificate threshold and `metrics_of`.
- **For Peter at the close:** Ĉ is not the reversible floor plus C (recommendation 1); the cap is measured at 30 genes
  only (6); S3 unrepeated (7); S4b cannot reach 13.3% at 52 taxa (3); one shift direction (2); 021's Rule sentence
  against its loosened row. **Next.** The close.

## 2026-11-17 (fourth session, evening): pilot done; round endings relabelled; GTR20 upstream crash

- **Pilot** (exploratory, clean `3719111d`, `~/iqtree3-runs/sim1/20261117T165446Z-3719111d-pilot`; 52 taxa, 30
  genes, 3 replicates, 20-round cap): mean Ĉ 0.047 for Q.bird (truth 0, SD 0.0028), 0.078 for NQ.bird (truth
  0.0577, SD 0.0081); held-out lnL 62 to 102 below the truth's; 26 to 48 min, 0.6 GB a fit. Default rounds moved
  Ĉ 0.0004, 0.0005 at 4.9 (contended) and 3.3 times the time. 100 genes: Ĉ 0.0610, 2.4 h, 1.5 GB; 1000 over 10 GB.
- **Endings mislabelled** (my code): every fit recorded "round gain below the threshold" but stopped at its cap,
  gaining 0.097 to 1.06 a round, the default fit 0.026 at round 99 (`explore/pilot_round_endings.py`); fixed by
  `pipeline.round_ending`. `convergence.run_state`'s `-q` label can mislabel a capped fit the same way; earlier
  records from it not checked.
- **GTR20 cell segfaulted:** upstream, maintainer question 17; the pipeline now unroots its tree. 4-taxon S4b
  Q.bird certified at 1e-6 (`explore/screen_endpoint_certificate.py`). **Next.** GTR20 alone; the close with Peter.

## 2026-11-17 (fourth session, morning): pilot cut to finish within a day

- **First pilot run** (`ec462978`, stopped): main Q.bird r1 at defaults, 12,170 columns, 7,515 s, 99 rounds,
  83,534 evaluations, 526 MB, Ĉ 0.0443 (truth 0), log-rate RMS 0.68, held-out lnL -95.8 against the truth;
  main NQ.bird r1 at the 3 h cap, counted, slowed by my running the 4-taxon repeats beside it (my error).
- **Peter cut the pilot** (plan A): linked rounds capped at 20, 3 replicates per truth, NQ.bird r1 also at
  defaults, 26-taxon, 100-gene, GTR20 and memory cells; Level 2 and relaxed dropped (`CODE_PLAN.md` 3.8).
- **Peter decided:** the certificate's activity threshold 1e-6 (`flux.certificate`'s default, 021 and 039
  revised, the first loosening of a 021 row); the HUMAN root; ASTRAL_NEW and the screen's interpretations left
  at the agent's defaults. All 14 screen fits evaluable at 1e-6; flagged S3 Q.bird, S4b Q.bird, S4b NQ.bird.
- **Queued:** S4b's 4-taxon repeat (Peter kept it), the flagged fits' restarts, the cut pilot. **Next.** The close.

## 2026-11-17 (fourth session, unattended, early morning): checks passed; certificate probe; pilot running

- **Pipeline checks** (confirmatory, clean `ec462978`; `~/iqtree3-runs/sim1/*-ec462978-checks-*`): NQ.bird, Q.bird, LG
  and dial:0.5 passed every row; wiring within 1.4e-8 to 9.3e-8 at |lnL| about 1.6e5; taskset 4 seeds against 24.
- **Certificate probe** (`explore/screen_certificate_probe.py`, exploratory): all 10 not-evaluable screen fits
  refit bitwise; certificate fails at activity thresholds 1e-12 to 1e-8, passes at 1e-6 (1 to 24 rows at slack
  4e-11 to 1e-6): bound-active first-order points. At 1e-6, flagged: S3 Q.bird (C 0.0071), S4b Q.bird (0.0343),
  S4b NQ.bird (dC -0.0058); repeats S4b, S3. The threshold is Peter's (039, 021).
- **Running:** the pilot (`ec462978`; main replicate 1 near 2.5 min a round); provisional 4-taxon S4b, S3 on Q.bird.
- **Next.** Peter: the threshold, HUMAN root, ASTRAL_NEW, the screen's interpretations; then repeats, pilot, close.

## 2026-11-17 (fourth session, unattended): scaffold, screen, pipeline code

- **Scaffold** (`5a299751`, 362 s): ASTRAL_NEW rooted on HUMAN, 100 loci, shapes 0.020 to 4.64 (mean 0.45; five within
  4e-5 of IQ-TREE's 0.02 bound), rates 0.027 to 5.0; IQ-TREE's root stem (2.3e-4, unidentified) dropped. Two of my bugs
  cost two reruns (`57d88b60`, `5a299751`).
- **Screen** (exploratory, clean `84be73e4`; `~/iqtree3-runs/sim1/20261117T061309Z-84be73e4-screen-3taxa-*`): 10 of
  14 fits not evaluable, all with rows at a lower bound (converged, certificate 679 to 1.4e5); none flagged (only
  evaluable fits flag). Reversible truth's C: S4b 0.034, S3 0.0071, S1b 0.0051, S2 0.0012 (these four not evaluable),
  S1a 0.0012, S4a 0.0007, S5 0.0006. Repeats deferred to Peter's certificate decision.
- **Pipeline** (`sim/pipeline.py`), reviewed: 1 blocker (checks' gene count), 2 major (peak memory, lost
  records), 7 minor; fixed, but no test of the held-out `parts.nex`. **Next.** Checks per truth, pilot, the
  certificate probe; Peter's decisions.

## 2026-11-17 (fourth session, unattended overnight): recovery passed; bird data; screen code

- **Recovery rerun, gate record** (clean `4ef10188`; `~/iqtree3-runs/sim1/20261117T044637Z-4ef10188-recover-R1-R2-R3-R4-R6/`,
  `20261117T045748Z-4ef10188-recover-R5/`): R1 to R6 passed every row; R4 now converged (projected z-gradient
  3.4e-11, certificate 4.4e-9, largest rate error 4.6e-12); R1 to R3, R5, R6 as in the first run. Commit 4 done.
- **Bird data:** Peter's browser downloads match Dryad's SHA-256; registered; inventory (7,295 loci, mean 543
  columns) committed as `sim/scaffold/compositions.tsv`. The set holds the outgroups HUMAN, ALLIG, ANOCA,
  CHEMY, so the scaffold is rooted on HUMAN with `ASTRAL_NEW` (unattended choices; Peter to confirm).
- **Screen code** (`exact.py screen`); review: 2 blockers in birddata (`.best_model.nex`'s braces hold tree
  lengths, now read from the checkpoint; an import), 1 major, 9 minor; fixed, but for the flag kept at
  0.1 × 0.0577 and part of the test gaps (`screen_fit` itself is exercised only by the runs).
- **Failed.** Two stray `python -` hangs (Store alias), nothing ran. **Next.** Screen, scaffold fit; the pipeline.

## 2026-11-16 (fourth session, continued): SIM-1 recovery, first run; R4 failed; flux finish revised

- **Recovery, first run** (clean `49635fae`; `~/iqtree3-runs/sim1/20261117T014919Z-49635fae-recover-R1-R2-R3-R4-R6/`
  and `20261117T015844Z-49635fae-recover-R5/`): R1, R2, R3, R6 (63 to 105 s) and R5 (54 min) passed every row;
  largest rate error 9e-8, deficits within 4e-9, |Ĉ − C| within 3e-12. **R4 (+G4) failed 2 rows, counted:**
  unconverged (projected z-gradient 2.4e-6) and certificate 0.026 against 0.0055; its deficit was 0.
- **Diagnosis** (`explore/r4_finish_diagnosis.py`, exploratory; Peter chose to diagnose): the finish's stationary
  exit fired at decrement 2e-12 (threshold 5.5e-12), the gradient mostly along stiff directions; one Newton step
  gave 4e-11 and a certificate of 5e-9. Fixed by Peter's choice: decision 042 revised, flux.py's finish keeps
  stepping until the decrement stalls or is zero; a test reproducing it (V2 at n = 3 with +G4) fails before the fix.
- **Next.** Rerun R1 to R6 from this commit; then commit 5, after Peter's Dryad download.

## 2026-11-16 (fourth session, continued): SIM-1 commit 3 passed; commit 4's code

- **Commit 3, gate record.** AliSim exact check at clean `b6ad2070`
  (`~/iqtree3-runs/sim1/20261117T011322Z-b6ad2070-alisim-check/`, 49 s): every asserted row passed. X² over
  400 cells, none pooled: p 0.93 (M1), 0.60 (M1+G4), 0.89 (M2); root composition p 0.83; gate outputs
  byte-identical to frozen in all four; M2's π row bitwise π*. Power at 10⁷ sites 1.0 for all 13 alternatives.
- **Commit 4's code.** `sim/exact.py recover`; R1's development fit passed every row in 70 s (worst rate 6.8e-6
  of its line). Review: no blocker; 7 of 9 findings fixed; R5 stays a separate run; `flux.py`'s cap messages noted.
- **Failed.** A stray `python -` hung on Windows' Store alias with no input; stopped, nothing ran or was written.
- **Next.** `recover` R1 to R4 and R6, then R5, from this commit; records with commit 5's code.

## 2026-11-16 (fourth session): SIM-1 commit 2, the oracle additions

- **Done.** `oracle/simulate.py` (π*, truths, C, the dial, T3 and T1 transports, exact weights for
  mixtures of components, masking), `builtin.frequency_profiles` (C20), `likelihood.tip_arrays` cached
  in both `Objective` constructors; `tests/test_oracle_simulate.py`, 15 tests at lines set in the plan.
  Cache: 16 lnL and gradient arrays bitwise equal before and after. pytest 348 passed (45 s).
- **Failed.** My planning-numbers line read the SIM-1 plan's C20 "0.655" as half the positivity limit;
  it is the limit (0.6549), and at half of it the smallest entry 0.010 and weighted TV 0.16 reproduce.
  Reported; Peter approved correcting the line. Every other planning number reproduced.
- **Next.** Commit 3: π*'s committed file, `sim/alisim_check.py`, M2's fit, the check run.

## 2026-11-16 (third session): SIM-1 planned (decision 044)

- **Done.** SIM-1 planned: AliSim's two-taxon exact check, exact recovery R1 to R6, a 14-fit screen, bird
  scaffold, pipeline, pilot (CODE_PLAN 3.1, 3.8, 4, 5; 021's rows; PLAN.md; archive). Peter chose a
  3-taxon screen with conditional 4-taxon repeats, T3 transport (044), 5 pilot replicates, a 10% flag,
  a discordance scenario.
- **Measured** (exploratory, in memory): truths inside the box; NQ.bird's C 0.0577; a gradient 43 ms at
  8,000 patterns, 0.82 s at 160,000; the check's power. AliSim read: root at π solved from Q.
- **Review:** 1 blocker (partition rates by plain, not site-weighted, mean), 8 major, 13 minor; folded in.
- **Failed.** A stray `python3 -` hit Windows' Store alias with no input (no code ran) and left a file in
  `/tmp`, removed; my 4-taxon cost estimate was three times low. **Next.** SIM-1's commit 2, new session.

## 2026-11-16: risk 25's SIM-1 inputs settled; study fit design (decision 043)

- **Settled (Peter).** Study data OrthoMaM v12 expected, about 1,000 training alignments; `-p` at
  Level 2 on a fixed, rooted species tree, which is also 016's scientific root policy (043).
  Simulation from bird data (QMaker's set: 52 taxa, mean 545 columns), truths NQ.bird, Q.bird and
  LG at NQ.bird's composition; no mammal-derived scaffold or truths, Pfam ruled out (no shared
  species tree; NQ.pfam lost to Q.pfam in nQMaker) (040). Statistic C, summed net flux over total
  flux (041). Sources read: QMaker, nQMaker, Wheeler et al. (MBE), IQ-TREE's partition guidance.
- **Maintainers (via Peter).** More sequences and variable columns go to SIM-1's pilot and SIM-2,
  not the exact checks (20^taxa patterns); AliSim naming checked in SIM-1's pipeline.
- **Next.** Plan SIM-1; risk 25's open items (effect size, perturbations, CLOAK, a taxa arm) by SIM-2's plan.

## 2026-11-16: risk 27 retired; peaks certified in flux space (decision 039)

- **Probe** (`explore/risk27_probe.py`, exploratory, run 2026-11-09 at `ca28887d`; outputs in
  `~/iqtree3-runs/risk27-probe/`): aa_example's Z_e is a chart artifact. Cysteine's dominant
  destination is N at Z_e and K at the peak; C→K's flux at Z_e is 2e-10, so its z-gradient stays
  under pgtol. Flux residual, active set fixed: 2169 at Z_e, 3.2e-8 at the peak. The z climb from LG
  at π* stops at the same point; at pgtol 1e-9 its Newton finish reaches 0.0075 below in 20 steps;
  on V2 and V3 it does not converge (pg 3.6, 0.013), where the flux reference did.
- **Dropped:** `flux.kkt` as the test; its all-rows fit passed N_d (7.6e-7), 1.48 below the peak.
- **Changed (Peter):** `flux.certificate` and its test (pytest 333 passed); decisions 039 and 021
  (line 1e-9 max(1, |lnL|)); risk 27 retired; SIM-1's outline. **Next.** Risk 25's inputs, then SIM-1.

## 2026-11-09: S5 closed; gate at `13799127`

Gate record (binary `25d78d6e`, AliSim baseline; outputs `~/iqtree3-runs/s5-gate/20261109T*-13799127-*`):
- **validate:** V1, V1b, AG, V2, V3 pass (V3 deficit 9.3e-10), 836 s.
- **toy:** pass. L 1e-3 (spread 0); Z_e, Z_e5 one finish step each (pg 9.0e-8, 9.1e-9); F_s, F_e and
  both random starts at −38797.0263964354; open domain +0.031. 381 s + 2654 s.
- **toy300:** pass. L 1e-3; A6 2.5e-11, A7 4.5e-13; random starts at the peak; open +0.014. 108 + 557 s.
- **aa_example:** A6 FAILS, 0.299 > L = 1e-3: Z_e (Z_e5 6e-6 from it) met A5 below F_s = F_e =
  −6958.7324. Label "W stopped short": the flux reference from Z_e reaches the peak, the z climb
  from F_e stays there, lnL rises monotonically along the segment. A7 0, A8 pass; open +0.025.
  844 + 7283 s. Counted; Peter accepted it and S5's close.
- **twopart:** pass. L 1e-3 (spread 0); Z_e5 three finish steps; A6 0, A7 3.6e-12; open +0.044.
  1595 s + 21951 s wall, of which the VM ran about 1.3 h (fits 4447 s): paused about 4.8 h (guest
  uptime 1 h 42 min against 6.5 h), helper holding, no standby logged; values unaffected.
- **Counts:** 26 oracle fits (8 z climbs, 8 F_s and F_e, 4 open, 4 random starts, 2 cross-starts) and
  4 validation fits, all converged; 8 NQC runs exit 0; 1 of 12 same-peak and anchoring rows failed.
- **NQC below the peak** (default, relaxed): toy 10.61, 6.80; toy300 1.35, 0.92; aa 1.48, 1.35;
  twopart 7.92, 4.03; relaxed at the round cap, defaults at the cap (toy) or round threshold; never
  above it (A8); decision 009's first-order label at all 20 labelled endpoints. pytest 332 passed.
- **Face check** (`explore/z_face_check.py`, exploratory; output in `~/iqtree3-runs/s5-z-diagnosis/`):
  at aa's Z_e no lower-bound coordinate gains moved inward alone (best −5.5e-12); cause undetermined
  (PLAN.md risk 27). **Review** of the z finish: no confirmed defect; shortfalls in CODE_PLAN.md 4.
- **Next.** SIM-1 in its own session; risk 25's first inputs and risk 27 from Peter.

## 2026-11-09: S5 gate begun; toy's z climbs fail A5(i); projected Newton finish added

- **Recorded.** `validate` at clean `feec3cd5` (`~/iqtree3-runs/s5-gate/20261108T233337Z-feec3cd5-validate/`):
  V1, V1b, AG, V2, V3 pass (V3 deficit 9.3e-10, projected z-gradient 3.2e-8).
- **Gate, toy `calibrate`** at clean `feec3cd5` (`20261109T011054Z-feec3cd5-toy-calibrate/`, 346 s): A4,
  A5(ii) pass; A5(i) fails on Z_e (2.1e-5) and Z_e5 (1.3e-5), both ended by L-BFGS-B's zero-reduction
  test. L = 1e-3; N_d 10.6 and N_r 6.8 below Z_e, at round caps. Stopped; no `compare`.
- **Diagnosis** (`91177aa0`, `explore/z_climb_diagnosis.py`, 23 s): an ill-conditioned interior tail
  (eigenvalues 3.7e-4 to 161) where L-BFGS-B gains at most one spacing of f; one Newton step: 9e-8, 9e-9.
- **Changed (Peter).** `lbfgsb_fit`'s analytic pass ends with a projected Newton finish (decision 042,
  CODE_PLAN 3.1), with a unit test. **Next.** `validate`, toy `calibrate` and `compare` from this
  commit; then Peter re-assesses the gate's timeline.

## 2026-11-08: V3 diagnosed; the finish's Hessian made central; finish reviewed

- **Recorded.** `validate` at clean `775dea60` (`~/iqtree3-runs/s5-gate/20261108T062232Z-775dea60-validate/`):
  V1, V1b, AG, V2 pass; V3 deficit 4.7e-9, unconverged at projected z-gradient 2.2e-5.
- **Diagnosis** (`3b1eb3c2`, `explore/v3_diagnosis.py`, exploratory). Gradient at the exact truth
  7.6e-12: no rounding floor (the last entry's "Newton's floor" was wrong). From V3's endpoint the
  finish's forward Hessian was damped every step and stalled at 6.9e-6; a central one reached 2.3e-7.
- **Changed (Peter).** Finish Hessian central (`flux.difference_hessian`, forward branch bitwise
  unchanged); decision 042, CODE_PLAN 3.1. A fresh review confirmed it and found four finish defects
  (early stall verdict, lost entry point, restart gain against the moved centre, tied or zero-step
  blockers), all fixed, with re-centring and no finish in the open domain. Flux and driver tests 31.
- **Next.** `validate` from this commit (run after it; result in the gate's entry), then the gate.

## 2026-11-07 (fourth session): S5 oracle and driver; validation fails on V3

- **Done.** `9971e223` oracle flux reference, analytic gradient, `z_gradient`, analytic L-BFGS-B;
  `fa94c697` driver; `7d4c8a90` review fixes (blocker: A6's cross-start given Q for a flux); this
  commit the active-set finish. Suite 330.
- **Changed (Peter).** 042: barrier Newton replaces `trust-constr`, then an active-set finish; 021:
  V1 and V1b by the Lagrangian duality gap, same 1e-9 |F| line.
- **Validate** at `fa94c697` and `7d4c8a90` (`~/iqtree3-runs/s5-gate/`): V1, V1b, V2, AG pass; V3
  reaches the truth (deficit 3.7e-9) but not the stop (z-gradient 1.06e-5, jammed at its faces). The
  finish fixes the faces (125 found) but leaves 2.2e-5: Newton's floor at |lnL| = 5.4e6 (development).
- **Failed.** `trust-constr`, the planned certificate, three barrier and two finish versions (commit
  messages); one patch ran in Windows Python. **Next.** Peter's call on V3 (PLAN.md); then the gate.

## 2026-11-07 (third session): S5 planned (decision 042)

- **Done.** S5 planned and recorded: the balanced-flux reference (NQC's box as 720 linear ratio
  constraints, analytic gradients in the oracle, `trust-constr` with a declared stop), validation on
  known answers, four Level 1 problems, decision 021's S5 rows, an outcome table; decision 042;
  PLAN.md's S5 row, risk 9 and out-of-scope line; CODE_PLAN 3.1, 3.3, 4; plan frozen in the archive.
- **Checked.** Kernel size, the box map both ways, the flux range at S3c case A's peak (1.2e-13 to
  6.7e-2) and the Fréchet adjoint, computed in a scratchpad. A fresh reviewer found 2 blockers (the
  interior point's undeclared stop; the 1e-3 line's evidence) and 13 more findings, all folded in.
- **Failed.** My evidence for the 1e-3 line was circular (P3 starts at P2's peak), and the gradient
  choice first omitted its conflict with PLAN.md's scope; both re-asked. **Next.** Implement S5.

## 2026-11-07 (second session): agent records cleaned up

- **Done.** Records audited against their roles, then cleaned by an approved plan: the questions'
  and risks 23 and 24's evidence moved word for word to the new `docs/agent/UPSTREAM_FINDINGS.md`;
  PLAN.md's status, current state and retired risks cut to what is true now (387 to 330 lines);
  CODE_PLAN.md's date tags dropped, section 4's working rules lifted out of the S3 block, section
  5's offsets replaced by a `git diff` command; CLAUDE.md's driver detail moved to CODE_PLAN 3.4
  and 3.6, its stable identifiers corrected, a between-slices replace rule added (Peter).
- **Checked.** The plan was audited by two fresh agents (25 problems fixed first); a token check
  found nothing lost beyond planned removals; every code citation resolves; a diff review's 12
  wording and pointer fixes were made. **Failed.** CODE_PLAN.md shrank 3%, not the estimated 10%:
  most of its text had no other home. **Next.** S5 (PLAN.md, next step).

## 2026-11-07: simulation scope recorded (decisions 040, 041)

- **Done.** A walk-through of the project's state for Peter; a literature search on simulation in
  substitution-model papers: QMaker, nQMaker and Wheeler et al. 2025 have none, Tinh et al. 2024 is
  the one non-reversible recovery study (what was read and how: Appendix B of the archived plan).
- **Changed.** SIM-1 and SIM-2 after S5 (040); non-reversibility judged against simulated
  distributions (041); 039 extended to them; PLAN.md scope, slices, risks 11 and 24 to 26;
  CODE_PLAN 4 outlines; CLAUDE.md's `simulator/` line; the approved plan frozen in
  `docs/agent/archive/SIM_plan_2026-11-07.md`.
- **Failed.** Nothing in the records; papers not reached are listed in the archive's Appendix B.
- **Next.** S5 (PLAN.md, next step); risk 25's first inputs before SIM-1.

## 2026-10-30 (second session): third audit; NQC refuses `--root-test`

- **Audit:** no blocker, four medium findings, twelve low (two fixed, the rest in CODE_PLAN 4).
- **Changed.** `36a43711`: NQC refuses `--root-test`, which re-fits every branch length after the
  fit, `-blfix` included (008; maintainer question 16). `7cdb9fd6`: the oracle sums π\* left to
  right, as the C++ does; every failing verdict counts in the driver's exit; `permuted` reports
  IQ-TREE's cost order, which reversing charsets leaves unchanged, and asserts turtle bitwise (021).
- **Gate** at `36a43711` (`~/iqtree3-runs/rootfix/20261030-gate-36a43711/`, binary `25d78d6e`):
  pytest 300; unit tests 49 of 49 twice; nqcchecks 442 passed, none failed, Level 1 outputs equal
  to `3db13f51`'s; regression 15 of 15; no sanitizer run (Peter).
- **Failed.** A `conda run` in a stdin-fed script read the script's rest; its rerun overwrote a
  development log. **Next.** S5 (PLAN.md, next step).

## 2026-10-30: the release audit's lower-priority findings

- **Changed.** `dff98bf1`, `a49fa1ae`: regression `compare` fails on a missing baseline run; runs
  13 to 15 (NQC's mixture hooks, `-p --model-joint GTR20`) baselined. `743b6eab`: NQC refuses
  `--lie-markov` (reversing 034 item 5) and a rate model in `--model-joint` (008); tighter driver
  rows and case `options` (021); C1 to C4 record fixes; maintainer questions 13 to 15 (15 is A2).
- **Gate** at `743b6eab` (`~/iqtree3-runs/audit-followup/20261030-gate-743b6eab/`, binary
  `3db13f51`): pytest 265; unit tests 49 of 49 twice; nqcchecks 441 passed, none failed, Level 1
  outputs equal to `db4e7aff`'s; regression 15 of 15; sanitizers only the two upstream findings.
- **Failed.** The plan's A2 mechanism and its `-p` joint-rate claim were wrong, fixed before
  commit; two no-op system Python runs (`python3 -c 1` in Windows, an empty heredoc in Debian).
- **Next.** S5 (PLAN.md, next step).

## 2026-10-29: release audit; threaded export abort fixed (decision 038)

- **Audit** of S0 to S4: one release blocker, NQC runs above one thread could abort at their end
  (the export's bitwise −lnL recheck against the non-reversible kernel's thread-order sum;
  maintainer question 12). The lower-priority findings went to a separate agent (Peter).
- **Fixed** (`6b69c125`): the recheck held to decision 038's line, the matrix check bitwise; case
  `export-threads`; two NaN gaps in the driver closed. On `91ea7d14`: 42 aborts in 175 runs.
- **Gate** at `6b69c125` (`~/iqtree3-runs/thread-export/20261029-gate-6b69c125/`, binary
  `db4e7aff`): pytest 256; unit tests 49 of 49 twice; nqcchecks 367 passed, none failed, `-T 1`
  outputs equal to `91ea7d14`'s, 0 aborts in 175 threaded runs; regression 12 of 12; sanitizers
  only the two upstream findings; 15 smoke runs at `-T 4`, `8`, `AUTO` exit 0 with exports.
- **Next.** S5 (PLAN.md, next step); the audit's other findings stay with the hand-off agent.

## 2026-10-28 (second session): NQC refuses `--runs` above 1

- **Changed** (`10fe190f`): NQC's constructor refuses `--runs` above 1 (decision 008), so such a
  run stops in run 1 before any fit. No shared file changed.
- **Verified** at `10fe190f` (`~/iqtree3-runs/runs-refusal/20261028-verify-10fe190f/`, binary
  `91ea7d14`): every nqcchecks case, 329 asserted passed, none failed, 242 reported (78 min). The
  six new refusals exit 2 in 0.1 s or less with no export; `--runs 1` equals the run without it;
  the four Level 1 rows equal `22f736c0`'s outputs. Regression 12 of 12; the previous entry's five
  crash commands are refused at once (exit 2, no export).
- **Unchanged:** `-S --runs` with a tree search still crashes in upstream's parsimony start tree,
  before NQC's model is built (maintainer question 11).
- **Next.** S5 (PLAN.md, next step).

## 2026-10-28: `reportRun` fixed for runs without NQC; NQC crashes under `--runs`

- **Fixed** (`807b2306`): `reportRun` builds the partition order only once it finds an NQC model.
  Before (turtle `LG+G4 -v`, four partition modes, with and without `--runs 2`) only `-Q --runs 2`
  differed: one extra order block from S4's binary; trees and reports equal to v3.1.4's.
- **Verified** at `807b2306` (`~/iqtree3-runs/reportrun-fix/20261028-verify-807b2306/`, binary
  `22f736c0`): all eight runs equal v3.1.4's; regression 12 of 12; `linked-short,linked-export` 50
  asserted passed, none failed, outputs and exports equal to S4's binary's.
- **Found, not fixed:** NQC with `--runs` crashes in its export diagnostic (one alignment, `-p`, `-q`, `-Q`; S4's
  binary too): upstream leaves the restored tree without a likelihood kernel. `.qmat` is written, `.info` and reports
  are not. `-S --runs` crashes earlier in upstream code for every model (maintainer question 11). Commands and
  backtraces: this commit's message. **Next.** Peter chooses the `--runs` remedy (PLAN.md next step 1); then S5.

## 2026-10-27 (second session): S4 close audited; one record and the driver's default fixed

- **Audit** of the S4 close against the gate's outputs and git: every number in the S4 entry
  reproduces (485 checks, 275 asserted and 210 reported; re-imports; labels; both sanitizer findings
  upstream); budgets and section 5's offsets hold; upstream still at v3.1.4. A read-only review of
  S4's C++ found no high or medium defect. Findings and lower-priority items: this commit's message.
- **Found, not fixed:** `reportRun` builds the partition order before it finds an NQC model, so a
  non-NQC partitioned run at `-v` whose final tree computed no likelihood (`--runs`; read, not run)
  prints IQ-TREE's partition-order block, against PLAN.md constraint 4. Peter chooses the remedy.
- **Fixed:** CODE_PLAN 2.2's `-b 1` statement; `nqcchecks.py` now runs every case by default,
  `short` and `linked-short` included (about 85 s more; first full default run at S5's gate, Peter).
- **Next.** The fork workflow on this push; then the `reportRun` issue; then S5.

## 2026-10-26 to 2026-10-27: S4, export, re-import and report (gate G3, close; first release candidate)

- **Done.** S4 planned and approved with ten choices by Peter (decisions 008 to 010, 021; CODE_PLAN
  1.2, 2.2, 3.5): `fa025168` records, oracle; `4fb8df00` C++; `c46366e4` driver; `a0ebf5cf` review
  fixes. Corrected while planning: 010's reason (`-m FILE` re-solves π) and `restart`'s older run.
- **Gate** at `a0ebf5cf` (`~/iqtree3-runs/s4-gate/20261027T043226Z-a0ebf5cf/`, keep-awake on, binary
  `e31974dd`): `nqcchecks.py` 21 cases, 275 asserted passed, none failed, 210 reported (4632 s); its
  default list leaves out `short` and `linked-short`, run after it from the same commit and binary
  (47 passed, 32 reported); regression 12 of 12, no `.NQC.*` file; unit tests 49 of 49 twice; pytest
  240; sanitizer build 881 s, run 6048 s (NQC cases passed), scan: question 4's report (65) and an
  upstream finding on the `-b` path, reproduced unmodified with LG (maintainer question 10).
- **Asserted, export:** Level 1 re-import within 7.8e-16 of `accepted_score` (aa_example; the frozen
  v3.1.4 binary prints the same) and 3.4e-16 (`-S`); `-q` via the oracle 3.5e-16; file residuals
  ≤ 4.3e-16; π row bitwise, `.info` equal to the checkpoint; gradients within 021's line (worst 1.0e-3
  of it); labels as the oracle's; `--undo` `.qmat` byte-identical; outputs equal to S3c's binary's.
- **Labels:** the three fitted exports "first-order stationary at the optimizer's tolerance" (3.4e-5
  to 3.8e-5 against 1e-4), the no-fit start "unclassified" (5.4e-3), so CODE_PLAN 3.5's fallback was
  not needed. Reported: no "does not match" line; π solved from the file within 1.5e-15 of π*.
- **Fixed before the gate:** the linked export's `fixed` (development runs); a review's one-line
  `.info` values, non-finite scores, toolchain rule. The laptop restarted during a development run
  (rerun). Two stray commands ran a system Python on empty or no-op input (Windows `python`,
  stopped; Debian `python3 -c 1`); no project code ran.
- **Release audit** (PLAN.md software criteria, all met): residual maxima 5.9e-16 (S1), 7.5e-16
  (S2), 6.2e-16 (S3b), 4.2e-16 (S4); fixed-Q lnL against the oracle ≤ 1.06e-15 (S2), 1.7e-16 linked
  (S3b); nesting from GTR20, first lnL 2.4e-11 above, final 60.46 above (S3a); 360 counted once
  (S3b); π* bitwise to export (S3a, S3b, S4); Level 1 re-import (S4); regression 12 of 12 after every
  C++ change; cost 0.97 to 1.02 per evaluation (S3c). **Next.** Peter pushes; plan S5.

## 2026-10-26: S3c, profiling against NONREV (gate G3, close)

- **Done.** Profiling by the scaled design Peter approved on 2026-10-25 (`0b0048af`, its message):
  `profile/profiling.py`, 31 tests (227 pass); gdb counts `PartitionModel::targetFunk` in the
  frozen `81729f4b`. This commit closes S3c; S-3 stays failed, accepted by Peter under 039.
- **Gate** at `0b0048af` (`~/iqtree3-runs/s3c-profile/20261026T080239Z-0b0048af/`), keep-awake
  helper on, tree clean throughout: windows 52 min, 97 asserted passed; turtle fits 38 min, 49;
  10-set fits 2 h 53 min, 25; none failed. NQC's key equals gdb's hits in every counted NQC run;
  NONREV's per-partition calls are 3 × its linked ones; plain and counted runs bitwise equal; a
  gdb stop 0.31 ms (8% of a turtle evaluation); every timed run kept CPU ≥ 0.93 of wall time.
- **Per evaluation**, NQC to NONREV at `-T 1`: turtle 0.97 and 1.00; 10, 30, 100 alignments 0.98
  to 1.02; all within 1.25. Linear, 2.52 to 2.57 ms per 500-column alignment; `-T 4` on the
  100-set 2.5 to 2.6×. Stated beforehand: equal across set sizes (held), largest on turtle (not).
- **Per fit:** turtle 0.26 to 0.94 (8 configurations); 10-set 0.39, 0.94 (L1 `-S`, `-q`), 0.34,
  1.09 (L2 `-S`, `-p`); none above 2. Each follows the evaluation-count ratio (0.27 to 1.08),
  except turtle L2 `-S` `+I+G4`: 0.65 against 1.08, NONREV 172 s outside evaluations, NQC 81 s.
  NONREV ended at the `-S` 10-round cap in all 6 `-S` runs, NQC by threshold in 2 to 9 rounds; on
  the 10-set NQC's `-q`, `-p` fits hit the 99-round cap, NONREV's stopped at 44, 39 (risk 24).
- **Reported:** NONREV +19 free parameters everywhere; no fall, switch, ASSERT or abort; NONREV's
  rates at its 1e-4 bound, 201 to 239 of 380 (turtle), 33 to 36 (10-set). Final lnL, not a model
  comparison (039): NONREV 8 to 22 above NQC on the 10-set, below on turtle `-S` (its cap).
- **Extrapolation** (labelled; a million columns, 20 taxa, `+G4`, evaluation time only, 32 cores
  at `-T 4`'s efficiency 0.64 to 0.66): 5.0 to 5.1 s an evaluation; a `-S` fit at its cap 0.8 h
  (NQC), 1.9 h (NONREV); a `-p` fit at 99 rounds 5.6 h, 13 h; about 10.6 GB. Risks 5, 18 retired.
- **Failed or fixed before the gate:** a development run lost 55 s to a pause (now a CPU guard);
  stop-cost ratios; per-round counts (review). A stray command opened Windows' system Python,
  empty; no code ran. **Next.** S4 (PLAN.md next step).

## 2026-10-25 (continued): default domain [1e-5, 1e5]; decision 039

- **Domain** (`0e9fb159`; decisions 007, D03, 025): `nqc_domain_hi` defaults to 1e5 and the oracle
  mirrors it; the toy comparison and the stopping study name the old box [1e-5, 10], so they
  reproduce. No sanitizer build (Peter): only a default value and a help string changed.
- **Verified** from the clean commit (`~/iqtree3-runs/domain-change/20261025T213903Z-0e9fb159/`, keep-awake on,
  80 min): build (binary `81729f4b...`); pytest 196; unit tests in both variants; case A's box run reproduces the
  pilot bitwise, its script exiting 1 on S-1 and S-2 under the development limits as in `57e4855f`'s run;
  `nqcchecks.py` 21 cases, 236 asserted passed, none failed, no switch, fall or ASSERT; regression 12 of 12. At default
  settings the new default ends +2.73, +0.55 (aa_example L1, turtle `-p` L2), −1.98, −1.38 (turtle `-S` L1, L2) against the old.
- **Decided** (Peter): decision 039, NONREV's optimization process kept and S7 declares one stopping
  protocol (risk 24); risk 22 retired. **Next.** Push; S3c's profiling (PLAN.md next step).

## 2026-10-25: S3c's first part, cases B and C; default domain decided

- **Run** (`~/iqtree3-runs/explore/20261025T024937Z-57e4855f-casesBC/`, clean `57e4855f`, 85 min,
  `--timeout 21600` added by Peter): 16 of 17 asserted passed (oracle matches; S-1 +9.93 B, +0.24 C;
  S-2 0.528, 0.565; peak order). **S-3 failed, case B:** the relaxed box run ended by the `-S`
  threshold at round 87, 0.479 below P0, in alternating gains of one step a round (724 evaluations);
  not shown NQC-specific (the climber gained 0.48 from it; C and wider B runs reached the cap).
- **Risk 22.** Box cost A 0.187, B 0.245, C 0.229 (upper edge, rows W and C); P1 within 0.022, 0.017,
  0.013 of the best peak; clean runs. IQ-TREE's endpoints 0.77 to 4.2 below the peaks, 0.67 to 2.5
  relaxed; NONREV's relaxed fits stopped on zero-gain rounds (question 7).
- **Decided** (Peter): default domain [1e-5, 1e5]. **Next.** The domain change; risk 24 explained.

## 2026-10-24: S3c's first part begun, the stopping study and risk 22's evidence

- **Done.** Risk 22 and early stopping explained; S3c's first part planned and approved (CODE_PLAN
  4; PLAN risks 22, 24, question 7). `a7614b9f`: `lbfgsb_fit`, a test-only L-BFGS-B climber, and its
  tests (196 pass); the driver `explore/convergence.py`. Fork workflow on S3b's close passed.
- **Corrected.** S3b's "0.193 ..., a box cost" (`reread`, clean): box rounds +0.0106, +0.0095, stop
  below 0.01; wide 19 rounds, +0.0139 to +0.0100; one step a round; dfpmin's test 8.5e-5 < 1e-4.
- **Pilot, case A** (`~/iqtree3-runs/explore/20261024T222824Z-a7614b9f-pilotA/`, 8 asserted pass):
  box peak P0 −6958.898, 4.05 above NQC's default fit, 2.31 above 300 relaxed rounds; NONREV relaxed
  +3.24, at its cap. P1 +0.165, P2 +0.022 (cost 0.187, rows C and W), P3 +8e-6; P2w 0.30 below P2.
  Climbs 56 min on 11 workers. The single-alignment report omits the last round's gain (< -me).
- **Next.** P1b [1e-6, 1e6] added (Peter); cases B and C in a new session (PLAN.md next step).

## 2026-10-23: S3b, linked training (gate G3, first part)

- **Done.** S3b as recorded, with eight interpretations Peter approved (CODE_PLAN 3.5, 4).
  `64dfcac3` oracle and twopart data; `7388dd52` C++ (`LinkedModelHooks`, two `PartitionModel`
  calls); `054914de` driver and review fixes; `fb5bf76d` gate fixes. This commit closes S3b.
- **Gate** at `054914de` (`~/iqtree3-runs/s3b-gate/20261023-054914de/`), keep-awake on, paused
  about 9 min by Peter: `nqcchecks.py` 21 cases, 236 asserted passed, 2 failed, 220 reported
  (6308 s); regression 12 of 12; unit tests 44 of 44 twice; 192 Python tests; sanitizer build
  894 s, run 9451 s, scan with no report in new code.
- **Gate failures, all in the driver.** S3a's refusals of `--model-joint` and `--link-model`,
  lifted by S3b, failed in both builds; the sanitizer stopped linked-short's `-S` fit at an
  upstream bug (maintainer question 6). `fb5bf76d` removed both and ran that fit without `-v`;
  clean reruns there: refusals 25 of 25; under the sanitizers refusals and linked-short 35 of 35.
- **Asserted, new (143).** Linked seed −lnL against the oracle under `-S` and `-p` (≤ 1.7e-16);
  steps bitwise decision 005's; gradient lines; Level 1 accepted scores against the oracle
  (≤ 3.4e-16); π*, coordinates, references and residuals (≤ 6.2e-16) in every struct at every
  numbered checkpoint; counts 360 to 416; `-S` `+I+G4` restore in 10 blocks; reversed twopart
  bitwise; turtle threads and reversal within 038's lines; resumed counters; refusals.
- **Reported.** Turtle seed at `-T 3`, `-T 4` bitwise equal to `-T 1`; five `-p` Level 2 fits at
  `-T 4` print `-T 1`'s final lnL (accepted ≤ 5.8e-14 relative; NONREV's printed spreads 0.27 to
  0.66); `--link-model` equals `--model-joint`; one record per fit; no fall, ASSERT, abort, switch.
- **Risk 22.** Turtle, box then 1e-8,1e7: `-S` Level 1 −4806.088, −4808.070; `-p` Level 2
  −4872.436, −4871.888; `-S` Level 2 −4800.048, −4801.432. Box warm starts gain 0.012 to 0.054
  (stopped early); at 1e-8,1e7 ≤ 0.013 more, except aa_example Level 2 (8e-5 less) and turtle `-p`:
  0.193 more in 19 rounds against 2, both ended by the 0.01 round rule, so not separable from stopping.
- **Found.** `-S` takes the `+I+G` multi-start (S3a-close note corrected); `-q` Level 1 and `-p`
  `+R4` hit the 99-round cap, late fits gaining ~0.014 and ~0.018 (S3c). **Next.** S3c (PLAN.md).

## 2026-10-22 (seventh session): S3a, one alignment complete (gate G2)

- **Done.** S3a as recorded. `f321532c`: the oracle's FreeRate categories. `bb89e2d9`, `17737325`:
  the C++ (one record per fit, the `reportRun` summary, the full checkpoint record, ModelFinder
  and unlinked refusals). `39c367c5`: the driver's S3a cases. `4749f222`: the review's fixes, with
  decision 003's `fixed` key. This commit closes S3a.
- **Gate** at `4749f222` (`~/iqtree3-runs/s3a-gate/20261022-4749f222/`), keep-awake helper on:
  `nqcchecks.py`, 12 cases, 95 asserted checks passed, none failed, 80 reported (1553 s);
  regression 12 of 12 (512 s); unit tests 44 of 44 in both variants; 188 Python tests; sanitizer
  build 927 s, run 5137 s with its 53 asserted NQC checks passed, scan showing only maintainer
  question 4's upstream report (62 times). The fork workflow follows the push.
- **Asserted, new:** the `+R4` seed against the oracle; free `+R4` Level 2 (400 parameters);
  nesting, first lnL 2.4e-11 above the GTR20 evaluation (−7004.378971513472; line 7.0e-5), final
  60.46 above; restarts with another target or domain refused by the restore; six refusals.
- **Reported:** `--undo` repeats the summary; S2's checkpoint restores with start and optimizer
  scores unknown and its accepted score kept. Skewed target: 98 fits, −7963.37 to −7269.02,
  bounds 3, 3, 0. Risk 22, box against 1e-8,1e7: Level 1 −6962.944 and −6960.608; Level 2 `+G4`
  −6938.229 and −6938.523; nesting +61.37 (127 at the lower bound) and +60.46. The wider domain
  ended lower twice: local stops (D09 item 3). No fall, scaling-squaring, ASSERT or abort.
- **Failed.** The new `-fs` test found the refusal naming the wrong cause; the review found five
  driver gaps, one an oracle check skipped silently; all fixed before the gate. Commit messages
  miscount development checks: 37, not 39 (`bb89e2d9`); 15, not 20 (`4749f222`).
- **Found.** Sanitizer build 15 min, not 4 h; with `-b 1` a summary follows each of two reports.
- **Next.** S3b, prompt in PLAN.md. After the close Peter kept `restore_check` asserted and added
  risk 22 warm starts to S3b (CODE_PLAN.md section 4).

## 2026-10-22 (sixth session): S3 planned as three slices

- **Done.** S3 planned and approved as S3a (one alignment), S3b (linked training), S3c
  (profiling), each gated. Peter chose a `reportPhyloAnalysis` summary, Level 1 re-import tests
  and refusing unlinked partitions. Recorded in PLAN.md, CODE_PLAN.md (1, 2.2, 3.5, 3.6, 4, 5),
  DECISIONS.md (003, 005, 008, 010) and the frozen plan in `docs/agent/archive/`; risk 23 added.
- **Vetting.** Three code surveys; two draft reviews (17 C++, 14 test findings), all folded in; a
  fresh subagent's check of the records against the plan, whose 32 points were fixed.
- **Failed.** The draft's summary site printed per bootstrap replicate, its nesting test read the
  last fit's start, and its threads runs would have run at `-T 1`; all corrected.
- **Next.** S3a, in a new session with the prompt in PLAN.md's next step.

## 2026-10-22 (fifth session): pre-S3 decisions

- **Done.** Probes on the frozen binary and the oracle; Peter decided risks 19 and 22's tests:
  - Decision 038: thread counts compared at a fixed point. Upstream evaluations there differ by
    at most 1.3e-16 relative at `-T 4`, but none of 18 joint NONREV fits matched `-T 1`.
  - Decisions 025 and 023: nesting in a widened domain; one reported skewed-target fit. Risk 22
    is now the production domain, a required full decision before S4 is planned.
  - S3's list gains profiling against NONREV (thresholds 1.25, 2, 3), `+R4` and risk 22 evidence.
  - Scripts `explore/thread_counts.py` and `explore/skewed_targets.py`; file-length limits removed.
- **Failed.** My first risk 19 advice (assert Level 1 fit equality) failed: Level 1 also varies.
- **Next.** Plan S3 in plan mode, starting with S3-1; then Peter decides risk 22 before S4.

## 2026-10-22 (fourth session): Actions back on, fixedeq's first run

- **Done.** The fork's banner now read "Workflows on this fork have been disabled" (inherited
  upstream workflows waste compute) and offered a re-enable, so no Support request was needed.
  - Peter re-enabled Actions and switched off upstream's Build (7 jobs, three on macOS, on every
    push) on the fork's Actions page; `ci.yaml` is unchanged. No decision entry, at his choice.
  - Pushed `f7df75d0` and `76dd4301`. fixedeq run 39817703469 passed: unit tests 44 of 44 in both
    variants; oracle 184 passed, 1 skipped (probe (g) record is local); NQC seed 11 of 11 checks.
- **Found.** GitHub's trigger for the disable is not public; Build's load is the inferred cause.
  `actions/checkout@v4` warns that Node.js 20 is deprecated and is forced onto Node 24.
- **Next.** Unchanged: Peter decides risks 19 and 22, then S3 is planned, starting with S3-1.

## 2026-10-22 (third session): agent records restructured

- **Done.** Reviewed the agent documents at Peter's request, then the restructure he approved:
  - DECISIONS.md: the 1451-line append-only log moved unchanged to `docs/agent/archive/`; a
    441-line rulebook, edited in place, replaces it, with a number map that resolves every number.
  - PLAN.md 358 → 248 lines: maintainer questions split from open risks; the S2 gate numbers moved
    to the S2 entry below; S3-1, the risk 7 and 12 checks and the post-fit hook question moved to
    CODE_PLAN.md section 4. FILE_INDEX.md deleted. CLAUDE.md gains "Records": homes and budgets.
  - AA_MODEL_INFERENCE.md 4.1 corrected: `convfreq` floors only under `--inc-zero-freq`.
- **Failed.** The plan's size estimates were low (DECISIONS.md 441, planned 320; CODE_PLAN.md 527,
  planned 440), so the budgets were set from the results. A review subagent found 14 losses or
  drifts in the first draft, among them decision 021's checkpoint rule stated too broadly; all
  were fixed.
- **Next.** Unchanged: Peter decides risks 19 and 22, then S3 is planned, starting with S3-1.

## 2026-10-22 (second session): S2 close-out checked, records corrected

- **Done.** Checked the S2 close-out against the repository, the gate output, Windows' event log
  and GitHub; every claim held.
  - `test_scripts/fixedeq/nqc/fitrecords.py`, with 3 tests, reads the fit records of saved
    `nqcchecks.py` runs (`fitrecords/` in the S2 gate directory). It reproduces PLAN.md's
    corrected values, which had been computed by hand, and reads the restored `+I+G4` model from
    its checkpoint.
  - Decision 036 withdraws decision 030's claim about the legacy step; decision 037 records the S2
    shortfalls left to S3-1. The index marks every entry that 035 to 037 qualify.
- **Found.** In Level 2 the checkpoint's `accepted_score` precedes the round's rate and branch
  updates (66.9 below the final score in the short `+I+G4` run). Recorded in PLAN.md's S3-1 list
  and S4 step, CODE_PLAN.md section 2.2 and model/CLAUDE.md.
- **Next.** Unchanged: Peter decides risks 19 and 22, then S3 is planned, starting with S3-1.

## 2026-10-20 to 2026-10-22: S2, the first compiled model (gate G2)

- **Done.** S2 as planned and approved (decisions 030 to 034, `56259ab7`).
  - **Commits.** `3edf321b`: the oracle's NQC objective and toy calibration. `cd4c6823`: the NQC
    class and its hooks. `35d4a1bf`: the check driver, sanitizer step and CI job. This commit
    closes S2: decision 035, records, and a CMake flag for the CI job.
  - **Gate** at `35d4a1bf` (`~/iqtree3-runs/s2-gate/20261021-35d4a1bf/`):
    - every asserted NQC check passed;
    - regression passed 12 of 12;
    - the unit tests passed in both builds, and all 182 Python tests passed;
    - the sanitizer rerun found only risk 20's upstream report.

    Asserted checks: root; seed, IQ-TREE's first log-likelihood within 1.06e-15 relative of the
    oracle's in five setups; gradient at the seed and near zero; target; 21 refusals; Level 1,
    Level 2 `+G4` and `+I+G4` fits; the toy fit against the oracle's port (difference 1.9e-6
    against a line of 3.9e-4). The sanitizer rerun (`sanitizer-rerun/`) covered regression runs
    2 and 4, the 16 differential cases, probe (a), and the NQC root, seed, target, refusal and
    short cases. (Moved here from PLAN.md on 2026-10-22.)
- **Failed.** The first sanitizer run had no keep-awake. Modern Standby froze it 16 s into probe
  a5, and a Windows restart ended it, so its NQC cases never ran. It was rerun on 2026-10-21 with
  a keep-awake helper: 4899 s, with no standby.
- **Corrected.**
  - The check driver's `results.md` double-counts fits, reads the `+I+G4` residuals from the last
    start, and checks π* from the class's own copy. Recomputed by `fitrecords.py` (`fitrecords/`
    in the gate directory; run from a dirty tree at `50515d07` before the script's commit
    `f7df75d0`, rerun clean at `5c108536` on 2026-10-29 with identical results): the three fit
    runs made 6, 6 and 171 fits; over all 171 fit records
    the largest residuals are 2.8e-16 (‖π*Q‖∞), 6.7e-16 (row sums) and 4.4e-16 (mean rate); the
    restored `+I+G4` model has 1 coordinate at the upper bound, none at the lower, and residuals
    of at most 2.5e-16 as the oracle computes them. The bitwise `state_freq` guard held and every
    run exited normally. The Level 1 score IQ-TREE prints is 0.006 below the accepted score: the
    round loop kept fit 6 and printed the previous round's score.
  - Decision 030 says the legacy step near zero falls orders of magnitude outside the line. It
    does not, because the line's rounding term grows as 1/h; the measured relative errors were
    9.5 for the legacy step and 3.0e-4 for the scaled step. The control stays reported, not
    asserted.
  - Decision 035 records two departures, from decisions 031 and 022.
- **Next.** Peter decides risks 19 and 22; then plan S3, starting with S3-1 (PLAN.md, next step).

## 2026-10-20 (eighth session): read-only GitHub access for agents

- **Done.** Agents can now read the fork's Actions runs, logs and settings.
  - Windows `gh` uses Peter's fine-grained, read-only token, limited to the fork.
  - `.claude/settings.json` allows the read commands and denies PR, issue and API writes.
  - CLAUDE.md records the setup.
- **Found.** GitHub itself has disabled Actions on the fork.
  - The Actions page reads "GitHub Actions is currently disabled for this repository. Please
    reach out to GitHub Support for assistance."
  - The repository's own setting, which is all the API shows, still reads enabled.
  - The last run was on 2026-10-08. Pushes 975971f8 (2026-10-19) and b4299e32 (2026-10-20)
    created no check suite.
  - The reason and the date it was disabled are unknown.
  - Build's 2026-10-08 failure was Windows-only: Chocolatey returned 503 while installing LLVM.
- **Next.**
  1. Peter asks GitHub Support for the reason and to re-enable Actions.
  2. Once Actions is re-enabled, check fixedeq's first run.
  3. Plan S2.

## 2026-10-19 (seventh session): S1, the pure mathematical core

- **Done.** S1 as planned and approved.
  - **Commits.**
    - `bbf3623c`: the fixture generator and the oracle's κ.
    - `c349e41a`: 27 fixtures and the target cases, from the clean tree.
    - `6c8d3af4`: `model/fixedeqchart.{h,cpp}`, `unittest/`, the `unittests.py` driver, and the
      CODE_PLAN specification.
    - This commit: the fork workflow and the records.
  - **Gate,** at `6c8d3af4` (`~/iqtree3-runs/unittest/20261019T180400Z-s1-gate/`):
    - 44 of 44 tests passed in Release and ASan+UBSan, with no sanitizer reports.
    - All 174 Python tests passed.
    - The worst Q error was 2.2e-11, against a limit of 2.0e-9 (near-reducible, κ 2.0e5), at
      most 3.6e-2 of any limit.
    - The worst residual was 5.9e-16.
- **Failed.** Two step assertions encoded the agent's false claim that h = h₀ exactly when
  |x| ≥ h₀; the code was right. Peter approved an exact-displacement check (TwoSum) instead.
- **Next.**
  1. Peter pushes.
  2. Check the workflow's first run; its micromamba lock route is unverified.
  3. Plan S2.

## 2026-10-07 (sixth session, closing): lighter process

- **Done.** Applied the 16 changes Peter approved:
  - the global `~/.claude/CLAUDE.md` (outside the repository): ten-line changelog entries, a
    commit per finished piece of work, kept-script provenance for scientific numbers only, and
    AI disclosure once per milestone;
  - CLAUDE.md: a tiered reading list, `--allow-dirty` for development checks, and the G0
    manifest frozen;
  - PLAN.md: shortened from 411 to 295 lines (header, current state, recap lists, resolved risks
    2, 3, 4, 6, 10 and 13 to 17);
  - DECISIONS.md: an index and a bar for new entries;
  - the CHANGELOG.md and AI_DISCLOSURE.md headers.
- **Failed.** Nothing.
- **Next.** Peter pushes when ready, then the agent plans S1 (log-ratio chart only).

## 2026-10-07 (sixth session, continued): goal alignment check, decisions 028 and 029

### Done

**Alignment check.** Peter asked whether the plan matches his statement of the goal. As he put
it, the goal is nQMaker's inference reused almost entirely, with one substantive change (the
optimizer proposes 360 log-ratios, which become the jump matrix K, then ν, then Q at π*) and a
minor one (starts rebuilt at π*).

The plan was compared with that statement and with his two slide decks, which the maintainers
accepted.
- **Aligned:**
  - the reuse of the likelihood, optimizer and linked paths;
  - the chart, with π* fixed and used as the root;
  - LG at π* and the GTR20 incumbent as starts;
  - the target's provenance.
- **Required by the variable change but not named in the goal:**
  - the scaled derivative step, since IQ-TREE's step is 1e-4·|x| (`utils/optimization.cpp:928`);
  - coordinates as checkpointed state.
- **Beyond the goal:**
  - compiled positive-ratio and T3 charts (D01, D04);
  - restoring the start after a fall, and an optimizer edit (decision 009).
- **Deferred:** rebuilt WAG and JTT as ModelFinder candidates (S6).
- **Not met:** the deck's condition that the domain contain the GTR20 start (risk 22).

**Peter's choices.**
- **Decision 028:** the log-ratio chart only. No compiled positive-ratio or T3 code; the Python
  versions stay as test references.
- **Decision 029:** a fit that ends below its start is reported, not restored, as IQ-TREE does
  (`model/modelmarkov.cpp:1199-1235`), and `utils/optimization.{h,cpp}` is never edited.
- **Guide candidates:** rebuilt WAG and JTT stay in S6.

**Commits** (not pushed):
- `8f46a516`: decisions 028 and 029, with PLAN.md and CODE_PLAN.md updated to match:
  - PLAN.md: scope, deferred and out-of-scope lists, change map, S5 row, risks 7, 14 and 22,
    current state.
  - CODE_PLAN.md: sections 1.1, 1.2, 2.1, 2.2, 3.1 and 3.2.
  - Two strings in `manifest.py`.
- `1e45c775`: the manifest regenerated from the clean tree.

All 166 fixedeq tests pass.

### Failed

Nothing.

### Next

1. Peter's second alignment question, before S1.
2. Plan S1: the pure module with the log-ratio chart only, its fixtures with κ, the oracle's κ
   function, and the fork workflow.
3. Before S3, Peter: risk 22, now more pressing because nothing restores a start that the fit
   falls below. Also settle whether S3's `PartitionModel` post-fit hook is still needed now that
   it only reports.

## 2026-10-07 (sixth session): S0 records closed out

### Done

**Review of S0's completion.** At Peter's request, a check of whether S0 was complete before S1.
Every "done when" item had evidence, and nothing S1 needs was missing. The gaps were in the
records:
- the fifth session was uncommitted;
- the measurement behind decisions 026 and 027 had not been kept;
- the G0 manifest predated both decisions;
- the slide decks were untracked;
- there were two document defects.

The tests and regression runs were not rerun for the review; their status rests on the fifth
session's audit.

**Commits** (not pushed, at Peter's choice):
- `d75987f0`: the fifth session's documents, `explore/thresholds.py`, and Peter's two Beamer decks
  in `docs/agent/design/presentation/`. The decks are registered in `docs/agent/design/README.md`
  with their SHA-256. The README notes that its "Part 2 Backup B" citation belongs to an earlier
  draft: this Part 2 has only Backup A, whose presenter note carries the toy comparison. The commit
  also fixes a split row in the `CODE_PLAN.md` section 1.1 table, and PLAN.md's labels line, which
  named the old HEAD `4c5f061f`. `git diff 63c330d9 HEAD` showed no IQ-TREE source file changed.
- `83539476`: `manifest.py` now records decision 026's pass lines and decision 027's start policy.
  It computes where decision 025's incumbent lies in the domain from probe (g)'s checkpoint, and
  points to the frozen sanitizer binary in `~/iqtree3-baseline-asan/`. A new test in
  `tests/test_manifest.py` checks the checkpoint's rate layout against probe (g)'s report.
- `93db60f3`: the manifest regenerated from the clean tree at `83539476`. Only the intended fields
  and the provenance changed.

**Evidence for decisions 026 and 027 kept.** `thresholds.py` was rerun from the clean tree at
`d75987f0` (header `clean True`), with output kept in
`~/iqtree3-runs/explore/20261007T221213Z/thresholds.txt`. Every number recorded in decisions 026
and 027 and in risk 22 reproduced, including:
- Q differences of 7.8e-15 (ordinary) and 3.8e-11 (near-reducible, κ = 2.0e5);
- a worst residual of 4.0e-16;
- LG at 3.51 and 2.32 from the box edges;
- the incumbent with 146 of 360 coordinates outside the box, from -15.94 to 11.65.

**Tests.** 166 fixedeq tests pass: the audit's 165 and the new manifest test.

### Failed

Nothing failed. Not checked: upstream CI on the fork, because `gh` is not installed.

### Next

1. Peter: push `nq-constrained-pi` when he chooses, then check the fork's Actions page.
2. Plan S1 (the pure module, its fixtures with κ in each header, the oracle's κ function, and the
   fork workflow) for Peter's approval.
3. Before S3, Peter: risk 22.

## 2026-10-05 (fifth session): S0 audit, decisions 026 and 027

### Done

**Audit of S0.** At Peter's request, an independent check that S0 is complete and S1 can start.
Rerun from the clean tree at `9783ac6a` (outputs in WSL `/tmp/s0audit/`, temporary):
- **Code and upstream:** no IQ-TREE source changed since `63c330d9`, and upstream `master` is
  still `63c330d9`.
- **Binaries:** the frozen binary's SHA-256 matches its record, and `~/iqtree3-build/iqtree3`
  is identical to it.
- **Environment and tests:** the environment matches `environment.lock.txt` (45 packages), and
  all 165 fixedeq tests pass.
- **Differential and regression:** the 16 differential cases agree within 9.8e-16 relative. A
  fresh `regress.py run` of all 12 runs from the Release build passes `compare` against both
  baseline files; run 11 gave -4974.8833, inside its known spread.
- **Records:** the raw outputs cited in the record exist, the probe results file matches this
  changelog, and the G0 manifest covers every item of gate G0.

Risk 20 was found harmless to NQC by reading. The indeterminate `is_reversible` is used only in
`rates && old_reversible` (`model/modelmarkov.cpp:112`), and the constructor sets `rates` to null
first (line 47). `gh` is not installed, so upstream CI on the fork was not checked.

**Sanitizer binary frozen.** `regress.py freeze` copied the unmodified sanitizer binary to
`~/iqtree3-baseline-asan/` (SHA-256 `323dce82…`, equal to the G0 manifest's), with its
`sanitizer-build.json` and `CMakeCache.txt`. The S2 sanitizer build would otherwise overwrite the
only copy. `CLAUDE.md` notes it.

**Pass lines, domain and start policy.** Explained to Peter in chat which settings ship and how
IQ-TREE handles bounds and starts today. Wrote `test_scripts/fixedeq/explore/thresholds.py`
(exploratory, read-only) and ran it in `iqtree3-fixedeq` (seed 20261005):
- **Q differences:** two correct routes to the same Q differ by up to 7.8e-15 on ordinary cases
  and 3.8e-11 on a near-reducible case (κ = 2.0e5).
- **Residuals:** the worst was 4.0e-16 in every case.
- **Target sums:** the turtle target at 8, 6 and 4 decimals sums to 1 − 1e-8, 1 + 1e-6 and
  1 + 2e-4.
- **Starts and fits in the box:** LG at the target lies inside (3.51 and 2.32 from the edges),
  and so does NQ.pfam. Probe (g)'s fitted GTR20 on `aa_example` has 146 of 360 coordinates
  outside, and 87 of its 190 exchangeabilities are at GTR20's floor.

Peter's choices, recorded:
- **Decision 026, the compiled pass lines.**
  - Residuals at most 1e-10 in tests, reported and never used to reject.
  - Q, round trips and the chart against the positive chart within max(1e-12, 1e-14 κ), with κ in
    each fixture's header.
  - Decision 006's 1e-6 target-sum line kept, parsed only in the new code, with an empty
    frequency string passed to the `ModelProtein` base so the shared reader never sees the target.
- **Decision 027, the domain and start policy.**
  - The box stays [log 1e-5, log 10], IQ-TREE's own constants.
  - No start check and no margin: the start is evaluated as given and the line search clamps
    trial points, as for every model.
  - This supersedes one sentence of 007 and revises D03's start clause under the synthesis's
    change rule.

PLAN.md: constraint 8, risks 8 and 17, new risk 22 (the nesting start lies mostly outside the
box), the decision list, current state, and next step. `CODE_PLAN.md`: sections 1.1, 2.1, 2.2
and 3.2.

### Failed

- **The audit's first verdict was incomplete.** It said S0 had no significant gaps. Working
  through the margin then showed that decision 025's GTR20 start falls outside the default box,
  now risk 22.
- **Withdrawn recommendations.** The agent recommended a start margin of 1.0, and later a
  symmetric box [log 1e-5, log 1e5]. Peter declined both under the principle that IQ-TREE's
  behaviour changes only where the constraint requires it, and both are listed as rejected in
  decision 027.
- **Shell edit hung.** A shell edit of a scratch script hung on an empty Windows `python` call and
  was stopped. No repository file was affected.

### Next

1. Plan S1 (the pure module, its fixtures with κ in each header, and the fork workflow) for
   Peter's approval.
2. Before S3, Peter: risk 22, how the nesting test treats a start outside the box.

## 2026-10-05 (fourth session, closing): decisions 024 and 025, sanitizer run, G0 manifest; S0 complete

### Done

Peter accepted the three recommendations of the stop-point report.

- **Decision 024.** Level 1 for the edge-proportional arrangement runs under `-q`, with the
  partition rates fixed in the partition file.
- **Decision 025.** The GTR20 incumbent is fitted on fixed trees and carried from its checkpoint.
  The nesting test compares with a `--show-lh` re-evaluation, within 1e-8 × |lnL|.
- **Curated sanitizer scope.** Recorded in `CODE_PLAN.md` section 3.6.

`sanitize.py run` gained `--regression-runs`, `--probes` and `--no-differential` (commit
`582df210`), and the curated sanitizer run followed
(`~/iqtree3-runs/sanitizer/s0-20261005T183815Z/`, from the clean tree at `582df210`). It ran the
16 differential cases (7 s) and probe (a)'s five runs (3383 s); baseline runs 2 and 4 had run in
the timing test. Results:
- All 16 differential cases pass on the sanitizer build, between 0 and 1e-15 relative.
- Probe (a) came out as predicted.
- The only sanitizer report is the known one at `model/modelmarkov.cpp:76`, once in each of the
  21 runs. There was no AddressSanitizer report.

Added `test_scripts/fixedeq/manifest/manifest.py`, with tests in `tests/test_manifest.py`
(commit `e379d2ea`), and generated `manifest/g0_manifest.json` and `g0_manifest.md` from the clean
tree at `e379d2ea`. A second generation gave identical content; only the timestamp and the
clean-tree flag differed. Highlights:
- references `SKDEAEDAYVIRLYATSFFI`;
- the LG seed at the turtle target lies inside the D03 domain, 3.51 above the lower bound and
  2.32 below the upper;
- the seed's stationarity residual is 2.1e-17;
- the target's smallest entry is W at 0.00876.

All 165 fixedeq tests pass.

Updated the documents:
- **PLAN.md:** S0 complete; refinement 3 cites decision 024; risks 2, 3, 6 and 16 resolved; risk
  8 annotated; risks 20 (the `is_reversible` read) and 21 (the stale checkpoint) added as
  upstream items for Peter to relay if he wishes; next step.
- **CODE_PLAN.md:** sections 1.1, 3.5, 3.6 and 4.
- **ARCHITECTURE.md:** facts on the `+F` split and the `--mdef` route (section 6), on when the
  model reaches the checkpoint (section 11), and on the three partition arrangements
  (section 12).
- **AA_MODEL_INFERENCE.md:** the root under `-te` (section 2.3).
- **CLAUDE.md:** the sanitizer and probe commands, and the note that Modern Standby pauses WSL.

### Failed

Probe runs a2 and a3 took longer under the sanitizer build than the 11-minute estimate, so the
progress watcher expired once without news; the run itself was unaffected. Nothing else failed.

### Next

1. Peter: the compiled code's pass lines (PLAN.md risk 17), with a recommendation from the agent.
2. Then plan S1 for Peter's approval.

## 2026-10-05 (fourth session, continued): S0 probes recorded, sanitizer build and timing; stop point

### Done

**Probe driver.** Wrote `test_scripts/fixedeq/probes/probes.py`, with tests in `tests/test_probes.py`
(commit `d54de36f`). Each probe's outcome, as predicted from the source, is written in the driver
before it runs.

**Recorded run.** Made from the clean tree at `fc3d3280` with the frozen binary (SHA-256
`9a72950b…`, unchanged after the run). Outputs are in
`~/iqtree3-runs/probes/record-20261005T174330Z/`: 41 IQ-TREE runs, 2724 s of compute. Probes (a)
to (f) came out as predicted; (g) differs on one comparison.

- **(a) Named target.** `+F<name>` from an `--mdef` file reaches the model exactly as `+F{...}`
  does. a1 matches baseline run 3 in every compared item, the literal and named routes are
  identical under `--model-joint` with `-p` and with `-S`, and every checkpoint `state_freq`
  equals the vector.
- **(b) `e+` inside `+F{...}`.** It exits with code 2 and "Close bracket not found in
  +F{0.08e", under `-m` and under `--model-joint`. `8e-02`, and the `e+` vector given through
  `--mdef`, both match run 3.
- **(c) Level 1.** `-te -blfix` with braced rate parameters freezes every nuisance:
  - for one alignment (`+I{0.2}+G4{0.5}`), under `-S`, and under `-q`;
  - under `-q` with each partition's rate given as `{x}` in a charpartition (run 8's rates
    0.5930, 1.5373, 0.8807, kept).

  Under `-p` (c3), the partition rates were refitted (to 0.5330, 1.6143, 0.8643) and every branch
  was multiplied by 1.148146. `-m LG+G4{0.5}` with `--model-joint` was accepted, so the
  charpartition fallback was not needed.
- **(f) Root.** The root never moved to another branch in 13 comparisons. Unrooted inputs were
  rooted at the midpoint of the longest path, per partition under `-S` and on the shared tree
  under `-p` and `-q`. Level 1 kept the root-adjacent lengths, except c3, where `-p` rescaled
  them. In every Level 2 fit the root slid along its branch until one root-adjacent length was
  about 2e-6, so the root sat at one end of its edge.
- **(e) `-S` against `-p`.** All four checked differences were observed:
  - partition rates only under `-p`;
  - the `-p` and `-S` pooled vectors differ, by at most 1.3e-9;
  - one rooted tree per partition under `-S`;
  - free parameters: 379 + 30 edges + 3 under `-p`, and 379 + 86 edges under `-S`.

  The +I+G restart, identical sequences and the "logl got worse" abort were not exercised.
- **(g) Carrying a fitted `GTR20+F{π*}` on aa_example** (π* from decision 023):
  - **Fixed-tree fit (g0).** IQ-TREE ran no final model optimization, and the checkpoint matches
    the report: every rate within the block's rounding, gamma shape 0.8875725344 against
    0.8876. Log-likelihoods relative to the checkpoint route gB (-7004.61047818093):
    - GTR20{...} string: +2.4e-11;
    - report block with exact π*: +1.1e-8;
    - the same with the report's 4-decimal gamma shape: +1.7e-7;
    - report block with its own 6-decimal frequency row: +2.0e-4.

    Ten draws perturbing gB's rates within their 10th digit spread over 1.8e-8.
  - **Search fit (gS).** The checkpoint is stale. It holds the model from before "Performs
    final model parameters optimization" (98 of 190 rates differ from the report block). Its
    model on the final tree gives -7004.0655, 0.0015 from that step's printed start of -7004.064
    and 0.283 below the final -7003.7824. Source: the save after the final optimization
    (`main/phyloanalysis.cpp:3895-3899`) writes the search state and tree but not the model
    (`tree/iqtree.cpp:134-150`, `tree/phylotree.cpp:184-194`). The model is saved only after
    the first fit and after re-fits during the search (`tree/iqtree.cpp:2388-2389, 3248-3253`).
    A restart from such a checkpoint prints "Final model parameters restored"; a restart was not
    tested.

**Sanitizer build.** Built in `~/iqtree3-build-asan` with decision 022's first settings
(`sanitize.py build`). Both steps exited 0, and no fallback was needed.

**Sanitizer timing test.** Baseline runs 2 and 4 with that binary
(`~/iqtree3-runs/sanitizer/timing-20261005T174330Z/`):
- run 2: 1165 s against 58 s in Release;
- run 4: 360 s against 17.5 s.

That is about 20 times slower. Both reproduced the baseline log-likelihoods. One finding, in
both runs: UndefinedBehaviorSanitizer, `model/modelmarkov.cpp:76`, "load of value 190, which is
not a valid value for type 'bool'". `ModelMarkov`'s constructor calls `setReversible` (line 72),
which reads `is_reversible` before it is set. No AddressSanitizer report. Recorded, not fixed.

### Failed

- **Unattended jobs stalled.** The first probe dry run and the sanitizer build were started
  unattended on 2026-10-04 at 23:45. The laptop entered Modern Standby at 23:49 and resumed at
  09:44, which paused WSL. The jobs computed for about 12 minutes over 10 hours. Diagnosed from
  the Windows Kernel-Power log and from IQ-TREE's CPU time against wall time (run c1: 183 s of
  CPU over 4 h 17 min).
- **Dry-run bugs in probe (g).**
  - Its perturbed rates were written as `np.float64(...)` text, which IQ-TREE rejects.
  - Its 10-digit route used the search fit's stale checkpoint.

  Probe (g) was revised in `fc3d3280` to fit on a fixed tree and to record the search fit as a
  separate finding.
- **One wrong prediction.** The revised (g) predicted that the report's 6-decimal block with
  exact π* would differ from gB by more than the 10th-digit noise. It differs by 1.1e-8 against a
  noise spread of 1.8e-8, so probe (g) reports "differs". The prediction was left as written.
- **Sanitizer scope.** At about 20 times slower, the planned sanitizer scope (all 12 baseline
  runs, the 16 differential cases and all probes) would take about 20 hours. Only the timing test
  was run.

### Next

1. Peter's choices, with recommendations in the stop-point report:
   - decision 024, Level 1 under `-p`;
   - decision 025, the GTR20 incumbent route and the nesting tolerance;
   - the sanitizer scope.
2. Then the sanitizer run at the chosen scope, the G0 manifest, the document updates and the
   push.

## 2026-10-04 (fourth session): plan for the rest of S0, decisions 022 and 023

### Done

Peter approved a plan for S0's remaining items: probes (a) to (c) and (e) to (g), the sanitizer
run of the unmodified code, and the G0 manifest. The plan has a stop point after the probes and
the sanitizer run, for two decisions the probes feed: Level 1 under `-p`, and the transfer of a
fitted `GTR20+F{π*}`. Peter made two choices, recorded as decisions:

- 022: the sanitizer build uses the `Mem` build type (`-g -O1`), not Debug (`-O0`), with the
  flags and fallbacks the entry states.
- 023: the S1 to S4 test target is the turtle pooled composition under `-p`.

`CODE_PLAN.md` section 3.6 now cites decision 022.

Corrected a precision statement. The `.iqtree` matrix block prints 6 decimal places, not 6
significant digits, because `precision(6)` at `main/phyloanalysis.cpp:633` acts on a stream left
in fixed mode at 1528-1529. Corrected in `CODE_PLAN.md` (section 1.2 and the probe (g) text),
PLAN.md risk 16 and `AA_MODEL_INFERENCE.md` section 14. Decision 010's "Why" says "6 significant
digits"; because entries are never edited, the correction is recorded here. Its conclusion
stands: a 6-decimal block loses even more precision than its "Why" assumed. The `.GTRPMIX.nex`
writer's "6 significant digits" in `ARCHITECTURE.md` and `FILE_INDEX.md` is correct, because it
writes to a fresh stream.

### Failed

Nothing failed.

### Next

1. The probe driver, its tests, and the recorded probe run.

## 2026-10-04 (third session, closing): oracle piece E, the estimator port; the oracle is complete

### Done

`test_scripts/fixedeq/oracle/target.py`, written from `alignment/alignment.cpp`,
`alignment/superalignment.cpp` and `model/partitionmodel.cpp`, read this session. It ports:

- the state codes and appearance sets;
- `removeGappySeq`, which keeps at least three sequences;
- `countStates`;
- `convertCountToFreq`, with its 8 fixed rounds;
- `convfreq`, which applies only under `--inc-zero-freq`;
- the linked pooling, which pads missing taxa as unknown cells except under `-S`.

Also decision 006's target parser. There are 14 new tests in `test_oracle_target.py`; all 147
fixedeq tests pass.

The port reproduces, under both `-p` and `-S`, the "Mean state frequencies" vector that baseline
runs 8 and 9 printed, for all 20 entries. This settles the question raised while planning. The
code does pad missing taxa under `-p`: partitions 2 and 3 lose podarcis and alligator when they
are built (`superalignment.cpp:495-499`), before pooling. Because the fixed point runs exactly 8
rounds, unknown cells barely move the result, so for this data the padding changes nothing at the
printed precision. PLAN.md's "Where π* comes from" now says so. It also gives the print precision
correctly: IQ-TREE prints 8 decimal places, not 8 significant digits. Decision 021 words the
estimator check as "equal at the 8 significant digits printed". The comparison applied decision
019's digits rule to the printed strings, which is equality at the precision printed (8 decimal
places).

Also updated PLAN.md: risk 17 is partly resolved by decision 021, the current state records that
the oracle is complete, and the next step is to plan S0's remaining items.

### Failed

One test failed on its first run because of an error in the test: its input frequency vector
summed to about 0.989, not 1. IQ-TREE's `convfreq` adds 1 − sum to the largest entry, so that
entry rose where the test expected it to fall. The input was corrected to a normalized vector
with one zero entry. The assertion and the code were not changed. Nothing else failed in
pieces A to E.

### Next

1. Plan, for Peter's approval, S0's remaining items: probes (a) to (c) and (e) to (g), the
   sanitizer build of the unmodified code, and the G0 run manifest.
2. Peter, before S1: the compiled code's thresholds (PLAN.md risk 17).

## 2026-10-04 (third session, continued): oracle piece D, the oracle matches the unmodified binary

### Done

Wrote `test_scripts/fixedeq/differential/differential.py` (commit `6ce9adee`). It runs 16 cases:

- matrices: NQ.pfam, and a random non-reversible Q (seed 20261004), each written at 17
  significant digits;
- rate models: none, `+G4{0.5}`, `+I{0.2}` and `+I{0.2}+G4{0.5}`;
- data: `example/aa_example.phy` and partition 1 of `turtle_aa` (sites 1 to 172, all 16 taxa);
- trees: the rooted tree files of baseline runs 4 and 8, taken from the committed
  `baseline.json`.

Each case runs `iqtree3 -s ALN -m QFILE[+...] -te TREE --show-lh -seed 1 -T 1` in its own
directory. The driver compares the printed "Initial log-likelihood" with the oracle's under
decision 021.

A dry run with `--allow-dirty` (2026-10-05 00:41 UTC,
`~/iqtree3-runs/differential/dryrun-20261005T004120Z/`) checked the driver before it was
committed. The recorded run, from the clean tree at `6ce9adee`, is in
`~/iqtree3-runs/differential/record-20261005T004141Z/`. Both used the frozen binary, and their
results are identical.

All 16 cases pass. Relative differences range from 0 to 9.8e-16, so the agreement is to rounding
error. IQ-TREE printed 17 decimals in every case, which answers S0 probe (d) and resolves PLAN.md
risk 4. The NQ.pfam case without rate variation on `aa_example` gives -7577.8547, the value
baseline run 4 reported. NQ.pfam's shipped frequencies differ from its solved stationary
distribution by 6.9e-7, and the oracle roots at the solved one, so the match is consistent with
the reading that `-m FILE` discards the file's frequency row. `CODE_PLAN.md` section 3.3 now
names the output, the tolerance and the driver.

### Failed

Nothing failed.

### Next

1. Piece E: the estimator port.

## 2026-10-04 (third session, continued): oracle piece C, the rooted likelihood

### Done

Three new modules in `test_scripts/fixedeq/oracle/`:

- `readers.py`: PHYLIP, FASTA, Newick and NEXUS charset readers.
- `gamma.py`: ports of PAML's `cmpLnGamma`, `cmpIncompleteGamma`, `cmpPointNormal` and
  `cmpPointChi2`, and of IQ-TREE's `computeRatesMean` and `computeRates`, from
  `model/rategamma.cpp` and `model/rategammainvar.cpp`, read this session. This includes how the
  constructors set the rates to 1, or to 1/(1−p) under +I+G, before the rescaling that keeps
  that sum.
- `likelihood.py`, with these conventions copied from IQ-TREE (read this session):
  - B = {N,D}, Z = {Q,E}, J = {I,L}, and `X ? - . ~ ! * U O` unknown;
  - the `-m FILE` convention: π solved from Q by column-pivoted QR, and Q scaled to mean rate 1;
  - the +I term: p times the frequency of the states every character in a column allows, p for
    an all-unknown column, and the constant-state rule of `alignment/alignment.cpp:1306-1338`;
  - category weights 1/K, (1−p)/K and 1−p;
  - branch lengths of 0 or less raised to 1e-6.

  Computed independently: transition matrices by SciPy's `expm`, and pruning with per-node
  scaling in log space.

There are 14 new tests in `test_oracle_likelihood.py`:

- pruning against brute-force enumeration;
- the probabilities of all 27 three-state patterns, with +I+G4, sum to 1;
- a reversible Q's likelihood is unchanged when the root moves;
- an ambiguous B site equals the N site plus the D site;
- the constant-state rule;
- the readers on the three test files;
- the gamma port against SciPy at shapes 0.05 to 20, with and without +I, within decision 021's
  1e-5.

All 133 fixedeq tests pass.

### Failed

Nothing failed.

### Next

1. Piece D: the oracle against the unmodified binary.
2. Piece E: the estimator port.

## 2026-10-04 (third session, continued): oracle piece B, the optimizer port

### Done

`test_scripts/fixedeq/oracle/optimize.py`, written from `utils/optimization.cpp` lines 23 and
145-939 at `63c330d9` (decision 017), read in full this session. It ports `fixBound`, `lnsrch`,
`dfpmin`, `restartParameters`, `minimizeMultiDimen` and the legacy forward-difference
`derivativeFunk`, with IQ-TREE's constants. It also ports the call
`ModelMarkov::optimizeParameters` makes: gtol = max(ε, 1e-4), no bound checks, and the score
recomputed when the returned point differs from the last evaluated one. The port keeps the C++
quirks:

- a failed line search restores x but returns f from the rejected trial, so the zero
  displacement then meets the TOLX stop;
- the inverse-Hessian update runs whenever fac² > EPS·sumdg·sumxi, so also on negative
  curvature;
- `dfpmin` stops silently after 200 iterations;
- restarts redraw every coordinate, and since IQ-TREE draws with `rand()`, the caller must
  supply the draws.

The port also records a stop reason and a failed-search count, which do not change the path.
Decision 005's scaled step is a separate function: h = 1e-4·max(1, |x|), exactly representable,
and backward at the upper bound. A central-difference reference is included for validation.
There are 13 new tests in `test_oracle_optimize.py`, one or more per branch; all 119 fixedeq
tests pass.

### Failed

Nothing failed.

### Next

1. Pieces C to E.

## 2026-10-04 (third session, continued): oracle plan approved, piece A (chart core) written

### Done

Peter approved the oracle plan, in five pieces, each committed separately:

- A, the chart core: the log-ratio and positive-ratio jump charts, references, seeds,
  diagnostics, T3 in the D04 gauge with star-gauge conversion, and the built-in matrices;
- B, the derivative rules and the port of IQ-TREE's optimizer (decision 017);
- C, the rooted likelihood, with IQ-TREE's character, gamma and +I conventions;
- D, the oracle against the unmodified binary through `--show-lh` (S0 probe (d));
- E, the frequency estimator port, checked against the "Mean state frequencies" that baseline
  runs 8 and 9 printed.

The plan's test pass lines are decision 021, recorded before any test was written. Also approved
was a correction to PLAN.md's "Where π* comes from": `convfreq` floors frequencies only under
`--inc-zero-freq`, because `keep_zero_freq` defaults to true (verified,
`alignment/alignment.cpp:5884-5886`, `utils/tools.cpp:7262`). While planning, two facts came up
for pieces C to E. With `-m FILE`, IQ-TREE discards the file's frequency row and solves π from Q;
this was read by a search agent and is to be confirmed by piece D. Baseline runs 8 (`-p`) and 9
(`-S`) printed identical pooled frequencies, although `model/partitionmodel.cpp:132-133` pads
missing taxa as unknown under `-p` only; piece E settles this.

Piece A: `test_scripts/fixedeq/oracle/` with `cases.py` (balanced fluxes from directed cycles),
`chart.py`, `t3.py` and `builtin.py`, and the tests `test_oracle_chart.py`, `test_oracle_t3.py`
and `test_oracle_documented.py`. The jump chart is written from P-log section 3 and synthesis
section 3, and T3 from P-log section 4 and its Appendix B code. ν is solved by column-pivoted QR.
All 106 fixedeq tests pass in `iqtree3-fixedeq`, 64 of them new. Under decision 021, the three
hard cases are printed rather than asserted. A skewed target with minimum 1e-4, two state blocks
joined by logits of -11.5, and coordinates spread over [-11.5, 2.3] all gave residuals between
6.6e-17 and 6.2e-16.

### Failed

Nothing failed.

### Next

1. Pieces B to E.

## 2026-10-04 (third session, continued): rerun accepted as the reproduced record

### Done

Explained to Peter in chat what the design scripts are, where the 133 values come from, why they
were rerun, and what the 24 misses are; his question showed the earlier report had assumed that
background. Peter then accepted the rerun as the reproduced record, recorded as decision 020: the
109 reproduced values count as verified on this platform, and the 24 misses stay "reported",
platform-sensitive, and never pass/fail test targets. PLAN.md risk 10 is resolved, and
`CODE_PLAN.md` section 3.1 cites decision 020.

### Failed

Nothing failed.

### Next

1. Plan the oracle (`CODE_PLAN.md` section 3.1) in plan mode for Peter's approval.

## 2026-10-04 (third session, continued): design scripts rerun, 24 of 133 values not reproduced

### Done

Recorded decision 019 and wrote `test_scripts/fixedeq/design_rerun.py` with
`tests/test_design_rerun.py` (commit `398449a6`; all 42 fixedeq tests pass). The driver holds 133
values transcribed from P-positive section 12 (81 values, lines 299 to 316) and synthesis
sections 10.2 and 10.3 (52 values, lines 362 to 385). Each value has a class under decision 019:
36 exact, 71 digits, 24 zero and 2 bound. The test file, not in the approved plan, was added
because the digit counting and class boundaries are numerical edge cases.

Ran the driver at 23:35 UTC from the clean tree at `398449a6` into
`~/iqtree3-runs/design-rerun/20261004T233525Z/`, with Python 3.12.14, NumPy 2.3.5 and SciPy 1.17.0.
These are the versions synthesis section 10.1 states for its rerun; P-positive does not state its
versions. Every copy's SHA-256 matched the design README. `model/modelprotein.cpp` was taken from
`63c330d9` (SHA-256 `ad2b3426…`). All three scripts exited 0 (2.1 s, 0.1 s, 18.9 s), and
`verify_constrained_nq.py` reported no hard failures. The full table is in `comparison.md` in the
run directory.

Result: 109 reproduced and 24 not. Every zero-class value and every stop label reproduced, and
every exact value except one evaluation count. Not reproduced (rerun values rounded here to one
digit more than printed; full values in `comparison.json`):

| Script | Document:line | Quantity | Printed | Rerun |
|---|---|---|---|---|
| verify | P-positive:304 | `2.c2_dnu_formula_error` | 1.1e-10 | 4.826e-11 |
| verify | P-positive:308 | signed coordinate, FD error at h = 1e-4 | 4.7e-4 | 4.649e-4 |
| verify | P-positive:308 | signed coordinate, FD error at h = 1e-6 | 0.070 | 0.07524 |
| verify | P-positive:308 | positive ratio, relative FD error at u = 1e-2 | 2.1e-6 | 1.157e-6 |
| verify | P-positive:312 | `10.frechet_vs_central_difference` | 1.2e-10 | 1.256e-10 |
| verify | P-positive:313 | cycle coordinate, correct target | -1.2e-6 | -1.092e-7 |
| check | P-positive:316 | NQ.PFAM row sums, maximum (bound) | ≤ 2e-6 | 2.0000000000245516e-6 |
| chart | synthesis:362 | E1 positive chart, median relative error | 8.02e-5 | 8.120e-5 |
| chart | synthesis:362 | E1 positive chart, maximum | 0.00688 | 0.007035 |
| chart | synthesis:362 | E1 log chart, maximum | 0.01969 | 0.019703 |
| chart | synthesis:366 | sweep, logit 1e-2, log chart | 3.24e-6 | 3.949e-6 |
| chart | synthesis:367 | sweep, logit 1e-4, log chart | 1.19e-4 | 6.112e-4 |
| chart | synthesis:367 | sweep, logit 1e-4, positive chart | 7.72e-5 | 7.711e-5 |
| chart | synthesis:368 | sweep, logit 1e-6, log chart | 9.55e-2 | 2.757e-2 |
| chart | synthesis:369 | sweep, logit 1e-8, log chart | 6.39 | 0.2309 |
| chart | synthesis:370 | sweep, logit 0, positive chart | 7.71e-5 | 7.720e-5 |
| chart | synthesis:382 | E2 instance 0, positive, legacy: logL | -11343.902245 | -11343.9025434 |
| chart | synthesis:382 | E2 instance 0, log, legacy: logL | -11303.734515 | -11303.7345135 |
| chart | synthesis:383 | E2 instance 1, positive, legacy: logL | -12419.902818 | -12419.9003954 |
| chart | synthesis:383 | E2 instance 1, positive, legacy: evaluations | 700 | 641 |
| chart | synthesis:383 | E2 instance 1, log, legacy: logL | -12403.624673 | -12403.6246880 |
| chart | synthesis:384 | E2 instance 2, positive, legacy: logL | -14544.987015 | -14544.9869813 |
| chart | synthesis:384 | E2 instance 2, log, scaled: logL | -14543.503265 | -14543.5032655 |
| chart | synthesis:385 | E2 instance 3, positive, legacy: logL | -12552.097580 | -12552.0936059 |

By kind, 14 are finite-difference errors, 9 are optimizer end points or path counts, and 1 is the
bound. The rerun's 641 evaluations for E2 instance 1 equal the "D-review" count that synthesis
line 387 quotes against its own rerun's 700. As Peter instructed, the mismatches were reported to
him and not investigated, and the oracle plan was not proposed.

### Failed

The rerun did not reproduce 24 of the 133 documented values (above). The procedure itself did
not fail: every script ran, and no rule or table entry was changed after the results were seen.

### Next

1. Peter: decide how to treat the 24 values not reproduced (PLAN.md risk 10).
2. Then propose the oracle plan (`CODE_PLAN.md` section 3.1) for Peter's approval.

## 2026-10-04 (third session): decision 018 in the regression driver, run 12 recorded

### Done

Peter approved a plan for this session with three choices: run 11 is judged literally on the five
parts decision 018 names; the design-script rerun is a kept driver in the repository; and rerun
values are matched in four classes (to be recorded as decision 019).

Implemented decision 018 in `test_scripts/fixedeq/regression/regress.py` (commit `f9bb0e96`).
`compare` judges run 11 only on its exit code, its REFERENCES and SEQUENCE ALIGNMENT exactly, and
its SUBSTITUTION PROCESS and tree file with the numbers removed. A section added to or missing
from a later run 11 report is not checked, because run 8, the same command at `-T 1`, is compared
in full. Run 12 (run 10 at `-T 4`) joined the run list. `baseline --runs` writes a baseline of
selected runs, and `compare` accepts several `--baseline` files and refuses a run found in two.
There are nine new tests in `test_regress.py`, and all 21 pass in `iqtree3-fixedeq`. On the five
existing extracts, `compare` failed run 11 in each before the change (its tree drawing is
unstable) and passed every run after it.

Recorded run 12 from the frozen binary (SHA-256 `9a72950b…c04fb501`, equal to
`~/iqtree3-build/iqtree3`): five repeats, 23:19 to 23:31 UTC, into
`~/iqtree3-runs/baseline/run12/rep1` to `rep5`, each running run 8 first to supply run 12's Q
matrix and tree. All exited 0. Run 12's baseline is in
`test_scripts/fixedeq/regression/baseline/run12/`, and the existing `baseline.json` and
`baseline.md` are unchanged. Results, from the driver's output:

- Run 12 was identical in every compared item across all five repeats: log-likelihood
  -4974.5436, 33 free parameters, tree length 0.7132.
- Run 8, rerun five more times, passed `compare` against the original baseline each time
  (-4974.5432).
- Run 12's report at `-T 4` is identical to run 10's at `-T 1` in every compared item. This was
  checked by an ad hoc read-only script in the session scratchpad, run in the project
  environment. At the report's printed precision (log-likelihood to 4 decimals), a fixed
  evaluation does not depend on the thread count, and run 11's variation arises in the joint fit.
  PLAN.md risk 19 is updated.

`CODE_PLAN.md` section 3.4 and the `CLAUDE.md` regression-driver bullet now describe the second
baseline file and the two-file `compare`.

### Failed

Nothing failed.

### Next

1. Record decision 019, then rerun the three design scripts with the kept driver and compare
   their outputs with the documents' values (PLAN.md risk 10).
2. Propose the oracle plan (`CODE_PLAN.md` section 3.1) for Peter's approval.

## 2026-10-03 (second session, closing): decision 018 and handoff to a new session

### Done

Peter accepted both recommendations from the baseline report, recorded as decision 018: run 11
is judged only on its exit code, its REFERENCES and SEQUENCE ALIGNMENT sections, and its
SUBSTITUTION PROCESS section and tree file with every number removed (its tree section is not
compared, because the ASCII drawing changes with branch lengths); and a run 12, run 10 at
`-T 4`, joins the baseline list, to be recorded five times from the frozen binary. PLAN.md risk
19 is now partly resolved; the definition of S3's thread test stays open. `CODE_PLAN.md`
sections 3.4 and 3.5 updated.

Audit of the record, at Peter's request: all work through `6c90ff25` was committed and pushed,
every piece was documented where the document roles put it, and the memory files were current.
The one gap for a new agent was that `CLAUDE.md` said nothing about the test setup; it now
states how to run Python in the `iqtree3-fixedeq` environment, how the regression driver and the
frozen binary are used, why the driver needs `--git git.exe`, and that `test_scripts/fixedeq/`
is this project's directory.

### Failed

Nothing failed.

### Next

1. Implement decision 018 in `regress.py`, with tests, and record run 12 from the frozen binary
   without overwriting the existing baseline.
2. Rerun the three design scripts, then plan and write the oracle (PLAN.md, next step).

## 2026-10-03 (second session, continued): S0 regression driver and baseline recorded

### Done

Wrote `test_scripts/fixedeq/regression/regress.py` (commands `freeze`, `run`, `baseline`,
`compare`) and `test_scripts/fixedeq/tests/test_regress.py` (12 tests, all passing in the
`iqtree3-fixedeq` environment), committed as `086fef2f`. The driver runs each IQ-TREE command in
a new directory, compares every report section except the header, "ALISIM COMMAND" and "TIME
STAMP", plus the tree file and exit code, and records provenance: driver commit (from Windows
`git.exe`, since Linux git sees 946 false changes from line endings), binary SHA-256, compiler
and flags, package versions, system, environment variables and input checksums.

A dry run into WSL `/tmp/regress-dryrun` (runs 6 and 7 twice, runs 8 and 10 once) checked the
driver end to end before recording: runs 6 and 7 matched between repeats, `compare` passed them,
run 8 reproduced the smoke test's -4974.5432 and run 10, reading `run08.Q.txt` by its relative
name, reproduced -4974.5436.

Pre-flight: upstream `master` still `63c330d9`; working tree clean at `086fef2f`; a rebuild of
`~/iqtree3-build` compiled and linked nothing and left the binary's SHA-256 at `9a72950b…`.
Froze it as `~/iqtree3-baseline/iqtree3` with `iqtree3.sha256`. Recorded rep1 and rep2 of the 11
runs and three more repeats of run 11 under `~/iqtree3-runs/baseline/` (log in `driver.log`),
06:12 to 06:31 UTC, and wrote `test_scripts/fixedeq/regression/baseline/baseline.json` and
`baseline.md`. All runs exited 0. Results, from `baseline.md`:

| Run | Model | Log-likelihood | Free parameters | Identical across repeats |
|---|---|---|---|---|
| 1 | LG+G4 | -7301.8799 | 34 | yes |
| 2 | NONREV | -6999.7817 | 413 | yes |
| 3 | NONREV+F{...} | -7018.7227 | 413 | yes |
| 4 | NQ.pfam | -7577.8547 | 34 | yes |
| 5 | GTR20 | -7088.9631 | 241 | yes |
| 6 | UNREST (DNA) | -22669.6869 | 43 | yes |
| 7 | 12.12 (DNA) | -22669.6808 | 43 | yes |
| 8 | joint NONREV, `-p` | -4974.5432 | 412 | yes |
| 9 | joint NONREV, `-S` | -4900.5282 | 465 | yes |
| 10 | run 8's Q re-imported | -4974.5436 | 33 | yes |
| 11 | run 8 at `-T 4`, 5 repeats | -4975.0215 to -4974.5963 | 412 | no |

Run 11 does not reproduce, and none of its repeats equals run 8. The topology is the same in all
five repeats, but 442 of the 447 numbers in its model section vary (largest spread 0.046), and
its ASCII tree drawing changes with the branch lengths, so the tree section is marked
"unstable". Recorded as PLAN.md risk 19. `CODE_PLAN.md` section 3.4 now states what is compared,
the relative names in run 10 and the five repeats of run 11.

### Failed

Nothing failed. One ad hoc inspection of `baseline.json` (the run 11 spreads and the tree-section
difference) was run with the Windows system Python, read-only, instead of the project environment.

### Next

1. Peter: a comparison rule for run 11 before S2, and a definition of the S3 thread test (risk 19).
2. Rerun the three design scripts and write the oracle (PLAN.md, next step).

## 2026-10-03 (second session): root and optimizer-port decisions, S0 probes, documents committed

### Done

Explained the plan, its open items, and S0 in plain terms to Peter in chat (not recorded in the
documents). Peter then made three calls, recorded as follows:

- Root policy for test runs: IQ-TREE roots an unrooted tree itself, and the root edge is not
  searched. Recorded as decision 016, which states the four root rules of synthesis section 7.5.
  In Level 2 fits the two branch lengths beside the root follow IQ-TREE's ordinary branch-length
  optimization; that reading of "not moved" is the agent's, for Peter to revise.
- Two S0 probes added to `CODE_PLAN.md` section 4: (f) whether the root moves under `-te`; (g)
  how precisely a fitted `GTR20+F{π*}` matrix carries into a new run.
- The oracle's optimizer copy matches IQ-TREE: decision 017, a port written from
  `utils/optimization.cpp`, which states that floating-point identity across languages is not
  expected and that the toy-comparison tolerance is fixed before the test is written.

Also added to `PLAN.md`: risks 15 to 18 (root policy resolved for S0 to S4; GTR20 incumbent
transfer; provisional thresholds to be made final before S1; no fallback for an impractical
runtime), and the rule that the real π* is computed only after the confirmatory plan exists.
`CODE_PLAN.md` gained a `.gitignore` in the file map, the optimizer port in layer 1, a note on the
nesting test, and one anchor row.

Read-only checks: upstream `master` is `63c330d9` (`git ls-remote`), so no sync is needed; no
`iqtree3-fixedeq` environment exists in WSL; conda warns that adding `defaults` implicitly is
deprecated; the root `.gitignore` has no Python cache rule; the root anchors in decision 016 were
read.

Commit `049d02ee` holds the three earlier sessions' documentation work, unchanged; `87eb5115`
holds the decisions and plan edits above. Both were pushed to the fork.

Created the conda environment `iqtree3-fixedeq` in WSL (decision 013) from the new
`test_scripts/fixedeq/environment.yml`: conda-forge only, with Python 3.12, NumPy 2.3.5 and SciPy
1.17.0 (the versions the design synthesis used for its reruns), and pytest 8.4. Conda 25.7.0
resolved 45 packages, all from conda-forge, and the environment reports Python 3.12.14, NumPy
2.3.5, SciPy 1.17.0 and pytest 8.4.2. The exact package list with checksums is in
`test_scripts/fixedeq/environment.lock.txt`. Added the directory's own `.gitattributes` (decision
014) and a `.gitignore` for Python caches. The environment lives at
`~/anaconda3/envs/iqtree3-fixedeq`, outside the repository. Conda still prints a notice about the
`defaults` channel and a deprecation warning about adding it implicitly; both come from the base
installation's configuration, which was not changed.

### Failed

Nothing failed.

### Next

1. Confirm upstream `master` is unchanged, then write the regression driver and record the
   baseline (PLAN.md, next step).

## 2026-10-03: decision 015 replaces 004; `ModelMarkov` is no longer edited

### Done

Peter chose to build Q in the NQC class's `decomposeRateMatrixNonrev` override, write the 380
rates into `rates[]`, and call the unchanged `ModelMarkov::decomposeRateMatrixNonrev`, which was
decision 004's recorded fallback. Recorded as decision 015, which supersedes 004, after comparing
three placements of the z-to-Q build in source:

- in `getVariables` with the unchanged base decomposition (the maintainers' description and the
  `ModelLieMarkov` pattern): rejected, because the base decomposition then trusts `rates[]`, and
  `ModelProtein::restoreCheckpoint` writes `rates[]` at 10 significant digits and decomposes
  (`model/modelprotein.cpp:1265-1276`) on the default +I+G path (`model/modelfactory.cpp:1504,
  1550`);
- in the decomposition override with 004's helper split: rejected, because it edits the routine
  every non-reversible model uses, and its only reason (`-optfromgiven`) is covered by
  decision 008;
- in the decomposition override with the unchanged base: adopted. Every decomposition passes
  through the override, and a bitwise check of `state_freq` after the base call catches any later
  change to the base routine's π guards.

Exact form of the change 004 would have made, recorded for reference: five lines inserted between
`model/modelmarkov.cpp:1282` and `1284` (call the helper, close the function, open the helper,
declare `int i, j;`), so that lines 1284-1386 became the helper's body unchanged, plus one
protected declaration in `model/modelmarkov.h`.

Files changed: `docs/agent/DECISIONS.md` (entry 015; entry 004's status line now "superseded by
015"; preamble), `docs/agent/PLAN.md` (status, change map, decision list, S2 row, risk 13
resolved, current state), `docs/agent/CODE_PLAN.md` (`ModelMarkov` row removed and listed as not
touched, decomposition and checkpoint paragraphs, S2 file list, three anchors), `AI_DISCLOSURE.md`.
No source code was touched; IQ-TREE was neither built nor run.

Also given in chat, not recorded in the documents: an explanation of C++ inheritance and virtual
overriding as used by IQ-TREE's model classes, and a step-by-step walkthrough of the nQ inference
call path.

### Failed

An earlier chat reply in this exchange treated 004's recorded fallback as the same thing as the
`getVariables` placement, and recommended that placement. Tracing the checkpoint restore path
showed they differ; the recommendation was corrected before Peter decided.

### Next

1. S0: write the regression driver and record the baseline from the unmodified binary (PLAN.md,
   next step).
2. Peter, optionally: tell the maintainers that Q is built in the decomposition override rather
   than in `getVariables`, and why (decision 015).

## 2026-10-01: maintainer meeting notes mapped to the code

### Done

Peter reported a meeting with the IQ-TREE maintainers: they accepted the plan's method (log-ratio
jump-chain coordinates converted to a valid Q that has π* as its equilibrium by construction) and
stressed that IQ-TREE's BFGS needs a continuous objective. They named functions and gave advice,
which Peter wrote down; this session mapped each to the code, read in source at HEAD `4c5f061f`:

- Transition probability matrix: `ModelMarkov::computeTransMatrix`, which calls
  `computeTransMatrixNonrev` for non-reversible models (`model/modelmarkov.cpp:463-512`), computes
  P(t) from the cached eigensystem or by scaling and squaring.
- Optimize parameters, at three levels: `ModelFactory::optimizeParameters`
  (`model/modelfactory.cpp:1570`) alternates branch lengths with `optimizeParametersOnly`, which
  calls the model's and the rate model's `optimizeParameters` (1275-1315);
  `ModelMarkov::optimizeParameters` (`model/modelmarkov.cpp:1166-1244`) fits Q for one
  alignment; `PartitionModel::optimizeLinkedModel` (`model/partitionmodel.cpp:753-840`) fits a
  linked Q and never calls the model's `optimizeParameters`.
- `getNDim` (`model/modelmarkov.cpp:964-976`) returns `num_params` for a non-reversible model and 0
  when fixed.
- `setVariables` copies model state into the 1-indexed optimizer vector and `getVariables` copies
  it back, returning whether anything changed (`model/modelmarkov.cpp:1018-1089`); the "+1" in
  `memcpy(variables+1, ...)` is the 1-indexing.
- `minimizeMultiDimen` (`utils/optimization.cpp:750-778`) wraps `dfpmin`, which takes gradients
  from the virtual `derivativeFunk` and steps with `lnsrch`, clamping trial points by `fixBound`
  (149-156, 682-686).
- Every function above is virtual except `minimizeMultiDimen`; `dfpmin` and `lnsrch` are private
  and non-virtual (`utils/optimization.h:129-176, 229-232`; `model/modelmarkov.h:189-469`).

Comparison with the plan, reported to Peter:

- Matches: a new class (decision 002), 360 dimensions with no frequency degrees of freedom,
  1-indexed vectors, `minimizeMultiDimen` unchanged (the scaled step enters through the virtual
  `derivativeFunk`, decision 005), transition matrices reused (D06), minimal shared-file changes
  (decision 001).
- Differs in placement only: the maintainers described the Q-to-z conversion inside
  `setVariables`; the plan stores z as authoritative state (decision 003), encodes the start once,
  and builds Q from z in the decomposition override. `ModelLieMarkov` is the in-tree precedent for
  the plan's layout (`model/modelliemarkov.cpp:899-933`).
- Decision 004 rests on `-optfromgiven` overwriting π* in the unchanged base decomposition, but
  decision 008 rejects `-optfromgiven` for NQC and the flag is set only from the command line
  (`utils/tools.cpp:3316`, default false at 7284). With `FREQ_USER_DEFINED` the base skips the π
  reset and solve (`model/modelmarkov.cpp:1252, 1266`), so 004's recorded fallback needs no
  `ModelMarkov` edit; recorded as PLAN.md risk 13 for Peter.
- With `num_params = 360` and `FREQ_USER_DEFINED`, the base `getNDim` and `getNDimFreq` already
  return 360 (0 when fixed) and 0, so the overrides listed in CODE_PLAN.md section 2.2 may be
  unnecessary; to settle in S2.
- S5's recording-only edit to `dfpmin` and `lnsrch` (decision 009) is in tension with the advice
  to leave the optimizer unchanged; PLAN.md risk 14.

Continuity under BFGS: the log-ratio chart is smooth on all of R^360 and every point gives
π*Q = 0 and unit mean rate exactly (P-log section 3.3; P-positive Theorem 10, read this session),
and the fixed reference destinations (D01, decision 011) keep coordinates from jumping. NQC never
reaches the `min_state_freq` guard that returns 1e30 inside `ModelMarkov::targetFunk`
(`model/modelmarkov.cpp:1103-1108`), which `NONREV` can hit because it re-solves π at every
evaluation. Box clamping in `lnsrch` is shared with every IQ-TREE model and handled by D03. One
source is not in the plan: `computeTransMatrixNonrev` switches from the eigen path to scaling and
squaring when P's row sums deviate by more than 1e-4 (`model/modelmarkov.cpp:489-500`), and the
decomposition sets `nondiagonalizable` on a singular eigenvector matrix (1330-1336). It is shared
with `NONREV`, its frequency is unmeasured, and it prints "INFO: Switch to scaling-squaring" under
`-v` (`utils/tools.cpp:1136-1137`); PLAN.md risk 12.

Edited `docs/agent/PLAN.md` (status block, current state, risks 12 to 14) and `AI_DISCLOSURE.md`.
No decision was changed and no source code was touched. IQ-TREE was neither built nor run.

### Failed

Nothing was attempted that failed. Peter's notes end mid-sentence at "make as little"; it was read
as "as little change to existing code as possible", which is unverified.

### Next

1. Peter: decide whether decision 004 is superseded by its fallback (PLAN.md risk 13), and, if
   useful, confirm with the maintainers that storing z rather than deriving it in `setVariables`
   is acceptable.
2. S0: write the regression driver and record the baseline from the unmodified binary (PLAN.md,
   next step).

## 2026-09-23 (second session): code plan written and approved

### Done

Read the planning, design and reference documents in the order the task prompt set, then read in
source every file the plan touches and verified each anchor the plan cites at HEAD `4c5f061f`,
which matches `63c330d9` outside documentation and configuration. Wrote the code plan, which
Peter approved:

- `docs/agent/PLAN.md`: every section filled, covering the scope of the first release (gates G0
  to G3, slices S0 to S4), constraints, where π* comes from, a summary of the code plan, the test
  strategy, slices S0 to S7, risks and open questions, current state and next step. The
  scientific motivation and success criteria are drafted for Peter's confirmation, and the
  scientific criterion is a placeholder.
- `docs/agent/CODE_PLAN.md` (new, at Peter's request): the companion to PLAN.md, holding the
  file-level change map, the NQC class specification, the test specification, the per-slice
  lists and the source-anchor table. It is subordinate to PLAN.md, is never read without it, and
  records no decisions.
- `docs/agent/DECISIONS.md`: programming decisions 002 to 014, and notes resolving three of the
  pending candidates.
- `CLAUDE.md`: the hard rule that agents never contact the IQ-TREE maintainers, the companion
  document in the reading order, and the opening line.

Peter's answers this session: the provisional model name is NQC; agents never contact the IQ-TREE
maintainers, and development on the fork never waits on upstream; CODE_PLAN.md is added, PLAN.md
stays the full-scope plan that points to it, and neither overlaps DECISIONS.md.

Findings from the source that the design documents lack, each read in source:

- A third optimizer entry point: `-jointopt` runs `ModelFactory::optimizeAllParameters` with the
  model's bounds hard-coded to [MIN_RATE, MAX_RATE] (`model/modelfactory.cpp:1331-1377`), so NQC
  must reject it.
- The default +I+G optimization saves and restores the model through its checkpoint
  (`model/modelfactory.cpp:1395-1505`; `opt_gammai` defaults to true, `utils/tools.cpp:7082`),
  and checkpoints store doubles at 10 significant digits (`utils/checkpoint.h:22`), so NQC stores
  its own state at 17 digits.
- `ModelProtein::computeTipLikelihood` treats B, Z and J as two-state ambiguities
  (`model/modelprotein.cpp:1350-1366`), the `ModelSubst` default treats them as unknown
  (`model/modelsubst.cpp:199-209`), and tip partials come from this function
  (`tree/phylotreesse.cpp:366-373`), so a class outside `ModelProtein` would change the
  likelihood of such data.
- `ModelMarkov::getModelByName` receives no `ModelsBlock` (`model/modelmarkov.cpp:1954-1968`);
  `createModel` has one.
- A `+` or `*` inside a number splits a `+F{...}` model string (`model/modelfactory.cpp:259,
  296`); not yet run.
- `ModelMarkov::readStateFreq(string)` accepts NaN and hands non-numeric tokens to AliSim's
  random-distribution parser (`model/modelmarkov.cpp:1761-1796`, `utils/tools.cpp:408-428`).
- `freqTypeString` returns an empty string for protein `FREQ_USER_DEFINED`
  (`model/modelmarkov.cpp:204-206`), which explains the dropped `+F{...}` in printed model names
  observed in the first session of the day.
- `searchGAMMAInvarByRestarting` (`main/phyloanalysis.cpp:4384`) has no callers.
- `--show-lh` fixes branch lengths, keeps identical sequences, ignores checkpoints and turns on
  debug output (`utils/tools.cpp:3428-3437`); `-blfix` also switches off the +I+G restart path
  (`utils/tools.cpp:3389-3395`).
- Under `-p`, partition rates are re-optimized in every round
  (`model/partitionmodelplen.cpp:150-157`), which matters for a fixed-nuisance fit.
- Active `ASSERT`s abort a linked round whose log-likelihood falls by more than 0.1
  (`model/partitionmodel.cpp:938`, `model/partitionmodelplen.cpp:135`).

Checks run, all read-only:

- `git rev-parse HEAD 63c330d9`, `git diff --stat 63c330d9 HEAD` and
  `git config --get core.autocrlf`: HEAD differs from the baseline only in documentation,
  `.claude/settings.json` and `.gitignore`; `core.autocrlf=true`; there is no `.gitattributes`.
- `MSYS_NO_PATHCONV=1 wsl.exe -d Debian -- bash -lc "ls -d ~/miniforge3 ~/miniconda3 ~/anaconda3
  ~/mambaforge; command -v conda mamba micromamba python3 git; python3 --version; ls
  ~/iqtree3-build/iqtree3 ~/iqtree3-smoke; nproc; free -g"`: `~/anaconda3` exists; `conda`,
  `mamba` and `micromamba` are not on the PATH of such a shell; the system `python3` is 3.11.2;
  the built binary and the smoke-test outputs exist; 12 processors; 6 GB of memory.
- `MSYS_NO_PATHCONV=1 wsl.exe -d Debian -- bash -lc "~/anaconda3/bin/conda --version;
  ~/anaconda3/bin/conda env list; ~/anaconda3/bin/conda config --show solver channels"`:
  environments `base`, `geodiff` and `rdkit_env`; solver libmamba; channel `defaults`. The version
  command printed a truncated path instead of a version number; not investigated.

IQ-TREE was neither built nor run in this session.

### Corrections to reference documents

Found while planning and reported to Peter; the first five were applied later in the session, as
the last paragraph of this section records:

- `AA_MODEL_INFERENCE.md` section 4.6 names an option `--opt-model-rate-joint`, which does not
  exist; the flag that sets `optimize_model_rate_joint` is `-jointopt` (`utils/tools.cpp:3381`).
- `ARCHITECTURE.md` section 17 says the fast functional checks have not been run on the project
  machine, and `AA_MODEL_INFERENCE.md` section 16 says the build is not working; both are stale
  since the previous entry.
- `ARCHITECTURE.md` section 17 says googletest targets exist in every build that integrates CMAPLE
  "(the default)"; CMAPLE is not an option on Windows (`CMakeLists.txt:255-258`).
- `FILE_INDEX.md` line 50 places `MIN_RATE`, `TOL_RATE` and `MAX_RATE` at `modelmarkov.h:29-31`;
  they are at lines 30-32.
- `FILE_INDEX.md`'s "Minimum viable context sets" gives `tools.cpp` parse sites 4998 and 5003
  (they are 5018 and 5023) and ranges in `partitionmodel.cpp` and `modelfactory.cpp` that disagree
  with its own Tier 3 anchors.
- None of the three reference documents records the current-code facts listed under the findings
  above (checkpoint precision, the +I+G checkpoint round trip, tip ambiguity handling, the missing
  `ModelsBlock`, `readStateFreq`'s behaviour, `freqTypeString`, the dead restart routine).

A read-only re-check later in the session, at Peter's request (`sed` and `grep` on the three
documents and on each cited source line), located every item above exactly and found more anchors
of the same kind. In `FILE_INDEX.md`'s "Minimum viable context sets" the corrected anchors are:
`tools.cpp` parse sites 5018 and 5023, usage 5978-6030 (the non-reversible model list is at
5998-5999); `phyloanalysis.cpp` 164-179 and 422-461; `partitionmodel.cpp` 61-169, 295-338 and
733-868 (672-709 is the end of `computeMarginalLhForPartitions`, and 807 falls inside a
commented-out block); `modelfactory.cpp` 209-228, 284-305 and 1253-1377 (1259-1273 is a
commented-out function); `modelmarkov.cpp` 2119-2131 (2093-2117 is a commented-out older version
of the same function); `modelprotein.cpp` 1107-1249. Elsewhere, the citation block given as
165-177 at `ARCHITECTURE.md:653` and `FILE_INDEX.md:319`, and as 162-177 at `ARCHITECTURE.md:719`,
is at 164-179; `reportNexusFile`, given as 422-459 at `ARCHITECTURE.md:664`, ends at 461;
`ModelProtein::init`, given as 1106-1245 at `ARCHITECTURE.md:707` and `FILE_INDEX.md:100`, is at
1107-1249; `PartitionModel::targetFunk`, given as 299-336 at `FILE_INDEX.md:284`, ends at 338.

Applied later in the session at Peter's request, as minimal corrections: the first five items
above, at six locations (`AA_MODEL_INFERENCE.md` sections 4.6 and 16; `ARCHITECTURE.md` section 17,
in two places; `FILE_INDEX.md` line 50 and its "Minimum viable context sets", which now carries
the corrected anchors of the previous paragraph). Not applied: the anchors that paragraph lists as
elsewhere, and the missing current-code facts of the sixth item.

### Failed

A read-only search subagent, launched to sweep for other code paths that change model state,
stalled after 600 seconds without reporting. The same questions were answered by direct searches
of optimizer call sites, external writers of rates and frequencies, and `createModel` callers,
which found the `-jointopt` and +I+G checkpoint paths. One question put to Peter referred to
slices S1 and S2 before the plan had defined them, so he could not answer it as asked.

### Next

1. S0: write the regression driver and record the baseline from the unmodified binary (PLAN.md,
   next step), then complete the rest of S0.
2. Peter: confirm or replace the drafted scientific motivation and success criteria in PLAN.md,
   and supply the generating tool and model for the synthesis and for P-log, for
   `AI_DISCLOSURE.md` (carried over).

## 2026-09-23: design imported, reference documents corrected, goal written

### Done

Imported the design stage's three documents into `docs/agent/design/` as byte-identical copies
(the unified discrepancy synthesis and the two independent plans), with a `README.md` giving
provenance, SHA-256 hashes, and precedence. The two plans' hashes match the fingerprints in the
synthesis's section 14.

Recorded decisions in `docs/agent/DECISIONS.md`: entry 001 (all work on the fork's
`nq-constrained-pi` branch, intended for an eventual upstream pull request, per Peter), and the
synthesis's D01 to D10 as a separate section of mathematical and methodological decisions,
adopted by Peter and explicitly revisable. Added dated notes to the pending candidates that the
design contradicts; none was ratified.

Wrote the goal section of `docs/agent/PLAN.md` and added the design folder and
`AA_MODEL_INFERENCE.md` to its document table. Every other section of the plan is still open.

Added a statement of purpose to `ARCHITECTURE.md`, `FILE_INDEX.md` and `AA_MODEL_INFERENCE.md`:
the three describe current code and prescribe nothing. Removed or neutralized the design advice
that had accumulated in them (in `ARCHITECTURE.md`: the "constrained nQ belongs to the indirect
family" callout, the `getNDimFreq` callout, the "what transfers to the 20-state problem" passage
including the claims that nothing downstream needs changing and that the `FREQ_USER_DEFINED`
skip would be sound, the π-constraint parameter derivation, and the prescriptive rows of the
code-location table; about twenty-five similar lines in `FILE_INDEX.md`). Updated `CLAUDE.md`'s
reading order and build section.

Corrections of fact, each read in source at `63c330d9` this session:

- The MSVC build route in `CLAUDE.md` and `ARCHITECTURE.md` section 17 cannot work; replaced
  with a proposed WSL2 and clang procedure, marked as not yet run.
- `-m NONREV+F{...}` is a nonstationary-root model, not an internally inconsistent one.
- In the `NONREV` branch the LG seed is converted before any `+F{...}` vector is read
  (`modelprotein.cpp:1207-1242`), and the conversion uses whatever `state_freq` holds
  (`modelmarkov.cpp:112-119`).
- Linked optimization computes gradients with `Optimization::derivativeFunk` on the
  `PartitionModel` object; no model class can override that path. The only `derivativeFunk`
  override outside `Optimization` is `PhyloTreeMixlen`.
- The `PartitionModel` constructor calls `adaptStateFrequency` for linked `FREQ_ESTIMATE` and
  `FREQ_EMPIRICAL` models and skips it otherwise (`partitionmodel.cpp:116-165`).
- `reportNexusFile` writes 6 significant digits, labels every model `GTRPMIX`, and writes a
  uniform frequency line for a non-reversible Q.
- `-mset` and `-madd` are split on commas (`utils/tools.cpp:588`), so a `+F{...}` model string
  cannot be passed through them.
- `decomposeRateMatrixNonrev` is virtual (`modelmarkov.h:345`).
- The CLAUDE.md partition smoke test used DNA data (`example/example.phy`), which cannot
  exercise the protein `NONREV` path; replaced with `test_scripts/test_data/turtle_aa`.
- The upstream regression harness runs turtle DNA and protein analyses at a tolerance of one
  log-likelihood unit; none of its commands names `NONREV`, `NQ.*`, `GTR20`, `UNREST`, a
  Lie-Markov model, or `--model-joint`.
- **`NDEBUG` correction.** Earlier entries and documents, including this changelog's 2026-09-15
  second-session entry, state that `ASSERT` vanishes in Release builds. For gcc and clang the root
  `CMakeLists.txt` replaces `CMAKE_CXX_FLAGS_RELEASE` with flags that omit `-DNDEBUG` (lines 400
  and 420), and nothing else in the build defines it, so `ASSERT` appears to stay active in
  Release. Read from the build files; to be confirmed from the first build's configure output.
  `AA_MODEL_INFERENCE.md` section 15 and `ARCHITECTURE.md` were corrected accordingly.

State of the machine, checked this session: WSL2 Debian 12 has cmake 3.25.1, gcc 12.2, make and
git; clang, libomp, Eigen and Boost are not installed; `sudo` needs a password; there is no
IQ-TREE clone in the WSL filesystem; the VM has 12 cores and 6 GB of memory. The Windows checkout
has `core.autocrlf=true`, so its shell scripts have CRLF line endings.

Copied the design stage's check scripts `verify_constrained_nq.py`, `check_builtin_matrices.py`
and `chart_fd_bfgs_compare.py` unmodified into `docs/agent/design/scripts/`, separate from
development code, with their SHA-256 recorded in the design README. The fingerprint of
`chart_fd_bfgs_compare.py` matches the synthesis. Left out `e6_n20_big.py`, which cannot run
because its `e4_nonrev` module was never supplied. None of the scripts was rerun.

Later the same day Peter installed clang, lld, libomp, Eigen and Boost in WSL2 Debian and
**built the unmodified branch successfully** (`[100%] Built target iqtree3`, clang 14.0.6,
Boost 1.74, system zlib 1.2.13), reading the source from this Windows working copy and writing
the build to `~/iqtree3-build`, with no second clone. The procedure is now the verified one in
`CLAUDE.md`. From the configure output: the Release CXX flags contain no `-DNDEBUG`, so `ASSERT`
is active; googletest is fetched by `cmaple` at configure time; `CMAKE_POLICY_VERSION_MINIMUM`
is unused with CMake 3.25. An incremental rebuild after touching `model/modelunrest.cpp` took
15.5 s, a no-op build 2.2 s. Pushes now work through the narrowed permission rule (commit
`1767d1ee`), and the fork's GitHub Actions run upstream's CI workflow on every push to the branch.

Smoke tests of the unmodified binary, run from `~/iqtree3-smoke` with `-T 1 -seed 1`, all exit 0:

| Run | Command (after `iqtree3`) | Log-likelihood | Wall time |
|---|---|---|---|
| LG+G4 | `-s example/aa_example.phy -m LG+G4` | -7301.8799 | 16.1 s |
| NQ.pfam | `-s example/aa_example.phy -m NQ.pfam` | -7577.8547 | 20.2 s |
| UNREST | `-s example/example.phy -m UNREST` | -22669.6869 | 3.5 s |
| NONREV | `-s example/aa_example.phy -m NONREV` | -6999.7817 (413 free parameters: 379 rates plus 34 branches) | 67.4 s |
| joint | `-s test_scripts/test_data/turtle_aa.fasta -p test_scripts/test_data/turtle_aa.nex --model-joint NONREV` | -4974.5432 | 155.6 s |
| re-import | same data, `-m joint.Q.txt -te joint.treefile` | -4974.5436 | 0.1 s |
| +F through joint | same data, `-te joint.treefile --model-joint "NONREV+F{0.08,0.06,0.04,0.05,0.02,0.04,0.07,0.07,0.02,0.05,0.10,0.06,0.02,0.04,0.05,0.07,0.05,0.01,0.03,0.07}"` | -4986.6358 | 48.5 s |

Findings from these runs:

- `joint.best_model.nex` records only `NONREV+FO` per partition, without the estimated rates, so
  it cannot carry a learned matrix. The matrix is printed in the `.iqtree` report under "Full Q
  matrix and state frequencies (can be used as input for IQ-TREE)" at **6 decimal places**;
  `joint.Q.txt` is those 21 lines (20 Q rows and the frequency row). Re-importing it reproduced
  the fit's log-likelihood to 4e-4 with no frequency-mismatch warnings.
- Many rates in both joint fits sit at the optimizer floor (printed as 0.000070 and 0.000014
  after normalization) on this small data set (774 sites, 379 parameters).
- A literal `+F{...}` vector in `--model-joint` reached the linked model: the report's frequency
  row equals the supplied vector exactly, Q was fitted with it as a fixed root distribution
  (the nonstationary-root path), and no "Mean state frequencies" pooling occurred. The report
  shows only the linked model's frequencies, so the per-partition claim rests on the source
  trace. The linked model's printed name drops the `+F{...}` suffix.
- `reportNexusFile` is used only for `--link-exchange-rates`, not for `--model-joint`;
  `ARCHITECTURE.md` and `FILE_INDEX.md` were corrected.

### Failed

The first configure failed with `lld not found on PATH`: the install command proposed in
`CLAUDE.md` omitted `lld`, which the build requires for clang on Linux. Fixed by installing it.
Commands run from Claude Code through `wsl.exe` first lost their `$VAR` expansions and had their
`/mnt/c` paths rewritten by Git Bash; the working pattern (a script file, `MSYS_NO_PATHCONV=1`)
is recorded in `CLAUDE.md`. `/usr/bin/time` and `bc` are not installed, so the upstream
`test_iqtree.sh` harness cannot run here as is.

### Next

1. Write the high-level code plan into `PLAN.md` (a fresh agent, from the prompt prepared this
   session).
2. Supply the generating tool and model for the synthesis and for P-log, for `AI_DISCLOSURE.md`.

## 2026-09-15 (second session): complete description of amino-acid model inference

### Done

Wrote `docs/agent/AA_MODEL_INFERENCE.md`, a 1722-line reference describing, as mathematics with
the implementing code, every method IQ-TREE 3 uses to infer amino-acid substitution matrices,
reversible and non-reversible. It covers the seven estimation procedures (fixed empirical matrix,
`GTR20`, `NONREV`, QMaker/nQMaker joint estimation across partitions, profile mixtures and
GTRpmix, PMSF, MUTSEL), the shared numerical machinery, model selection, parameter counting,
output formats, and a list of defects. Section 16 separates what was read directly from what was
established by delegated reading, and what is a derivation rather than a code fact.

Findings that were not in `ARCHITECTURE.md` or `FILE_INDEX.md` and that bear on this project:

- **Gradients for every amino-acid rate and frequency parameter are numerical one-sided forward
  differences**, step `1e-4 * |x|`, `Optimization::derivativeFunk`, `utils/optimization.cpp:916`.
  No substitution model in the tree overrides `derivativeFunk`. One gradient costs `ndim+1` full
  tree traversals, so 380 per gradient for `NONREV`. The gradient convergence tolerance is also
  1e-4, which is the truncation-error scale of the difference itself, so the stopping test sits
  at the noise floor of the quantity it tests. This must be stated in any methods section
  reporting a `NONREV` or `GTR20` fit, and it is the strongest argument for keeping any new
  parameterisation low-dimensional.
- **Box constraints are enforced by clamping the trial point inside the line search, not by
  projecting the direction.** The Armijo test then compares the objective at the clamped point
  against a predicted decrease computed from the unclamped direction. A parameter on a bound with
  an outward direction cannot move, which is why `restartParameters` exists. `ModelMarkov` sets
  `bound_check = false` everywhere, so `GTR20` and `NONREV` never restart; the GTRpmix path
  (`ModelMixture::setBounds`, protein branch) sets it true and therefore does restart randomly.
- **L-BFGS-B is vendored and present but commented out** of `ModelMarkov::optimizeParameters`
  since 2019-09-05 over NaN issues. A genuinely bound-constrained optimiser exists in the tree and
  is not used for matrices.
- **No standard errors are available.** `dfpmin` frees its approximate inverse Hessian on every
  return path with no write-back, so the asymptotic covariance of the rate parameters is
  discarded. Copying `hessin` out before `FREEALL` is the hook if that is ever wanted.
- **`total_num_subst` is divided out at exponentiation time for reversible models and not for
  non-reversible ones.** With the default value of 1.0 the two agree exactly; the asymmetry would
  only bite for a non-reversible mixture component, which is currently unreachable.
- **Root position is a genuinely estimated quantity for non-reversible models**, by local search
  over branches within `root_move_dist` (default 2) during NNI search, plus `--root-test` and
  `--rootstrap`.
- **The nQMaker objective is an unweighted sum of per-partition log-likelihoods**, summed
  serially in a fixed order after the parallel loop specifically so the finite-difference gradient
  is bit-reproducible independent of thread count. The shared matrix is counted once in the
  degrees of freedom, not once per partition.
- **`--init-model DIVMAT` is disabled** behind `ASSERT(0 && "init_by_div_mat not working")`,
  which vanishes under `NDEBUG`, so a release build silently runs a partial version that passes
  the raw row-normalised divergence matrix instead of its logarithm and applies it only to the
  representative partition. Do not use it.
- **ModelFinder is not exhaustive by default.** `filterRates` is on (`ratehet_set = AUTO`) with
  `--score-diff 10.0`, so rate-heterogeneity options are chosen from the first matrix and then
  applied to the other 55 matrix-and-frequency combinations. The default protein candidate set is
  28 x 2 x 22 = 1232 models, and BIC uses the number of sites, not patterns, as sample size.
- **`mutsel_rust/` has now been read.** It is 9 files and 10,839 lines, not the 13 files and ~13k
  lines stated in `ARCHITECTURE.md`. The model is Halpern-Bruno mutation-selection with a shared
  reversible mutation matrix and one free log-frequency vector per site; fitnesses are derived as
  `log pi^s - log pi^mut`, which makes `pi^s` stationary for `Q^s` exactly. It is **reversible**,
  it is fitted by **AdamW with automatic differentiation** rather than BFGS, and it is a **MAP
  estimate** under three quadratic log-space priors, not an ML estimate. It is gated off by
  default because `USE_MUTSEL` is tested but never declared with `option()`.

### Corrections owed to existing documents, not yet applied

Left for Peter to approve rather than edited in place, since the task was to write a new
document:

- `docs/agent/FILE_INDEX.md:202` names a `--matrix-exp` flag that does not exist anywhere in the
  source. The real flags are `--eigenlib`, `--eigen`, `--scaling-squaring`, `--lie-markov`
  (`utils/tools.cpp:5093-5108`), and the default is `MET_EIGEN3LIB_DECOMPOSITION`.
- `docs/agent/ARCHITECTURE.md:36-41` describes `mutsel_rust/` as unread and as 13 files / ~13k
  lines. Both statements are now superseded; see Section 11 of the new document.

### Failed

Nothing was attempted that failed. The build was not exercised, so no claim in the new document
rests on running IQ-TREE.

### Next

Two things follow naturally. First, apply the two documentation corrections above. Second, the
new document's Section 7 states the parameter arithmetic for a pi-constrained nQ (360 free
parameters, nested in 379) and Section 4.5 states why a low-dimensional parameterisation matters
so much given numerical gradients; both belong in `docs/agent/PLAN.md` once the goal is settled.

## 2026-09-15: codebase mapping, documentation scaffold, fork setup

### Done

Mapped the parts of IQ-TREE relevant to non-reversible amino-acid model inference and produced
two reference documents for agents, `docs/agent/ARCHITECTURE.md` (how the system is built, its
conventions, and where this project's seams are) and `docs/agent/FILE_INDEX.md` (a tiered index
of which file to open and when, including an explicit do-not-read list).

Substantive findings, all verified against source at baseline `63c330d9`:

- Non-reversible inference has no module of its own. It is 98 `is_reversible` branch sites
  across 25 live files. `NONREV` is a name string handled inside `ModelProtein::init`
  (`modelprotein.cpp:1207`), not a class. `UNREST` by contrast is a class.
- π is re-solved from Q on every likelihood evaluation, at `modelmarkov.cpp:1267`, by
  `computeStateFreqFromQMatrix` (`modelmarkov.cpp:2119`), an Eigen QR solve.
- `ModelLieMarkov::setBasis` (`modelliemarkov.cpp:1087`) **already implements this project's
  feature for 4-state DNA**: given a target π it shifts the basis matrices so every Q in the
  span has that π as its stationary distribution, reduces the free parameter count by the
  frequency degrees of freedom, and warns when a requested π is unreachable. The 20-state
  generalization is the project. What transfers and what does not is written up in
  `ARCHITECTURE.md` section 9.
- Parameter arithmetic: 380 off-diagonal entries, 379 free under current `NONREV` after removing
  global scale, 360 under a π constraint, because πᵀQ = 0 has rank n-1. The models are nested,
  so a likelihood-ratio test between them is available.
- `-m NONREV+F{...}` is a live but unsound path: it pins `state_freq` and skips the stationarity
  solve while leaving Q unconstrained, so the root distribution is not stationary for the fitted
  Q. This is an argument for a new model name rather than overloading `NONREV`.
- Dead code that misleads searches: `model/modelnonrev.{cpp,h}` are 0 bytes and unbuilt;
  `model/modelgtr.cpp` is unbuilt and includes a header that does not exist; `cmaple/` is a
  separate engine with its own duplicate `NONREV` and `GTR20` handling.

Set up the documentation structure described in `docs/agent/PLAN.md`: `PLAN.md` (living,
overwritten), `ARCHITECTURE.md` and `FILE_INDEX.md` (corrected in place), `DECISIONS.md` (append
only), and this changelog. Added `CLAUDE.md` at the repository root and `model/CLAUDE.md`, which
Claude Code loads automatically.

Fixed the git topology. `origin` now points at the fork `petergoodman/iqtree3` and `upstream` at
`iqtree/iqtree3` with its push URL disabled. Found and removed a real hazard: `branch.master.remote`
still pointed at `upstream` after the remote rename, so a bare `git push` on `master` would have
targeted the official repository. Synced `master` from `8977d31a` to `63c330d9` (tag `v3.1.4`,
64 commits) as a fast-forward, created and pushed branch `nq-constrained-pi`, and merged the
upstream changes into it without conflict.

Re-anchored every line reference in both reference documents against the new baseline.

### Failed

The Release build did not complete. Two causes, both now understood:

1. PowerShell splits the unquoted argument `-DCMAKE_POLICY_VERSION_MINIMUM=3.5` into
   `-DCMAKE_POLICY_VERSION_MINIMUM=3` and `.5`. Confirmed with
   `cmake -E echo -DCMAKE_POLICY_VERSION_MINIMUM=3.5`. CMake then rejects the value for every
   vendored subproject that needs the policy override, which presents as a broken CMake install
   rather than a quoting bug. The fix is to quote the whole token.
2. The bad value was cached in `build/CMakeCache.txt` as
   `CMAKE_POLICY_VERSION_MINIMUM:UNINITIALIZED=3`, so correcting the quoting alone does not
   help. The build directory has to be deleted first, and it was also stale against a
   64-commit jump that changed three `CMakeLists.txt` files.

The corrected sequence is recorded in `CLAUDE.md` and in `ARCHITECTURE.md` section 17 but has
**not yet been run to completion**. Whether upstream `v3.1.4` compiles on this machine is
therefore still unknown.

### Next

1. Run the corrected configure and build. Until that succeeds, nothing else is safe to build on.
2. Read `mutsel_rust/` (13 files, roughly 13k lines of Rust) and `utils/mutsel_wrapper.{cpp,h}`,
   which arrived upstream in v3.1.4 and have not been reviewed. Mutation-selection models bear
   directly on the relationship between a mutational process and stationary amino-acid
   frequencies, so this may overlap with, conflict with, or supply machinery for this project.
   Update the Tier 6 entry in `FILE_INDEX.md` with the verdict.
3. Write `docs/agent/PLAN.md`, which is still a placeholder. In particular settle where the
   target π comes from (literal vector, empirical composition, or named profile), since that
   choice changes the degrees of freedom charged in `getNDimFreq()`.
4. Ratify or reject the four candidate decisions recorded in `docs/agent/DECISIONS.md` and
   convert them into numbered entries.
5. Replace the deny rules in `.claude/settings.json`, which still reference a `data/raw/`
   directory that does not exist in this repository and do not protect the vendored
   subdirectories.
