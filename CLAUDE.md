# IQ-TREE 3 fork: π-constrained non-reversible amino-acid models

Fork of `iqtree/iqtree3` (C++17, CMake). The project adds constrained maximum-likelihood
estimation of non-reversible amino-acid rate matrices under a supplied target stationary
frequency vector. Goal, scope, plan and next step: `docs/agent/PLAN.md`; where it is silent, ask.

Project facts only. Personal working preferences live in `~/.claude/CLAUDE.md`; personal
project-specific notes go in `CLAUDE.local.md` (add it to `.gitignore` first).

## Read these before starting

Every session:

1. `docs/agent/PLAN.md`: goal, scope, constraints, open risks, current state, next step.
2. The top entry of `CHANGELOG.md`: where the last session stopped.

Only when the task needs them:

3. `docs/agent/CODE_PLAN.md`, after `PLAN.md`, when implementing or testing a slice: that
   slice's sections.
4. `docs/agent/DECISIONS.md`, the active rules: the entries a task cites, and all of it before
   planning a slice or changing an approach.
5. The slide decks in `docs/agent/design/presentation/`, the maintainer-approved statement of
   the method, before planning or changing the method. The longer design documents in
   `docs/agent/design/` (start with its `README.md`; the synthesis governs conflicts among them)
   only when the decks do not settle the question.
6. `docs/agent/ARCHITECTURE.md` and `docs/agent/AA_MODEL_INFERENCE.md`: the relevant section,
   before touching IQ-TREE code not yet read in the session. They describe upstream code and
   prescribe nothing; what to build comes only from items 1 to 5.
7. `docs/agent/UPSTREAM_FINDINGS.md`: the evidence behind a question for the maintainers or an
   upstream-behaviour risk, when relaying one or rechecking that behaviour.

Not read at the start: `AI_DISCLOSURE.md`, older `CHANGELOG.md` entries, and
`docs/agent/archive/` (frozen history, read only to trace how a rule arose). `model/CLAUDE.md`
loads automatically for work under `model/`.

## Commands

**The build does not use MSVC.** MSVC cannot compile this code (variable-length arrays and
OpenMP 3.0 loops in `tree/phylokernelnew.h`; see `docs/agent/ARCHITECTURE.md` section 17). The
build runs under WSL2 Debian 12 with clang 14, reading the source from this Windows working copy
and writing build output to the Linux filesystem. There is one working copy; do not create a
second clone. The one exception is the code-only branch's build (Git), from a `git archive` snapshot
with no history, read-only. Verified 2026-09-23 (unmodified code, `[100%] Built target iqtree3`).

```bash
# one-time, needs sudo (already done on this machine):
sudo apt-get update && sudo apt-get install -y clang lld libomp-dev libeigen3-dev libboost-dev
# in an interactive Debian terminal, turn conda off first: its base env ships its own Boost,
# OpenMP and libstdc++, which CMake can pick up instead of the system copies
conda deactivate
cmake -S /mnt/c/Users/peter/BioInformatics/iqtree3 -B ~/iqtree3-build -DCMAKE_BUILD_TYPE=Release \
      -DCMAKE_C_COMPILER=clang -DCMAKE_CXX_COMPILER=clang++
cmake --build ~/iqtree3-build -j 4
# binary: ~/iqtree3-build/iqtree3 (Linux path /home/petergoodman/iqtree3-build/iqtree3)
```

- `lld` is required: `CMakeLists.txt:451-461` stops the configure without it when the compiler is
  clang. The configure downloads googletest (via `cmaple`), so it needs network access.
- `-DCMAKE_POLICY_VERSION_MINIMUM=3.5` is unused with this machine's CMake 3.25 and system zlib;
  it is needed only with CMake 4.x. If CMake is ever called from PowerShell, quote every `-D`
  token whose value contains a period.
- The `mutsel_rust` subproject is off unless `-DUSE_MUTSEL=ON`, so no Rust toolchain is needed.
  Upstream CI passes that flag; a development build should not.
- `-j 4` rather than `-j`: the WSL VM has 6 GB of memory.
- Delete `~/iqtree3-build` before re-configuring after a failed configure, so that no stale value
  in its `CMakeCache.txt` survives.
- **Running WSL from Claude Code's Bash tool.** `wsl.exe` joins its arguments into one command
  line, so `$VAR` inside `wsl.exe -d Debian -- bash -c '...'` is expanded by the outer Linux shell
  and usually comes out empty. Put multi-step commands in a script file and run it with
  `MSYS_NO_PATHCONV=1 wsl.exe -d Debian -- bash /mnt/c/.../script.sh`; without
  `MSYS_NO_PATHCONV=1`, Git Bash rewrites `/mnt/c/...` into a Windows path. Shells started this way
  do not activate conda.
- Write run outputs outside the repository (for example `~/iqtree3-smoke`), never into the
  working copy.
- Smoke tests: `-s example/aa_example.phy` with `-m LG+G4`, `-m NQ.pfam`, `-m NONREV`;
  `-s example/example.phy -m UNREST` (DNA); protein partition path
  `-s test_scripts/test_data/turtle_aa.fasta -p test_scripts/test_data/turtle_aa.nex --model-joint NONREV`.
  `example/example.phy` is DNA and cannot exercise `NONREV`.
- Regression scripts live in `test_scripts/`; CI runs `test_iqtree.sh` then `verify_results.sh`.
  They do not exercise `NONREV`, `NQ.*`, `GTR20`, or `--model-joint`, and `test_iqtree.sh` needs
  `/usr/bin/time`, which this Debian does not have installed (nor `bc`).
- **Python runs only in the project's conda environment**, `iqtree3-fixedeq` in WSL (decision 013,
  built from `test_scripts/fixedeq/environment.yml`; on Puma, Peter builds it from the lock file),
  never in the Windows or Debian system Python:
  `~/anaconda3/bin/conda run --no-capture-output -n iqtree3-fixedeq python ...`. Tests, from the
  repository root: `... python -m pytest test_scripts/fixedeq/tests -q -p no:cacheprovider`.
  Conda's FutureWarning about the `defaults` channel is harmless.
- **Drivers and git.** Pass `--git git.exe`: Linux git inside WSL sees hundreds of false changes
  in this working copy (line endings). `regress.py run`, `probes.py`, `differential.py` and
  `sanitize.py run` refuse an unclean tree, untracked files included, unless given
  `--allow-dirty`, which is for development checks. Commit first only for a gate run whose result
  is recorded, and create or edit no repository file while it runs.
- **Regression driver**: `test_scripts/fixedeq/regression/regress.py` (`freeze`, `run`,
  `baseline`, `compare`; the baseline's layout and comparison rules are `CODE_PLAN.md` section
  3.4). The baseline came from the frozen unmodified binary `~/iqtree3-baseline/iqtree3` (SHA-256
  beside it), never rebuilt or overwritten. After a source change, `run` the new build into a new
  directory, then `compare --baseline baseline/baseline.json --baseline
  baseline/run12/baseline.json --baseline baseline/run13/baseline.json`.
- **Gate binaries** are frozen under `~/iqtree3-binaries/<SHA-256 prefix>/`; PLAN.md's current
  state names the latest.
- **CR equivalence** (`CODE_PLAN.md` 3.9): `nqcchecks.py` with every case, run twice from one clean
  commit into two new directories, once with `--binary ~/iqtree3-binaries/25d78d6e/iqtree3` (R) and once
  with the candidate (C), the other arguments equal (`--previous-binary` the gate binary); then
  `nqc/equivalence.py compare --reference R --candidate C --out OUT --git git.exe`, adding `--message --h1
  made|dropped` once C holds the message commit.
- **Sanitizer build** (decision 022; flags, coverage, expected upstream reports and build times in
  `CODE_PLAN.md` section 3.6): `sanitize.py build --build-dir DIR --git git.exe` into a new
  directory; `sanitize.py run --binary DIR/iqtree3 --build-dir DIR --out OUT --git git.exe`, with
  `--regression-runs`, `--probes`, `--no-differential` and `--nqc-cases` (`--alisim` with the
  frozen binary for `short`); `sanitize.py scan OUT` groups the reports. Any `-S` run at `-v` or
  above is stopped at IQ-TREE's closing print (maintainer question 6), so sanitizer runs of `-S`
  stay at default verbosity. The unmodified sanitizer binary is frozen at
  `~/iqtree3-baseline-asan/iqtree3` (SHA-256, `sanitizer-build.json` and `CMakeCache.txt` beside
  it), never rebuilt, so a later finding can be checked against unmodified code.
- **Probe driver**: `test_scripts/fixedeq/probes/probes.py --binary BIN --out DIR --git git.exe
  [--only a,b,...]` reruns the S0 runtime probes, in about 45 minutes of compute.
  `test_scripts/fixedeq/manifest/manifest.py --out test_scripts/fixedeq/manifest --git git.exe`
  regenerates the G0 manifest. The manifest is the frozen record of S0: later decisions
  supersede it, and it is not regenerated when they change.
- **Profiling driver** (S3c): `test_scripts/fixedeq/profile/profiling.py`, three steps
  (`simulate --alisim ~/iqtree3-baseline/iqtree3`, `windows`, `fits`), each with `--git git.exe`;
  the full commands are in its docstring. It runs IQ-TREE under Debian's gdb 13.1, which finds
  functions in the stripped binary through its dynamic symbols. gdb's shell start must stay on:
  with it off, gdb keeps the backslashes it puts before braces, and IQ-TREE rejects `+G4{0.5}`.
- **SIM-1 drivers** (`test_scripts/fixedeq/sim/`, `CODE_PLAN.md` section 3.8; full commands in each
  docstring), each with `--git git.exe`, writing results.json and report.md into a new
  `~/iqtree3-runs/sim1/<stamp>-<commit8>-<step>/` and refusing an unclean tree unless `--allow-dirty`:
  `alisim_check.py run --frozen ~/iqtree3-baseline/iqtree3 --gate BIN`; `exact.py recover` and
  `screen`; `birddata.py fetch --register FILES`, `inventory`, `scaffold --binary
  ~/iqtree3-baseline/iqtree3`; `pipeline.py simulate`, `fit`, `metrics`, `checks`, `pilot`. π* is
  `sim/target.txt`, the bird scaffold `sim/scaffold/`; the raw bird data in
  `~/iqtree3-data/raw/nqmaker-dryad/` were downloaded by Peter in a browser (Dryad refuses scripts).
- **CLOAK** (SIM-2's masking arm, decision 045): Peter's validated build in
  `~/iqtree3-data/tools/muscle-cloak-v0.3.0/`, read-only; read its `README.md` first. Ensemble:
  `muscle-cloak-v0.3.0 -align seqs.fa -stratified -output ens.efa` (16 alignments, input unaligned);
  then `muscle-cloak-v0.3.0 -cloak ens.efa -output out.afa` (default `-mincol 2` is the published
  algorithm). Which residues CLOAK removes comes only from that folder's `cloak_residue_map.py`, run in
  the conda environment, never from matching output rows to sequences (repeated letters make that
  ambiguous). Record the binary's SHA-256 (in the README, `f461271d...`) with every result. Input is
  BAliBASE 3.0 reference sets 1 to 5 (Thompson et al. 2005, doi:10.1002/prot.20527), the benchmark of
  CLOAK's paper, Wheeler et al. (doi:10.1093/molbev/msag182): `BAliBASE_R1-5.tar.gz` from
  `http://bigest-icube.fr/balibase/BalibaseDownload/`, placed by Peter in `~/iqtree3-data/raw/balibase/`.
- **Papers**, read-only, in `~/iqtree3-data/raw/papers/` with `SHA256SUMS`: QMaker (Minh et al. 2021,
  doi:10.1093/sysbio/syab010), nQMaker (Dang et al. 2022, doi:10.1093/sysbio/syac007) and CLOAK
  (Wheeler et al. 2026, doi:10.1093/molbev/msag182), main texts without supplements. Read them there
  before fetching. The Read tool cannot open PDFs on Windows (no poppler there): in WSL, `pdftotext
  -layout FILE -` for text, and for figures and equations `pdftoppm -f N -l N -r 150 -png FILE
  SCRATCHPAD/name`, then Read the PNG.
- **S7 data** (decision 048): `test_scripts/fixedeq/s7/orthomam.py fetch --git git.exe` downloads Wheeler et al.'s
  deposit (OrthoMaM loci and split, species tree) at its pinned commit into `~/iqtree3-data/raw/wheeler2026-cloak/`,
  read-only; `orthomam.py inventory --git git.exe` checks it against the paper into a new `~/iqtree3-runs/s7/` directory.
  Realignment (`CODE_PLAN.md` section 4, S7, step 2; usage in `s7/realign.py`'s docstring): Muscle5 release binaries in
  `~/iqtree3-data/tools/muscle-v5.3/` and `muscle-v5.1/`, read-only, SHA-256 beside each; on Puma
  `s7/slurm/realign.sbatch SHARD SHARDS RUNDIR TAR MUSCLE CLONE` per shard, then `realign.py collect --out RUNDIR --tarball`.
  Divvier-pf (step 3; usage in `s7/divvierpf.py`'s docstring): Divvier 1.01 in `~/iqtree3-data/tools/divvier-v1.01/`,
  read-only (read its `README.md`): `env/`, bioconda's build from `s7/divvier.lock`, is the one used; `src/`, built
  from source, is the backup. On Puma Peter makes the env from the lock on a compute node (`conda create -p PREFIX
  --file divvier.lock`), then `s7/slurm/divvierpf.sbatch SHARD SHARDS RUNDIR ALIGNED PREFIX/bin/divvier CLONE` per
  shard, ALIGNED being realign's `aligned.tar.gz`, then `divvierpf.py collect --aligned ALIGNED --out RUNDIR --tarball`.
- **Puma (UA HPC), for SIM-2 and S7.**
  - **Policy.** Under UA's agentic AI policy the agent never connects to the cluster, submits or
    operates jobs, or holds credentials. It writes and commits the scripts; Peter clones or pulls,
    submits, watches and downloads.
  - **Peter's norms.** One node, at most 94 cores, per job; about 5 jobs at once; no job arrays; jobs
    that finish within 48 h.
  - **No account or path in committed files.** His Slurm account and xdisk path are given on the
    command line and never written into a committed file.
  - **The machine.** Rocky Linux 9; AMD EPYC 7642 (AVX2); 5 GB a core; charged as cores × wall time;
    modules only on compute nodes. Batch jobs set `OMP_NUM_THREADS=1`: Muscle5 given `-threads 8` ran on
    one core in S7's realignment (CODE_PLAN.md section 4, S7, step 2), so a threaded program's first job on
    Puma is checked for CPU time over wall time before more are sized on its threads.
  - **Binaries.** The frozen and gate binaries run there unrebuilt (verified 2026-11-18).
  - **Conda.** It loads through a module, so only on a compute node (a job or an `interactive`
    session). Peter's block: `module load anaconda`, then `source ~/.bashrc && conda activate`, then
    `conda activate iqtree3-fixedeq`. After `set -euo pipefail` it has failed for him now and then,
    cause not established (`set -u` meeting an unset variable in `.bashrc` or conda's activation
    scripts is a common one, unverified), so a job script runs the block before `set -euo pipefail`
    and then stops unless the environment is active.
  - **Nothing written into the clone.** The drivers refuse a working copy with untracked files
    (`git status --porcelain`), and Slurm writes each job's `slurm-<jobid>.out` into the directory
    `sbatch` ran from (Slurm's default, not checked on Puma). Jobs are therefore submitted from the
    run directory, and the run directory, logs and any file Peter makes stay outside the clone;
    otherwise every job stops at its clean-tree check.
  - **Moving files.** Peter moves files to and from Puma with the HPC web GUI, through his Windows
    Downloads folder (`/mnt/c/Users/peter/Downloads` in WSL). The agent moves a download into its run
    directory under `~/iqtree3-runs/` in WSL, in the run directory's layout, checks each copy against its
    original and then deletes the original, or gives him one Debian command that does it; an upload it
    stages in Downloads. Never ask him to use WinSCP or to save into `\\wsl.localhost` (Peter, 2026-12-18).
  - **Where things are.** Runbook, design and cost: `CODE_PLAN.md` 3.8, "SIM-2's plan"; the budget
    ceiling: PLAN.md risk 26.
  - **SIM-2 commands** (driver `test_scripts/fixedeq/sim/sim2.py`; full usage in its docstring):
    - On the laptop, in WSL's conda, with `--git git.exe`:
      - `sim2.py design` (tasks, shards, the cost projection);
      - `sim2.py checks --frozen ~/iqtree3-baseline/iqtree3 --gate ~/iqtree3-binaries/25d78d6e/iqtree3`
        (with `--write-fixture` it writes `sim/fixtures/sim2_crossmachine.json`);
      - `sim2.py run --smoke --skip-checks --out DIR --shard 1 --shards 1 --cores 12 --curve FILE ...`
        (the smoke run);
      - `sim2.py collect --out RUNDIR`;
      - `sim2.py analyze --main TARBALL [--seeded TARBALL] --git git.exe` (laptop only; the only step that
        imports matplotlib).
    - On Puma, through `sim/slurm/sim2.sbatch SHARD SHARDS RUNDIR FROZEN GATE CLONE` (runbook steps 4
      and 5), with `--git git`. No `git pull` in Puma's clone while jobs run from it: each phase starts from
      the clone's scripts.
    - CLOAK's curve: `sim/cloak.py run --balibase ~/iqtree3-data/raw/balibase/BAliBASE_R1-5.tar.gz
      --cloak-dir ~/iqtree3-data/tools/muscle-cloak-v0.3.0`, resumable with `--out` on the same
      directory; then `cloak.py curve --run RUNDIR` with the same two paths. It writes
      `sim/masking/cloak_curve.tsv`, never over an existing file.
    - The calibration: `explore/stage_b_calibration.py --pilot DIR`.
  - **The seeded GTR20 arm** (decision 046; driver `test_scripts/fixedeq/sim/sim2_gtr20.py`, full usage in its
    docstring; refuses binaries other than round 1's):
    - On the laptop, in WSL's conda, with `--git git.exe`:
      - `sim2_gtr20.py design` (176 tasks, three shards, the first-wave check, the projection);
      - `sim2_gtr20.py run --smoke --skip-checks --out DIR --shard 1 --cores 12
        --curve ~/iqtree3-runs/sim2/20261120T114049Z-smoke-curve.tsv --frozen ... --gate ...` (the smoke run, on
        round 1's smoke data), then `explore/gtr20_window.py smoke --run DIR --reference
        ~/iqtree3-runs/sim2/20261120T114049Z-smoke`;
      - `explore/gtr20_window.py fits --frozen ... --gate ...` (the demonstration and calibration).
    - On Puma, through `sim/slurm/sim2_gtr20.sbatch SHARD RUNDIR FROZEN GATE CLONE` (CODE_PLAN 3.8's runbook),
      then `sim2_gtr20.py collect --out RUNDIR`.
- **`python` in the Bash tool is the Windows Store alias** and hangs waiting for input; never call it
  there (three hangs on 2026-11-16 and 17). Python runs only through WSL's conda, as above.
- **Long jobs need the laptop awake.** Windows Modern Standby pauses the WSL VM and every job in
  it; idle sleep is set to 3 minutes on battery and 15 minutes plugged in. A job that looks hung
  is usually paused. Compare IQ-TREE's CPU time with its wall-clock time, the VM's `uptime`, and
  Windows Kernel-Power events 506 and 507 before assuming a fault.
  - **Keep-awake helper.** For any job longer than a few minutes, start
    `powershell.exe -NoProfile -ExecutionPolicy Bypass -File C:/Users/peter/.claude/keepawake/keepawake.ps1 PATTERN`
    in the background, written exactly so, with forward slashes and no quotes. Peter's gitignored
    `.claude/settings.local.json` allows that command.
  - **How it works.** The helper holds the machine awake (`SetThreadExecutionState`) while
    `pgrep -fc PATTERN` in Debian finds the job, waiting up to 5 minutes for the job to appear,
    and releases when the job ends. The pattern must contain no space. A monitor whose command
    line matches the pattern keeps the helper holding. Its log, `keepawake.log` beside the
    script, is UTF-16: read it with `Get-Content`.
- **GitHub from the agent** (Windows `gh` 2.102.0, set up 2026-10-20): Peter's fine-grained
  token, read-only on `petergoodman/iqtree3` (Actions and Administration); `gh repo set-default`
  points at the fork. `.claude/settings.json` allows `gh run list`, `gh run view ID --log-failed`
  and `gh api` reads such as `repos/petergoodman/iqtree3/actions/permissions`, and denies
  `gh pr`, `gh issue`, `gh api` writes and printing the token. Email, notifications, billing, the
  "Run workflow" button and reruns stay with Peter.
  - A repository GitHub itself has disabled still reads `"enabled":true` from
    `actions/permissions`. The signs are a push with no check suite
    (`gh api repos/petergoodman/iqtree3/commits/SHA/check-suites`) and a red banner that only
    Peter sees on the Actions page.
  - A 401 means the token expired. Peter makes a new one and runs
    `Get-Clipboard | gh auth login --hostname github.com --with-token` in his own terminal, not
    the interactive login, which offers to take over git's credentials (pushes go through Git
    Credential Manager).

## Layout

- `model/` substitution models. Almost all project work happens here.
- `tree/` topology, branch lengths, likelihood kernels. `alignment/` sequence data.
- `utils/` `Params` singleton, CLI parsing, BFGS, eigendecomposition, checkpointing.
- `main/` analysis driver and reports (`phyloanalysis.cpp`), ModelFinder (`phylotesting.cpp`).
- `docs/agent/` documents for agents working on this project. Everything this fork adds to the
  documentation tree goes here, so upstream merges stay clean.
- `test_scripts/fixedeq/` this project's Python environment, oracle, drivers, tests and
  regression baseline; the rest of `test_scripts/` is upstream's.
- Not worth reading: `doc/` (generated Doxygen), `nn/`, `nn_models/`, `terrace/`, `phylo-yaml/`,
  `lib*/` and `test_scripts/iqtree2/`. `simulator/` is AliSim, read for SIM-1 (anchors in
  `CODE_PLAN.md` section 5).

## Conventions that differ from defaults

- Optimizer parameter vectors are 1-indexed. Rate arrays are 0-indexed.
- `targetFunk` returns negative log-likelihood. Invalid regions return `1.0e+30` rather than
  throwing.
- After changing model parameters: `decomposeRateMatrix()`, then `clearAllPartialLH()`, then
  recompute. Skipping the second silently produces wrong likelihoods.
- Use `outError` / `outWarning` / `ASSERT`, not `throw` / `assert` / `std::cerr`.
- Arrays read by likelihood kernels use `aligned_alloc<double>`, never `new double[]`.
- Global options are read through `Params::getInstance()` at the point of use.
- Adding a CLI option takes four edits, all in `utils/`: declare in `tools.h`, default it in
  `parseArg`, parse it in `parseArg`, document it in `usage_iqtree()`.
- A new file under `model/` must be added to `model/CMakeLists.txt` by hand. There is no glob.

## Gotchas

- `cmaple/` is a separate vendored engine with its own duplicate model hierarchy, including its
  own `NONREV` and `GTR20`. Keyword searches land there constantly. It is not the model layer
  IQ-TREE's ML search uses.
- `model/modelnonrev.{cpp,h}` are 0-byte placeholders. `model/modelgtr.cpp` includes a header
  that does not exist, and its contents are superseded by `modelmarkov.cpp`. Neither is in the
  build; do not read or edit them.
- `NONREV` is a name string handled inside `ModelProtein::init`, not a class.
- `-m NONREV+F{...}` currently pins π and skips the stationarity solve, leaving Q unconstrained.
  It is a live path and its behaviour should not be changed without a decision entry.
- `--model-joint` is absent from `usage_iqtree()` despite being documented on the website.
- Do not edit vendored directories (`cmaple/`, `pll/`, `ncl/`, `zlib-1.2.7/`, `yaml-cpp/`,
  `gsl/`, `sprng/`, `vectorclass/`, `terraphast/`, `booster/`, `lsd2/`, `whtest/`, `pda/`,
  `obsolete/`). Changes there create merge conflicts against upstream for no benefit.

## Git

- `origin` is the fork `petergoodman/iqtree3`. `upstream` is `iqtree/iqtree3`, and its **push
  URL is deliberately disabled** (`DISABLED_NO_PUSH_TO_UPSTREAM`) so that nothing can reach the
  official repository by accident. Do not re-enable it; contributing back is done by Peter
  opening a pull request from the fork on GitHub.
- **Never contact the IQ-TREE maintainers.** No agent opens issues or pull requests, comments,
  posts to discussions, or emails anyone at `iqtree/iqtree3`. Peter handles all communication
  with them; questions meant for the maintainers go to "Questions for the maintainers" in
  `docs/agent/PLAN.md`. Development on the fork never waits on upstream.
- Work happens on `nq-constrained-pi`. **Never commit to `master`**, which is kept as an exact
  mirror of upstream so that syncing stays a fast-forward.
  - **Side branches** (decision 001; first: CR's consolidation) branch from `nq-constrained-pi`. Build
    each in its own WSL directory (`~/iqtree3-build-<branch>`), so that every binary's source is known.
  - **Never switch branches while a build or driver runs** from the working copy: the drivers check
    the tree only at start, and the WSL build reads its source from this copy.
  - **CI:** `fixedeq.yaml` runs only on pushes to `nq-constrained-pi`, so a side branch's first commit
    adds its name to the push trigger, and a last commit on the branch removes it before the
    fast-forward. Pushing a side branch needs Peter's approval (`.claude/settings.json` allows only
    `git push origin nq-constrained-pi`).
  - **Merge back:** `git merge nq-constrained-pi` on the branch, rerun the branch's checks, remove the
    trigger line, then `git switch nq-constrained-pi; git merge --ff-only <branch>`. Never rebase or
    squash (decision 001). Puma's clone stays on `nq-constrained-pi`.
- **Code-only branch for the maintainers** (decision 047; first: `nqc-review`, from `nqc-consolidate`).
  The working copy stays on the source branch (`nq-constrained-pi`, or a side branch not yet merged back;
  `<source branch>` below) throughout and never checks out `master` or the code-only branch, whose trees
  lack `CLAUDE.md`, `.claude/` and the drivers. Pushing `master` needs Peter's approval; pushing the branch
  needs it too, after the source branch's sanitizer run; Peter sends the link.
  1. `git fetch upstream master:master` (fast-forward only, no checkout). `master` is not merged into
     `nq-constrained-pi` here: upstream's changes would reach the code path a study runs.
  2. The source paths: `model/modelnonrevfixedeq.{h,cpp}`, `model/CMakeLists.txt`,
     `model/modelmixture.cpp`, `model/modelprotein.{h,cpp}`, `model/partitionmodel.{h,cpp}`,
     `main/phyloanalysis.cpp`, `utils/tools.{h,cpp}`. Write `git diff 63c330d9 <source branch> -- <paths>`
     to the scratchpad; with a temporary `GIT_INDEX_FILE`: `git read-tree master`, `git apply --cached`
     (offsets allowed, no fuzz), `git write-tree`, `git commit-tree -p master`, `git branch <name>`.
  3. Check: `git diff --name-status master <name>` lists exactly those paths, and
     `git diff <source branch> <name> -- <paths>` has the same added and removed lines as
     `git diff 63c330d9 master -- <paths>`.
  4. The message says: source changes only; tests, records and tooling are on `nq-constrained-pi` of
     `petergoodman/iqtree3` at commit X, or, while the side branch has not merged back, on the side branch at
     the session's opening merge commit; a formal pull-request branch, maybe with more, follows. It is a
     new commit, not a squash.
  5. Build from `git -c core.autocrlf=false archive <name>` plus each submodule's (`cmaple`, `lsd2`) at its
     recorded commit into `~/iqtree3-src-<name>`: Git for Windows' system `core.autocrlf=true` would write
     CRLF, as in the working copy every tested binary was built from. Check every exported file against its
     blob (`git hash-object --no-filters`); only CRs may differ, and only where the tree's own `.gitattributes`
     sets `eol=crlf` (`terraphast/appveyor.yml`). Configure into `~/iqtree3-build-<name>`; freeze; then, from
     the working copy on the source branch, run the candidate suite with that binary and compare it with the
     reference by `CODE_PLAN.md` 3.9. Session D's `crd_chain.sh`, kept in its run directory
     (`~/iqtree3-runs/cr/20261206T052737Z-872c7992-review-chain/`), does all of this step.
- Baseline is `63c330d9` (upstream tag `v3.1.4`). The anchors in `docs/agent/` are verified
  against it.
- To sync: `git fetch upstream master:master` (fast-forward only, without checking out `master`,
  whose tree lacks the fork's files, `CLAUDE.md` and `.claude/` included), then, on
  `nq-constrained-pi`, `git merge master`. Afterwards, re-verify the `docs/agent/` anchors for any
  file the merge touched, in the same change. The code-only branch's procedure above syncs `master`
  alone.

## Records

Each kind of fact has one home. Other files cite it by section or number and do not restate it.

| Home | Holds | Budget |
|---|---|---|
| `docs/agent/PLAN.md` | goal, scope, constraints, open risks, questions for the maintainers, current state, next step | |
| `docs/agent/CODE_PLAN.md` | change map, specification, test procedures, per-slice task lists with known shortfalls, source line anchors | |
| `docs/agent/DECISIONS.md` | the active rules, edited in place | 12 lines per entry, the pass-line table excepted |
| `CHANGELOG.md` | what each session did, what failed, what is next; each slice's gate record | 10 lines per entry, 25 for a slice close |
| commit messages | measurements, commands, detail | |
| `AI_DISCLOSURE.md` | one entry per milestone | 15 lines per entry |
| this file, `model/CLAUDE.md` | build, environment, commands, conventions, gotchas | `model/CLAUDE.md` 60 lines |
| `ARCHITECTURE.md`, `AA_MODEL_INFERENCE.md` | upstream code at the baseline, corrected in place, never prescriptive | |
| `docs/agent/UPSTREAM_FINDINGS.md` | evidence behind the questions for the maintainers and upstream-behaviour risks (what was run or read, outputs, paths), keyed by `PLAN.md` number, never prescriptive | |

- **Decision bar.** A new entry only when Peter chooses between real alternatives and the choice
  constrains later code, tests or method. Corrections, shortfalls, status, measurements and
  settings go to their homes above. A wrong statement is fixed in its one home, with the fix
  named in the commit message, never as a new record.
- **Revisions.** A superseded decision is rewritten in place and its "Since" line updated; git
  and `docs/agent/archive/` keep the old text. Numbers are never reused; the number map at the
  end of `DECISIONS.md` keeps retired numbers resolvable.
- **Line numbers** appear only in `CODE_PLAN.md` (section 5 collects them) and the reference
  documents; `PLAN.md` and `DECISIONS.md` cite symbol names.
- **Stable identifiers.** Code, fixtures and the frozen G0 manifest cite decision numbers,
  `CODE_PLAN.md` section numbers and named blocks, `PLAN.md` constraints 1, 2 and 4, risks 5, 18,
  19, 22 and 24, maintainer questions 6 and 16, and S0's probe labels (a) to (g): keep them valid.
- **Closing a slice,** in one pass and one commit: the gate record in its `CHANGELOG.md` entry;
  `PLAN.md`'s current state and next step replaced, not appended to; the slice's list in
  `CODE_PLAN.md` section 4 cut to one line and the next slice's written; `DECISIONS.md` changed
  only where the slice changed a rule; the remaining budgets checked, consolidating anything over;
  the `AI_DISCLOSURE.md` entry.
- **Between slices,** any session that changes code, tests or rules updates `PLAN.md` and
  `CODE_PLAN.md` by replacing text, as a slice close does: they state what is true now. Audit
  chronology and "from <date>" tags go in `CHANGELOG.md` and commit messages; measurements stay
  only where a home's role needs them (a decision's Why, a risk's evidence,
  `UPSTREAM_FINDINGS.md`).
