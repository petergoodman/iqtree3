# model/ local notes

Loaded automatically when working on files in this directory. Map of upstream code:
`docs/agent/ARCHITECTURE.md`. This project's model is NQC, in `modelnonrevfixedeq.{h,cpp}` with
its pure module `fixedeqchart.{h,cpp}`; its specification is `docs/agent/CODE_PLAN.md` section 2.
The root `CLAUDE.md` always loads with this file; its conventions and gotchas (dead files
included) are not repeated here, except where this file adds detail.

## Build

`CMakeLists.txt` in this directory is a hand-maintained explicit source list with no globbing.
A new `.cpp` or `.h` here that is not added to it is silently never compiled, and the symptom is
a link error rather than a missing-file error.

## Invariants that are easy to break

- Optimizer parameter vectors are 1-indexed, `variables[1..ndim]`, and `variables[0]` is unused.
  Rate arrays are 0-indexed. Every `memcpy` against a variable vector is `variables+1`.
- `targetFunk` returns the negative log-likelihood, because the optimizers minimize.
- `getVariables` must return whether anything actually changed. Callers skip recomputation when
  it returns false.
- After any change to Q or to `state_freq`, call `decomposeRateMatrix()` and then
  `phylo_tree->clearAllPartialLH()`. Omitting the second gives wrong likelihoods with no warning.
- Arrays the likelihood kernels read must be allocated with `aligned_alloc<double>` or
  `ensure_aligned_allocated`, never plain `new double[]`, or the vectorized kernels crash.
- `ModelMarkov::setRates()` is `ASSERT(0)`. Override it if the model uses an indirect
  parameterization, and actually call it from `getVariables`.
- Complex eigen arrays `ceval`, `cevec`, `cinv_evec` alias the same allocation as `eigenvalues`,
  `eigenvectors`, `inv_eigenvectors`. Do not free or reallocate one without the other.
- `PartitionModel::targetFunk` runs partitions under OpenMP, so anything it touches must be
  thread-safe or per-partition.

## Conventions

Gate diagnostics on `verbose_mode >= VB_MED`. Read global options through `Params::getInstance()`
rather than threading new constructor arguments. Match the indentation of the file you are
editing, since older files use tabs and newer ones use four spaces. Comments follow IQ-TREE's style
(PLAN.md constraint 10): a short doc comment per function in the header, few in the `.cpp` and only
where the logic is not obvious, never a reference to this project's records, in code or output.
NQC's current comments break this until CR's session C rewrites them.

## Reversible and non-reversible

One boolean, `is_reversible`, separates the two. For non-reversible models `rates[]` holds all
`n(n-1)` off-diagonal entries of Q in row-major order, the tree is rooted, the eigen spectrum is
complex, and `state_freq` is an output derived from Q on every evaluation rather than an input.
The exception is NQC (`modelnonrevfixedeq.*`), whose `state_freq` is the fixed target π*, never
derived from Q.

## NQC output

NQC has no `writeInfo` override, so IQ-TREE's own model prints show nothing for it, as for NONREV.
Its `-v` record of each fit comes from `checkFit`, or for a linked fit from `endLinkedFit` on the
representative (`LinkedModelHooks`). The static `reportRun`, called once from `reportPhyloAnalysis`,
writes `<prefix>.NQC.qmat`, runs the export's first-order diagnostic (after which the accepted
state is rebuilt bitwise), prints the summary and writes `<prefix>.NQC.info`, once per linked
model. Asserted checks read the checkpoint keys and export files; printed lines are reported.
