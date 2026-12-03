# Known issues

### K1 · `ntime(problem)` and `ntime(solution)` disagree by one for some time steps.

- location: `docs/src/noise.md`
- evidence: For the Kubo
  defaults — `timespan = (0.0, 0.1)`, `timestep = 0.01` — `GeometricEquations.ntimesteps` computes
  `div(0.1, 0.01, RoundUp) = 11` while the run takes ten steps and ends correctly at `t = 0.1`,
  so `ntime(problem) == 11` and `ntime(solution) == 10`. `0.1 / 0.01` is exactly `10.0` in
  floating point; `div(…, RoundUp)` uses the exact values, and `0.1` is a shade above one tenth.

  This is upstream and predates the noise work, but `GridProcess` is what exposes it: a process is
  validated against `ntimesteps`, so it must carry eleven increments for a ten-step run. The tests
  and `docs/src/noise.md` derive the length the same way rather than assuming `(t₁ - t₀) / Δt`.
- kind: upstream
- found: 2026-09-02; one issue with GeometricEquations `K2`

### K2 · `SDEEnsemble`, `PSDEEnsemble` and `SPSDEEnsemble` have no convenience constructors upstream, so an ensemble of stochastic problems has to be assembled by hand from the equation.

- location: —
- evidence: —
- kind: upstream
- found: 2026-09-02

### K3 · Aqua's `undefined_exports` fails on two names that this package does not own.

- location: `test/aqua_tests.jl`
- evidence:
  `GeometricEquations` exports `AbstractEquationDELE` and `GeometricIntegratorsBase` exports
  `initialguess!`, neither of which its own module defines; re-exporting those modules inherits
  both. The fix belongs upstream, so `test/aqua_tests.jl` passes `undefined_exports = false` and
  every other Aqua check runs.
- kind: upstream
- found: 2026-09-02

### K4 · `ExplicitImports` reports 8 explicit imports and 4 qualified accesses of names that are not `public` upstream

- location: —
- evidence: — `method`, `solver`, `solverstate`, `components!`, `residual!`, `solversize`,
  `IntegratorCache`, `CacheType`, `AbstractTableau`, `istrilstrict`. These are the ordinary
  interface of the ecosystem and are used as intended; the dependencies simply do not declare
  `public` for them yet. `check_no_stale_explicit_imports` does pass, which is the part that keeps
  Aqua's `stale_deps` honest.
- kind: upstream
- found: 2026-09-02

## Found when this file was split from the CHANGELOG

### K5 · The comment in `test/quality/aqua.jl` points to a CHANGELOG section that does not exist.

- location: `test/quality/aqua.jl:8`
- evidence: the comment reads "See `CHANGELOG.md`, *Open Issues*."; the issue it means is K3 of this file.
- kind: docs
- found: 2026-09-26

### K6 · K3 names `test/aqua_tests.jl`, which does not exist.

- location: `test/quality/aqua.jl:9`
- evidence: commit 0235d3e moved the Aqua test to `test/quality/aqua.jl`; line 9 passes `undefined_exports = false`.
- kind: docs
- found: 2026-09-26

### K7 · K4 describes an ExplicitImports check that the test suite does not run.

- location: `test/`
- evidence: `grep -rn -i explicitimports test Project.toml` prints nothing, so the claim that `check_no_stale_explicit_imports` passes is not checked.
- kind: not verified
- found: 2026-09-26

## Found when the implicit families moved to GeometricSolvers

### K8 · With the GeometricSolvers default, the step solve of the implicit families infers the abstract `GeometricSolvers.SolverStatus`, so `check_solver_status` dispatches at run time and each step allocates more.

- location: `src/integrators/sirk.jl:285`
- evidence: the step solves are `src/integrators/sirk.jl:285`, `siprk.jl:363`, `sisprk.jl:302`
  and `wirk.jl:282`. The GeometricSolvers extension of GeometricIntegratorsBase 0.7.4 holds its
  solver in a `held::Base.RefValue{Any}` (`ext/GeometricIntegratorsBaseGeometricSolversExt.jl:32`),
  so `st = last(GS.solve!(held, x, params))` (line 81) is not inferred.
  `Base.return_types(solve_with_status!, …)` on the integrator of `StochasticGLRK(1)` and of
  `SRKw1()` gives `Any[GeometricSolvers.SolverStatus]`; with `solver = SimpleSolvers.Newton()` it
  is concrete. One run on the Kubo `sdeproblem`, the difference of 1000 steps: `SIRK` allocates
  3235 B per step on the default against 1875 B with `SimpleSolvers.Newton()`, `WIRK` 3667 B
  against 1875 B. The trajectories are the same. The fix is upstream: a `::GS.SolverStatus{R}`
  assertion on the solve result in the extension. No inference or allocation test of this package
  needs the concrete type, so the call asserts none.
- kind: upstream
- found: 2026-12-03; the dispatcher's decision for the GeometricSolvers default

### K9 · `docs/Project.toml` admits GeometricIntegrators 0.18, which cannot resolve with the GeometricIntegratorsBase floor.

- location: `docs/Project.toml:13`
- evidence: line 13 reads `GeometricIntegrators = "0.18, 0.19"`. GeometricIntegrators 0.18
  requires GeometricIntegratorsBase 0.6, and `Project.toml` admits GeometricIntegratorsBase 0.7.4
  and later only. `test/Project.toml` holds `"0.19"` for the same reason.
- kind: defect
- found: 2026-12-03
