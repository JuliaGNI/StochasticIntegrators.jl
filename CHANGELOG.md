# Release Notes

All notable changes to StochasticIntegrators.jl.

This package is pre-1.0, so *every* minor release is potentially breaking in the sense of
[SemVer](https://semver.org) for `0.x` versions. The sections below name what actually
changed, so that a compat-only bump can be told apart from a rename or a change in results.

This file was started on 2026-08-31. 2 versions were released before it, the most recent
`v0.2.0`, and neither is written up here: the record of that history is `git log` and the
tags. It is named as a gap rather than reconstructed, because a changelog assembled after the
fact loses exactly the reasoning that makes it worth keeping. `0.3.0` is the first release
written up here.

## [Unreleased]

### Compatibility

- **GeometricIntegratorsBase 0.8 is required** (`"0.6.9, 0.7"` → `"0.8"`): GeometricIntegratorsBase
  0.6 and 0.7 are no longer admitted. The floors of GeometricEquations, GeometricSolutions and
  GeometricSolvers are those of GeometricIntegratorsBase 0.8.0: GeometricEquations `"0.21.5"` →
  `"0.21.9"`, GeometricSolutions `"0.6.6, 0.7"` → `"0.7.4"`, and GeometricSolvers, a new
  dependency, `"0.1.5"`.
- GeometricBase rises to 0.15.5 (`"0.15.0"` → `"0.15.5"`). The new interface test calls
  `GeometricBase.interface_violations`, which first appears in GeometricBase 0.15.4; 0.15.5 is the
  version the test ran against.
- **SimpleSolvers is no longer a dependency.**
- RungeKutta rises to 0.7.1 (`"0.6.4"` → `"0.7.1"`, also in `scripts/Project.toml`). The package's
  own code needs nothing of 0.7.1; the test and docs environments need GeometricIntegrators 0.21 or
  0.22, which require RungeKutta 0.7.1, so no older RungeKutta can be tested. A caller who needs
  RungeKutta 0.6 can no longer install this version.
- The tests and the docs run against GeometricIntegrators 0.21 and 0.22: `test/Project.toml`
  `"0.18.6, 0.19"` → `"0.21, 0.22"` and `docs/Project.toml` `"0.18, 0.19"` → `"0.21, 0.22"`, because
  GeometricIntegrators 0.21 is the first release on GeometricIntegratorsBase 0.8. The floor of
  GeometricProblems rises to 0.10.1 (`"0.10"` → `"0.10.1"`) in `test/Project.toml`,
  `docs/Project.toml` and `scripts/Project.toml`, the first release that admits GeometricSolutions
  0.7. `InteractiveUtils` is a test dependency. This closes K9 of
  `KNOWN_ISSUES.md`, a `docs/Project.toml` that admitted GeometricIntegrators 0.18.
- **Julia 1.13 is the floor** (`[compat] julia = "1.13"`, from 1.12), because every registered
  version of GeometricSolvers, and GeometricIntegratorsBase from 0.7.3, admit Julia 1.13 and
  later only. A caller on Julia 1.12 can no longer install this version.
- **GeometricSolutions 0.8 is allowed** (`"0.7.4"` → `"0.7.4, 0.8"`). The one breaking change of 0.8
  is that `TimeSeries` loses the type parameter `N`, its number of steps. This package's own code
  does not name `TimeSeries` and does not change. StochasticIntegrators re-exports it, however, so
  code of a caller that writes `TimeSeries{T, N}` must read the number of steps with `ntime` when it
  resolves GeometricSolutions 0.8.

### Changed

- The implicit families `SIRK`, `SIPRK`, `SISPRK` and `WIRK` solve their stage equations with
  GeometricSolvers' `Newton` and an LU factorisation by default, in place of SimpleSolvers'
  `Newton()`. GeometricSolvers' `Newton()` takes the full Newton step, where SimpleSolvers'
  searches the line, and stops after at most 100 iterations, where SimpleSolvers' stops after
  1000. On the Kubo oscillator tests of the six implicit methods that the energy tests run, the two
  defaults give the same trajectory. A caller who needs more iterations passes `max_iterations`.
  A `solver = SimpleSolvers.Newton()` is refused by GeometricIntegratorsBase with an
  `ArgumentError`. `test/methods.jl` checks the default of one instance of each implicit family.
- **The step of an implicit family returns the status of its solve.** The `integrate_step!` of
  `SIRK`, `SIPRK`, `SISPRK` and `WIRK` calls GeometricIntegratorsBase's `solve_step!` and returns
  its `GeometricSolvers.SolverStatus`. A failed solve no longer throws a
  `NonlinearSolverException`: the run reads the status into `sol.retcode` and `sol.stats`, warns
  under the default `on_failure = :warn` and goes on, and throws an `ErrorException` under
  `on_failure = :error`. A `NaN` start ends the run with `ReturnCode.Unstable`. A caller who
  passes `record` gets the status of each step. `test/integrators/step_status.jl`, in the group
  `core`, checks a converging run, a `Float32` run, the refusal of a `Float64` record for a
  `Float32` run, a run capped at `max_iterations = 1, f_abstol = 0.0` under both values of
  `on_failure`, and a `NaN` start, for one instance of each implicit family.
- `test/quality/interface.jl`, in the group `core`, checks that one instance of each method type
  of this package (`SERK`, `SIRK`, `SIPRK`, `SISPRK`, `WERK`, `WIRK`) keeps the `AbstractMethod`
  contract: `GeometricBase.interface_violations` returns no entry. A second check walks the
  subtypes of `GeometricBase.AbstractMethod` and fails for a concrete method type of this package
  that has no instance in the test. GeometricBase joins the `[deps]` of `test/Project.toml`, so
  the test imports it directly.
- `test/quality/explicit_imports.jl`, in the group `core`, runs `ExplicitImports.test_explicit_imports`
  on `StochasticIntegrators`, with `ExplicitImports` (`"1.15"`) in `test/Project.toml` and
  `problem` imported from its owner `GeometricEquations` instead of `GeometricIntegratorsBase`.
  This closes K7 of `KNOWN_ISSUES.md`.

### Performance

- On its default solver, one `integrate_step!` of each of the six families allocates 0 B: `SERK`
  and `WERK`, and `SIRK`, `WIRK`, `SIPRK` and `SISPRK` on GeometricSolvers' `Newton()`
  (GeometricIntegratorsBase 0.8.0, GeometricSolvers 0.1.8, Julia 1.13.5, `--check-bounds=auto`).
  This closes K8 of `KNOWN_ISSUES.md`, the per-step allocation of the implicit families on
  GeometricIntegratorsBase 0.7.4. `scripts/step_allocations.jl` measures each family on its
  default solver and asserts the zero for all six, and asserts that a control step that copies
  its state allocates more than 0 B through the same measurement.

## [0.3.3] — 2026-11-15

### Compatibility

- `[compat]` admits GeometricSolutions 0.7: `"0.6.6"` → `"0.6.6, 0.7"`. The breaking change of
  0.7, a fifth type parameter of `EnsembleSolution`, does not reach this package's code: the
  package never names `EnsembleSolution`, and the tests name it only as a bare argument type.
  The package re-exports GeometricSolutions, however, so the new parameter reaches its users
  when they resolve 0.7: a four-parameter spelling `EnsembleSolution{A, B, C, D}` becomes a
  `UnionAll`, so `typeof(sol) == EnsembleSolution{A, B, C, D}` is `false` there, while
  `sol isa EnsembleSolution{A, B, C, D}` still holds.
- The tests run against GeometricProblems 0.10: `test/Project.toml` `"0.9.1"` → `"0.10"`. The
  tests use only `KuboOscillator`, and no test changes.
- The tests, the docs and the scripts accept the releases that admit GeometricSolutions 0.7
  (GeometricIntegrators 0.19.1, GeometricIntegratorsBase 0.7.1, GeometricProblems 0.10.1):
  `test/Project.toml` GeometricIntegrators `"0.18.6"` → `"0.18.6, 0.19"`; `docs/Project.toml`
  GeometricIntegrators `"0.18"` → `"0.18, 0.19"` and GeometricProblems `"0.9"` → `"0.10"`;
  `scripts/Project.toml` GeometricIntegratorsBase `"0.6.9"` → `"0.6.9, 0.7"` and
  GeometricProblems `"0.9"` → `"0.10"`. The symplectic Euler methods of this package are its own
  stochastic tableaus, so the exchanged letters of GeometricIntegrators 0.19 do not reach them,
  and nothing here uses `LinearWave`, the one breaking change of GeometricProblems 0.10.
- The test floors in `test/Project.toml` rise, because the CI downgrade job now resolves
  `Project.toml` and `test/Project.toml` together at their lower bounds:
  - GeometricIntegrators 0.18.6 (from 0.18.0): the lowest version that resolves with the
    package's own floors.
  - Aqua 0.8.14 (from 0.8.0): on Julia 1.12 the piracy check of Aqua 0.8.13 and earlier fails
    with `FieldError: type Core.TypeName has no field mt`. Aqua 0.8.14 reads `Core.methodtable`.

## [0.3.2] — 2026-10-24

### Compatibility

- **Julia 1.12 is the floor** (`[compat] julia = "1.12"`, from 1.11). A patch release, because no
  API changes: a caller on Julia 1.11 can no longer install this version.
  Nothing in the package's code or tests changes: no workaround for the older Julia existed to
  delete.

### Changed

- CI uploads coverage from the `Julia 1 - ubuntu-latest` job instead of `Julia min`, and a test
  job saves the Julia cache only when it succeeds.
- `Pkg.test()` no longer runs the doctests. `test/quality/doctests.jl` is now the group
  `doctests`, which an empty `ARGS` does not run; `Pkg.test(test_args = ["doctests"])` runs it.
  In CI the Doctests job stays their runner, so the test matrix no longer runs them a second
  time.

## [0.3.1] — 2026-10-03

### Compatibility

- The floors rise to Julia 1.11, GeometricBase 0.15.0, GeometricEquations 0.21.5,
  GeometricIntegratorsBase 0.6.9, GeometricSolutions 0.6.6, RungeKutta 0.6.4 and SimpleSolvers
  0.14.1, because GeometricBase 0.15 declares its stubs public and requires Julia 1.11.
- The test dependencies are in `test/Project.toml`. `Project.toml` has no `[extras]` or
  `[targets]`, and no compat entry for a dependency that only the tests use.
- The suite uses the groups `core` and `slow`. `Pkg.test()` runs both;
  `Pkg.test(test_args = ["core"])` runs one. The test files mirror `src/`.
- The doctests run in `Pkg.test()`, in the `slow` group (`test/quality/doctests.jl`).
- `test/Project.toml` no longer carries `[compat]` entries for `LinearAlgebra`, `Random` and
  `RungeKutta`, which are dependencies of `Project.toml`. The test environment contains the
  package, so the root's bounds apply there; a copy in `test/` could only repeat or narrow them.

## [0.3.0] — 2026-09-03

Rewritten against the current JuliaGNI ecosystem. The package had not loaded for some time: it
imported the submodule `GeometricIntegrators.Solutions`, which no longer exists, along with names
from `GeometricIntegrators.Integrators` that are gone from it — `Integrator`, `Parameters`,
`IntegratorCache`, `integrate!` — and its solution layer had been superseded by
`GeometricSolutions`. It now targets `GeometricIntegratorsBase 0.6`, `GeometricEquations 0.21`,
`GeometricSolutions 0.6`, `GeometricBase 0.14`, `RungeKutta 0.6` and `SimpleSolvers 0.13`, and
depends on `GeometricIntegratorsBase` rather than the whole of `GeometricIntegrators`.

The numerics are carried over unchanged. All six schemes reproduce the energy-error tolerances the
previous test suite asserted, and a stochastic method driven by zero noise reproduces the
deterministic method it is built from to round-off — the two differ in the last bit, because the
stochastic update accumulates a diffusion term that happens to be zero and so sums in a different
order.

### Breaking Changes

- **`Integrator(equation, tableau, Δt)` is replaced by `integrate(problem, method)`.** The time
  step is part of the problem now, and the integrator is built from a problem and a method rather
  than from an equation and a tableau.

  ```julia
  # before
  int = Integrator(sde, TableauBurrageE1(), Δt)
  sol = Solution(sde, Δt, nt, conv = :strong)
  integrate!(int, sol)

  # now
  sol = integrate(sdeproblem(), BurrageE1())
  ```

- **Methods are named objects, and the `Tableau*` types are the layer below them.** `BurrageE1()`
  is a `SERK`, `StochasticGLRK(1)` a `SIRK`, and so on, matching `Gauss(2)` against
  `TableauGauss(2)` in the rest of the ecosystem. The tableau constructors keep their names and
  are still exported, so `SERK(TableauBurrageE1())` is the long form of `BurrageE1()`.

- **The bespoke solution layer is gone**: `SolutionSDE`, `SolutionPSDE`, `AtomicSolutionSDE`,
  `AtomicSolutionPSDE`, their constructors, and the HDF5 reading and writing. `integrate` returns
  a `GeometricSolution` from `GeometricSolutions`, which already covers these problems, and
  compensated summation now comes from `GeometricBase`'s `StateWithError`. The `HDF5` dependency
  is dropped with it; nothing upstream uses HDF5 any more, and the round-trip tests for it had
  been commented out as `# TODO Reactivate!` for some time.

- **`conv = :strong` / `:weak` is no longer a user option.** Which increments a scheme needs is a
  property of the scheme — SERK, SIRK, SIPRK and SISPRK need strong ones, WERK and WIRK weak ones
  — and mismatching them produces plausible numbers of the wrong accuracy, silently. It is derived
  from the method through `convergence(method)`, and there is no way to ask for the wrong one.

- **The noise process comes from the problem.** `WienerProcess(m)` and `GridProcess(ΔW, ΔZ)` live
  in `GeometricEquations` and sit in the equation's `noise` field; `noisedims(problem)` is what
  sizes the increment vectors. The old array-based `WienerProcess`, which held every increment of
  a whole run and was constructed alongside the solution, is gone.

- `K`, the Milstein-Tretyakov truncation parameter, moves from an integrator keyword to a method
  keyword: `StochasticGLRK(1; K = 1)`.

### Compatibility

- Floors are the versions that first carry what this package needs, not the current releases:
  `GeometricBase 0.14.10` (`noise`, `noisedims`), `GeometricEquations 0.21.3` (the concrete noise
  processes) and `GeometricIntegratorsBase 0.6.5` (`default_extrapolation(method)`). CI's `min`
  matrix entry resolves exactly these, so a floor left at the major version would have tested a
  combination that cannot work. `GeometricProblems 0.9` is bounded for the same reason — the test
  suite needs the Kubo oscillator on a real noise process.

### New Features

- Each method carries its own random number generator, settable at construction —
  `BurrageE1(; rng = Xoshiro(42))` — so a run can be made reproducible without touching global
  state.

- `GridProcess` support throughout, which makes three things possible that were awkward or
  impossible before: driving two different methods along one and the same sample path, measuring
  strong convergence order against a pathwise-exact reference, and reducing a stochastic problem
  to its deterministic drift by prescribing zero increments.

- `scripts/tableau_conditions.jl` checks every tableau against both the Lagrange-d'Alembert
  conditions and the mean-square order conditions of Kraus & Tyranowski, *Variational integrators
  for stochastic dissipative Hamiltonian systems*. It asserts the expected outcome for each
  scheme, the two deliberate failures included: `StochasticLobattoIIIABD2` satisfies the order
  conditions but fails Lagrange-d'Alembert, and `StochasticSymplecticEuler` the reverse.

- `scripts/convergence_order.jl` measures the mean-square order on the Kubo oscillator against its
  closed-form solution along a prescribed path.

- `test/multidimensional_noise_tests.jl` covers the case of more than one driving Wiener process,
  which nothing else in the suite reaches. The branches that distinguish one noise dimension from
  another — the `qdiff3` block of `WERK` and `WIRK` — were previously never executed.

  Running a weak method on a two-dimensional problem exercises that branch, but on its own would
  not show that it *does* anything: a scheme ignoring `qdiff3` would still produce finite,
  energy-conserving output. So each method is run twice on one prescribed path, once with its own
  tableau and once with `qdiff3` zeroed. With two noise dimensions the two must disagree; with one
  they must agree exactly. Together those pin down both that the branch runs and when.

- Documentation covering the theory, the noise processes, each method family and the
  implementation. **Every usage example in it is an `@example` block**, run by the documentation
  build, so a manual that has drifted from the package fails the `Documentation` check rather than
  being published wrong. What stays a plain `julia` block is what cannot or should not run: the
  `Pkg.add` line in the introduction, and — throughout the implementation chapter — the sketches,
  declaration fragments and skeletons, which contain `...`, name types the reader is to supply, or
  restate a definition the package already makes.

- `convergence` and `truncation` carry `jldoctest` examples. The pinned `Doctests` job existed
  and had nothing to check.

- `scripts/Project.toml`, so the two verification scripts can actually be run as their usage lines
  say. `GeometricProblems` is a test-only extra of the package, so `--project=.` could not load it
  and `scripts/convergence_order.jl` failed at its first `using`.

- `scripts/step_allocations.jl`, the measurement behind the allocation table below. It asserts the
  zero rather than only printing it.

- **Aqua now runs as part of the suite.** It was not a test dependency, so type piracy,
  ambiguities and `stale_deps` were ungated here — this branch is the first baseline. Ten checks
  pass; `undefined_exports` is switched off, for the upstream reason under *Open Issues*.

### Performance

- **Each tableau type now carries one type parameter per Butcher tableau it holds.**
  `RungeKutta.Tableau` is `Tableau{T,S,R∞,L}`, so the previous `::Tableau{T}` field annotations
  were abstract: every `tab.qdrift.a[i,j]` in a stage loop inferred as `Any` and materialised the
  whole `SMatrix` on the heap. **Every method now takes its step without allocating.** Measured
  per call to `integrate_step!` on the Kubo problems:

  | method | before | after |
  |:--|--:|--:|
  | SERK | 9376 B | 0 B |
  | SIRK | 8800 B | 0 B |
  | WERK | 15504 B | 0 B |
  | WIRK | 18496 B | 0 B |
  | SIPRK | 44448 B | 0 B |
  | SISPRK | 64864 B | 0 B |

  The tableaus within one method need not share a concrete type — `R∞` is `Missing` for a tableau
  built from bare coefficients and a number for one of `RungeKutta`'s named families — so a single
  shared parameter would not have been enough. The constructors infer all of them, so nothing
  changes at a call site.

  What a full `integrate` still allocates per step is the framework's own solution handling, and
  it is now **identical for every method** — 2194.86 B for the four SDE methods and 4536.69 B for
  the two that carry a momentum, measured as `d(alloc)/d(nsteps)` between a 100- and a 1100-step
  run. Subtracting the per-step figures above reproduces those two constants exactly on the
  earlier code as well, which is what says the remaining cost is not method-dependent and not in
  this package.

  `scripts/step_allocations.jl` is the measurement, and asserts the zero.

- Dropped the redundant `mul!` in the `SIRK` and `SIPRK` initial-guess predictors, which recomputed
  `B1 * Δw` and `G1 * Δw` a few lines after `ΔQ` and `ΔP` already held them, and the four cache
  fields that held the duplicates.

### Bug Fixes

- **Compensated summation was silently dropped.** The final updates added their increment with
  `q .+= Δq`. `sol.q` is a `StateWithError`, which carries a running round-off error beside the
  state — but broadcasting falls through to the generic `AbstractArray` path, writes through
  `setindex!` and never touches the error field, so no compensation happened at all. The
  pre-rewrite `update!(sol, y, k)` did compensate, so this was a regression in the rewrite, not a
  pre-existing gap. The updates now call `GeometricBase.add!`, which is the operation that
  performs it.

- **The SISPRK residual dropped its `f2` and `G2` terms.** Four lines in the old
  `function_stages!` continued an expression onto a new line beginning with `+`; Julia read the
  first line as a complete statement and the second as a unary plus whose value was discarded, so
  the forcing contributions were silently missing from the nonlinear system while the final update
  included them — an inconsistent scheme. Nothing could see it, because the only split problem
  available had `f2 ≡ 0` and `G2 ≡ 0`.

  Fixed, and covered by a regression test: the damped Kubo oscillator in split and unsplit form
  describes the same dynamics, so integrating both along one sample path must give the same
  trajectory.

- **`solution` was unusable after `using StochasticIntegrators`.** `GeometricBase` and
  `GeometricSolutions` each export a `solution`, and they are two different generic functions
  rather than one extended by the other. Both modules are re-exported, so the name resolved to
  neither and any use of it raised `UndefVarError: solution not defined … two or more modules
  export different bindings`. It is now bound to the `GeometricSolutions` one, which acts on the
  `GeometricSolution` that `integrate` returns; the other is reachable as `GeometricBase.solution`.

- **`truncation` was documented as returning the truncation bound ``A``.** It returns the integer
  ``K`` the bound is computed from; ``A`` needs the time step as well and comes from
  `truncation_bound`, which is now in the manual next to it.

- **The manual claimed the deterministic limit was reproduced bit for bit, and printed `false`
  underneath.** The zero-noise example compared the two solutions with `==`. They agree to
  round-off — measured at 5.6e-17, one ulp — but never exactly, because the stochastic update
  accumulates a diffusion term that happens to be zero and therefore sums in a different order.
  The example now shows the difference and the claim says round-off. Nothing in CI could catch
  this: a Documenter `@example` fails only on an exception, never on a value of `false`.

- **`WERK`'s ``\hat I_{r,l}`` terms were exercised by nothing.** The multidimensional-noise tests
  prescribed ``\Delta Z = 0``, and that block is gated twice — it vanishes for ``l = r`` *and* is
  multiplied by ``\Delta Z`` — so any `qdiff2` whatsoever would have passed them. The same
  full-versus-zeroed comparison the tests already used for `qdiff3` now covers it, with the
  one-dimensional and zero-``\Delta Z`` cases asserted inert to pin down both gates.

- **The manual recommended `BurrageE1` for the cheap explicit strong case, which this release's
  own correction demotes to strong order 1.0.** At four stages it is dominated in both
  directions: `BurrageR2` reaches the same order in two, and `BurrageCL` reaches 1.5 at the same
  four. The method table on the index page now names those two, and the `README` usage example
  follows it.

- Removed `increments`, which the rewrite orphaned: nothing called it, and it was rendered into
  the manual. Added the docstrings that `issdemethod`, `ispsdemethod`, `isspsdemethod` and
  `nstages` were missing, corrected a docstring that described a previous version of the code
  rather than the current one, and corrected the implementation manual's claim about how many
  `add!` calls a step makes — the strong update applies the `b`/`b̂` pair separately by design and
  so runs twice, while the weak update takes only `b` and runs once.
