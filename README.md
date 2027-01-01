# StochasticIntegrators

[![Stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://JuliaGNI.github.io/StochasticIntegrators.jl/stable)
[![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://JuliaGNI.github.io/StochasticIntegrators.jl/latest)
[![Build Status](https://github.com/JuliaGNI/StochasticIntegrators.jl/workflows/CI/badge.svg)](https://github.com/JuliaGNI/StochasticIntegrators.jl/actions)
[![Coverage](https://codecov.io/gh/JuliaGNI/StochasticIntegrators.jl/branch/main/graph/badge.svg)](https://codecov.io/gh/JuliaGNI/StochasticIntegrators.jl)

StochasticIntegrators.jl is a library of geometric integrators for stochastic differential equations.

Most of these methods are structure preserving: applied to a stochastic Hamiltonian system they
are symplectic, and for forced or dissipative systems they are Lagrange-d'Alembert variational
integrators. That is what keeps a long integration from accumulating spurious energy drift. The
theory is developed in

> M. Kraus and T. M. Tyranowski,
> *Variational integrators for stochastic dissipative Hamiltonian systems*,
> IMA Journal of Numerical Analysis, 2021.
> [arXiv:1904.06205](https://arxiv.org/abs/1904.06205)


## Installation

*StochasticIntegrators.jl* and all of its dependencies can be installed via the Julia REPL by typing 
```
]add StochasticIntegrators
```

## Usage

```julia
using StochasticIntegrators
using GeometricProblems.KuboOscillator

sol = integrate(sdeproblem(), BurrageCL())          # explicit, strong
sol = integrate(psdeproblem(), StochasticStoermerVerlet())   # symplectic
sol = integrate(spsdeproblem(), ModifiedStochasticStoermerVerlet())  # forced systems
sol = integrate(sdeproblem(), SRKw2())              # weak, for expectations
```

A problem carries its own driving noise: `WienerProcess(m)` draws increments as it goes, while
`GridProcess(ΔW, ΔZ)` prescribes them, which is how a run is made reproducible or two methods
compared on one sample path. Whether a scheme needs strong or weak increments follows from the
method and is not a user option.

See the [documentation](https://JuliaGNI.github.io/StochasticIntegrators.jl/latest) for the
theory, the available methods and the implementation.

### Long-time energy preservation on a shared sample path

Driven by the same `GridProcess` Brownian realization on the stochastic Kubo oscillator
($H(q, p) = \tfrac{1}{2}(q^2 + p^2)$), explicit `BurrageE1()` spirals inward with secular energy
drift, symplectic `StochasticStoermerVerlet()` stays bounded near the invariant circle with no
drift, and `StochasticGLRK(1)` preserves the quadratic Hamiltonian to machine precision
($\sim 10^{-15}$):

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="https://juliagni.github.io/GeometricFigures.jl/animations/stochastic/stochastic_kubo_dark.webp">
  <source media="(prefers-color-scheme: light)" srcset="https://juliagni.github.io/GeometricFigures.jl/animations/stochastic/stochastic_kubo_light.webp">
  <img alt="Stochastic Kubo oscillator phase-space trajectories and relative energy errors on a shared GridProcess sample path: StochasticGLRK(1) stays on the invariant circle to machine precision (~1e-15) and StochasticStoermerVerlet stays bounded, while explicit BurrageE1 spirals inward." src="https://juliagni.github.io/GeometricFigures.jl/animations/stochastic/stochastic_kubo_light.webp" width="100%">
</picture>

Reproduce this animation from the repository root (requiring `img2webp` on `PATH`, or pass
`--keyframes-only` for static PNGs):

```sh
julia --startup-file=no --project=scripts -e 'using Pkg; Pkg.instantiate()'
julia --startup-file=no --project=scripts scripts/readme_animations.jl --results-dir results
```

## Verification

Three scripts in `scripts/` establish the claims the package makes, and are worth running before
trusting a result:

- `tableau_conditions.jl` checks every tableau against the Lagrange-d'Alembert conditions and the
  mean-square order conditions of the paper above, asserting the expected outcome for each scheme
  — including the two that deliberately fail one set.
- `convergence_order.jl` measures the mean-square convergence order on the Kubo oscillator against
  its closed-form solution.
- `step_allocations.jl` measures the per-step allocations of all six families on their default
  solver, and asserts that each `integrate_step!` allocates nothing: the two explicit families
  `SERK` and `WERK`, and the implicit families `SIRK`, `WIRK`, `SIPRK` and `SISPRK` on
  GeometricSolvers' `Newton()`.

## Contributing

Contributions are welcome. See [CONTRIBUTING.md](CONTRIBUTING.md) for git-hook setup.
