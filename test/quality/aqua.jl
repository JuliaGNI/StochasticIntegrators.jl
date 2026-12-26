using Aqua
using StochasticIntegrators
using Test

# `undefined_exports` is marked broken because the cause is not in this package:
# `GeometricEquations` exports `AbstractEquationDELE` and `GeometricIntegratorsBase` exports
# `initialguess!`, neither of which its own module defines, and both are inherited through
# `@reexport`. Everything else Aqua checks is gated here.
Aqua.test_all(
    StochasticIntegrators;
    undefined_exports = (broken = true,)  # issue #54
)
