using ExplicitImports
using StochasticIntegrators
using Test

# Upstream interface names that are not yet declared `public`.
const NON_PUBLIC_IMPORTS = (
    :AbstractTableau,  # RungeKutta
    :IntegratorCache,  # GeometricIntegratorsBase
    :components!,      # GeometricIntegratorsBase
    :istrilstrict,     # RungeKutta
    :method,           # GeometricIntegratorsBase
    :residual!        # GeometricIntegratorsBase
)

const NON_PUBLIC_QUALIFIED = (
    :CacheType,    # GeometricIntegratorsBase
    :components!,  # GeometricIntegratorsBase
    :residual!,    # GeometricIntegratorsBase
    :solversize   # GeometricIntegratorsBase
)

# `no_implicit_imports` is disabled because the package uses `@reexport using` for ecosystem modules.
test_explicit_imports(StochasticIntegrators;
    no_implicit_imports = false,
    all_explicit_imports_are_public = (; ignore = NON_PUBLIC_IMPORTS),
    all_qualified_accesses_are_public = (; ignore = NON_PUBLIC_QUALIFIED))
