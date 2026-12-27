- **`GridProcess` documentation and test helper match `GeometricEquations.ntimesteps`.** The noise
  processes manual now recommends `GeometricEquations.ntimesteps(timespan, timestep)` (yielding `10`
  columns for `(0.0, 0.1)` with step `0.01`) instead of `div(..., RoundUp)`, and the `grid_length`
  test helper delegates to `GeometricEquations.ntimesteps`.
