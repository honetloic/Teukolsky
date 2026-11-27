# Changelog

## 0.2.0-alpha.1 (unreleased)

- New typed API: `Kerr(a)`, `RadialEquation(bh, s, m, ω, λ)`, `In()`/`Up()`
  branches and `homogeneous_solution(branch, eq, rin, rout)` returning a callable
  `HomogeneousSolution`. Replaces `psi_in`, `psi_up`, `solve_psi_*`,
  `TeukolskyHS_*` and the exported boundary-condition helpers.
- Geodesic functions and `rho`/`Sigma`/`chop_noise` removed (they live in PlungeKerr).
- Analytic d/dr [Δ/(r²+a²)]; ForwardDiff is now a test-only dependency.
- ψ″ is always evaluated from the equation (also in the series regions).
- Fixed: after halving the horizon seeding radius (≥ 30 series terms), the initial
  state mixed partial sums evaluated at two radii.

## 0.1.0-alpha.1 (prepared; tag not published by this change)

First portable alpha release, installed from GitHub at `v0.1.0-alpha.1`.
Requires Julia 1.11 or newer; CI targets Julia 1.11 on Linux, macOS and Windows.
MIT licensed. Package identity/UUID is retained.

Stable positive-spin integration and Teukolsky–Starobinsky conversion for s=-2
UP, direct-route fallback, IN/UP solver-control forwarding, corrected exterior
callbacks, and radial regression tests. The upstream MIT notice is retained in
THIRD_PARTY_NOTICES.md. Static and extreme near-horizon limits remain restricted.

Uses OrdinaryDiffEq directly; the unused stochastic/boundary-value solver umbrella
is excluded from the runtime dependency graph.
