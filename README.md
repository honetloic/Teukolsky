# Teukolsky.jl

Homogeneous solutions of the radial Teukolsky equation in Kerr spacetime
(Julia 1.11+, MIT).

```julia
using Teukolsky
bh = Kerr(0.4)                                  # unit mass, spin a; bh.r_plus, bh.r_minus
eq = RadialEquation(bh, -2, 2, 0.3, λ)          # s, m, ω, spheroidal eigenvalue λ
ψin = homogeneous_solution(In(), eq, rin, rout) # ingoing at the horizon
ψup = homogeneous_solution(Up(), eq, rin, rout) # outgoing at infinity
ψ, dψ, d2ψ = ψup(5.0)
```

Solutions are for the rescaled function ψ of each branch and satisfy
`ψ″ + p ψ′ + q ψ = 0`. Each solution is seeded by an asymptotic series
(around the horizon for `In`, in 1/r for `Up`) and integrated with
OrdinaryDiffEq (`solver`, `reltol`, `abstol` keywords; defaults
`AutoVern9(Rosenbrock23())`, 1e-12). The series is used beyond its seeding
radius. For `Up` with s = −2 the default integrates s = +2 and applies the
Teukolsky–Starobinsky identity (`starobinsky=false` integrates directly).
The `Up` condition requires ω ≠ 0.

Kerr helpers: `delta(bh, r)`, `K(bh, r, ω, m)`, `tortoise(bh, r)`,
`azimuthal_tortoise(bh, r)`.

| File | Contents |
|---|---|
| `src/kerr.jl` | `Kerr` and metric functions |
| `src/equation.jl` | `In`/`Up` branches, `RadialEquation`, ODE coefficients |
| `src/series.jl` | Horizon and infinity boundary series |
| `src/starobinsky.jl` | s = +2 → s = −2 map for `Up` |
| `src/solve.jl` | `HomogeneousSolution`, `homogeneous_solution` |

Tests (`Pkg.test()`) include high-precision Mathematica Wronskians and the
Starobinsky differential identity. See THIRD_PARTY_NOTICES.md for attribution.
