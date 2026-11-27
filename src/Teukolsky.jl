"""
    Teukolsky

Homogeneous solutions of the radial Teukolsky equation in Kerr spacetime.

```julia
bh  = Kerr(0.4)
eq  = RadialEquation(bh, -2, 2, 0.3, λ)        # s, m, ω, spheroidal eigenvalue
up  = homogeneous_solution(Up(), eq, rin, rout)
ψ, dψ, d2ψ = up(5.0)
```
"""
module Teukolsky

using OrdinaryDiffEq
using StaticArrays

include("kerr.jl")
include("equation.jl")
include("series.jl")
include("starobinsky.jl")
include("solve.jl")

export Kerr, delta, K, tortoise, azimuthal_tortoise
export Branch, In, Up, RadialEquation
export HomogeneousSolution, homogeneous_solution

end # module
