"""
    Kerr(a)

Kerr black hole of unit mass and spin `a` (`|a| < 1`), with its outer and
inner horizon radii `r_plus`, `r_minus`. Boyer–Lindquist coordinates, G = c = M = 1.
"""
struct Kerr{T<:AbstractFloat}
    a::T
    r_plus::T
    r_minus::T
end

function Kerr(a::Real)
    isfinite(a) && abs(a) < 1 || throw(ArgumentError("Kerr spin must satisfy |a| < 1."))
    a = float(a)
    return Kerr(a, 1 + sqrt(1 - a^2), 1 - sqrt(1 - a^2))
end

Base.show(io::IO, bh::Kerr) = print(io, "Kerr(a = ", bh.a, ")")

"""Δ = r² − 2r + a²."""
delta(bh::Kerr, r) = r^2 - 2r + bh.a^2

"""K = (r² + a²)ω − a m."""
K(bh::Kerr, r, ω, m) = (r^2 + bh.a^2) * ω - bh.a * m

"""Tortoise coordinate r*(r), with dr*/dr = (r² + a²)/Δ."""
function tortoise(bh::Kerr, r)
    (; r_plus, r_minus) = bh
    return r + 2r_plus / (r_plus - r_minus) * log((r - r_plus) / 2) -
               2r_minus / (r_plus - r_minus) * log((r - r_minus) / 2)
end

"""Azimuthal tortoise coordinate r̃(r) = a/(r₊ − r₋) log((r − r₊)/(r − r₋)), with dr̃/dr = a/Δ."""
azimuthal_tortoise(bh::Kerr, r) = bh.a / (bh.r_plus - bh.r_minus) * log((r - bh.r_plus) / (r - bh.r_minus))
