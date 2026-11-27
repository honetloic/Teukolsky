"""
Boundary condition of a homogeneous solution: `In` is purely ingoing at the
horizon, `Up` purely outgoing at infinity.
"""
abstract type Branch end
struct In <: Branch end
struct Up <: Branch end

"""Sign H in the rescaling ψ: −1 for `In`, +1 for `Up`."""
rescaling_sign(::In) = -1
rescaling_sign(::Up) = 1

"""
    RadialEquation(bh, s, m, ω, λ)

Radial Teukolsky equation for spin weight `s`, azimuthal number `m`, real
frequency `ω` and spheroidal eigenvalue `λ`, written for the rescaled function
ψ (Sasaki–Nakamura-like variable of the respective branch):
`ψ″ + p(r) ψ′ + q(r) ψ = 0`.
"""
struct RadialEquation{T<:AbstractFloat}
    bh::Kerr{T}
    s::Int
    m::Int
    ω::T
    λ::T
end

function RadialEquation(bh::Kerr{T}, s::Integer, m::Integer, ω::Real, λ::Real) where {T}
    isfinite(ω) && isfinite(λ) || throw(ArgumentError("ω and λ must be finite."))
    return RadialEquation{T}(bh, Int(s), Int(m), T(ω), T(λ))
end

# G̃ and Ũ of the rescaled equation, with H = ±1 constant (so H′ = 0).
function G̃(eq::RadialEquation, H, r)
    (; bh, s, m, ω) = eq
    a = bh.a
    return a^2 * delta(bh, r) + (r^2 + a^2) * (r * s * (r - 1) - im * r * ((r^2 + a^2) * ω * H + m * a))
end

function Ũ(eq::RadialEquation, H, r)
    (; bh, s, m, ω, λ) = eq
    a, Δ = bh.a, delta(bh, r)
    return 2im * s * ω * r^2 * (r * Δ * (1 - H) - (r^2 - a^2) * (1 + H)) -
           2im * a * r * Δ * (m + a * ω * H) + Δ * (2a^2 - r^2 * λ - 2r * (s + 1)) -
           2m * a * ω * r^2 * (r^2 + a^2) * (1 + H) + r^2 * (r^2 + a^2)^2 * ω^2 * (1 - H^2)
end

"""Coefficients `(p, q)` of `ψ″ + p ψ′ + q ψ = 0` for the given branch."""
function coefficients(eq::RadialEquation, branch::Branch, r)
    H = rescaling_sign(branch)
    a, Δ = eq.bh.a, delta(eq.bh, r)
    ϖ2 = r^2 + a^2
    df = (2(r - 1) * ϖ2 - 2r * Δ) / ϖ2^2          # d/dr [Δ/(r²+a²)]
    p = ϖ2 / Δ * df - 2G̃(eq, H, r) / (r * Δ * ϖ2)
    q = Ũ(eq, H, r) / (r^2 * Δ^2)
    return p, q
end

"""ψ″ from the equation, given ψ and ψ′ at `r`."""
function second_derivative(eq::RadialEquation, branch::Branch, r, ψ, dψ)
    p, q = coefficients(eq, branch, r)
    return -p * dψ - q * ψ
end

# First-order ODE right-hand side for u = (ψ, ψ′).
ode_rhs(u, (eq, branch), r) = SA[u[2], second_derivative(eq, branch, r, u[1], u[2])]
