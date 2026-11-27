# Asymptotic series providing boundary data for the homogeneous solutions:
#   In:  ψ = Σ cₙ (r − r₊)ⁿ   near the horizon,
#   Up:  ψ = Σ cₙ r⁻ⁿ          near infinity.
# The recurrences use the Taylor coefficients of p and q in the series variable.

"""
    BoundarySeries{B}

Truncated series for branch `B` and the radius `radius` at which it seeds the
numerical integration. Calling it at `r` returns `(ψ, ψ′)`.
"""
struct BoundarySeries{B<:Branch,T,C}
    branch::B
    bh::Kerr{T}
    radius::T
    coefficients::Vector{C}
end

# Σ cₙ xⁿ and its first two x-derivatives.
function power_series_jet(c, x)
    value = sum(c[n+1] * x^n for n in 0:length(c)-1)
    first = sum(c[n+1] * n * x^(n-1) for n in 1:length(c)-1; init=zero(value))
    second = sum(c[n+1] * n * (n - 1) * x^(n-2) for n in 2:length(c)-1; init=zero(value))
    return value, first, second
end

series_jet(s::BoundarySeries{In}, r) = power_series_jet(s.coefficients, r - s.bh.r_plus)

function series_jet(s::BoundarySeries{Up}, r)
    c = s.coefficients
    value = sum(c[n+1] * r^(-n) for n in 0:length(c)-1)
    first = sum(c[n+1] * (-n) * r^(-n-1) for n in 1:length(c)-1; init=zero(value))
    second = sum(c[n+1] * (-n) * (-n - 1) * r^(-n-2) for n in 1:length(c)-1; init=zero(value))
    return value, first, second
end

(s::BoundarySeries)(r) = series_jet(s, r)[1:2]

# Residual of the equation at the seeding radius, used to stop adding terms.
function residual(eq, branch, r, (ψ, dψ, d2ψ))
    p, q = coefficients(eq, branch, r)
    return abs(d2ψ + p * dψ + q * ψ)
end

const MAX_SERIES_TERMS = 100

# ---------------------------------------------------------------------------
# Horizon (In)

horizon_exponent(eq::RadialEquation) = begin
    (; bh, ω, m, s) = eq
    rp, rm = bh.r_plus, bh.r_minus
    2im * (2rp) / (rp - rm) * (ω - bh.a * m / (2rp)) + s
end

function horizon_q(eq::RadialEquation, n)
    (; bh, s, ω, m, λ) = eq
    a, rp, rm = bh.a, bh.r_plus, bh.r_minus
    n == 0 && return zero(ω)
    n == 1 && return (2im * a * m + 2 * (-1 + s) - 2im * a^2 * ω + rp * (2 + λ - 4im * rp * s * ω)) / ((rm - rp) * rp)
    binomial_sum = sum(binomial(n, k) * (-rm / rp)^(k - 1) for k in 2:n)
    return 2 * (-1 + n) * (-rp)^(-n) + (rm - rp)^(-n) * (2 + λ - 4im * rm * s * ω) +
           1 / rp * 2 * n * (rm - rp)^(-n) * ((-1 + s) + im * a * (m - a * ω)) * (1 + binomial_sum / n)
end

function horizon_p(eq::RadialEquation, n)
    (; bh, s, ω, m) = eq
    a, rp, rm = bh.a, bh.r_plus, bh.r_minus
    n == 0 && return 1 - horizon_exponent(eq)
    n == 1 && return 1 / ((rm - rp)^2 * rp) * (-2rm^2 + a^2 * (3 + 2s + 4im * rp * ω) +
        im * rp * (-2a * m + 2a^2 * ω + im * (rp + 2s + 2im * rp^2 * ω)))
    return 2 * (-rp)^(-n) - (rm - rp)^(-n) + (rm - rp)^(-n - 1) *
           (rm * (2s) + 2im * rm^2 * ω + 2im * (-a * m + im * s + a^2 * ω))
end

function next_horizon_coefficient(eq::RadialEquation, c)
    n = length(c)
    weights = [j * horizon_p(eq, n - j) + horizon_q(eq, n - j) for j in 0:n-1]
    return sum(weights .* c) / (-n * (n - horizon_exponent(eq)))
end

"""
    boundary_series(eq, In())

Horizon series seeded at `r₊ + (r₊ − r₋)/50`. Terms are added until the equation
residual reaches 10ε or stops decreasing; every 30 terms the seeding radius is
halved toward the horizon.
"""
function boundary_series(eq::RadialEquation{T}, branch::In) where {T}
    bh = eq.bh
    tol = 10eps(T)
    dr = (bh.r_plus - bh.r_minus) / 50
    c = [one(Complex{T})]
    previous = T(Inf)
    for i in 1:MAX_SERIES_TERMS
        i % 30 == 0 && (dr /= 2)
        push!(c, next_horizon_coefficient(eq, c))
        r = bh.r_plus + dr
        err = residual(eq, branch, r, power_series_jet(c, r - bh.r_plus))
        err <= tol && break
        previous <= err && previous > tol && i > 5 && break
        previous = err
    end
    return BoundarySeries(branch, bh, bh.r_plus + dr, c)
end

# ---------------------------------------------------------------------------
# Infinity (Up)

function infinity_q(eq::RadialEquation, n)
    (; bh, s, ω, m, λ) = eq
    a, rp, rm = bh.a, bh.r_plus, bh.r_minus
    n <= 1 && return zero(complex(ω))
    n == 2 && return -(4a * m * ω + 4im * s * ω + λ)
    term1 = (rm - rp)^2 * (2rm^(n - 2) * rp - 2rm * rp^(n - 2) + 2im * a * m * (-rm^(n - 2) + rp^(n - 2)) +
            2 * (-rm^(n - 2) + rp^(n - 2)) * (1 + s) + (-rm^(n - 1) + rp^(n - 1)) * λ)
    term2 = 2im * (rm - rp)^2 * (-rm^(n - 1) * rp + rm * rp^(n - 1)) * ω
    term3 = 4 * (a * m * (-rp^n * (2 + n * rm - n * rp) + rm^n * (2 - n * rm + n * rp) +
            a^2 * (rp^(n - 2) * (rm - n * rm + (n - 3) * rp) + rm^(n - 2) * (-(n - 3) * rm + (n - 1) * rp))) +
            im * (-rp^n * (2 + n * rm - n * rp) + rm^n * (2 - n * rm + n * rp) +
            a^2 * (rp^(n - 2) * ((n - 1) * rm - (n - 3) * rp) + rm^(n - 2) * ((n - 3) * rm + rp - n * rp))) * s) * ω
    return (term1 + term2 + term3) / (rm - rp)^3
end

function infinity_p(eq::RadialEquation, n)
    (; bh, s, ω, m) = eq
    a, rp, rm = bh.a, bh.r_plus, bh.r_minus
    n == 0 && return 2im * ω
    n == 1 && return -2s + 2im * 2ω
    return rm^(n - 1) + rp^(n - 1) + (2rm^(n - 1) * ((1 - rm) * s + im * (a * m + (a^2 + rm^2) * ω))) / (rm - rp) -
           (2rp^(n - 1) * ((1 - rp) * s + im * (a * m + (a^2 + rp^2) * ω))) / (rm - rp)
end

function next_infinity_coefficient(eq::RadialEquation, c)
    n = length(c)
    ω = eq.ω
    weights = [infinity_q(eq, n - k + 1) - k * infinity_p(eq, n - k) for k in 0:n-1]
    return (n - 1) / (2im * ω) * c[end] + 1 / (2im * ω * n) * sum(weights .* c)
end

"""
    boundary_series(eq, Up())

Series in 1/r seeded at `r = 10π (1/|ω| + |ω|/(1+|ω|))`; terms are added until
the equation residual reaches 10ε.
"""
function boundary_series(eq::RadialEquation{T}, branch::Up) where {T}
    ω = abs(eq.ω)
    r = 10T(π) * (1 / ω + ω / (1 + ω))
    c = [one(Complex{T})]
    for _ in 1:MAX_SERIES_TERMS
        push!(c, next_infinity_coefficient(eq, c))
        residual(eq, branch, r, series_jet(BoundarySeries(branch, eq.bh, r, c), r)) <= 10eps(T) && break
    end
    return BoundarySeries(branch, eq.bh, r, c)
end
