# Vern9 alone: the equation is not stiff on r ≥ rin (the boundary series covers the horizon), and
# the former AutoVern9(Rosenbrock23) switched to the 2nd-order method near rin at tolerances
# ≤ 1e-14, where it ran out of iterations (PlungeKerr tol10 sweep, a = 0.9, ω = -0.0375).
const DEFAULT_SOLVER = Vern9()
const DEFAULT_TOLERANCE = 1e-12

"""
    HomogeneousSolution{B}

Homogeneous solution of branch `B` (`In` or `Up`) of the rescaled radial
equation. Calling `sol(r)` returns `(ψ, ψ′, ψ″)`: the boundary series is used
beyond its seeding radius, the ODE solution elsewhere, and ψ″ always comes from
the equation. The integrated equation may differ from the returned one
(`map` converts between them, e.g. the Teukolsky–Starobinsky identity).
"""
struct HomogeneousSolution{B<:Branch,E<:RadialEquation,S<:BoundarySeries,O,M}
    branch::B
    equation::E     # equation satisfied by the returned ψ
    series::S       # boundary series of the integrated equation
    ode::O          # ODE solution of the integrated equation
    map::M          # (r, (ψ, ψ′)) of the integrated equation → returned equation
    rmin::Float64   # solution is defined for rmin ≤ r (In: r ≤ rmax)
    rmax::Float64
end

identity_map(r, state) = state

in_series_region(sol::HomogeneousSolution{In}, r) = r <= sol.series.radius
in_series_region(sol::HomogeneousSolution{Up}, r) = r >= sol.series.radius

function (sol::HomogeneousSolution)(r::Real)
    sol.rmin <= r <= sol.rmax || throw(DomainError(r, "Radius outside the solution's interval [$(sol.rmin), $(sol.rmax)]."))
    ψ, dψ = sol.map(r, in_series_region(sol, r) ? sol.series(r) : sol.ode(r))
    return ψ, dψ, second_derivative(sol.equation, sol.branch, r, ψ, dψ)
end

"""
    homogeneous_solution(branch, eq, rin, rout; solver, reltol=1e-12, abstol=1e-12,
                         starobinsky = (branch isa Up && eq.s == -2))

Solve the radial equation `eq` for the `In` or `Up` boundary condition on
`r₊ < rin ≤ r ≤ rout`, starting from the boundary series. The `In` solution is
also available between the horizon and `rin`, the `Up` solution beyond `rout`.

For `Up` with s = −2 the default integrates s = +2 (eigenvalue λ − 4), which is
better conditioned, and maps the result through the Teukolsky–Starobinsky identity.
"""
function homogeneous_solution(branch::Branch, eq::RadialEquation, rin::Real, rout::Real;
                              solver=DEFAULT_SOLVER, reltol=DEFAULT_TOLERANCE, abstol=DEFAULT_TOLERANCE,
                              starobinsky::Bool=(branch isa Up && eq.s == -2))
    eq.bh.r_plus < rin <= rout || throw(DomainError((rin, rout), "Require r₊ < rin ≤ rout."))
    if starobinsky
        branch isa Up && eq.s == -2 || throw(ArgumentError("The Starobinsky route is only for Up with s = -2."))
        positive = RadialEquation(eq.bh, 2, eq.m, eq.ω, eq.λ - 4)
        sol = integrate_branch(branch, positive, rin, rout; solver, reltol, abstol)
        map = (r, state) -> starobinsky_state(positive, r, state)
        return HomogeneousSolution(branch, eq, sol.series, sol.ode, map, sol.rmin, sol.rmax)
    end
    return integrate_branch(branch, eq, rin, rout; solver, reltol, abstol)
end

function integrate_branch(branch::In, eq, rin, rout; solver, reltol, abstol)
    series = boundary_series(eq, branch)
    ode = solve(ODEProblem(ode_rhs, SVector(series(series.radius)), (series.radius, rout), (eq, branch)),
                solver; reltol, abstol)
    return HomogeneousSolution(branch, eq, series, ode, identity_map, float(eq.bh.r_plus), float(rout))
end

function integrate_branch(branch::Up, eq, rin, rout; solver, reltol, abstol)
    isfinite(eq.ω) && !iszero(eq.ω) ||
        throw(DomainError(eq.ω, "The outgoing boundary condition requires nonzero ω."))
    series = boundary_series(eq, branch)
    rin < series.radius || throw(DomainError(rin, "rin must lie below the series radius $(series.radius)."))
    ode = solve(ODEProblem(ode_rhs, SVector(series(series.radius)), (series.radius, rin), (eq, branch)),
                solver; reltol, abstol)
    last(ode.t) == rin || error("Up integration stopped at r = $(last(ode.t)) (retcode $(ode.retcode)).")
    return HomogeneousSolution(branch, eq, series, ode, identity_map, float(rin), Inf)
end
