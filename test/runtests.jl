using Test, Teukolsky, ForwardDiff
using Teukolsky: coefficients, ode_rhs, starobinsky_state, boundary_series

@testset "Teukolsky" begin
    @testset "Kerr geometry" begin
        bh = Kerr(0.4)
        @test bh.r_plus * bh.r_minus ≈ 0.16
        @test delta(bh, bh.r_plus) ≈ 0 atol=1e-15
        @test ForwardDiff.derivative(r -> tortoise(bh, r), 3.0) ≈ (9 + 0.16) / delta(bh, 3.0)
        @test ForwardDiff.derivative(r -> azimuthal_tortoise(bh, r), 3.0) ≈ 0.4 / delta(bh, 3.0)
        @test_throws ArgumentError Kerr(1.0)
    end

    @testset "Boundary series solve the equation" begin
        for a in (0.0, 0.4), ω in (0.3, -0.7), branch in (In(), Up())
            eq = RadialEquation(Kerr(a), -2, 2, ω, 4.2)
            series = boundary_series(eq, branch)
            ψ, dψ, d2ψ = Teukolsky.series_jet(series, series.radius)
            p, q = coefficients(eq, branch, series.radius)
            @test abs(d2ψ + p*dψ + q*ψ) <= 1e-13 * max(abs(ψ), abs(dψ), abs(d2ψ))
        end
    end

    @testset "Starobinsky differential identity" begin
        # Arbitrary local s=+2 states: test the map independently of any radial solve.
        for a in (0.0, 0.4, -0.4), ω in (0.1, -0.2)
            bh = Kerr(a)
            positive = RadialEquation(bh, 2, 2, ω, 1.3)
            negative = RadialEquation(bh, -2, 2, ω, 5.3)
            for r in (bh.r_plus + 0.05, 4.0, 10.0, 100.0)
                u, v = 0.7 - 0.2im, -0.3 + 0.4im
                d2 = ode_rhs((u, v), (positive, Up()), r)[2]
                state(x) = starobinsky_state(positive, x, (u + v*(x - r) + d2*(x - r)^2/2, v + d2*(x - r)))
                z = state(r)
                derivative(j) = ForwardDiff.derivative(x -> real(state(x)[j]), r) +
                                im * ForwardDiff.derivative(x -> imag(state(x)[j]), r)
                @test derivative(1) ≈ z[2] rtol=2e-9 atol=1e-10
                @test derivative(2) ≈ ode_rhs(z, (negative, Up()), r)[2] rtol=2e-9 atol=1e-10
            end
        end
    end

    @testset "Up routes agree" begin
        for (a, ω, λ) in ((0.0, 0.1, 4.0), (0.4, 0.2, 3.6), (-0.4, -0.2, 3.6))
            bh = Kerr(a)
            eq = RadialEquation(bh, -2, 2, ω, λ)
            transformed = homogeneous_solution(Up(), eq, bh.r_plus + 1e-4, 8.0)
            direct = homogeneous_solution(Up(), eq, bh.r_plus + 0.1, 8.0; starobinsky=false)
            @test transformed.ode.prob.p[1].s == 2
            @test last(transformed.ode.t) == bh.r_plus + 1e-4
            for r in (bh.r_plus + 0.1, 3.0, 5.0, 8.0)
                @test collect(transformed(r))[1:2] ≈ collect(direct(r))[1:2] rtol=3e-7
            end
            # Series and ODE agree at the seeding radius; beyond it the series is used.
            R = transformed.series.radius
            @test transformed.map(R, transformed.ode(R))[1] ≈ transformed.map(R, transformed.series(R))[1] rtol=1e-12
            @test all(isfinite, transformed(1.2R))
        end
        sol = homogeneous_solution(Up(), RadialEquation(Kerr(0.0), -2, 2, 0.2, 4.0), 2.1, 8.0;
                                   solver=Teukolsky.Vern9(), reltol=1e-10, abstol=2e-11)
        @test sol.ode.alg isa Teukolsky.Vern9
        @test_throws DomainError sol(2.01)
        @test_throws DomainError homogeneous_solution(Up(), RadialEquation(Kerr(0.0), -2, 2, 0.0, 4.0), 2.1, 8.0)
        @test_throws ArgumentError homogeneous_solution(In(), RadialEquation(Kerr(0.0), -2, 2, 0.1, 4.0), 2.1, 8.0;
                                                        starobinsky=true)
    end

    @testset "Tight tolerances near the horizon (default solver)" begin
        # (ℓ, m) = (4, 3) at a = 0.9, ω = -0.0375, rin 2.5% of the plunge span above r₊: the former
        # AutoVern9(Rosenbrock23) default switched to Rosenbrock23 near rin at 1e-14 (MaxIters).
        eq = RadialEquation(Kerr(0.9), -2, 3, -0.0375, 18.2437292437143)
        rin, rout = 1.4580147230392626, 2.3430078704470825
        for branch in (Up(), In())
            sols = [homogeneous_solution(branch, eq, rin, rout; reltol=tol, abstol=tol) for tol in (1e-12, 1e-14)]
            r = branch isa Up ? rin : rout
            @test isapprox(sols[1](r)[1], sols[2](r)[1]; rtol=1e-9)
        end
    end

    @testset "High-precision Schwarzschild Wronskians" begin
        # Mathematica references (2026-09-30) for the established In/Up normalization.
        for (ω, reference) in ((0.1, -50253.6567371149546695 + 1304.4800640425402im),
                               (0.1360825803824856, -12164.642611729414 + 1833.4516061886084im),
                               (0.2, -1664.7100094221168 + 858.5519438646085im),
                               (0.3, -44.95116629085923 + 202.602967915062im),
                               (0.5, 30.069530115741246 - 41.183580124249824im))
            eq = RadialEquation(Kerr(0.0), -2, 2, ω, 4.0)
            ψin = homogeneous_solution(In(), eq, 2.1, 8.0)
            ψup = homogeneous_solution(Up(), eq, 2.1, 8.0)
            for r in (2.1, 3.0, 5.05, 8.0)
                d = r^2 - 2r; i = ψin(r); u = ψup(r)
                # Physical W after cancelling the opposite Schwarzschild phase factors.
                @test 2d^3/r^2 * (i[1]*u[2] - i[2]*u[1] + 2im*ω*r^2/d*i[1]*u[1]) ≈ reference rtol=1e-10
            end
        end
    end
end
