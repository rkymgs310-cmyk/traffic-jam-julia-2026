include(joinpath(@__DIR__, "..", "src", "LWR.jl"))
using .LWR

@testset "LWR: flux and its derivatives" begin
    p = OVMParams()
    for rho in (0.05, 0.08, 0.1, 0.13, 0.18)
        d = 1e-6
        slope = (flux(rho + d, p) - flux(rho - d, p)) / 2d
        @test characteristic_speed(rho, p) ≈ slope atol=1e-5
    end
    second(rho, d=1e-4) = (flux(rho + d, p) - 2flux(rho, p) + flux(rho - d, p)) / d^2
    @test second(0.08) < 0 < second(0.13)          # inflection at 1/h_c = 0.1
    rc = critical_density(p)
    @test rc < 1 / p.critical_gap
    @test characteristic_speed(rc, p) ≈ 0 atol=1e-8
    rs = range(0.002, 0.5; length=2000)
    @test all(<=(flux(rc, p) + 1e-12), flux.(rs, Ref(p)))
    @test_throws ArgumentError critical_density(OVMParams(velocity_offset=1.0))
end

@testset "LWR: Godunov flux equals the Riemann solution at x/t = 0" begin
    p = OVMParams()
    rc = critical_density(p)
    states = (0.03, 0.06, 0.07, 0.09, 0.12, 0.18, 0.25)
    for l in states, r in states
        exact = flux(riemann_density(l, r, 0.0, p), p)
        @test godunov_flux(l, r, p, rc) ≈ exact atol=1e-9
    end
end

@testset "LWR: conservation, uniform flow, no growth" begin
    p = OVMParams()
    n = 200
    uniform = fill(22 / 230, n)
    out = simulate_lwr(p, uniform; times=[10.0])
    @test maximum(abs.(out[:, 1] .- uniform)) < 1e-12
    rho0 = [22 / 230 + 0.002 * sinpi(2i / n) for i in 1:n]
    out = simulate_lwr(p, rho0; times=[0.0, 5.0, 20.0, 60.0])
    for k in axes(out, 2)
        @test sum(out[:, k]) ≈ sum(rho0) atol=1e-10
        @test minimum(rho0) - 1e-12 <= minimum(out[:, k])
        @test maximum(out[:, k]) <= maximum(rho0) + 1e-12
    end
    tv = [total_variation(out[:, k]) for k in axes(out, 2)]
    @test all(diff(tv) .<= 1e-12)                  # disturbances never grow
    @test_throws ArgumentError simulate_lwr(p, rho0; times=[2.0, 1.0])
end

# The jam / free plateau pair of the car-following model
const RHO_J, RHO_F = 1 / 5.6, 1 / 14.4

@testset "LWR: neither jam edge can be a single shock" begin
    p = OVMParams()
    @test !single_shock_admissible(RHO_F, RHO_J, p)    # upstream edge
    @test !single_shock_admissible(RHO_J, RHO_F, p)    # downstream edge
    # same side of the inflection point: ordinary single shocks / fans
    @test single_shock_admissible(0.05, 0.08, p)
    @test !single_shock_admissible(0.08, 0.05, p)
    # composite waves: shock up to the tangent point, fan afterwards
    for (from, to, lo, hi) in ((RHO_F, RHO_J, 0.1, RHO_J), (RHO_J, RHO_F, RHO_F, 0.1))
        r = tangent_density(from, lo, hi, p)
        s = characteristic_speed(r, p)
        @test single_shock_admissible(from, r, p)
        @test riemann_density(from, to, s - 1e-3, p) ≈ from atol=1e-6
        @test riemann_density(from, to, s + 1e-3, p) ≈ r atol=2e-3
        end_speed = characteristic_speed(to, p)
        @test end_speed > s
        mid = riemann_density(from, to, (s + end_speed) / 2, p)
        @test characteristic_speed(mid, p) ≈ (s + end_speed) / 2 atol=1e-4
    end
end

@testset "LWR: Godunov converges to the exact Riemann solution" begin
    p = OVMParams(road_length=800.0, n_cars=80)
    # one edge at x = 400; the other edge (at the ring seam) does not reach
    # the compared interval within t = 10 s
    t = 10.0
    for (left, right) in ((RHO_F, RHO_J), (RHO_J, RHO_F))
        errors = map((400, 800, 1600)) do n
            dx = 800 / n
            rho0 = block_density(800.0, n, 400.0, 800.0, right, left)
            num = simulate_lwr(p, rho0; times=[t])[:, 1]
            cells = findall(i -> 250 < (i - 0.5) * dx < 550, 1:n)
            sum(i -> abs(num[i] - riemann_density(left, right,
                    ((i - 0.5) * dx - 400) / t, p)), cells) * dx
        end
        @test errors[1] > errors[2] > errors[3]
        @test errors[3] < 0.6 * errors[1]
        @test errors[3] < 0.1                      # [cars]
    end
end
