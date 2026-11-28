include(joinpath(@__DIR__, "..", "src", "Asymmetric.jl"))
using .Asymmetric

@testset "Asymmetric V: nu = 1 is the tanh function" begin
    p = OVMParams()
    r = RichardsOV(nu=1.0, scale=p.transition_width / 2)
    for h in (0.0, 3.0, 5.6, 10.0, 14.4, 30.0)
        @test richards(h, r) ≈ optimal_velocity(h, p) atol=1e-12
    end
end

@testset "Asymmetric V: shape" begin
    for nu in (0.5, 3.0, 4.0)
        r = RichardsOV(nu=nu)
        @test richards(0.0, r) == 0
        @test all(>(0), diff(richards.(0:0.5:30, Ref(r))))
        for h in (2.0, 8.0, 12.0)
            d = 1e-6
            numeric = (richards(h + d, r) - richards(h - d, r)) / 2d
            @test richards_slope(h, r) ≈ numeric atol=1e-5
        end
        hi = inflection_headway(r)
        @test richards_slope(hi, r) > richards_slope(hi - 0.1, r)
        @test richards_slope(hi, r) > richards_slope(hi + 0.1, r)
    end
    @test_throws ArgumentError RichardsOV(nu=0.0)
    @test_throws ArgumentError richards(-1.0, RichardsOV())
end

@testset "RK4 accepts another velocity function" begin
    p = OVMParams()
    st = Main.Coarsening.block_state(p, [(11, 7.0), (11, 13.0)])
    quiet = (_, _, _) -> false
    a = Main.Coarsening.rk4_run(quiet, p, st.positions, st.speeds;
                                dt=0.05, t_max=5.0, every=10)
    b = Main.Coarsening.rk4_run(quiet, p, st.positions, st.speeds;
                                dt=0.05, t_max=5.0, every=10,
                                ov=h -> optimal_velocity(h, p))
    @test a.x == b.x && a.v == b.v
    r = RichardsOV(nu=4.0)
    c = Main.Coarsening.rk4_run(quiet, p, st.positions, st.speeds;
                                dt=0.05, t_max=5.0, every=10,
                                ov=h -> richards(h, r))
    @test c.v != a.v
end
