include(joinpath(@__DIR__, "..", "src", "Nakayama2016.jl"))
using .Nakayama2016

@testset "Fitted OV functions (Nakayama et al. 2016)" begin
    for run in RUNS
        p = OVMParams(; ov_keywords(run)...)
        # identical to the paper's form alpha*tanh(beta*(h-h0)) + v0
        for h in (0.0, 5.6, run.h0, 10.45, 14.2, 25.0)
            @test optimal_velocity(h, p) ≈
                  run.alpha * tanh(run.beta * (h - run.h0)) + run.v0 atol=1e-12
        end
        # transcription check against the paper's own representative points
        @test optimal_velocity(run.upper_cusp.h, p) ≈ run.upper_cusp.v atol=0.15
        @test optimal_velocity(run.lower_cusp.h, p) ≈ run.lower_cusp.v atol=0.5
        lo, hi = run.lower_cusp, run.upper_cusp
        intercept = lo.v - lo.h * (hi.v - lo.v) / (hi.h - lo.h)
        @test intercept ≈ run.backward_speed atol=0.1
    end
end

@testset "Velocity offset only shifts all speeds" begin
    # Adding d to V leaves the headway dynamics unchanged, if the initial
    # speeds are also shifted by d. Positions move by d*t.
    d = 2.5
    base = OVMParams()
    shifted = OVMParams(velocity_offset=d)
    a = simulate_ovm(base; t_final=40.0)
    b = simulate_ovm(shifted; t_final=40.0)
    @test maximum(abs.(b.speeds .- a.speeds .- d)) < 1e-8
    @test maximum(abs.(b.headways .- a.headways)) < 1e-8
    @test maximum(abs.(b.positions .- a.positions .- d .* a.times')) < 1e-7
    @test critical_response(shifted) == critical_response(base)
    @test critical_response(shifted; dt=0.01) == critical_response(base; dt=0.01)
    @test_throws ArgumentError simulate_ovm(OVMParams(velocity_offset=NaN))
end
