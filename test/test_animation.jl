include(joinpath(@__DIR__, "..", "src", "RingAnimation.jl"))
using .RingAnimation

@testset "Ring animation" begin
    fake = (times = [0.0, 0.1, 0.2],
            positions = [1.0 2.0 3.0; 51.0 52.0 103.5],
            speeds = [0.0 5.0 10.0; 10.0 5.0 0.0])
    runs = [(label = "run \"A\" </script>", result = fake)]
    data = animation_data(runs; road_length=100.0, vmax=10.0)
    @test occursin("\"frames\":3", data) && occursin("\"frameStep\":0.1,", data)
    # frame by frame, one value per car; positions stay unwrapped
    @test occursin("\"x\":[[1.0,51.0],[2.0,52.0],[3.0,103.5]]", data)
    @test occursin("\"v\":[[0.0,10.0],[5.0,5.0],[10.0,0.0]]", data)
    @test !occursin("</script>", data)          # a label cannot close the script
    @test occursin("run \\\"A\\\" \\u003c/script>", data)

    bad(result) = [(label = "ok", result = fake), (label = "bad", result = result)]
    kw = (road_length=100.0, vmax=10.0)
    @test_throws ArgumentError animation_data(bad(merge(fake, (times=[0.0, 0.2, 0.4],))); kw...)
    @test_throws ArgumentError animation_data(bad(merge(fake, (speeds=fill(NaN, 2, 3),))); kw...)
    @test_throws DimensionMismatch animation_data(bad(merge(fake, (speeds=zeros(3, 3),))); kw...)
    @test_throws ArgumentError animation_data(
        [(label="x", result=merge(fake, (times=[0.0, 0.1, 0.5],)))]; kw...)

    mktempdir() do dir
        file = joinpath(dir, "a.html")
        write_ring_animation(file, runs; road_length=100.0, vmax=10.0, note="a < b")
        html = read(file, String)
        @test !occursin("__DATA__", html) && !occursin("__NOTE__", html)
        @test occursin("a &lt; b", html)
        @test count("</script>", html) == 1
        @test !occursin(r"(src|href)\s*=\s*\"https?:", html)   # works offline
    end
end
