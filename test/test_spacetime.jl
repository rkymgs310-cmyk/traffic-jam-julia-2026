include(joinpath(@__DIR__, "..", "src", "SpacetimeSVG.jl"))
using .SpacetimeSVG

@testset "Space-time diagram" begin
    # Hand-made data: 2 cars, 3 frames, ring length 100 m.
    fake = (times = [0.0, 1.0, 2.0],
            positions = [10.0 99.0 105.0; 60.0 149.0 -5.0],
            speeds = [0.0 5.0 10.0; 10.0 5.0 0.0])

    pts = spacetime_points(fake, 100.0, 1.0, 2.0)
    @test length(pts) == 4
    @test [p.x for p in pts] == [99.0, 49.0, 5.0, 95.0]   # ring wrap-around
    @test [p.car for p in pts] == [1, 2, 1, 2]
    @test [p.v for p in pts] == [5.0, 5.0, 10.0, 0.0]
    @test_throws ArgumentError spacetime_points(fake, 100.0, 1.0, 3.0)
    @test_throws ArgumentError spacetime_points(fake, 100.0, 1.2, 1.8)
    @test_throws ArgumentError spacetime_points(fake, 100.0, 2.0, 1.0)

    @test speed_color(0.0, 10.0) == "#0d366b"     # slow = dark end
    @test speed_color(10.0, 10.0) == "#9ec5f4"    # fast = light end
    @test speed_color(-1.0, 10.0) == speed_color(0.0, 10.0)
    @test speed_color(11.0, 10.0) == speed_color(10.0, 10.0)
    @test_throws ArgumentError speed_color(NaN, 10.0)

    mktempdir() do dir
        file = joinpath(dir, "plot.svg")
        write_spacetime_svg(file, fake; road_length=100.0, vmax=10.0,
                            t0=0.0, t1=2.0, title="a < b & c")
        svg = read(file, String)
        cars = split(split(svg, "<g class=\"cars\">")[2], "</g>")[1]
        mark = split(split(svg, "<g class=\"highlight\"")[2], "</g>")[1]
        @test count("<circle", cars) == 6          # every car at every frame
        @test count("<circle", mark) == 3          # highlighted car only
        @test occursin("a &lt; b &amp; c", svg)
        @test endswith(strip(svg), "</svg>")
    end
end
