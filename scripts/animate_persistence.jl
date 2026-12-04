# Reuses the verified comparison, then samples actual OVM trajectories at 0.2 s.
# julia --pkgimages=no --project=. scripts/animate_persistence.jl
include(joinpath(@__DIR__, "visualize_persistence.jl"))
println("Sampling OVM car trajectories for the animation ..."); flush(stdout)
const ANIM_STEP = 0.2
car_frames = String[]
let x=copy(x0), v=copy(v0)
    for k in 0:round(Int,300/ANIM_STEP)
        if k > 0
            r = rk4_run((t,h,v)->false,P,x,v;dt=0.05,t_max=ANIM_STEP,every=4)
            x,v = r.x,r.v
        end
        # Preserve car identity and unwrapped position: never interpolate a sorted list.
        push!(car_frames,"["*jsvec(x)*","*jsvec(v)*"]")
    end
    @test maximum(abs.(v .- begin
        r=rk4_run((t,h,v)->false,P,x0,v0;dt=0.05,t_max=300.0,every=20)
        r.v
    end)) < 1e-6
end
# Four neighbouring finite-volume cells are averaged for each visible sector.
# This preserves the total vehicle count at every stored frame.
band = [sum(rho[i:i+3,k])/4 for i in 1:4:CELLS, k in eachindex(TIMES)]
@test maximum(abs.(vec(sum(band;dims=1)) .* (L/size(band,1)) .- N)) < 1e-8
band_frames = [jsvec(band[:,k]) for k in eachindex(TIMES)]
data = "{\"length\":800,\"duration\":300,\"carStep\":0.2,\"bandStep\":2," *
       "\"cars\":["*join(car_frames,",")*"],\"density\":["*join(band_frames,",")*"]}"
template = read(joinpath(@__DIR__,"..","src","persistence_animation.html"),String)
page = replace(template,"__SIMULATION_DATA__"=>data,"__CONDITIONS__"=>conditions_html)
write(joinpath(OUT,"persistence_animation.html"),page)
println("Saved ",joinpath(OUT,"persistence_animation.html"))
