# Run the tests and every result script in dependency order, then stop at the
# first failure. Best run in a fresh clone, so that old files in results/
# cannot make a failed step look successful.
#
#   julia --project=. scripts/reproduce_all.jl              (several minutes)
#   julia --project=. scripts/reproduce_all.jl --with-merge (much longer)
#
# If Smart App Control blocks a compiled DLL, add --pkgimages=no; the same
# option is passed on to every step.

const ROOT = normpath(joinpath(@__DIR__, ".."))
const BASIC = ["run_ovm", "compare_response", "plot_spacetime", "measure_wave_speed",
    "compare_stability", "verify_boundary", "check_metastability", "plot_stability",
    "animate_ring", "compare_experiment", "compare_lwr", "predict_asymmetric"]
const MERGE = ["predict_merge_rate", "test_merge_law", "verify_merge_law",
    "plot_merge_law"]

unknown = setdiff(ARGS, ["--with-merge"])
isempty(unknown) || error("unknown argument: $(join(unknown, " "))")
steps = "--with-merge" in ARGS ? vcat(BASIC, MERGE) : BASIC

julia = `$(Base.julia_cmd()) --project=$ROOT`
log_dir = joinpath(ROOT, "results", "logs")
mkpath(log_dir)

function run_step(name, cmd)
    log = joinpath(log_dir, "$name.log")
    start = time()
    ok = success(pipeline(cmd; stdout=log, stderr=log))
    println(rpad(name, 24), ok ? "OK    " : "FAILED", "  ",
            round(Int, time() - start), " s")
    flush(stdout)
    ok || (println(read(log, String)); exit(1))
end

println("Julia ", VERSION, " / ", Sys.KERNEL)
run_step("tests", `$julia -e "using Pkg; Pkg.instantiate(); Pkg.test()"`)
for name in steps
    run_step(name, `$julia $(joinpath(ROOT, "scripts", name * ".jl"))`)
end
println("All $(length(steps) + 1) steps succeeded.")
