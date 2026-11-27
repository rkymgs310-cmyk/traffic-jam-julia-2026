using TrafficJamSimulation
include(joinpath(@__DIR__, "..", "src", "Stability.jl"))
using .Stability

# Stability diagram from the CSVs written by compare_stability.jl,
# verify_boundary.jl and check_metastability.jl (run those first).
results = normpath(joinpath(@__DIR__, "..", "results"))

function read_csv(name)
    lines = readlines(joinpath(results, name))
    header = split(lines[1], ",")
    return [Dict(zip(header, split(l, ","))) for l in lines[2:end]]
end
key(row) = (parse(Int, row["n_cars"]), parse(Float64, row["response_rate_1_s"]))

# outcomes of the small and large displacement for every (N, a)
outcomes = Dict{Tuple{Int,Float64},Dict{String,String}}()
for row in read_csv("stability_sweep.csv")
    get!(outcomes, key(row), Dict{String,String}())[row["perturbation_kind"]] = row["outcome"]
end
# near the boundary, the longer run with the smallest dt replaces the sweep
for row in read_csv("stability_boundary.csv")
    row["dt_s"] == "0.0025" || continue
    outcomes[key(row)][row["perturbation_kind"]] = row["outcome"]
end
# pre-formed jam: counted only if it survives for EVERY tested dt
cluster = Dict{Tuple{Int,Float64},Bool}()
for row in read_csv("metastability.csv")
    cluster[key(row)] = get(cluster, key(row), true) && row["outcome"] == "jam"
end

function category(n, a)
    o = get(outcomes, (n, a), nothing)
    stable = critical_response(OVMParams(n_cars=n)) < a
    if o !== nothing && "collision" in values(o)
        return :collision
    elseif get(cluster, (n, a), false) && stable &&
           o !== nothing && o["small"] == "decayed"     # must have been run
        return :bistable
    elseif o === nothing
        return get(cluster, (n, a), false) ? :jam : nothing
    elseif all(==("jam"), values(o)) || o["small"] == "jam"
        return :jam
    elseif all(==("decayed"), values(o))
        return :decayed
    end
    return :undecided
end

const L = OVMParams().road_length
const NMIN, NMAX, AMAX = 12, 38, 5.5
left, top, width, height = 70.0, 90.0, 760.0, 440.0
px(n) = left + (n - NMIN) / (NMAX - NMIN) * width
py(a) = top + height - a / AMAX * height
num(v) = string(round(v; digits=2))

function marker(io, kind, x, y)
    X, Y = num(x), num(y)
    if kind == :jam
        println(io, """<circle cx="$X" cy="$Y" r="6" fill="#2a78d6"/>""")
    elseif kind == :decayed
        println(io, """<circle cx="$X" cy="$Y" r="5" fill="none" stroke="#52514e" stroke-width="1.6"/>""")
    elseif kind == :bistable
        println(io, """<rect x="$(num(x-6.5))" y="$(num(y-6.5))" width="13" height="13" fill="#eb6834"/>""")
    elseif kind == :undecided
        println(io, """<path d="M$X $(num(y-7.5)) L$(num(x+7.5)) $Y L$X $(num(y+7.5)) L$(num(x-7.5)) $Y Z" fill="none" stroke="#0b0b0b" stroke-width="1.6"/>""")
    else
        println(io, """<path d="M$(num(x-5.5)) $(num(y-5.5)) l11 11 M$(num(x-5.5)) $(num(y+5.5)) l11 -11" stroke="#0b0b0b" stroke-width="2.4"/>""")
    end
end

file = joinpath(results, "stability_diagram.svg")
open(file, "w") do io
    println(io, """<svg xmlns="http://www.w3.org/2000/svg" width="1120" height="610" viewBox="0 0 1120 610" font-family="system-ui, 'Segoe UI', 'Yu Gothic UI', sans-serif">""")
    println(io, """<rect width="100%" height="100%" fill="#fcfcfb"/>""")
    println(io, """<text x="$left" y="28" font-size="18" font-weight="600" fill="#0b0b0b">安定・不安定の比較（OVM・数値計算、L = 230 m）</text>""")
    println(io, """<text x="$left" y="50" font-size="13" fill="#52514e">点：陽的Euler法の有限時間の結果（一括計算は dt = 0.01 s・1000 s、境界の一部は dt = 0.0025 s・4000 s）</text>""")
    println(io, """<text x="$left" y="68" font-size="13" fill="#52514e">曲線：微分方程式の線形安定境界。曲線より下では、一様な流れの微小な乱れが成長する</text>""")
    for a in 0:5
        println(io, """<line x1="$left" y1="$(num(py(a)))" x2="$(left+width)" y2="$(num(py(a)))" stroke="#e1e0d9"/>""")
        println(io, """<text x="$(left-8)" y="$(num(py(a)+4))" font-size="12" text-anchor="end" fill="#52514e">$a</text>""")
    end
    for n in 12:4:36
        println(io, """<line x1="$(num(px(n)))" y1="$top" x2="$(num(px(n)))" y2="$(top+height)" stroke="#e1e0d9"/>""")
        println(io, """<text x="$(num(px(n)))" y="$(top+height+18)" font-size="12" text-anchor="middle" fill="#52514e">$n</text>""")
        println(io, """<text x="$(num(px(n)))" y="$(top+height+34)" font-size="11" text-anchor="middle" fill="#898781">$(round(Int, 1000n/L))</text>""")
    end
    curve = join(("$(num(px(n))),$(num(py(critical_response(OVMParams(n_cars=n)))))"
                  for n in NMIN:NMAX), " ")
    println(io, """<polyline points="$curve" fill="none" stroke="#0b0b0b" stroke-width="2"/>""")
    points = sort(unique(vcat(collect(keys(outcomes)), collect(keys(cluster)))))
    for (n, a) in points
        kind = category(n, a)
        kind === nothing || marker(io, kind, px(n), py(a))
    end
    println(io, """<rect x="$left" y="$top" width="$width" height="$height" fill="none" stroke="#c3c2b7"/>""")
    println(io, """<text x="$(left+width/2)" y="$(top+height+56)" font-size="13" text-anchor="middle" fill="#0b0b0b">車の台数 N（上段）／密度 [台/km]（下段）</text>""")
    println(io, """<text transform="translate(24 $(top+height/2)) rotate(-90)" font-size="13" text-anchor="middle" fill="#0b0b0b">応答係数 a [1/s]（大きいほど速く反応）</text>""")
    legend = ((:jam, "渋滞：1台の小さなずれから発生"), (:bistable, "双安定：小さなずれは消えるが"),
              (:decayed, "減衰：試した乱れは消える"), (:undecided, "未判定：計算終了時も変化中"),
              (:collision, "破綻：車の順序が保てない"))
    y = top + 20
    for (kind, text) in legend
        marker(io, kind, left + width + 28, y)
        println(io, """<text x="$(left+width+44)" y="$(y+4)" font-size="12" fill="#0b0b0b">$text</text>""")
        if kind == :bistable
            y += 18
            println(io, """<text x="$(left+width+44)" y="$(y+4)" font-size="12" fill="#0b0b0b">先に作った渋滞は残る（a = 3で確認）</text>""")
        end
        y += 32
    end
    println(io, "</svg>")
end
println("Saved: ", file)
