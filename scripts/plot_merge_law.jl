# Figure from merge_prediction.csv, merge_law.csv and merge_law_checks.csv
# (run predict_merge_rate.jl, test_merge_law.jl, verify_merge_law.jl first).
results = normpath(joinpath(@__DIR__, "..", "results"))
function read_csv(name)
    lines = readlines(joinpath(results, name))
    header = split(lines[1], ",")
    return [Dict(zip(header, split(l, ","))) for l in lines[2:end]]
end
num(r, k) = parse(Float64, r[k])

pred = Dict(num(r, "a_1_s") => num(r, "kappa_per_car") for r in read_csv("merge_prediction.csv"))
main = [r for r in read_csv("merge_law.csv") if r["small_segment"] == "jam" &&
        r["merge_time_s"] != "NaN"]
collapse = [r for r in read_csv("merge_law_checks.csv") if startswith(r["check"], "d_at_tau_")]
colors = Dict(3.0 => "#2a78d6", 2.5 => "#eb6834")

w, h, top, pw, ph = 1120, 580, 100.0, 420.0, 360.0
io = IOBuffer()
println(io, """<svg xmlns="http://www.w3.org/2000/svg" width="$w" height="$h" viewBox="0 0 $w $h" font-family="system-ui, 'Segoe UI', 'Yu Gothic UI', sans-serif">""")
println(io, """<rect width="100%" height="100%" fill="#fcfcfb"/>""")
text(x, y, s; size=12, anchor="start", color="#0b0b0b", extra="") = println(io,
    """<text x="$(round(x; digits=1))" y="$(round(y; digits=1))" font-size="$size" text-anchor="$anchor" fill="$color" $extra>$s</text>""")
text(70, 28, "2本の渋滞が合体するまでの時間（OVM・数値計算、RK4）"; size=18)
text(70, 50, "点：数値計算。線の傾き κ は、大きい渋滞1つだけの計算と線形化の式から、合体実験の前に求めた値"; color="#52514e")

function panel(left, xr, yr, xlabel, ylabel, title)
    px(x) = left + (x - xr[1]) / (xr[2] - xr[1]) * pw
    py(y) = top + ph - (y - yr[1]) / (yr[2] - yr[1]) * ph
    text(left, top - 14, title; size=14)
    for y in ceil(Int, yr[1]):floor(Int, yr[2])
        println(io, """<line x1="$left" y1="$(py(y))" x2="$(left+pw)" y2="$(py(y))" stroke="#e1e0d9"/>""")
        yr == (2.0, 6.0) && text(left - 8, py(y) + 4, "10^$y"; anchor="end", color="#52514e")
        yr != (2.0, 6.0) && text(left - 8, py(y) + 4, "$y"; anchor="end", color="#52514e")
    end
    for x in ceil(Int, xr[1]):floor(Int, xr[2])
        println(io, """<line x1="$(px(x))" y1="$top" x2="$(px(x))" y2="$(top+ph)" stroke="#e1e0d9"/>""")
        text(px(x), top + ph + 18, xr == (2.0, 4.0) ? "10^$x" : "$x"; anchor="middle", color="#52514e")
    end
    println(io, """<rect x="$left" y="$top" width="$pw" height="$ph" fill="none" stroke="#c3c2b7"/>""")
    text(left + pw / 2, top + ph + 40, xlabel; size=13, anchor="middle")
    text(0, 0, ylabel; size=13, anchor="middle",
         extra="transform=\"translate($(left-46) $(top+ph/2)) rotate(-90)\"")
    return px, py
end

# left: log10 T against d, with the predicted slope through the mean of the points
px, py = panel(80.0, (3.5, 8.5), (2.0, 6.0), "最短区間の長さ d [台]（40〜60 sで測定）",
               "合体時間 T [s]（対数目盛）", "事前登録した検証（N = 80）")
for a in (3.0, 2.5)
    pts = [(num(r, "measured_d_cars"), log10(num(r, "merge_time_s"))) for r in main
           if num(r, "a_1_s") == a && num(r, "measured_d_cars") >= 4]
    k = pred[a] / log(10)
    c = sum(p[2] - k * p[1] for p in pts) / length(pts)     # only the offset is fitted
    d1, d2 = minimum(first.(pts)) - 0.3, maximum(first.(pts)) + 0.3
    println(io, """<line x1="$(px(d1))" y1="$(py(c+k*d1))" x2="$(px(d2))" y2="$(py(c+k*d2))" stroke="$(colors[a])" stroke-width="2"/>""")
    for (d, lt) in pts
        println(io, """<circle cx="$(px(d))" cy="$(py(lt))" r="5.5" fill="$(colors[a])" stroke="#fcfcfb" stroke-width="1.5"/>""")
    end
end

# right: d against time-to-merge, all runs (post-hoc analysis)
qx, qy = panel(630.0, (2.0, 4.0), (3.0, 7.0), "合体まで残り時間 τ [s]（対数目盛）",
               "その時点の最短区間 d [台]", "結果を見た後の解析：どの計算も同じ曲線に重なるか")
for r in collapse
    a, n = num(r, "a_1_s"), parse(Int, r["n_cars"])
    tau = parse(Int, split(r["check"], "_")[end])
    x, y = qx(log10(tau)), qy(num(r, "value"))
    if n == 80
        println(io, """<circle cx="$x" cy="$y" r="5" fill="$(colors[a])"/>""")
    else
        println(io, """<circle cx="$x" cy="$y" r="8" fill="none" stroke="$(colors[a])" stroke-width="1.8"/>""")
    end
end
for (i, a) in enumerate((3.0, 2.5))
    y = 535 + 22 * (i - 1)
    println(io, """<circle cx="86" cy="$(y-4)" r="5" fill="$(colors[a])"/>""")
    text(98, y, "a = $a /s（予測 κ = $(round(pred[a]; digits=3)) /台）")
end
text(630, 535, "塗り：80台。輪：120台（道路も1.5倍）")
println(io, "</svg>")
file = joinpath(results, "merge_law.svg")
write(file, String(take!(io)))
println("Saved: ", file)
