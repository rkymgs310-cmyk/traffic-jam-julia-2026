# Recompute the developed-jam comparison; never infer extinction from a falling range.
# julia --pkgimages=no --project=. scripts/visualize_persistence.jl
using TrafficJamSimulation, Printf, Test
include(joinpath(@__DIR__, "..", "src", "Coarsening.jl"))
include(joinpath(@__DIR__, "..", "src", "LWR.jl"))
include(joinpath(@__DIR__, "..", "src", "Stability.jl"))
using .Coarsening, .LWR, .Stability

spread(x) = maximum(x) - minimum(x)
@testset "Persistence diagnostics: uniform and nonuniform states" begin
    @test spread(fill(0.1, 8)) == 0
    @test spread([0.07, 0.18]) ≈ 0.11
    t = collect(0.0:2.0:300.0)
    @test classify_outcome(t, fill(2.0, length(t))) == :jam
    @test classify_outcome(t, fill(0.0, length(t))) == :decayed
    @test classify_outcome(t, 2 .- t ./ 300) == :undecided
end

const OUT = normpath(joinpath(@__DIR__, "..", "results"))
const N, L = 80, 800.0
const P = OVMParams(n_cars=N, road_length=L, response_rate=3.0)
const TIMES = collect(0.0:2.0:300.0)
const CELLS = 1600
mkpath(OUT)
println("Developing one OVM jam for 600 s ..."); flush(stdout)
st = block_state(P, [(40, 5.6), (40, 14.4)])
dev = rk4_run((t,h,v)->false, P, st.positions, st.speeds;
              dt=0.05, t_max=600.0, every=20)
h0 = ring_headways!(similar(dev.x), dev.x, L)
rj, rf = 1 / minimum(h0), 1 / maximum(h0)
len = (N - rf * L) / (rj - rf)
centres = [dev.x[i] + h0[i]/2 for i in 1:N if h0[i] < 10]
centre = angle(sum(x -> cis(2pi*x/L), centres)) * L / (2pi)
x0, v0 = dev.x .+ (L/2 - centre), dev.v
initial(n) = block_density(L, n, L/2-len/2, L/2+len/2, rj, rf)

function ovm_run(dt; save=false)
    x, v = copy(x0), copy(v0)
    dr, vr, frames = Float64[], Float64[], Any[]
    minv, minh, length_error = Inf, Inf, 0.0
    for (k,t) in enumerate(TIMES)
        if k > 1
            r = rk4_run((t,h,v)->false, P, x, v;
                         dt=dt, t_max=TIMES[k]-TIMES[k-1], every=round(Int,2/dt))
            x, v = r.x, r.v
        end
        h = ring_headways!(similar(x), x, L)
        push!(dr, spread(1 ./ h)); push!(vr, spread(v))
        minv, minh = min(minv, minimum(v)), min(minh, minimum(h))
        length_error = max(length_error, abs(sum(h)-L))
        if save
            xm = mod.(x .+ h./2, L); order = sortperm(xm)
            xv = mod.(x,L); vo = sortperm(xv)
            push!(frames, (xm[order], (1 ./ h)[order], xv[vo], v[vo]))
        end
    end
    return (; dr, vr, frames, minv, minh, length_error)
end
println("Comparing OVM and LWR over 300 s ..."); flush(stdout)
ovm = ovm_run(0.05; save=true)
rho = simulate_lwr(P, initial(CELLS); times=TIMES)
u = optimal_velocity.(1 ./ rho, Ref(P))
ldr = [spread(rho[:,k]) for k in eachindex(TIMES)]
lvr = [spread(u[:,k]) for k in eachindex(TIMES)]
println("Checking half time step and a second LWR grid ..."); flush(stdout)
fine = ovm_run(0.025)
coarse = simulate_lwr(P, initial(800); times=TIMES)
grid_difference = abs(spread(coarse[:,end])-ldr[end])
mass_error = maximum(abs.(vec(sum(rho; dims=1)) .* (L/CELLS) .- N))
@testset "Physical and numerical checks (sampled times)" begin
    @test ovm.minv >= 0
    @test ovm.minh > 0
    @test ovm.length_error < 1e-8
    @test mass_error < 1e-8
    @test minimum(rho) > 0
    @test maximum(abs.(ovm.dr .- fine.dr)) < 1e-5
    @test maximum(abs.(ovm.vr .- fine.vr)) < 1e-3
    @test grid_difference < 0.002
    @test ldr[end] < 0.4ldr[1]
    @test ovm.dr[end] > 0.95ovm.dr[1]
end
labels = (classify_outcome(TIMES, ovm.vr), classify_outcome(TIMES, lvr))
# Shared by the plot view and car animation; numbers come from this run.
fmt(x; digits=3) = string(round(x;digits=digits))
conditions_html = """
<section class="conditions" id="conditions"><h2>この計算の条件</h2>
<p><strong>調べていること：すでにある渋滞が、この先も残るか。</strong> 均一な車列から渋滞が生まれる過程ではありません。以前の230 m・22台の計算とは別の条件です。</p>
<h3>共通の道路と設定</h3><table><tr><th>道路</th><td>1車線の円形道路、円周 $(fmt(L;digits=0)) m。終点と始点をつなぐ周期境界。追い越し・車の出入り・信号・障害物なし。</td></tr>
<tr><th>車の数・平均密度</th><td>$(N)台、$(fmt(1000N/L;digits=0))台/km。平均車間は$(fmt(L/N;digits=0)) m。</td></tr>
<tr><th>車・運転者</th><td>車体の長さを持たない点の車。同じ速度関数を全車に使用。個人差・ランダムな揺らぎ・衝突回避なし。係数は説明用の仮設定で、実験への当てはめではありません。</td></tr>
<tr><th>表示する時間</th><td>準備計算600秒の後を動画の0秒として、さらに300秒。</td></tr></table>
<h3>初期状態は、2段階で作る</h3>
<ol><li><strong>準備計算の始め：</strong>連続する40個の車間を5.6 m、残り40個を14.4 mにします。先頭の位置を0 mとして車間を足し上げ、各車の速度をその車間の目標速度 V(h) に設定します（それぞれ約$(fmt(optimal_velocity(5.6,P))) / $(fmt(optimal_velocity(14.4,P))) m/s）。人工的に混んだ区間と空いた区間を置く設定です。</li>
<li><strong>OVMで600秒間計算：</strong>発達した渋滞を作ります。道路の中央付近へ位置をずらしたものが動画の0秒。車間は約$(fmt(1/rj))〜$(fmt(1/rf)) m、実際の速度は約$(fmt(minimum(v0)))〜$(fmt(maximum(v0))) m/sです。位置をずらすだけで車間・速度は変えません。</li>
<li><strong>LWRの0秒：</strong>OVMの発達後の車間から、混んだ密度 ρJ=$(fmt(rj;digits=6)) 台/m と空いた密度 ρF=$(fmt(rf;digits=6)) 台/m を求めます。中央の約$(fmt(len)) mをρJ、それ以外をρFとする矩形を置きます。ρJ×区間長＋ρF×残りの長さ＝$(N)台となるよう幅を決めます。</li></ol>
<p><strong>合わせたもの：</strong>道路長・台数・目標速度関数・高密度と低密度の値。<strong>異なるもの：</strong>OVMの境目は滑らか、LWRの初期境目は段差。初期状態が完全に同一という比較ではありません。</p>
<h3>何を解く？</h3><table><tr><th>左：OVM（離散）</th><td>各車の位置 xᵢ と速度 vᵢ を解きます。<div class="equation">dxᵢ/dt = vᵢ<br>dvᵢ/dt = a[V(hᵢ) − vᵢ]<br>hᵢ = xᵢ₊₁ − xᵢ、xₙ₊₁ = x₁ + L</div>目標速度へ徐々に近づきます。a=$(fmt(P.response_rate;digits=1)) /s、調整の時間尺度1/a≈$(fmt(1/P.response_rate))秒。これは「何秒待ってから気づくか」という明示的な反応遅延ではありません。</td></tr>
<tr><th>右：LWR（連続）</th><td>場所ごとの密度ρを解きます。<div class="equation">∂ρ/∂t + ∂q(ρ)/∂x = 0<br>q(ρ) = ρV(1/ρ)、u = V(1/ρ)</div>車の数を保存し、密度から速度uを直接決めます。速度を別の時間発展式で解かず、応答係数aはこの方程式に入りません。</td></tr></table>
<h3>両方で使う目標速度</h3><div class="equation">V(h) = ($(fmt(P.max_speed))/2) × {tanh[(h − $(fmt(P.critical_gap)))/$(fmt(P.transition_width))] + tanh[$(fmt(P.critical_gap))/$(fmt(P.transition_width))]}</div>
<p>hは前車までの距離[m]、Vは目標速度[m/s]。車間が広いほど目標速度が上がる、なめらかな関数です。速度の尺度16.7 m/s（約60 km/h）、切り替わりの中心10 m、幅3.5 m、速度オフセット0。10 mは渋滞判定の絶対的な境界ではありません。</p>
<h3>数値計算と、絵の表示は別</h3><table><tr><th>OVMの計算</th><td>4次Runge–Kutta法（RK4）、時間刻み0.05秒。0.025秒との比較で刻みの影響を確認。</td></tr>
<tr><th>LWRの計算</th><td>Godunov有限体積法、$(CELLS)セル、1セル$(fmt(L/CELLS)) m。時間刻みはCFL=0.9を満たすように決定し、出力時刻に合わせて調整。固定の0.05秒ではありません。800セルとの比較も実行。</td></tr>
<tr><th>アニメーション</th><td>OVMの車位置・速度は0.2秒ごと、LWRの密度は2秒ごとに保存し、間を表示用に線形補間。LWRは隣接4セル平均を400の帯で表示。再生の倍率は表示の速さだけを変え、計算の係数や結果を変えません。</td></tr></table>
<p>ここで比較している連続モデルはLWRです。別途調べたOVM由来のPadé連続近似は、この2画面には含めていません。モデルと初期境界の両方に差があるため、速度調整時間だけが渋滞持続の原因だとは、この比較だけでは断定できません。</p>
</section>
"""
open(joinpath(OUT,"persistence_metrics.csv"),"w") do io
    println(io,"time_s,ovm_density_range_cars_m,lwr_density_range_cars_m,ovm_speed_range_m_s,lwr_speed_range_m_s")
    for k in eachindex(TIMES)
        println(io,join((TIMES[k],ovm.dr[k],ldr[k],ovm.vr[k],lvr[k]),","))
    end
end
open(joinpath(OUT,"persistence_checks.txt"),"w") do io
    println(io,"Numerical calculation, illustrative coefficients; not experimental data.")
    println(io,"N=80 L=800m a=3/s; development=600s; observation=300s; sample=2s")
    println(io,"OVM dt=0.05/0.025; LWR cells=1600/800, same plateau rectangle.")
    println(io,"Initial profiles differ at fronts: OVM smooth, LWR rectangle; density and total count matched.")
    println(io,"Maximum sampled OVM density-range dt difference: ",maximum(abs.(ovm.dr.-fine.dr)))
    println(io,"Maximum sampled OVM speed-range dt difference: ",maximum(abs.(ovm.vr.-fine.vr)))
    println(io,"LWR density-range grid difference at 300s: ",grid_difference)
    println(io,"Maximum LWR mass error [cars]: ",mass_error)
    println(io,"Legacy speed-range classifier, final two 100s windows: OVM=",labels[1]," LWR=",labels[2])
    println(io,"No inference of infinite-time survival or extinction; no relaxation-only causal isolation.")
end

# Standalone SVG: two diagnostics on separate, fixed scales.
function time_svg()
    io = IOBuffer()
    println(io,"""<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 960 550" font-family="sans-serif"><rect width="960" height="550" fill="white"/><text x="70" y="26" font-size="20">混雑のむらは残るか？（数値計算）</text>""")
    for (top, maxy, ys, title) in ((65,0.12,(ovm.dr,ldr),"密度差：最大密度 − 最小密度 [台/m]"),
                                  (315,17.0,(ovm.vr,lvr),"速度差：最高速度 − 最低速度 [m/s]"))
        println(io,"<text x=\"70\" y=\"$(top-12)\">$title</text>")
        for f in (0,0.5,1)
            y = top+170*(1-f)
            println(io,"<path d=\"M70 $y H920\" stroke=\"#ddd\"/><text x=\"10\" y=\"$(y+5)\">$(round(maxy*f;digits=3))</text>")
        end
        for (values,color) in zip(ys,("#c35c12","#1969b1"))
            points = join((@sprintf("%.2f,%.2f",70+850*t/300,top+170*(1-v/maxy)) for (t,v) in zip(TIMES,values))," ")
            println(io,"<polyline points=\"$points\" fill=\"none\" stroke=\"$color\" stroke-width=\"2.5\"/>")
        end
        for t in 0:60:300
            println(io,"<text x=\"$(70+850*t/300)\" y=\"$(top+190)\" text-anchor=\"middle\">$t</text>")
        end
    end
    println(io,"""<text x="70" y="535" fill="#c35c12">橙：OVM</text><text x="200" y="535" fill="#1969b1">青：LWR</text><text x="750" y="535">横軸：経過時間 [s]</text></svg>""")
    return String(take!(io))
end
svg = time_svg()
write(joinpath(OUT,"persistence_ranges.svg"),svg)
# Numeric arrays only: no dependencies or network requests in the HTML.
jsvec(a) = "[" * join((@sprintf("%.8g",x) for x in a),",") * "]"
frames = String[]
stride = 4
for k in eachindex(TIMES)
    ox,orr,vx,ov = ovm.frames[k]
    lx = [(i-0.5)*L/CELLS for i in 1:stride:CELLS]
    push!(frames,"["*join(jsvec.((ox,orr,vx,ov,lx,rho[1:stride:end,k],u[1:stride:end,k])),",")*"]")
end
html = raw"""<!doctype html><html lang="ja"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>渋滞の持続を調べる</title><style>body{font-family:system-ui,sans-serif;max-width:1080px;margin:32px auto;padding:0 20px;background:#f5f7fa;color:#172939;line-height:1.8}section{background:white;border:1px solid #dce3e9;border-radius:12px;padding:20px;margin:20px 0}svg{width:100%;height:auto}input{width:80%}table{border-collapse:collapse;width:100%}td,th{border-bottom:1px solid #ddd;text-align:left;padding:8px}.orange{color:#c35c12}.blue{color:#1969b1}</style>
<h1>渋滞は持続する？ ほどける？</h1><p>円形道路800 m・80台。発達した渋滞から300秒を比較した数値計算。実験測定ではありません。</p>
<section><h2>1．時刻を動かして形を見る</h2><p><span class="orange">橙の点：車1台ずつのOVM</span> ／ <span class="blue">青の線：密度を解くLWR</span>。横軸は道路上の位置。右へ走行、800 mと0 mはつながっています。</p>
<label>経過時間 <strong id="clock"></strong><br><input id="time" aria-label="経過時間" type="range" min="0" max="150" value="0" step="1"></label>
<svg id="profiles" viewBox="0 0 960 500" role="img" aria-label="密度と速度の空間分布"></svg>
<p>密度が高い場所と低い場所、遅い車と速い車がどれほど分かれているかを見ます。画面の線は表示用に4セルごとに抽出、指標は全1600セルで計算しています。</p></section>
<section><h2>2．むらがどれだけ残るか測る</h2>__SVG__<p>0に近づくほど均一。正の値が残るだけで、直ちに「渋滞が持続」とは判定しません。形・低速域・時間変化も必要です。線は2秒間隔の標本を結んでいます。</p></section>
<section><h2>3．今までの判定方法</h2><table><tr><th>目的</th><th>コードでの扱い</th></tr><tr><td>安定性の調査</td><td>最後の100秒で速度差が常に1 m/sを超え、その平均が直前100秒の平均から5%未満しか変わらなければ jam。</td></tr><tr><td>均一化の判定</td><td>最後の100秒で速度差が常に0.05 m/s未満、かつ最大値が直前100秒より増えていなければ decayed。それ以外は undecided。</td></tr><tr><td>渋滞の本数・合体</td><td>車間距離のしきい値を横切る境目から区間を数える。速度差の判定とは別。</td></tr></table>
<p>今回の速度差による有限時間判定：<strong>__LABELS__</strong>。判定は既存の基準をそのまま適用しています。永久の持続・完全な解消を保証しません。</p></section>
<section><h2>4．この比較で言える範囲</h2><p>同じ密度の平らな値と同じ台数を使っていますが、初期の境目はOVMでは滑らか、LWRでは矩形で、完全に同一ではありません。両モデルは空間の扱いも異なるため、差を速度調整時間だけの効果とは断定できません。</p><p>検証：OVMの時間刻み0.05→0.025秒、LWRの格子800→1600、車の数の保存と正の車間を確認。詳細は同じフォルダのpersistence_checks.txt。次は同じモデル内で応答係数を変え、空間近似も別に変える比較が必要です。</p></section>
<script>
const frames=__FRAMES__, slider=document.getElementById('time'), plot=document.getElementById('profiles');
function draw(){const k=+slider.value,f=frames[k];document.getElementById('clock').textContent=(k*2)+' 秒';let s='';
 for(const [top,maxy,title,ox,oy,ly] of [[45,0.21,'密度 [台/m]',f[0],f[1],f[5]],[290,17,'速度 [m/s]',f[2],f[3],f[6]]]){
  const X=x=>70+850*x/800,Y=y=>top+150*(1-y/maxy);
  s+=`<text x="70" y="${top-14}">${title}</text>`;
  for(const a of [0,.5,1])s+=`<path d="M70 ${Y(a*maxy)} H920" stroke="#ddd"/><text x="8" y="${Y(a*maxy)+5}">${(a*maxy).toFixed(3)}</text>`;
  for(const x of [0,200,400,600,800])s+=`<text x="${X(x)}" y="${top+172}" text-anchor="middle">${x}</text>`;
  s+=`<polyline points="${f[4].map((x,i)=>X(x)+','+Y(ly[i])).join(' ')}" fill="none" stroke="#1969b1" stroke-width="2"/>`;
  for(let i=0;i<ox.length;i++)s+=`<circle cx="${X(ox[i])}" cy="${Y(oy[i])}" r="3" fill="#c35c12"/>`;
 }plot.innerHTML=s;}
slider.addEventListener('input',draw);draw();
</script>__CONDITIONS__</html>"""
html = replace(html,"__CONDITIONS__"=>conditions_html,"__SVG__"=>svg,"__FRAMES__"=>"["*join(frames,",")*"]",
               "__LABELS__"=>"OVM = $(labels[1]) ／ LWR = $(labels[2])")
write(joinpath(OUT,"persistence_comparison.html"),html)
println("Final ranges: OVM density=",ovm.dr[end]," speed=",ovm.vr[end])
println("Final ranges: LWR density=",ldr[end]," speed=",lvr[end])
println("Finite-time speed labels: ",labels)
println("Saved ",joinpath(OUT,"persistence_comparison.html"))
