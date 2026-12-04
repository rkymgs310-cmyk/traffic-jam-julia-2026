# Traffic Jam Simulation — 熱流体力学演習 2026

交通渋滞が「車の進行方向と逆向き」に伝播する現象を、Juliaで数値計算する最終プロジェクト（初期実装）。

## 結果のまとめと一括再現
結果の説明は [RESULT_REVIEW_2026-12-04.md](RESULT_REVIEW_2026-12-04.md)。新しく複製したフォルダで次を実行すると、テストと結果のスクリプトを順に実行し、資料の主な数値を出力CSVと照合する。`--with-merge` を付けると10分以上かかる合体実験も含む。

    julia --project=. scripts/reproduce_all.jl --with-merge
    julia --project=. scripts/check_reported_numbers.jl

`docs/figures/` の図は資料用に固定した出力で、スクリプトは上書きしない（作り直した図は results/ に出る）。

## 研究の問い
円形道路を走る車列に小さな乱れを与えると、車間距離や速度の変動は減衰するのか、増幅するのか。
条件を変えると渋滞の発生・伝播はどう変化するか。

## 現在の焦点：渋滞が持続する条件と、その見方
研究全体の目的は渋滞の原因の理解。現在は、発達した渋滞を与えたときに、どのモデル・条件なら混雑のむらが持続するかを比較する。発生条件とは区別する。

**道路と車の動きを絵で見る：**

    julia --pkgimages=no --project=. scripts/animate_persistence.jl

`results/persistence_animation.html` をブラウザで開き「再生」。左はOVMの80台の車（色は速度、橙枠は同じ1台）、右はLWRの密度帯。車は反時計回り、混雑の帯は逆向きに動く。再生・停止・倍率・時刻移動に対応。発達した渋滞から始める持続の比較で、発生過程ではない。車の位置は0.2秒ごと、密度は2秒ごとの計算結果を表示用に補間する。密度帯は隣接4セルの平均で、LWRに架空の車は置かない。

生成後の確認：`node test/test_persistence_animation.cjs`。実際のEdgeでの再生・停止・時刻移動と画面幅の確認：`node test/test_persistence_animation.cjs --browser`（Windows・Edge・Node.jsが必要）。

アニメーションと比較画面の下部「この計算の条件」に、モデルの式、係数、初期配置、準備計算と動画0秒の違い、数値解法を表示する。初期値の要約は実行値から生成する。準備では40個ずつの車間5.6/14.4 m、各車の速度V(h)からOVMで600秒発達させる。LWRにはその発達後の高密度・低密度を持つ矩形を置き、台数80台に合わせて幅を決める。比較画面のOVM/LWRは初期境界の形まで同じではなく、Padé近似の計算もこの2画面には含まない。

    julia --pkgimages=no --project=. scripts/visualize_persistence.jl

`results/persistence_comparison.html` をブラウザで開くと、時刻を動かしてOVMとLWRの密度・速度の空間分布を比較できる。密度差・速度差の時系列は `persistence_ranges.svg`、元の数値は `persistence_metrics.csv`、検証は `persistence_checks.txt`。既存の結果CSVを読み回さず、その実行で計算し直す。小さな診断テストと、時間刻み・格子・保存量の確認も実行する。
表示用JavaScriptの初期・中間・最終フレームの確認は、生成後に `node test/test_persistence_view.cjs`（Node.jsがある場合）。

現状の定義は用途別で、統一された実験上の渋滞定義ではない：
- `Stability.classify_outcome`：最後の100秒で速度差が常に1 m/sより大きく、平均が直前100秒から5%未満しか変化しなければ `jam`。常に0.05 m/s未満で最大値が増加していなければ `decayed`、それ以外は `undecided`。一部の既存調査では窓を200秒に指定する。有限時間の便宜的判定で、低速域の存在や永久の持続を保証しない。
- LWR比較：密度の最大値と最小値の差を追う。減少は均一化の方向を示すが、それだけで完全解消と判定しない。
- 本数・合体：車間距離のしきい値を横切る境目から区間を数える。

この可視化はN=80、L=800 m、a=3 /s、600秒発達後の300秒を対象とする。OVMの滑らかな境目とLWRの矩形初期値には差があり、空間の扱いも違う。速度調整時間だけを持続の原因として分離した比較ではない。次は同じモデル内で応答係数を変え、空間近似の効果と分けて調べる。

## 最初のモデル：最適速度モデル（OVM）
車を1台ずつ扱う離散モデル。各車の位置 x_i、速度 v_i、前車までの距離 h_i に対して、
- dx_i/dt = v_i
- dv_i/dt = a [V(h_i) - v_i]
- V(h) = v_max / 2 × [tanh((h-h_c)/w) + tanh(h_c/w)]

円形道路なので最後の車の前方には、道路1周分だけ先にいる最初の車を置く（周期境界条件）。
時間積分は単純な陽的Euler法。全車の旧状態から次の状態を同時に計算する。

**注意：** 道路長230 m・車両数22台は杉山らの実験を参考にしているが、速度応答などのパラメータは説明用の仮設定であり、2008年の実験を忠実に再現したものではない。車体の長さ・個人差・衝突防止・道路勾配は考慮しない。

## 密度と応答係数による安定・不安定（L=230 m の数値計算）
次の順に実行する（図は前の3つのCSVを読む）。

    julia --project=. scripts/compare_stability.jl
    julia --project=. scripts/verify_boundary.jl
    julia --project=. scripts/check_metastability.jl
    julia --project=. scripts/plot_stability.jl

出力は results/ の stability_theory.csv、stability_sweep.csv、stability_boundary.csv、metastability.csv、stability_diagram.svg。

- 線形理論（微分方程式）：一様な流れは a < V'(L/N)(1+cos(2π/N)) で不安定。N=22 では a<4.60。a=3 では N=19〜30（約83〜130台/km）が不安定。
- 微小な乱れの増加率は、6条件で陽的Euler法の線形理論と 0.0002 /s 以内で一致する。
- 線形安定でも渋滞が残る場合がある。a=3 の N=18 と 31〜34 では、1台のずれ（0.2 m と車間の0.45倍）は消えるが、先に作った渋滞は dt=0.01, 0.005, 0.0025 のいずれでも 3000 s まで残る。N=16, 17 では、試した初期状態の渋滞は消える。
- 境界の近くでは、成長も減衰も遅い。陽的Euler法は境界をずらす（N=25 の境界は厳密に 4.459、dt=0.01 で 4.568）。
- a=1 の多くの条件では車の順序が保てず計算が停止する。点の車で衝突回避がないモデルの限界と考えられるが、dt を変えた確認はしていない。

## 実験から推定された速度関数での計算
    julia --project=. scripts/compare_experiment.jl

中山ら（2016, https://doi.org/10.1088/1367-2630/18/4/043040 ）が230 m円形コースの実験に当てはめた V(h) と a≈1.8 /s で計算し、results/experiment_comparison.csv に出力する。**当てはめに使った実験との比較なので、独立な予測の検証ではない。** N=22, 23、a=1.8 の結果（波速は dt→0 の外挿、負は後方）：

- Run(II)：波速 約-4.99 m/s（論文 -4.9）。Run(I)：約-3.96 m/s（論文 -6.7）。
- どちらも車が後退する時刻があり（最低速度 Run(I) 約-3.1、Run(II) 約-0.55 m/s）、物理的に不適切。Run(II) の波速が近いことも、モデルが実験を再現した根拠にはしない。詳細は HANDOFF.md。

## 2本の渋滞が合体するまでの時間（仮説の検証）
次の順に実行する（2番目は10分以上かかる）。

    julia --project=. scripts/predict_merge_rate.jl
    julia --project=. scripts/test_merge_law.jl
    julia --project=. scripts/verify_merge_law.jl
    julia --project=. scripts/plot_merge_law.jl

合体時間の指数則そのものは Yang ら（arXiv:1407.3177）が数値計算で報告している。指数を裾の式から計算した値と、その公開された図との照合は `scripts/check_yang2016.jl`（解釈の注意は HANDOFF.md の結果6）。

仮説：合体時間は最短区間の長さ d（台数）に対して exp(κd) で長くなる。κ は大きい渋滞1つの計算と、前線の裾を線形化した式 s²μ² + a s μ − a V′ (e^μ − 1) = 0 から、合体実験の前に求めた。事前に決めた基準（傾きの差10%以内など）では棄却されなかった（差は a=3 で +0.2%、a=2.5 で −5.3%、独立な点は4点と3点）。ただし事前に決めた d の測定時刻（40〜60 s）は帯の形成が終わる前の場合があり、台数を増やした確認の1組は大きく外れた。結果を見た後の解析では、合体までの残り時間でそろえると各計算の d(t) は0.06台以内で重なる。新規の発見とは主張しない。詳細と限界は HANDOFF.md の結果4。

## 連続モデルLWRとの比較
    julia --project=. scripts/compare_lwr.jl

同じ速度関数の保存則 ∂ρ/∂t+∂q/∂x=0（q=ρV(1/ρ)）をGodunov法で解き、発達した渋滞から始めてOVMと比べる（results/lwr_*.csv, lwr_comparison.svg）。この q は ρ=1/h_c で凸凹が入れ替わり、OVMの渋滞の2つの境目はどちらも1本の衝撃波にならない。LWRの渋滞は「衝撃波＋扇形」に分かれて崩れる（数値と理論の計算。300 s の密度の幅は OVM 0.109、LWR 0.028 台/m）。

## 車の番号を座標にした連続モデル
    julia --project=. scripts/compare_continuum.jl
    julia --project=. scripts/verify_continuum_merge.jl

「前の車との差」を微分で近似した連続モデルを、OVMと比べる（2番目は10分以上かかる）。結果と限界は HANDOFF.md の結果8。

## 非対称な速度関数での仮説H2
    julia --project=. scripts/predict_asymmetric.jl
    julia --project=. scripts/test_asymmetric_merge.jl --control

予測と判定基準は HANDOFF.md のH2。予測をpushした（`7b56ae1`）後に合体実験を実行し、事前の基準では棄却されなかった（傾きの差は1.6%以内）。

    julia --project=. scripts/test_asymmetric_merge.jl --registered
    julia --project=. scripts/verify_h2.jl

## 他のAI・別の担当者への引き継ぎ
`AGENTS.md`（作業の規則）→ `HANDOFF.md`（今の状態、次の一手、結果）の順に読む。

## 環境
**Smart App Control がDLLを止めて実行に失敗する場合は、設定を変えず `julia --pkgimages=no --project=. ...` を使う。** 失敗しても results/ の古いファイルは残るので、終了状態を確認する。

- Windows 11 + Julia 1.13.x（HP端末でJulia 1.13.4によるテスト・実行を確認）
- Ubuntu on Windows WSL2 + Julia 1.13.x（Lenovo端末でJulia 1.13.0によるテスト・実行を確認）
- 外部パッケージへの依存なし（テストは標準ライブラリ Test）

## 実行
Windows PowerShellまたはWSL Ubuntuのターミナルで、このフォルダに移動してから実行する。WSLは必須ではない。

    julia --project=. -e 'using Pkg; Pkg.instantiate()'
    julia --project=. -e 'using Pkg; Pkg.test()'
    julia --project=. scripts/run_ovm.jl
    julia --project=. scripts/compare_response.jl
    julia --project=. scripts/plot_spacetime.jl

`plot_spacetime.jl` は時空間図（SVG）を3枚 results/ に出力する（a=3: 0〜120 s と 400〜460 s、a=6: 0〜120 s。dt=0.005 s、0.1 s間隔で記録）。外部パッケージは使わない。ブラウザで開いて確認する。横軸は時刻、縦軸は円周上の位置（上向きが進行方向）、色は速度（濃いほど遅い）、橙は1号車。点は線で結ばない。図は定性的な確認用。後半の時刻の各車の位置・減速帯の本数は dt に依存する（HANDOFF.md参照）。

## 円形道路のアニメーション
    julia --project=. scripts/animate_ring.jl

results/ring_animation.html を出力する。ファイルをブラウザで開いて「再生」を押す（外部パッケージ・ネット接続は不要）。a=3 と a=6 を同じ時刻で並べて表示し（0〜200 s、dt=0.005 s、0.1 s間隔で記録、間は直線補間）、再生速度と時刻を操作できる。色は速度（濃いほど遅い）、橙の輪は1号車。車は反時計回りに進み、a=3 では減速している場所が時計回り（後方）に移る。点の大きさは車体の寸法を表さない。200 s までに見える a=3 の2本の減速帯は過渡状態（下の節を参照）。

## 渋滞波の速度（a=3, N=22, L=230 m の数値計算）
    julia --project=. scripts/measure_wave_speed.jl

results/wave_speed.csv に出力する（HPでの実行は数分以内）。測定は `src/WaveSpeed.jl` の2通り：(1) 各車の速度がしきい値を下回る時刻と位置を後続車へ追跡する方法、(2) 車の密度分布のFourierモードの位相の回転を追う方法。符号は進行方向が正。

dt→0 に外挿した波速は、減速帯1本の状態で約 -7.85 m/s、2本の状態（200〜300 s）で約 -7.88 m/s（いずれも後方）。2本の状態は一時的で後に1本に合体し、合体の時期は dt に依存する。そのため、同じ本数で位相の当てはめ残差が小さい時間帯どうしを比較する。固定した dt の値は外挿値と異なる（例：1本、dt=0.0025 で -7.79 m/s）。実験値との比較はしていない。

スクリプトが結果を results/ovm_trajectories.csv に出力する。CSVの単位は見出しで明記している。
結果ディレクトリは .gitignore に設定しており、初期コードと実験結果を区別して管理する。

## 数値検証（初期）
- 最適速度の非負性と単調増加
- 周期境界上の車間距離の総和は道路長に等しい
- 等間隔・等速度から始めた場合は均一流を維持する
- 同じ初期条件の実行結果が一致する
- 時間刻みを半分にした短時間実験での整合性

## 参考文献（まず原論文を読む）
- Sugiyama, Y. et al. (2008), "Traffic jams without bottlenecks — experimental evidence for the physical mechanism of the formation of a jam," New Journal of Physics 10, 033001. DOI: https://doi.org/10.1088/1367-2630/10/3/033001
- Bando, M. et al. (1995), "Dynamical model of traffic congestion and numerical simulation," Physical Review E 51, 1035–1042. DOI: https://doi.org/10.1103/PhysRevE.51.1035

## 授業で扱った内容との接続
車の総数保存・周期境界・微分方程式の差分近似・時間刻みと結果の検証。
発展課題では、連続体モデル LWR（車両密度の保存則）との比較を検討する。

## 次の課題
1. 円形道路上の車の動きと時系列をグラフ・アニメーションにする
2. response_rate、平均車間距離、初期擾乱の大きさを比較する
3. 渋滞の「発生」と「伝播」を数値で定義する
4. 教員・TAとのレビュー後に比較条件を確定する
5. 新規公開GitHubリポジトリ、branch/PR、CIで意図的なテスト失敗→修正を確認する

## 作業履歴
2026-11-27: 他の授業課題とは独立したローカル作業フォルダにOVMの最小実装とテストを作成。この時点では未公開（2026-11-28に公開リポジトリへのpushを決定）。数式のモデル化をAIと協働して実施。実験の再現性・妥当性は追加検証が必要。
