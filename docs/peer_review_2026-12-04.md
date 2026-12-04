# 独立学術査読レポート（2026-12-04）

査読実施：Antigravity（独立査読ロール、コード・出力データ・文書および一次資料のWeb調査に基づく）。  
対象時点：`HEAD = 7b03a33`（未コミット成果を含む状態）で全コード・CSV を査読し、その後 `761a7d1`（PR #1 および `300492d`〜`f3d4a22` の取り込み後）の最新状態と文書整合性を再確認した。  
注記：本レポートで参照した有料雑誌（APS / Elsevier / Royal Society / SIAM 等）の論文は、Web上の書誌・DOI・要旨・公開版等から確認した範囲であり、有料全文PDFの細部数式までは直接閲覧していない。未読・未確認の細部は一次資料の原文で照合すること。

---

## 1. 総評（判定：**大改訂 / Major Revisions**）

### 強み
- 数値計算結果と実験測定値の区別、未読文献の明示（`docs/source_equations.md`）、時間刻み・格子収束チェック、仮説 H1/H2 の事前登録、外部パッケージ非依存の一括再現・照合基盤（`scripts/reproduce_all.jl`, `scripts/check_reported_numbers.jl`）は高い再現性と研究誠実性を備えている。
- 基礎数式の実装（有限 $N$ 円周 OVM の線形安定条件、`WaveSpeed.jl` の2方式の波速測定、`LWR.jl` の単峰流束に対する Godunov 数値流束と CFL 評価）は数学的に正確である。

### 要修正・再検証が必要な主要事項（全11項目＋構成上の課題）
1. **LWR 比較の枠組みへの反証**：渋滞が崩れる直接原因は「一次保存則一般」ではなく、OVM 用の S 字（非凹）速度関数をそのまま $q(\rho)=\rho V(1/\rho)$ に流用したことによる非凹流束・複合波である（三角形基本図なら LWR でも渋滞は永久に形を保つ）。
2. **使用中の LWR 基本図の物理的破綻**：車長 $l=0$ の $V(h)$ を流用したため最大密度 $\rho_{\max}=\infty$ であり、$\lim_{\rho\to\infty} q(\rho) = V'(0) \approx 0.0314\text{ 台/s} > 0$ と密度無限大でも流量がゼロにならない。
3. **双安定（メタ安定性）と Orosz et al. (2010) との整合性の解決**：「未判断」とされている点は、局所的な Hopf 分岐の臨界性と、大域的な共存曲線（binodal）対 スピノーダル曲線（線形安定境界）の区別で説明がつく。
4. **有限時間判定 `Stability.classify_outcome` の構造的欠陥**：固定窓幅（100 s）＋相対変化 5% 未満の基準は、代数減衰（LWR の $1/t$ 減衰）や緩慢な成長（`stability_boundary.csv` の `N=25, a=4.5, large, dt=0.005`）を `:jam`（定常渋滞）と誤判定する。
5. **「未判定」とされた $(N, a) = (25, 4.5)$ の実態**：厳密には $a_c = 4.4594 < 4.5$ で線形安定であり、成長したのは陽的 Euler の $O(dt)$ 境界シフトによる偽不安定。`dt = 0.0025` では small / large ともに減衰している。
6. **$(N, a) = (22, 4.5)$ の振幅未収束の正体**：臨界近傍（$\Delta a = 0.097$）に陽的 Euler の境界シフト（`dt = 0.01` で $+0.117$）が重なった結果であり、$\text{spread}/\sqrt{a_c(dt)-4.5}$ はほぼ一定（Komatsu–Sasa の超臨界分岐スケーリング）。
7. **Padé 連続モデル（`src/Continuum.jl`）の位置づけと物理的意味**：連続体極限ではなく格子間隔 $\Delta n = 1$ を固定した Rosenau 型準連続近似。非局所的な前方参照核、`:pade1` の $\mu=2$ の極、`:pade2` の高波数不安定（$2V'>a$ で $O(1/k^2)$）、および二次連続モデル論争（Daganzo 1995 / Aw–Rascle 2000 / Zhang 2002 / Berg+ 2000）との接続が不足。
8. **H2 回帰の等時間サンプリングバイアス**：$\Delta t = 1\text{ s}$ 等間隔の OLS 回帰では $d$ の上端1台分に全標本の約65%が集中し、$\tau \approx T/2$ 付近の過渡影響に偏重する。また実施全条件で $|\mu_-| < \mu_+$ であり、$\mu_+$ 律速領域（$2s^2 < a V'$）や振動裾による束縛状態は未検証。
9. **LWR アニメーションの2秒オイラー線形補間による視覚ゴースト**：初期衝撃波（$-10.29\text{ m/s}$）は2秒間に約 20.6 m（約10帯分）動くため、固定格子上の線形補間は移動ではなく滲み・二重像を生む。
10. **`two_state_speed` の位相ずれ**：プラトーが完全に平坦でない $N=22$ では単一点 `argmin(h)` / `argmax(h)` に慣性による位相ずれが混入する。厳密な保存則恒等式は $c_{\text{wave}} = \bar{v} - s(L/N)$。
11. **`verify_continuum_merge.jl` の検出器のヒステリシス欠如と非平衡初期速度**：短波振動が出る `:pade2` に対し、`Coarsening.jl` にあるヒステリシス帯（`margin`）を外した単純符号反転で前線を数えている。

---

## 2. 理論・数式・コードの詳細検証

### 2.1 OVM の線形安定性・双安定性と Orosz et al. (2010)
- **線形安定条件の検算**：`src/Stability.jl` の分散関係 $\lambda^2 + a\lambda - a V'(b)(e^{ik} - 1) = 0$（$k = 2\pi m/N, b = L/N$）から得られる臨界値 $a_c = V'(b)(1 + \cos(2\pi/N)) = 2V'(b)\cos^2(\pi/N)$ は厳密に正しい。
- **双安定と Orosz et al. (2010) の整理**：
  - 反応遅れなし（$\tau = 0$）の tanh 型 OVM では、変曲点 $h = h_c$ の Hopf 分岐は超臨界だが、変曲点から離れた密度（$V''(b) \neq 0$）では Hopf 分岐が亜臨界になり得る（Gasser, Sirito & Werner, 2004）。さらに Komatsu & Sasa (1995) の mKdV 理論のとおり、キンクの共存領域（$h_J < L/N < h_F$）は線形不安定領域（スピノーダル線 $a < 2V'(L/N)$）より常に広い。
  - 本プロジェクトの $a = 3$ では $h_J \approx 5.604\text{ m}$、$h_F \approx 14.396\text{ m}$（`results/lwr_waves.csv`）であるため、$L = 230\text{ m}$ の共存領域は **$N \in [16, 41]$** である（線形不安定領域は $N \in [19, 30]$）。
  - したがって $N = 18$ および $N = 31\text{–}34$ での双安定は Orosz et al. と矛盾する異常ではなく、相分離系の標準的性質である。
  - `scripts/check_metastability.jl` で $N = 16, 17$ が減衰したのは、初期渋滞ブロックが `nj = 2` 台しかなく臨界核サイズを下回った可能性がある。また $N = 35\text{–}40$ は未調査。
- **境界近傍データの再解釈（`results/stability_boundary.csv`）**：
  - $(N, a) = (25, 4.5)$：厳密臨界値は $a_c = 4.4594 < 4.5$（線形安定）。`dt = 0.01` ($a_c^{\text{Euler}} = 4.568$) と `dt = 0.005` ($4.513$) は陽的 Euler の数値誤差で偽の不安定になっていただけで、`dt = 0.0025` ($4.486 < 4.5$) では small・large ともに一貫して減衰している。
  - $(N, a) = (22, 4.5)$：厳密臨界値 $4.597$ に対して `spread_t4000 / sqrt(a_c(dt) - 4.5)` が `dt = 0.01 / 0.005 / 0.0025` で `14.61 / 15.25 / 15.61` とほぼ一定。陽的 Euler の境界シフトが臨界距離 $\Delta a$ を約2倍に変えたことによる超臨界分岐の $\sqrt{\Delta a}$ スケーリングである。
- **実装上の小注意**：`src/Stability.jl` L59–L67 の Euler 境界二分法は `hi = 4 * exact` を仮定しており、`4 * exact * dt > 2` となる大きい `dt` では陽的 Euler の振動発散領域に入ってブラケットが破綻し得る。

### 2.2 LWR 比較と持続性判定
- **Godunov 流束と CFL の検算**：`src/LWR.jl` L61–L62 の需要・供給公式 $\min(q(\min(\rho_L, \rho_c)), q(\max(\rho_R, \rho_c)))$ は、$q(\rho)$ が単峰である限り非凹流束でも Osher の一般 Godunov 公式と厳密に一致する。また $q''(\rho) = h^3 V''(h)$ の符号反転が $\rho = 1/h_c$ のみなので CFL 評価（L84–L86）も正しい。
- **反証①（三角形基本図による反例）**：Newell (1993) / Daganzo (1994) の三角形基本図 $q(\rho) = \min(v_f \rho, w_b(\rho_{\max} - \rho))$ を使えば、LWR でも希薄波が開かず、渋滞ブロックは全く崩れず永久に後方伝播する。本プロジェクトで LWR の渋滞が 35.7 s で崩れた主因は「一次保存則一般」ではなく、**tanh 型 $V(h)$ に由来する非凹（S 字）流束が上流・下流の両端を複合波（衝撃波＋希薄波）へ分解するため**である（一方、一様流から渋滞が自然発生しない点は TVD により一次スカラー保存則一般の性質）。
- **反証②（基本図の物理的破綻）**：車長 $l = 0$・$V(0) = 0$ の tanh 型 $V(h)$ をそのまま $q(\rho) = \rho V(1/\rho)$ に使うと、最大密度が存在せず、かつ $\lim_{\rho\to\infty} q(\rho) = V'(0) \approx 0.0314\text{ 台/s} > 0$ となる。
- **反証③（`Stability.classify_outcome` の誤判定）**：`results/persistence_metrics.csv` の LWR 密度差は $1/\Delta\rho \approx 11.5 + 0.083 t$ と $O(1/t)$ の代数減衰を示す。固定窓幅 100 s の相対変化 $< 5\%$ で判定すると、$t \approx 2000\text{ s}$ 付近では単調減衰中の LWR に対しても `:jam` と誤判定する。実際、`results/stability_boundary.csv` L24（`N=25, a=4.5, large, dt=0.005`）では成長途中の解をすでに `:jam` と誤判定している。
- **初期条件の交絡の解消可能性**：`scripts/visualize_persistence.jl` で LWR の初期値を矩形に置き換えているが、OVM の 600 s 時点の滑らかな密度分布（セル平均）をそのまま LWR に与えれば「初期境界の形が違う」という交絡を容易に取り除ける。

### 2.3 ラグランジュ座標の Padé 連続モデル（`src/Continuum.jl`）
- **理論的位置づけ**：係数 $1/2, 1/12$ は離散スケール $\Delta n = 1$ を固定したものであり、連続体極限ではなく **Rosenau 型の準連続（quasi-continuum）近似**である。
- **非局所核と極**：`:pade1` の $(1 - \frac{1}{2}\partial_n)^{-1}$ は前方無限遠まで指数減衰する非局所的な先読み積分核 $2\int_n^\infty e^{-2(m-n)}(\cdot)\,dm$ に対応し、波数空間では Tustin（双一次）変換として $k \to \infty$ で $-2$ に収束するため短波が減衰する。ただし実軸上 $\mu = 2$ に極を持つため $\mu_+ < 2$ に拘束される。
- **`:pade2` の短波不安定**：線形不安定条件 $V'(\operatorname{Im} D)^2 + a \operatorname{Re} D > 0$ は $(2V' - a)(1 - k^2/12)^2 > a k^2 / 4$ となり、$2V' > a$ では $k \to \infty$ まですべての高波数が $O(1/k^2)$ の弱い正の成長率を持つ。`HANDOFF.md` 結果8 の `dn = 0.125` での初期過渡振動と区間長変化（7台→8.2台）はこのメカニズムと整合する。
- **二次連続モデル論争との接続不足**：Daganzo (1995) の批判（等方圧力・後退・後方からの情報伝播）、Aw & Rascle (2000) / Zhang (2002) の非等方二次モデル、および OVM 由来のオイラー密度モデル Berg, Mason & Woods (2000) との比較・位置づけが未整理。
- **`scripts/verify_continuum_merge.jl` の実装上の弱点**：`segment_lengths`（L22–L35）にヒステリシス帯（`margin`）がなく、短波振動が出やすい `:pade2` に対してノイズ耐性が低い。また初期速度に平衡速度 `V.(h0)` を入れていることも初期過渡波を強めている。

### 2.4 実験比較（Sugiyama et al. 2008 / Nakayama et al. 2016）
- `RESULT_REVIEW_2026-12-04.md` L130–L141 の tanh 点対称性（$h_{\text{混雑}} + h_{\text{空き}} = 2h_0$）による Run(I) 不一致の説明は的確。
- 加えて、Run(I) は $V'(h_0) = \alpha\beta = 1.728\text{ /s}$ であり $a = 1.8\text{ /s}$ に対して $2V'(h_0)/a = 1.92$ と非常に深い不安定域にあるため、$\max(V, 0)$ で負速度を切断してもキンクが選ぶ $(h_J, h_F)$ は実験の2代表点と一致しない。
- 中山ら (2016) の Table D2 の当てはめ式はヒステリシス形状・臨界密度推定のための近似であり、車長 $l = 0$・負速度許容の裸の OVM に直接投入する前提ではない。実車長（3.885 m）または停止車間 $h_{\min}$ と非対称 OV 関数を導入せずに「モデルが再現しない」と述べる際は、「点粒子＋対称 tanh＋固定 $a=1.8$ という簡略 OVM の限界」であることを明記すべき。
- **`two_state_speed` の位相ずれ**：`scripts/measure_wave_speed.jl` L29–L33・`scripts/compare_experiment.jl` L41–L42 は単一点 `argmin(h)` / `argmax(h)` を使うため、プラトーが完全に平らでない $N=22$ では慣性による位相遅れで Fourier 波速とずれる（Run(II) で $-4.978$ 対 $-4.951\text{ m/s}$）。厳密な進行波保存恒等式は $c_{\text{wave}} = \bar{v} - s(L/N)$。

### 2.5 合体時間の指数則（H1, H2, Yang et al. 2016）
- **物理機構と未検証領域**：固定車両 $j$ にとって $z = j + st$ は時間とともに増えるため、前線通過後の速度緩和残響（$e^{-at} = e^{-(a/s)z}$ の尾）が $\mu_- < 0$ で伸び、前方先読み伝播が $\mu_+ > 0$ で伸びる。実施した全条件では $2s^2 > a V'(h_*)$ のため常に $|\mu_-| < \mu_+$（緩和残響が律速）であり、**$\mu_+ < |\mu_-|$（$2s^2 < a V'$）となる領域**や、複素固有値（振動裾）による**束縛状態（multi-jam locking, Carter et al. 2014）**は未検証。
- **H2 回帰の等時間サンプリングバイアス**：`scripts/test_asymmetric_merge.jl` L52–L84 は $\Delta t = 1\text{ s}$ 等間隔で OLS 回帰を行っている。$\tau \propto e^{\kappa d}$ のため $d$ の単位幅あたりの標本数が $e^{\kappa d}$ で増え、`nu=4, jam, m=10`（77,796 点）では上端1台分（$d \in [8.47, 9.47]$）に全標本の約 65% が集中する。結果として $\tau \approx T/2$ 付近（初期過渡の残りやすい上端）の局所傾きに強く引きずられる。$d$ 軸等間隔リサンプリングおよび $\ln(-dd/dt) = -\kappa d + C$ の直接回帰による頑健性確認が必要。
- **Yang et al. (2016) 照合の留保**：$n_0 \mu \approx \ln 10$ の一致は興味深いが、図3の `"Log t_a"` を常用対数と読む解釈は事後的であり、臨界付近2点（$s_{c2} = 0.225, 0.317$）の 4%–8% 乖離（有限サイズ効果・高次補正）の原因解析が残っている。

### 2.6 境界条件・数値解法・アニメーション
- **周期境界と開境界の質的差異**：開境界では対流不安定性と絶対不安定性の区別が生じる（Mitarai & Nakanishi, 2000）が、周期境界では波が自己再突入するため区別が消え、さらに台数保存が渋滞長を拘束する。「長い一様な道路の一部の近似」という記述にはこの留保を追加すべき。
- **積分器の不統一**：本体が 1 次陽的 Euler、`Coarsening.jl` / `Continuum.jl` が 4 次 RK4 と混在している。
- **LWR アニメーションの補間アーティファクト**：`scripts/animate_persistence.jl` と `src/persistence_animation.html` L46 は LWR を 2 s 間隔で固定格子線形補間している。初期衝撃波（$-10.29\text{ m/s}$）は 2 s で約 20.6 m（約10帯分）移動するため、物理的な希薄波による拡散と、補間による二重像・滲みが視覚的に混ざる。

---

## 3. 参考文献・一次資料（書誌補完および追加推奨）

### 既存参照文献の書誌・DOI 補完
- M. Bando et al., *Phys. Rev. E* **51**, 1035–1042 (1995). https://doi.org/10.1103/PhysRevE.51.1035
- M. Bando et al., *J. Phys. I France* **5**, 1389–1399 (1995). https://doi.org/10.1051/jp1:1995206
- T. S. Komatsu & S. Sasa, *Phys. Rev. E* **52**, 5574 (1995). https://doi.org/10.1103/PhysRevE.52.5574 / https://arxiv.org/abs/patt-sol/9506002
- P. Berg, A. Mason & A. Woods, *Phys. Rev. E* **61**, 1056 (2000). https://doi.org/10.1103/PhysRevE.61.1056
- Y. Sugiyama et al., *New J. Phys.* **10**, 033001 (2008). https://doi.org/10.1088/1367-2630/10/3/033001
- G. Orosz, R. E. Wilson & G. Stépán, *Phil. Trans. R. Soc. A* **368**, 4455–4479 (2010). https://doi.org/10.1098/rsta.2010.0084
- S. Tadaki et al., *New J. Phys.* **15**, 103034 (2013). https://doi.org/10.1088/1367-2630/15/10/103034
- **P. Carter et al. (2014)**, *SIAM J. Appl. Math.* **74**(6), 1895–1918. https://doi.org/10.1137/130949427 （`HANDOFF.md` で刊行年未確認だった文献）
- A. Nakayama et al., *New J. Phys.* **18**, 043040 (2016). https://doi.org/10.1088/1367-2630/18/4/043040
- B. Yang, X. Xu, J. Z. F. Pang & C. Monterola, *Phys. Rev. E* **93**, 042212 (2016). https://doi.org/10.1103/PhysRevE.93.042212 / https://arxiv.org/abs/1407.3177
- M. J. Lighthill & G. B. Whitham, *Proc. R. Soc. Lond. A* **229**, 317–345 (1955). https://doi.org/10.1098/rspa.1955.0089
- P. I. Richards, *Oper. Res.* **4**, 42–51 (1956). https://doi.org/10.1287/opre.4.1.42

### 追加すべき重要一次資料
- G. F. Newell (1993), *Transp. Res. B* **27**(4), 281–287（三角形基本図・簡易運動学波理論）. https://doi.org/10.1016/0191-2615(93)90038-C
- C. F. Daganzo (1994), *Transp. Res. B* **28**(4), 269–287（Cell Transmission Model）. https://doi.org/10.1016/0191-2615(94)90002-7
- C. F. Daganzo (1995), *Transp. Res. B* **29**(4), 277–286（二次連続モデルへの批判）. https://doi.org/10.1016/0191-2615(95)00007-Z
- A. Aw & M. Rascle (2000), *SIAM J. Appl. Math.* **60**(3), 916–938（非等方二次モデル ARZ）. https://doi.org/10.1137/S0036139997332099
- H. M. Zhang (2002), *Transp. Res. B* **36**(3), 275–290（非等方二次モデル）. https://doi.org/10.1016/s0191-2615(00)00050-3
- I. Gasser, G. Sirito & B. Werner (2004), *Physica D* **197**, 222–241（遅延なし OVM の Hopf 分岐の超臨界/亜臨界）. https://doi.org/10.1016/j.physd.2004.07.008
- G. Orosz, R. E. Wilson & B. Krauskopf (2004), *Phys. Rev. E* **70**, 026207. https://doi.org/10.1103/PhysRevE.70.026207
- G. Orosz & G. Stépán (2006), *Proc. R. Soc. A* **462**, 2643–2667. https://doi.org/10.1098/rspa.2006.1660
- Y. Igarashi et al. (2001), *Phys. Rev. E* **64**, 047102（OVM の亜臨界分岐と準安定解）. https://doi.org/10.1103/PhysRevE.64.047102
- N. Mitarai & H. Nakanishi (2000), *Phys. Rev. Lett.* **85**, 1766（開境界 OVM の対流不安定性）. https://doi.org/10.1103/PhysRevLett.85.1766
- K. Kawasaki & T. Ohta (1982), *Physica A* **116**, 573–593（キンク相互作用）. https://doi.org/10.1016/0378-4371(82)90178-9
- J. Carr & R. L. Pego (1989), *Comm. Pure Appl. Math.* **42**, 523–576（指数的準安定パターンの厳密理論）. https://doi.org/10.1002/cpa.3160420502
- S.-I. Ei & T. Ohta (1994), *Phys. Rev. E* **50**, 4672–4678（パルス相互作用方程式）. https://doi.org/10.1103/PhysRevE.50.4672
- Y. Igarashi, K. Itoh & K. Nakanishi (1999), *Phys. Rev. Lett.* **83**, 793（OVM の準ソリトン）. https://doi.org/10.1103/PhysRevLett.83.793
- D. Helbing (2001), *Rev. Mod. Phys.* **73**, 1067–1141（交通流物理の総説）. https://doi.org/10.1103/RevModPhys.73.1067

---

## 4. 文書とリポジトリ実態の不一致（`761a7d1` 時点の残存項目）
*(注：当初指摘した未コミット6ファイル・未追跡12ファイルおよび `HANDOFF.md` 冒頭の再構成は `300492d`〜`761a7d1` で解消済み。以下が残存項目。)*
- `RESULT_REVIEW_2026-12-04.md` L146 の既読文献範囲が `docs/source_equations.md` の最新状況とずれている。
- `scripts/reproduce_all.jl` に `visualize_persistence.jl` と `animate_persistence.jl` が未収録。
- `HANDOFF.md` 内のテスト件数記載に古い値（316件）と最新値（348件）が併存している箇所がある。

---

## 5. 研究構成上の所見と優先アクションプラン

### 全体構成の課題
現在リポジトリには (1) 230 m 実験比較・波速・安定性、(2) 800 m OVM 対 LWR 持続比較、(3) Padé 準連続モデル、(4) 非対称 OV 合体時間 H2＋Yang 2016 照合、の 3〜4 テーマが並立しており、発表・論文としての主軸が分散している。最終成果では主軸を1本に絞るべき（独自性が最も強いのは (4)、熱流体力学演習の「離散と連続」の主題に最も直結するのは (2)+(3)）。

### 優先アクション
- **高**：(1) LWR 比較に「OVM 滑らか初期値」と「三角形基本図 / 車長あり凹基本図」を追加し主張を精密化。(2) 共存曲線 ($N \in [16,41]$) 対 スピノーダル曲線 ($N \in [19,30]$) で双安定と Orosz 2010 を整理し、$(25, 4.5)$・$(22, 4.5)$ を RK4 で再確認。(3) `classify_outcome` の固定窓誤判定を対数時間窓等へ修正。
- **中**：(4) H2 の $d$ 軸等間隔リサンプリング・$\ln(-dd/dt)$ 直接回帰による事後検証。(5) `Continuum.jl` を Rosenau 準連続近似として Berg+ (2000)・ARZ モデルと位置づけ整理、`verify_continuum_merge.jl` にヒステリシス帯を追加。(6) LWR アニメーションの保存間隔短縮（2 s → 0.2 s 等）で 20 m 補間ゴーストを解消。(7) `two_state_speed` に加えて厳密恒等式 $\bar{v} - s(L/N)$ を採用。
- **低**：(8) `HANDOFF.md`・`RESULT_REVIEW_2026-12-04.md`・`reproduce_all.jl` の整合性整備。
