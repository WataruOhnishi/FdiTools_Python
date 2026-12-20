> 🇬🇧 English: [Examples_Steps_SISO.md](Examples_Steps_SISO.md)

# FdiTools 3.0 — SISO/SIMO Step examples

単入力ワークフロー（`Examples/Step_1` … `Step_6`）の結果ギャラリーです。
例を実行したあと、`savefigs('<name>')`（または `export_all_figs`）で
`Examples/plot/` 内の画像を再生成できます。あわせて [MIMO Steps](Examples_Steps_MIMO_JP.md)、
[SISO Tutorials](Examples_Tutorials_SISO_JP.md)、[MIMO Tutorial](Examples_Tutorials_MIMO_JP.md) も参照してください。

---

## Step 1 — 励振設計（マルチサイン）
ランダム／Schroeder マルチサインの設計です。時間信号、励振線スペクトル、波高率を示します。
波高率が低い（≈1.4）ほど、エネルギーを励振線へ効率よく集約できます。

![multisine time signal, CF](../Examples/plot/Step_1_ExcitationDesign_01.png)
![multisine variants](../Examples/plot/Step_1_ExcitationDesign_02.png)
![multisine variants](../Examples/plot/Step_1_ExcitationDesign_03.png)
![multisine variants](../Examples/plot/Step_1_ExcitationDesign_04.png)

---

## Step 2 — ノンパラメトリック FRF（周波数応答関数）＋不確かさ
モータベンチに対する周期最尤 FRF（周波数応答関数）（`time2frf_ml`）です。FRF（周波数応答関数）の
標準偏差 `UserData.sG` と 95% 円形信頼区間バンド（`frfconf`）が不確かさを定量化します。
平均する周期数が少ないほどバンドは広がります。

![measured periods / transient removal](../Examples/plot/Step_2_NonparametricFRF_01.png)
![motor-side FRF](../Examples/plot/Step_2_NonparametricFRF_02.png)
![load-side FRF with σ_G](../Examples/plot/Step_2_NonparametricFRF_03.png)
*負荷側 FRF（周波数応答関数）と FRF 標準偏差 σ_G（信号より ≈40–60 dB 下）。*

![motor-side FRF with 95% confidence band](../Examples/plot/Step_2_NonparametricFRF_04.png)
![3-period FRF: wider band](../Examples/plot/Step_2_NonparametricFRF_05.png)
*周期がわずか 3 つの場合、反共振点で 95% バンドが目に見えて広がります。*

---

## Step 3 — 局所多項式法 (LPM)：熱炉
ヒータ→温度（低域通過、時定数は数時間）。冷えた状態から始めると長い熱的過渡が生じます。
LPM は非励振線からこの過渡をモデル化するため、**短い**記録でも整定を待たずに低バイアスな
FRF（周波数応答関数）が得られます。一方、古典的な ML は過渡を残したままだとバイアスを生じます。

**LPM が大きな過渡を除去する仕組み** — 時間領域では、冷間始動の過渡（0→150 °C）が
小さな励振リプルを覆い隠してしまいます。しかし P 周期 DFT では、過渡は*滑らかな*スペクトル寄与であり、
すべてのビンに存在します。したがって励振線の間にある非励振ビンには過渡だけが現れます。
そこで低次多項式をこれにあてはめ、各励振線で差し引きます
（`Y0 = Y(K) − t0`、`Ĝ = Y0/U(K)`）：

![LPM principle: removing a large transient](img/lpm_principle.svg)

**シミュレーションでの実例**（`Examples/lpm_explained.m` を実行）。記号：

- **N** = 1 周期あたりのサンプル数（`N = fs/df`；ここでは 200）、
- **P** = LPM 記録に含まれる周期数（ここで使う最初の `nL = 4` 周期なので
  `P = 4`）、
- 解析はそのブロック全体に対する**1 回の PN 点 DFT**（`PN = P·N = 800`
  点）であり、周期ごとの変換では*ない*。PN グリッド上では励振線が
  **P 番目ごと**のビンに位置し、その間にある `P−1` 個のビンは過渡のみを担います。

複素平面パネル（右下）は、ある 1 つの励振線 *K* における様子を示します。
非励振の隣接点（ビン `K±m`）が滑らかな過渡をなぞり、多項式が *K* での過渡 `t0` を与え、
`Y0 = Y(K) − t0` が復元された信号です（`Ĝ = Y0/U(K)`）。

![LPM on the thermal simulation: time, PN-DFT, and the local fit in the complex plane](img/lpm_explained.png)

![experiment: long transient + ripple, shaded periods](../Examples/plot/Step_3_NonparametricFRF_LPM_thermal_01.png)
![Furnace FRF: LPM vs ML](../Examples/plot/Step_3_NonparametricFRF_LPM_thermal_02.png)
![FRF error and fit](../Examples/plot/Step_3_NonparametricFRF_LPM_thermal_03.png)

```
FRF fit vs true plant
LPM (first 4 periods, transient)   :  99.3 %
ML  (settled, last 3 periods)      :  46.7 %
ML  (first periods, transient kept): -589.5 %
```

## Step 3 — 局所多項式法 (LPM)：位置決めステージ
力→速度のベンチマークです。静止状態から始めると、減衰の小さい共振が鳴り続けます。
LPM は初期（過渡）周期から FRF（周波数応答関数）を復元し、整定後の周期に対する ML と
同等の品質を達成します。過渡を残したままの ML よりもはるかに優れています。

![experiment: start-up ringing, shaded periods](../Examples/plot/Step_3_NonparametricFRF_LPM_positioning_01.png)
![Stage FRF: LPM vs ML](../Examples/plot/Step_3_NonparametricFRF_LPM_positioning_02.png)
![FRF error and fit](../Examples/plot/Step_3_NonparametricFRF_LPM_positioning_03.png)

```
FRF fit vs true plant
LPM (first 3 periods, transient)   :  99.5 %
ML  (settled, last 2 periods)      : 100.0 %
ML  (first periods, transient kept):  87.4 %
```

---

## Step 4 — 非線形ひずみの検出
奇-奇ランダム位相マルチサインです。出力スペクトルは線形寄与、偶／奇の非線形ひずみ、
そして雑音フロアに分離されます。ここでは、ひずみは線形応答より十分に下に位置しています。

![even/odd nonlinear distortions vs noise](../Examples/plot/Step_4_NonlinearDistortions_01.png)

---

## Step 5 — パラメトリック推定
決定論的（WLS/NLS/LS）および確率論的（MLE/BTLS/GTLS）な単一分母推定器を FRF（周波数応答関数）に
あてはめます。不確かさ `sG` が達成可能なフィットの限界を与えます。

![deterministic estimators](../Examples/plot/Step_5_ParametricEstimation_01.png)
![stochastic estimators](../Examples/plot/Step_5_ParametricEstimation_02.png)

---

## Step 6 — モデル選択と検証
3 つの検定が 2 つの問いに答えます。すなわち**どの推定器が最良か**、そして
**残差は測定雑音まで下がっているか**です。対象は 2 慣性モータベンチ（共振 1 つ、出力 2 つ θ_m, θ_l）で、
6 つの推定器（gtls / ls / wls / nls / ml / btls）で 4 次モデルをあてはめます。

| 検定 | 確認する内容 | 基準 |
|---|---|---|
| 1 — 残差白色性 | 残差の**形状**（相関） | 白色残差の 50 %／95 % 限界 |
| 2 — 残差コスト | 残差の**水準**（雑音まで下がっているか？） | 雑音だけのときの最尤コストの 95 % 区間、E[V] ≈ (M−1)/(M−2)·(F − n_θ/2) |
| 3 — χ² モデリング誤差 | 周波数ごとのモデル誤差と**測定不確かさ** | FRF の不確かさ σ_Ĝ から求めた 95 % 限界 |

**結果を一文で言えば：線形モデルとしては十分です（誤差は FRF より約 19 dB、すなわち約 11 % 下）。
しかし残差は雑音ではなく非線形ひずみが支配的で、3 つの検定はすべてのモデルを棄却します。**
雑音の少ない測定ではこうなります。検定はモデル誤差を*雑音*と比べるもので、この測定の FRF の
S/N は 35〜44 dB（M = 19 周期）あります。

### 要となる図 — FRF、モデル誤差、測定不確かさ
![FRF, model error and uncertainty](../Examples/plot/Step_6_SelectionValidation_05.png)

ML モデルについて、モデル誤差 `|Ĝ − G_ML|`（赤）は 2 出力とも **FRF より約 19 dB 下**にあり、
σ_Ĝ（破線）より **約 25 dB（θ_m）／16 dB（θ_l）上**にあります。モデルは FRF によく沿っていますが、
残ったものは雑音よりはるかに大きい、ということです。（Pintelon & Schoukens 2012 の Fig. 11-8 も同じ状況で、
「見た目にはよく合う」モデルのコストが 4964.8、期待値は 95.5 です。）

**なぜ雑音ではないのか。** 雑音分散は、周期励振の周期間のばらつきから推定します。
非線形ひずみ（およびエンコーダの量子化、摩擦、コギング）は毎周期同じ形で繰り返すので、
その分散には入らず、「モデル誤差」の側に残ります。Step 4 では、同じベンチで奇数次・偶数次のひずみが
雑音より 20〜30 dB 上にあります。

**残差の内訳。** このデータで 3 つのことを確かめました。

- *雑音の水準は正しい。* 周期ごとの FRF から直接計算し直しても同じ値になります（FRF の再現性は 0.6 %／1.8 %）。
  前半の周期と後半の周期で求めた FRF の差は、予測した標準偏差の 1.15／1.33 倍です（雑音だけなら 1.18）。
- *FRF そのものがざらついている。* モデルを使わずに、隣り合う線での FRF の 3 階差分を見ると、
  雑音から許される値より**約 15 dB 上**にあります（共振の近くを除く）。この線ごとのさざ波は毎周期繰り返し、
  どんな有理モデルでも追えません。これが非線形ひずみと見ている部分で、これだけでコストは雑音だけの値の
  約 40 倍になります。
- *残りは 4 次モデルの構造による、なめらかなモデル誤差。* 別の推定器（`tfest`、重み 1/σ_Ĝ）で同じ構造を
  あてはめると、`mlfdi` と同じ誤差（FRF より 19〜20 dB 下）になります。より豊かなモデル（4/4 から 10/10）にすると
  FRF より ≈30 dB（θ_m）、22〜24 dB（θ_l）下まで下がりますが、コストは雑音だけの値の約 100 倍のままです。

（ざらつきが非線形ひずみだという点は Step 4 との一致に基づくもので、Step 6 のデータそのもので
ひずみを分離したわけではありません。）

### 検定 1 — 残差白色性（出力ごとに 1 図）
正規化した残差の自己相関を、ラグに対して対数軸で描きます。**実線の黒 = 95 %** 限界、**破線 = 50 %** 限界で、
タイトルには各限界を超えるラグの割合が出ます。雑音だけの残差なら、限界を超えるのはそれぞれ ≈5 %／50 % で、
ラグ 0 の値は ≈1 です。ここでは、どの推定器も**すべてのラグ（100 %）**で限界の 2〜4 桁上にあります。
ls と gtls はラグ 0 の周りに強い構造（なめらかな系統誤差）があり、wls / nls / ml / btls の相関はより平坦です。

![residual whiteness, output θ_m](../Examples/plot/Step_6_SelectionValidation_01.png)
![residual whiteness, output θ_l](../Examples/plot/Step_6_SelectionValidation_02.png)

### 検定 2 — 残差コスト（推定器の比較）
推定器ごとに 1 組のバー（青 = H₁₁ iq→θ_m、赤 = H₁₂ iq→θ_l）を対数軸で描きます。**破線は、残差が雑音だけの
ときの最尤コストの 95 % 区間**です（F = 240、M = 19 で ≈216〜285）。

- **ls / gtls：≈2·10⁶** — ほかより 10〜20 倍悪い（大きなバイアス）。
- **wls → nls → btls → ml：1.6·10⁵ → 1.0·10⁵**（H₁₁） — 推定器の順位ははっきり見え、btls と ml が最小です（合計のコストは ml が最小で、このコストを最小化する推定器として当然の結果です）。
- **どれも区間の 200〜10 000 倍上**にあり、雑音の水準には届きません。

![estimator selection: residual cost](../Examples/plot/Step_6_SelectionValidation_03.png)

### 検定 3 — χ² モデリング誤差 vs 測定不確かさ
周波数ごとに、モデリング誤差の二乗 `|G_model − Ĝ|²`（色付き）を、残差が雑音だけのときの 95 % 限界
（**黒**、= χ²₀.₉₅(2)·sCR²）と比べます。黒線**より下** ⇒ 誤差は測定雑音に埋もれている、
黒線**より上** ⇒ その周波数に系統的な誤差がある、を意味します。ここでは θ_m は全帯域で限界の 2〜3 桁上、
θ_l は ≈150 Hz より上でようやく限界に近づきます。

![χ² modeling error vs its 95 % bound](../Examples/plot/Step_6_SelectionValidation_04.png)

### 黒線は何か（そして何でないか）
黒線は**ノンパラメトリック FRF の不確かさ** σ_Ĝ（= √2·sCR）を 95 % 限界に換算したもので、
モデル誤差を判定する測定のフロアです。パラメータの Cramér–Rao 限界（`Cov(θ̂) ⪰ Fi⁻¹`、`cr_rao`）ではなく、
残差でもありません。検定 2 の破線の区間はこれとは*別の*フロア、すなわち期待残差コストです。

### 結論
- **最良の推定器：btls / ml**（コストが最小）。**ls / gtls は避ける**（コストが 10〜20 倍で、残差に構造がある）。
- **線形モデルとしては十分**：誤差は FRF より ≈19 dB 下です。
- **残差は雑音ではない**：残差が測定不確かさより 16〜25 dB 上にあるため、3 つの検定はすべてのモデルを棄却します。
  その一部は、より豊かなモデルで除けるなめらかなモデル誤差です（FRF より ≈30 dB 下まで）。残りは雑音より
  約 15 dB 上の線ごとのさざ波で、線形モデルでは追えず、Step 4 の非線形ひずみと整合します。
- **次の一手**：ランダム位相の実現を複数回測ってひずみを定量化し（`time2bla`、Step_MIMO4）、
  *全分散*（雑音 + 非線形ひずみ）を重みに使います。そうすれば、線形モデルが実際に到達できる水準に対して検定できます。
- **役割**：検定 1 = 形状（白色性）、検定 2 = 水準（雑音まで下がっているか？）、検定 3 = 周波数ごと。
