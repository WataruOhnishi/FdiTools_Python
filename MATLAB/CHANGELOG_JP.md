> 🇬🇧 English: [CHANGELOG.md](CHANGELOG.md)

# 変更履歴 (Changelog)

FdiTools の主な変更点をまとめます。書式は
[Keep a Changelog](https://keepachangelog.com/) に準拠し、
バージョンは [セマンティック バージョニング](https://semver.org/) に従います。

## [3.1.0] - 2026-12-20

Pintelon & Schoukens (2012) と照らして見つかった不具合の修正です。
結果が変わるものには **（結果が変わる）** を付けています。

### 修正 (Fixed)
- `gtlsfdi`、`btlsfdi`：列の共分散の平方根がコレスキー分解になっていませんでした（`try chol(A)` の変数が未定義）。そのため GTLS の評価関数の最小点を返していませんでした。離散時間モデルでも正しい列の共分散を使い、MIMO の分子の列の位置も直しました。**（結果が変わる）**
- `chi2test`：限界を「χ²(2) の 95% 点 × `sCR^2`」にしました（以前は 99.5% 点 × `sCR/2`）。`residtest`：残差を `sqrt(2)*sCR` で正規化します。どちらも `sCR` は `time2frf_ml` が返す値（実部・虚部ごとの標準偏差）です。**（結果が変わる）**
- `costtest`：`relax = 1` のコストを `mlfdi` が表示する最尤コストに合わせ、区間を `(M-1)/(M-2)*(F-ntheta/2)` ± 2σ にしました。離散時間モデルは単位円上で評価します。**（結果が変わる）**
- `time2frf_ml`（MIMO、iodata）：`sG` を複素数全体の標準偏差にし（以前は成分ごとの値で、SISO の 1/√2）、入力雑音と入出力の相関も含めました。これにより `time2bla`（iodata）が線形系で非線形ひずみを報告しなくなります。**（結果が変わる）**
- `time2frf_ml`（行列版）：odd・odd-odd マルチサインでも励振線だけを返します（準対数格子と同じ）。`FRFn` を 1/2 にし、周期平均スペクトルの雑音レベルに合わせました。**（結果が変わる）**
- `time2nld`：`Yn` を 1/2 にしました（同じ理由で 6 dB 過大でした）。帯域内の線数が 4 の倍数でなくても動きます。
- `time2bla`（行列版）：全分散が雑音分散より小さいとき、非線形ひずみの標準偏差を 0 にします（以前は差の絶対値）。9 番目の出力で `sCR` を返します。
- `multisine`：`'odd'`・`'odd-odd'` は `fl` によらず高調波 2k+1・4k+1 を励振します。グローバルの乱数列を書き換えなくなりました。
- `mlfdi`：入力が 2 つ以上のときの添字エラー（`Y(:,h)` → `Y(:,o)`）。
- `lsfdi`、`wlsfdi`、`nlsfdi`、`mlfdi`、`gtlsfdi`、`btlsfdi`：`cORd = 'd'` のとき `Ts = 1/fs` の離散時間モデルを返します（以前は z 領域の係数を持つ連続時間モデル）。`ba2hm` は 5 番目の引数で `Ts` を受け取り、Signal Processing Toolbox が不要になりました。
- `time2frf_lpm`：任意励振のモードが既定値で動きます（窓の半幅は `order+3`）。周期モードは、窓の半幅や次数を下げるときに警告を出します（以前はエラー、または黙って変更）。MIMO で自由度が残らないとき、分散を 0 でなく NaN にします。
- `time2frf_h1`：`fl`、`fh` は `df` によらず Hz です。`time2frf_log`：コヒーレンスを全ブロックから計算します。
- `time2bla`（行列版）：実現の数が 1 周期の点数より多いとき、データを黙って転置しなくなりました（1 列が 1 実現）。
- `time2bla`（iodata）：SISO／SIMO（1 実現が 1 実験）で全周波数が NaN になっていたのを直し、行列版と一致するようにしました。1 実現あたりの確率的な非線形ひずみの標準偏差 `sG_s`（`sqrt(M)*sG_nl`）を追加しました。
- `multisine`：離散時間の `Hampl` を単位円上で評価します。多入力の `frd` の `Hampl` は入力ごとの応答を使います。
- `time2frf_lpm`（任意励振）：ナイキスト線を推定せず、隣接線としても使わなくなりました（1 .. N/2-1 の線）。これまでは最後の `halfwidth` 本がPintelon による参照実装 `ArbLocalPolyAnal` と違っていました（テストで最大 30 %）。全線で 4e-15 まで一致します。**（結果が変わる）**
- `mlfdi`：分子の次数が最大より小さい伝達関数（分子の次数が違う SIMO）で、分子のヤコビ行列が周波数変数の誤ったべきを使っていました。反復が収束せず（500 回、コストは BTLS より上）、修正後は約 10 回でより低いコストに収束します。**（結果が変わる）**

### 追加 (Added)
- **パラメトリック推定の周波数正規化。** `lsfdi`、`wlsfdi`、`nlsfdi`、`mlfdi`、`gtlsfdi`、`btlsfdi` は、連続時間モデルを `s/ws`（`ws = 2*pi*sqrt(fmin*fmax)`）で同定し、零点・極・ゲインの形で `s` に戻します。低次の結果は変わりません（1e-9 以下）。10〜2000 Hz の 8 次モデルは、これまで LS/WLS/NLS/ML が破綻していましたが（FRF の相対誤差が約 1）、雑音の水準まで当てはまるようになりました。
- `lsfdi`、`mlfdi`、`gtlsfdi`、`btlsfdi` は、入力が 2 つ以上のデータに警告（`FdiTools:multiInput`）を出します。これらは（入力, 出力）の組ごとに当てはめるので、同時に励振した入力では正しくありません。MIMO には FRF を使う推定器か `frf2modal` を使ってください。
- `multisine`：`options.seed`（整数または `'shuffle'`）で、独立なランダム位相の実現を作れます。`options.Fa`、`.W`、`.H` をクレストファクタの圧縮に渡します。`seed` を指定しなければ信号は v3.0 と同じです。

### 削除 (Removed)
- `ssfdi`（部分空間同定、作業中の表示つき）：ツールボックスの範囲外のため削除しました。

### このリリースで確認したもの
- `multisine` の `H`／`W`（入出力のクレストファクタ圧縮。共振系で出力のクレストファクタ 3.1 → 1.4）と、多入力の `frd` の `Hampl`。自由度がない MIMO の LPM の分散が NaN になること。
- `Tutorial_3_nonlinear_out`（Simulink）が動くこと。図を作り直しました。

### ドキュメント
- `cr_rao`（成分ごとの分散を渡す、返すのは Fisher 情報行列）、`t2f`（ゼロ詰め、スケール）、`prbs`（引数の順）、`time2frf_log` のヘルプ。

## [3.0.1] - 2026-06-18

### 変更 (Changed)
- `bode_fdi` の `'style','band'` が、複素信頼円を**ゲイン軸と位相軸の両方**に陰影表示するようになりました（位相の半幅 `±asin(r/|G|)`、円が原点に達すると `±180°` 全域）。
- `residtest` は残差の自己相関を `xcorr` ではなく FFT で計算するようになり、検証ステップで Signal Processing Toolbox が不要になりました。
- `fdicohere` を書き直し、周期（アンサンブル）コヒーレンスを周期ごとの DFT から計算するようにしました（Signal Processing Toolbox 不要）。`fdicohere(Pest)`（`time2frf_ml` が保存した時系列を使用）または `fdicohere(Pest, dat)`（iodata `dat` を使用）で呼び出せます。

### 後方互換 (v2.1.1, SISO/SIMO)
- `UserData.sGhat` を `UserData.sG` の**非推奨エイリアス**として残しました。
- `bode_fdi(data, noise, option)`（旧来の位置引数／構造体形式）も引き続き受理し、name-value オプションへ変換します。その際 `FdiTools:deprecated` 警告を表示します。`warning('off','FdiTools:deprecated')` で抑制できます。

### ツールボックス (Toolboxes)
- 必須：MATLAB、Control System Toolbox。
- 任意：System Identification Toolbox（`iodata` ↔ `iddata`）、Signal Processing Toolbox（旧来の窓付き推定器と `Tutorial_1` のみ）。

## [3.0.0] - 2026-06-15

オリジナルの FdiTools（v1–v2.1.1）を継承するメジャーアップグレード。

### 追加 (Added)
- `iodata` — System Identification Toolbox なしで動作する、`iddata` 互換の時間領域コンテナ。
- 局所多項式法 (`time2frf_lpm`)：periodic / broadband モード。短く過渡で汚れた記録から FRF を同定。
- MIMO FRF (`time2frf_ml`)：直交多重実験およびジッパー単一実験のマルチサイン。
- ロバスト BLA (`time2bla`)：測定雑音と非線形ひずみを分離。
- `bode_fdi` を再設計（name-value API）＋ `frfconf`：不確かさ付き FRF Bode 線図と、閉形式の信頼区間（Statistics Toolbox 不要）。

### 変更 (Changed)
- FRF 標準偏差のフィールドを `UserData.sGhat` → `UserData.sG` に改名（PS2012 式 2-38）。下記の移行メモを参照。
- `bode_fdi` を位置引数／構造体形式から name-value オプションへ変更。
- MIMO FRF 推定は `iodata` 経由になりました：`time2frf_ml(dat)`。

---

## v2.1.1 から v3.0 への移行

### そのまま動くもの (SISO/SIMO)
以下の v2.1.1 の呼び出しは、シグネチャ・挙動とも変わりません。

| 呼び出し | 備考 |
|---|---|
| `Pest = time2frf_ml(x, y, ms)` | 引き続き `frd` を返す |
| `[y, time] = pretreat(x, nrofs, fs, nroft, trend)` | 行列形式を維持 |
| `ms = multisine(harm, Hampl, options)` | 変更なし |
| `nlsfdi(Pest, FRF_W, n, mh, ml, …)` / `mlfdi(Pest, …)` | 変更なし |
| `btlsfdi(Pest, n, mh, ml, relax, iter, max_err, cORd)` | 変更なし |
| `Pest.freq`, `Pest.resp` | `frd` のプロパティ（`Frequency`/`ResponseData`） |

### 変わった点（と更新方法）

**1. FRF 標準偏差のフィールド**

```matlab
% v2.1.1
sg = Pest.UserData.sGhat;
% v3.0（推奨）
sg = Pest.UserData.sG;
```
`sGhat` は非推奨エイリアスとして残してあるので旧コードも動きます。ただし素の struct フィールドのため、**読み取り時に警告は出ません**。`sG` への移行を推奨します。

**2. Bode 線図 (`bode_fdi`)**

```matlab
% v2.1.1
option.pmin = -180; option.pmax = 180; option.title = 'G';
bode_fdi({Pest}, [freq, noise], option);

% v3.0
bode_fdi(Pest, 'unc', 'sG', 'style', 'band', ...
         'pmin', -180, 'pmax', 180, 'title', 'G');
```
旧形式も引き続き受理されます（`FdiTools:deprecated` 警告付き）。新機能：`'unc'` で不確かさの源（`'sG'`, `'sCR'`, `'FRFn'`, または明示的な `[freq mag]`）を選択でき、`'style','band'` は信頼円をゲインと位相の両方に陰影表示します。

**3. MIMO**

MIMO FRF 推定は `iodata` を使うようになりました。

```matlab
dat  = iodata(output, input, 1/fs, 'Period', nrofs, 'UserData', struct('ms', ms));
Pest = time2frf_ml(dat);     % 直交（多重実験）またはジッパー
```

### 非推奨ポリシー
非推奨の SISO/SIMO エイリアス（`UserData.sGhat`、`bode_fdi` の位置引数／構造体形式）は互換のために残していますが、将来のメジャーバージョンで削除される可能性があります。新規コードでは `UserData.sG` と name-value 形式の `bode_fdi` を使用してください。
