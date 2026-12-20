# FdiTools 3.0 — SISO/SIMO Step examples

> 🇯🇵 日本語版: [Examples_Steps_SISO_JP.md](Examples_Steps_SISO_JP.md)

Result gallery for the single-input workflow (`Examples/Step_1` … `Step_6`).
Run an example, then `savefigs('<name>')` (or `export_all_figs`) to regenerate the
images in `Examples/plot/`. See also [MIMO Steps](Examples_Steps_MIMO.md),
[SISO Tutorials](Examples_Tutorials_SISO.md), [MIMO Tutorial](Examples_Tutorials_MIMO.md).

---

## Step 1 — Excitation design (multisine)
Random/Schroeder multisine design: time signal, excited-line spectrum and crest
factor. Low crest factor (≈1.4) packs energy efficiently into the excited lines.

![multisine time signal, CF](../Examples/plot/Step_1_ExcitationDesign_01.png)
![multisine variants](../Examples/plot/Step_1_ExcitationDesign_02.png)
![multisine variants](../Examples/plot/Step_1_ExcitationDesign_03.png)
![multisine variants](../Examples/plot/Step_1_ExcitationDesign_04.png)

---

## Step 2 — Non-parametric FRF + uncertainty
Periodic maximum-likelihood FRF (`time2frf_ml`) on the motor bench. The FRF
standard deviation `UserData.sG` and the 95% circular confidence band
(`frfconf`) quantify the uncertainty; with fewer averaged periods the band
widens.

![measured periods / transient removal](../Examples/plot/Step_2_NonparametricFRF_01.png)
![motor-side FRF](../Examples/plot/Step_2_NonparametricFRF_02.png)
![load-side FRF with σ_G](../Examples/plot/Step_2_NonparametricFRF_03.png)
*Load-side FRF with the FRF standard deviation σ_G (≈40–60 dB below the signal).*

![motor-side FRF with 95% confidence band](../Examples/plot/Step_2_NonparametricFRF_04.png)
![3-period FRF: wider band](../Examples/plot/Step_2_NonparametricFRF_05.png)
*With only 3 periods the 95% band visibly widens at the anti-resonance.*

---

## Step 3 — Local Polynomial Method (LPM): thermal furnace
Heater→temperature (low-pass, time-constant of hours). Starting cold gives a
long thermal transient; the LPM models it from the non-excited lines, so a
**short** record gives a low-bias FRF without waiting for settling — while the
classical ML is biased if the transient is kept.

**How LPM removes the large transient** — in the time domain the cold-start
transient (0→150 °C) dwarfs the small excitation ripple. But in the P-period DFT
the transient is a *smooth* spectral contribution, present at every bin; the
non-excited bins between the excited lines therefore show the transient alone. A
low-order polynomial fits it there and is subtracted at each excited line
(`Y0 = Y(K) − t0`, `Ĝ = Y0/U(K)`):

![LPM principle: removing a large transient](img/lpm_principle.svg)

**Worked example on the simulation** (run `Examples/lpm_explained.m`). Notation:

- **N** = samples per period (`N = fs/df`; here 200),
- **P** = number of periods in the LPM record (the first `nL = 4` periods used
  here, so `P = 4`),
- the analysis is **one PN-point DFT** over that whole block (`PN = P·N = 800`
  points) — *not* a period-by-period transform. On the PN grid the excited
  lines sit on every **P-th** bin; the `P−1` bins between them carry the
  transient only.

The complex-plane panel (bottom-right) shows, at one excited line *K*: the
non-excited neighbours (bins `K±m`) trace the smooth transient, the polynomial
gives the transient `t0` at *K*, and `Y0 = Y(K) − t0` is the recovered signal
(`Ĝ = Y0/U(K)`).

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

## Step 3 — Local Polynomial Method (LPM): positioning stage
Force→velocity benchmark. From rest the lightly-damped resonances ring; the LPM
recovers the FRF from the early (transient) periods at a quality comparable to
ML on the settled periods, and far better than ML with the transient kept.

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

## Step 4 — Nonlinear distortion detection
Odd-odd random-phase multisine: the output spectrum is split into the linear
contribution and the even/odd nonlinear distortions and the noise floor. Here
the distortions sit well below the linear response.

![even/odd nonlinear distortions vs noise](../Examples/plot/Step_4_NonlinearDistortions_01.png)

---

## Step 5 — Parametric estimation
Deterministic (WLS/NLS/LS) and stochastic (MLE/BTLS/GTLS) single-denominator
estimators fitted to the FRF; the uncertainty `sG` bounds the achievable fit.

![deterministic estimators](../Examples/plot/Step_5_ParametricEstimation_01.png)
![stochastic estimators](../Examples/plot/Step_5_ParametricEstimation_02.png)

---

## Step 6 — Model selection & validation
Three tests answer two questions: **which estimator is best** and **is the
residual down to the measurement noise?** The plant is the 2-inertia motor bench
(one resonance; two outputs θ_m, θ_l), fitted by six estimators
(gtls / ls / wls / nls / ml / btls) with a 4th-order model.

| test | what it checks | yardstick |
|---|---|---|
| 1 — residual whiteness | the **shape** (correlation) of the residual | 50 % / 95 % bounds of a white residual |
| 2 — residual cost | the **level** of the residual (down to the noise?) | 95 % interval of the ML cost for noise only, E[V] ≈ (M−1)/(M−2)·(F − n_θ/2) |
| 3 — χ² modeling error | model error per frequency vs the **measurement uncertainty** | 95 % bound from the FRF uncertainty σ_Ĝ |

**Result in one sentence: the linear model is adequate as a linear model (its
error is about 19 dB, i.e. ≈ 11 %, below the FRF), but the residual is not
noise — it is dominated by nonlinear distortions, so all three tests reject
every model.** This is what a low-noise measurement looks like: the tests
compare the model error with the *noise*, and here the FRF is measured with a
signal-to-noise ratio of 35–44 dB (M = 19 periods).

### The key figure — FRF, model error and measurement uncertainty
![FRF, model error and uncertainty](../Examples/plot/Step_6_SelectionValidation_05.png)

For the ML model: the model error `|Ĝ − G_ML|` (red) lies about **19 dB below
the FRF** on both outputs, and about **25 dB (θ_m) / 16 dB (θ_l) above σ_Ĝ**
(dashed). The model follows the FRF well, yet what is left over is far larger
than the noise. (Compare Fig. 11-8 of Pintelon & Schoukens 2012, where a model
that "looks good" has a cost of 4964.8 against an expected 95.5.)

**Why it is not noise.** The noise variance is estimated from the scatter
between the periods of the periodic excitation. Nonlinear distortions (and
encoder quantization, friction, cogging) repeat identically in every period, so
they are *not* in that variance and end up on the "model error" side. Step 4
shows the same bench with odd and even distortions 20–30 dB above the noise
level.

**How much of the residual is which.** Three checks on this data set:

- *The noise level is right.* Recomputed directly from the per-period FRFs it
  is the same (FRF repeatable to 0.6 % / 1.8 %), and the FRFs of the first and
  the second half of the periods differ by 1.15 / 1.33 times the predicted
  standard deviation (1.18 expected for noise only).
- *The FRF itself is rough.* Without any model, the third difference of the FRF
  over neighbouring lines is about **15 dB above** what the noise allows (away
  from the resonance). This line-to-line ripple repeats in every period, and no
  rational model can follow it: it is the part attributed to nonlinear
  distortion. It alone keeps the cost at roughly 40 times its noise-only value.
- *The rest is smooth model error of the 4th-order structure.* An independent
  fit (`tfest`, weighted by 1/σ_Ĝ) with the same structure gives the same error
  as `mlfdi` (19–20 dB below the FRF). Richer models (4/4 up to 10/10) bring it
  to ≈ 30 dB (θ_m) and 22–24 dB (θ_l) below the FRF, but the cost stays about
  100 times above its noise-only value.

(The attribution of the rough part to nonlinear distortion rests on the
agreement with Step 4; the distortions are not separated on the Step 6 data
itself.)

### Test 1 — residual whiteness (one figure per output)
Autocorrelation of the normalised residual vs lag, on a logarithmic axis;
**solid black = 95 %** bound, **dashed = 50 %** bound; the title reports the
percentage of lags above each bound. A residual that is only noise exceeds the
bounds at ≈ 5 % / 50 % of the lags and has a lag-0 value of ≈ 1. Here every
estimator is 2–4 decades above the bounds at **100 % of the lags**. ls and gtls
also show a strong structure around lag 0 (a systematic, smooth model error);
for wls / nls / ml / btls the correlation is flatter.

![residual whiteness, output θ_m](../Examples/plot/Step_6_SelectionValidation_01.png)
![residual whiteness, output θ_l](../Examples/plot/Step_6_SelectionValidation_02.png)

### Test 2 — residual cost (estimator comparison)
One pair of bars per estimator (blue = H₁₁ iq→θ_m, red = H₁₂ iq→θ_l) on a
logarithmic axis; the **dashed lines are the 95 % interval** the ML cost would
have if the residual were noise only (≈ 216–285 for F = 240, M = 19).

- **ls / gtls: ≈ 2·10⁶** — a factor 10–20 worse than the others (large bias).
- **wls → nls → btls → ml: 1.6·10⁵ → 1.0·10⁵** (H₁₁) — the ranking of the
  estimators is still clear, btls and ml lowest (ml has the lowest total cost,
  as it should: it minimises this cost).
- **All of them are 200–10 000 times above the interval**: none reaches the
  noise level.

![estimator selection: residual cost](../Examples/plot/Step_6_SelectionValidation_03.png)

### Test 3 — χ² modeling error vs the measurement uncertainty
Per frequency, the squared modeling error `|G_model − Ĝ|²` (coloured) against
its 95 % bound for a noise-only residual (**black**, = χ²₀.₉₅(2)·sCR²).
**Below** the black line ⇒ the error is buried in the measurement noise;
**above** ⇒ a systematic error at that frequency. Here the errors are 2–3
decades above the bound over the whole band for θ_m, and approach it only above
≈ 150 Hz for θ_l.

![χ² modeling error vs its 95 % bound](../Examples/plot/Step_6_SelectionValidation_04.png)

### What the black line is (and is not)
It is the **non-parametric FRF uncertainty** σ_Ĝ (= √2·sCR) scaled to a 95 %
bound — the measurement floor against which the model error is judged. It is not
the Cramér–Rao bound of the parameters (`Cov(θ̂) ⪰ Fi⁻¹`, see `cr_rao`), and it
is not the residual. The dashed interval in Test 2 is a *different* floor: the
expected residual cost.

### Bottom line
- **Best estimators: btls / ml** (lowest cost). **Avoid ls / gtls** (cost 10–20
  times larger, structured residual).
- **The model is adequate as a linear model**: its error is ≈ 19 dB below the
  FRF.
- **The residual is not noise**: all three tests reject every model, because the
  residual is 16–25 dB above the measurement uncertainty. Part of it is smooth
  model error that a richer model removes (down to ≈ 30 dB below the FRF); the
  rest is a line-to-line ripple about 15 dB above the noise that no linear
  model can follow, consistent with the nonlinear distortions of Step 4.
- **What to do next**: quantify the distortions with several random-phase
  realizations (`time2bla`, Step_MIMO4) and use the *total* variance (noise +
  nonlinear distortion) as the weighting; the tests are then made against the
  level that a linear model can actually reach.
- **Roles**: Test 1 = shape (whiteness), Test 2 = level (down to the noise?),
  Test 3 = per frequency.
