# Changelog

All notable changes to FdiTools are documented here.
The format is based on [Keep a Changelog](https://keepachangelog.com/),
and the project follows [Semantic Versioning](https://semver.org/).

> 🇯🇵 日本語版: [CHANGELOG_JP.md](CHANGELOG_JP.md)

## [3.1.0] - 2026-12-20

Fixes found while checking the toolbox against Pintelon & Schoukens (2012).
Results that change are marked **(changes results)**.

### Fixed
- `gtlsfdi`, `btlsfdi`: the square root of the column covariance was never the
  Cholesky factor (`try chol(A)` used an undefined variable), so the GTLS
  estimate was not the minimiser of the GTLS cost. The column covariance is now
  valid for discrete-time models too, and the MIMO numerator columns are placed
  correctly. **(changes results)**
- `chi2test`: the bound is now the 95 % point of chi^2(2) times `sCR^2`
  (it was the 99.5 % point times `sCR/2`). `residtest`: the residual is
  normalised by `sqrt(2)*sCR`. Both take `sCR` as returned by `time2frf_ml`
  (per-component std). **(changes results)**
- `costtest`: for `relax = 1` the cost is the maximum-likelihood cost printed by
  `mlfdi`, and the interval is `(M-1)/(M-2)*(F-ntheta/2)` +/- 2 std. Discrete-time
  models are evaluated on the unit circle. **(changes results)**
- `time2frf_ml` (MIMO, iodata): `sG` is the full complex std (it was the
  per-component value, 1/sqrt(2) of the SISO convention) and includes the input
  noise and the input-output correlation. `time2bla` (iodata) therefore no longer
  reports nonlinear distortions for a linear system. **(changes results)**
- `time2frf_ml` (matrix core): odd and odd-odd multisines return the excited
  lines only, as quasi-log multisines already did. `FRFn` is divided by 2 so
  that it is the noise level of the period-averaged spectrum. **(changes results)**
- `time2nld`: `Yn` divided by 2 (same reason, it was 6 dB too high); bands whose
  number of lines is not a multiple of 4 no longer raise an error.
- `time2bla` (matrix): the nonlinear-distortion std is 0 when the total variance
  is below the noise variance (it was `abs` of the difference); `sCR` is
  returned as 9th output.
- `multisine`: `'odd'` and `'odd-odd'` always excite the harmonics 2k+1 and
  4k+1, whatever `fl` is. The global random stream is no longer reseeded.
- `mlfdi`: index error with more than one input (`Y(:,h)` -> `Y(:,o)`).
- `lsfdi`, `wlsfdi`, `nlsfdi`, `mlfdi`, `gtlsfdi`, `btlsfdi` with `cORd = 'd'`
  return a discrete-time model with `Ts = 1/fs` (it was a continuous-time model
  holding the z-domain coefficients). `ba2hm` takes `Ts` as optional 5th
  argument and no longer needs the Signal Processing Toolbox.
- `time2frf_lpm`: the broadband mode works with its defaults (half window
  `order+3`); the periodic mode warns when the half window or the order is
  reduced, instead of failing or changing them silently; the MIMO variance is
  NaN, not 0, when no degree of freedom is left.
- `time2frf_h1`: `fl`, `fh` are in Hz for every `df`. `time2frf_log`: the
  coherence is computed from all blocks.
- `time2bla` (matrix): the data are no longer transposed silently when there
  are more realizations than samples per period (one column per realization).
- `time2bla` (iodata): SISO/SIMO data (one experiment per realization) gave NaN
  at every line; now agrees with the matrix version. New field `sG_s`, the std
  of the stochastic nonlinear distortions of one realization (`sqrt(M)*sG_nl`).
- `multisine`: a discrete-time `Hampl` is evaluated on the unit circle; an `frd`
  `Hampl` with several inputs uses the response of each input.
- `time2frf_lpm` (broadband): the Nyquist line is no longer estimated or used
  as a neighbour (lines 1 .. N/2-1). The last `halfwidth` lines differed from
  Pintelon's reference implementation `ArbLocalPolyAnal` (up to 30 % in a test); all lines now agree
  with it to 4e-15. **(changes results)**
- `mlfdi`: the Jacobian of the numerator used the wrong power of the frequency
  variable for a transfer function whose numerator order is below the largest
  one (SIMO with different numerator orders). The iteration did not converge
  (500 iterations, cost above BTLS); it now converges in about 10 iterations
  to a lower cost. **(changes results)**

### Added
- **Frequency normalisation in the parametric estimators.** `lsfdi`, `wlsfdi`,
  `nlsfdi`, `mlfdi`, `gtlsfdi` and `btlsfdi` identify continuous-time models
  in `s/ws`, `ws = 2*pi*sqrt(fmin*fmax)`, and map the result back to `s` on the
  zero-pole-gain form. Low-order results are unchanged (1e-9 or better); an
  8th-order model on 10-2000 Hz, where LS/WLS/NLS/ML failed before (relative
  FRF error about 1), is now fitted down to the noise level.
- `lsfdi`, `mlfdi`, `gtlsfdi`, `btlsfdi` warn (`FdiTools:multiInput`) when the
  data have more than one input: they fit every (input, output) pair
  separately, which is wrong for simultaneously excited inputs. Use the
  FRF-based estimators or `frf2modal` for MIMO.
- `multisine`: `options.seed` (integer or `'shuffle'`) for independent
  random-phase realizations; `options.Fa`, `.W`, `.H` are passed to the
  crest-factor compression. Without `seed` the signal is the same as in v3.0.

### Removed
- `ssfdi` (subspace identification, marked work in progress): outside the scope
  of the toolbox.

### Verified in this release
- `multisine` options `H`/`W` (input-output crest-factor compression: output
  crest factor 3.1 -> 1.4 on a resonant system) and a multi-input `frd`
  `Hampl`; the NaN variance of the MIMO LPM without degrees of freedom.
- `Tutorial_3_nonlinear_out` (Simulink) runs; its figures are regenerated.

### Documentation
- Help of `cr_rao` (per-component variances; returns the Fisher information),
  `t2f` (zero padding, scaling), `prbs` (argument order), `time2frf_log`.

## [3.0.1] - 2026-06-18

### Changed
- `bode_fdi` `'style','band'` now shades the complex confidence disk on **both**
  the magnitude **and** the phase axis (phase half-width `±asin(r/|G|)`, full
  `±180°` once the disk reaches the origin).
- `residtest` computes the residual autocorrelation with an FFT instead of
  `xcorr`, so the validation step no longer needs the Signal Processing Toolbox.
- `fdicohere` rewritten to compute the periodic (ensemble) coherence from the
  per-period DFTs (no Signal Processing Toolbox). It accepts
  `fdicohere(Pest)` (uses the time data saved by `time2frf_ml`) or
  `fdicohere(Pest, dat)` (uses the iodata `dat`).

### Backward compatibility (v2.1.1, SISO/SIMO)
- `UserData.sGhat` is kept as a **deprecated alias** of `UserData.sG`.
- `bode_fdi(data, noise, option)` (the old positional/struct call) is still
  accepted and mapped to the name-value options, emitting an
  `FdiTools:deprecated` warning. Suppress it with
  `warning('off','FdiTools:deprecated')`.

### Toolboxes
- Required: MATLAB, Control System Toolbox.
- Optional: System Identification Toolbox (`iodata` ↔ `iddata`),
  Signal Processing Toolbox (legacy windowed estimators and `Tutorial_1` only).

## [3.0.0] - 2026-06-15

Major upgrade, continuing the original FdiTools (v1–v2.1.1).

### Added
- `iodata` — an `iddata`-compatible time-domain container that works without the
  System Identification Toolbox.
- Local Polynomial Method (`time2frf_lpm`): periodic and broadband modes;
  identifies the FRF from short, transient-corrupted records.
- MIMO FRF (`time2frf_ml`): orthogonal multiple-experiment and zippered
  single-experiment multisines.
- Robust BLA (`time2bla`): separates measurement noise from nonlinear
  distortions.
- `bode_fdi` redesigned (name-value API) and `frfconf`: FRF Bode plots with
  uncertainty and closed-form confidence bounds (no Statistics Toolbox).

### Changed
- FRF standard deviation field renamed `UserData.sGhat` → `UserData.sG`
  (PS2012 eq. 2-38). See the migration notes below.
- `bode_fdi` switched from a positional/struct API to name-value options.
- MIMO FRF estimation now goes through `iodata`: `time2frf_ml(dat)`.

---

## Migration from v2.1.1 to v3.0

### Works unchanged (SISO/SIMO)
These v2.1.1 calls keep the same signature and behaviour:

| Call | Notes |
|---|---|
| `Pest = time2frf_ml(x, y, ms)` | still returns an `frd` |
| `[y, time] = pretreat(x, nrofs, fs, nroft, trend)` | matrix form retained |
| `ms = multisine(harm, Hampl, options)` | unchanged |
| `nlsfdi(Pest, FRF_W, n, mh, ml, …)` / `mlfdi(Pest, …)` | unchanged |
| `btlsfdi(Pest, n, mh, ml, relax, iter, max_err, cORd)` | unchanged |
| `Pest.freq`, `Pest.resp` | `frd` properties (`Frequency`/`ResponseData`) |

### What changed (and how to update)

**1. FRF standard deviation field**

```matlab
% v2.1.1
sg = Pest.UserData.sGhat;
% v3.0 (preferred)
sg = Pest.UserData.sG;
```
`sGhat` is kept as a deprecated alias, so old code still runs. It is a plain
struct field, so reading it does **not** print a warning; please migrate to `sG`.

**2. Bode plots (`bode_fdi`)**

```matlab
% v2.1.1
option.pmin = -180; option.pmax = 180; option.title = 'G';
bode_fdi({Pest}, [freq, noise], option);

% v3.0
bode_fdi(Pest, 'unc', 'sG', 'style', 'band', ...
         'pmin', -180, 'pmax', 180, 'title', 'G');
```
The legacy form is still accepted (with an `FdiTools:deprecated` warning).
New capabilities: `'unc'` selects the uncertainty source (`'sG'`, `'sCR'`,
`'FRFn'`, or an explicit `[freq mag]`), and `'style','band'` shades the
confidence disk on both magnitude and phase.

**3. MIMO**

MIMO FRF estimation now uses `iodata`:

```matlab
dat  = iodata(output, input, 1/fs, 'Period', nrofs, 'UserData', struct('ms', ms));
Pest = time2frf_ml(dat);     % orthogonal (multi-experiment) or zippered
```

### Deprecation policy
Deprecated SISO/SIMO aliases (`UserData.sGhat`, the `bode_fdi` positional/struct
call) are kept for compatibility and may be removed in a future major version.
Prefer `UserData.sG` and the name-value `bode_fdi` API in new code.
