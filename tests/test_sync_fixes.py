"""Tests for the fixes synchronised with FdiTools (MATLAB) after v3.0.1.

Each test checks a property that the previous implementation violated.
"""

import warnings

import numpy as np
import control
import pytest
from scipy.optimize import minimize

import fditools as fdi
from fditools.auxiliary.conversions import eval_tf, tfdata


# ----------------------------------------------------------------- helpers
def _eiv_data(disc=False, M=20, seed=11):
    """2nd-order system with input AND output noise; per-component variances."""
    rng = np.random.default_rng(seed)
    fs = 1000.0
    freq = np.arange(1.0, 201.0)
    wn = 2 * np.pi * 60.0
    G0 = control.tf([2 * wn ** 2], [1.0, 2 * 0.05 * wn, wn ** 2])
    if disc:
        G0 = control.sample_system(G0, 1.0 / fs, method="zoh")
    G = eval_tf(G0, freq)
    F = freq.size
    U0 = np.exp(1j * 2 * np.pi * rng.random(F))
    Y0 = G * U0
    su = 0.05
    sy = 0.05 * np.sqrt(np.mean(np.abs(Y0) ** 2))
    cn = lambda s: s * (rng.standard_normal((F, M)) + 1j * rng.standard_normal((F, M))) / np.sqrt(2)
    Um = U0[:, None] + cn(su)
    Ym = Y0[:, None] + cn(sy)
    X = Um.mean(axis=1)
    Y = Ym.mean(axis=1)
    sX2 = np.var(Um, axis=1, ddof=1) / 2 / M
    sY2 = np.var(Ym, axis=1, ddof=1) / 2 / M
    a = Um - Um.mean(axis=1, keepdims=True)
    b = Ym - Ym.mean(axis=1, keepdims=True)
    cXY = np.sum(np.conj(a) * b, axis=1) / (M - 1) / 2 / M
    return X, Y, freq, sX2, sY2, cXY, G0, G, fs


def _gtls_cost(th, n, X, Y, w, sX2, sY2, cXY):
    A = np.concatenate(([1.0], th[:n]))
    B = th[n:]
    Num = np.polyval(B, w)
    Den = np.polyval(A, w)
    return (np.sum(np.abs(Num * X - Den * Y) ** 2)
            / np.sum(sX2 * np.abs(Num) ** 2 + sY2 * np.abs(Den) ** 2
                     - 2 * np.real(cXY * Den * np.conj(Num))))


# ------------------------------------------------------------- estimators
@pytest.mark.parametrize("disc", [False, True])
def test_gtls_returns_the_minimiser_of_the_gtls_cost(disc):
    X, Y, freq, sX2, sY2, cXY, G0, G, fs = _eiv_data(disc)
    cORd = "d" if disc else "c"
    H, w = fdi.gtlsfdi(X, Y, freq, 2, 2, 0, sX2, sY2, cXY, cORd, fs)
    num, den = tfdata(H[0, 0])
    th = np.concatenate((den[1:], np.pad(num, (3 - num.size, 0))))
    V0 = _gtls_cost(th, 2, X, Y, w, sX2, sY2, cXY)
    res = minimize(lambda p: _gtls_cost(p * th, 2, X, Y, w, sX2, sY2, cXY),
                   np.ones(th.size), method="Nelder-Mead",
                   options=dict(xatol=1e-12, fatol=1e-14, maxiter=20000, maxfev=20000))
    assert res.fun >= V0 * (1 - 1e-9)             # nothing better nearby
    assert np.max(np.abs(eval_tf(H[0, 0], freq) - G) / np.abs(G)) < 0.1


def test_discrete_time_models_carry_the_sample_time():
    X, Y, freq, sX2, sY2, cXY, G0, G, fs = _eiv_data(disc=True)
    Hls, _ = fdi.lsfdi(X, Y, freq, 2, 2, 0, "d", fs)
    Hml, _ = fdi.mlfdi(X, Y, freq, sX2, sY2, cXY, 2, 2, 0, 100, 1e-10, 0, "d", fs)
    Hb, Hg = fdi.btlsfdi(X, Y, freq, 2, 2, 0, sY2, sX2, cXY, 1.0, 50, 1e-8, "d", fs)
    for H in (Hls, Hml, Hb, Hg):
        assert H[0, 0].dt == pytest.approx(1.0 / fs)
        assert np.max(np.abs(eval_tf(H[0, 0], freq) - G) / np.abs(G)) < 0.1
    Xc, Yc, fc, *_r, fsc = _eiv_data(disc=False)
    Hc, _ = fdi.lsfdi(Xc, Yc, fc, 2, 2, 0, "c", fsc)
    assert Hc[0, 0].dt in (0, None)


def test_btls_agrees_with_ml():
    X, Y, freq, sX2, sY2, cXY, G0, G, fs = _eiv_data()
    Hb, _ = fdi.btlsfdi(X, Y, freq, 2, 2, 0, sY2, sX2, cXY, 1.0, 50, 1e-8, "c", fs)
    Hm, _ = fdi.mlfdi(X, Y, freq, sX2, sY2, cXY, 2, 2, 0, 100, 1e-10, 0, "c", fs)
    d = np.abs(eval_tf(Hb[0, 0], freq) - eval_tf(Hm[0, 0], freq)) / np.abs(G)
    assert np.max(d) < 1e-3


# -------------------------------------------------------------- validation
def test_validation_tests_are_calibrated_for_a_correct_model():
    """Correct model order + noise only: ~5 % above the chi2 bound, ~5 % / ~50 %
    of the lags above the residual bounds, ML cost inside its interval."""
    exc, f95, f50, inside = [], [], [], 0
    nrun, M, F = 25, 10, 200
    for r in range(nrun):
        rng = np.random.default_rng(100 + r)
        fs = 1000.0
        freq = np.arange(1.0, F + 1)
        wn = 2 * np.pi * 60.0
        G0 = control.tf([2 * wn ** 2], [1.0, 2 * 0.05 * wn, wn ** 2])
        G = eval_tf(G0, freq)
        X = 10 * np.exp(1j * 2 * np.pi * rng.random(F))
        Ym = (G * X)[:, None] + 0.3 * (rng.standard_normal((F, M))
                                       + 1j * rng.standard_normal((F, M))) / np.sqrt(2)
        Y = Ym.mean(axis=1)
        sX2 = np.full(F, 1e-12)
        sY2 = np.var(Ym, axis=1, ddof=1) / 2 / M
        cXY = np.zeros(F)
        FRF = Y / X
        sCR = np.sqrt(np.abs(FRF) ** 2 * (sX2 / np.abs(X) ** 2 + sY2 / np.abs(Y) ** 2))
        Hml, _ = fdi.mlfdi(X, Y, freq, sX2, sY2, cXY, 2, 0, 0, 50, 1e-10, 0, "c", fs)
        SYS = {"ml": Hml}
        err, vb, _ = fdi.chi2test(X, Y, freq, FRF, sCR, SYS)
        exc.append(np.mean(err[:, 0, 0] > vb[:, 0]))
        x = np.zeros(int(M * fs))                 # only its length is used (nrofp = M)
        *_, fr50, _, _, fr95 = fdi.residtest(x, x, freq, FRF, SYS, sCR, fs)
        f95.append(fr95[0, 0])
        f50.append(fr50[0, 0])
        cost, intv, _ = fdi.costtest(X, Y, freq, sX2, sY2, cXY, SYS, 1, M)
        inside += intv[0] <= cost[0, 0] <= intv[1]
        num, den = tfdata(Hml[0, 0])
        s = 1j * 2 * np.pi * freq
        Num, Den = np.polyval(num, s), np.polyval(den, s)
        Vml = np.sum(np.abs(Num * X - Den * Y) ** 2
                     / (sX2 * np.abs(Num) ** 2 + sY2 * np.abs(Den) ** 2)) / 2
        assert cost[0, 0] == pytest.approx(Vml, rel=1e-9)
    assert 0.04 < np.mean(exc) < 0.11             # 7.5 % expected for M = 10
    assert 2.0 < np.mean(f95) < 9.0
    assert 40.0 < np.mean(f50) < 60.0
    assert inside >= nrun - 4


# -------------------------------------------------------------- excitation
def test_odd_grids_excite_odd_harmonics_for_any_fl():
    for fl in (1.0, 2.0, 3.0, 4.0, 6.0):
        harm = dict(fs=1000.0, df=1.0, fl=fl, fh=100.0)
        opt = dict(itp="s", ctp="n", gtp="l")
        odd = fdi.multisine(harm, control.tf([1], [1]), dict(opt, dtp="o"))
        oo = fdi.multisine(harm, control.tf([1], [1]), dict(opt, dtp="O"))
        assert np.all(np.asarray(odd.ex) % 2 == 1)
        assert np.all(np.asarray(oo.ex) % 4 == 1)
        assert odd.ex[0] >= fl and oo.ex[0] >= fl


def test_multisine_seed_option():
    harm = dict(fs=1000.0, df=1.0, fl=1.0, fh=100.0)
    opt = dict(itp="r", ctp="n", gtp="l", dtp="f")
    one = control.tf([1], [1])
    a, b = fdi.multisine(harm, one, opt), fdi.multisine(harm, one, opt)
    assert np.array_equal(a.x, b.x)               # default: same signal as before
    s7, s7b = (fdi.multisine(harm, one, dict(opt, seed=7)) for _ in range(2))
    assert np.array_equal(s7.x, s7b.x) and not np.allclose(s7.x, a.x)
    np.random.seed(3)
    sh1 = fdi.multisine(harm, one, dict(opt, seed="shuffle"))
    sh2 = fdi.multisine(harm, one, dict(opt, seed="shuffle"))
    assert not np.allclose(sh1.x, sh2.x)
    # orthogonality of the MIMO experiments is kept
    mm = fdi.multisine(harm, [one, one], dict(opt, seed="shuffle"))
    Xm = np.fft.fft(mm.x, axis=2)[:, :, 21]
    Gm = Xm @ Xm.conj().T
    assert np.linalg.norm(Gm - np.diag(np.diag(Gm))) < 1e-9 * np.linalg.norm(Gm)


def test_multisine_discrete_time_amplitude_filter():
    harm = dict(fs=1000.0, df=1.0, fl=1.0, fh=400.0)
    opt = dict(itp="s", ctp="n", gtp="l", dtp="f")
    H = control.tf([0.2, 0.3], [1.0, -0.5], 1e-3)
    ms = fdi.multisine(harm, H, opt)
    X = np.abs(np.fft.fft(np.squeeze(ms.x)))[1:401]
    Hm = np.abs(eval_tf(H, np.arange(1.0, 401.0)))
    assert np.max(np.abs(X / X[0] - Hm / Hm[0])) < 1e-10


# ------------------------------------------------------- non-parametric FRF
def test_time2frf_ml_returns_only_excited_lines():
    G0 = control.sample_system(control.tf([1], [1 / (2 * np.pi * 30), 1]), 1e-3)
    harm = dict(fs=1000.0, df=1.0, fl=1.0, fh=200.0)
    rng = np.random.default_rng(6)
    for dtp, nlines in (("f", 200), ("o", 100), ("O", 50)):
        ms = fdi.multisine(harm, control.tf([1], [1]), dict(itp="s", ctp="n", gtp="l", dtp=dtp))
        u = np.tile(np.squeeze(ms.x), 6)
        y = control.forced_response(G0, np.arange(u.size) * 1e-3, u).outputs
        y = y + 1e-3 * rng.standard_normal(y.shape)
        P = fdi.time2frf_ml(u[1000:], y[1000:], ms)
        assert P.freq.size == nlines == np.asarray(ms.ex).size
        G = eval_tf(G0, P.freq)
        assert np.max(np.abs(P.response[0, 0, :] - G) / np.abs(G)) < 0.02


def test_cxy_is_noise_of_output_times_conjugate_noise_of_input():
    """cXY = E{N_Y conj(N_X)}/(2M): correlated input-output noise."""
    rng = np.random.default_rng(1)
    N, P = 200, 400
    t = np.arange(N * P)
    s = np.sin(2 * np.pi * 10 * t / N)
    n = rng.standard_normal(N * P)
    x = s + n
    y = s + np.roll(n, 3)                         # output noise = delayed input noise
    *_, freq, sX2, sY2, cXY, sCR = fdi.time2frf_ml(x, y, fs=float(N), fl=10.0, fh=10.0, df=1.0)
    expect = np.exp(-1j * 2 * np.pi * 10 * 3 / N) * sX2[0, 0]   # N_Y = N_X e^{-jw3}
    assert cXY[0, 0] == pytest.approx(expect, rel=0.15)


def test_mimo_sG_matches_monte_carlo_with_input_and_output_noise():
    harm = dict(fs=1000.0, df=4.0, fl=4.0, fh=100.0)
    one = control.tf([1], [1])
    ms = fdi.multisine(harm, [one, one], dict(itp="r", ctp="n", gtp="l", dtp="f"))
    N = ms.nrofs
    # 2x2 plant simulated channel by channel (no MIMO conversion needed)
    gains = [[1.0, 0.5], [2.0, 1.0]]
    poles = [[30.0, 60.0], [20.0, 40.0]]
    Gd = [[control.sample_system(control.tf([gains[o][i]], [1 / (2 * np.pi * poles[o][i]), 1]), 1e-3)
           for i in range(2)] for o in range(2)]
    P, nr = 8, 40
    y0 = np.zeros((P * N, 2, 2))
    u0 = np.zeros((P * N, 2, 2))
    for e in range(2):
        u = np.tile(ms.x[:, e, :].T, (P + 1, 1))               # (samples, inputs)
        tt = np.arange(u.shape[0]) * 1e-3
        y = np.column_stack([sum(control.forced_response(Gd[o][i], tt, u[:, i]).outputs
                                 for i in range(2)) for o in range(2)])
        u0[:, :, e], y0[:, :, e] = u[N:], y[N:]
    Gs, sGs = [], []
    for r in range(nr):
        rng = np.random.default_rng(200 + r)
        Pe = fdi.time2frf_ml(u0 + 0.05 * rng.standard_normal(u0.shape),
                             y0 + 0.05 * rng.standard_normal(y0.shape), ms)
        Gs.append(Pe.response)
        sGs.append(Pe.userdata.sG)
    mc = np.std(np.array(Gs), axis=0, ddof=1)
    est = np.sqrt(np.mean(np.array(sGs) ** 2, axis=0))
    ratio = np.mean(est / mc, axis=2)
    assert np.all(np.abs(ratio - 1.0) < 0.15)     # was 0.63-0.71 before the fix


def test_lpm_defaults_and_warnings():
    rng = np.random.default_rng(8)
    G0 = control.sample_system(control.tf([1], [1 / (2 * np.pi * 30), 1]), 1e-3)
    u = rng.standard_normal(4000)
    y = control.forced_response(G0, np.arange(u.size) * 1e-3, u).outputs
    F, f, sG, _ = fdi.time2frf_lpm(u, y + 0.01 * rng.standard_normal(u.size), 1000.0)
    assert f.size == 1999 and f[-1] < 500.0        # Nyquist line excluded
    assert np.all(np.isfinite(sG))
    ms = fdi.multisine(dict(fs=1000.0, df=1.0, fl=1.0, fh=200.0), control.tf([1], [1]),
                       dict(itp="s", ctp="n", gtp="l", dtp="f"))
    u = np.tile(np.squeeze(ms.x), 2)              # only 2 periods
    y = control.forced_response(G0, np.arange(u.size) * 1e-3, u).outputs
    with pytest.warns(UserWarning, match="order 2 reduced to 1"):
        F2, f2, sG2, _ = fdi.time2frf_lpm(u, y, 1000.0, period=ms.nrofs, lines=ms.ex)
    G = eval_tf(G0, f2)
    assert np.max(np.abs(F2[:, 0] - G) / np.abs(G)) < 1e-3
    assert np.all(np.isnan(sG2))


def test_h1_band_in_hz_and_log_coherence():
    rng = np.random.default_rng(9)
    b, a = [0.2, 0.3], [1.0, -0.5]
    G0 = control.tf(b, a, 1e-3)
    u = rng.standard_normal(40 * 2000)
    y = control.forced_response(G0, np.arange(u.size) * 1e-3, u).outputs
    y = y + 0.05 * rng.standard_normal(u.size)
    *_, FRF, freq, coh = fdi.time2frf_h1(u, y, 1000.0, 5, 50, 0.5, 1)
    assert freq.size == FRF.shape[0] == 91 and freq[0] == 5.0 and freq[-1] == 50.0
    G = eval_tf(G0, freq)
    assert np.max(np.abs(FRF[:, 0] - G) / np.abs(G)) < 0.1
    *_, cohl = fdi.time2frf_log(u, y, 1000.0, 10, 100, 0.5, 1, 0)
    assert np.all(cohl <= 1.0 + 1e-12) and np.all(cohl > 0.9)


# ------------------------------------------------------ nonlinear distortion
def test_time2bla_keeps_columns_as_realizations_and_clips_at_zero():
    rng = np.random.default_rng(2)
    N, M, P = 64, 100, 4                          # more realizations than samples/period
    G0 = control.sample_system(control.tf([1], [1 / (2 * np.pi * 8), 1]), 1.0 / N)
    x = np.zeros((N * P, M))
    y = np.zeros((N * P, M))
    for m in range(M):
        X = np.zeros(N, dtype=complex)
        X[1:31] = np.exp(1j * 2 * np.pi * rng.random(30))
        u = np.tile(2 * np.real(np.fft.ifft(X)) * N / 10, P + 2)
        yy = control.forced_response(G0, np.arange(u.size) / N, u).outputs
        x[:, m] = u[2 * N:]
        y[:, m] = yy[2 * N:] + 0.05 * rng.standard_normal(N * P)
    *_, freq, Gbla, _s1, _s2, _c = fdi.time2bla(x, y, float(N), 1.0, 30.0, 1.0)
    G = eval_tf(G0, freq)
    assert np.max(np.abs(Gbla[0] - G)) < 0.05     # was O(1) when silently transposed
    assert np.mean(np.real(Gbla[3]) == 0) > 0.2   # linear system: often exactly 0


def test_time2nld_noise_level_and_time2bla_mimo_siso():
    rng = np.random.default_rng(4)
    N, P = 1000, 20
    X = np.zeros(N, dtype=complex)
    k = np.arange(1, 398, 4)
    X[k] = np.exp(1j * 2 * np.pi * rng.random(k.size))
    u = 2 * np.real(np.fft.ifft(X)) * N / 10
    x = np.tile(u, P)
    y = x + 0.1 * rng.standard_normal(N * P)
    Yl, fl_, Yo, fo, Ye, fe, Yn, fn = fdi.time2nld(x, y, 1000.0, 1.0, 398.0, 1.0)
    lev = 20 * np.log10(np.sqrt(np.mean(np.abs(Yn) ** 2))
                        / np.sqrt(np.mean(np.abs(np.concatenate([Yo, Ye])) ** 2)))
    assert abs(lev) < 1.5                         # was +6 dB
    # SISO realizations through time2bla_mimo (gave NaN / an error before)
    harm = dict(fs=1000.0, df=1.0, fl=1.0, fh=100.0)
    G0 = control.sample_system(control.tf([1], [1 / (2 * np.pi * 30), 1]), 1e-3)
    M = 5
    ub, yb = [], []
    for m in range(M):
        ms = fdi.multisine(harm, control.tf([1], [1]),
                           dict(itp="r", ctp="n", gtp="l", dtp="f", seed=m + 1))
        uu = np.tile(np.squeeze(ms.x), 4)
        yl = control.forced_response(G0, np.arange(uu.size) * 1e-3, uu).outputs
        yy = yl + 0.2 * yl ** 3 + 1e-3 * rng.standard_normal(uu.size)
        ub.append(uu[ms.nrofs:])
        yb.append(yy[ms.nrofs:])
    bla = fdi.time2bla_mimo(np.column_stack(ub), np.column_stack(yb), ms, M)
    g = np.squeeze(bla["G"].response)
    assert g.size == 100 and not np.any(np.isnan(g))
    assert np.allclose(bla["sG_s"], np.sqrt(M) * bla["sG_nl"])
    *_, Gbla, _a, _b, _c = fdi.time2bla(np.column_stack(ub), np.column_stack(yb),
                                        1000.0, 1.0, 100.0, 1.0)
    assert np.allclose(g, Gbla[0], atol=1e-10)
    assert np.allclose(np.squeeze(bla["sG_s"]), np.abs(Gbla[3]), rtol=1e-6, atol=1e-9)


# ------------------------------------------------------- 3.1.0 additions
def test_frequency_normalisation_fits_a_high_order_model():
    """8th order up to 2 kHz: all estimators reach the noise level."""
    rng = np.random.default_rng(5)
    f = np.arange(10.0, 2001.0, 2.0)
    s = 1j * 2 * np.pi * f
    wn = 2 * np.pi * np.array([120.0, 400.0, 900.0, 1600.0])
    zt = [0.02, 0.03, 0.02, 0.04]
    A = np.array([1.0])
    for k in range(4):
        A = np.convolve(A, [1.0, 2 * zt[k] * wn[k], wn[k] ** 2])
    B = np.poly(-2 * np.pi * np.array([50.0, 300.0, 1200.0, 800.0, 100.0, 1500.0]))
    B = B * abs(np.polyval(A, 1j * wn[0])) / abs(np.polyval(B, 1j * wn[0]))
    G = np.polyval(B, s) / np.polyval(A, s)
    X = np.exp(1j * 2 * np.pi * rng.random(f.size))
    sg = 1e-3 * np.sqrt(np.mean(np.abs(G) ** 2))
    Y = G * X + sg * (rng.standard_normal(f.size) + 1j * rng.standard_normal(f.size)) / np.sqrt(2)
    sX2, sY2, cXY = np.full(f.size, 1e-14), np.full(f.size, sg ** 2 / 2), np.zeros(f.size)
    nb = B.size - 1
    Hl, _ = fdi.lsfdi(X, Y, f, 8, nb, 0, "c", 1e4)
    Hn, Hw = fdi.nlsfdi(Y / X, f, np.ones(f.size), 8, nb, 0, 200, 1e-10, 0, "c", 1e4)
    Hm, _ = fdi.mlfdi(X, Y, f, sX2, sY2, cXY, 8, nb, 0, 200, 1e-10, 0, "c", 1e4)
    Hb, Hg = fdi.btlsfdi(X, Y, f, 8, nb, 0, sY2, sX2, cXY, 1, 200, 1e-10, "c", 1e4)
    for H in (Hl, Hw, Hn, Hm, Hb, Hg):
        g = eval_tf(H[0, 0], f)
        assert np.median(np.abs(g - G) / np.abs(G)) < 5e-3   # was ~0.5-1 without scaling


def test_mlfdi_simo_with_different_numerator_orders_converges():
    """mh = [2, 0]: ML must reach a lower cost than LS (Jacobian column fix)."""
    rng = np.random.default_rng(12)
    f = np.arange(1.0, 151.0)
    s = 1j * 2 * np.pi * f
    A = [1.0, 2 * 0.05 * 2 * np.pi * 40, (2 * np.pi * 40) ** 2]
    G1 = np.polyval([1.0, 30.0, 6e4], s) / np.polyval(A, s)
    G2 = np.polyval([6e4], s) / np.polyval(A, s)
    X = np.exp(1j * 2 * np.pi * rng.random(f.size))
    sg = 1e-3
    cn = lambda: sg * (rng.standard_normal(f.size) + 1j * rng.standard_normal(f.size)) / np.sqrt(2)
    Y = np.column_stack([G1 * X + cn(), G2 * X + cn()])
    sX2, sY2, cXY = np.full(f.size, 1e-14), np.full((f.size, 2), sg ** 2 / 2), np.zeros((f.size, 2))
    Hml, Hls = fdi.mlfdi(X, Y, f, sX2, sY2, cXY, 2, [2, 0], [0, 0], 100, 1e-12, 0, "c", 1e3)
    for o, Gt in enumerate((G1, G2)):
        g = eval_tf(Hml[o, 0], f)
        assert np.max(np.abs(g - Gt) / np.abs(Gt)) < 1e-2


def test_multi_input_estimators_warn():
    X, Y, freq, sX2, sY2, cXY, G0, G, fs = _eiv_data()
    X2 = np.column_stack([X, X])
    with pytest.warns(UserWarning, match="more than one input"):
        fdi.lsfdi(X2, Y, freq, 2, [2, 2], [0, 0], "c", fs)
