"""Conversions between parameter vectors, polynomial matrices and transfer
function arrays (port of ``ba2theta``/``theta2ba``/``ba2hm``/``hm2ba``).

Transfer-function arrays ``Hm`` are represented as a 2-D ``object`` ndarray of
SISO :class:`control.TransferFunction`, indexed ``Hm[o, i]`` (output, input) to
mirror the MATLAB ``Hm(o, i)`` convention.
"""

from __future__ import annotations

import numpy as np
import control


def vectorize_orders(orders):
    """Replicate MATLAB ``M = M'; M = M(:)`` for numerator-order matrices.

    A flat sequence ``[m1, m2, ...]`` is interpreted as one entry per transfer
    function (SISO/SIMO/MISO).  A 2-D ``(nrofo, nrofi)`` array reproduces the
    column-major ordering of the original code.
    """
    arr = np.atleast_2d(np.asarray(orders))
    return arr.T.flatten(order="F").astype(int)


def tfdata(H):
    """Return ``(num, den)`` 1-D coefficient arrays of a SISO transfer function."""
    H = control.tf(H)
    num = np.atleast_1d(np.asarray(H.num[0][0], dtype=float).ravel())
    den = np.atleast_1d(np.asarray(H.den[0][0], dtype=float).ravel())
    return num, den


def ba2theta(Bn, An, n, M_mh, M_ml):
    """Rational polynomial matrices -> estimation parameter vector ``theta``.

    Bn : (nrofh, n+1) numerator coefficient matrix (highest power first)
    An : (n+1,) common denominator coefficients (monic, ``An[0] == 1``)
    """
    Bn = np.atleast_2d(np.asarray(Bn, dtype=float))
    An = np.asarray(An, dtype=float).ravel()
    M_mh = vectorize_orders(M_mh)
    M_ml = vectorize_orders(M_ml)
    nrofh = M_ml.size

    nrofb = int(np.sum(M_mh - M_ml)) + nrofh
    y = np.zeros(n + nrofb)
    y[:n] = An[1:n + 1]

    index = n
    for i in range(nrofh):
        lo = n - M_mh[i]
        hi = n - M_ml[i]  # inclusive
        yy = Bn[i, lo:hi + 1]
        cnt = M_mh[i] - M_ml[i] + 1
        y[index:index + cnt] = yy
        index += cnt
    return y


def theta2ba(y, n, M_mh, M_ml):
    """Estimation parameter vector ``theta`` -> rational polynomial matrices.

    Returns ``(Bn, An)`` with ``Bn`` shape ``(nrofh, n+1)`` and ``An`` shape
    ``(n+1,)`` (monic).
    """
    # GTLS/BTLS produce complex parameter vectors whose imaginary parts are
    # numerical noise; keep the real part (matches the real MATLAB result).
    y = np.real(np.asarray(y)).astype(float).ravel()
    M_mh = vectorize_orders(M_mh)
    M_ml = vectorize_orders(M_ml)
    nrofh = M_ml.size

    An = np.concatenate(([1.0], y[:n]))
    Bn = np.zeros((nrofh, n + 1))
    index = n
    for i in range(nrofh):
        cnt = M_mh[i] - M_ml[i] + 1
        yy = y[index:index + cnt]
        lo = n - M_mh[i]
        hi = n - M_ml[i]  # inclusive
        Bn[i, lo:hi + 1] = yy
        index += cnt
    return Bn, An


def ba2hm(Bn, An, nrofi, nrofo, Ts=None):
    """Polynomial matrices -> ``(nrofo, nrofi)`` object array of SISO ``tf``.

    ``Ts`` : sample time [s] of a discrete-time model (coefficients in
    descending powers of ``z``); ``None``/``0`` gives a continuous-time model.
    """
    Bn = np.atleast_2d(np.asarray(Bn, dtype=float))
    An = np.asarray(An, dtype=float).ravel()
    Hm = np.empty((nrofo, nrofi), dtype=object)
    for h in range(nrofi * nrofo):
        i = h // nrofo
        o = h - i * nrofo
        if Ts:
            Hm[o, i] = control.tf(Bn[h, :], An, Ts)
        else:
            Hm[o, i] = control.tf(Bn[h, :], An)
    return Hm


def fdi_fnorm(freq, cORd):
    """Frequency normalisation for the parametric estimators.

    For a continuous-time model the powers of ``s = j*2*pi*f`` span many
    decades (``s^8`` at 2 kHz is 1e33), which ruins the conditioning of the
    normal equations (Pintelon & Schoukens 2012, Sec. 9.16 / Ch. 15).  The
    estimators therefore work with ``s/ws``, ``ws = 2*pi*sqrt(fmin*fmax)``,
    and :func:`fdi_fdenorm` maps the model back to ``s``.

    Returns ``(freqn, ws)`` with ``freqn = freq/ws`` (so that
    ``j*2*pi*freqn = s/ws``).  ``ws = 1`` for a discrete-time model and for a
    grid that is already normalised (nested estimator calls are not scaled
    twice).
    """
    freq = np.asarray(freq, dtype=float).ravel()
    if cORd == "d":
        return freq, 1.0
    fp = np.abs(freq[freq != 0])
    if fp.size == 0:
        return freq, 1.0
    ws = 2.0 * np.pi * np.sqrt(fp.min() * fp.max())
    if abs(ws - 1.0) < 1e-9:
        return freq, 1.0
    return freq / ws, ws


def fdi_fdenorm(Hm, ws):
    """Map a model identified in ``s/ws`` back to ``s``: ``H(s) = Hn(s/ws)``.

    Works on the poles, zeros and gain (as the MATLAB version) and returns the
    same ``(nrofo, nrofi)`` array of SISO transfer functions.
    """
    if ws == 1.0:
        return Hm
    Hm = np.atleast_2d(np.asarray(Hm, dtype=object))
    out = np.empty(Hm.shape, dtype=object)
    for idx in np.ndindex(Hm.shape):
        num, den = tfdata(Hm[idx])
        num = np.trim_zeros(num, "f")
        if num.size == 0:
            out[idx] = control.tf([0.0], [1.0])
            continue
        z = np.roots(num) * ws
        p = np.roots(den) * ws
        k = num[0] / den[0] * ws ** (p.size - z.size)
        b = np.real(k * np.poly(z)) if z.size else np.array([k])
        a = np.real(np.poly(p)) if p.size else np.array([1.0])
        out[idx] = control.tf(b, a)
    return out


def warn_multi_input(nrofi, name):
    """Warn that the (input, output)-pair estimators are SISO/SIMO only."""
    if nrofi > 1:
        import warnings
        warnings.warn(
            f"{name}: with more than one input every (input,output) pair is fitted "
            "as Y_o = G_oi*X_i, which holds only if one input is active per data "
            "set. For simultaneous inputs use the FRF-based estimators "
            "(wlsfdi/nlsfdi on the FRF matrix of time2frf_ml) or frf2modal.",
            UserWarning, stacklevel=3)


def model_ts(cORd, fs):
    """Sample time to store in an identified model (``None`` if continuous)."""
    return (1.0 / fs) if (cORd == "d" and fs) else None


def eval_tf(sys, freq):
    """Frequency response of a SISO model on *freq* [Hz].

    A continuous-time model is evaluated at ``s = j*2*pi*f``, a discrete-time
    model (``sys.dt > 0``) on the unit circle ``z = exp(j*2*pi*f*dt)``.
    """
    sys = control.tf(sys) if not hasattr(sys, "frequency_response") else sys
    w = 2.0 * np.pi * np.asarray(freq, dtype=float).ravel()
    dt = getattr(sys, "dt", 0)
    if dt is not None and dt is not True and dt > 0:
        pts = np.exp(1j * w * dt)
    else:
        pts = 1j * w
    return np.array([complex(sys(pk)) for pk in pts])


def hm2ba(Hm):
    """``(nrofo, nrofi)`` object array of SISO ``tf`` -> ``(Bn, An)``.

    A common denominator is assumed (taken from the first channel); every
    numerator is left-padded to the denominator length.
    """
    Hm = np.atleast_2d(np.asarray(Hm, dtype=object))
    nrofo, nrofi = Hm.shape
    nrofh = nrofi * nrofo

    _, An = tfdata(Hm[0, 0])
    na = An.size
    Bn = np.zeros((nrofh, na))
    for h in range(nrofh):
        i = h // nrofo
        o = h - i * nrofo
        num, den = tfdata(Hm[o, i])
        Bn[h, na - num.size:] = num
        if h == 0:
            An = den
    return Bn, An
