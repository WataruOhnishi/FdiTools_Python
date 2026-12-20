"""Generalized total least-squares FDI (port of ``gtlsfdi.m``).

The GTLS estimate minimises ``|J theta|^2 / (theta' C'C theta)``, where ``C'C``
is the covariance of the columns of the Jacobian ``J``.  ``C`` is the Cholesky
factor of that covariance (symmetric eigen-decomposition when it is only
positive semi-definite, e.g. noise-free input).  The covariance is written as
``Omega^p * conj(Omega^q)`` so that it holds for continuous- and discrete-time
models.  (FdiTools <= v3.0.1 never used the Cholesky factor because of a
``try chol(A)`` on an undefined variable; fixed there and here.)
"""

from __future__ import annotations

import warnings

import numpy as np
import scipy.linalg as sla

from ..auxiliary.conversions import (theta2ba, ba2hm, model_ts, fdi_fnorm, fdi_fdenorm,
                                    warn_multi_input, vectorize_orders)
from ._residuals import waxis_of, qsvd


def _as2d(a, nroff, dtype):
    a = np.atleast_2d(np.asarray(a, dtype=dtype))
    return a if a.shape[0] == nroff else a.T


def _cov_root(M):
    """Square root ``R`` (``R'R = M``) of a column covariance matrix.

    Cholesky when ``M`` is positive definite; symmetric eigen-decomposition
    when it is only positive semi-definite (e.g. noise-free input, sX2 = 0).
    """
    M = np.real(M + M.conj().T) / 2.0
    try:
        return sla.cholesky(M, lower=False)
    except sla.LinAlgError:
        d, V = np.linalg.eigh(M)
        return np.diag(np.sqrt(np.maximum(d, 0.0))) @ V.T


def _col_cov(waxis, n, mh_h, ml_h, wY, wX, wXY):
    """Covariance ``MtM`` of the columns ``[Omega^n..Omega^0 | Omega^mh..Omega^ml]``
    of the Jacobian for one transfer function.

    ``wY``, ``wX``, ``wXY`` : per-line (weighted) ``sY2``, ``sX2``, ``cXY``.
    """
    pa = np.arange(n, -1, -1)
    pb = np.arange(mh_h, ml_h - 1, -1)
    Wa = waxis[:, None] ** pa[None, :]              # (nroff, n+1)
    Wb = waxis[:, None] ** pb[None, :]              # (nroff, nb)
    MytMy = 2.0 * np.real(Wa.T @ (np.conj(Wa) * wY[:, None]))
    MxtMx = 2.0 * np.real(Wb.T @ (np.conj(Wb) * wX[:, None]))
    MytMx = -2.0 * np.real(Wa.T @ (np.conj(Wb) * wXY[:, None]))
    return np.block([[MytMy, MytMx], [MytMx.T, MxtMx]])


def _solve_qsvd(J, C, nrofp):
    Xg = qsvd(J, C)
    Xg = np.linalg.inv(Xg.conj().T)
    col = Xg[:, nrofp] / Xg[0, nrofp]
    return col


def gtlsfdi(X, Y, freq, n, M_mh, M_ml, sX2, sY2, cXY, cORd, fs=None):
    """Return ``(Hgtls, waxis)``."""
    freq = np.asarray(freq, dtype=float).ravel()
    nroff = freq.size
    X = _as2d(X, nroff, complex)
    Y = _as2d(Y, nroff, complex)
    sX2 = _as2d(sX2, nroff, float)
    sY2 = _as2d(sY2, nroff, float)
    cXY = _as2d(cXY, nroff, complex)
    nrofi, nrofo = X.shape[1], Y.shape[1]
    nrofh = nrofi * nrofo

    mh = vectorize_orders(M_mh)
    ml = vectorize_orders(M_ml)
    nrofb = int(np.sum(mh - ml)) + nrofh
    nrofp = nrofb + n

    warn_multi_input(nrofi, "gtlsfdi")
    # frequency normalisation (continuous time): identify in s/ws
    freq, wsc = fdi_fnorm(freq, cORd)
    waxis = waxis_of(freq, cORd, fs)
    if np.max(mh) > n:
        warnings.warn("numerator order is larger than denominator order")

    # weighted Jacobian (SEr = 1 for GTLS)
    P = np.zeros((nrofh * nroff, n + 1), dtype=complex)
    Q = np.zeros((nrofh * nroff, nrofb), dtype=complex)
    index = 0
    for h in range(nrofh):
        i = h // nrofo
        o = h - i * nrofo
        rows = slice(h * nroff, (h + 1) * nroff)
        P[rows, :] = (waxis[:, None] ** np.arange(n, -1, -1)) * Y[:, o][:, None]
        cnt = mh[h] - ml[h] + 1
        U = (waxis[:, None] ** np.arange(mh[h], ml[h] - 1, -1)) * X[:, i][:, None]
        Q[rows, index:index + cnt] = U
        index += cnt
    J = np.block([[np.real(P), -np.real(Q)], [np.imag(P), -np.imag(Q)]])

    C = np.zeros((nrofh * (nrofp + 1), nrofp + 1))
    ib = 0                                          # numerator column offset
    for h in range(nrofh):
        i = h // nrofo
        o = h - i * nrofo
        cnt = mh[h] - ml[h] + 1
        MtM = _col_cov(waxis, n, mh[h], ml[h], sY2[:, o], sX2[:, i], cXY[:, h])
        cols = np.concatenate([np.arange(n + 1), n + 1 + ib + np.arange(cnt)])
        r0 = h * (nrofp + 1)
        C[r0:r0 + (n + 1 + cnt), cols] = _cov_root(MtM)
        ib += cnt

    col = _solve_qsvd(J, C, nrofp)
    Bgtls, Agtls = theta2ba(col[1:], n, mh, ml)
    Hgtls = ba2hm(Bgtls, Agtls, nrofi, nrofo, model_ts(cORd, fs))
    return fdi_fdenorm(Hgtls, wsc), waxis * wsc     # back to s
