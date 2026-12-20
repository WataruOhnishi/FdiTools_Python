"""Chi-squared identification test (port of ``chi2test.m``)."""

from __future__ import annotations

import numpy as np

from ._common import models_list, eval_channel


def chi2test(X, Y, freq, FRF, sCR, SYS):
    """Compare model errors against the 95% chi-squared bound.

    Parameters
    ----------
    X, Y : (nroff, nrofi)/(nroff, nrofo) spectra (used only for shape)
    freq : (nroff,) Hz
    FRF : (nroff, nrofh) measured FRF
    sCR : (nroff, nrofh) per-component (real/imag) std of the measured FRF, as
        returned by :func:`time2frf_ml` (``UserData.sCR = sG/sqrt(2)``)
    SYS : dict ``name -> Hm`` (transfer-function arrays)

    Returns
    -------
    err : (nroff, nrofm, nrofh) squared model errors (sorted by worst model)
    var : (nroff, nrofh) chi-squared confidence bound
    tag : list[list[str]] model names per channel, worst-first
    """
    X = np.atleast_2d(X)
    Y = np.atleast_2d(Y)
    if X.shape[0] == 1:
        X = X.T
    if Y.shape[0] == 1:
        Y = Y.T
    freq = np.asarray(freq, dtype=float).ravel()
    FRF = np.atleast_2d(FRF)
    if FRF.shape[0] != freq.size:
        FRF = FRF.T
    sCR = np.atleast_2d(sCR)
    if sCR.shape[0] != freq.size:
        sCR = sCR.T
    nrofi = X.shape[1]
    nrofo = Y.shape[1]
    nroff = freq.size
    nrofh = nrofi * nrofo

    names, models = models_list(SYS)
    nrofm = len(models)
    # |FRF - FRFsys|^2 / sCR^2 is chi^2 distributed with 2 degrees of freedom,
    # so the 95% bound is chi2inv(0.95, 2) * sCR^2 = -2*log(0.05) * sCR^2.
    N_alfa = -2.0 * np.log(1.0 - 0.95)             # = 5.9915

    var = np.zeros((nroff, nrofh))
    for h in range(nrofh):
        var[:, h] = N_alfa * sCR[:, h] ** 2

    err = np.zeros((nroff, nrofm, nrofh))
    tag = []
    for h in range(nrofh):
        i = h // nrofo
        o = h - i * nrofo
        srt = np.zeros((nroff, nrofm))
        cnt = np.zeros(nrofm)
        for m in range(nrofm):
            FRFsys = eval_channel(models[m], o, i, freq)
            e = np.abs(FRF[:, h] - FRFsys) ** 2
            err[:, m, h] = e
            mask = e > var[:, h]
            cnt[m] = np.count_nonzero(mask)
            srt[mask, m] = e[mask] - var[mask, h]
        order = np.argsort(-(np.mean(srt, axis=0) * cnt))
        err[:, :, h] = err[:, order, h]
        tag.append([names[k] for k in order])
    return err, var, tag
