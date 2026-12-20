"""Maximum-likelihood cost validation test (port of ``costtest.m``)."""

from __future__ import annotations

import numpy as np

from ._common import models_list
from ..auxiliary.conversions import tfdata
from ..parametric._residuals import fdicost


def costtest(X, Y, freq, sX2, sY2, cXY, SYS, relax, nrofp):
    """Return ``(cost, interval, tag)``.

    sX2, sY2, cXY : per-component (co)variances of X, Y (as from time2frf_ml)
    relax : 1 gives the maximum-likelihood cost (the value ``mlfdi`` reports),
        to be compared with *interval*.  Any other value gives the relaxed,
        normalised (BTLS) cost, to which *interval* does not apply.
    nrofp : number of periods ``M`` used for the sample (co)variances

    cost : (nrofm, nrofh) residual cost per model/channel (sorted worst-first)
    interval : (lo, hi) 95% interval of the ML cost of a model without model
        errors: ``E{V} = (M-1)/(M-2)*(F - ntheta/2)``,
        ``var{V} = (M-1)^3/((M-2)^2 (M-3))*(F - ntheta/2)`` (PS2012 eq. 11-14),
        with ``F`` lines per transfer function and ``ntheta`` free parameters of
        the first model.
    tag : list[str] model names, worst-first
    """
    def _col(a):
        a = np.atleast_2d(a)
        return a if a.shape[0] == np.asarray(freq).size else a.T

    freq = np.asarray(freq, dtype=float).ravel()
    X, Y = _col(X), _col(Y)
    sX2, sY2, cXY = _col(sX2), _col(sY2), _col(cXY)
    nrofi = X.shape[1]
    nrofo = Y.shape[1]
    nrofh = nrofi * nrofo

    names, models = models_list(SYS)
    nrofm = len(models)

    nroff = freq.size
    num0, den0 = tfdata(models[0][0, 0])
    ntheta = (den0.size - 1) + np.count_nonzero(num0)   # monic denominator
    M = nrofp
    if M > 3:
        Vnoise = ((M - 1) / (M - 2)) * (nroff - ntheta / 2.0)
        sV = np.sqrt((M - 1) ** 3 / ((M - 2) ** 2 * (M - 3)) * (nroff - ntheta / 2.0))
    else:                                    # exactly known (co)variances
        Vnoise = nroff - ntheta / 2.0
        sV = np.sqrt(Vnoise)
    interval = (Vnoise - 2.0 * sV, Vnoise + 2.0 * sV)

    cost = np.zeros((nrofm, nrofh))
    for h in range(nrofh):
        i = h // nrofo
        o = h - i * nrofo
        for m in range(nrofm):
            num, den = tfdata(models[m][o, i])
            Bn = np.zeros((1, den.size))
            Bn[0, den.size - num.size:] = num          # left-pad to denom length
            dt = getattr(models[m][o, i], "dt", 0)
            Ts = dt if (dt is not None and dt is not True and dt > 0) else None
            cost[m, h] = fdicost(Bn, den, freq, X[:, i], Y[:, o],
                                 sX2[:, i], sY2[:, o], cXY[:, h], relax, Ts)
            # fdicost returns sum(|e|^2/s_e^2)/F for relax = 1; the ML cost of
            # mlfdi is sum(|e|^2/s_e^2)/2 with per-component variances.
            if relax == 1:
                cost[m, h] *= nroff / 2.0
    order = np.argsort(-np.sum(cost, axis=1))
    cost = cost[order, :]
    tag = [names[k] for k in order]
    return cost, interval, tag
