"""Best Linear Approximation of the FRF (port of ``time2bla.m`` and the
``@iodata`` MIMO ``time2bla``).

* :func:`time2bla` - SISO matrix core (several realisations column-by-column).
* :func:`time2bla_mimo` - robust MIMO BLA from ``M`` random-phase realisations,
  separating the noise level from the stochastic non-linear distortion level.
"""

from __future__ import annotations

import numpy as np

from ..frfdata import FrfData, UserData


def time2bla(x, y, fs, fl, fh, df):
    """Return ``(X, Y, FRF, freq, Gbla, sX2, sY2, cXY)``.

    x, y : periodic measurement, one **column per realization** (rows = time
        samples, an integer number of periods ``fs/df``).  A single realization
        may also be given 1-D or as a row.
    Gbla rows: ``[BLA, std total, std noise, std of the stochastic nonlinear
        distortions]`` (the last one is 0 where total <= noise).  Only the
        *excited* lines are meaningful: at a non-excited line ``Y/X`` is a ratio
        of noise.
    X, Y, FRF : spectra averaged over periods and realizations and ``Y/X``.
        With several realizations of different phases these averages have no
        meaning - use ``Gbla[0]``.
    """
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    if x.ndim == 1:
        x = x[:, None]
        y = y[:, None]

    nrofs = int(round(fs / df))
    if x.shape[0] < nrofs and x.shape[1] >= nrofs:      # row-wise data
        x = x.T
        y = y.T
    if x.shape[0] < nrofs:
        raise ValueError(f"x must hold at least one period (fs/df = {nrofs} "
                         "samples) per column.")
    nl = int(np.ceil(fl / df))
    nh = int(np.floor(fh / df))
    freq = np.arange(nl, nh + 1) * df
    nroff = freq.size
    nrofp = x.shape[0] // nrofs
    nrofm = x.shape[1]

    Xf = np.zeros((nrofm, nrofp, nroff), dtype=complex)
    Yf = np.zeros((nrofm, nrofp, nroff), dtype=complex)
    Ff = np.zeros((nrofm, nrofp, nroff), dtype=complex)
    for m in range(nrofm):
        for p in range(nrofp):
            Xp = np.fft.fft(x[p * nrofs:(p + 1) * nrofs, m])
            Yp = np.fft.fft(y[p * nrofs:(p + 1) * nrofs, m])
            Xf[m, p, :] = Xp[nl:nh + 1]
            Yf[m, p, :] = Yp[nl:nh + 1]
            Ff[m, p, :] = Yf[m, p, :] / Xf[m, p, :]

    Gbla = np.zeros((4, nroff), dtype=complex)
    mean_over_p = Ff.mean(axis=1)                              # (nrofm, nroff)
    Gbla[0, :] = mean_over_p.mean(axis=0)                      # overall mean
    Gbla[1, :] = mean_over_p.std(axis=0, ddof=1) / np.sqrt(nrofm)
    std_over_p = Ff.std(axis=1, ddof=1)                        # (nrofm, nroff)
    Gbla[2, :] = (np.mean(std_over_p ** 2, axis=0) / (nrofm * nrofp)) ** 0.5
    Gbla[3, :] = (nrofm * np.maximum(np.real(Gbla[1, :]) ** 2
                                     - np.real(Gbla[2, :]) ** 2, 0.0)) ** 0.5

    sXp = np.zeros((nrofm, nroff))
    sYp = np.zeros((nrofm, nroff))
    cXYp = np.zeros((nrofm, nroff), dtype=complex)
    for m in range(nrofm):
        sXp[m, :] = (Xf[m].std(axis=0, ddof=1) ** 2) / 2.0 / nrofp
        sYp[m, :] = (Yf[m].std(axis=0, ddof=1) ** 2) / 2.0 / nrofp
        for ii in range(nroff):
            a = Xf[m, :, ii] - Xf[m, :, ii].mean()
            b = Yf[m, :, ii] - Yf[m, :, ii].mean()
            # MATLAB cov(x,y)(1,2) = sum(conj(x-mx).*(y-my))/(N-1) = E{N_Y conj(N_X)}
            cXYp[m, ii] = np.sum(np.conj(a) * b) / (nrofp - 1) / 2.0 / nrofp
    sX2 = sXp.mean(axis=0)
    sY2 = sYp.mean(axis=0)
    cXY = cXYp.mean(axis=0)

    X = Xf.mean(axis=1).mean(axis=0)
    Y = Yf.mean(axis=1).mean(axis=0)
    FRF = Y / X
    return X, Y, FRF, freq, Gbla, sX2, sY2, cXY


def time2bla_mimo(x, y, ms, M):
    """Robust MIMO Best Linear Approximation (port of ``@iodata/time2bla``).

    Parameters
    ----------
    x, y : (N, nch, ne) arrays
        ``ne = M * nu`` experiments ordered **realization-major** (realization 1
        with its ``nu`` orthogonal experiments, then realization 2, ...).
        Each experiment is periodic with >= 2 periods; different realizations
        use different random phases.
    ms : multisine (carries the excited lines ``ex``)
    M : int   number of realizations

    Returns
    -------
    dict with ``G`` (:class:`FrfData`, the BLA), ``freq``, ``sG_total``,
    ``sG_noise``, ``sG_nl`` (= sqrt(max(total^2 - noise^2, 0)): the stochastic
    nonlinear distortion std **on the BLA**, the mean over the ``M``
    realizations), ``sG_s`` (= sqrt(M)*sG_nl: the std of the stochastic
    nonlinear distortions of **one** realization; same quantity as ``Gbla[3]``
    of :func:`time2bla`), ``M``, ``nrofp``.

    SISO/SIMO data (one experiment per realization, ``x`` of shape
    ``(N, 1, M)`` or ``(N, M)``) is accepted as well.
    """
    from ..nonparametric.time2frf_ml import time2frf_ml

    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    if x.ndim == 2:                                   # (N, M): SISO realizations
        x = x[:, None, :]
    if y.ndim == 2:
        y = y[:, None, :]
    ne = x.shape[2]
    if ne % M != 0:
        raise ValueError(f"ne ({ne}) must be a multiple of M ({M}).")
    nper = ne // M                                    # experiments per realization

    Gall = Vn = None
    freq = None
    nrofp = None
    for m in range(M):
        idx = slice(m * nper, (m + 1) * nper)
        xm, ym = x[:, :, idx], y[:, :, idx]
        if xm.shape[1] == 1 and xm.shape[2] == 1:     # SISO/SIMO: matrix core
            xm, ym = xm[:, :, 0], ym[:, :, 0]
        Pm = time2frf_ml(xm, ym, ms)
        if m == 0:
            ny, nu, nl = Pm.response.shape
            Gall = np.zeros((ny, nu, nl, M), dtype=complex)
            Vn = np.zeros((ny, nu, nl, M))
            freq = Pm.freq
            nrofp = Pm.userdata.nrofp
        Gall[:, :, :, m] = Pm.response
        sGm = np.asarray(Pm.userdata.sG)
        if sGm.ndim == 2:                             # SISO/SIMO core: (nl, ny)
            sGm = sGm.T.reshape(ny, 1, nl)
        Vn[:, :, :, m] = sGm ** 2

    Gbla = Gall.mean(axis=3)
    Vtot = np.var(Gall, axis=3, ddof=1) / M           # var of the mean (noise+NL)
    Vnoise = Vn.mean(axis=3) / M
    Vnl = np.maximum(Vtot - Vnoise, 0.0)

    ud = UserData(sG=np.sqrt(Vtot), method="bla", nrofp=nrofp)
    return {"G": FrfData(Gbla, freq, userdata=ud), "freq": freq,
            "sG_total": np.sqrt(Vtot), "sG_noise": np.sqrt(Vnoise),
            "sG_nl": np.sqrt(Vnl), "sG_s": np.sqrt(M * Vnl),
            "M": M, "nrofp": nrofp}
