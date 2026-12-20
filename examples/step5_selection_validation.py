"""Step 5 - Selection & validation (Python port of
``Examples/Step_6_SelectionValidation.m``).

Estimates the SIMO model with the classical (positional) calling convention and
runs the three validation tests: residual whiteness, cost function and
chi-squared.

Reading the result: this motor bench is measured with a very low noise level
(FRF signal-to-noise ratio 35-44 dB), so all three tests reject every model.
The linear model is adequate as a linear model (its error is about 19 dB below
the FRF), but the residual is not noise: it is partly a smooth model error of
this 4th-order structure and partly a line-to-line ripple of the FRF (about
15 dB above the noise) that repeats in every period of the periodic excitation
- as nonlinear distortions do (see Step 3) - and is therefore not part of the
noise variance.  Compare Fig. 11-8 of Pintelon & Schoukens (2012).
"""

import numpy as np
import matplotlib.pyplot as plt

import fditools as fdi
from _data import load_typeA
from _plot import save_fig, show


def main():
    ms, u, y = load_typeA()
    fs, df, fl, fh = ms.harm.fs, ms.harm.df, ms.harm.fl, ms.harm.fh
    x, _ = fdi.pretreat(u, ms.nrofs, fs, 1, 0)
    y, _ = fdi.pretreat(y, ms.nrofs, fs, 1, 0)

    # non-parametric FRF (classical positional convention)
    X, Y, FRFs, FRFn, freq, sX2, sY2, cXY, sCR = fdi.time2frf_ml(
        x, y, fs=fs, fl=fl, fh=fh, df=df)

    n = 4
    mh = np.array([[2], [0]])
    ml = np.array([[0], [0]])
    relvar, itr, GN, cORd, relax = 1e-10, 500, 0, "c", 1.0
    FRF_W = np.ones_like(FRFs, dtype=float)

    SYS = {}
    SYS["nls"], SYS["wls"] = fdi.nlsfdi(FRFs, freq, FRF_W, n, mh, ml,
                                        itr, relvar, GN, cORd, fs)
    SYS["ml"], SYS["ls"] = fdi.mlfdi(X, Y, freq, sX2, sY2, cXY, n, mh, ml,
                                     itr, relvar, GN, cORd, fs)
    SYS["btls"], SYS["gtls"] = fdi.btlsfdi(X, Y, freq, n, mh, ml, sY2, sX2, cXY,
                                           relax, itr, relvar, cORd, fs)

    nrofp = x.shape[0] / fs * df

    # ----- Test 1: residual whiteness ----------------------------------
    lags, corr, cb50, frac50, tag, cb95, frac95 = fdi.residtest(
        x, y, freq, FRFs, SYS, sCR, fs)
    # A residual that is only noise exceeds the 50% / 95% bounds at about
    # 50% / 5% of the lags and has a lag-0 value of about 1.
    fig1, axs = plt.subplots(1, 2, figsize=(11, 4))
    for o in range(2):
        for m in range(corr.shape[1]):
            axs[o].semilogy(lags, corr[:, m, o], ".", ms=2,
                            label=f"{tag[o][m]} (>95%: {frac95[m, o]:.0f}%)")
        axs[o].semilogy(lags, cb95, "k", lw=0.8, label="95% bound")
        axs[o].semilogy(lags, cb50, "k--", lw=0.8, label="50% bound")
        axs[o].set_title(f"output {o + 1} residual whiteness")
        axs[o].set_xlabel("lag number")
        axs[o].set_ylabel("|residual autocorrelation|")
        axs[o].legend(fontsize=7)
    save_fig(fig1, "step5_residuals.png")

    # ----- Test 2: cost function ---------------------------------------
    cost, intv, tagc = fdi.costtest(X, Y, freq, sX2, sY2, cXY, SYS, relax, nrofp)
    fig2, ax = plt.subplots(figsize=(8, 4))
    width = 0.35
    xpos = np.arange(len(tagc))
    for h in range(cost.shape[1]):
        ax.bar(xpos + (h - 0.5) * width, cost[:, h], width, label=f"H{h + 1}1")
    # 95% interval of the ML cost if the residual were noise only (eq. 11-14);
    # logarithmic axis: the costs are orders of magnitude above the interval,
    # but the ranking of the estimators is still visible.
    ax.axhline(intv[1], color="k", ls="--", label="95% interval (noise only)")
    ax.axhline(intv[0], color="k", ls="--")
    ax.set_yscale("log")
    ax.set_xticks(xpos)
    ax.set_xticklabels(tagc)
    ax.set_ylim(intv[0] / 3, cost.max() * 3)
    ax.set_ylabel("ML cost")
    ax.set_title("Estimator selection: residual cost")
    ax.legend(fontsize=8)
    save_fig(fig2, "step5_cost.png")

    # ----- Test 3: chi-squared -----------------------------------------
    err, var, tagx = fdi.chi2test(X, Y, freq, FRFs, sCR, SYS)
    fig3, axs = plt.subplots(2, 1, figsize=(8, 7), sharex=True)
    for o in range(2):
        for m in range(err.shape[1]):
            axs[o].loglog(freq, err[:, m, o], lw=0.8, label=tagx[o][m])
        axs[o].loglog(freq, var[:, o], "k", lw=1.2, label="95% bound")
        axs[o].set_ylabel(f"output {o + 1}  $|G - G_{{model}}|^2$")
        axs[o].legend(fontsize=7, ncol=2)
    axs[1].set_xlabel("frequency [Hz]")
    fig3.suptitle("Chi-squared modelling error")
    save_fig(fig3, "step5_chi2.png")

    # ----- Summary: FRF, model error and measurement uncertainty -------
    # The model error of the ML model is well below the FRF, but well above
    # the measurement uncertainty sigma_G: what remains is not noise.
    sG = np.sqrt(2.0) * sCR
    Gml = fdi.hfrf(SYS["ml"], freq)
    fig4, axs = plt.subplots(2, 1, figsize=(8, 7), sharex=True)
    for o in range(2):
        e = FRFs[:, o] - Gml[:, o]
        axs[o].semilogx(freq, fdi.dbm(FRFs[:, o]), label="FRF")
        axs[o].semilogx(freq, fdi.dbm(e), label=r"$|G - G_{ML}|$")
        axs[o].semilogx(freq, fdi.dbm(sG[:, o]), "k--", label=r"$\sigma_{\hat{G}}$")
        axs[o].set_ylabel(f"output {o + 1} [dB]")
        print(f"output {o + 1}: median model error "
              f"{np.median(fdi.dbm(FRFs[:, o]) - fdi.dbm(e)):.1f} dB below the FRF, "
              f"{np.median(fdi.dbm(e) - fdi.dbm(sG[:, o])):.1f} dB above sigma_G")
    axs[0].legend(fontsize=8)
    axs[1].set_xlabel("frequency [Hz]")
    fig4.suptitle("FRF, model error (ML) and measurement uncertainty")
    save_fig(fig4, "step5_summary.png")

    show()


if __name__ == "__main__":
    main()
