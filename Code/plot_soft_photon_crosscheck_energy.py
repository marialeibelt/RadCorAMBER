#!/usr/bin/env python3
"""Soft-photon cross-check on a common energy axis, ONE panel (2026-12-15; successor of plot_soft_photon_crosscheck.py).

Same four series as the 07_12 plot, but the xi_c points are shifted to their lab energy, so a photon cut and "its"
xi_c sit at the same x (Maria 15.12.: "xi_c = 1e-5 should lie at the 1 MeV photon cut"):
  - photon-cut runs (R only, E_gamma > eps):   x = log10(eps / MeV)
  - xi_c runs (NLO0 + R, no cut):               x = log10(xi_c * 100.469 GeV / MeV)  (lab energy of a forward photon)
Because the two references (eps = 10 MeV, xi_c = 1) are 4 decades apart on this axis, absolute values are shown
instead of "change relative to the first point":
  - R(E_gamma > eps)           [ub]  photon part above the cut
  - R(xi_c)                    [ub]  photon part above the FKS boundary -> lies on the cut points where both are soft
  - NLO0(xi_c) - sigma_NLO     [ub]  mirror image of R(xi_c)
  - (NLO0 + R)(xi_c) - sigma_NLO     stays 0 (FKS: independent of xi_c)
  sigma_NLO = (NLO0 + R)(xi_c = 1).
Errors: only the own error of each point. The error of sigma_NLO is the same for all points (one common shift) and is
absorbed by the fit offset; adding it to every point (until 18.12.) made the NLO0 errors ~3x too large (chi2/ndf 1.3/10).
Linear fits in log10(E) with the own errors of the points; the photon-cut fit only uses eps <= 100 MeV (soft region),
the xi_c fits use all points (R(xi_c) is linear in log xi_c by construction).
New runs from softphoton_runs.py are included automatically once they are finished.

Output: McMule_Results/Figures/15_12_soft_photon/15_12_soft_photon_crosscheck_energy.png (+ values .txt)
        and ..._pulls.png / ..._residuals.png with a panel below: (point - own fit) / error, or point - fit in nb.
"""
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).resolve().parent))
from plot_style import apply_style, COLORS  # noqa: E402
import softphoton_runs as S  # noqa: E402

apply_style()
OUT = S.BASE / "McMule_Results/Figures/15_12_soft_photon"
SOFT_MAX = 100.0  # MeV: photon-cut points used in the fit (soft log holds up to ~100 MeV, Erkenntnisse KW51)
ENAMES = {-6: "1 eV", -5: "10 eV", -4: "0.1 keV", -3: "1 keV", -2: "10 keV", -1: "0.1 MeV", 0: "1 MeV",
          1: "10 MeV", 2: "100 MeV", 3: "1 GeV", 4: "10 GeV", 5: "100 GeV"}


def fit(x, y, e):
    A = np.vstack([x, np.ones_like(x)]).T
    W = np.diag(1 / e ** 2)
    cov = np.linalg.inv(A.T @ W @ A)
    p = cov @ A.T @ W @ y
    chi2 = float(np.sum(((A @ p - y) / e) ** 2))
    return p, np.sqrt(np.diag(cov)), chi2, len(x) - 2


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    cuts = S.available_cuts()
    xis = S.available_xis()
    sig, sig_e = S.value(dict(xis)[1.0], "mp2mpNLO0", "mp2mpR")

    xc = np.array([np.log10(c) for c, _, _ in cuts])
    rc = np.array([S.value(r, "mp2mpR") for _, _, r in cuts])
    xx = np.array([np.log10(x * S.E_PER_XI) for x, _ in xis])
    rx = np.array([S.value(r, "mp2mpR") for _, r in xis])
    nx = np.array([S.value(r, "mp2mpNLO0") for _, r in xis])
    sx = np.array([S.value(r, "mp2mpNLO0", "mp2mpR") for _, r in xis])

    # (x, y, err, used in fit, label, color, marker, linestyle, zorder): the photon-cut series is drawn on top
    # (dashed line) of R(xi_c) (solid line), so both stay visible where they coincide (Maria 18.12.)
    series = [
        (xx, rx[:, 0], rx[:, 1], np.ones(len(xx), bool),
         r"R($\xi_c$)", COLORS["R"], "s", "-", 3),
        (xx, nx[:, 0] - sig, nx[:, 1], np.ones(len(xx), bool),
         r"NLO0($\xi_c$) − $\sigma_{NLO}$", COLORS["F"], "^", "--", 3),
        (xx, sx[:, 0] - sig, sx[:, 1], np.ones(len(xx), bool),
         r"(NLO0 + R)($\xi_c$) − $\sigma_{NLO}$", COLORS["LO"], "D", ":", 3),
        (xc, rc[:, 0], rc[:, 1], xc <= np.log10(SOFT_MAX) + 1e-9,
         r"R($E_\gamma^{\mathrm{lab}}$ > ε)", COLORS["SUM"], "o", "--", 5),
    ]
    fits = [fit(x[u], y[u], e[u]) for x, y, e, u, *_ in series]
    lines = [f"sigma_NLO = {sig:.4f} +- {sig_e:.4f} ub"]
    for (x, y, e, use, label, *_), (p, pe, chi2, ndf) in zip(series, fits):
        lines.append(f"{label}: slope {p[0]:+.5f} +- {pe[0]:.5f} ub/decade, chi2/ndf {chi2:.2f}/{ndf}")
        for xi_, yi, ei, ui in zip(x, y, e, use):
            pull = (yi - (p[0] * xi_ + p[1])) / ei
            lines.append(f"    x = {xi_:+.3f}  y = {yi:+.5f} +- {ei:.5f} ub  pull {pull:+.2f}" + ("" if ui else "  (not in fit)"))
    for panel in (None, "residuals"):                 # pulls version dropped (Maria deleted it, 20.12.)
        draw(series, fits, xc, xx, panel)
    (OUT / "15_12_soft_photon_crosscheck_energy.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


def draw(series, fits, xc, xx, panel):
    """panel: None (one panel), 'pulls' ((point - fit) / error) or 'residuals' (point - fit in ub, with error bars)."""
    with_pulls = panel is not None
    xmin = min(xc.min(), xx.min()) - 0.4
    xmax = max(xc.max(), xx.max()) + 0.4
    grid = np.linspace(xmin, xmax, 100)
    if with_pulls:
        fig, (ax, axp) = plt.subplots(2, 1, figsize=(13, 11), sharex=True,
                                      gridspec_kw=dict(height_ratios=[3, 1.1], hspace=0.06))
    else:
        fig, ax = plt.subplots(figsize=(13, 8.5))
    handles = []
    for (x, y, e, use, label, color, marker, ls, z), (p, pe, chi2, ndf) in zip(series, fits):
        # all fit lines below all markers (else the dashed line shows through the open circle); photon cut line on top
        ax.plot(grid, p[0] * grid + p[1], ls=ls, color=color, lw=2, zorder=2 + 0.1 * z)
        circ = marker == "o"
        # filled circle smaller than the square below (square stays visible around it)
        ax.errorbar(x, y, yerr=e, fmt=marker, color=color, ms=7 if circ else 10, capsize=4,
                    zorder=z + 1)
        h, = ax.plot([], [], ls=ls, color=color, lw=2, marker=marker, ms=7 if circ else 9,
                     label=f"{label}\n   slope ({p[0]:+.5f} ± {pe[0]:.5f}) µb per decade")
        handles.append(h)
    ax.axhline(0, color=COLORS["REF"], lw=1)

    # bottom axis: boundary energy (photon cut eps, or xi_c * 100.5 GeV)
    ticks = np.arange(int(np.ceil(xmin)), int(np.floor(xmax)) + 1)
    xlab = r"photon cut ε  (≈ $\xi_c \cdot 100.5$ GeV for forward photons)"
    axb = axp if with_pulls else ax
    axb.set_xticks(ticks)
    axb.set_xticklabels([ENAMES.get(int(t), "") for t in ticks], fontsize=14)
    axb.set_xlabel(xlab, fontsize=15)
    # top axis: xi_c at the same positions
    top = ax.secondary_xaxis("top", functions=(lambda v: v, lambda v: v))
    xi_dec = [10.0 ** k for k in range(-12, 1) if xmin <= np.log10(10.0 ** k * S.E_PER_XI) <= xmax]
    top.set_xticks([np.log10(x * S.E_PER_XI) for x in xi_dec])
    top.set_xticklabels([S.fmt_pow10(x) for x in xi_dec], fontsize=14)
    top.set_xlabel(r"FKS parameter $\xi_c$", fontsize=15, labelpad=10)
    ax.set_xlim(xmin, xmax)
    ax.set_ylabel("cross section [µb]")
    ax.set_title("Photon cut and FKS boundary", pad=20)
    leg_cut = ax.legend(handles=handles[3:], fontsize=12, loc="lower right", title="photon cut ε:",
                        title_fontsize=13, alignment="left", frameon=True, facecolor="white", framealpha=1.0)
    ax.add_artist(leg_cut)
    ax.legend(handles=handles[:3], fontsize=12, loc="upper right", title=r"FKS boundary $\xi_c$:",
              title_fontsize=13, alignment="left", frameon=True, facecolor="white", framealpha=1.0)
    ax.tick_params(labelsize=14)

    # stronger grid than the global style (alpha 0.30): still visible when the figure is scaled down in the thesis
    for a in ([ax, axp] if with_pulls else [ax]):
        a.grid(True, alpha=0.7, lw=0.9)
    name = "15_12_soft_photon_crosscheck_energy"
    if panel == "pulls":
        # pulls (point - own fit) / own error, only for the points in the fit; all series at their true x
        # (no shift, Maria 18.12.), small markers of equal size
        axp.axhspan(-1, 1, color=COLORS["BAND"], alpha=0.35, lw=0, zorder=0)
        for yy in (-2, 2):
            axp.axhline(yy, color=COLORS["REF"], lw=0.8, ls=":")
        axp.axhline(0, color=COLORS["REF"], lw=1)
        for (x, y, e, use, label, color, marker, ls, z), (p, *_) in zip(series, fits):
            pull = (y - (p[0] * x + p[1])) / e
            axp.plot(x[use], pull[use], marker, color=color, ms=6, zorder=z)
        lim = 3.5
        axp.set_ylim(-lim, lim)
        axp.set_yticks([-3, -2, -1, 0, 1, 2, 3])
        axp.set_ylabel("pull [σ]", fontsize=15)
        axp.tick_params(labelsize=14)
        ax.tick_params(axis="x", labelbottom=False)
        name += "_pulls"
    elif panel == "residuals":
        # residuals point - own fit in nb with the point's error bar (Maria 18.12.: deviation in ub easier to read than
        # pulls); only the points in the fit, no shift in x
        axp.axhline(0, color=COLORS["REF"], lw=1)
        for (x, y, e, use, label, color, marker, ls, z), (p, *_) in zip(series, fits):
            res = (y - (p[0] * x + p[1])) * 1e3                      # ub -> nb
            axp.errorbar(x[use], res[use], yerr=e[use] * 1e3, fmt=marker, color=color, ms=6, capsize=3, lw=1.2, zorder=z)
        axp.set_ylabel("point − fit [nb]", fontsize=15)
        axp.tick_params(labelsize=14)
        ax.tick_params(axis="x", labelbottom=False)
        name += "_residuals"

    fig.savefig(OUT / f"{name}.png")
    plt.close(fig)
    print(f"Saved {OUT / (name + '.png')}")


if __name__ == "__main__":
    main()
