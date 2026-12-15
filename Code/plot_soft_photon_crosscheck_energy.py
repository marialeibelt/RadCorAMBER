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
Linear fits in log10(E) with the own errors of the points; the photon-cut fit only uses eps <= 10 MeV (soft region),
the xi_c fits use all points (R(xi_c) is linear in log xi_c by construction).
New runs from softphoton_runs.py are included automatically once they are finished.

Output: McMule_Results/Figures/15_12_soft_photon/15_12_soft_photon_crosscheck_energy.png (+ values .txt)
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
SOFT_MAX = 10.0   # MeV: photon-cut points used in the fit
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

    series = [
        (xc, rc[:, 0], rc[:, 1], xc <= np.log10(SOFT_MAX) + 1e-9,
         r"R($E_\gamma^{\mathrm{lab}}$ > ε)", COLORS["SUM"], "o", "-"),
        (xx, rx[:, 0], rx[:, 1], np.ones(len(xx), bool),
         r"R($\xi_c$)", COLORS["R"], "s", "--"),
        (xx, nx[:, 0] - sig, np.hypot(nx[:, 1], sig_e), np.ones(len(xx), bool),
         r"NLO0($\xi_c$) − $\sigma_{NLO}$", COLORS["F"], "^", "--"),
        (xx, sx[:, 0] - sig, np.hypot(sx[:, 1], sig_e), np.ones(len(xx), bool),
         r"(NLO0 + R)($\xi_c$) − $\sigma_{NLO}$", COLORS["LO"], "D", ":"),
    ]
    xmin = min(xc.min(), xx.min()) - 0.4
    xmax = max(xc.max(), xx.max()) + 0.4
    grid = np.linspace(xmin, xmax, 100)

    fig, ax = plt.subplots(figsize=(13, 8.5))
    lines = [f"sigma_NLO = {sig:.4f} +- {sig_e:.4f} ub"]
    handles = []
    for x, y, e, use, label, color, marker, ls in series:
        p, pe, chi2, ndf = fit(x[use], y[use], e[use])
        ax.errorbar(x, y, yerr=e, fmt=marker, color=color, ms=10, capsize=4, zorder=3)
        h, = ax.plot(grid, p[0] * grid + p[1], ls=ls, color=color, lw=2, marker=marker, ms=9,
                     markevery=[], label=f"{label}\n   slope ({p[0]:+.4f} ± {pe[0]:.4f}) µb per decade")
        handles.append(h)
        lines.append(f"{label}: slope {p[0]:+.5f} +- {pe[0]:.5f} ub/decade, chi2/ndf {chi2:.2f}/{ndf}")
        for xi_, yi, ei in zip(x, y, e):
            lines.append(f"    x = {xi_:+.3f}  y = {yi:+.5f} +- {ei:.5f} ub")
    ax.axhline(0, color=COLORS["REF"], lw=1)

    # bottom axis: boundary energy (photon cut eps, or xi_c * 100.5 GeV)
    ticks = np.arange(int(np.ceil(xmin)), int(np.floor(xmax)) + 1)
    ax.set_xticks(ticks)
    ax.set_xticklabels([ENAMES.get(int(t), "") for t in ticks], fontsize=14)
    ax.set_xlabel(r"photon cut ε  (≈ $\xi_c \cdot 100.5$ GeV for forward photons)", fontsize=15)
    # top axis: xi_c at the same positions
    top = ax.secondary_xaxis("top", functions=(lambda v: v, lambda v: v))
    xi_dec = [10.0 ** k for k in range(-12, 1) if xmin <= np.log10(10.0 ** k * S.E_PER_XI) <= xmax]
    top.set_xticks([np.log10(x * S.E_PER_XI) for x in xi_dec])
    top.set_xticklabels([S.fmt_pow10(x) for x in xi_dec], fontsize=14)
    top.set_xlabel(r"FKS parameter $\xi_c$", fontsize=15, labelpad=10)
    ax.set_xlim(xmin, xmax)
    ax.set_ylabel("cross section [µb]")
    ax.set_title("Photon cut and FKS boundary", pad=20)
    leg_cut = ax.legend(handles=handles[:1], fontsize=12, loc="lower right", title="photon cut ε:",
                        title_fontsize=13, alignment="left", frameon=True, facecolor="white", framealpha=1.0)
    ax.add_artist(leg_cut)
    ax.legend(handles=handles[1:], fontsize=12, loc="upper right", title=r"FKS boundary $\xi_c$:",
              title_fontsize=13, alignment="left", frameon=True, facecolor="white", framealpha=1.0)
    ax.tick_params(labelsize=14)

    fig.savefig(OUT / "15_12_soft_photon_crosscheck_energy.png")
    plt.close(fig)
    lines.append(f"Saved {OUT / '15_12_soft_photon_crosscheck_energy.png'}")
    (OUT / "15_12_soft_photon_crosscheck_energy.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
