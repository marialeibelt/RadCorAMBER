#!/usr/bin/env python3
"""Soft-photon cross-check on a common energy axis (2026-12-15; successor of plot_soft_photon_crosscheck.py).

x axis: boundary energy E_b in the lab
  - photon-cut runs (R only, E_gamma > eps):   E_b = eps
  - xi_c runs (NLO0 + R, no cut):               E_b = xi_c * 100.469 GeV (lab energy of a forward photon)
So a photon cut and "its" xi_c sit at the same x (xi_c = 1e-3 <-> 100 MeV, 1e-5 <-> 1 MeV, ...).

Top: the photon part above the boundary, absolute [ub]
  - R(E_gamma > eps)                 (photon-cut runs)
  - R(xi_c)                          (xi_c runs)
  - sigma_ref - NLO0(xi_c)           (xi_c runs; sigma_ref = (NLO0 + R)(xi_c = 1)) -> lies on R(xi_c) if NLO0 + R is constant
  Linear fits in log10(E_b) with the own errors of the points; the photon-cut fit only uses eps <= 10 MeV (eikonal region).
Bottom: R(E_gamma > eps) - R_fit(xi_c at the same E_b): zero where photon cut and FKS boundary are equivalent
  (eikonal, soft region), non-zero where the real spectrum is no longer eikonal.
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


def fit(x, y, e):
    A = np.vstack([x, np.ones_like(x)]).T
    W = np.diag(1 / e ** 2)
    cov = np.linalg.inv(A.T @ W @ A)
    p = cov @ A.T @ W @ y
    chi2 = float(np.sum(((y - A @ p) / e) ** 2))
    return p, cov, chi2


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    cuts = S.available_cuts()
    xis = S.available_xis()
    cut = np.array([[np.log10(c), *S.value(r, "mp2mpR")] for c, _, r in cuts])
    xr = np.array([[np.log10(x * S.E_PER_XI), *S.value(r, "mp2mpR")] for x, r in xis])
    xn = np.array([[np.log10(x * S.E_PER_XI), *S.value(r, "mp2mpNLO0")] for x, r in xis])
    xs = np.array([[np.log10(x * S.E_PER_XI), *S.value(r, "mp2mpNLO0", "mp2mpR")] for x, r in xis])
    sref, sref_e = xs[0, 1], xs[0, 2]  # xi_c = 1
    xn_m = np.column_stack([xn[:, 0], sref - xn[:, 1], np.hypot(xn[:, 2], sref_e)])
    ctrl = None
    if S.finished(S.CUT_CONTROL[2]):
        ctrl = S.value(S.CUT_CONTROL[2], "mp2mpR")

    fig, (ax, axd) = plt.subplots(2, 1, figsize=(13, 11), sharex=True, gridspec_kw={"height_ratios": [2.2, 1]})
    xx = np.linspace(-6.4, 5.3, 100)
    lines = []

    # xi_c: R(xi_c) and sigma_ref - NLO0(xi_c)
    pr, cr, chr_ = fit(xr[:, 0], xr[:, 1], xr[:, 2])
    pn, cn, chn = fit(xn_m[:, 0], xn_m[:, 1], xn_m[:, 2])
    ps, cs, chs = fit(xs[:, 0], xs[:, 1], xs[:, 2])
    ndf = len(xr) - 2
    ax.plot(xx, pr[0] * xx + pr[1], color=COLORS["R"], lw=2, ls="--", zorder=2)
    ax.errorbar(xr[:, 0], xr[:, 1], yerr=xr[:, 2], fmt="s", ms=11, color=COLORS["R"], capsize=4, zorder=3,
                label=rf"R($\xi_c$)   fit: +{-pr[0]:.4f} ± {np.sqrt(cr[0, 0]):.4f} µb per decade lower, $\chi^2$/ndf = {chr_:.1f}/{ndf}")
    ax.errorbar(xn_m[:, 0], xn_m[:, 1], yerr=xn_m[:, 2], fmt="^", ms=8, color=COLORS["F"], capsize=3, zorder=4,
                label=rf"$\sigma_{{NLO}}$ − NLO0($\xi_c$)   fit: +{-pn[0]:.4f} ± {np.sqrt(cn[0, 0]):.4f} µb per decade lower")
    # photon cut
    soft = cut[:, 0] <= 1.0 + 1e-9  # eps <= 10 MeV
    pc, cc, chc = fit(cut[soft, 0], cut[soft, 1], cut[soft, 2])
    ax.plot(xx, pc[0] * xx + pc[1], color=COLORS["SUM"], lw=1.5, ls=":", zorder=2)
    ax.errorbar(cut[:, 0], cut[:, 1], yerr=cut[:, 2], fmt="o", ms=9, color=COLORS["SUM"], capsize=4, zorder=5,
                label=rf"R($E_\gamma^{{lab}}$ > ε)   fit (ε ≤ 10 MeV): +{-pc[0]:.4f} ± {np.sqrt(cc[0, 0]):.4f} µb per decade lower, "
                      rf"$\chi^2$/ndf = {chc:.1f}/{soft.sum() - 2}")
    if ctrl is not None:
        ax.errorbar([0.0], [ctrl[0]], yerr=[ctrl[1]], fmt="o", ms=14, mfc="none", mec=COLORS["LO"], mew=2, zorder=6,
                    label=rf"control: R($E_\gamma$ > 1 MeV) with $\xi_c$ = 0.001")
    ax.set_ylabel("photon part above the boundary [µb]")
    ax.set_title(r"Photon cut ε vs. FKS boundary $\xi_c$ on a common energy axis", pad=60)
    ax.legend(fontsize=11, loc="upper right")
    ax.text(0.02, 0.04,
            rf"(NLO0 + R)($\xi_c$): slope {ps[0]*1e3:+.2f} ± {np.sqrt(cs[0, 0])*1e3:.2f} nb/decade, "
            rf"$\chi^2$/ndf = {chs:.1f}/{ndf}  → constant",
            transform=ax.transAxes, fontsize=12, color=COLORS["LO"])

    # top axis: xi_c
    top = ax.secondary_xaxis("top", functions=(lambda e: e, lambda e: e))
    kxi = np.arange(-11, 1)
    top.set_xticks(np.log10(10.0 ** kxi * S.E_PER_XI))
    top.set_xticklabels([S.fmt_pow10(10.0 ** k) for k in kxi], fontsize=12)
    top.set_xlabel(r"FKS parameter $\xi_c$, placed at $E_b = \xi_c \cdot 100.5$ GeV (lab energy of a forward photon)", fontsize=13)

    # bottom: photon cut minus the xi_c line at the same energy
    diff = cut[:, 1] - (pr[0] * cut[:, 0] + pr[1])
    derr = np.hypot(cut[:, 2], np.sqrt(cr[0, 0] * cut[:, 0] ** 2 + 2 * cr[0, 1] * cut[:, 0] + cr[1, 1]))
    axd.axhline(0, color=COLORS["REF"], lw=1)
    axd.errorbar(cut[:, 0], diff, yerr=derr, fmt="o", ms=9, color=COLORS["SUM"], capsize=4)
    axd.set_ylabel("R(E$_\\gamma$ > ε) − R$_{fit}$($\\xi_c$)\nat the same $E_b$ [µb]", fontsize=14)
    ticks = np.arange(-6, 6)
    names = ["1 eV", "10 eV", "0.1 keV", "1 keV", "10 keV", "0.1 MeV", "1 MeV", "10 MeV", "100 MeV", "1 GeV", "10 GeV", "100 GeV"]
    axd.set_xticks(ticks)
    axd.set_xticklabels(names, rotation=35, ha="right", fontsize=12)
    axd.set_xlabel(r"boundary energy $E_b$ (lab): photon cut ε, or $\xi_c \cdot 100.5$ GeV")
    axd.set_xlim(-6.4, 5.3)
    fig.savefig(OUT / "15_12_soft_photon_crosscheck_energy.png")
    plt.close(fig)

    lines.append(f"cut runs used: {[c[1] for c in cuts]}")
    lines.append(f"xi runs used: {[x[0] for x in xis]}")
    lines.append(f"R(xi_c) slope {pr[0]:.5f} +- {np.sqrt(cr[0,0]):.5f} ub/decade chi2 {chr_:.2f}/{ndf}")
    lines.append(f"sigma_ref - NLO0 slope {pn[0]:.5f} +- {np.sqrt(cn[0,0]):.5f}")
    lines.append(f"(NLO0+R) slope {ps[0]:.6f} +- {np.sqrt(cs[0,0]):.6f} chi2 {chs:.2f}/{ndf}")
    lines.append(f"R(E>eps) slope (eps<=10 MeV) {-pc[0]:.5f} +- {np.sqrt(cc[0,0]):.5f} chi2 {chc:.2f}/{soft.sum()-2}")
    for (c, lab, _), d, de, v in zip(cuts, diff, derr, cut):
        lines.append(f"  eps {lab:>8}: R = {v[1]:.5f} +- {v[2]:.5f}, minus xi_c line: {d:+.5f} +- {de:.5f} ub")
    if ctrl is not None:
        lines.append(f"control R(E>1 MeV, xi_c=0.001) = {ctrl[0]:.5f} +- {ctrl[1]:.5f}")
    (OUT / "15_12_soft_photon_crosscheck_energy.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
