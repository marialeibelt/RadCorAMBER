#!/usr/bin/env python3
"""Soft-photon cross-check: the same 0.69 ub per decade in three independent places (2026-12-07).

1. Photon-cut scan: sigma_R(E_gamma > eps) grows by ~0.69 ub per decade of the lab cut eps
   (R-only runs with userfile_Ronly_Ecut*.f95, xi_c = 1).
2. xi_c variation, R piece: R(xi_c) grows by the same amount per decade of xi_c.
3. xi_c variation, NLO0 piece: NLO0(xi_c) shrinks by exactly the same amount;
   NLO0 + R stays constant (FKS).

x axis: number of decades below the reference (eps = 10 MeV, xi_c = 1); y axis: change of the cross section.
Output: McMule_Results/Figures/07_12_soft_photon_crosscheck/07_12_soft_photon_crosscheck.png
"""
import contextlib
import io
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pymule import setup, sigma, mergefks, conv

sys.path.insert(0, str(Path(__file__).resolve().parent))
from plot_style import apply_style, COLORS  # noqa: E402

apply_style()

BASE = Path("/nfs/momos/user/mleibelt")
OUT = BASE / "McMule_Results/Figures/07_12_soft_photon_crosscheck"
CUTS = [(10.0, "evtgen_03_12_Ronly_Ecut10MeV"), (1.0, "evtgen_30_11_Ronly_Ecut1MeV"),
        (0.1, "evtgen_03_12_Ronly_Ecut1e-1MeV"), (1e-2, "evtgen_03_12_Ronly_Ecut1e-2MeV"),
        (1e-3, "evtgen_03_12_Ronly_Ecut1e-3MeV"), (1e-4, "evtgen_03_12_Ronly_Ecut1e-4MeV")]
XIC = [(1.0, "evtgen_24_11_NLO0corrected"), (0.1, "evtgen_25_11_xi01_NLO0corrected"),
       (0.001, "evtgen_03_12_xi0001_NLO0R")]


def val(run, *pieces):
    with contextlib.redirect_stdout(io.StringIO()):
        setup(folder=str(BASE / run / "out"))
        rec = mergefks(*[sigma(p) for p in pieces]) * conv
    return np.array(rec["value"][:2], dtype=float)


def fit(x, y, e):
    A = np.vstack([x, np.ones_like(x)]).T
    W = np.diag(1 / e ** 2)
    cov = np.linalg.inv(A.T @ W @ A)
    p = cov @ A.T @ W @ y
    return p, np.sqrt(np.diag(cov))


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    cut = np.array([[-np.log10(c / 10.0), *val(r, "mp2mpR")] for c, r in CUTS])
    xr = np.array([[-np.log10(x), *val(r, "mp2mpR")] for x, r in XIC])
    xn = np.array([[-np.log10(x), *val(r, "mp2mpNLO0")] for x, r in XIC])
    xs = np.array([[-np.log10(x), *val(r, "mp2mpNLO0", "mp2mpR")] for x, r in XIC])

    series = [
        (cut, r"R($E_\gamma^{\mathrm{lab}}$ > ε) − R(ε = 10 MeV)   [x = −log$_{10}$(ε / 10 MeV)]", COLORS["SUM"], "o", "-"),
        (xr, r"R($\xi_c$) − R($\xi_c$ = 1)   [x = −log$_{10}\xi_c$]", COLORS["R"], "s", "--"),
        (xn, r"NLO0($\xi_c$) − NLO0($\xi_c$ = 1)   [x = −log$_{10}\xi_c$]", COLORS["F"], "^", "--"),
        (xs, r"(NLO0 + R)($\xi_c$) − (NLO0 + R)($\xi_c$ = 1)", COLORS["LO"], "D", ":"),
    ]
    fig, ax = plt.subplots(figsize=(13, 8.5))
    xx = np.linspace(-0.3, 5.3, 50)
    lines = []
    for d, label, color, marker, ls in series:
        y = d[:, 1] - d[0, 1]
        e = np.hypot(d[:, 2], d[0, 2])
        e[0] = d[0, 2]
        p, pe = fit(d[:, 0], y, e)
        ax.errorbar(d[:, 0], y, yerr=e, fmt=marker, color=color, ms=10, capsize=4, zorder=3)
        ax.plot(xx, p[0] * xx + p[1], ls=ls, color=color, lw=2,
                label=f"{label}\n   slope {p[0]:+.4f} ± {pe[0]:.4f} µb per decade")
        lines.append(f"{label}: slope {p[0]:+.5f} +- {pe[0]:.5f} ub/decade")
    ax.axhline(0, color=COLORS["REF"], lw=1)
    # reference lines y = +-0.69 x (t = 0 because every series is shown relative to its reference point)
    k = 0.69
    for sgn, ypos in ((+1, 1), (-1, -1)):
        ax.plot(xx, sgn * k * xx, color="black", lw=1.0, ls=(0, (6, 3)), alpha=0.6, zorder=1)
    ax.text(4.55, 0.69 * 4.55 - 0.45, r"$y = +0.69\,x$", fontsize=15, rotation=0)
    ax.text(4.55, -0.69 * 4.55 + 0.25, r"$y = -0.69\,x$", fontsize=15, rotation=0)
    ax.text(2.6, 3.55, r"thin black: $y = \pm 0.69\,x + t$ with $t = 0$" "\n(all curves start at 0 at the reference)",
            fontsize=12, color="#444444")
    ticks = np.arange(0, 6)
    eps_lab = ["10 MeV", "1 MeV", "0.1 MeV", "10 keV", "1 keV", "0.1 keV"]
    xic_lab = ["1", "0.1", "0.01", r"10$^{-3}$", r"10$^{-4}$", r"10$^{-5}$"]
    xic_e = ["≈100 GeV", "≈10 GeV", "≈1 GeV", "≈100 MeV", "≈10 MeV", "≈1 MeV"]
    # bottom axis: photon cut eps (lab energy) -> pink circles
    ax.set_xticks(ticks)
    ax.set_xticklabels([f"{t}\nε = {a}" for t, a in zip(ticks, eps_lab)], fontsize=12)
    ax.set_xlabel("photon-energy cut ε (lab), for the pink points  —  "
                  "x = number of decades below the reference (dimensionless)", fontsize=13)
    # top axis: FKS parameter xi_c -> orange squares / blue triangles / green diamonds
    top = ax.secondary_xaxis("top")
    top.set_xticks(ticks)
    top.set_xticklabels([rf"$\xi_c$ = {b}" + f"\n({c})" for b, c in zip(xic_lab, xic_e)], fontsize=12)
    top.set_xlabel(r"FKS parameter $\xi_c = 2E^*_\gamma/\sqrt{s}$, for the $\xi_c$ points  —  "
                   r"in brackets: corresponding $E_\gamma^{\mathrm{lab}} \approx \xi_c \cdot 100$ GeV (forward photons)",
                   fontsize=13)
    ax.set_ylabel(r"change of the cross section [µb]")
    ax.set_title("Soft photons: three quantities change by the same 0.69 µb per decade", pad=95)
    ax.legend(fontsize=11, loc="upper left")
    ax.set_xlim(-0.4, 5.4)
    path = OUT / "07_12_soft_photon_crosscheck.png"
    fig.savefig(path)
    plt.close(fig)
    lines.append(f"Saved {path}")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
