#!/usr/bin/env python3
"""Photon-cut scan: log10(E_gamma) spectra of the R-only integrations (2026-12-07).

R-only McMule integrations (event-generator build, xi_c = 1, full kinematics, no beam spread)
with a lab photon-energy cut E_gamma > cut in the userfile (userfile_Ronly_Ecut<cut>.f95), plus the
run without cut (userfile.f95). The cut removes all FKS counter-events (E_gamma = 0), so each cut
run is exactly the real emission above the cut.

Expectation: soft photons ~ 1/E_gamma -> flat in log10(E_gamma); sigma_R(cut) grows by the same
amount (plateau height) per decade of the cut.

Figures (McMule_Results/Figures/07_12_photon_cut_scan/):
  07_12_photon_cut_scan_logEph.png  : dsigma/dlog10(E_gamma) for all cuts + ratio to the 0.1 keV run
                                      (the run without cut is very noisy at low E: there VEGAS samples the
                                      subtracted R, photon event minus counter-event -> few points, huge weights)
  07_12_photon_cut_scan_sigma.png   : sigma_R(E_gamma > cut) vs cut with straight-line fit (= ub per decade)
Values: McMule_Results/Vals/07_12_photon_cut_scan/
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
RUNS = BASE / "McMule_Runs"   # all McMule run folders (moved there 21.12.2026)
OUT = BASE / "McMule_Results/Figures/07_12_photon_cut_scan"
VALS = BASE / "McMule_Results/Vals/07_12_photon_cut_scan"
NOCUT = "evtgen_30_11_Ronly_nocut"
CUTS = [  # (cut in MeV, label, run)
    (10.0, "10 MeV", "evtgen_03_12_Ronly_Ecut10MeV"),
    (1.0, "1 MeV", "evtgen_30_11_Ronly_Ecut1MeV"),
    (0.1, "0.1 MeV", "evtgen_03_12_Ronly_Ecut1e-1MeV"),
    (1e-2, "10 keV", "evtgen_03_12_Ronly_Ecut1e-2MeV"),
    (1e-3, "1 keV", "evtgen_03_12_Ronly_Ecut1e-3MeV"),
    (1e-4, "0.1 keV", "evtgen_03_12_Ronly_Ecut1e-4MeV"),
]


def load(run):
    with contextlib.redirect_stdout(io.StringIO()):
        setup(folder=str(RUNS / run / "out"))
        rec = mergefks(sigma("mp2mpR")) * conv
    h = np.asarray(rec["logEph"], dtype=float)[:, :3]
    return rec["value"], h[np.isfinite(h[:, 0])]


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    VALS.mkdir(parents=True, exist_ok=True)
    _, href = load(NOCUT)
    x = href[:, 0]
    cmap = plt.get_cmap("plasma")
    colors = [cmap(0.08 + 0.8 * i / (len(CUTS) - 1)) for i in range(len(CUTS))]

    # ---- spectra ----
    fig, (ax, axr) = plt.subplots(2, 1, figsize=(12, 10), sharex=True, gridspec_kw={"height_ratios": [2, 1.1]})
    ax.step(x, href[:, 1], where="mid", color="#999999", lw=1.0, alpha=0.8,
            label="no photon cut (noisy: counter-events)", zorder=1)
    vals, hists = [], []
    for (cut, label, run), color in zip(CUTS, colors):
        v, h = load(run)
        vals.append((cut, label, v[0], v[1]))
        hists.append(h)
        ax.step(x, h[:, 1], where="mid", color=color, lw=1.6, label=rf"$E_\gamma$ > {label}", zorder=2)
        ax.axvline(np.log10(cut), color=color, lw=1, ls=":")
    hlow = hists[-1]  # 0.1 keV run: smooth over the whole range above 1e-4 MeV
    for (cut, label, run), color, h in zip(CUTS[:-1], colors[:-1], hists[:-1]):
        ok = (x > np.log10(cut) + 0.05) & (hlow[:, 1] != 0)
        ratio = np.full_like(x, np.nan)
        ratio[ok] = h[ok, 1] / hlow[ok, 1]
        axr.step(x, ratio, where="mid", color=color, lw=1.2, label=rf"$E_\gamma$ > {label}")
    plateau = np.mean([(vals[i][2] - vals[i - 1][2]) for i in range(1, len(vals))])
    ax.axhline(plateau, color=COLORS["REF"], ls="--", lw=1.3)
    ax.text(-1.0, plateau * 0.78, f"plateau = {plateau:.4f} µb per decade (mean step of the integrated values)",
            color=COLORS["REF"], fontsize=12)
    ax.set_ylabel(r"$d\sigma/d\log_{10}E_\gamma$ [µb]")
    ax.set_title("Photon spectrum of the R piece for different photon-energy cuts")
    ax.set_ylim(0, 1.9)
    ax.legend(fontsize=11, ncol=2, loc="upper left")
    axr.axhline(1, color=COLORS["REF"], ls="--", lw=1)
    axr.set_ylim(0.9, 1.1)
    axr.set_ylabel("ratio to\n0.1 keV run")
    axr.set_xlabel(r"$\log_{10}(E_\gamma^{\mathrm{lab}}$ / MeV$)$")
    fig.savefig(OUT / "07_12_photon_cut_scan_logEph.png")
    plt.close(fig)

    # ---- sigma_R vs cut ----
    c = np.array([v[0] for v in vals])
    s = np.array([v[2] for v in vals])
    e = np.array([v[3] for v in vals])
    lx = np.log10(c)
    A = np.vstack([lx, np.ones_like(lx)]).T
    W = np.diag(1 / e ** 2)
    cov = np.linalg.inv(A.T @ W @ A)
    slope, icpt = cov @ A.T @ W @ s
    chi2 = np.sum(((s - (slope * lx + icpt)) / e) ** 2)
    fig, ax = plt.subplots(figsize=(10, 6.5))
    ax.errorbar(lx, s, yerr=e, fmt="o", ms=9, color=COLORS["SUM"], capsize=4, label=r"$\sigma_R$($E_\gamma$ > cut)")
    xx = np.linspace(lx.min() - 0.3, lx.max() + 0.3, 50)
    ax.plot(xx, slope * xx + icpt, color=COLORS["F"], lw=1.8,
            label=rf"fit: {-slope:.4f} ± {np.sqrt(cov[0, 0]):.4f} µb per decade ($\chi^2$/ndf = {chi2 / (len(s) - 2):.1f})")
    ax.text(0.03, 0.05, rf"$\sigma_R = {slope:.4f}\,x + {icpt:.4f}$ µb" + "\n" +
            rf"$x = \log_{{10}}(E_{{\mathrm{{cut}}}}$ / MeV$)$" + "\n" +
            rf"$+{-slope:.4f}$ µb per decade lower cut (fit)" + "\n" +
            rf"$t = {icpt:.3f}$ µb $= \sigma_R(E_\gamma > 1$ MeV$)$",
            transform=ax.transAxes, fontsize=13, va="bottom", bbox=dict(boxstyle="round", fc="white", ec="#BBBBBB"))
    for (cut, label, v, _) in vals:
        ax.annotate(f"{v:.3f}", (np.log10(cut), v), textcoords="offset points", xytext=(8, 6), fontsize=11)
    ax.set_xlabel(r"photon cut $\log_{10}(E_{\mathrm{cut}}$ / MeV$)$")
    ax.set_ylabel(r"$\sigma_R$($E_\gamma$ > cut) [µb]")
    ax.set_title("Photon cross section above the cut (linear fit)")
    ax.legend(fontsize=12)
    fig.savefig(OUT / "07_12_photon_cut_scan_sigma.png")
    plt.close(fig)

    lines = ["cut  sigma_R [ub]  error  increase to previous decade"]
    for i, (cut, label, v, err) in enumerate(vals):
        inc = f"{v - vals[i - 1][2]:.4f}" if i else ""
        lines.append(f"{label:>8}  {v:.5f}  {err:.5f}  {inc}")
    lines.append(f"fit: slope {-slope:.5f} +- {np.sqrt(cov[0, 0]):.5f} ub per decade, chi2/ndf {chi2 / (len(s) - 2):.2f}")
    lines.append(f"Figures: {OUT}")
    (VALS / "07_12_photon_cut_scan.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
