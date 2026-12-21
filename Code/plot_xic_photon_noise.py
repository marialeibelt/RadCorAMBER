#!/usr/bin/env python3
"""Photon spectrum dsigma/dlog10(E_gamma) of the R piece for different xi_c (2026-12-07).

Shows how the noise at low photon energy shrinks with smaller xi_c: below xi_c VEGAS samples the
subtracted integrand (photon event minus counter-event), which vanishes for soft photons -> few points
with huge weights -> noisy. Above xi_c the plain 1/k spectrum is sampled -> smooth.
For forward photons E_gamma(lab) ~ xi * 100 GeV, so xi_c = 0.001 corresponds to ~100 MeV.

Runs (logEph histogram needed; the xi_c = 0.1 run of 25.11. has no log histograms):
  xi_c = 1     : evtgen_30_11_Ronly_nocut       (R only, 40 M points per iteration)
  xi_c = 0.001 : evtgen_03_12_xi0001_NLO0R      (R piece, 80 M points per iteration)
  reference    : evtgen_03_12_Ronly_Ecut1e-4MeV (R with E_gamma > 0.1 keV: no counter-events, smooth)
Output: McMule_Results/Figures/07_12_xic_photon_noise/07_12_xic_photon_noise.png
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
OUT = BASE / "McMule_Results/Figures/07_12_xic_photon_noise"
RUNS = [
    ("evtgen_30_11_Ronly_nocut", r"R, $\xi_c$ = 1 (40 M points/iteration)", COLORS["F"], 1.0),
    ("evtgen_03_12_xi0001_NLO0R", r"R, $\xi_c$ = 0.001 (80 M points/iteration)", COLORS["SUM"], 0.001),
]
REF = ("evtgen_03_12_Ronly_Ecut1e-4MeV", r"reference: R with $E_\gamma$ > 0.1 keV (no counter-events)")


def load(run):
    with contextlib.redirect_stdout(io.StringIO()):
        setup(folder=str(RUNS / run / "out"))
        rec = mergefks(sigma("mp2mpR")) * conv
    h = np.asarray(rec["logEph"], dtype=float)[:, :3]
    return h[np.isfinite(h[:, 0])]


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    fig, (ax, axn) = plt.subplots(2, 1, figsize=(12, 10.5), sharex=True, gridspec_kw={"height_ratios": [2, 1.2]})
    href = load(REF[0])
    x = href[:, 0]
    ax.step(x, href[:, 1], where="mid", color="black", lw=1.2, label=REF[1], zorder=3)
    for run, label, color, xic in RUNS:
        h = load(run)
        ax.step(x, h[:, 1], where="mid", color=color, lw=1.3, alpha=0.9, label=label)
        rel = np.where(h[:, 1] != 0, np.abs(h[:, 2] / np.where(h[:, 1] != 0, h[:, 1], 1)), np.nan)
        axn.step(x, 100 * rel, where="mid", color=color, lw=1.3, label=label)
        e_xic = np.log10(xic * 1e5)   # E_lab ~ xi * 100 GeV = xi * 1e5 MeV (forward photons)
        if e_xic < 5.1:
            for a in (ax, axn):
                a.axvline(e_xic, color=color, ls="--", lw=1.4)
            ax.text(e_xic + 0.05, 1.75, rf"$\xi_c$ = {xic:g}" + "\n" + rf"($E_\gamma^{{\mathrm{{lab}}}} \approx$ {xic * 100:g} GeV)",
                    color=color, fontsize=12, va="top")
    relref = np.abs(href[:, 2] / np.where(href[:, 1] != 0, href[:, 1], 1))
    axn.step(x, 100 * relref, where="mid", color="black", lw=1.0, label="reference")
    ax.set_ylim(0, 1.9)
    ax.set_ylabel(r"$d\sigma/d\log_{10}E_\gamma$ [µb]")
    ax.set_title(r"Photon spectrum of the R piece: smaller $\xi_c$ $\rightarrow$ less noise at low $E_\gamma$")
    ax.legend(fontsize=11, loc="upper left")
    axn.set_yscale("log")
    axn.set_ylim(0.1, 300)
    axn.set_ylabel("relative bin error [%]")
    axn.set_xlabel(r"$\log_{10}(E_\gamma^{\mathrm{lab}}$ / MeV$)$")
    fig.text(0.5, -0.02, r"dashed: $E_\gamma^{\mathrm{lab}} \approx \xi_c \cdot 100$ GeV (forward photons)."
             "\nBelow it, R is sampled as photon event − counter-event → few points with large weights → noise.",
             ha="center", va="top", fontsize=13)
    fig.savefig(OUT / "07_12_xic_photon_noise.png")
    plt.close(fig)
    print("Saved", OUT / "07_12_xic_photon_noise.png")


if __name__ == "__main__":
    main()
