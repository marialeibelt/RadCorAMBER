#!/usr/bin/env python3
"""Photon spectra from the R-only McMule integrations (Ansatz A / B(a), 2026-11-30).

Compares the log10-histograms of the R piece with and without the soft-photon
cut E_gamma > 1 MeV (lab):
  evtgen_30_11_Ronly_Ecut1MeV  (userfile_Ronly_Ecut1MeV.f95)
  evtgen_30_11_Ronly_nocut     (userfile.f95 with log variables)

Histograms are dsigma/dlog10(x) in microbarn. A soft photon spectrum ~1/E_gamma
is flat in log10(E_gamma).

Output: McMule_Results/Figures/01_12_Ronly_photon/, Vals/01_12_Ronly_photon/
"""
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
TAG = "01_12_Ronly_photon"
OUTFIG = BASE / "McMule_Results" / "Figures" / TAG
OUTVAL = BASE / "McMule_Results" / "Vals" / TAG
RUNS = [
    ("evtgen_30_11_Ronly_nocut", "R, no photon cut", COLORS["R"]),
    ("evtgen_30_11_Ronly_Ecut1MeV", r"R, $E_\gamma > 1$ MeV", COLORS["SUM"]),
]
OLD_RUN = "evtgen_24_11_NLO0corrected"   # R piece, userfile without log variables
HISTS = [
    ("logEph", r"$\log_{10}(E_\gamma^{\mathrm{lab}}$ / MeV$)$",
     r"$d\sigma/d\log_{10}E_\gamma$ [$\mu$b]", "Photon energy (R piece)"),
    ("logth5", r"$\log_{10}(\theta_\gamma$ / rad$)$",
     r"$d\sigma/d\log_{10}\theta_\gamma$ [$\mu$b]", "Photon angle (R piece)"),
    ("logth35", r"$\log_{10}(\theta_{\mu\gamma}$ / rad$)$",
     r"$d\sigma/d\log_{10}\theta_{\mu\gamma}$ [$\mu$b]", "Photon - muon angle (R piece)"),
]


def load(run):
    setup(folder=str(RUNS / run / "out"))
    rec = mergefks(sigma("mp2mpR")) * conv
    return rec


def main():
    OUTFIG.mkdir(parents=True, exist_ok=True)
    OUTVAL.mkdir(parents=True, exist_ok=True)
    recs = {run: load(run) for run, _, _ in RUNS}
    lines = []
    for run, label, _ in RUNS:
        v, e = map(float, recs[run].value[:2])
        lines.append(f"{run}: sigma_R = {v:.6g} +- {e:.3g} ub ({label})")
    for key, xlabel, ylabel, title in HISTS:
        fig, ax = plt.subplots(figsize=(10, 6))
        for run, label, color in RUNS:
            h = np.asarray(recs[run][key], dtype=float)[1:-1, :3]
            x, y, err = h[:, 0], h[:, 1], h[:, 2]
            ax.step(x, y, where="mid", color=color, label=label, zorder=3)
            ax.fill_between(x, y - err, y + err, step="mid", color=color, alpha=0.25)
            np.savetxt(OUTVAL / f"{TAG}_{key}_{run}.tsv", h, fmt="%.10e",
                       header=f"{key}  dsigma/dx[ub]  error[ub]   ({label})")
            if key == "logEph":
                for lo, hi in ((-2, -1), (-1, 0), (0, 1), (1, 2), (2, 3), (3, 4), (4, 5)):
                    m = (x >= lo) & (x < hi)
                    lines.append(f"  {run} logEph [{lo},{hi}) mean dsigma/dlog10E = {np.mean(y[m]):.4g} ub")
        if key == "logEph":
            # Old run without log variables (linear Eph histogram, 500 bins of 202 MeV, same xi_c = 1):
            # dsigma/dlog10E = ln(10) * E * dsigma/dE. First bin skipped: it also contains the
            # FKS counter-events (E_gamma = 0) and all photons below 202 MeV.
            old = np.asarray(load(OLD_RUN)["Eph"], dtype=float)[1:-1, :3]
            ox, oy, oe = old[:, 0], old[:, 1], old[:, 2]
            m = ox > 202.
            conv_f = np.log(10.) * ox[m]
            ax.errorbar(np.log10(ox[m]), oy[m] * conv_f, yerr=oe[m] * conv_f, fmt="o", ms=2.5,
                        color=COLORS["F"], alpha=1.0, zorder=0, elinewidth=0.8,
                        label="old run 24_11 (linear Eph bins, converted)")
            np.savetxt(OUTVAL / f"{TAG}_logEph_from_linear_{OLD_RUN}.tsv",
                       np.column_stack((np.log10(ox[m]), oy[m] * conv_f, oe[m] * conv_f)), fmt="%.10e",
                       header="log10(E/MeV)  dsigma/dlog10E[ub]  error[ub]  (converted from linear Eph, 24_11 R)")
            ax.axvline(0, color=COLORS["REF"], ls="--", lw=1)
            ax.text(0.05, 0.62, "1 MeV", transform=ax.get_xaxis_transform(), va="top", color=COLORS["REF"])
            # single large-weight points below ~0.01 MeV would squeeze the plateau -> clip the y range
            ax.set_ylim(-0.5, 2.5)
            ax.text(0.01, 0.03, "y range clipped: isolated spikes up to ~17 ub below 0.01 MeV",
                    transform=ax.transAxes, fontsize=11, color=COLORS["REF"])
        ax.axhline(0, color=COLORS["REF"], lw=0.7)
        ax.set(xlabel=xlabel, ylabel=ylabel, title=title)
        ax.legend()
        path = OUTFIG / f"{TAG}_{key}.png"
        fig.savefig(path)
        plt.close(fig)
        lines.append(f"Saved {path}")
    txt = OUTVAL / f"{TAG}_summary.txt"
    txt.write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
