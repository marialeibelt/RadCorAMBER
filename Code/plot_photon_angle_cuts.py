#!/usr/bin/env python3
"""Photon angular distributions for different lab photon-energy cuts (2026-12-15).

R-only runs with E_gamma > eps (softphoton_runs.CUT_RUNS; new cuts are added automatically once finished).
Histograms from the userfile (lab frame, log10 of the angle in rad, 500 bins from -7 to -1):
  logth5  = photon angle to the beam axis
  logth35 = angle between photon and outgoing muon
Top row: shape, (1/sigma) dsigma/dlog10(theta), each cut normalised to area 1.
Bottom row: absolute dsigma/dlog10(theta) [ub].
Colours as in the other soft-photon plots (colour = cut energy).

Output: McMule_Results/Figures/15_12_soft_photon/15_12_photon_angle_cuts.png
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
VARS = [("logth5", r"$\log_{10}(\theta_\gamma$ / rad$)$  (photon – beam axis, lab)"),
        ("logth35", r"$\log_{10}(\theta_{\gamma\mu}$ / rad$)$  (photon – outgoing muon, lab)")]


def rebin(h, n=4):
    m = (len(h) // n) * n
    x = h[:m, 0].reshape(-1, n).mean(1)
    y = h[:m, 1].reshape(-1, n).mean(1)
    return x, y


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    cuts = S.available_cuts()
    fig, axes = plt.subplots(2, 2, figsize=(16, 11), sharex="col", gridspec_kw={"height_ratios": [1, 1]})
    lines = []
    for c, lab, r in cuts:
        rec = S.record(r, "mp2mpR")
        for j, (name, xlabel) in enumerate(VARS):
            x, y = rebin(S.hist(rec, name))
            dx = x[1] - x[0]
            area = np.sum(y) * dx
            col = S.color_for(c)
            axes[0, j].step(x, y / area, where="mid", color=col, lw=1.8, label=rf"$E_\gamma$ > {lab}")
            axes[1, j].step(x, y, where="mid", color=col, lw=1.8)
            peak = x[np.argmax(y)]
            lines.append(f"{lab:>8} {name}: area {area:.4f} ub, peak at 10^{peak:.2f} rad = {10**peak*1e3:.3f} mrad")
    for j, (name, xlabel) in enumerate(VARS):
        axes[0, j].set_ylabel(r"$(1/\sigma)\,d\sigma/d\log_{10}\theta$")
        axes[1, j].set_ylabel(r"$d\sigma/d\log_{10}\theta$ [µb]")
        axes[1, j].set_xlabel(xlabel)
        axes[1, j].set_xlim(-6.5, -1)
        top = axes[0, j].secondary_xaxis("top", functions=(lambda v: v, lambda v: v))
        top.set_xticks([-6, -5, -4, -3, -2, -1])
        top.set_xticklabels(["1 µrad", "10 µrad", "0.1 mrad", "1 mrad", "10 mrad", "0.1 rad"], fontsize=12)
    axes[0, 0].set_title("photon angle to the beam axis", fontsize=15, pad=30)
    axes[0, 1].set_title("angle between photon and outgoing muon", fontsize=15, pad=30)
    axes[0, 0].legend(fontsize=12, loc="upper left", ncol=2)
    fig.suptitle("Photon angular distributions for different lab photon-energy cuts (R only, full kinematics)", y=1.0)
    fig.savefig(OUT / "15_12_photon_angle_cuts.png")
    plt.close(fig)
    lines.append(f"Saved {OUT / '15_12_photon_angle_cuts.png'}")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
