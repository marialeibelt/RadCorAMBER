#!/usr/bin/env python3
"""Zoom of the scattered-muon energy near the beam energy, TGEANT truth with pile-up (2026-12-02).

Input: TGEANTTruth tree of the TGEANT analysis of parts 1+2 of the 18.3 M CU sample
(no beam spread, pile-up on). Two zoom levels around 100 GeV.

Output: AMBER_Results/Figures/02_12_NLO_CU_24_11_pileup_part1-2_truth/h_muon_energy_zoom.png
"""
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import ROOT

sys.path.insert(0, str(Path(__file__).resolve().parent))
from plot_style import apply_style, COLORS  # noqa: E402

apply_style()

ROOTFILE = "/nfs/momos/user/mleibelt/AMBER_Results/histograms/NLO_CU_24_11_pileup_part1-2_TGEANT_truth.root"
OUT = Path("/nfs/momos/user/mleibelt/AMBER_Results/Figures/02_12_NLO_CU_24_11_pileup_part1-2_truth/h_muon_energy_zoom.png")
ZOOMS = [(90.0, 100.5, 0.05, "90 – 100.5 GeV (bin 50 MeV)"),
         (99.0, 100.1, 0.005, "99 – 100.1 GeV (bin 5 MeV)")]


def main():
    e = ROOT.RDataFrame("TGEANTTruth", ROOTFILE).Filter("validMuonKinematics").AsNumpy(["muonEnergy_GeV"])["muonEnergy_GeV"]
    fig, axes = plt.subplots(1, 2, figsize=(15, 6))
    for ax, (lo, hi, w, title) in zip(axes, ZOOMS):
        edges = np.arange(lo, hi + w / 2, w)
        counts, _ = np.histogram(e, bins=edges)
        c = 0.5 * (edges[1:] + edges[:-1])
        ax.step(c, counts, where="mid", color=COLORS["LO"], lw=1.8)
        ax.fill_between(c, counts - np.sqrt(counts), counts + np.sqrt(counts), step="mid",
                        color=COLORS["LO"], alpha=0.2)
        ax.set_yscale("log")
        ax.set_ylim(0.5, None)
        ax.set(xlabel=r"$E_\mu^{\mathrm{lab}}$ [GeV]", ylabel="Events / bin", title=title)
        inside = ((e >= lo) & (e < hi)).sum()
        ax.text(0.03, 0.95, f"{inside:,} of {len(e):,} events", transform=ax.transAxes, va="top", fontsize=12)
    fig.suptitle("Scattered muon energy near 100 GeV – TGEANT truth with pile-up (2.4 M events)")
    fig.savefig(OUT)
    plt.close(fig)
    print("Saved", OUT)
    print(f"median E_mu = {np.median(e):.4f} GeV, fraction above 99.9 GeV = {(e > 99.9).mean():.4f}")


if __name__ == "__main__":
    main()
