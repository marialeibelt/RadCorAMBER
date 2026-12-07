#!/usr/bin/env python3
"""What is in the 100-GeV muon beam file? (2026-12-07)

File: /nfs/freenas/tuph/e18/project/prm/nretza/old/Input/output_compass_mu100new.root, tree BeamFile,
525,629 particles at one plane along the M2 beam line (Z = 1130.7, constant). Columns:
  P            momentum [GeV]
  X, Y         transverse position [mm]
  dXdZ, dYdZ   slopes = direction [mrad]
  particleFlag 2 = beam muon (396,873), 3 = halo muon (128,756)
  Z, stepNumber constant
(Same content as the binary output_compass_mu100.dat that TGEANT uses for pile-up.)

Output: McMule_Results/Figures/07_12_beamfile/07_12_beamfile_overview.png
"""
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
import ROOT

sys.path.insert(0, str(Path(__file__).resolve().parent))
from plot_style import apply_style, COLORS  # noqa: E402

apply_style()
BEAMFILE = "/nfs/freenas/tuph/e18/project/prm/nretza/old/Input/output_compass_mu100new.root"
OUT = Path("/nfs/momos/user/mleibelt/McMule_Results/Figures/07_12_beamfile")


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    f = ROOT.TFile.Open(BEAMFILE)
    d = ROOT.RDataFrame(f.Get("BeamFile")).AsNumpy(["P", "X", "Y", "dXdZ", "dYdZ", "particleFlag"])
    b = d["particleFlag"] == 2
    h = d["particleFlag"] == 3
    fig, axs = plt.subplots(2, 3, figsize=(21, 12), gridspec_kw={"wspace": 0.3, "hspace": 0.35})

    ax = axs[0, 0]
    e = np.linspace(0, 120, 121)
    ax.hist(d["P"][b], bins=e, histtype="stepfilled", color=COLORS["F"], alpha=0.75, label=f"beam muons (flag 2): {b.sum():,}")
    ax.hist(d["P"][h], bins=e, histtype="step", color=COLORS["R"], lw=2, label=f"halo muons (flag 3): {h.sum():,}")
    ax.set_yscale("log")
    ax.set(xlabel="momentum P [GeV]", ylabel="particles / GeV", title="Momentum")
    ax.legend(fontsize=11)

    ax = axs[0, 1]
    e = np.linspace(85, 115, 121)
    ax.hist(d["P"][b], bins=e, histtype="stepfilled", color=COLORS["F"], alpha=0.75)
    ax.set(xlabel="momentum P [GeV]", ylabel="particles / bin",
           title=f"Beam muons: mean {d['P'][b].mean():.2f} GeV, rms {d['P'][b].std():.2f} GeV")

    ax = axs[0, 2]
    hh = ax.hist2d(d["X"][b], d["Y"][b], bins=120, range=[[-25, 25], [-25, 25]], norm=LogNorm(), cmap="viridis")
    fig.colorbar(hh[3], ax=ax, label="particles")
    ax.set(xlabel="X [mm]", ylabel="Y [mm]",
           title=f"Beam spot: rms X {d['X'][b].std():.1f} mm, Y {d['Y'][b].std():.1f} mm")

    ax = axs[1, 0]
    hh = ax.hist2d(d["X"][h], d["Y"][h], bins=120, range=[[-1500, 1500], [-1500, 1500]], norm=LogNorm(), cmap="magma")
    fig.colorbar(hh[3], ax=ax, label="particles")
    ax.set(xlabel="X [mm]", ylabel="Y [mm]", title="Halo muons: spread over metres")

    ax = axs[1, 1]
    e = np.linspace(-4, 4, 161)
    ax.hist(d["dXdZ"][b], bins=e, histtype="step", color=COLORS["F"], lw=2, label=f"dX/dZ, rms {d['dXdZ'][b].std():.2f} mrad")
    ax.hist(d["dYdZ"][b], bins=e, histtype="step", color=COLORS["SUM"], lw=2, label=f"dY/dZ, rms {d['dYdZ'][b].std():.2f} mrad")
    ax.set(xlabel="slope (direction) [mrad]", ylabel="particles / bin", title="Beam muons: divergence")
    ax.legend(fontsize=11)

    ax = axs[1, 2]
    hh = ax.hist2d(d["X"][b], d["P"][b], bins=100, range=[[-20, 20], [88, 112]], norm=LogNorm(), cmap="viridis")
    fig.colorbar(hh[3], ax=ax, label="particles")
    c = np.corrcoef(d["X"][b], d["P"][b])[0, 1]
    ax.set(xlabel="X [mm]", ylabel="P [GeV]", title=f"Position vs momentum (correlation {c:+.2f})")

    fig.suptitle("100-GeV muon beam file (M2 beam line, plane at Z = 1130.7; 525,629 particles)", y=0.995)
    path = OUT / "07_12_beamfile_overview.png"
    fig.savefig(path)
    plt.close(fig)
    print("Saved", path)
    for k in ("X", "Y", "dXdZ", "dYdZ"):
        print(f"beam {k}: mean {d[k][b].mean():.3f} rms {d[k][b].std():.3f};  corr with P {np.corrcoef(d[k][b], d['P'][b])[0, 1]:+.3f}")


if __name__ == "__main__":
    main()
