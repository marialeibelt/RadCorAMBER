#!/usr/bin/env python3
"""Photon events per bin (raw counts, no weights) in the event-generation samples (2026-12-01).

Counts entries of the `Photons` tree per bin of log10(E_gamma/MeV), i.e. photon
energy with logarithmic bins. Weights are NOT applied: N and C events are
weighted, so their counts show how often the generator produced a photon,
not the cross section.

Samples (all from the integration evtgen_24_11_NLO0corrected, xi_c = 1):
  N, C, CU : 1 job each, nenter 5000, itmx 20 (seeds 75464-75466)
  CU 18M   : 13 jobs, evtgen_CU_13x5000_seed75448 (the 18.3 M sample)

Output: McMule_Results/Figures/01_12_photon_N_C_CU/01_12_photon_counts_per_bin.png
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

RUN = Path("/nfs/momos/user/mleibelt/McMule_Runs/evtgen_24_11_NLO0corrected")
OUT = Path("/nfs/momos/user/mleibelt/McMule_Results/Figures/01_12_photon_N_C_CU")
VALS = Path("/nfs/momos/user/mleibelt/McMule_Results/Vals/01_12_photon_N_C_CU")
SAMPLES = [
    ("N (87.1 M events, weighted)", [RUN / "evtgen_N_1x5000_seed75464/part_1/out/01_12_evtgen_N_part_1_seed75464.root"], COLORS["F"]),
    ("C (87.1 M events, weighted)", [RUN / "evtgen_C_1x5000_seed75465/part_1/out/01_12_evtgen_C_part_1_seed75465.root"], COLORS["R"]),
    ("CU (1.27 M events)", [RUN / "evtgen_CU_1x5000_seed75466/part_1/out/01_12_evtgen_CU_part_1_seed75466.root"], COLORS["SUM"]),
    ("CU 18.3 M sample (13 jobs)", sorted((RUN / "evtgen_CU_13x5000_seed75448").glob("part_*/out/24_11_evtgen_xi1_NLO_CU_part_*_seed*.root")), COLORS["LO"]),
]
EDGES = np.linspace(-1.0, 5.1, 62)   # 0.1 per bin in log10(E/MeV), 0.1 MeV ... 126 GeV


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    VALS.mkdir(parents=True, exist_ok=True)
    fig, ax = plt.subplots(figsize=(11, 6.5))
    lines = []
    c = 0.5 * (EDGES[1:] + EDGES[:-1])
    for label, files, color in SAMPLES:
        chain = ROOT.TChain("Photons")
        for f in files:
            chain.Add(str(f))
        e = ROOT.RDataFrame(chain).Define("logE", "log10(photonEnergy*1000.)").AsNumpy(["logE"])["logE"]
        counts, _ = np.histogram(e, bins=EDGES)
        ax.step(c, counts, where="mid", color=color, lw=2.2, label=f"{label}: {len(e):,} photons")
        lines.append(f"{label}: {len(e)} photon events, min E = {10**e.min():.4g} MeV, "
                     f"below 10 MeV: {(e < 1).sum()}, 10 MeV-1 GeV: {((e >= 1) & (e < 3)).sum()}, "
                     f"100-300 MeV: {((e >= 2) & (e < np.log10(300))).sum()}")
        np.savetxt(VALS / f"01_12_photon_counts_{label.split()[0]}_{len(files)}files.tsv",
                   np.column_stack((c, counts)), fmt="%.4f %d", header="log10(E/MeV)  photon events per bin")
    ax.axvspan(2, np.log10(300), color=COLORS["HIGHLIGHT"], alpha=0.35, lw=0, label="100–300 MeV")
    ax.set_yscale("log")
    ax.set_ylim(0.5, None)
    ax.set(xlabel=r"$\log_{10}(E_\gamma^{\mathrm{lab}}$ / MeV$)$  (bin width 0.1)",
           ylabel="photon events / bin",
           title="Photon events per bin in the event-generation samples")
    ax.legend(fontsize=12, loc="upper left")
    path = OUT / "01_12_photon_counts_per_bin.png"
    fig.savefig(path)
    plt.close(fig)
    lines.append(f"Saved {path}")
    (VALS / "01_12_photon_counts_summary.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
