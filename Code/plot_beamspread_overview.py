#!/usr/bin/env python3
"""Beam-spread overview for the thesis / for Jan (2026-12-07).

Panel 1: beam energy of the generated events (2.8 M CU, beam spread on) compared with the 100-GeV beam
         file (beam muons, particleFlag == 2) and the Gaussian used in McMule (sigma/E0 = 3.8 %).
Panel 2: scattered-muon energy with and without beam spread (normalised to unit area).
Panel 3: Q^2 (from the muon) with / without beam spread, ratio of the normalised spectra.

Samples (no reprocessing):
  with beam spread    : evtgen_30_11_beamspread_NLO0R/evtgen_CU_2x5000_seed75467 (2 parts, 2.80 M events)
  without beam spread : evtgen_24_11_NLO0corrected/evtgen_CU_1x5000_seed75466     (1.27 M events)
  beam file           : /nfs/freenas/tuph/e18/project/prm/nretza/old/Input/output_compass_mu100new.root (tree BeamFile)
Output: McMule_Results/Figures/07_12_beamspread_overview/07_12_beamspread_overview.png
"""
import glob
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
ROOT.gROOT.SetBatch(True)

BASE = Path("/nfs/momos/user/mleibelt")
RUNS = BASE / "McMule_Runs"   # all McMule run folders (moved there 21.12.2026)
BS = sorted(glob.glob(str(RUNS / "evtgen_30_11_beamspread_NLO0R/evtgen_CU_2x5000_seed75467/part_*/out/*.root")))
NOBS = sorted(glob.glob(str(RUNS / "evtgen_24_11_NLO0corrected/evtgen_CU_1x5000_seed75466/part_*/out/*.root")))
BEAMFILE = "/nfs/freenas/tuph/e18/project/prm/nretza/old/Input/output_compass_mu100new.root"
OUT = BASE / "McMule_Results/Figures/07_12_beamspread_overview"
E0, SIG = 100.0, 3.8


def read(files):
    ch = ROOT.TChain("Output")
    for f in files:
        ch.Add(f)
    df = ROOT.RDataFrame(ch)
    df = df.Define("Emu", "double e=-1; for (size_t i=0;i<scatteredPID.size();++i) if (std::abs(scatteredPID[i])==13) {e=scatteredEnergy[i]; break;} return e;")
    d = df.AsNumpy(["beamEnergy", "Emu", "Q2mu"])
    return d["beamEnergy"], d["Emu"], d["Q2mu"]


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    eb, emu, q2 = read(BS)
    _, emu0, q20 = read(NOBS)
    bf = ROOT.TFile.Open(BEAMFILE)
    p = ROOT.RDataFrame(bf.Get("BeamFile")).Filter("particleFlag == 2").AsNumpy(["P"])["P"]

    fig, axs = plt.subplots(1, 3, figsize=(21, 6.5), gridspec_kw={"wspace": 0.3})
    ax = axs[0]
    edges = np.linspace(80, 120, 81)
    c = 0.5 * (edges[1:] + edges[:-1])
    ax.hist(p, bins=edges, density=True, histtype="stepfilled", color=COLORS["BAND"], alpha=0.7,
            label=f"beam file, beam muons ({len(p):,})")
    ax.hist(eb, bins=edges, density=True, histtype="step", color=COLORS["SUM"], lw=2.2,
            label=f"McMule events with beam spread ({len(eb) / 1e6:.2f} M)")
    ax.plot(c, np.exp(-0.5 * ((c - E0) / SIG) ** 2) / (SIG * np.sqrt(2 * np.pi)), color="black", ls="--", lw=1.6,
            label=r"Gaussian, $\sigma/E_0$ = 3.8 % (input)")
    ax.set(xlabel=r"beam energy $E_{\mathrm{beam}}$ [GeV]", ylabel="normalised",
           title=f"Beam energy: mean {eb.mean():.2f} GeV, rms {eb.std():.2f} GeV")
    ax.set_ylim(0, 0.145)
    ax.legend(fontsize=11, loc="upper left")

    ax = axs[1]
    e2 = np.linspace(75, 125, 101)
    ax.hist(emu0, bins=e2, density=True, histtype="step", color=COLORS["F"], lw=2, label="without beam spread")
    ax.hist(emu, bins=e2, density=True, histtype="step", color=COLORS["SUM"], lw=2, label="with beam spread")
    ax.set_yscale("log")
    ax.set(xlabel=r"scattered muon energy $E_\mu$ [GeV]", ylabel="normalised",
           title="Scattered muon energy")
    ax.legend(fontsize=12)

    ax = axs[2]
    qe = np.logspace(np.log10(max(q20.min(), 1e-6)), np.log10(0.2), 31)
    h1, _ = np.histogram(q2, bins=qe)
    h0, _ = np.histogram(q20, bins=qe)
    n1, n0 = h1 / h1.sum(), h0 / h0.sum()
    ok = (h1 > 0) & (h0 > 0)
    r = np.where(ok, n1 / np.where(ok, n0, 1), np.nan)
    er = r * np.sqrt(1 / np.maximum(h1, 1) + 1 / np.maximum(h0, 1))
    qc = np.sqrt(qe[1:] * qe[:-1])
    ax.errorbar(qc, r, yerr=er, fmt="o", color=COLORS["SUM"], ms=5, capsize=3)
    ax.axhline(1, color=COLORS["REF"], ls="--", lw=1)
    ax.set_xscale("log")
    ax.set_ylim(0.8, 1.2)
    ax.set(xlabel=r"$Q^2$ from the muon [GeV$^2$]", ylabel="with / without beam spread (shape)",
           title=r"$Q^2$ shape ratio (both normalised)")
    fig.suptitle(r"Beam spread (σ/E$_0$ = 3.8 %): σ$_{\mathrm{NLO}}$ = 26.32142 mb vs 26.20726 mb without (+0.44 %)", y=1.02)
    path = OUT / "07_12_beamspread_overview.png"
    fig.savefig(path)
    plt.close(fig)
    print("Saved", path)
    print(f"beam file flag 2: mean {p.mean():.3f} rms {p.std():.3f}; events: mean {eb.mean():.3f} rms {eb.std():.3f}")


if __name__ == "__main__":
    main()
