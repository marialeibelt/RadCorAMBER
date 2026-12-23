#!/usr/bin/env python3
"""Q^2 from the proton kinetic energy vs Q^2 from the muon angle (Maria/Jan 23.12.2026, ToDo KW52 point 19, item 7).

Production samples (Variante B), McMule truth from the generator ROOT files (tree "Output"):
  rest sample   (NLO0 only, no real photon)        -> elastic kinematics, on the diagonal
  photon sample (R with E_gamma > 1 MeV, ~x93 oversampled) -> radiative events below the diagonal,
                 "comet" events (proton nearly at rest) at Q^2_p ~ 0
  Q^2_p       = 2 M_p T_p                                    (proton side, exact)
  Q^2(theta)  = elastic Q^2 for the beam energy of the event and the angle between in- and outgoing muon
Each sample is weighted with sigma_integration / N_used (NOT the converter's sigma, which is 6-10 % low, ToDo point 18),
so the photon oversampling is undone.
Usage: python3 Code/plot_q2_proton_vs_muon.py [n_rest_files] [n_photon_files]
Output: McMule_Results/Figures/23_12_q2_proton_vs_muon/
"""
import glob
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
import ROOT

sys.path.insert(0, str(Path(__file__).resolve().parent))
from plot_style import apply_style  # noqa: E402

apply_style()
ROOT.gROOT.SetBatch(True)
BASE = Path("/nfs/momos/user/mleibelt")
OUT = BASE / "McMule_Results/Figures/23_12_q2_proton_vs_muon"
RUNS = BASE / "McMule_Runs"
SAMPLES = {   # name: (file glob, sigma from the integration [ub], label)
    "rest": (RUNS / "evtgen_21_12_prod_rest_NLO0/prod_23_12_rest_CU_730x760_it5/part_*/out/23_12_prod_rest_NLO0_CU_part_*_seed*[0-9].root",
             26340.0, "rest sample (NLO0)"),
    "photon": (RUNS / "evtgen_21_12_prod_photon_R/prod_23_12_photon_CU_900x10_it2000/part_*/out/23_12_prod_photon_R_CU_part_*_seed*[0-9].root",
               4.0222, r"photon sample (R, $E_\gamma > 1$ MeV)"),
}
M_P, M_MU = 0.93827208816, 0.1056583755


def q2_elastic(e, theta):
    p = np.sqrt(e * e - M_MU**2)
    c = np.cos(theta)
    a = (e + M_P)**2 - (p * c)**2
    bb = (e * M_P + M_MU**2) * (e + M_P)
    disc = np.sqrt(np.maximum((e * M_P + M_MU**2)**2 - M_MU**2 * a, 0.0)) * p * c
    return 2 * M_P * (e - (bb + disc) / a)


def load(name, nfiles):
    pattern, sigma, _ = SAMPLES[name]
    files = sorted(f for f in glob.glob(str(pattern)) if Path(f + ".parse_complete.ok").exists())[:nfiles]
    if not files:
        return None
    df = ROOT.RDataFrame("Output", files)
    for c in "XYZ":                       # scatteredMomentum* is a vector (one outgoing muon per event)
        df = df.Define(f"sc{c}", f"scatteredMomentum{c}[0]")
    cols = ["beamEnergy", "beamMomentumX", "beamMomentumY", "beamMomentumZ", "scX", "scY", "scZ", "Q2p", "Q2mu", "nPhotons"]
    d = {c: np.asarray(v, dtype=float) for c, v in df.AsNumpy(cols).items()}
    k = np.stack([d["beamMomentumX"], d["beamMomentumY"], d["beamMomentumZ"]], axis=1)
    kp = np.stack([d["scX"], d["scY"], d["scZ"]], axis=1)
    cos = (k * kp).sum(axis=1) / np.linalg.norm(k, axis=1) / np.linalg.norm(kp, axis=1)
    theta = np.arccos(np.clip(cos, -1, 1))
    n = len(theta)
    return dict(q2th=q2_elastic(d["beamEnergy"], theta), q2p=d["Q2p"], q2mu=d["Q2mu"], theta=1e3 * theta,
                w=np.full(n, sigma / n), nfiles=len(files), n=n)


def main():
    nrest = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    nphot = int(sys.argv[2]) if len(sys.argv) > 2 else 150
    OUT.mkdir(parents=True, exist_ok=True)
    data = {k: v for k, v in (("rest", load("rest", nrest)), ("photon", load("photon", nphot))) if v is not None}
    for k, v in data.items():
        print(f"{k}: {v['nfiles']} files, {v['n']:,} events, check Q2p > 0: {(v['q2p'] > 0).mean():.4f}")
    allx = np.concatenate([v["q2th"] for v in data.values()])
    ally = np.concatenate([v["q2p"] for v in data.values()])
    allw = np.concatenate([v["w"] for v in data.values()])
    bx = np.logspace(-5.5, -0.5, 251)
    by = np.logspace(-10, -0.5, 381)
    panels = [("both samples, weighted with $\\sigma/N$", allx, ally, allw)]
    if "photon" in data:
        v = data["photon"]
        panels.append((r"photon sample only ($E_\gamma > 1$ MeV)", v["q2th"], v["q2p"], v["w"]))
    fig, axes = plt.subplots(1, len(panels), figsize=(10.5 * len(panels), 8.8))
    axes = np.atleast_1d(axes)
    for ax, (title, x, y, w) in zip(axes, panels):
        h = ax.hist2d(x, np.clip(y, 1.01e-10, None), bins=[bx, by], weights=w / allw.sum(), norm=LogNorm(), cmap="viridis")
        fig.colorbar(h[3], ax=ax, label=r"fraction of $\sigma$ per bin (both samples)")
        ax.plot([1e-6, 1], [1e-6, 1], color="red", ls=(0, (4, 2)), lw=1.4, label="diagonal (elastic)")
        for lo, hi in [(0.001, 0.040)]:
            ax.axvspan(lo, hi, color="white", alpha=0.12, lw=0)
        ax.axvline(0.001, color="white", ls=":", lw=1.2)
        ax.axvline(0.040, color="white", ls=":", lw=1.2, label=r"analysis range $Q^2$ = 0.001–0.040 GeV$^2$")
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlabel(r"$Q^2(\theta_\mu)$ [GeV$^2$]  (elastic, from the muon angle and $E_\mu$ of the event)")
        ax.set_ylabel(r"$Q^2(E_{kin,p}) = 2 M_p T_p$ [GeV$^2$]")
        ax.set_title(title, fontsize=15)
        ax.legend(loc="upper left", fontsize=12, frameon=True, facecolor="white", framealpha=0.9)
    nr = data["rest"]["n"] if "rest" in data else 0
    npht = data["photon"]["n"] if "photon" in data else 0
    fig.suptitle(rf"Proton-side vs muon-angle $Q^2$, production truth (beam file, $\theta_\mu$ = 0.0316–4 mrad): "
                 rf"{nr:,} rest + {npht:,} photon events", fontsize=15)
    fig.tight_layout()
    out = OUT / "23_12_q2_proton_vs_muon.png"
    fig.savefig(out)
    plt.close(fig)
    print(f"Saved {out}")
    if "photon" in data:
        v = data["photon"]
        r = v["q2p"] / v["q2th"]
        for lo, hi in [(0, 1e-2), (1e-2, 0.5), (0.5, 0.9), (0.9, 1.1), (1.1, np.inf)]:
            m = (r >= lo) & (r < hi)
            print(f"  photon sample Q2p/Q2(theta) {lo:g}-{hi:g}: {m.mean():.4f} of the events")


if __name__ == "__main__":
    main()
