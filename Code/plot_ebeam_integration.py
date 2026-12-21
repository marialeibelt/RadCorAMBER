#!/usr/bin/env python3
"""Beam energy in the NLO integrations: Gaussian beam spread vs. beam energy drawn from the beam file (2026-12-08).

Ebeam histogram (sigma-weighted, i.e. dsigma/dE_beam) of
  evtgen_30_11_beamspread_NLO0R      : Gaussian, sigma/E0 = 3.8 %       (userfile_beamspread.f95), xi_c = 1
  evtgen_07_12_beamfile_xi0001_NLO0R : quantile table of the beam file  (userfile_beamfile.f95),   xi_c = 0.001
compared with the beam-muon energy distribution of the beam file (particleFlag == 2), reproduced from the
quantile table inputs/beamfile_mu100_energy_quantiles.txt (no ROOT needed).
All curves normalised to unit area.

Output: McMule_Results/Figures/08_12_ebeam_integration/08_12_ebeam_integration.png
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
OUT = BASE / "McMule_Results/Figures/08_12_ebeam_integration"
QUANTILES = Path(__file__).resolve().parent.parent / "inputs/beamfile_mu100_energy_quantiles.txt"  # beam file, flag 2 (validated: KS p = 0.85)
RUNS = [("evtgen_30_11_beamspread_NLO0R", r"integration, Gaussian $\sigma/E_0$ = 3.8 %", COLORS["F"]),
        ("evtgen_07_12_beamfile_xi0001_NLO0R", "integration, beam energy from beam file", COLORS["SUM"])]


def ebeam(run):
    with contextlib.redirect_stdout(io.StringIO()):
        setup(folder=str(RUNS / run / "out"))
        rec = mergefks(sigma("mp2mpNLO0"), sigma("mp2mpR")) * conv
    h = np.asarray(rec["Ebeam"], dtype=float)[:, :3]
    h = h[np.isfinite(h[:, 0])]
    return h[:, 0] / 1e3, h[:, 1], rec["value"]


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    q = np.loadtxt(QUANTILES) / 1e3                      # GeV
    u = np.random.default_rng(1).random(2_000_000) * 1000
    k = np.minimum(u.astype(int), 999)
    p = q[k] + (u - k) * (q[k + 1] - q[k])               # beam-muon energies with the beam-file distribution
    fig, ax = plt.subplots(figsize=(12, 7))
    x0, _, _ = ebeam(RUNS[0][0])
    width = np.median(np.diff(x0))
    edges = np.append(x0 - width / 2, x0[-1] + width / 2)
    ax.hist(p, bins=edges, density=True, histtype="stepfilled", color=COLORS["BAND"], alpha=0.7,
            label=f"beam file, beam muons (mean {p.mean():.2f} GeV, rms {p.std():.2f} GeV)")
    for run, label, color in RUNS:
        x, y, val = ebeam(run)
        y = y / (y.sum() * width)
        m = (x * y).sum() / y.sum()
        rms = np.sqrt(((x - m) ** 2 * y).sum() / y.sum())
        ax.step(x, y, where="mid", color=color, lw=2.2,
                label=f"{label}\n   (σ-weighted mean {m:.2f} GeV, rms {rms:.2f} GeV; σ_NLO = {val[0] / 1e3:.5f} mb)")
    ax.set(xlabel=r"beam energy $E_{\mathrm{beam}}$ [GeV]", ylabel=r"normalised $d\sigma/dE_{\mathrm{beam}}$",
           title="Beam energy in the NLO integrations")
    ax.set_xlim(84, 116)
    ax.set_ylim(0, 0.16)
    ax.legend(fontsize=11, loc="upper left")
    path = OUT / "08_12_ebeam_integration.png"
    fig.savefig(path)
    plt.close(fig)
    print("Saved", path)


if __name__ == "__main__":
    main()
