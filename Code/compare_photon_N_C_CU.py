#!/usr/bin/env python3
"""Where do the photons get lost? Compare event generation modes N, C and CU (2026-12-01).

Same integration (evtgen_24_11_NLO0corrected, xi_c = 1), nenter 5000, itmx 20:
  N  : weighted events, no resampling          (parsed with --weighted)
  C  : cell resampling, no unweighting          (parsed with --weighted)
  CU : cell resampling + unweighting            (weights +1)

For each mode: photon share of the total weight and the photon spectrum
(1/W_total) dW/dlog10(E_gamma/MeV). Reference: the R-only integration without
cut (evtgen_30_11_Ronly_nocut), (1/sigma_NLO) dsigma_R/dlog10E, which is the
physical real-photon density per event.

Output: McMule_Results/Figures/01_12_photon_N_C_CU/, Vals/01_12_photon_N_C_CU/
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
ROOT.EnableImplicitMT(4)

BASE = Path("/nfs/momos/user/mleibelt")
RUNS = BASE / "McMule_Runs"   # all McMule run folders (moved there 21.12.2026)
RUN = RUNS / "evtgen_24_11_NLO0corrected"
TAG = "01_12_photon_N_C_CU"
OUTFIG = BASE / "McMule_Results" / "Figures" / TAG
OUTVAL = BASE / "McMule_Results" / "Vals" / TAG
MODES = [
    ("N", RUN / "evtgen_N_1x5000_seed75464/part_1/out/01_12_evtgen_N_part_1_seed75464.root", COLORS["F"]),
    ("C", RUN / "evtgen_C_1x5000_seed75465/part_1/out/01_12_evtgen_C_part_1_seed75465.root", COLORS["R"]),
    ("CU", RUN / "evtgen_CU_1x5000_seed75466/part_1/out/01_12_evtgen_CU_part_1_seed75466.root", COLORS["SUM"]),
]
REF_R = BASE / "McMule_Results" / "Vals" / "01_12_Ronly_photon" / "01_12_Ronly_photon_logEph_evtgen_30_11_Ronly_nocut.tsv"
SIGMA_NLO_UB = 26207.26203      # NLO0 + R, xi_c = 1 (Erkenntnisse KW49)
EDGES = np.linspace(-4.0, 5.1, 92)   # 0.1 per bin in log10(E/MeV)


def main():
    OUTFIG.mkdir(parents=True, exist_ok=True)
    OUTVAL.mkdir(parents=True, exist_ok=True)
    lines, spectra = [], {}
    for mode, path, _ in MODES:
        out = ROOT.RDataFrame("Output", str(path))
        ph = ROOT.RDataFrame("Photons", str(path)).Define("logE", "log10(photonEnergy*1000.)")
        w_tot = out.Sum("weight")
        n_tot = out.Count()
        w_ph = ph.Sum("weight")
        n_ph = ph.Count()
        w_neg_ph = ph.Filter("weight < 0").Sum("weight")
        h = ph.Histo1D(ROOT.RDF.TH1DModel("h", "", len(EDGES) - 1, EDGES), "logE", "weight")
        W, N, WP, NP, WN = w_tot.GetValue(), n_tot.GetValue(), w_ph.GetValue(), n_ph.GetValue(), w_neg_ph.GetValue()
        hh = h.GetValue()
        y = np.array([hh.GetBinContent(i) for i in range(1, hh.GetNbinsX() + 1)])
        e = np.array([hh.GetBinError(i) for i in range(1, hh.GetNbinsX() + 1)])
        width = np.diff(EDGES)
        spectra[mode] = (y / W / width, e / W / width)
        lines.append(f"{mode:3s}: events {N:,}, sum(w) = {W:.6g}, photon events {NP:,}, "
                     f"photon sum(w) = {WP:.6g} (negative part {WN:.3g}), photon share = {100*WP/W:.5f} %")
        np.savetxt(OUTVAL / f"{TAG}_{mode}.tsv",
                   np.column_stack((0.5 * (EDGES[1:] + EDGES[:-1]), *spectra[mode])), fmt="%.8e",
                   header="log10(E/MeV)  (1/W) dW/dlog10E  error")
    ref = np.loadtxt(REF_R)
    ref_x, ref_y = ref[:, 0], ref[:, 1] / SIGMA_NLO_UB
    for lo, hi in ((0, 1), (1, 2), (2, 3), (3, 4)):
        m = (ref_x >= lo) & (ref_x < hi)
        parts = [f"integration {np.mean(ref_y[m]):.3g}"]
        c = 0.5 * (EDGES[1:] + EDGES[:-1]); mm = (c >= lo) & (c < hi)
        for mode, _, _ in MODES:
            parts.append(f"{mode} {np.mean(spectra[mode][0][mm]):.3g}")
        lines.append(f"photon density per decade, log10E in [{lo},{hi}): " + ", ".join(parts))

    fig, ax = plt.subplots(figsize=(11, 6.5))
    ax.step(ref_x, ref_y, where="mid", color=COLORS["REF"], lw=1.5,
            label="integration (R, no cut) / $\\sigma_{NLO}$")
    c = 0.5 * (EDGES[1:] + EDGES[:-1])
    for mode, _, color in MODES:
        y, e = spectra[mode]
        ax.step(c, y, where="mid", color=color, lw=2.2, label=f"event generation {mode}")
        ax.fill_between(c, y - e, y + e, step="mid", color=color, alpha=0.2)
    ax.set_yscale("symlog", linthresh=1e-7)
    ax.set_ylim(-1e-6, 1e-3)
    ax.axvline(0, color=COLORS["REF"], ls=":", lw=1)
    ax.set(xlabel=r"$\log_{10}(E_\gamma^{\mathrm{lab}}$ / MeV$)$",
           ylabel=r"photon weight per event and decade",
           title="Photon spectrum: integration vs. event generation N / C / CU")
    ax.legend(fontsize=12, loc="upper left")
    path = OUTFIG / f"{TAG}_logEph.png"
    fig.savefig(path)
    plt.close(fig)
    lines.append(f"Saved {path}")
    (OUTVAL / f"{TAG}_summary.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
