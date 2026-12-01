#!/usr/bin/env python3
"""Fraction of the expected photons that the event generation delivers, per energy decade.

Reads the spectra written by compare_photon_N_C_CU.py (N, C, CU) and by
plot_Ronly_photon.py (integration, R only, no cut) and plots per decade of
E_gamma(lab):  (photon weight per event in the sample) / (integration / sigma_NLO).
100 % = the event sample contains all photons the integration predicts.

Output: McMule_Results/Figures/01_12_photon_N_C_CU/01_12_photon_N_C_CU_ratio_per_decade.png
"""
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).resolve().parent))
from plot_style import apply_style, COLORS  # noqa: E402

apply_style()

VALS = Path("/nfs/momos/user/mleibelt/McMule_Results/Vals")
OUT = Path("/nfs/momos/user/mleibelt/McMule_Results/Figures/01_12_photon_N_C_CU")
SIGMA_NLO_UB = 26207.26203
DECADES = [(-2, -1), (-1, 0), (0, 1), (1, 2), (2, 3), (3, 4), (4, 5)]
LABELS = ["10–100 keV", "0.1–1 MeV", "1–10 MeV", "10–100 MeV", "0.1–1 GeV", "1–10 GeV", "10–100 GeV"]
MODES = [("N", "N (weighted)", COLORS["F"]), ("C", "C (resampling)", COLORS["R"]),
         ("CU", "CU (resampling + unweighting)", COLORS["SUM"])]


def per_decade(x, y, e, width):
    """Integral over each decade of a density y(x) with bin width `width` (x = log10 E)."""
    vals, errs = [], []
    for lo, hi in DECADES:
        m = (x >= lo) & (x < hi)
        vals.append(np.sum(y[m]) * width)
        errs.append(np.sqrt(np.sum(e[m] ** 2)) * width)
    return np.array(vals), np.array(errs)


def main():
    ref = np.loadtxt(VALS / "01_12_Ronly_photon" / "01_12_Ronly_photon_logEph_evtgen_30_11_Ronly_nocut.tsv")
    rx = ref[:, 0]
    rw = np.median(np.diff(rx))
    ref_v, ref_e = per_decade(rx, ref[:, 1] / SIGMA_NLO_UB, ref[:, 2] / SIGMA_NLO_UB, rw)

    fig, ax = plt.subplots(figsize=(12, 6.5))
    idx = np.arange(len(DECADES))
    bw = 0.26
    lines = ["decade  integration  " + "  ".join(m for m, _, _ in MODES)]
    ratios = {}
    for k, (mode, label, color) in enumerate(MODES):
        d = np.loadtxt(VALS / "01_12_photon_N_C_CU" / f"01_12_photon_N_C_CU_{mode}.tsv")
        v, e = per_decade(d[:, 0], d[:, 1], d[:, 2], np.median(np.diff(d[:, 0])))
        r = 100 * v / ref_v
        re = 100 * np.sqrt((e / ref_v) ** 2 + (v * ref_e / ref_v ** 2) ** 2)
        ratios[mode] = r
        ax.bar(idx + (k - 1) * bw, r, bw, yerr=re, color=color, label=label, capsize=3,
               error_kw={"elinewidth": 1.2, "ecolor": "#444444"})
    for i in idx:
        lines.append(f"{LABELS[i]:>11s}  {ref_v[i]:.3g}  " + "  ".join(f"{ratios[m][i]:.0f}%" for m, _, _ in MODES))
    ax.axhline(100, color=COLORS["REF"], ls="--", lw=1.5)
    ax.text(1.0, 103, "100 % = as predicted by the integration", ha="center",
            va="bottom", fontsize=12, color=COLORS["REF"])
    ax.set_xticks(idx)
    ax.set_xticklabels(LABELS, rotation=20)
    ax.set(xlabel=r"photon energy $E_\gamma^{\mathrm{lab}}$",
           ylabel="photons in event sample / expected [%]",
           title="How many of the expected photons does the event generation deliver?")
    ax.set_ylim(0, max(160, np.nanmax([np.nanmax(r) for r in ratios.values()]) * 1.15))
    ax.legend(loc="upper left", bbox_to_anchor=(0.0, 0.88))
    path = OUT / "01_12_photon_N_C_CU_ratio_per_decade.png"
    fig.savefig(path)
    plt.close(fig)
    lines.append(f"Saved {path}")
    (VALS / "01_12_photon_N_C_CU" / "01_12_photon_N_C_CU_ratio_per_decade.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
