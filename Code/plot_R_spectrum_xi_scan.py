#!/usr/bin/env python3
"""R piece WITHOUT photon cut for every xi_c: photon spectrum log10(E_gamma^lab) (Jan/Maria 18.12.2026, ToDo KW51 point 9).

Claim to show (Erkenntnisse KW51, key point): every real photon event (E_gamma > 0) is independent of xi_c; xi_c only
changes the counter-events (all at E_gamma = 0) and the analytic soft part of NLO0. So above xi_c * 100.5 GeV all
curves must coincide. Below xi_c the real photons are still there in expectation, but VEGAS samples that region
poorly (real event + counter-event ~ 0), so the curves get noisy there.

Left panel: underflow bin of the histogram = everything below 0.1 keV, i.e. the real photons < 0.1 keV AND all
counter-events (E_gamma = 0). This is the part that really depends on xi_c.
Right: spectrum in ub per decade (native binning 0.018 decade, rebinned by REBIN), dashed vertical line = xi_c * 100.5 GeV.
Bottom: ratio to the run with the smallest xi_c (most precise everywhere).

Runs: XI_RUNS from softphoton_runs.py (logEph exists from xi_c = 1e-2 on); xi_c = 1 and 0.1 from the R-only reruns of
19.12. (the old runs have no logEph histogram), included automatically once finished.
Output: McMule_Results/Figures/15_12_soft_photon/19_12_R_spectrum_xi_scan.png
"""
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

sys.path.insert(0, str(Path(__file__).resolve().parent))
from plot_style import apply_style  # noqa: E402
import softphoton_runs as S  # noqa: E402

apply_style()
OUT = S.BASE / "McMule_Results/Figures/15_12_soft_photon"
REBIN = 5                      # 5 x 0.018 = 0.09 decade
R_ONLY_RERUNS = {1.0: "evtgen_19_12_xi1_Ronly", 0.1: "evtgen_19_12_xi1e-1_Ronly"}


def ename(e_mev):
    k = int(round(np.log10(e_mev)))
    return {-6: "1 eV", -5: "10 eV", -4: "0.1 keV", -3: "1 keV", -2: "10 keV", -1: "0.1 MeV", 0: "1 MeV",
            1: "10 MeV", 2: "100 MeV", 3: "1 GeV", 4: "10 GeV", 5: "100 GeV"}.get(k, f"{e_mev:.3g} MeV")


def load():
    runs = []
    for xc, run in S.XI_RUNS:
        run = R_ONLY_RERUNS.get(xc, run)
        if not S.finished(run):
            continue
        rec = S.record(run, "mp2mpR")
        try:
            full = np.asarray(rec["logEph"], dtype=float)
        except KeyError:
            continue
        fin = full[np.isfinite(full[:, 0])]
        under = full[~np.isfinite(full[:, 0])]
        bw = fin[1, 0] - fin[0, 0]
        n = len(fin) // REBIN * REBIN
        x = fin[:n, 0].reshape(-1, REBIN).mean(axis=1)
        y = fin[:n, 1].reshape(-1, REBIN).mean(axis=1)                      # density stays ub per decade
        e = np.sqrt((fin[:n, 2].reshape(-1, REBIN) ** 2).sum(axis=1)) / REBIN
        # underflow row: (x, value, error) with value already integrated (ub)
        uf = under[under[:, 0] < 0][0] if np.any(under[:, 0] < 0) else under[0]
        runs.append(dict(xc=xc, run=run, x=x, y=y, e=e, bw=bw, uf=(uf[1], uf[2] if uf.shape[0] > 2 else 0.0)))
    return sorted(runs, key=lambda r: r["xc"])          # smallest xi_c first


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    runs = load()
    ref = runs[0]                                     # smallest xi_c = reference
    fig = plt.figure(figsize=(15, 10))
    gs = fig.add_gridspec(2, 2, width_ratios=[1, 6], height_ratios=[3, 1.2], wspace=0.42, hspace=0.06)
    a_uf = fig.add_subplot(gs[0, 0])
    ax = fig.add_subplot(gs[0, 1])
    ar = fig.add_subplot(gs[1, 1], sharex=ax)

    for r in runs:
        c = S.color_for(r["xc"] * S.E_PER_XI)
        ax.step(r["x"], r["y"], where="mid", color=c, lw=1.6)
        ex = np.log10(r["xc"] * S.E_PER_XI)
        for a in (ax, ar):
            a.axvline(ex, color=c, ls=(0, (4, 2)), lw=1.2, alpha=0.9)
        with np.errstate(divide="ignore", invalid="ignore"):
            ratio = r["y"] / ref["y"]
        with np.errstate(divide="ignore", invalid="ignore"):
            rerr = np.abs(ratio) * np.hypot(r["e"] / r["y"], ref["e"] / ref["y"])
        if r is not ref:
            ar.errorbar(r["x"], ratio, yerr=rerr, fmt="none", ecolor=c, elinewidth=0.8, alpha=0.6)
            ar.step(r["x"], ratio, where="mid", color=c, lw=1.2)
        v, err = r["uf"]
        a_uf.hlines(v, -0.4, 0.4, color=c, lw=3)
        if err > 0:
            a_uf.add_patch(plt.Rectangle((-0.4, v - err), 0.8, 2 * err, color=c, alpha=0.25, lw=0))

    ax.set_ylim(0, 1.45)
    ax.set_ylabel(r"$d\sigma_R/d\log_{10}E_\gamma^{\mathrm{lab}}$ [$\mu$b / decade]")
    ax.tick_params(labelbottom=False)
    ax.set_title("R piece without photon cut, all $\\xi_c$ (100 GeV, 0.0316–4 mrad)", fontsize=16)
    ar.axhline(1, color="k", lw=0.8)
    ar.set_ylim(0.8, 1.2)
    ar.set_ylabel(rf"ratio to {S.fmt_pow10(ref['xc'])}")
    ar.set_xlabel(r"$\log_{10}(E_\gamma^{\mathrm{lab}}$ / MeV)")
    ar.set_xlim(ref["x"][0] - 0.1, ref["x"][-1] + 0.1)
    for a in (ax, ar):
        a.grid(True, alpha=0.7, lw=0.9)

    a_uf.set_xlim(-0.6, 0.6)
    a_uf.set_xticks([0])
    a_uf.set_xticklabels([r"$E_\gamma$ < 0.1 keV" "\n" "(incl. counter-" "\n" "events at 0)"], fontsize=12)
    a_uf.set_ylabel(r"$\sigma_R$ in this bin [$\mu$b]")
    a_uf.axhline(0, color="k", lw=0.8)
    a_uf.grid(True, axis="y", alpha=0.7, lw=0.9)

    hs = [Line2D([], [], color=S.color_for(r["xc"] * S.E_PER_XI), lw=3,
                 label=rf"{S.fmt_pow10(r['xc'])}  (≈ {ename(r['xc'] * S.E_PER_XI)})") for r in reversed(runs)]
    hs.append(Line2D([], [], color="gray", ls=(0, (4, 2)), lw=1.2, label=r"$\xi_c \cdot$ 100.5 GeV"))
    ax.legend(handles=hs, title=r"$\xi_c$  (≈ $E_\gamma^{min}$ for forward photons):", ncol=2, loc="lower center", bbox_to_anchor=(0.5, 0.02),
              fontsize=12, title_fontsize=13, framealpha=0.9)

    out = OUT / "19_12_R_spectrum_xi_scan.png"
    fig.savefig(out, bbox_inches="tight")
    print(f"Saved {out}")
    for r in runs:
        print(f"xi_c {r['xc']:8.0e}  {r['run']:38s} underflow (<0.1 keV incl. counter-events) {r['uf'][0]:+9.4f} +- {r['uf'][1]:.4f} ub")


if __name__ == "__main__":
    main()
