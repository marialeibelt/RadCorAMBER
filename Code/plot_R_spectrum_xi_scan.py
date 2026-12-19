#!/usr/bin/env python3
"""R piece WITHOUT photon cut for every xi_c: photon spectrum log10(E_gamma^lab) (Jan/Maria 18.12.2026, ToDo KW51 point 9).

Claim to show (Erkenntnisse KW51, key point): every real photon event (E_gamma > 0) is independent of xi_c; xi_c only
changes the counter-events (all at E_gamma = 0) and the analytic soft part of NLO0. So above xi_c * 100.5 GeV all
curves must coincide. Below xi_c the real photons are still there in expectation, but VEGAS samples that region
poorly (real event + counter-event ~ 0), so the curves get noisy there.

Left panel: underflow bin of the histogram = everything below 0.1 keV, i.e. the real photons < 0.1 keV AND all
counter-events (E_gamma = 0). This is the part that really depends on xi_c.
Right: spectrum (native binning 0.018 decade, rebinned by REBIN), dashed vertical line = xi_c * 100.5 GeV.
Optional bottom panel (*_with_ratio.png): ratio to the run with the smallest xi_c (most precise everywhere).
Text: sigma and expected events per decade of that run; left: value of the bin < 0.1 keV per xi_c.

Two versions (Maria 19.12.):
- ub per decade                                  -> 19_12_R_spectrum_xi_scan.png
- expected events per BIN decade for N_TOT events -> 19_12_R_spectrum_xi_scan_events.png
  (same convention as plot_photon_spectrum_nlo0.py: N = sigma_bin / sigma_NLO * N_TOT, sigma_NLO from xi_c = 1)
Legend: ascending energy like the other soft-photon plots, "xi_c * 100.5 GeV" entry on top.

Runs: XI_RUNS from softphoton_runs.py (logEph exists from xi_c = 1e-2 on); xi_c = 1 and 0.1 from the R-only reruns of
19.12. (the old runs have no logEph histogram), included automatically once finished.
"""
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
from matplotlib.lines import Line2D

sys.path.insert(0, str(Path(__file__).resolve().parent))
from plot_style import apply_style  # noqa: E402
import softphoton_runs as S  # noqa: E402

apply_style()
OUT = S.BASE / "McMule_Results/Figures/15_12_soft_photon"
REBIN = 5                      # 5 x 0.018 = 0.09 decade
N_TOT = 700e6                  # planned production (as in plot_photon_spectrum_nlo0.py)
BIN = 0.1                      # decades per bin for the events version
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
        uf = full[np.isneginf(full[:, 0])][0]
        n = len(fin) // REBIN * REBIN
        x = fin[:n, 0].reshape(-1, REBIN).mean(axis=1)
        y = fin[:n, 1].reshape(-1, REBIN).mean(axis=1)                      # density stays ub per decade
        e = np.sqrt((fin[:n, 2].reshape(-1, REBIN) ** 2).sum(axis=1)) / REBIN
        runs.append(dict(xc=xc, run=run, x=x, y=y, e=e, uf=(uf[1], uf[2])))
    return sorted(runs, key=lambda r: r["xc"])          # smallest xi_c first


def aligned_labels(fig, labels_core, ncol, positions, nrows, fontsize):
    """Pad '10^k' so the '(≈ ...)' parts line up within each legend column (same trick as the NLO0 spectrum plot)."""
    dpi0 = fig.dpi
    fig.set_dpi(plt.rcParams["savefig.dpi"] if plt.rcParams["savefig.dpi"] != "figure" else dpi0)
    rend = fig.canvas.get_renderer()

    def _w(txt):
        t = fig.text(0, 0, txt + "(", fontsize=fontsize)
        w = t.get_window_extent(rend).width
        t.remove()
        return w

    pre = [f"${c}$  " for c in labels_core]
    for col in range(ncol):
        idx = [i for i, p in enumerate(positions) if p // nrows == col]
        if not idx:
            continue
        target = max(_w(pre[i]) for i in idx)
        for i in idx:
            cands = (f"${labels_core[i]}" + r"\:" * b + r"\!" * c + "$  " + " " * a
                     for a in range(9) for b in range(5) for c in range(5))
            pre[i] = min(cands, key=lambda t: abs(_w(t) - target))
    fig.set_dpi(dpi0)
    return pre


def draw(runs, events, sig, ratio=False):
    ref = runs[0]                                     # smallest xi_c = reference
    to_n = N_TOT / sig
    yscale = BIN * to_n if events else 1.0            # ub/decade -> events per BIN decades
    uscale = to_n if events else 1.0                  # ub -> events

    if ratio:
        fig = plt.figure(figsize=(16, 10.5))
        gs = fig.add_gridspec(2, 2, width_ratios=[1.7, 6], height_ratios=[3, 1.2], wspace=0.32, hspace=0.06)
        a_uf = fig.add_subplot(gs[0, 0])
        ax = fig.add_subplot(gs[0, 1])
        ar = fig.add_subplot(gs[1, 1], sharex=ax)
    else:
        fig = plt.figure(figsize=(16, 8.5))
        gs = fig.add_gridspec(1, 2, width_ratios=[1.7, 6], wspace=0.32)
        a_uf = fig.add_subplot(gs[0, 0])
        ax = fig.add_subplot(gs[0, 1])
        ar = None
    xax = ar if ratio else ax                         # axis that carries the x label

    # drawing order (Maria 19.12.): largest xi_c first (bottom), smallest xi_c last (on top); dashed lines above all
    for r in reversed(runs):
        c = S.color_for(r["xc"] * S.E_PER_XI)
        ax.step(r["x"], r["y"] * yscale, where="mid", color=c, lw=1.6, zorder=2)
        ex = np.log10(r["xc"] * S.E_PER_XI)
        for a in (ax, ar) if ratio else (ax,):
            a.axvline(ex, color=c, ls=(0, (4, 2)), lw=1.3, zorder=4)
        if ratio and r is not ref:
            with np.errstate(divide="ignore", invalid="ignore"):
                rat = r["y"] / ref["y"]
                rerr = np.abs(rat) * np.hypot(r["e"] / r["y"], ref["e"] / ref["y"])
            ar.errorbar(r["x"], rat, yerr=rerr, fmt="none", ecolor=c, elinewidth=0.8, alpha=0.6)
            ar.step(r["x"], rat, where="mid", color=c, lw=1.2)
        v, err = r["uf"]
        a_uf.hlines(v * uscale, -0.5, -0.05, color=c, lw=3)
        if err > 0:
            a_uf.add_patch(plt.Rectangle((-0.5, (v - err) * uscale), 0.45, 2 * err * uscale, color=c, alpha=0.25, lw=0))
        a_uf.text(0.0, v * uscale, f"{v * N_TOT / sig / 1e3:+.1f}k events\n{v:+.3f} µb", va="center", ha="left",
                  fontsize=10, color=c, linespacing=1.1)

    if events:
        ax.set_ylabel("events per bin")
        ax.yaxis.set_major_formatter(mticker.FuncFormatter(lambda v, _: f"{v / 1e3:.1f}k"))
        a_uf.set_ylabel("events")
        a_uf.yaxis.set_major_formatter(mticker.FuncFormatter(lambda v, _: f"{v / 1e3:.0f}k"))
    else:
        ax.set_ylabel(r"$d\sigma_R/d\log_{10}E_\gamma^{\mathrm{lab}}$ [$\mu$b / decade]")
        a_uf.set_ylabel(r"$\sigma_R$ [$\mu$b]")
    ax.spines["top"].set_visible(True)
    ax.spines["right"].set_visible(True)
    if ratio:
        ax.tick_params(labelbottom=False)
        ar.spines["right"].set_visible(True)
        ar.axhline(1, color="k", lw=0.8)
        ar.set_ylim(0.8, 1.2)
        ar.set_ylabel(rf"ratio to $\xi_c$ = {S.fmt_pow10(ref['xc'])}", fontsize=15)
    xax.set_xlabel(r"$\log_{10}(E_\gamma^{\mathrm{lab}}$ / MeV)")
    lo, hi = ref["x"][0] - 0.1, ref["x"][-1] + 0.1
    xax.set_xlim(lo, hi)
    for a in (ax, ar) if ratio else (ax,):
        a.grid(True, alpha=0.7, lw=0.9)
    # y range: all curves complete, including the noise spikes below xi_c (nothing clipped, Maria 19.12.)
    ymax = 1.05 * max(np.max(r["y"]) for r in runs) * yscale
    ax.set_ylim(0, ymax)
    # sigma and events per decade, vertical at the bottom like in the NLO0 spectrum plot. Taken from the run with the
    # smallest xi_c only (not averaged): its xi_c * 100.5 GeV = 1 eV lies below the whole axis, so there it has real
    # photons only (no counter-events in the spectrum) and is the smoothest; above their xi_c all runs agree anyway.
    for k in range(int(np.ceil(lo)), int(np.floor(hi))):
        m = (ref["x"] >= k) & (ref["x"] < k + 1)
        sd = np.sum(ref["y"][m]) * (ref["x"][1] - ref["x"][0])        # ub in this decade
        ax.text(k + 0.5, 0.03 * ymax, f"{sd * N_TOT / sig / 1e3:.1f}k events\n{sd:.3f} µb", ha="center", va="bottom",
                rotation=90, fontsize=13, color="#333333", linespacing=1.3, zorder=5,
                bbox=dict(facecolor="white", edgecolor="none", alpha=0.7, pad=1.5))
    # energies on the top axis ("the plot has no end at the top", Maria 19.12.)
    topx = ax.secondary_xaxis("top", functions=(lambda v: v, lambda v: v))
    ks = [k for k in range(-6, 6) if lo <= k <= hi]
    topx.set_xticks(ks)
    topx.set_xticklabels([ename(10.0 ** k) for k in ks], fontsize=14)

    a_uf.set_xlim(-0.6, 1.05)
    a_uf.set_xticks([-0.275])
    a_uf.set_xticklabels([r"$E_\gamma^{\mathrm{lab}}$ < 0.1 keV" "\n" "(incl. counter-" "\n" r"events, $E_\gamma$ = 0)"], fontsize=12)
    a_uf.axhline(0, color="k", lw=0.8)
    a_uf.grid(True, axis="y", alpha=0.7, lw=0.9)

    # legend: "xi_c * 100.5 GeV" first, then ascending energy (smallest xi_c first)
    ncol, fs = 4, 12
    n_ent = len(runs) + 1
    nrows = -(-n_ent // ncol)
    core = [S.fmt_pow10(r["xc"]).strip("$") for r in runs]
    pre = aligned_labels(fig, core, ncol, list(range(1, n_ent)), nrows, fs)
    hs = [Line2D([], [], color="gray", ls=(0, (4, 2)), lw=1.3, label=r"$\xi_c \cdot$ 100.5 GeV")]
    hs += [Line2D([], [], color=S.color_for(r["xc"] * S.E_PER_XI), lw=3,
                  label=rf"{pre[i]}(≈ {ename(r['xc'] * S.E_PER_XI)})") for i, r in enumerate(runs)]
    ax.legend(handles=hs, title=r"R, $\xi_c$  (≈ $E_\gamma^{min}$ for forward photons);  numbers per decade: "
              + rf"$\xi_c$ = {S.fmt_pow10(ref['xc'])}", ncol=ncol, loc="lower center",
              bbox_to_anchor=(0.5, 1.08), fontsize=fs, title_fontsize=13, alignment="left",
              frameon=True, facecolor="white", edgecolor="#888888", framealpha=1.0)

    if events:
        title = rf"R piece without photon cut, all $\xi_c$ ({N_TOT / 1e6:.0f} M events, spectrum bin = {BIN} decade)"
    else:
        title = "R piece without photon cut, all $\\xi_c$ (100 GeV, 0.0316–4 mrad)"
    # title above the legend (legend sits above the plot so that it hides no curve, Maria 19.12.)
    fig.canvas.draw()
    top = ax.get_legend().get_window_extent().transformed(fig.transFigure.inverted()).y1
    fig.suptitle(title, y=top + 0.015, va="bottom", fontsize=17)
    out = OUT / (("19_12_R_spectrum_xi_scan_events" if events else "19_12_R_spectrum_xi_scan")
                 + ("_with_ratio" if ratio else "") + ".png")
    fig.savefig(out, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {out}")


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    runs = load()
    sig = S.value(S.XI_RUNS[0][1], "mp2mpNLO0", "mp2mpR")[0]       # sigma_NLO (xi_c = 1)
    for events in (False, True):
        for ratio in (False, True):
            draw(runs, events, sig, ratio)
    for r in runs:
        print(f"xi_c {r['xc']:8.0e}  {r['run']:38s} bin < 0.1 keV (incl. counter-events) "
              f"{r['uf'][0]:+9.4f} +- {r['uf'][1]:.4f} ub = {r['uf'][0] * N_TOT / sig / 1e3:+8.1f}k events")


if __name__ == "__main__":
    main()
