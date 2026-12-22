#!/usr/bin/env python3
"""R piece WITHOUT photon cut for every xi_c (Jan/Maria 18.12.2026, ToDo KW51 point 9).

Claim to show (Erkenntnisse KW51, key point): every real photon event (E_gamma > 0) is independent of xi_c; xi_c only
changes the counter-events (all at E_gamma = 0) and the analytic soft part of NLO0. So above xi_c * 100.5 GeV all
curves must coincide. Below xi_c the real photons are still there in expectation, but VEGAS samples that region
poorly (real event + counter-event ~ 0), so the curves get noisy there.

Figure 1, photon spectrum log10(E_gamma^lab) per xi_c (native binning 0.018 decade, rebinned by REBIN), dashed line =
xi_c * 100.5 GeV, legend inside the plot (Maria 19.12.: no left panel, no ratio, no per-decade numbers of one run):
- ub per decade                                  -> 19_12_R_spectrum_xi_scan.png
- expected events per BIN decade for N_TOT events -> 19_12_R_spectrum_xi_scan_events.png
  (same convention as plot_photon_spectrum_nlo0.py: N = sigma_bin / sigma_NLO * N_TOT, sigma_NLO from xi_c = 1)
Combined versions (Maria 19.12.): sigma_R per xi_c as a left panel next to the spectrum, 3-column legend:
  *_sigmaR.png (points + straight-line fit), *_sigmaR_stack.png (one stacked bar like the E_gamma = 0 bar of the NLO0 spectrum plot).
Figure 2, what changes from xi_c to xi_c: total sigma_R(xi_c) (left axis ub, right axis net events), straight-line
fit in log10 xi_c -> 19_12_sigmaR_vs_xic.png. The change sits entirely in the counter-events at E_gamma = 0.

Runs: XI_RUNS from softphoton_runs.py (logEph exists from xi_c = 1e-2 on); xi_c = 1 and 0.1 from the R-only reruns of
19.12. (the old runs have no logEph histogram and an older userfile), included automatically once finished.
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
# --e10 (Jan/Maria 21.12., ToDo KW52 point 16): R-only reruns whose logEph histogram starts at 1e-10 MeV instead of 1e-4 MeV
# (userfile_xiscan_logE-10.f95); output files get the suffix _E10
E10 = "--e10" in sys.argv
def e10_run(xc):
    return "evtgen_21_12_xiscanE10_xi" + ("1" if xc == 1.0 else f"1e{int(round(np.log10(xc)))}") + "_R"


def ename(e_mev):
    k = int(round(np.log10(e_mev)))
    return {-10: "0.1 meV", -9: "1 meV", -8: "10 meV", -7: "0.1 eV", -6: "1 eV", -5: "10 eV", -4: "0.1 keV", -3: "1 keV", -2: "10 keV", -1: "0.1 MeV", 0: "1 MeV",
            1: "10 MeV", 2: "100 MeV", 3: "1 GeV", 4: "10 GeV", 5: "100 GeV"}.get(k, f"{e_mev:.3g} MeV")


def load():
    runs = []
    for xc, run in S.XI_RUNS:
        run = e10_run(xc) if E10 else R_ONLY_RERUNS.get(xc, run)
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
        runs.append(dict(xc=xc, run=run, x=x, y=y, e=e, uf=(uf[1], uf[2]),
                         tot=(float(rec["value"][0]), float(rec["value"][1]))))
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


def fit_line(runs):
    """Weighted straight-line fit sigma_R = a + b * log10(xi_c)."""
    lx = np.log10([r["xc"] for r in runs])
    v = np.array([r["tot"][0] for r in runs])
    e = np.array([r["tot"][1] for r in runs])
    w = 1 / e ** 2
    A = np.vstack([np.ones_like(lx), lx]).T
    cov = np.linalg.inv(A.T @ (A * w[:, None]))
    a, b = cov @ (A.T @ (w * v))
    return lx, v, e, a, b, np.sqrt(cov[1, 1]), np.sum(w * (v - a - b * lx) ** 2)


def sigma_panel(ax, runs, sig, events, style):
    """Left panel: total sigma_R per xi_c (what changes from cut to cut). style = 'points' (with fit line) or 'stack'
    (one bar like the E_gamma = 0 bar of plot_photon_spectrum_nlo0.py: one colored piece per decade of xi_c, a line at
    the level each xi_c reaches; colors = the spectrum lines)."""
    lx, v, e, a, b, db, chi2 = fit_line(runs)
    sc = N_TOT / sig / 1e3 if events else 1.0          # ub -> k events
    cols = [S.color_for(r["xc"] * S.E_PER_XI) for r in runs]
    if style == "stack":
        # Maria 20.12.: inside each piece (black) what this decade of xi_c adds, in ub and in events; no level labels
        order = np.argsort(v)                            # lowest sigma_R (largest xi_c) at the bottom
        bw, lo_ub = 0.8, 0.0
        to_k = N_TOT / sig / 1e3                         # ub -> k events
        for i, j in enumerate(order):
            ax.bar([0], [(v[j] - lo_ub) * sc], bottom=lo_ub * sc, width=bw, color=cols[j], alpha=0.45, lw=0)
            ax.hlines(v[j] * sc, -bw / 2, bw / 2, color=cols[j], lw=2.5)
            d = v[j] - lo_ub
            sign = "+" if i else ""                      # bottom piece = starting value at xi_c = 1
            ax.text(0, (lo_ub + d / 2) * sc, f"{sign}{d:.3f} µb\n{sign}{d * to_k:.1f}k events", ha="center",
                    va="center", fontsize=11, color="black", linespacing=1.1)
            lo_ub = v[j]
        ax.set_xlim(-0.5, 0.5)
        ax.set_xticks([0])
        ax.set_xticklabels([r"R piece" "\n" r"(all $E_\gamma$)"], fontsize=13)
    else:
        xx = np.linspace(lx.min() - 0.4, lx.max() + 0.4, 50)
        ax.plot(xx, (a + b * xx) * sc, color="#888888", lw=1.3, ls="--", zorder=1)
        for x0, y0, c in zip(lx, v * sc, cols):
            ax.plot(x0, y0, "o", ms=8, color=c, zorder=3)
        ax.set_xlabel(r"$\log_{10}\xi_c$")
        ax.set_xlim(lx.min() - 0.7, lx.max() + 0.7)
        ax.set_xticks(range(int(lx.min()), int(lx.max()) + 1, 3))
    if style != "stack":                                 # stack: the numbers sit inside the pieces
        slope = f"{b * sc:+.1f}k events" if events else rf"{b:+.4f} $\pm$ {db:.4f} $\mu$b"
        ax.text(0.97, 0.97, f"{slope}\nper decade of " + r"$\xi_c$", transform=ax.transAxes, ha="right", va="top",
                fontsize=12, linespacing=1.3)
    ax.set_ylabel(r"net events in the R piece" if events else r"$\sigma_R$ (no photon cut) [$\mu$b]")
    if events:
        ax.yaxis.set_major_formatter(mticker.FuncFormatter(lambda y, _: f"{y:.0f}k" if y else "0"))
    if style == "stack":                             # gap on top ~ one piece (Maria 20.12.)
        ax.set_ylim(0, (max(v) + np.mean(np.diff(np.sort(v)))) * sc)
    else:
        ax.set_ylim(0, 1.18 * max(v * sc))
    ax.grid(True, axis="y", alpha=0.7, lw=0.9)
    ax.spines["top"].set_visible(True)
    ax.spines["right"].set_visible(True)


def underflow_panel(ax, runs, sig, events):
    """Underflow bin of logEph (E_gamma below the histogram range): counter-events at E_gamma = 0 (negative) plus real
    photons below 1e-10 MeV. A sum in ub (no width), so it gets its own panel (Maria 22.12.: show the negative values)."""
    yscale = N_TOT / sig if events else 1.0
    for r in runs:
        c = S.color_for(r["xc"] * S.E_PER_XI)
        ax.errorbar(np.log10(r["xc"]), r["uf"][0] * yscale, yerr=r["uf"][1] * yscale, fmt="o", ms=9, color=c, capsize=3)
    ax.axhline(0, color="black", lw=0.8)
    ax.set_xlabel(r"$\log_{10}\xi_c$")
    ax.set_ylabel("events in the underflow bin" if events else r"underflow bin [$\mu$b]")
    if events:
        ax.yaxis.set_major_formatter(mticker.FuncFormatter(lambda v, _: f"{v / 1e3:.0f}k" if v else "0"))
    ax.set_title(r"$E_\gamma < 10^{-10}$ MeV" "\n" r"(counter-events at $E_\gamma = 0$)", fontsize=14)
    ax.grid(True, alpha=0.7, lw=0.9)


def draw(runs, events, sig, left=None):
    lo, hi = runs[0]["x"][0] - 0.1, runs[0]["x"][-1] + 0.1
    yscale = BIN * N_TOT / sig if events else 1.0     # ub/decade -> events per BIN decades
    if left:
        fig = plt.figure(figsize=(19, 8.5))
        gs = fig.add_gridspec(1, 2, width_ratios=[1.0 if left == "stack" else 1.35, 5], wspace=0.2)
        if left == "underflow":
            underflow_panel(fig.add_subplot(gs[0, 0]), runs, sig, events)
        else:
            sigma_panel(fig.add_subplot(gs[0, 0]), runs, sig, events, left)
        ax = fig.add_subplot(gs[0, 1])
    else:
        fig, ax = plt.subplots(figsize=(15, 8.5))

    # drawing order (Maria 19.12.): largest xi_c first (bottom), smallest xi_c last (on top); dashed lines above all
    for r in reversed(runs):
        c = S.color_for(r["xc"] * S.E_PER_XI)
        ax.step(r["x"], r["y"] * yscale, where="mid", color=c, lw=1.6, zorder=2)
        ax.axvline(np.log10(r["xc"] * S.E_PER_XI), color=c, ls=(0, (4, 2)), lw=1.3, zorder=4)

    ymax = 1.05 * max(np.max(r["y"]) for r in runs) * yscale         # nothing clipped, including the noise spikes
    ymin = 0.0
    if E10:
        ymin = min(0.0, 1.05 * min(np.min(r["y"]) for r in runs) * yscale)   # show negative bins (ToDo KW52 point 17)
        ymax *= 1.5                                                    # room for the legend above the spikes
        ax.axhline(0, color="black", lw=0.8, zorder=1)
    ax.set_ylim(ymin, ymax)
    ax.set_xlim(lo, hi)
    if events:
        ax.set_ylabel("events per bin")
        ax.yaxis.set_major_formatter(mticker.FuncFormatter(lambda v, _: f"{v / 1e3:.0f}k" if v else "0"))
        title = rf"R piece without photon cut, all $\xi_c$ ({N_TOT / 1e6:.0f} M events, spectrum bin = {BIN} decade)"
    else:
        ax.set_ylabel(r"$d\sigma_R/d\log_{10}E_\gamma^{\mathrm{lab}}$ [$\mu$b / decade]")
        title = "R piece without photon cut, all $\\xi_c$ (100 GeV, 0.0316–4 mrad)"
    ax.set_xlabel(r"$\log_{10}(E_\gamma^{\mathrm{lab}}$ / MeV)")
    ax.spines["top"].set_visible(True)
    ax.spines["right"].set_visible(True)
    ax.grid(True, alpha=0.7, lw=0.9)
    topx = ax.secondary_xaxis("top", functions=(lambda v: v, lambda v: v))
    ks = [k for k in range(-10, 6) if lo <= k <= hi]
    topx.set_xticks(ks)
    topx.set_xticklabels([ename(10.0 ** k) for k in ks], fontsize=11 if E10 else 14, rotation=45 if E10 else 0,
                         ha="left" if E10 else "center")

    # legend inside the empty upper middle (between the noise spikes on the left and the peak on the right)
    ncol, fs = 3, 15
    n_ent = len(runs) + 1
    nrows = -(-n_ent // ncol)
    core = [S.fmt_pow10(r["xc"]).strip("$") for r in runs]
    pre = aligned_labels(fig, core, ncol, list(range(1, n_ent)), nrows, fs)
    hs = [Line2D([], [], color="gray", ls=(0, (4, 2)), lw=1.3, label=r"$\xi_c \cdot$ 100.5 GeV")]
    hs += [Line2D([], [], color=S.color_for(r["xc"] * S.E_PER_XI), lw=3,
                  label=rf"{pre[i]}(≈ {ename(r['xc'] * S.E_PER_XI)})") for i, r in enumerate(runs)]
    ax.legend(handles=hs, title=r"R, $\xi_c$  (≈ $E_\gamma^{min}$ for forward photons):", ncol=ncol,
              loc="upper right", bbox_to_anchor=(0.995, 0.985), fontsize=fs, title_fontsize=16,
              alignment="left", frameon=True, facecolor="white", edgecolor="#888888", framealpha=1.0).set_zorder(10)

    if left:
        fig.suptitle(title, fontsize=17, y=0.995)
    else:
        ax.set_title(title, fontsize=17, pad=45)
    out = OUT / (("19_12_R_spectrum_xi_scan_events" if events else "19_12_R_spectrum_xi_scan")
                 + {None: "", "points": "_sigmaR", "stack": "_sigmaR_stack", "underflow": "_underflow"}[left] + ("_E10" if E10 else "") + ".png")
    fig.savefig(out, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {out}")


def draw_sigma(runs, sig):
    """Total sigma_R per xi_c: this is what changes from cut to cut (all of it in the counter-events at E = 0)."""
    lx, v, e, a, b, db, chi2 = fit_line(runs)
    cov = np.array([[0, 0], [0, db ** 2]])
    to_n = N_TOT / sig

    fig, ax = plt.subplots(figsize=(11, 7))
    xx = np.linspace(lx.min() - 0.3, lx.max() + 0.3, 50)
    ax.plot(xx, a + b * xx, color="#888888", lw=1.5, ls="--", zorder=1,
            label=rf"fit: {b:+.4f} $\pm$ {np.sqrt(cov[1, 1]):.4f} $\mu$b per decade of $\xi_c$"
                  rf" = {b * to_n / 1e3:+.1f}k events" "\n" rf"($\chi^2$/ndf = {chi2:.1f}/{len(lx) - 2}; error bars smaller than the markers)")
    for r, x0, y0, e0 in zip(runs, lx, v, e):
        ax.errorbar(x0, y0, yerr=e0, fmt="o", ms=9, color=S.color_for(r["xc"] * S.E_PER_XI), capsize=3, zorder=3)
    ax.axhline(0, color="k", lw=0.8)
    ax.set_xlabel(r"$\log_{10}\xi_c$")
    ax.set_ylabel(r"$\sigma_R$ (no photon cut) [$\mu$b]")
    ax.grid(True, alpha=0.7, lw=0.9)
    ax.spines["top"].set_visible(True)
    ax.spines["right"].set_visible(True)
    ev = ax.secondary_yaxis("right", functions=(lambda y: y * to_n / 1e3, lambda n: n * 1e3 / to_n))
    ev.set_ylabel(f"net events in the R piece [k] ({N_TOT / 1e6:.0f} M events)")
    topx = ax.secondary_xaxis("top", functions=(lambda v_: v_, lambda v_: v_))
    ks = [int(k) for k in lx]
    topx.set_xticks(ks)
    topx.set_xticklabels([ename(10.0 ** k * S.E_PER_XI) for k in ks], fontsize=11, rotation=45, ha="left")
    topx.set_xlabel(r"$\xi_c \cdot$ 100.5 GeV", fontsize=14)
    ax.legend(loc="upper right", fontsize=13)
    ax.set_title(r"$\sigma_R$ per $\xi_c$: the change sits in the counter-events ($E_\gamma$ = 0)", fontsize=16, pad=14)
    out = OUT / "19_12_sigmaR_vs_xic.png"
    fig.savefig(out, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {out}  (slope {b:+.4f} +- {np.sqrt(cov[1, 1]):.4f} ub/decade, chi2 {chi2:.1f}/{len(lx) - 2})")


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    runs = load()
    sig = S.value(S.XI_RUNS[0][1], "mp2mpNLO0", "mp2mpR")[0]       # sigma_NLO (xi_c = 1)
    # only the plots Maria kept (20.12.): both spectra without side panel, events spectrum with the stack
    plots = ((False, None), (True, None), (True, "stack"))
    if E10:
        plots += ((False, "underflow"), (True, "underflow"))
    for events, left in plots:
        draw(runs, events, sig, left)
    for r in runs:
        print(f"xi_c {r['xc']:8.0e}  {r['run']:38s} sigma_R {r['tot'][0]:+9.4f} +- {r['tot'][1]:.4f} ub"
              f" = {r['tot'][0] * N_TOT / sig / 1e3:+8.1f}k events")


if __name__ == "__main__":
    main()
