#!/usr/bin/env python3
"""mu p -> mu p at NLO: the "E_gamma = 0" bin (NLO0 / no photon) and the photon spectrum in ONE histogram (2026-12-15).

Layout after Maria's sketch (15.12.): expected events for an unweighted production of N_TOT events,
N_bin = sigma_bin / sigma_NLO * N_TOT (see Erkenntnisse KW51 "Von Wirkungsquerschnitten zu Events").
x axis: a separate "E_gamma = 0" bin, a gap (really at -infinity), then log10(E_gamma^lab).
Left: broken y axis (bottom = same linear scale as the spectrum, top = zoom on the top of the E_gamma = 0 bin).
Right: spectrum panel over the full height, same y scale as bottom left; legend in its empty upper part.

- E_gamma = 0 bin (stacked, Maria 15.12.): the piece that ends at the line of cut X has the color of X
  ("with E_gamma^min = X the bin reaches up to here"); bottom piece = lowest cut. Above the highest cut: gray up to
  N_TOT (these photons are in the spectrum for every cut). The spectrum bands use the same colors: the band between
  two cuts has the color of the upper cut (it moves into the bin when E_gamma^min is raised to that cut).
  Height for a photon cut eps:  sigma_NLO - R(E_gamma > eps).
- Dashed marks next to the bin: NLO0(xi_c), i.e. the FKS split at xi_c. In the lab the boundary is
  E_gamma = xi_c * 100.5 GeV for a forward photon (xi_c * 0.47 GeV backward in the CMS); the photons here are at
  ~1 mrad, up to ~20 mrad the boundary differs by < 2 %, so xi_c "=" xi_c * 100.5 GeV in the legend;
  same color as the photon cut with the same boundary energy.
- Spectrum: every cut run on its own (native binning, no averaging; scaled to events per BIN decades), pale bands =
  events per step of E_gamma^min (lowest-cut run, same native binning).
New runs from softphoton_runs.py are included automatically once they are finished.

Output: McMule_Results/Figures/15_12_soft_photon/15_12_photon_spectrum_nlo0.png
"""
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

sys.path.insert(0, str(Path(__file__).resolve().parent))
from plot_style import apply_style, COLORS  # noqa: E402
import softphoton_runs as S  # noqa: E402

apply_style()
OUT = S.BASE / "McMule_Results/Figures/15_12_soft_photon"
N_TOT = 700e6      # planned production
BIN = 0.1          # decades per spectrum bin
ABOVE_GRAY = "#8E949C"  # photons above the highest cut: in the spectrum for every cut
BAND_ALPHA = 0.35


def ename(e_mev):
    """Nice label for an energy in MeV (rounded to the decade)."""
    k = int(round(np.log10(e_mev)))
    return {-6: "1 eV", -5: "10 eV", -4: "0.1 keV", -3: "1 keV", -2: "10 keV", -1: "0.1 MeV", 0: "1 MeV",
            1: "10 MeV", 2: "100 MeV", 3: "1 GeV", 4: "10 GeV", 5: "100 GeV"}.get(k, f"{e_mev:.3g} MeV")


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    cuts = S.available_cuts()                     # from high to low eps
    xis = S.available_xis()
    sig = S.value(xis[0][1], "mp2mpNLO0", "mp2mpR")[0]     # sigma_NLO (xi_c = 1)
    to_n = N_TOT / sig                                       # events per ub
    rcut = {c: S.value(r, "mp2mpR")[0] for c, _, r in cuts}
    nlo0 = {x: S.value(r, "mp2mpNLO0")[0] for x, r in xis}
    height = {c: (sig - rcut[c]) * to_n for c, _, _ in cuts}  # E=0 bin [events] for photon cut c

    # spectrum of the lowest-cut run in its native binning (for the pale bands, same binning as the lines)
    lowest = cuts[-1]
    h = S.hist(S.record(lowest[2], "mp2mpR"), "logEph")
    dx = h[1, 0] - h[0, 0]
    n = 1
    m = (len(h) // n) * n
    x = h[:m, 0].reshape(-1, n).mean(1)
    y = h[:m, 1].reshape(-1, n).mean(1) * BIN * to_n      # events per BIN decades
    w = n * dx
    ok = x - w / 2 >= np.log10(lowest[0]) - 1e-9
    edges = [np.log10(c) for c, _, _ in cuts]
    ymax = 1.3 * y[ok].max()

    fig = plt.figure(figsize=(17, 10.5))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.25, 7], height_ratios=[1, 2], wspace=0.03, hspace=0.06)
    a0t = fig.add_subplot(gs[0, 0])               # E=0 bin, top (zoom on its top)
    a0b = fig.add_subplot(gs[1, 0], sharex=a0t)   # E=0 bin, bottom (bar runs off the top)
    ab = fig.add_subplot(gs[:, 1])                # spectrum, full height

    # ---- E_gamma = 0 bin, stacked: the piece ending at the line of cut X has the color of X
    #      ("with E_gamma^min = X the bin reaches up to here"); above the highest cut: gray, up to N_tot ----
    bw = 0.6
    asc = list(reversed(cuts))                                          # ascending energy
    lowcol = S.color_for(lowest[0])
    a0b.bar([0], [height[lowest[0]]], width=bw, color=lowcol, alpha=BAND_ALPHA, lw=0)
    a0t.bar([0], [height[lowest[0]]], width=bw, color=lowcol, alpha=BAND_ALPHA, lw=0)
    tops = [height[c] for c, _, _ in asc] + [N_TOT]                     # from the lowest cut upwards
    for i in range(len(asc)):
        col = S.color_for(asc[i + 1][0]) if i + 1 < len(asc) else ABOVE_GRAY
        a0t.bar([0], [tops[i + 1] - tops[i]], bottom=tops[i], width=bw, color=col, alpha=BAND_ALPHA, lw=0)
        a0t.hlines(tops[i], -bw / 2, bw / 2, color=S.color_for(asc[i][0]), lw=2.5)
    a0t.hlines(N_TOT, -bw / 2, bw / 2, color="k", lw=1.5)
    a0t.text(0.0, N_TOT, r"$N_{tot}$", ha="center", va="bottom", fontsize=15)
    for xc, _ in xis:
        a0t.hlines(nlo0[xc] * to_n, bw / 2 + 0.05, bw / 2 + 0.35, color=S.color_for(xc * S.E_PER_XI), lw=3,
                   ls=(0, (2, 1)))
    lo = min(list(tops) + [nlo0[xc] * to_n for xc, _ in xis])
    pad = 0.08 * (N_TOT - lo)
    a0t.set_ylim(lo - 2 * pad, N_TOT + 2.5 * pad)
    a0t.set_xlim(-0.6, 0.75)
    a0t.yaxis.set_major_formatter(mticker.FuncFormatter(lambda v, _: f"{v / 1e6:.2f} M"))
    a0t.grid(False)
    a0t.spines["bottom"].set_visible(False)
    a0t.spines["right"].set_visible(False)
    a0t.spines["top"].set_visible(True)           # top frame line continues into the spectrum panel
    a0t.tick_params(axis="x", bottom=False, labelbottom=False)
    a0b.set_ylim(0, ymax)
    a0b.set_xticks([0])
    a0b.set_xticklabels([r"$E_\gamma^{\mathrm{lab}}$=0"])
    for s in ("right", "top"):
        a0b.spines[s].set_visible(False)
    a0b.grid(False)

    # ---- spectrum ----
    for i, (c, lab, r) in enumerate(cuts):
        e_lo, e_hi = edges[i], (edges[i - 1] if i > 0 else x.max() + w)
        sel = ok & (x >= e_lo - 1e-9) & (x < e_hi - 1e-9)
        nb = rcut[c] - (rcut[cuts[i - 1][0]] if i > 0 else 0.0)
        bandcol = S.color_for(cuts[i - 1][0]) if i > 0 else ABOVE_GRAY  # color of the cut that takes it into the bin
        ab.fill_between(x[sel], 0, y[sel], step="mid", color=bandcol, alpha=BAND_ALPHA, lw=0)
        ab.axvline(e_lo, ymax=1, color=S.color_for(c), lw=1.0, ls=":")
        txt = f"{nb * to_n / 1e3:.1f}k events\n{nb:.3f} µb"
        ab.text(e_lo + 0.5, 0.05 * ymax, txt, ha="center", va="bottom",
                rotation=90, fontsize=14, color="#333333", linespacing=1.3)
    for c, lab, r in cuts:
        hc = S.hist(S.record(r, "mp2mpR"), "logEph")
        ab.step(hc[:, 0], hc[:, 1] * BIN * to_n, where="mid", color=S.color_for(c), lw=1.1)
    ab.set_xlim(min(edges) - 0.7, x.max() + w)
    ab.set_xlabel(r"$\log_{10}(E_\gamma^{\mathrm{lab}}$ / MeV$)$")
    ab.tick_params(axis="y", left=False, labelleft=False)
    ab.spines["left"].set_visible(False)
    ab.spines["right"].set_visible(True)
    ab.spines["top"].set_visible(True)
    ab.grid(False)
    topx = ab.secondary_xaxis("top", functions=(lambda v: v, lambda v: v))
    topx.set_xticks(edges)
    topx.set_xticklabels([lab for _, lab, _ in cuts], fontsize=15)
    for a in (a0t, a0b, ab):
        a.tick_params(labelsize=16)
    fig.supylabel("events per bin", x=0.035, fontsize=20)

    # ---- legend in a white box in the empty upper part of the spectrum ----
    hc_ = [Patch(facecolor=S.color_for(c), alpha=0.6, edgecolor=S.color_for(c), label=lab)
           for c, lab, _ in reversed(cuts)]                                    # ascending energy
    hc_.append(Patch(facecolor=ABOVE_GRAY, alpha=0.6, edgecolor=ABOVE_GRAY, label=f"> {cuts[0][1]}"))
    lg1 = ab.legend(handles=hc_, loc="upper left", bbox_to_anchor=(0.01, 0.985), ncol=2, fontsize=16,
                    title=r"photon cut $E_\gamma^{min}$:", title_fontsize=17, alignment="left",
                    frameon=True, facecolor="white", edgecolor="#888888", framealpha=1.0)
    ab.add_artist(lg1)
    # labels "10^k  (≈ E)" with the "≈" aligned within each legend column. mathtext has no \phantom/\hspace and a
    # hair space is ~1/10 em, too coarse; so the 10^k part is padded with the combination of hair spaces (U+200A) and
    # mathtext \: (+4/18 em) / \! (-3/18 em) that comes closest to the widest prefix of its column (measured at the
    # save dpi, error < 1 px)
    ncol_x = 2
    dpi0 = fig.dpi
    fig.set_dpi(plt.rcParams["savefig.dpi"] if plt.rcParams["savefig.dpi"] != "figure" else dpi0)  # measure as saved
    rend = fig.canvas.get_renderer()

    def _w(txt):
        t = fig.text(0, 0, txt + "(", fontsize=16)
        width = t.get_window_extent(rend).width
        t.remove()
        return width

    xis_asc = list(reversed(xis))                                        # ascending energy, like the cuts
    core = [S.fmt_pow10(xc).strip("$") for xc, _ in xis_asc]
    base = [f"${c}$  " for c in core]
    pre = list(base)
    nrow = -(-len(pre) // ncol_x)
    for c0 in range(0, len(pre), nrow):                                  # legend columns are filled column-wise
        col = range(c0, min(c0 + nrow, len(pre)))
        target = max(_w(base[i]) for i in col)
        for i in col:
            cands = (f"${core[i]}" + r"\:" * b + r"\!" * c + "$  " + "\u200a" * a
                     for a in range(9) for b in range(5) for c in range(5))
            pre[i] = min(cands, key=lambda t: abs(_w(t) - target))
    fig.set_dpi(dpi0)
    hx_ = [Line2D([], [], color=S.color_for(xc * S.E_PER_XI), lw=4, ls=(0, (2, 1)),
                  label=rf"{pre[i]}(≈ {ename(xc * S.E_PER_XI)})") for i, (xc, _) in enumerate(xis_asc)]
    ab.legend(handles=hx_, loc="upper right", bbox_to_anchor=(0.99, 0.985), ncol=ncol_x, fontsize=16,
              title=r"NLO0, $\xi_c$  (≈ $E_\gamma^{min}$ for forward photons):", title_fontsize=17, alignment="left",
              frameon=True, facecolor="white", edgecolor="#888888", framealpha=1.0)

    fig.suptitle(rf"$\mu p \to \mu p$ at NLO: $E_\gamma^{{\mathrm{{lab}}}}$ = 0 bin and photon spectrum "
                 rf"({N_TOT / 1e6:.0f} M events, spectrum bin = {BIN} decade)", y=0.97)

    # spectrum panel: same y scale as bottom left, reaching up to the top of the zoom panel
    fig.canvas.draw()
    pb, pt, ps = a0b.get_position(), a0t.get_position(), ab.get_position()
    ab.set_position([ps.x0, pb.y0, ps.width, pt.y1 - pb.y0])
    ab.set_ylim(0, ymax * (pt.y1 - pb.y0) / pb.height)
    for t in a0b.get_yticks():                    # horizontal grid only where the scale is shared
        if 0 < t <= ymax:
            ab.axhline(t, xmax=1, color="#DDDDDD", lw=0.6, ls=":", zorder=0)
            ab.plot([0, 1], [t, t], transform=ab.get_yaxis_transform(), color="#DDDDDD", lw=0)

    # break marks (y between top/bottom left, x between E=0 and spectrum): drawn as a fixed marker in display
    # space, so every slash has the same slope and length regardless of the panel's aspect ratio
    kw = dict(marker=[(-1, -0.5), (1, 0.5)], markersize=26, linestyle="none", color="k", mec="k", mew=1.3,
              clip_on=False)
    a0t.plot([0], [0], transform=a0t.transAxes, **kw)        # y break, left axis
    a0b.plot([0], [1], transform=a0b.transAxes, **kw)
    for yy in (0.0, 1.0):                                     # x break, bottom and top frame line
        a0b.plot([1], [yy], transform=a0b.transAxes, **kw) if yy == 0.0 else \
            a0t.plot([1], [1], transform=a0t.transAxes, **kw)
        ab.plot([0], [yy], transform=ab.transAxes, **kw)

    fig.savefig(OUT / "15_12_photon_spectrum_nlo0.png")
    plt.close(fig)
    print(f"cuts: {[c[1] for c in cuts]}, xi: {[x for x, _ in xis]}, sigma_NLO {sig:.4f} ub")
    for c, lab, _ in cuts:
        print(f"  E_min {lab:>8}: E=0 bin {height[c]:,.0f} events, photon events {rcut[c] * to_n:10,.0f}")
    print(f"Saved {OUT / '15_12_photon_spectrum_nlo0.png'}")


if __name__ == "__main__":
    main()
