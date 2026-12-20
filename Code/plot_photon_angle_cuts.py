#!/usr/bin/env python3
"""Photon angular distributions for different lab photon-energy cuts (2026-12-15).

R-only runs with E_gamma > eps (softphoton_runs.CUT_RUNS; new cuts are added automatically once finished).
Histograms from the userfile (lab frame, log10 of the angle in rad, 500 bins from -7 to -1 = 0.012 decade, native binning):
  logth5  = theta_{gamma mu}  : photon angle to the z axis = incoming muon (McMule PSX3_FKS: p1 = (0,0,+p,E),
                                the boost to the proton rest frame is along z)
  logth35 = theta_{gamma mu'} : photon angle to the outgoing muon (ql3)
"normalized":     (1/sigma) dsigma/dlog10(theta), each cut normalized to area 1 -> compares only the shape
"not normalized": dsigma/dlog10(theta) [ub]
x axis: theta on a log scale (one axis, in angle units).

Black dashed curve (normalized panels): soft-photon (eikonal) limit, muon radiation only (proton neglected),
  -J^2 = 2 p.p'/((p.k)(p'.k)) - m^2/(p.k)^2 - m^2/(p'.k)^2,  p along z (100 GeV), p' at the muon scattering angle
  theta_s, averaged over the photon azimuth. For every theta_s the pattern is normalized to area 1 and weighted with
  the McMule theta_s distribution (histogram th3) of the soft photons only: R(E > lowest cut) - R(E > 10 MeV).
  The pattern is symmetric in p <-> p', so the same curve applies to theta_{gamma mu} and theta_{gamma mu'}.
  Cross-check 15.12. (0.1 keV - 10 MeV slice): peak 1.30 vs 1.27 mrad, <log10 theta> -2.923 vs -2.921,
  max. deviation ~1 % of the peak height.
Colors as in the other soft-photon plots (fixed color per cut decade).

Output (McMule_Results/Figures/15_12_soft_photon/):
  15_12_photon_angle_cuts.png             all four panels
  15_12_photon_angle_cuts_linear.png      same with linear axes (dsigma/dtheta vs theta, 0-6 mrad), overview only
  15_12_photon_angle_beam_shape.png       single panels (beam = incoming muon, muon = outgoing muon)
  15_12_photon_angle_beam_abs.png
  15_12_photon_angle_muon_shape.png
  15_12_photon_angle_muon_abs.png
"""
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).resolve().parent))
from plot_style import apply_style, COLORS  # noqa: E402
import softphoton_runs as S  # noqa: E402

apply_style()
OUT = S.BASE / "McMule_Results/Figures/15_12_soft_photon/PhotonAngle"   # Maria moved them there (20.12.)
M_MU, E_MU = 0.1056584, 100.0  # GeV
VARS = [("logth5", "beam", r"photon angle to the incoming muon ($= z$ axis), lab", r"$\theta_{\gamma\mu}$  (log scale)"),
        ("logth35", "muon", "photon angle to the outgoing muon, lab", r"$\theta_{\gamma\mu'}$  (log scale)")]
KINDS = [("shape", r"$(1/\sigma)\,d\sigma/d\log_{10}\theta$"),
         ("abs", r"$d\sigma/d\log_{10}\theta$ [µb]")]
TAGS = {"shape": "normalized", "abs": "not normalized"}


def ylab(kind, xlabel, log=True):
    """y label with the angle symbol of the panel, e.g. dsigma/dlog10(theta_gamma mu)."""
    sym = xlabel.split("$")[1]
    d = rf"d\log_{{10}}{sym}" if log else rf"d{sym}"
    if kind == "shape":
        return rf"$(1/\sigma)\,d\sigma/{d}$" + ("" if log else " [1/mrad]")
    return rf"$d\sigma/{d}$ " + ("[µb]" if log else "[µb/mrad]")
SOFT_MAX = 10.0   # MeV: upper end of the soft slice used to weight the eikonal curve
XTICKS = [1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 1e-1]
XTICKLABELS = ["1 µrad", "10 µrad", "0.1 mrad", "1 mrad", "10 mrad", "0.1 rad"]


def load():
    data, lines = [], []
    for c, lab, r in S.available_cuts():
        rec = S.record(r, "mp2mpR")
        d = {"eps": c, "lab": lab, "col": S.color_for(c), "rec": rec}
        for name, *_ in VARS:
            x, y = S.hist(rec, name)[:, :2].T
            area = np.sum(y) * (x[1] - x[0])
            d[name] = (x, y, area)
            lines.append(f"{lab:>8} {name}: area {area:.4f} ub, peak at {10**x[np.argmax(y)]*1e3:.3f} mrad")
        data.append(d)
    return data, lines


def eikonal_pattern(lt, ths, nphi=256):
    """dN/dlog10(theta) (unnormalized) of the photon angle to p (along z) for muon deflection ths [rad]."""
    p = np.sqrt(E_MU**2 - M_MU**2)
    P1 = np.array([E_MU, 0, 0, p])
    P3 = np.array([E_MU, p * np.sin(ths), 0, p * np.cos(ths)])
    p13 = P1[0] * P3[0] - P1[1:] @ P3[1:]
    phi = np.linspace(0, 2 * np.pi, nphi, endpoint=False)
    out = np.empty_like(lt)
    for i, t in enumerate(10.0 ** lt):
        n = np.stack([np.sin(t) * np.cos(phi), np.sin(t) * np.sin(phi), np.full_like(phi, np.cos(t))])
        d1, d3 = P1[0] - P1[1:] @ n, P3[0] - P3[1:] @ n
        out[i] = np.mean(2 * p13 / (d1 * d3) - M_MU**2 / d1**2 - M_MU**2 / d3**2) * t * np.sin(t)
    return out


def eikonal_prediction(data, lt):
    """Normalized soft-photon prediction, weighted with the McMule muon-angle distribution of the soft photons."""
    soft = [d for d in data if d["eps"] <= SOFT_MAX]           # harder cuts would mix hard photons into the weight
    ths = S.hist(soft[-1]["rec"], "th3")
    w = ths[:, 1] - (S.hist(soft[0]["rec"], "th3")[:, 1] if len(soft) > 1 else 0.0)
    xs, ws = ths[:, 0].reshape(-1, 10).mean(1), w.reshape(-1, 10).sum(1)   # 50 theta_s bins
    pred = np.zeros_like(lt)
    for t, wi in zip(xs, ws):
        pat = eikonal_pattern(lt, t)
        pred += wi * pat / np.trapz(pat, lt)
    return pred / np.trapz(pred, lt)


def draw(ax, data, var, kind, xlabel, ylabel, pred=None, legend=True, pred_left=False):
    for d in data:
        x, y, area = d[var]
        ax.step(10.0 ** x, y / area if kind == "shape" else y, where="mid", color=d["col"], lw=1.8, label=d["lab"])
    if kind == "shape" and pred is not None:
        hp, = ax.plot(10.0 ** pred[0], pred[1], color="black", ls="--", lw=2.2)
        ax.add_artist(ax.legend([hp], ["soft-photon limit\n(eikonal)"], fontsize=13,
                                loc="upper left" if pred_left else "upper right",
                                bbox_to_anchor=(0.015, 0.97) if pred_left else (0.985, 0.86),
                                frameon=True, facecolor="white", framealpha=1.0))
    ax.text(0.97, 0.95, TAGS[kind], transform=ax.transAxes, ha="right", va="top", fontsize=14,
            bbox=dict(boxstyle="round", facecolor="white", edgecolor="0.7"))
    ax.spines["right"].set_visible(True)
    ax.spines["top"].set_visible(True)
    ax.set_xscale("log")
    ax.set_xlim(10 ** -6.5, 1e-1)
    ax.set_xticks(XTICKS)
    ax.set_xticklabels(XTICKLABELS)
    ax.minorticks_off()
    ax.set_ylim(0, 1.12 * max(np.max(d[var][1] / (d[var][2] if kind == "shape" else 1)) for d in data))
    ax.set_ylabel(ylab(kind, VARS[[v[0] for v in VARS].index(var)][3]))
    if xlabel:
        ax.set_xlabel(xlabel)
    if legend:
        leg = ax.legend(handles=ax.get_lines()[:len(data)], title=r"$E_\gamma^{\mathrm{lab}}$ >", title_fontsize=14, fontsize=13, ncol=2,
                  loc="upper left", alignment="left", frameon=True, facecolor="white", framealpha=1.0)
        ax.add_artist(leg)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    data, lines = load()
    lt = np.linspace(-6.5, -1.0, 441)
    pred = (lt, eikonal_prediction(data, lt))
    lines.append(f"soft-photon limit: peak at {10**lt[np.argmax(pred[1])]*1e3:.3f} mrad, "
                 f"<log10 theta> = {np.trapz(lt * pred[1], lt):+.4f}")

    # all four panels
    fig, axes = plt.subplots(2, 2, figsize=(16, 11), sharex="col")
    for j, (var, _, title, xlabel) in enumerate(VARS):
        for i, (kind, ylabel) in enumerate(KINDS):
            draw(axes[i, j], data, var, kind, xlabel if i == 1 else None, ylabel, pred=pred, legend=False,
                 pred_left=True)
        axes[0, j].set_title(title, fontsize=15, pad=12)
    fig.suptitle("Photon angular distributions for different lab photon-energy cuts (R only)", y=1.03)
    h = axes[1, 0].get_lines()[:len(data)]
    l = [d["lab"] for d in data]
    fig.legend(h, l, title=r"$E_\gamma^{\mathrm{lab}}$ >", title_fontsize=14, fontsize=14, ncol=len(l),
               loc="upper center", bbox_to_anchor=(0.5, 1.0), frameon=True, facecolor="white", framealpha=1.0)
    fig.subplots_adjust(top=0.86)
    fig.savefig(OUT / "15_12_photon_angle_cuts.png")
    plt.close(fig)
    lines.append(f"Saved {OUT / '15_12_photon_angle_cuts.png'}")

    # overview with linear axes (comparison only, no single panels): dsigma/dtheta = dsigma/dlog10(theta) / (theta ln10)
    fig, axes = plt.subplots(2, 2, figsize=(16, 11), sharex="col")
    for j, (var, _, title, xlabel) in enumerate(VARS):
        for i, (kind, _) in enumerate(KINDS):
            ax = axes[i, j]
            for d in data:
                x, y, area = d[var]
                th = 10.0 ** x * 1e3                                       # mrad
                yy = (y / area if kind == "shape" else y) / (th * np.log(10))
                ax.step(th, yy, where="mid", color=d["col"], lw=1.6, label=d["lab"])
            if kind == "shape":
                th = 10.0 ** pred[0] * 1e3
                ax.plot(th, pred[1] / (th * np.log(10)), color="black", ls="--", lw=2.2, label="soft-photon limit")
            ax.text(0.97, 0.95, TAGS[kind], transform=ax.transAxes, ha="right", va="top", fontsize=14,
                    bbox=dict(boxstyle="round", facecolor="white", edgecolor="0.7"))
            ax.spines["right"].set_visible(True)
            ax.spines["top"].set_visible(True)
            ax.set_xlim(0, 6)
            ax.set_ylim(bottom=0)
            ax.set_ylabel(ylab(kind, xlabel, log=False))
            if i == 1:
                ax.set_xlabel(xlabel.replace("(log scale)", "[mrad]"))
        axes[0, j].set_title(title, fontsize=15, pad=12)
    fig.suptitle("Photon angular distributions for different lab photon-energy cuts (R only)", y=1.03)
    h = axes[0, 0].get_lines()
    fig.legend(h, [l.get_label() for l in h], title=r"$E_\gamma^{\mathrm{lab}}$ >", title_fontsize=14, fontsize=14,
               ncol=len(h), loc="upper center", bbox_to_anchor=(0.5, 1.0), frameon=True, facecolor="white",
               framealpha=1.0)
    fig.subplots_adjust(top=0.86)
    fig.savefig(OUT / "15_12_photon_angle_cuts_linear.png")
    plt.close(fig)
    lines.append(f"Saved {OUT / '15_12_photon_angle_cuts_linear.png'}")

    # single panels
    for var, short, title, xlabel in VARS:
        for kind, ylabel in KINDS:
            fig, ax = plt.subplots(figsize=(11, 7.5))
            draw(ax, data, var, kind, xlabel, ylabel, pred=pred)
            ax.set_title(title, pad=15)
            ax.tick_params(labelsize=14)
            f = OUT / f"15_12_photon_angle_{short}_{kind}.png"
            fig.savefig(f)
            plt.close(fig)
            lines.append(f"Saved {f}")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
