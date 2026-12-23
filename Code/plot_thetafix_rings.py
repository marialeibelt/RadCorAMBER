#!/usr/bin/env python3
"""Fixed theta_mu' side study (Jan/Maria 18.-21.12.2026, ToDo KW52 point 15): photon rings around the in- and outgoing muon.

R piece only, real photon E_gamma(lab) > 1 MeV, xi_c = 1e-5, fixed E_mu = 100 GeV, theta_mu' = TH0 +- 0.1 mrad, no phi cut;
every event is rotated around z so that the outgoing muon lies in the x-z plane (userfile_thetafix_*.f95).
McMule only fills 1D histograms, so the rings are shown as 1D profiles:
  - th5xsl : signed photon angle in the scattering plane, only photons with |th5y| < 0.3 mrad -> "double humps"
             around 0 (incoming muon) and TH0 (outgoing muon), each with a hole in the middle and maxima at ~ +-1/gamma
  - th5    : photon angle to the beam axis (incoming muon) -> ring radius ~ 1/gamma
  - th35   : photon angle to the outgoing muon             -> ring radius ~ 1/gamma
Photon-energy bands (curves), each normalized to unit area within the histogram range (shape comparison only):
  all (> 1 MeV) and visible (> 200 MeV) from the full run, 1-100 MeV from the soft-only run, 95-105 MeV from the
  narrow-band run (Jan/Maria 21.12.: cut the photon energy, never the photon angle). Missing runs are skipped.
Usage: python3 Code/plot_thetafix_rings.py            (all angles)
Output: McMule_Results/Figures/21_12_thetafix_rings/21_12_thetafix_<TH0>mrad_rings.png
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
OUT = S.BASE / "McMule_Results/Figures/21_12_thetafix_rings"
INV_GAMMA = 0.10566 / 100.0 * 1e3            # 1/gamma of a 100 GeV muon [mrad]
REBIN = 4

ANGLES = {   # TH0 [mrad] -> {band key: run}
    10: {"full": "evtgen_19_12_thetafix10mrad_R", "soft": "evtgen_19_12_thetafix10mrad_soft_R",
         "e95": "evtgen_21_12_thetafix10mrad_E95-105_R", "e200": "evtgen_23_12_thetafix10mrad_E200-300_R"},
    3: {"full": "evtgen_19_12_thetafix3mrad_R", "soft": "evtgen_19_12_thetafix3mrad_soft_R",
        "e95": "evtgen_21_12_thetafix3mrad_E95-105_R", "e200": "evtgen_23_12_thetafix3mrad_E200-300_R"},
    # 15 mrad (Maria/Jan 23.12.): full run and 200-300 MeV band only
    15: {"full": "evtgen_23_12_thetafix15mrad_R", "e200": "evtgen_23_12_thetafix15mrad_E200-300_R"},
}
# (label, run key, histogram suffix); the "soft" histograms of the narrow-band run hold the 95-105 MeV band
BANDS = [
    (r"all, $E_\gamma > 1$ MeV", "full", ""),
    (r"$E_\gamma = 1$–$100$ MeV", "soft", "_soft"),
    (r"$E_\gamma = 95$–$105$ MeV", "e95", "_soft"),
    (r"$E_\gamma = 200$–$300$ MeV", "e200", "_soft"),     # Maria/Jan 23.12.: make the transition soft -> visible visible
    (r"visible, $E_\gamma > 200$ MeV", "full", "_vis"),
]
BAND_COLORS = ["#333333", COLORS["F"], COLORS["R"], "#8e44ad", COLORS["SUM"]]
ABS = "--abs" in sys.argv     # Maria/Jan 23.12.: also without normalization (ub/mrad)
PANELS = [  # (histogram base name for "all", base name for the bands, x label)
    ("th5xslice", "th5xsl", r"photon angle in the scattering plane $\theta_{\gamma,x}$ [mrad]  ($|\theta_{\gamma,y}| < 0.3$ mrad)"),
    ("th5", "th5", r"photon angle to the beam axis $\theta_\gamma$ [mrad]"),
    ("th35", "th35", r"photon angle to the outgoing muon $\theta_{\gamma\mu'}$ [mrad]"),
]


def profile(rec, name):
    """Histogram in mrad, rebinned, normalized to unit area; also returns the band cross section [ub]."""
    h = np.asarray(S.hist(rec, name), dtype=float)
    x, y, e = h[:, 0] * 1e3, h[:, 1] * 1e-3, h[:, 2] * 1e-3      # rad -> mrad, ub/rad -> ub/mrad
    n = len(x) // REBIN * REBIN
    x = x[:n].reshape(-1, REBIN).mean(axis=1)
    e = np.sqrt((e[:n].reshape(-1, REBIN) ** 2).sum(axis=1)) / REBIN
    y = y[:n].reshape(-1, REBIN).mean(axis=1)
    w = np.diff(x).mean()
    sig = float((y * w).sum())
    if ABS:
        return x, y, e, sig
    return x, y / sig, e / sig, sig


def draw(th0, runs):
    recs = {k: S.record(r, "mp2mpR", combine=False) for k, r in runs.items() if S.finished(r)}
    fig, axes = plt.subplots(3, 1, figsize=(13, 15))
    for ax, (name_all, base, xlabel) in zip(axes, PANELS):
        for (label, key, sfx), c in zip(BANDS, BAND_COLORS):
            if key not in recs:
                continue
            x, y, e, sig = profile(recs[key], name_all if sfx == "" else base + sfx)
            ax.step(x, y, where="mid", color=c, lw=1.6, label=label)
            ax.fill_between(x, y - e, y + e, step="mid", color=c, alpha=0.25, lw=0)
        marks = [0.0, th0] if name_all == "th5xslice" else ([0.0, th0] if name_all == "th5" else [0.0])
        for m in marks:
            ax.axvline(m, color="gray", lw=1.0)
            for s in (-1, 1):
                ax.axvline(m + s * INV_GAMMA, color="gray", ls=(0, (4, 2)), lw=1.0)
        ax.set_xlabel(xlabel)
        if ABS:
            ax.set_ylabel(r"$d\sigma/d\theta$ [$\mu$b/mrad]")
            ax.set_yscale("log")
        else:
            ax.set_ylabel(r"$1/\sigma\;d\sigma/d\theta$ [1/mrad]")
            ax.set_ylim(bottom=0)
        ax.grid(True, alpha=0.7, lw=0.9)
    axes[0].set_title(rf"R piece, $\theta_{{\mu'}}$ = {th0} $\pm$ 0.1 mrad, 100 GeV, rotated to $\phi_{{\mu'}} = 0$"
                      "\n" r"(gray: muon directions; dashed: $\pm 1/\gamma$ = $\pm$1.06 mrad)", fontsize=15)
    axes[0].legend(fontsize=13, loc="upper right")
    fig.tight_layout()
    OUT.mkdir(parents=True, exist_ok=True)
    out = OUT / f"21_12_thetafix_{th0}mrad_rings{'_abs' if ABS else ''}.png"
    fig.savefig(out)
    plt.close(fig)
    print(out)


def main():
    for th0, runs in ANGLES.items():
        draw(th0, runs)


if __name__ == "__main__":
    main()
