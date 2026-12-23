#!/usr/bin/env python3
"""Fixed theta_mu': check of the rotation with phi_mu' = 1 +- 0.05 rad (Maria/Jan 23.12.2026, ToDo KW52 point 19, item 1).

The phi runs (userfile_thetafix_{3,10}mrad_phi1rad.f95) only accept events with the outgoing muon at phi = 1 +- 0.05 rad and
rotate every event by the FIXED angle 1 rad (instead of the muon's own phi). If the rotation is right, the whole photon picture
just turns by 1 rad with the muon:
  - th5 (photon to beam axis) and th35 (photon to outgoing muon) do not depend on any rotation -> must agree with the
    standard run (all phi, rotated per event) within the statistical uncertainty.
  - th5xsl (scattering-plane slice |th_y| < 0.3 mrad) is only approximately the same: with the fixed rotation the muon sits up
    to 0.05 rad off the x axis, i.e. up to 0.15 mrad (3 mrad) or 0.5 mrad (10 mrad) in y.
  - lab picture (events generated from the grid, NOT rotated): photons around the beam axis and around the muon at phi = 1 rad.
Each curve normalized to unit area (shape comparison).
Usage: python3 Code/plot_thetafix_phicheck.py
Output: McMule_Results/Figures/23_12_thetafix_phicheck/
"""
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

sys.path.insert(0, str(Path(__file__).resolve().parent))
from plot_style import apply_style, COLORS  # noqa: E402
import softphoton_runs as S  # noqa: E402
import plot_thetafix_rings as R  # noqa: E402
import thetafix_events as T  # noqa: E402

apply_style()
OUT = S.BASE / "McMule_Results/Figures/23_12_thetafix_phicheck"
RUNS = {3: ("evtgen_19_12_thetafix3mrad_R", "evtgen_23_12_thetafix3mrad_phi1rad_R"),
        10: ("evtgen_19_12_thetafix10mrad_R", "evtgen_23_12_thetafix10mrad_phi1rad_R")}
PHI0 = 1.0


def profiles():
    fig, axes = plt.subplots(len(RUNS), 3, figsize=(22, 6.5 * len(RUNS)))
    lines = []
    for row, (th0, (std, phi)) in zip(axes, RUNS.items()):
        recs = {"std": S.record(std, "mp2mpR", combine=False), "phi": S.record(phi, "mp2mpR", combine=False)}
        for ax, (name, _, xlabel) in zip(row, R.PANELS):
            prof = {}
            for key, lab, c in [("std", r"standard: all $\phi_{\mu'}$, rotated per event", "#333333"),
                                ("phi", r"$\phi_{\mu'} = 1 \pm 0.05$ rad, rotated by 1 rad", COLORS["R"])]:
                x, y, e, _ = R.profile(recs[key], name)
                prof[key] = (y, e)
                ax.step(x, y, where="mid", color=c, lw=1.6, label=lab)
                ax.fill_between(x, y - e, y + e, step="mid", color=c, alpha=0.25, lw=0)
            (y1, e1), (y2, e2) = prof["std"], prof["phi"]
            m = (e1 > 0) & (e2 > 0)
            chi2 = float((((y1 - y2)[m]) ** 2 / (e1[m] ** 2 + e2[m] ** 2)).sum())
            lines.append(f"{th0:3d} mrad  {name:10s}  chi2/ndf = {chi2:.1f}/{m.sum()}")
            for mu in (0, th0):
                ax.axvline(mu, color="gray", lw=1.0)
            ax.set_xlabel(xlabel, fontsize=13)
            ax.set_ylabel(r"$1/\sigma\;d\sigma/d\theta$ [1/mrad]")
            ax.set_ylim(bottom=0)
            ax.set_title(rf"$\theta_{{\mu'}}$ = {th0} mrad:  $\chi^2$/ndf = {chi2:.0f}/{m.sum()}", fontsize=14)
        row[0].legend(fontsize=12, loc="upper right")
    fig.suptitle(r"Rotation check: photon profiles for $\phi_{\mu'} = 1 \pm 0.05$ rad vs all $\phi_{\mu'}$ "
                 r"(R, $E_\gamma > 1$ MeV, 100 GeV; middle and right panels do not depend on the rotation)", fontsize=15)
    fig.tight_layout()
    OUT.mkdir(parents=True, exist_ok=True)
    out = OUT / "23_12_thetafix_phicheck_profiles.png"
    fig.savefig(out)
    plt.close(fig)
    print(f"Saved {out}")
    print("\n".join(lines))
    (OUT / "chi2.txt").write_text("\n".join(lines) + "\n")


def lab_picture():
    fig, axes = plt.subplots(1, len(RUNS), figsize=(10 * len(RUNS), 9))
    for ax, (th0, (_, phi)) in zip(axes, RUNS.items()):
        d = T.derived(T.load(phi, 10000, 4))
        w = d["w"] / d["w"].sum()
        lim = 1.6 * th0
        b = np.linspace(-lim, lim, 321)
        h = ax.hist2d(d["thx_lab"], d["thy_lab"], bins=[b, b], weights=w, norm=LogNorm(), cmap="viridis")
        fig.colorbar(h[3], ax=ax, label=r"fraction of $\sigma$ per bin")
        r = np.linspace(0, lim, 2)
        ax.plot(r * np.cos(PHI0), r * np.sin(PHI0), color="red", ls=(0, (4, 2)), lw=1.3, label=r"$\phi = 1$ rad")
        for s in (-1, 1):
            ax.plot(r * np.cos(PHI0 + s * 0.05), r * np.sin(PHI0 + s * 0.05), color="white", ls=":", lw=1.0)
        mu = (d["phimu"].mean(), np.average(d["phimu"], weights=w), d["phimu"].min(), d["phimu"].max())
        ax.plot(th0 * np.cos(PHI0), th0 * np.sin(PHI0), "o", mfc="none", mec="red", ms=14, mew=1.5, label="outgoing muon")
        ax.set_aspect("equal")
        ax.set_xlabel(r"$\theta_{\gamma,x}$ (lab, not rotated) [mrad]")
        ax.set_ylabel(r"$\theta_{\gamma,y}$ (lab) [mrad]")
        ax.set_title(rf"$\theta_{{\mu'}}$ = {th0} mrad: muon $\phi$ = {mu[2]:.3f}–{mu[3]:.3f} rad (mean {mu[1]:.3f})", fontsize=14)
        ax.legend(loc="lower right", fontsize=12, frameon=True, facecolor="white", framealpha=0.9)
        print(f"{th0} mrad: {len(w):,} events, muon phi {mu[2]:.4f}..{mu[3]:.4f}, weighted mean {mu[1]:.4f}")
    fig.suptitle(r"Lab picture of the $\phi_{\mu'} = 1 \pm 0.05$ rad runs (photons, R, $E_\gamma > 1$ MeV): "
                 r"the photon pattern must point along $\phi = 1$ rad", fontsize=15)
    fig.tight_layout()
    out = OUT / "23_12_thetafix_phicheck_lab.png"
    fig.savefig(out)
    plt.close(fig)
    print(f"Saved {out}")


if __name__ == "__main__":
    profiles()
    lab_picture()
