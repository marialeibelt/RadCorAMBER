#!/usr/bin/env python3
"""The "comet" in the fixed-theta_mu' study (Maria/Jan 23.12.2026, ToDo KW52 point 19, items 2, 3, 6).

Comet = photons opposite to the outgoing muon (rotated frame: -x, y ~ 0). Explanation (Maria/Jan): the proton stays
(nearly) at rest and the photon balances the transverse momentum of the muon:
    E_mu' sin(theta_mu') = E_gamma sin(theta_gamma),   E_mu' + E_gamma ~ E_mu
    -> theta_gamma ~ theta_mu' * E_mu' / E_gamma = theta_mu' * (E_mu - E_gamma) / E_gamma
so a large photon energy means a small photon angle (comet head close to the beam axis).
Plots (weighted events generated from the integration grids, Code/thetafix_events.py):
  (a) <TH0>: photon angle in the scattering plane (rotated frame, only |theta_y| < 0.3 mrad) vs E_gamma, with the
      prediction above; and the same vs the proton recoil Q^2_p / Q^2_el
  (b) all theta-fix angles that exist: fraction of sigma with the proton (nearly) at rest vs theta_mu'
  (c) sketch of the momentum balance (angles exaggerated)
Usage: python3 Code/plot_thetafix_comet.py [sketch]
Output: McMule_Results/Figures/23_12_thetafix_comet/
"""
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

sys.path.insert(0, str(Path(__file__).resolve().parent))
from plot_style import apply_style  # noqa: E402
import softphoton_runs as S  # noqa: E402
import thetafix_events as T  # noqa: E402

apply_style()
OUT = S.BASE / "McMule_Results/Figures/23_12_thetafix_comet"
SLICE = 0.3          # |theta_y| < SLICE mrad: photons close to the scattering plane
REST = 0.01          # "proton at rest": Q^2_p < REST * Q^2_el
# full (all photons > 1 MeV) theta-fix runs; missing/unfinished runs are skipped
RUNS = {2: "evtgen_23_12_thetafix2mrad_R", 3: "evtgen_19_12_thetafix3mrad_R", 4: "evtgen_23_12_thetafix4mrad_R",
        5: "evtgen_23_12_thetafix5mrad_R", 6: "evtgen_23_12_thetafix6mrad_R", 7: "evtgen_23_12_thetafix7mrad_R",
        8: "evtgen_23_12_thetafix8mrad_R", 10: "evtgen_19_12_thetafix10mrad_R", 15: "evtgen_23_12_thetafix15mrad_R"}
NENTER, NSEEDS = 10000, 8


def events(th0):
    return T.derived(T.load(RUNS[th0], NENTER, NSEEDS))


def comet_vs_energy(th0, q):
    """(a) photon angle in the scattering plane vs photon energy, prediction for a proton at rest."""
    w = q["w"] / q["w"].sum()
    m = np.abs(q["thy"]) < SLICE
    r = q["Q2p"] / q["Q2el"]
    xlim = 3.0 * th0 + 3.0
    fig, axes = plt.subplots(1, 2, figsize=(20, 8.5))
    ax = axes[0]
    h = ax.hist2d(q["thx"][m], q["Eph"][m], bins=[np.linspace(-xlim, xlim, 301), np.linspace(0, 100, 201)],
                  weights=w[m], norm=LogNorm(), cmap="viridis")
    fig.colorbar(h[3], ax=ax, label=r"fraction of $\sigma$ per bin")
    eg = np.linspace(1.0, 99.9, 400)
    ax.plot(-th0 * (T.E_BEAM - eg) / eg, eg, color="red", ls=(0, (4, 2)), lw=1.6,
            label=r"proton at rest: $\theta_{\gamma} = -\theta_{\mu'}\,(E_\mu - E_\gamma)/E_\gamma$")
    ax.axvline(th0, color="white", lw=1.0, ls=":")
    ax.axvline(0.0, color="white", lw=1.0, ls=":")
    ax.set_xlim(-xlim, xlim)
    ax.set_xlabel(r"photon angle in the scattering plane $\theta_{\gamma,x}$ [mrad]  (muon at $+\theta_{\mu'}$)")
    ax.set_ylabel(r"$E_\gamma$ [GeV]")
    ax.set_title(rf"photons with $|\theta_{{\gamma,y}}| < {SLICE}$ mrad", fontsize=15)
    ax.legend(loc="lower right", fontsize=13, frameon=True, facecolor="white", framealpha=0.9)
    ax = axes[1]
    h = ax.hist2d(q["thx"][m], np.log10(np.clip(r[m], 1e-6, None)),
                  bins=[np.linspace(-xlim, xlim, 301), np.linspace(-6, 0.5, 131)],
                  weights=w[m], norm=LogNorm(), cmap="viridis")
    fig.colorbar(h[3], ax=ax, label=r"fraction of $\sigma$ per bin")
    ax.axhline(np.log10(REST), color="red", ls=(0, (4, 2)), lw=1.4, label=rf"$Q^2_p = {REST}\,Q^2_{{el}}$")
    ax.set_xlim(-xlim, xlim)
    ax.set_xlabel(r"$\theta_{\gamma,x}$ [mrad]")
    ax.set_ylabel(r"$\log_{10}(Q^2_p / Q^2_{el})$   (proton recoil / elastic)")
    ax.set_title("same photons vs proton recoil", fontsize=15)
    ax.legend(loc="lower left", fontsize=13)
    fig.suptitle(rf"Comet at $\theta_{{\mu'}}$ = {th0} mrad (R, $E_\gamma > 1$ MeV, 100 GeV): "
                 rf"$Q^2_p = 2 M_p T_p$, $Q^2_{{el}}$ = elastic $Q^2$ at the muon angle", fontsize=15)
    fig.tight_layout()
    out = OUT / f"23_12_thetafix_{th0}mrad_comet_vs_Egamma.png"
    fig.savefig(out)
    plt.close(fig)
    print(f"Saved {out}")


def fraction_vs_theta(done):
    """(b) share of sigma with the proton (nearly) at rest, and the elastic-like share, vs theta_mu'."""
    th, frac, el, med = [], [], [], []
    for th0, q in done.items():
        w = q["w"]
        r = q["Q2p"] / q["Q2el"]
        rest = r < REST
        th.append(th0)
        frac.append(w[rest].sum() / w.sum())
        el.append(w[(r > 0.9) & (r < 1.1)].sum() / w.sum())
        o = np.argsort(q["Eph"][rest])
        cw = np.cumsum(w[rest][o]) / w[rest].sum()
        med.append(q["Eph"][rest][o][np.searchsorted(cw, 0.5)])
    fig, ax = plt.subplots(figsize=(12, 7.5))
    ax.plot(th, frac, "o-", ms=9, lw=1.8, label=rf"proton at rest ($Q^2_p < {REST}\,Q^2_{{el}}$) = comet")
    ax.plot(th, el, "s--", ms=8, lw=1.5, label=r"elastic-like ($0.9 < Q^2_p/Q^2_{el} < 1.1$)")
    for x, y, e in zip(th, frac, med):
        ax.annotate(rf"$\tilde E_\gamma$ = {e:.0f} GeV", (x, y), textcoords="offset points", xytext=(6, 8), fontsize=11)
    ax.set_xlabel(r"$\theta_{\mu'}$ [mrad]")
    ax.set_ylabel(r"fraction of $\sigma$ (R, $E_\gamma > 1$ MeV)")
    ax.set_ylim(0, 1)
    ax.set_title(r"Share of the comet configuration vs muon angle (label: median $E_\gamma$ of the comet events)", fontsize=14)
    ax.legend(fontsize=13)
    fig.tight_layout()
    out = OUT / "23_12_thetafix_comet_fraction_vs_theta.png"
    fig.savefig(out)
    plt.close(fig)
    print(f"Saved {out}")
    for x, f, e in zip(th, frac, el):
        print(f"  {x:3d} mrad: comet {f:.3f}, elastic-like {e:.3f}")


def sketch():
    """(c) momentum balance with the proton at rest, two muon energies (angles exaggerated)."""
    th = np.radians(20.0)                  # exaggerated muon angle
    blue, orange = "#1f77b4", "#e67e22"
    fig, axes = plt.subplots(2, 1, figsize=(14, 11))
    cases = ((0.75, r"high $E_{\mu'}$  →  low $E_\gamma$  →  large photon angle"),
             (0.35, r"low $E_{\mu'}$  →  high $E_\gamma$  →  small photon angle (comet head, close to the beam)"))
    for ax, (emu, title) in zip(axes, cases):
        kp = emu * np.array([np.cos(th), np.sin(th)])
        g = np.array([1.0, 0.0]) - kp       # photon = k - k' (the proton takes nothing)
        arrow = dict(length_includes_head=True, head_width=0.035, head_length=0.05, lw=2.4)
        ax.arrow(-1.0, 0, 1.0, 0, color="black", **arrow)
        ax.text(-0.5, 0.05, r"incoming $\mu$  (length $E_\mu$)", fontsize=15, ha="center")
        ax.plot(0, 0, "o", ms=18, color="#c0392b", zorder=5)
        ax.text(-0.03, -0.07, "proton\n(stays at rest)", fontsize=13, ha="right", va="top")
        ax.arrow(0, 0, *kp, color=blue, **arrow)
        ax.text(kp[0] + 0.03, kp[1], r"$\mu'$: fixed $\theta_{\mu'}$, length $E_{\mu'}$", fontsize=15, color=blue, va="center")
        ax.arrow(0, 0, *g, color=orange, **arrow)
        ax.text(g[0] + 0.03, g[1], r"$\gamma$: length $E_\gamma \approx E_\mu - E_{\mu'}$", fontsize=15, color=orange, va="center")
        ax.text(0.03, 0.5 * kp[1] + 0.01, r"$\theta_{\mu'}$", fontsize=14, color=blue)
        # y-balance: dotted verticals of equal length
        ax.plot([kp[0], kp[0]], [0, kp[1]], color=blue, ls=":", lw=1.4)
        ax.plot([g[0], g[0]], [0, g[1]], color=orange, ls=":", lw=1.4)
        # x-projections below: blue + orange = E_mu
        y0 = -0.42
        ax.plot([0, kp[0]], [y0, y0], color=blue, lw=6, solid_capstyle="butt")
        ax.plot([kp[0], kp[0] + g[0]], [y0, y0], color=orange, lw=6, solid_capstyle="butt")
        ax.plot([-1.0, 0.0], [y0, y0], color="black", lw=6, solid_capstyle="butt")
        ax.text(-0.5, y0 - 0.05, r"$E_\mu$", fontsize=14, ha="center", va="top")
        ax.text(0.5 * (kp[0] + g[0]), y0 - 0.05, r"x-projections: $E_{\mu'}\cos\theta_{\mu'} + E_\gamma\cos\theta_\gamma \approx E_\mu$",
                fontsize=14, ha="center", va="top")
        ax.text(1.12, 0.0, r"y: $E_{\mu'}\sin\theta_{\mu'} = E_\gamma\sin\theta_\gamma$" "\n(dotted lines equally long)",
                fontsize=14, va="center")
        ax.set_xlim(-1.05, 1.75)
        ax.set_ylim(-0.6, 0.35)
        ax.set_aspect("equal")
        ax.axis("off")
        ax.set_title(title, fontsize=16)
    fig.suptitle(r"Comet: the photon balances the transverse momentum of the muon, the proton stays at rest" "\n"
                 r"$\Rightarrow\ \theta_\gamma \approx \theta_{\mu'}\,E_{\mu'}/E_\gamma$, opposite side of the muon"
                 r"  (angles exaggerated: 20° instead of a few mrad)", fontsize=16)
    fig.tight_layout()
    out = OUT / "23_12_thetafix_comet_sketch.png"
    fig.savefig(out)
    plt.close(fig)
    print(f"Saved {out}")


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    sketch()
    if sys.argv[1:] == ["sketch"]:
        return
    done = {}
    for th0, run in RUNS.items():
        if not S.finished(run):
            print(f"skip {th0} mrad (run not finished: {run})")
            continue
        done[th0] = events(th0)
        comet_vs_energy(th0, done[th0])
    fraction_vs_theta(done)


if __name__ == "__main__":
    main()
