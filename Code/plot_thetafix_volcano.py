#!/usr/bin/env python3
"""Fixed theta_mu' side study (Maria 21.12.2026, ToDo KW52 point 15): photon "volcano" in the UNROTATED lab frame.

Without a cut on the azimuth the cross section is symmetric around the beam axis, so the 2D photon distribution in the
plane (theta_x, theta_y) follows exactly from the radial histogram th5 (photon angle to the beam axis):
    d sigma / d Omega(theta) = (d sigma / d theta) / (2 pi sin theta)
(no event generation needed). Center = crater of the incoming-muon cone (exact zero for soft photons in the eikonal
limit), rim at ~1/gamma, outer ring wall at TH0 (outgoing-muon cone smeared over phi). Drawn as 3D surface and 2D map
(style of the bremsstrahlung peak plots in J. Friedrich, PhD thesis Mainz 2000, Figs. 2.3, 2.6, C.1, C.2).
Dip depth = d sigma/d Omega in the innermost bin / maximum of d sigma/d Omega on the crater rim (theta < TH0/2).
Bands as in plot_thetafix_rings.py. Usage: python3 Code/plot_thetafix_volcano.py
Output: McMule_Results/Figures/21_12_thetafix_volcano/21_12_thetafix_<TH0>mrad_volcano_<band>.png + dip_depths.txt
"""
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import cm

sys.path.insert(0, str(Path(__file__).resolve().parent))
from plot_style import apply_style  # noqa: E402
import softphoton_runs as S  # noqa: E402
import plot_thetafix_rings as R  # noqa: E402   (same runs and bands)

apply_style()
OUT = S.BASE / "McMule_Results/Figures/21_12_thetafix_volcano"
BAND_TAGS = ["all", "soft1-100MeV", "E95-105MeV", "E200-300MeV", "vis200MeV"]   # same order as R.BANDS


def density(rec, name):
    """Radial d sigma/d Omega [ub/mrad^2] at the bin centers theta [mrad], with errors."""
    h = np.asarray(S.hist(rec, name), dtype=float)
    th, y, e = h[:, 0] * 1e3, h[:, 1] * 1e-3, h[:, 2] * 1e-3          # mrad, ub/mrad
    dens = y / (2 * np.pi * th)                                        # small angles: sin theta ~ theta
    return th, dens, e / (2 * np.pi * th)


def surface(ax, X, Y, Z, zlabel):
    ax.plot_surface(X, Y, Z, cmap=cm.viridis, rstride=3, cstride=3, linewidth=0.15, edgecolor="k", alpha=0.95)
    ax.set_xlabel(r"$\theta_{\gamma,x}$ [mrad]", labelpad=10)
    ax.set_ylabel(r"$\theta_{\gamma,y}$ [mrad]", labelpad=10)
    ax.set_zlabel(zlabel, labelpad=14)
    ax.view_init(elev=28, azim=-60)


def draw(th0, label, tag, th, dens, err):
    dens = dens / dens.max()
    floor = max(dens[dens > 0].min(), 1e-4)
    f = lambda r: np.interp(r, th, dens, left=dens[0], right=floor)   # noqa: E731
    fig = plt.figure(figsize=(27, 8))
    # (a) overview, log height (cf. Friedrich Fig. C.1)
    g = np.linspace(-1.6 * th0, 1.6 * th0, 301)
    X, Y = np.meshgrid(g, g)
    L = np.log10(np.clip(f(np.hypot(X, Y)), floor, None))
    surface(fig.add_subplot(1, 3, 1, projection="3d"), X, Y, L, r"$\log_{10}\,d\sigma/d\Omega$ (max = 0)")
    # (b) crater zoom, linear, cut open along theta_y = 0 (cf. Friedrich Fig. 2.3)
    z = 2.5 * R.INV_GAMMA
    gx = np.linspace(-z, z, 241)
    gy = np.linspace(0.0, z, 121)
    Xz, Yz = np.meshgrid(gx, gy)
    surface(fig.add_subplot(1, 3, 2, projection="3d"), Xz, Yz, f(np.hypot(Xz, Yz)),
            r"$d\sigma/d\Omega$ (max = 1)")
    # (c) top view, log color
    ax2 = fig.add_subplot(1, 3, 3)
    im = ax2.pcolormesh(X, Y, L, cmap="viridis", shading="auto")
    ax2.set_aspect("equal")
    ax2.set_xlabel(r"$\theta_{\gamma,x}$ [mrad]")
    ax2.set_ylabel(r"$\theta_{\gamma,y}$ [mrad]")
    for r in (R.INV_GAMMA, th0):
        ax2.add_patch(plt.Circle((0, 0), r, fill=False, color="white", ls=(0, (4, 2)), lw=1.0))
    fig.colorbar(im, ax=ax2, label=r"$\log_{10}\,d\sigma/d\Omega$ (max = 0)")
    fig.suptitle(rf"Photon distribution (unrotated), $\theta_{{\mu'}}$ = {th0} mrad, {label}:  overview (log), "
                 r"crater zoom cut open at $\theta_{\gamma,y} = 0$ (linear), top view (log)"
                 "\n" r"(from $d\sigma/d\theta_\gamma$ via azimuthal symmetry; dashed circles: $1/\gamma$ and $\theta_{\mu'}$)",
                 fontsize=15)
    fig.subplots_adjust(wspace=0.32)
    OUT.mkdir(parents=True, exist_ok=True)
    out = OUT / f"21_12_thetafix_{th0}mrad_volcano_{tag}.png"
    fig.savefig(out)
    plt.close(fig)
    return out


def main():
    lines = ["# dip depth = dsigma/dOmega(innermost bin) / max dsigma/dOmega on the crater rim (theta < TH0/2)",
             "# TH0[mrad]  band  theta_inner[mrad]  depth  error  theta_rim_max[mrad]"]
    for th0, runs in R.ANGLES.items():
        recs = {k: S.record(r, "mp2mpR", combine=False) for k, r in runs.items() if S.finished(r)}
        for (label, key, sfx), tag in zip(R.BANDS, BAND_TAGS):
            if key not in recs:
                continue
            th, dens, err = density(recs[key], "th5" + sfx)
            rim = th < th0 / 2
            i = int(np.argmax(np.where(rim, dens, -np.inf)))
            depth, derr = dens[0] / dens[i], err[0] / dens[i]
            lines.append(f"{th0:3d}  {tag:13s}  {th[0]:.4f}  {depth:.4f}  {derr:.4f}  {th[i]:.3f}")
            print(draw(th0, label, tag, th, dens, err))
    (OUT / "dip_depths.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
