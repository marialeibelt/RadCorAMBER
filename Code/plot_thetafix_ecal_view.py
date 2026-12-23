#!/usr/bin/env python3
"""Fixed theta_mu' side study (Maria 21.12.2026, ToDo KW52 point 15): photon rings as seen by the ECAL (spatial, not angles).

McMule only fills 1D histograms, so the 2D picture needs events. In the theta-fix runs (R with a photon cut, no
counter-events) all weights are positive, so events are generated directly from the existing integration grids
(McMule generator, features VCu = cell resampling, NO unweighting, one piece; the fixed-angle window lets only ~1 % of
the calls pass and unweighting would keep only ~1 % of those, so the weighted events are histogrammed with their weights;
small samples, seeds not from the production registry).
Each photon is boosted to the lab and projected onto the ECAL2 plane, D = 36.452 m behind the target
(same d_detec as in the userfile; straight line, no field, no detector):  x = D px/pz,  y = D py/pz.
  - rotated:   event rotated around z so that the outgoing muon hits at +x -> two rings: around the beam spot (incoming
               muon) and around the muon hit point (outgoing muon), radius ~ D/gamma = 3.9 cm
  - unrotated: as in the lab -> volcano (outgoing-muon ring smeared over phi to a circle of radius D tan(theta_mu'))
Only photon positions and weights are kept (npz next to the run, <run>/ecal_view/photons_w_seed<seed>.npz); LHE files are deleted.
Usage: python3 Code/plot_thetafix_ecal_view.py
Output: McMule_Results/Figures/21_12_thetafix_ecal_view/21_12_thetafix_<TH0>mrad_ecal_<band>.png
"""
import subprocess
from concurrent.futures import ProcessPoolExecutor
import sys
import tempfile
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

sys.path.insert(0, str(Path(__file__).resolve().parent))
from plot_style import apply_style  # noqa: E402
import softphoton_runs as S  # noqa: E402
import plot_thetafix_rings as R  # noqa: E402   (same runs and bands)

apply_style()
OUT = S.BASE / "McMule_Results/Figures/21_12_thetafix_ecal_view"
GEN = "/nfs/freenas/tuph/e18/project/prm/mleibelt/AMBER_Repo/mcmule-event-generator/build/src/mcmule"
D = 36.452                       # target -> ECAL2 [m]
ITMX, SEED0 = 2, 777001
NSEEDS = {"full": 16, "soft": 4, "e95": 4, "e200": 4}       # independent seeds per run, combined (Maria 21.12.: a bit more statistics)
NENTER = {"full": 10000, "soft": 300, "e95": 2000, "e200": 2000}   # x1000 calls per iteration; ~0.1-0.3 M weighted events each
# (label, run key, E_gamma range [MeV] applied to the generated photons, file tag)
BANDS = [
    (r"all, $E_\gamma > 1$ MeV", "full", (1.0, np.inf), "all"),
    (r"$E_\gamma = 1$–$100$ MeV", "soft", (1.0, 100.0), "soft1-100MeV"),
    (r"$E_\gamma = 95$–$105$ MeV", "e95", (95.0, 105.0), "E95-105MeV"),
    (r"$E_\gamma = 200$–$300$ MeV", "e200", (200.0, 300.0), "E200-300MeV"),
    (r"visible, $E_\gamma > 200$ MeV", "full", (200.0, np.inf), "vis200MeV"),
]


def generate(key, run, seed):
    """Photon positions at ECAL2 [cm] (rotated x, y; unrotated x, y) and lab energies [MeV]; cached as npz."""
    folder = S.RUNS / run
    cache = folder / "ecal_view" / f"photons_w_seed{seed}.npz"
    if cache.exists():
        return dict(np.load(cache))
    grid = sorted((folder / "out").glob("*.mcmule"))[0]
    with tempfile.TemporaryDirectory() as tmp:          # honours TMPDIR (LHE files are a few 100 MB)
        lhe = Path(tmp) / "ev.lhe"
        card = "\n".join(map(str, [NENTER[key], ITMX, seed, 1, lhe, "VCu", "1.", grid])) + "\n"
        subprocess.run([GEN, "--gen", str(folder / "user.so")], input=card, text=True, check=True,
                       stdout=subprocess.DEVNULL, cwd=tmp)
        mu, ph, w, pin = [], [], [], None
        with open(lhe) as fh:
            for line in fh:
                f = line.split()
                if line.lstrip().startswith("<event"):
                    w.append(float(next(fh).split()[2]))                 # event weight (3rd entry of the event line)
                elif len(f) == 13 and f[1] == "-1" and f[0] == "2212" and pin is None:
                    pin = [float(v) for v in f[6:10]]                     # incoming proton (CMS): px py pz E
                elif len(f) == 13 and f[1] in ("1", "+1"):      # outgoing particles (LHE writes "+1")
                    if f[0] == "13":
                        mu.append([float(v) for v in f[6:10]])
                    elif f[0] == "22":
                        ph.append([float(v) for v in f[6:10]])
    mu, ph, w = np.array(mu), np.array(ph), np.array(w)
    assert len(mu) == len(ph) == len(w), "one muon and one photon per event expected"
    assert (w > 0).all(), "negative weights: this script assumes R with a photon cut (no counter-events)"
    b = pin[2] / pin[3]                      # proton velocity in the CMS (< 0); boosting by it brings the proton at rest
    g = 1.0 / np.sqrt(1.0 - b * b)

    def lab(p):
        q = p.copy()
        q[:, 2] = g * (p[:, 2] - b * p[:, 3])
        q[:, 3] = g * (p[:, 3] - b * p[:, 2])
        return q
    mu, ph = lab(mu), lab(ph)
    phi = np.arctan2(mu[:, 1], mu[:, 0])
    c, s = np.cos(phi), np.sin(phi)
    pxr, pyr = c * ph[:, 0] + s * ph[:, 1], -s * ph[:, 0] + c * ph[:, 1]
    res = dict(xr=100 * D * pxr / ph[:, 2], yr=100 * D * pyr / ph[:, 2],
               xu=100 * D * ph[:, 0] / ph[:, 2], yu=100 * D * ph[:, 1] / ph[:, 2],
               E=1e3 * ph[:, 3], w=w, thmu=np.arctan2(np.hypot(mu[:, 0], mu[:, 1]), mu[:, 2]))
    cache.parent.mkdir(exist_ok=True)
    np.savez_compressed(cache, **res)
    return res


def combine(key, run, pool):
    """All seeds of one run concatenated; same calls per seed, so the weights can simply be pooled."""
    seeds = [SEED0 + i for i in range(NSEEDS[key])]
    parts = list(pool.map(generate, [key] * len(seeds), [run] * len(seeds), seeds))
    return {k: np.concatenate([p[k] for p in parts]) for k in parts[0]}


def draw(th0, label, tag, d):
    m = (d["E"] >= d["band"][0]) & (d["E"] < d["band"][1])
    w = d["w"][m]
    neff = w.sum() ** 2 / (w * w).sum()                 # effective number of equally weighted events
    rmu = 100 * D * np.tan(th0 * 1e-3)                  # muon hit radius [cm]
    rg = 100 * D * R.INV_GAMMA * 1e-3                   # D/gamma [cm]
    lim = 1.5 * rmu
    bins = np.linspace(-lim, lim, 301)
    fig, axes = plt.subplots(1, 2, figsize=(19, 8.6))
    for ax, (x, y, title) in zip(axes, [(d["xr"], d["yr"], r"rotated: outgoing muon always at $+x$ (rings)"),
                                        (d["xu"], d["yu"], "unrotated, as in the lab (volcano)")]):
        h = ax.hist2d(x[m], y[m], bins=bins, weights=d["w"][m] / d["w"][m].sum(), norm=LogNorm(), cmap="viridis")
        fig.colorbar(h[3], ax=ax, label=r"fraction of $\sigma$ per bin")
        ax.set_aspect("equal")
        ax.set_xlabel("x at ECAL2 [cm]")
        ax.set_ylabel("y at ECAL2 [cm]")
        ax.set_title(title, fontsize=15)
        centers = [(0.0, 0.0), (rmu, 0.0)] if "rotated:" in title else [(0.0, 0.0)]
        for cx, cy in centers:
            ax.plot(cx, cy, "+", color="red", ms=14, mew=2)
            ax.add_patch(plt.Circle((cx, cy), rg, fill=False, color="red", ls=(0, (4, 2)), lw=1.2))
        if "unrotated" in title:
            ax.add_patch(plt.Circle((0, 0), rmu, fill=False, color="red", ls=(0, (4, 2)), lw=1.2))
    fig.suptitle(rf"Photon hits on the ECAL2 plane ({D} m behind the target), $\theta_{{\mu'}}$ = {th0} mrad, {label}, "
                 rf"{m.sum():,} weighted events (effective {neff:,.0f})" "\n"
                 rf"red +: beam spot (0, 0) and muon hit ({rmu:.1f} cm); dashed: $D/\gamma$ = {rg:.1f} cm around them"
                 r" and the muon circle; straight lines, no magnet, no detector", fontsize=14)
    fig.tight_layout()
    OUT.mkdir(parents=True, exist_ok=True)
    out = OUT / f"21_12_thetafix_{th0}mrad_ecal_{tag}.png"
    fig.savefig(out)
    plt.close(fig)
    return out


def main():
    for th0, runs in R.ANGLES.items():
        with ProcessPoolExecutor(max_workers=4) as pool:      # 16 in parallel thrashed the node (killed after 1 h, 21.12.)
            data = {k: combine(k, r, pool) for k, r in runs.items() if S.finished(r)}
        for label, key, band, tag in BANDS:
            if key in data:
                print(draw(th0, label, tag, dict(data[key], band=band)))


if __name__ == "__main__":
    main()
