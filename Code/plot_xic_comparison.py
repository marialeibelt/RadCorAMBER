#!/usr/bin/env python3
"""Compare the NLO integrations with xi_c = 1, 0.1 and 0.001 (2026-12-07).

FKS: the physical result NLO0 + R must not depend on xi_c; only the split between
the pieces moves (R grows by ~0.69 ub per decade of xi_c, NLO0 shrinks by the same).

Runs (event-generator build, full kinematics 0.0316-4 mrad, no beam spread, same statistics):
  xi_c = 1     : evtgen_24_11_NLO0corrected
  xi_c = 0.1   : evtgen_25_11_xi01_NLO0corrected
  xi_c = 0.001 : evtgen_03_12_xi0001_NLO0R   (newer userfile; d_detec differs -> x5/y5 not compared)

Plots per observable (th3, Qsq, Emu, th5, Eph, phi5; costh3 is a single bin -> skipped):
  top    : NLO0 + R for the three xi_c
  middle : ratio (NLO0+R)(xi_c) / (NLO0+R)(xi_c = 1) with statistical band
  bottom : the pieces NLO0 - NLO0(xi_c=1) and R separately (they move, the sum does not)
plus one summary figure (integrated values, pull chi2 per observable) and the
R photon-energy spectrum (photon events only -> must be identical for all xi_c).

Output: McMule_Results/Figures/07_12_xic_comparison/, values in McMule_Results/Vals/07_12_xic_comparison/
"""
import contextlib
import io
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pymule import setup, sigma, mergefks, conv

sys.path.insert(0, str(Path(__file__).resolve().parent))
from plot_style import apply_style, COLORS  # noqa: E402

apply_style()

BASE = Path("/nfs/momos/user/mleibelt")
RUNS = BASE / "McMule_Runs"   # all McMule run folders (moved there 21.12.2026)
OUT = BASE / "McMule_Results/Figures/07_12_xic_comparison"
VALS = BASE / "McMule_Results/Vals/07_12_xic_comparison"
RUNS = [("1", "evtgen_24_11_NLO0corrected", COLORS["F"]),
        ("0.1", "evtgen_25_11_xi01_NLO0corrected", COLORS["R"]),
        ("0.001", "evtgen_03_12_xi0001_NLO0R", COLORS["SUM"])]
HISTS = {  # userfile units: angles in rad, energies in MeV, Q2 in MeV^2 -> scale to mrad / GeV / GeV^2
    "th3": (1e3, r"muon angle $\theta_\mu$ [mrad]", "log"),
    "Qsq": (1e-6, r"$Q^2$ (from muon) [GeV$^2$]", "log"),
    "Emu": (1e-3, r"muon energy $E_\mu$ [GeV]", "log"),
    "th5": (1e3, r"photon angle $\theta_\gamma$ [mrad]", "log"),
    "Eph": (1e-3, r"photon energy $E_\gamma$ [GeV]", "log"),
    "phi5": (1.0, r"photon azimuth $\phi_\gamma$ [rad]", "lin"),
}


def load(run):
    """NLO0, R and NLO0 + R records (ub) of one run."""
    with contextlib.redirect_stdout(io.StringIO()):
        setup(folder=str(RUNS / run / "out"))
        nlo0 = mergefks(sigma("mp2mpNLO0")) * conv
        r = mergefks(sigma("mp2mpR")) * conv
        tot = mergefks(sigma("mp2mpNLO0"), sigma("mp2mpR")) * conv
    return {"NLO0": nlo0, "R": r, "SUM": tot}


def hist(rec, key):
    a = np.asarray(rec[key], dtype=float)[:, :3]
    return a[np.isfinite(a[:, 0])]  # drop under-/overflow rows (x = -inf, +inf)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    VALS.mkdir(parents=True, exist_ok=True)
    data = {xi: load(run) for xi, run, _ in RUNS}
    ref = data["1"]
    lines = ["xi_c  NLO0 [ub]  R [ub]  NLO0+R [ub]  diff to xi_c=1 [ub] (sigma)"]
    for xi, run, _ in RUNS:
        v = {k: data[xi][k]["value"] for k in ("NLO0", "R", "SUM")}
        d = v["SUM"][0] - ref["SUM"]["value"][0]
        e = np.hypot(v["SUM"][1], ref["SUM"]["value"][1])
        lines.append(f"{xi:>5}  {v['NLO0'][0]:.5f}({v['NLO0'][1]:.5f})  {v['R'][0]:.5f}({v['R'][1]:.5f})  "
                     f"{v['SUM'][0]:.5f}({v['SUM'][1]:.5f})  {d:+.5f} ({d / e if e else 0:+.2f} sigma)  [{run}]")

    pulls_summary = {}
    for key, (xscale, xlabel, yscale) in HISTS.items():
        href = hist(ref["SUM"], key)
        fig, (ax0, ax1, ax2) = plt.subplots(3, 1, figsize=(11, 12), sharex=True,
                                            gridspec_kw={"height_ratios": [2.2, 1.2, 1.4]})
        for xi, run, color in RUNS:
            h = hist(data[xi]["SUM"], key)
            if h.shape != href.shape or not np.allclose(h[:, 0], href[:, 0]):
                lines.append(f"{key}: binning of xi_c={xi} differs from xi_c=1 -> skipped")
                continue
            x = h[:, 0] * xscale
            ax0.step(x, h[:, 1], where="mid", color=color, lw=1.8, label=rf"NLO0 + R, $\xi_c$ = {xi}")
            if xi != "1":
                ok = href[:, 1] != 0
                ratio = np.where(ok, h[:, 1] / np.where(ok, href[:, 1], 1), np.nan)
                err = np.where(ok, np.hypot(h[:, 2], href[:, 2]) / np.abs(np.where(ok, href[:, 1], 1)), np.nan)
                ax1.step(x, ratio, where="mid", color=color, lw=1.5, label=rf"$\xi_c$ = {xi} / $\xi_c$ = 1")
                ax1.fill_between(x, 1 - err, 1 + err, step="mid", color=color, alpha=0.18, lw=0)
                sel = ok & (np.hypot(h[:, 2], href[:, 2]) > 0)
                pull = (h[sel, 1] - href[sel, 1]) / np.hypot(h[sel, 2], href[sel, 2])
                pulls_summary[(key, xi)] = (np.sum(pull ** 2) / max(len(pull), 1), len(pull))
                dn = hist(data[xi]["NLO0"], key)[:, 1] - hist(ref["NLO0"], key)[:, 1]
                ax2.step(x, dn, where="mid", color=color, lw=1.4, ls="--",
                         label=rf"NLO0($\xi_c$={xi}) − NLO0($\xi_c$=1)")
            ax2.step(x, hist(data[xi]["R"], key)[:, 1], where="mid", color=color, lw=1.4,
                     label=rf"R($\xi_c$={xi})")
        ax0.set_yscale("log" if yscale == "log" else "linear")
        ax0.set_ylabel(r"d$\sigma$/dx [µb per userfile unit]")
        ax0.legend(fontsize=12)
        ax0.set_title(rf"$\xi_c$ comparison: {key}")
        ax1.axhline(1, color=COLORS["REF"], lw=1, ls="--")
        ax1.set_ylabel("ratio to $\\xi_c$ = 1")
        ax1.legend(fontsize=11, ncol=2)
        lo, hi = np.nanpercentile(np.concatenate([l.get_ydata() for l in ax1.lines[1:]] or [np.array([1.])]), [2, 98])
        pad = max(abs(lo - 1), abs(hi - 1), 1e-6) * 1.5
        ax1.set_ylim(1 - pad, 1 + pad)
        ax2.axhline(0, color=COLORS["REF"], lw=1)
        ax2.set_ylabel("pieces [µb per unit]")
        ax2.set_xlabel(xlabel)
        ax2.legend(fontsize=10, ncol=2)
        if key in ("th3", "Qsq", "Emu", "Eph"):
            ax2.set_xscale("linear")
        fig.savefig(OUT / f"07_12_xic_{key}.png")
        plt.close(fig)

    # summary: integrated values + pull chi2/ndf
    fig, (a0, a1) = plt.subplots(1, 2, figsize=(17, 6.5), gridspec_kw={"wspace": 0.55})
    xs = np.arange(len(RUNS))
    tot = np.array([data[xi]["SUM"]["value"] for xi, _, _ in RUNS])
    a0.errorbar(xs, tot[:, 0] - tot[0, 0], yerr=tot[:, 1], fmt="o", color=COLORS["SUM"], ms=9, capsize=5,
                label="NLO0 + R")
    rr = np.array([data[xi]["R"]["value"][0] for xi, _, _ in RUNS])
    nn = np.array([data[xi]["NLO0"]["value"][0] for xi, _, _ in RUNS])
    a0b = a0.twinx()
    a0b.plot(xs, rr - rr[0], "s--", color=COLORS["R"], label="R − R(ξ_c=1)")
    a0b.plot(xs, nn - nn[0], "^--", color=COLORS["F"], label="NLO0 − NLO0(ξ_c=1)")
    a0b.set_ylabel("shift of the pieces [µb]")
    a0.set_xticks(xs)
    a0.set_xticklabels([rf"$\xi_c$ = {xi}" for xi, _, _ in RUNS])
    a0.axhline(0, color=COLORS["REF"], ls="--", lw=1)
    a0.set_ylabel(r"(NLO0+R) − (NLO0+R)$_{\xi_c=1}$ [µb]")
    a0.set_title("Integrated cross section")
    h1, l1 = a0.get_legend_handles_labels()
    h2, l2 = a0b.get_legend_handles_labels()
    a0.legend(h1 + h2, l1 + l2, fontsize=11, loc="lower left")
    keys = list(HISTS)
    for k, (xi, color) in enumerate([("0.1", COLORS["R"]), ("0.001", COLORS["SUM"])]):
        vals = [pulls_summary.get((key, xi), (np.nan, 0))[0] for key in keys]
        a1.bar(np.arange(len(keys)) + (k - 0.5) * 0.38, vals, 0.38, color=color, label=rf"$\xi_c$ = {xi} vs 1")
    a1.axhline(1, color=COLORS["REF"], ls="--", lw=1)
    a1.set_xticks(np.arange(len(keys)))
    a1.set_xticklabels(keys)
    a1.set_ylabel(r"$\chi^2$/ndf of bin-by-bin difference")
    a1.set_title("Distributions NLO0 + R: compatible if ≈ 1")
    a1.legend(fontsize=12)
    fig.savefig(OUT / "07_12_xic_summary.png")
    plt.close(fig)

    for (key, xi), (c2, n) in sorted(pulls_summary.items()):
        lines.append(f"{key:7s} xi_c={xi:>5} vs 1: chi2/ndf = {c2:.3f} (ndf {n})")
    lines.append(f"Figures: {OUT}")
    (VALS / "07_12_xic_comparison.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
