"""Registry of the soft-photon runs (photon-cut scan and xi_c scan) + helpers (2026-12-15).

All runs: full kinematics 0.0316-4 mrad, no beam spread, event-generator build.
- CUT_RUNS: R only, lab photon cut E_gamma > eps (userfile_Ronly_Ecut<eps>.f95). The cut removes all
  FKS counter-events, so the value is R(E_gamma > eps), independent of xi_c.
- XI_RUNS: NLO0 + R without photon cut (userfile.f95), FKS parameter xi_c (normalized, xinormcut).

Runs that are not finished yet (worker log without "Job finished" or no .mcmule file) are skipped,
so the plots grow automatically when new runs finish.

xi_c <-> lab energy: forward photon (theta_lab = 0): E_lab = xi * (E_tot + p_mu)/2 = xi * 100.469 GeV
(E_mu = 100 GeV, E_tot = E_mu + m_p). See Erkenntnisse KW51.
"""
import contextlib
import io
from pathlib import Path

import numpy as np
from matplotlib.colors import LinearSegmentedColormap
from pymule import setup, sigma, mergefks, conv

BASE = Path("/nfs/momos/user/mleibelt")
RUNS = BASE / "McMule_Runs"   # all McMule run folders (moved there 21.12.2026)
E_PER_XI = 100469.1  # MeV: lab energy of a forward photon per unit xi

CUT_RUNS = [  # (eps in MeV, label, run)
    (1e4, "10 GeV", "evtgen_15_12_Ronly_Ecut10GeV"),
    (1e3, "1 GeV", "evtgen_15_12_Ronly_Ecut1GeV"),
    (1e2, "100 MeV", "evtgen_15_12_Ronly_Ecut100MeV"),
    (10.0, "10 MeV", "evtgen_03_12_Ronly_Ecut10MeV"),
    (1.0, "1 MeV", "evtgen_30_11_Ronly_Ecut1MeV"),
    (0.1, "0.1 MeV", "evtgen_03_12_Ronly_Ecut1e-1MeV"),
    (1e-2, "10 keV", "evtgen_03_12_Ronly_Ecut1e-2MeV"),
    (1e-3, "1 keV", "evtgen_03_12_Ronly_Ecut1e-3MeV"),
    (1e-4, "0.1 keV", "evtgen_03_12_Ronly_Ecut1e-4MeV"),
    (1e-5, "10 eV", "evtgen_15_12_Ronly_Ecut1e-5MeV"),
    (1e-6, "1 eV", "evtgen_15_12_Ronly_Ecut1e-6MeV"),
]
# control run: R(E_gamma > 1 MeV) with xi_c = 0.001 (must equal the xi_c = 1 run)
CUT_CONTROL = (1.0, "1 MeV, xi_c = 0.001", "evtgen_15_12_Ronly_Ecut1MeV_xi0001")

XI_RUNS = [  # (xi_c, run)
    (1.0, "evtgen_24_11_NLO0corrected"),
    (0.1, "evtgen_25_11_xi01_NLO0corrected"),
    (1e-2, "evtgen_15_12_xi1e-2_NLO0R"),
    (1e-3, "evtgen_03_12_xi0001_NLO0R"),
    (1e-4, "evtgen_15_12_xi1e-4_NLO0R"),
    (1e-5, "evtgen_15_12_xi1e-5_NLO0R"),
    (1e-6, "evtgen_15_12_xi1e-6_NLO0R"),
    (1e-7, "evtgen_15_12_xi1e-7_NLO0R"),
    (1e-8, "evtgen_15_12_xi1e-8_NLO0R"),
    (1e-9, "evtgen_15_12_xi1e-9_NLO0R"),
    (1e-10, "evtgen_15_12_xi1e-10_NLO0R"),
    (1e-11, "evtgen_15_12_xi1e-11_NLO0R"),
]

# repeated runs with new seeds (18.12., Maria: "was auch immer du denkst"): both seeds are equally valid, so every
# load of the original run returns the statistical (1/error^2-weighted) combination of all seeds (pymule Record.merge),
# for the cross section and every histogram bin. Single values: Erkenntnisse KW51 / ToDo KW51 point 10.
REPEATS = {
    "evtgen_15_12_xi1e-5_NLO0R": ["evtgen_18_12_xi1e-5_NLO0R_reseed"],
    "evtgen_03_12_Ronly_Ecut1e-2MeV": ["evtgen_18_12_Ronly_Ecut1e-2MeV_reseed"],
    "evtgen_15_12_Ronly_Ecut1e-6MeV": ["evtgen_18_12_Ronly_Ecut1e-6MeV_reseed"],
}

# color by boundary energy: one fixed color per decade log10(E/MeV) = -6 (1 eV) ... 5 (100 GeV).
# Repo palette (#19866B, #477E9E, #9772B5, #C2397F, #E6912E) as anchors, neighbours differ in hue AND lightness
# (a continuous colormap made 1 MeV and 10 MeV indistinguishable, Maria 15.12.).
DECADE_COLORS = {
    -6: "#0E5E4A",   # 1 eV     dark green
    -5: "#19866B",   # 10 eV    green
    -4: "#3BA3A6",   # 0.1 keV  teal
    -3: "#477E9E",   # 1 keV    steel blue
    -2: "#6C6FC4",   # 10 keV   indigo
    -1: "#A98BCB",   # 0.1 MeV  light lavender
    0: "#7E3A8C",    # 1 MeV    dark plum
    1: "#C2397F",    # 10 MeV   magenta
    2: "#E57A94",    # 100 MeV  light rose
    3: "#C9542E",    # 1 GeV    brick red
    4: "#E6912E",    # 10 GeV   orange
    5: "#E3BE2D",    # 100 GeV  gold
}
CMAP = LinearSegmentedColormap.from_list("softphoton", [DECADE_COLORS[k] for k in sorted(DECADE_COLORS)])


def color_for(energy_mev):
    k = int(np.clip(np.round(np.log10(energy_mev)), -6, 5))
    return DECADE_COLORS[k]


def finished(run):
    """True if the run has .mcmule output and every worker log says 'Job finished'."""
    folder = RUNS / run
    if not list((folder / "out").glob("*.mcmule")):
        return False
    for w in folder.glob("worker-*.txt"):
        if "Job finished" not in w.read_text(errors="ignore"):
            return False
    return True


def _record_one(run, *pieces):
    with contextlib.redirect_stdout(io.StringIO()):
        setup(folder=str(RUNS / run / "out"))
        return mergefks(*[sigma(p) for p in pieces]) * conv


def record(run, *pieces, combine=True):
    """FKS-merged record in ub; with combine=True the finished repeats of the run (REPEATS) are merged in."""
    runs = [run] + [r for r in REPEATS.get(run, []) if finished(r)] if combine else [run]
    recs = [_record_one(r, *pieces) for r in runs]
    return recs[0] if len(recs) == 1 else type(recs[0]).merge(*recs)


def value(run, *pieces, combine=True):
    """(cross section, error) in ub (repeats merged in unless combine=False)."""
    rec = record(run, *pieces, combine=combine)
    return float(rec["value"][0]), float(rec["value"][1])


def hist(rec, name):
    """Histogram as (x, y, err) without under/overflow rows."""
    h = np.asarray(rec[name], dtype=float)[:, :3]
    return h[np.isfinite(h[:, 0])]


def available_cuts():
    return [c for c in CUT_RUNS if finished(c[2])]


def available_xis():
    return [x for x in XI_RUNS if finished(x[1])]


def fmt_pow10(v):
    k = int(round(np.log10(v)))
    return "1" if k == 0 else rf"$10^{{{k}}}$"
