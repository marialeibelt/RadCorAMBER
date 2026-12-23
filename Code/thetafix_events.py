#!/usr/bin/env python3
"""Weighted events with full lab kinematics from the fixed-theta_mu' integration grids (Maria/Jan 23.12.2026, ToDo KW52 point 19).

Same generation as plot_thetafix_ecal_view.py (McMule generator, features VCu = cell resampling, NO unweighting, one piece,
small samples, seeds not from the production registry), but the lab 4-vectors of the outgoing muon, photon and proton are
kept, so that any quantity can be computed afterwards (comet, Q^2 from the proton, azimuth checks).
In the theta-fix runs (R with a photon cut) all weights are positive.

Cache: <run>/thetafix_events/events_seed<seed>.npz with float64 arrays mu, ph, pr (N x 4: px py pz E in GeV, lab frame,
proton initially at rest) and w (weights). LHE files are written to TMPDIR and deleted.
Usage as a module: load(run, nenter, nseeds) -> dict of concatenated arrays.
"""
import subprocess
import sys
import tempfile
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import softphoton_runs as S  # noqa: E402

GEN = "/nfs/freenas/tuph/e18/project/prm/mleibelt/AMBER_Repo/mcmule-event-generator/build/src/mcmule"
ITMX, SEED0 = 2, 778001
M_P = 0.93827208816          # proton mass [GeV]
E_BEAM = 100.0               # fixed muon beam energy of the theta-fix runs [GeV]
D_ECAL = 36.452              # target -> ECAL2 [m]


def generate(run, nenter, seed):
    """Generate one seed of weighted events from the grid of <run>; returns (and caches) the lab 4-vectors."""
    folder = S.RUNS / run
    cache = folder / "thetafix_events" / f"events_seed{seed}_n{nenter}.npz"
    if cache.exists():
        return dict(np.load(cache))
    grid = sorted((folder / "out").glob("*.mcmule"))[0]
    with tempfile.TemporaryDirectory() as tmp:
        lhe = Path(tmp) / "ev.lhe"
        card = "\n".join(map(str, [nenter, ITMX, seed, 1, lhe, "VCu", "1.", grid])) + "\n"
        subprocess.run([GEN, "--gen", str(folder / "user.so")], input=card, text=True, check=True,
                       stdout=subprocess.DEVNULL, cwd=tmp)
        mu, ph, pr, w, pin = [], [], [], [], None
        with open(lhe) as fh:
            for line in fh:
                f = line.split()
                if line.lstrip().startswith("<event"):
                    w.append(float(next(fh).split()[2]))
                elif len(f) == 13 and f[1] == "-1" and f[0] == "2212" and pin is None:
                    pin = [float(v) for v in f[6:10]]                     # incoming proton (CMS)
                elif len(f) == 13 and f[1] in ("1", "+1"):               # outgoing particles
                    p = [float(v) for v in f[6:10]]
                    {"13": mu, "22": ph, "2212": pr}[f[0]].append(p)
    mu, ph, pr, w = (np.array(a, dtype=float) for a in (mu, ph, pr, w))
    assert len(mu) == len(ph) == len(pr) == len(w), "one muon, photon and proton per event expected"
    assert (w > 0).all(), "negative weights: theta-fix runs (R with a photon cut) expected"
    b = pin[2] / pin[3]                       # proton velocity in the CMS; boosting by it brings the proton at rest
    g = 1.0 / np.sqrt(1.0 - b * b)

    def lab(p):
        q = p.copy()
        q[:, 2] = g * (p[:, 2] - b * p[:, 3])
        q[:, 3] = g * (p[:, 3] - b * p[:, 2])
        return q
    res = dict(mu=lab(mu), ph=lab(ph), pr=lab(pr), w=w)
    cache.parent.mkdir(exist_ok=True)
    np.savez_compressed(cache, **res)
    return res


def load(run, nenter=10000, nseeds=8, workers=4):
    """All seeds of one run concatenated (same calls per seed, so the weights can be pooled).
    workers=4: 16 parallel generator processes thrashed the node on 21.12."""
    seeds = [SEED0 + i for i in range(nseeds)]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        parts = list(pool.map(generate, [run] * nseeds, [nenter] * nseeds, seeds))
    return {k: np.concatenate([p[k] for p in parts]) for k in parts[0]}


def derived(d):
    """Common derived quantities (angles in mrad, energies in GeV, Q^2 in GeV^2)."""
    mu, ph, pr = d["mu"], d["ph"], d["pr"]
    phimu = np.arctan2(mu[:, 1], mu[:, 0])
    c, s = np.cos(phimu), np.sin(phimu)
    out = dict(w=d["w"], Emu=mu[:, 3], Eph=ph[:, 3],
               thmu=1e3 * np.arctan2(np.hypot(mu[:, 0], mu[:, 1]), mu[:, 2]), phimu=phimu,
               thph=1e3 * np.arctan2(np.hypot(ph[:, 0], ph[:, 1]), ph[:, 2]),
               # photon angles in the frame rotated so that the outgoing muon lies at +x
               thx=1e3 * np.arctan2(c * ph[:, 0] + s * ph[:, 1], ph[:, 2]),
               thy=1e3 * np.arctan2(-s * ph[:, 0] + c * ph[:, 1], ph[:, 2]),
               # unrotated (lab) photon angles
               thx_lab=1e3 * np.arctan2(ph[:, 0], ph[:, 2]), thy_lab=1e3 * np.arctan2(ph[:, 1], ph[:, 2]),
               Tp=pr[:, 3] - M_P)
    out["Q2p"] = 2 * M_P * out["Tp"]                                     # -(P - P')^2, proton side
    kin = np.array([0.0, 0.0, np.sqrt(E_BEAM**2 - 0.1056583755**2), E_BEAM])
    dq = kin - mu
    out["Q2mu"] = -(dq[:, 3]**2 - (dq[:, :3]**2).sum(axis=1))           # -(k - k')^2, lepton side
    out["Q2el"] = q2_elastic(out["thmu"] * 1e-3)                        # Q^2 from the muon angle, elastic kinematics
    return out


def q2_elastic(theta, e=E_BEAM, m=0.1056583755, mp=M_P):
    """Elastic mu p: Q^2 = 2 M (E - E') with E'(theta) from 2->2 kinematics (proton at rest)."""
    p = np.sqrt(e * e - m * m)
    c = np.cos(theta)
    a = (e + mp)**2 - (p * c)**2
    bb = (e * mp + m * m) * (e + mp)
    disc = np.sqrt(np.maximum((e * mp + m * m)**2 - m * m * a, 0.0)) * p * c
    eprime = (bb + disc) / a                                            # physical (larger) root
    return 2 * mp * (e - eprime)
