#!/usr/bin/env python3
"""McMule integration result (one run folder) -> ROOT file, so the big .mcmule/vegas files can be deleted later.

Usage (system python3, where pymule lives; ROOT is taken from the LCG view automatically):
    python3 Code/mcmule_to_root.py /nfs/momos/user/mleibelt/McMule_Runs/<run> [--userfile userfiles/<file>.f95] [-o out.root]
Default output: <run>/<run-name>_integration.root

Contents
- directory per piece (e.g. mp2mpNLO0/, mp2mpR/) and "sum/" (all pieces, FKS-merged): one TH1D per McMule histogram,
  content = d sigma / d x in microbarn per unit of x (as pymule gives it), errors = McMule errors, underflow and
  overflow bins filled from McMule's under/overflow rows, which are ABSOLUTE microbarn (not per unit of x):
  sigma = h.Integral("width") + underflow + overflow (checked: R, xi_c = 1e-5, logEph: 6.730 - 2.710 = 4.020 ub).
- tree "RunInfo" (one entry per piece and one for "sum"): piece, sigma [ub], error [ub], chi2/iteration, seeds,
  xi_c, runtime [s], McMule SHA/version, number of points.
- TNamed text objects: menu, toml config, userfile source (if --userfile), conversion factor.

Two stages because pymule (system python) and PyROOT (LCG view) live in different pythons:
stage 1 reads with pymule into an .npz next to the output, stage 2 (this script with --write, run inside the LCG
environment) writes the ROOT file and removes the .npz.
"""
import argparse
import io
import contextlib
import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np

LCG = "/cvmfs/sft.cern.ch/lcg/views/LCG_109/x86_64-el9-gcc13-opt/setup.sh"
CONV = 389379365.556916      # pymule conv: MeV^-2 -> microbarn


def read_run(folder):
    """Stage 1 (pymule): histograms and values per piece and merged."""
    from pymule import setup, sigma, mergefks
    folder = Path(folder)
    menu = (folder / "menu-mp2mp.menu").read_text() if (folder / "menu-mp2mp.menu").exists() else ""
    pieces = []
    for line in menu.splitlines():
        p = line.split()
        if len(p) >= 4 and p[0] == "run" and p[3] not in pieces:
            pieces.append(p[3])
    if not pieces:
        raise SystemExit(f"no 'run' lines in {folder}/menu-mp2mp.menu")
    data, info = {}, []
    with contextlib.redirect_stdout(io.StringIO()):
        setup(folder=str(folder / "out"))
        raw = {p: sigma(p) for p in pieces}
    for label, recs in [(p, [raw[p]]) for p in pieces] + [("sum", list(raw.values()))]:
        with contextlib.redirect_stdout(io.StringIO()):
            m = mergefks(*recs)
        rec = m * CONV
        for h in rec.histograms:
            data[f"{label}/{h}"] = np.asarray(rec[h], dtype=float)
        seeds = sorted({s for r in recs for s in r.seeds})
        xis = sorted({x for r in recs for xx in r.xic for x in (xx if isinstance(xx, tuple) else (xx,))})
        chi2 = getattr(m, "chi2a", None)
        try:
            chi2v = float(str(chi2).split()[-1].rstrip(">"))
        except Exception:
            chi2v = -1.0
        info.append(dict(piece=label, sigma=float(rec["value"][0]), error=float(rec["value"][1]), chi2=chi2v,
                         seeds=" ".join(map(str, seeds)), xic=" ".join(f"{x:g}" for x in xis),
                         runtime=float(getattr(m, "time", -1.0) or -1.0), sha=str(getattr(m, "sha", "")),
                         version=str(getattr(m, "version", "")),
                         ncall=int(sum(getattr(m, "pcounter", [0])[:1])) if hasattr(m, "pcounter") else -1))
    return data, info, menu


def write_root(npz, out):
    """Stage 2 (PyROOT)."""
    import ROOT
    z = np.load(npz, allow_pickle=False)
    meta = json.loads(str(z["__meta__"]))
    f = ROOT.TFile(out, "RECREATE")
    for key in z.files:
        if key == "__meta__":
            continue
        a = z[key]
        piece, name = key.split("/", 1)
        d = f.GetDirectory(piece) or f.mkdir(piece)
        d.cd()
        fin = a[np.isfinite(a[:, 0])]
        if len(fin) < 2:
            continue
        w = fin[1, 0] - fin[0, 0]
        edges = np.concatenate([fin[:, 0] - w / 2, [fin[-1, 0] + w / 2]])
        h = ROOT.TH1D(name, f"{piece}: {name};{name};d#sigma/d{name} [#mub per unit]", len(fin), edges)
        for i, row in enumerate(fin, start=1):
            h.SetBinContent(i, row[1])
            h.SetBinError(i, row[2])
        for row in a[~np.isfinite(a[:, 0])]:           # under/overflow rows (x = -inf / +inf)
            b = 0 if row[0] < 0 else len(fin) + 1
            h.SetBinContent(b, row[1])
            h.SetBinError(b, row[2])
        h.SetEntries(len(fin))
        h.Write()
    f.cd()
    t = ROOT.TTree("RunInfo", "McMule integration: one entry per piece and one for the FKS-merged sum")
    s_piece, s_seeds, s_xic, s_sha, s_ver, s_folder = (ROOT.std.string() for _ in range(6))
    v = {k: np.zeros(1, dtype=np.float64) for k in ("sigmaMicrobarn", "errorMicrobarn", "chi2PerIteration", "runtimeSeconds")}
    ncall = np.zeros(1, dtype=np.int64)
    for name, obj in [("piece", s_piece), ("seeds", s_seeds), ("xiCut", s_xic), ("mcmuleSha", s_sha),
                      ("vegasVersion", s_ver), ("runFolder", s_folder)]:
        t.Branch(name, obj)
    for k, arr in v.items():
        t.Branch(k, arr, f"{k}/D")
    t.Branch("nCallsFirstCounter", ncall, "nCallsFirstCounter/L")
    for row in meta["info"]:
        s_piece.replace(0, s_piece.size(), row["piece"])
        s_seeds.replace(0, s_seeds.size(), row["seeds"])
        s_xic.replace(0, s_xic.size(), row["xic"])
        s_sha.replace(0, s_sha.size(), row["sha"])
        s_ver.replace(0, s_ver.size(), row["version"])
        s_folder.replace(0, s_folder.size(), meta["folder"])
        v["sigmaMicrobarn"][0], v["errorMicrobarn"][0] = row["sigma"], row["error"]
        v["chi2PerIteration"][0], v["runtimeSeconds"][0] = row["chi2"], row["runtime"]
        ncall[0] = row["ncall"]
        t.Fill()
    t.Write()
    for name, text in [("menu", meta["menu"]), ("toml", meta["toml"]), ("userfile", meta["userfile"]),
                       ("userfileName", meta["userfile_name"]),
                       ("units", "histograms: bins = microbarn per unit of x, under/overflow bins = absolute microbarn "
                                  "(sigma = Integral('width') + underflow + overflow); conv MeV^-2 -> ub = %r" % CONV)]:
        ROOT.TNamed(name, text).Write()
    f.Close()


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("folder")
    ap.add_argument("-o", "--output")
    ap.add_argument("--userfile", help="userfile .f95 used for this run (stored as text)")
    ap.add_argument("--write", help=argparse.SUPPRESS)       # stage 2: path of the .npz
    a = ap.parse_args()
    folder = Path(a.folder).resolve()
    out = Path(a.output) if a.output else folder / f"{folder.name}_integration.root"
    if a.write:
        write_root(a.write, str(out))
        os.remove(a.write)
        print(f"Saved {out}")
        return
    if out.exists():
        raise SystemExit(f"refusing to overwrite {out}")
    data, info, menu = read_run(folder)
    uf = Path(a.userfile) if a.userfile else None
    meta = dict(info=info, menu=menu, folder=str(folder),
                toml=(folder / "mp2mp.toml").read_text() if (folder / "mp2mp.toml").exists() else "",
                userfile=uf.read_text() if uf else "", userfile_name=str(uf) if uf else "unknown")
    npz = str(out) + ".stage1.npz"
    np.savez_compressed(npz, __meta__=json.dumps(meta), **data)
    for row in info:
        print(f"{row['piece']:12s} sigma = {row['sigma']:.6f} +- {row['error']:.6f} ub  (seeds {row['seeds']}, xi_c {row['xic']})")
    cmd = (f"module load gcc/13.2.0 >/dev/null 2>&1; set +u; source {LCG}; "
           f"python3 {Path(__file__).resolve()} {folder} -o {out} --write {npz}")
    subprocess.run(["bash", "-lc", cmd], check=True)


if __name__ == "__main__":
    main()
