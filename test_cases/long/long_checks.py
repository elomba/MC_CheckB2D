"""Longer, multi-seed re-checks of the marginal acceptance cases.

Cases: HS NVT eta=0.3/0.5 (Z vs Henderson and independent MC), HS NPT eta=0.3 with a sane area step,
LJ NVT rho=0.3 (U/N, P vs LAMMPS MD). Each NVT case: 3 seeds, 4x longer than acceptance.py.
Usage: python3 -B test_cases/long/long_checks.py   (from the repo root; needs the GPU and bin/MCCB-gpu-v3)
"""
import json, math, os, re, sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import acceptance as A
from fixtures import setup_case
from hard_disks.reference import henderson
from lj_lammps.reference import TEMPERATURE

BASE = Path(__file__).resolve().parents[1]
HS = json.loads((BASE / "hard_disks/reference.json").read_text())
LJ = json.loads((BASE / "lj_lammps/reference.json").read_text())
SEEDS = (11, 22, 33)
OUT = {}

def combine(vals):
    v = np.array(vals); return [float(v.mean()), float(v.std(ddof=1) / math.sqrt(len(v)))]

def hs_nvt(eta, seed):
    rho = 4 * eta / math.pi
    case = A.work("long", f"hs_nvt_{eta}_s{seed}")
    setup_case(case, "HS", 24, rho, steps=72000, eq=8000, nsave=100, ndump=100000, seed=seed)
    A.mc(case)
    m, e = A.mc_stats(case, 8000, hs=True)["P"]
    return m / rho

def hs_npt(eta, seed, area_step_factor=2.3):
    rho = 4 * eta / math.pi
    case = A.work("long", f"hs_npt_{eta}_s{seed}")
    setup_case(case, "HS", 24, rho * 1.02, steps=60000, eq=10000, nsave=100, ndump=100000, seed=seed,
               pressure=rho * henderson(eta), iscale=1)
    nml = (case / "datos.nml").read_text()
    area_per_atom = 1.0 / (rho * 1.02)
    nml = re.sub(r"vmax=[0-9.e+-]+,", f"vmax={area_step_factor * area_per_atom:.6f},", nml, count=1)
    (case / "datos.nml").write_text(nml)
    A.mc(case)
    return A.mc_stats(case, 10000, hs=True)["rho"][0]

def lj_nvt(seed):
    case = A.work("long", f"lj_nvt_0.3_s{seed}")
    setup_case(case, "LJ", 48, 0.3, temperature=TEMPERATURE, steps=80000, eq=10000, nsave=50, ndump=100000, seed=seed)
    A.mc(case)
    s = A.mc_stats(case, 10000)
    return s["U/N"][0], s["P"][0]

with ThreadPoolExecutor(max_workers=9) as ex:
    f_hs = {(eta, s): ex.submit(hs_nvt, eta, s) for eta in (0.3, 0.5) for s in SEEDS}
    f_np = {s: ex.submit(hs_npt, 0.3, s) for s in SEEDS}
    f_lj = {s: ex.submit(lj_nvt, s) for s in SEEDS}
    for eta in (0.3, 0.5):
        Z = combine([f_hs[(eta, s)].result() for s in SEEDS])
        ref_h = henderson(eta); ref_i = HS[str(eta)]["independent MC"]["Z"]
        OUT[f"HS eta={eta} Z"] = {"measured": Z, "Henderson": ref_h, "indep MC": ref_i,
                                    "rel.diff vs Henderson": (Z[0] - ref_h) / ref_h,
                                    "sigma vs Henderson": (Z[0] - ref_h) / Z[1]}
    rho_npt = combine([f_np[s].result() for s in SEEDS]); rho0 = 4 * 0.3 / math.pi
    OUT["HS NPT eta=0.3 rho"] = {"measured": rho_npt, "EoS": rho0, "rel.diff": (rho_npt[0] - rho0) / rho0}
    lj = [f_lj[s].result() for s in SEEDS]
    for i, q in enumerate(("U/N", "P")):
        m = combine([x[i] for x in lj]); r = LJ["0.3"][q]
        OUT[f"LJ rho=0.3 {q}"] = {"measured": m, "LAMMPS": r, "rel.diff": (m[0] - r[0]) / abs(r[0]),
                                    "sigma": (m[0] - r[0]) / math.hypot(m[1], r[1])}
Path(__file__).with_name("long_results.json").write_text(json.dumps(OUT, indent=2))
print(json.dumps(OUT, indent=2))
