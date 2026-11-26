"""Compare hard-disk pressure estimator variants (MCCB_HS_FIT/NBINS/SHELL) against Kolafa-Rottner.
Same sampled physics for all variants (same seeds). Usage: python3 -B test_cases/long/hs_estimator_variants.py
Env: MCCB_BIN selects the binary."""
import json, math, sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import acceptance as A
from fixtures import setup_case
from hard_disks.kolafa_rottner import Z_of_eta

SEEDS = (11, 22)
VARIANTS = {"log1_10x0.0025 (old)": ("log1", 10, 0.0025), "poly1_10x0.0025": ("poly1", 10, 0.0025),
            "poly2_10x0.0025": ("poly2", 10, 0.0025), "poly2_20x0.00125": ("poly2", 20, 0.00125),
            "poly2_20x0.0025": ("poly2", 20, 0.0025)}
STEPS, EQ = 50000, 6000

def run_case(label, eta, seed, nside, fit, nb, sh, steps):
    rho = 4 * eta / math.pi
    case = A.work("long", f"var_{label}_{eta}_n{nside}_s{seed}")
    setup_case(case, "HS", nside, rho, steps=steps, eq=EQ, nsave=100, ndump=10**7, seed=seed)
    cmd = ["env", f"MCCB_HS_FIT={fit}", f"MCCB_HS_NBINS={nb}", f"MCCB_HS_SHELL={sh}", str(A.BIN), "datos.nml", "0"]
    prev = case / "mc.log"
    if not (prev.exists() and A.GPU_FINISHED in prev.read_text(errors="ignore")):   # reuse finished runs
        code, log = A.run(case, cmd, "mc.log")
        assert code == 0 and A.GPU_FINISHED in log, case
    m, e = A.mc_stats(case, EQ, hs=True)["P"]
    return m / rho

jobs = {}
with ThreadPoolExecutor(max_workers=15) as ex:
    for eta in (0.3, 0.5):
        for lab, (fit, nb, sh) in VARIANTS.items():
            for s in SEEDS:
                jobs[(lab, eta, 24, s)] = ex.submit(run_case, lab.split()[0], eta, s, 24, fit, nb, sh, STEPS)
    # finite-size test of the OLD estimator: N=2304 (4x), eta=0.3
    for s in SEEDS[:2]:
        jobs[("log1_10x0.0025 (old)", 0.3, 48, s)] = ex.submit(run_case, "log1", 0.3, s, 48, "log1", 10, 0.0025, STEPS // 2)
out = {}
for (lab, eta, nside, s), f in jobs.items():
    out.setdefault(f"{lab} eta={eta} N={nside*nside}", []).append(f.result())
res = {}
for k, v in out.items():
    eta = float(k.split("eta=")[1].split()[0]); kr = Z_of_eta(eta); v = np.array(v)
    se = v.std(ddof=1) / math.sqrt(len(v))
    res[k] = {"Z": [float(v.mean()), float(se)], "KR": kr, "rel.diff %": 100 * (v.mean() / kr - 1), "sigma": (v.mean() - kr) / se}
    print(f"{k:42s} Z={v.mean():.4f}±{se:.4f}  KR={kr:.4f}  diff={100*(v.mean()/kr-1):+.3f}%  ({(v.mean()-kr)/se:+.1f}σ)")
Path(__file__).with_name("hs_estimator_variants.json").write_text(json.dumps(res, indent=2))
