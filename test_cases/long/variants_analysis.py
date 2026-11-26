"""Robust re-analysis of long/work/var_* (tolerates glitched E/N column rows)."""
import sys, math, collections, json
sys.path.insert(0, str(__import__('pathlib').Path(__file__).resolve().parents[1]))
from pathlib import Path
import numpy as np
from acceptance import block_stats
from hard_disks.kolafa_rottner import Z_of_eta
EQ = 6000
res = collections.defaultdict(list)
for d in sorted(Path(__file__).parent.glob('work/var_*')):
    lab, eta, nside, seed = d.name[4:].rsplit('_', 3)
    eta = float(eta); rho = 4*eta/math.pi
    rows = {}
    for l in (d/'run-data.dat').read_text().splitlines():
        f = l.split()
        if len(f) in (7, 8) and f[0].isdigit() and int(f[0]) > EQ:
            try: rows[int(f[0])] = [float(x) for x in f]
            except ValueError: pass
    P = {}
    for l in (d/'mc.log').read_text(errors='ignore').splitlines():
        f = l.split()
        if len(f) > 5 and f[0].isdigit() and int(f[0]) in rows:
            try: P[int(f[0])] = float(f[1])
            except ValueError: pass
    steps = sorted(set(rows) & set(P))
    pts = [[0.0, P[s], rows[s][2]] for s in steps]
    m, e = block_stats(pts).tolist()[1]
    res[(lab, eta, nside)].append((m/rho, e/rho))
out = {}
print(f"{'estimator':16s} {'eta':4s} {'N':5s} n  {'Z':>8s} {'se':>7s}  {'KR':>7s}  diff%   sigma  per-seed")
for (lab, eta, nside), v in sorted(res.items(), key=lambda t: (t[0][1], t[0][2], t[0][0])):
    z = np.array([x[0] for x in v]); kr = Z_of_eta(eta)
    se = z.std(ddof=1)/math.sqrt(len(z)) if len(z) > 1 else v[0][1]
    N = int(nside[1:])**2
    print(f"{lab:16s} {eta:<4} {N:<5d} {len(z)}  {z.mean():8.4f} {se:7.4f}  {kr:7.4f} {100*(z.mean()/kr-1):+6.2f}  {(z.mean()-kr)/se:+5.1f}  {np.round(z,4)}")
    out[f"{lab} eta={eta} N={N}"] = {"Z": [float(z.mean()), float(se)], "KR": kr, "rel.diff %": float(100*(z.mean()/kr-1)), "per-seed": z.tolist()}
Path(__file__).with_name('hs_estimator_variants.json').write_text(json.dumps(out, indent=2))
