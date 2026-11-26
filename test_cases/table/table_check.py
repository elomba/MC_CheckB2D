"""TABLE (LAMMPS pair-table) potentials in 2D: code vs LAMMPS vs analytic LJ model.

Part 1 monodisperse (N=2304): same configuration -> static energy with model LJ / model TABLE in the code,
  LAMMPS analytic lj/cut and LAMMPS pair_style table; then NVT MC TABLE averages vs LAMMPS-MD reference.
Part 2 binary (sigma=[[1,1.2],[1.2,1.4]], eps=[[1,1.2],[1.2,0.8]], tables pot11/pot12/pot22):
  same static comparison and TABLE vs LJ model MC averages (same seed).
Usage (repo root, GPU needed): /usr/bin/python3 -B test_cases/table/table_check.py ; env MCCB_BIN, LMP."""
import json, math, re, shutil, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import acceptance as A
from fixtures import setup_case, lattice, write_data
from lj_lammps.reference import lammps, TEMPERATURE, static as lj_static

BASE = Path(__file__).resolve().parents[1]
OUT = {}
SIG = np.array([[1.0, 1.2], [1.2, 1.4]]); EPS = np.array([[1.0, 1.2], [1.2, 0.8]])

def write_pair_table(path, name, sigma, eps, count=16001):
    rc = 2.5 * sigma; rmin = 0.8 * sigma
    def u(r): return 4 * eps * ((sigma / r) ** 12 - (sigma / r) ** 6)
    shift = u(rc)
    with path.open("w") as f:
        f.write(f"# Shifted LJ pair table {name}\n\n{name}\nN {count} RSQ {rmin} {rc}\n\n")
        for i, rsq in enumerate(np.linspace(rmin**2, rc**2, count), 1):
            r = math.sqrt(rsq)
            force = 24 * eps * (2 * (sigma / r) ** 12 - (sigma / r) ** 6) / r
            f.write(f"{i} {r:.14g} {u(r) - shift:.14g} {force:.14g}\n")

def code_energy(case, model, data, species, **kw):
    case.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(data, case / "data.atoms")
    setup_case(case, model, 2, 0.3, species=species, steps=0, eq=0, **kw)      # overwrites datos.nml (+pot11 for TABLE)
    shutil.copyfile(data, case / "data.atoms")
    if species == 2 and model == "TABLE":
        for (i, j) in ((0, 0), (0, 1), (1, 1)):
            write_pair_table(case / f"pot{i+1}{j+1}.dat", f"{i+1}_{j+1}", SIG[i, j], EPS[i, j])
    log = A.mc(case)
    return float(re.search(r"Initial GPU energy =\s+(\S+)", log)[1])

def lmp_static(case, data, species, table):
    case.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(data, case / "lmp.data")
    pairs = [(i, j) for i in range(species) for j in range(i, species)]
    head = f"units lj\ndimension 2\nboundary p p p\natom_style atomic\nread_data lmp.data\n" + \
           "".join(f"mass {t+1} 1\n" for t in range(species))
    if table:
        for (i, j) in pairs:
            write_pair_table(case / f"lmp{i+1}{j+1}.tab", f"{i+1}_{j+1}", SIG[i, j] if species == 2 else 1.0, EPS[i, j] if species == 2 else 1.0)
        head += "pair_style table linear 16001\n" + "".join(f"pair_coeff {i+1} {j+1} lmp{i+1}{j+1}.tab {i+1}_{j+1}\n" for i, j in pairs)
    else:
        head += "pair_style lj/cut 2.5\n" + "".join(
            f"pair_coeff {i+1} {j+1} {EPS[i,j] if species==2 else 1.0} {SIG[i,j] if species==2 else 1.0} {2.5*(SIG[i,j] if species==2 else 1.0)}\n"
            for i, j in pairs) + "pair_modify shift yes\n"
    name = "tab" if table else "ana"
    lammps(case, head + 'fix plane all enforce2d\nthermo_modify norm no\nrun 0\nvariable r equal pe\nprint "STATIC_PE ${r}"\n', name)
    return float(re.search(r"^STATIC_PE (\S+)", (case / f"{name}.log").read_text(), re.M)[1])

def cmp(a, b):
    return {"a": a, "b": b, "rel.diff": (a - b) / abs(b)}

# ---------- Part 1: monodisperse ----------
src = BASE / "lj_lammps/work/mc_0.3/data.restart"
assert src.exists(), "run test_cases/acceptance.py lj_lammps first (needs mc_0.3/data.restart)"
w = A.work("table", "mono_static")
e_lj = code_energy(w / "lj", "LJ", src, 1, temperature=TEMPERATURE)
e_tab = code_energy(w / "tab", "TABLE", src, 1, temperature=TEMPERATURE)
l_ana = lmp_static(w / "lmp_ana", src, 1, False); l_tab = lmp_static(w / "lmp_tab", src, 1, True)
OUT["mono static E: code TABLE vs LAMMPS table"] = cmp(e_tab, l_tab)
OUT["mono static E: code TABLE vs code LJ"] = cmp(e_tab, e_lj)
OUT["mono static E: LAMMPS table vs LAMMPS analytic (interpolation)"] = cmp(l_tab, l_ana)
OUT["mono static E: code LJ vs LAMMPS analytic"] = cmp(e_lj, l_ana)

ref = json.loads((BASE / "lj_lammps/reference.json").read_text())
for rho in (0.3, 0.6):
    case = A.work("table", f"mono_mc_{rho}")
    setup_case(case, "TABLE", 48, rho, temperature=TEMPERATURE, steps=20000, eq=5000, nsave=50, ndump=25000)
    A.mc(case); s = A.mc_stats(case, 5000)
    for q in ("U/N", "P"):
        OUT[f"mono TABLE MC rho={rho} {q} vs LAMMPS MD"] = A.comparison(s[q], ref[str(rho)][q], relative=0.01)

# ---------- Part 2: binary ----------
case = A.work("table", "bin_prep")
setup_case(case, "LJ", 20, 0.4, temperature=1.2, species=2, steps=4000, eq=1000, nsave=50, ndump=10**6)
A.mc(case)
cfg = case / "data.restart"
w = A.work("table", "bin_static")
e_lj = code_energy(w / "lj", "LJ", cfg, 2, temperature=1.2)
e_tab = code_energy(w / "tab", "TABLE", cfg, 2, temperature=1.2)
l_ana = lmp_static(w / "lmp_ana", cfg, 2, False); l_tab = lmp_static(w / "lmp_tab", cfg, 2, True)
OUT["binary static E: code TABLE vs LAMMPS table"] = cmp(e_tab, l_tab)
OUT["binary static E: code TABLE vs code LJ"] = cmp(e_tab, e_lj)
OUT["binary static E: LAMMPS table vs LAMMPS analytic (interpolation)"] = cmp(l_tab, l_ana)
OUT["binary static E: code LJ vs LAMMPS analytic"] = cmp(e_lj, l_ana)

stats = {}
for model in ("LJ", "TABLE"):
    c = A.work("table", f"bin_mc_{model}")
    setup_case(c, model, 20, 0.4, temperature=1.2, species=2, steps=20000, eq=5000, nsave=50, ndump=10**6, seed=777)
    if model == "TABLE":
        for (i, j) in ((0, 0), (0, 1), (1, 1)):
            write_pair_table(c / f"pot{i+1}{j+1}.dat", f"{i+1}_{j+1}", SIG[i, j], EPS[i, j])
    A.mc(c); stats[model] = A.mc_stats(c, 5000)
for q in ("U/N", "P"):
    OUT[f"binary MC {q}: TABLE vs LJ model"] = A.comparison(stats["TABLE"][q], stats["LJ"][q], relative=0.01)

Path(__file__).with_name("table_results.json").write_text(json.dumps(OUT, indent=2, default=float))
for k, v in OUT.items():
    print(k, {a: (round(b, 8) if isinstance(b, float) else b) for a, b in v.items() if a in ("a", "b", "rel.diff", "measured", "reference", "passed", "relative error")})
