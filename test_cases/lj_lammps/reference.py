"""Generate and evaluate independent LAMMPS 2D LJ references."""
import json
import os
import re
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from fixtures import ROOT, setup_case

CASE = Path(__file__).resolve().parent
TEMPERATURE = 1.5
DENSITIES = (0.3, 0.6)
LMP = os.environ.get("LMP", str(Path.home() / "bin/lmp"))
LJ = """units lj
dimension 2
boundary p p p
atom_style atomic
read_data {data}
mass 1 1
pair_style lj/cut 2.5
pair_coeff 1 1 1.0 1.0
pair_modify shift yes
"""


def lammps(case, script, name):
    (case / f"{name}.in").write_text(script)
    with (case / f"{name}.log").open("w") as log:
        subprocess.run([LMP, "-in", f"{name}.in", "-log", "none", "-echo", "screen"],
                       cwd=case, stdout=log, stderr=subprocess.STDOUT, check=True)


def static(case, data):
    name = "static"
    lammps(case, LJ.format(data=data) + """fix plane all enforce2d
thermo_modify norm no
run 0
variable result equal pe
print "STATIC_PE ${result}"
""", name)
    return float(re.search(r"^STATIC_PE (\S+)", (case / f"{name}.log").read_text(), re.M)[1])


def block_stats(samples, blocks=20):
    means = np.array([np.mean(block, axis=0) for block in np.array_split(samples, blocks)])
    return np.stack((np.mean(samples, axis=0), np.std(means, axis=0, ddof=1)/np.sqrt(blocks)), axis=-1)


def md(label, density, pressure=None):
    case = CASE / "work" / label
    setup_case(case, "LJ", 48, density, temperature=TEMPERATURE, steps=20000, eq=5000,
               nsave=50, ndump=20000, pressure=pressure)
    if pressure is None:
        integrator = f"fix ensemble all nvt temp {TEMPERATURE} {TEMPERATURE} 1.0"
    else:
        integrator = f"fix ensemble all npt temp {TEMPERATURE} {TEMPERATURE} 1.0 x {pressure} {pressure} 5.0 y {pressure} {pressure} 5.0 couple xy"
    lammps(case, LJ.format(data="data.atoms") + f"""velocity all create {TEMPERATURE} 119573 mom yes dist gaussian
{integrator}
fix plane all enforce2d
timestep 0.003
thermo 5000
thermo_modify norm no
run 30000
variable en equal pe/atoms
variable p equal press
variable rho equal atoms/(lx*ly)
fix sample all ave/time 10 10 100 v_en v_p v_rho file series.dat
run 120000
write_data md_final.data nocoeff
""", "md")
    result = dict(zip(("U/N", "P", "rho"), block_stats(np.loadtxt(case / "series.dat")[:, 1:]).tolist()))
    result["static PE on MD final"] = static(case, "md_final.data")
    return result


if __name__ == "__main__":
    with ThreadPoolExecutor(max_workers=2) as pool:
        refs = dict(zip(map(str, DENSITIES), pool.map(lambda d: md(f"nvt_{d}", d), DENSITIES)))
    refs["npt"] = md("npt", 0.6, refs["0.6"]["P"][0])
    (CASE / "reference.json").write_text(json.dumps(refs, indent=2) + "\n")
    print(json.dumps(refs, indent=2))
