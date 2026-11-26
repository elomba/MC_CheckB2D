"""Deterministic planar inputs shared by the acceptance cases and examples."""
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "utils"))
from libpot import LJCutMelt


def lattice(nside, density, species=1):
    length = nside / np.sqrt(density)
    points = (np.indices((nside, nside)).reshape(2, -1).T + 0.5) * (length / nside)
    types = np.tile(np.arange(1, species + 1), nside**2 // species)
    np.random.default_rng(603247).shuffle(types)
    return length, np.column_stack((types, points - length / 2, np.zeros(len(points))))


def write_data(path, length, atoms, z_bounds=(-0.5, 0.5)):
    with path.open("w") as f:
        f.write(f"Planar atomic data\n\n{len(atoms)} atoms\n{int(max(atoms[:, 0]))} atom types\n\n")
        for dim in "xy":
            f.write(f"{-length/2:.12f} {length/2:.12f} {dim}lo {dim}hi\n")
        f.write(f"{z_bounds[0]} {z_bounds[1]} zlo zhi\n\nAtoms # atomic\n\n")
        for i, (kind, x, y, z) in enumerate(atoms, 1):
            f.write(f"{i} {int(kind)} {x:.12f} {y:.12f} {z:.12f}\n")


def write_table(path):
    lj = LJCutMelt()
    lj.map_coeff("lj", 1)
    rmin, rmax, count = 0.8, 2.5, 16001
    shift = lj.compute_energy(rmax**2, 1, 1)
    with path.open("w") as f:
        f.write(f"# Shifted LJ in reduced units, generated with utils/libpot.py\n\n1_1\nN {count} RSQ {rmin} {rmax}\n\n")
        for i, rsq in enumerate(np.linspace(rmin**2, rmax**2, count), 1):
            radius = np.sqrt(rsq)
            energy = lj.compute_energy(rsq, 1, 1) - shift
            force = radius * lj.compute_force(rsq, 1, 1)
            f.write(f"{i} {radius:.14g} {energy:.14g} {force:.14g}\n")


def namelist(model, *, length, steps=100, eq=20, nsave=10, ndump=50, seed=345,
             temperature=1.0, species=1, pressure=None, iscale=0, swaps=False,
             avbmc=False, hmc=False, traj="plain", vmax0=None):
    logical = lambda flag: ".true." if flag else ".false."
    vmax_first = 2.0*length if vmax0 is None else vmax0   # NpT area step (iscale 0/1) or edge step (iscale 2)
    sigma = [[1.0, 1.2], [1.2, 1.4]] if species == 2 else [[1.0]]
    epsilon = [[1.0, 1.2], [1.2, 0.8]] if species == 2 else [[1.0]]
    text = f"""&Control_Params
  istep_ini=0, istep_fin={steps}, Neq={eq}, Nmove=8,
  Nsave={nsave}, Ndump={ndump}, Nrestart={max(nsave, steps+eq)}, Npart_types={species},
  data_file='data.atoms', Ecpu_check=.false., imovie=.true., traj_format='{traj}',
  lammps={logical(hmc)}, avbmc={logical(avbmc)},
  ncluster={nsave if avbmc else 0}, rcl=1.5, avbmc_rbind=1.5,
  avbmc_k_trials=8, avbmc_max_trials=5, n_avbmc={nsave}
/
&MC_Params
  hmax={0.6/length}, omax=0.5, vmax={vmax_first}, 0.5, 0.0, displ_update=.false.,
  temp0={temperature}, temp1={temperature}, npt={logical(pressure is not None)},
  Nvolf=1, iscale={iscale}, pres={pressure if pressure is not None else 0.0},
  seed={seed}, swap_moves={logical(swaps)}, Nswap=1, Nswapf=1
/
&Potential_Params
  model='{model}', rangepp=2.5, table_file_mc='pot'
/
&Lammps_Params
  hmc_freq={5 if hmc else -1}, Nmd=20, timestep=0.002,
  thermo_freq=20, use_gpu=.false., table_file_lammps='pot'
/
"""
    if iscale == 2:
        text = text.replace(f"vmax={vmax_first}, 0.5, 0.0", "vmax=0.5, 0.5, 0.0")
    name = "HS" if model == "HS" else "LJ"
    text += f"--- {name} SIGMA MATRIX ---\n"
    text += "".join("".join(f"{x:6.3f}" for x in row) + "\n" for row in sigma)
    if model != "HS":
        text += "--- LJ EPSILON MATRIX ---\n"
        text += "".join("".join(f"{x:6.3f}" for x in row) + "\n" for row in epsilon)
    return text


def setup_case(directory, model, nside, density, *, z_bounds=(-0.5, 0.5), z=None, **params):
    directory.mkdir(parents=True, exist_ok=True)
    length, atoms = lattice(nside, density, params.get("species", 1))
    if z is not None:
        atoms[0, 3] = z
    write_data(directory / "data.atoms", length, atoms, z_bounds)
    (directory / "datos.nml").write_text(namelist(model, length=length, **params))
    if model == "TABLE":
        write_table(directory / "pot11.dat")


if __name__ == "__main__":
    for model in ("HS", "LJ", "TABLE"):
        setup_case(ROOT / "examples" / (model + "2D"), model, 8, 0.35, hmc=model == "TABLE")
