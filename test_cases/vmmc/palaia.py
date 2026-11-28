"""Generate the Palaia–Šarić binary SSP inputs."""
import argparse
from pathlib import Path

import numpy as np

SIGMA_LJ = 2**(-1/6)
DEPTH = 8.0
MODES = {"plain": (False, False), "avbmc": (True, False),
         "vmmc": (False, True), "both": (True, True)}


def random_configuration(n_a, n_b, seed):
    length = np.sqrt(n_a/0.03)
    rng = np.random.default_rng(seed)
    xy = np.empty((n_a+n_b, 2))
    for i in range(len(xy)):
        while True:
            point = rng.uniform(-length/2, length/2, 2)
            delta = point-xy[:i]
            delta -= length*np.rint(delta/length)
            if np.all(np.sum(delta**2, axis=1) >= 1):
                xy[i] = point
                break
    types = np.repeat([1, 2], [n_a, n_b])
    rng.shuffle(types)
    return length, xy, rng.uniform(0, 2*np.pi, len(xy)), types


def input_text(length, seed, depth, count, steps, eq, interval, mode, *,
               nmoves=8, call_interval=10, dmax=0.50, rotmax=0.55, single_dmax=0.35,
               orient_3d=False, avbmc_attempts=50, cpu_check=True):
    avbmc, vmmc = MODES[mode]
    flag = lambda enabled: ".true." if enabled else ".false."
    text = f"""&Control_Params
  istep_ini=0, istep_fin={steps}, Neq={eq}, Nmove={nmoves},
  Nsave={interval}, Ndump={interval}, Nrestart={steps+eq},
  Npart_types=2, imovie=.true., traj_format='plain', data_file='data.atoms',
  Ecpu_check={flag(cpu_check)}, avbmc={flag(avbmc)}, vmmc={flag(vmmc)},
  n_vmmc={call_interval}, vmmc_nmoves=0, vmmc_dmax={dmax}, vmmc_rotmax={rotmax},
  ncluster={interval if avbmc else 0}, rcl=1.10, minPts=2,
  avbmc_k_trials=10, avbmc_max_trials={avbmc_attempts}, avbmc_rbind=1.25
/
&MC_Params
  hmax={single_dmax/length}, omax=0.60, vmax=1,1,1, displ_update=.false.,
  temp0=1.0, temp1=1.0, npt=.false., seed={seed}
/
&Potential_Params
  model='SSP', orient_3d={flag(orient_3d)}, rangepp=1.24, sigma_jon_aux=-0.3,
  Rc_factor=1.0, epsp_factor=0.0, patch_radial_factor={0.475/SIGMA_LJ},
  sigp_factor=0.05, Rcp_factor=0.15
/
--- TOPOLOGY AND PATCH GEOMETRY DATA ---
{count} {count}
"""
    for _ in range(2):
        for angle in np.arange(count)*2*np.pi/count:
            text += f"{np.cos(angle):12.8f}{np.sin(angle):12.8f}{0:12.8f}\n"
    text += "--- VPOT MATRIX ---\n"
    for left in range(2):
        row = " ".join(str(depth if left != right else 0) for right in range(2) for _ in range(count))
        text += (row + "\n") * count
    text += "-- sigmas_ang --\n" + (" 0.300"*count + "\n")*2
    text += "-- sigma_LJ --\n" + (f"{SIGMA_LJ:.15f} {SIGMA_LJ:.15f}\n")*2
    return text + "-- SSP EPSILON MATRIX --\n10 10\n10 10\n"


def write_atoms(path, length, xy, orientation, types):
    if np.ndim(orientation) == 1:
        half = np.array(orientation)/2
        orientation = np.column_stack((np.cos(half), np.zeros((len(xy), 2)), np.sin(half)))
    with path.open("w") as output:
        output.write(f"Palaia–Saric SSP mixture\n\n{len(xy)} atoms\n{len(xy)} ellipsoids\n2 atom types\n\n")
        for dim in "xy":
            output.write(f"{-length/2:.12f} {length/2:.12f} {dim}lo {dim}hi\n")
        output.write("-0.5 0.5 zlo zhi\n\nAtoms # ellipsoid\n\n")
        for i, (kind, (x, y)) in enumerate(zip(types, xy), 1):
            output.write(f"{i} {kind} 1 1.0 {x:.12f} {y:.12f} 0.0\n")
        output.write("\nEllipsoids # quaternions\n\n")
        for i, quat in enumerate(orientation, 1):
            output.write(f"{i} 1 1 1 " + " ".join(f"{x:.12f}" for x in quat) + "\n")


def write_case(directory, length, xy, angles, types, **params):
    write_atoms(directory / "data.atoms", length, xy, angles, types)
    (directory / "datos.nml").write_text(input_text(length, **params))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--n-a", type=int, default=400)
    parser.add_argument("--ratio", type=int, choices=(1, 2), default=1)
    parser.add_argument("--patches", type=int, choices=(3, 4, 5), default=4)
    parser.add_argument("--seed", type=int, default=34091)
    parser.add_argument("--depth", type=float, default=DEPTH)
    parser.add_argument("--steps", type=int, default=50000)
    parser.add_argument("--interval", type=int, default=100)
    args = parser.parse_args()
    args.directory.mkdir(parents=True, exist_ok=True)
    length, xy, theta, types = random_configuration(args.n_a, args.n_a*args.ratio, args.seed)
    write_atoms(args.directory / "data.atoms", length, xy, theta, types)
    for mode in MODES:
        name = "datos.nml" if mode == "plain" else f"datos_{mode}.nml"
        (args.directory / name).write_text(input_text(
            length, args.seed, args.depth, args.patches, args.steps, 0, args.interval, mode, cpu_check=False))


if __name__ == "__main__":
    main()
