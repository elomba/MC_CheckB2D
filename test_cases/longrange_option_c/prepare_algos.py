#!/usr/bin/env python3
"""Generate binary Option C algorithm cases and print their run manifest."""

import argparse
from itertools import product
import math
import os
from pathlib import Path
import random

from prepare import HERE, LR_CUTOFF, LR_KAPPA, override

CONTROLS = ("swap", "avbmc", "vmmc-swap")
ALGORITHMS = ("swap", "avbmc", "vmmc-only", "vmmc", "combined")
COMPONENTS = {
    "plain": (),
    "swap": ("swap",),
    "avbmc": ("avbmc",),
    "vmmc-only": ("vmmc",),
    "vmmc": ("vmmc",),
    "vmmc-swap": ("vmmc", "swap"),
    "combined": ("swap", "avbmc", "vmmc"),
}
SUITES = ("controls_algos", "rollback_algos", "ensemble_algos")
FAMILIES = ("reference", "plain-zero", *(f"correct-{a}" for a in ALGORITHMS),
            *(f"zero-{a}" for a in ALGORITHMS))
SAMPLE = 20
BOX = 11.4
NATOMS = 36
TEMPERATURE = 0.85
AMPLITUDE = 1.5
CLUSTER_CUTOFF = 1.5
AVB_ATTEMPTS = 5
N_CONTROL = 100
SIGMA = (1.0, 1.0, 1.0)
EPSILON = (1.0, 0.85, 0.93)
PAIRS = ("11", "12", "22")


def setting(name, default, minimum, multiple=1):
    value = int(os.environ.get(name, default))
    if value < minimum or value % multiple:
        raise ValueError(f"{name} must be >= {minimum} and a multiple of {multiple}")
    return value


def ensemble_settings():
    return (setting("LR_SEEDS", 16, 2), setting("LR_EQ", 1000, 0, 100),
            setting("LR_SWEEPS", 4000, 100, 100))


def rollback_sweeps():
    return setting("LR_ROLLBACK_SWEEPS", 400, 100, 100)


def seed_for(family, replica):
    # A distinct random stream for every arm and replica, including reference arms.
    return 241103 + 100003 * FAMILIES.index(family) + replica * 349


def yukawa(radius):
    """Shifted Yukawa and radial force in energy units at the suite temperature."""
    if radius >= LR_CUTOFF:
        return 0.0, 0.0
    scale = AMPLITUDE * TEMPERATURE
    screened = math.exp(-LR_KAPPA * radius) / radius
    return (scale * (screened - math.exp(-LR_KAPPA * LR_CUTOFF) / LR_CUTOFF),
            scale * screened * (LR_KAPPA + 1 / radius))


def write_tables(root):
    count, rmin = 32001, 0.65
    for pair, sigma, epsilon in zip(PAIRS, SIGMA, EPSILON):
        cutoff_inv6 = (sigma / LR_CUTOFF) ** 6
        shift = 4 * epsilon * (cutoff_inv6**2 - cutoff_inv6)
        base = root / f"base{pair}.dat"
        full = root / f"full{pair}.dat"
        if pair != "11":
            full.symlink_to(base)
        for path in (base, full) if pair == "11" else (base,):
            with path.open("w") as out:
                print(f"# Binary shifted LJ {pair}\n\nPAIR\nN {count} R {rmin} {LR_CUTOFF}\n", file=out)
                for index in range(count):
                    radius = rmin + (LR_CUTOFF - rmin) * index / (count - 1)
                    inv6 = (sigma / radius) ** 6
                    energy = 4 * epsilon * (inv6**2 - inv6) - shift
                    force = 24 * epsilon * inv6 * (2 * inv6 - 1) / radius
                    if index == count - 1:
                        energy, force = 0.0, 0.0
                    if path == full:
                        ul, fl = yukawa(radius)
                        energy += ul
                        force += fl
                    print(f"{index + 1} {radius:.15e} {energy:.15e} {force:.15e}", file=out)


def write_atoms(path, seed, clustered):
    rng = random.Random(seed)
    if clustered:
        points = [(1.9 + 3.8 * i + dx, 1.9 + 3.8 * j + dy)
                  for i, j in product(range(3), repeat=2)
                  for dx, dy in product((-0.57, 0.57), repeat=2)]
    else:
        points = [((i + 0.5) * BOX / 6, (j + 0.5) * BOX / 6)
                  for i, j in product(range(6), repeat=2)]
    types = [1] * (NATOMS // 2) + [2] * (NATOMS // 2)
    rng.shuffle(types)
    with path.open("w") as out:
        print(f"Option C binary configuration\n\n{NATOMS} atoms\n2 atom types\n", file=out)
        print(f"0 {BOX} xlo xhi\n0 {BOX} ylo yhi\n0 1 zlo zhi\n\nAtoms # atomic\n", file=out)
        for atom, ((x, y), species) in enumerate(zip(points, types), 1):
            print(f"{atom} {species} {x + rng.uniform(-0.04, 0.04):.8f}"
                  f" {y + rng.uniform(-0.04, 0.04):.8f} 0", file=out)


def create_case(root, name, algo, seed, initial_seed, clustered, sweeps, eq, sample,
                mode, *, rollback=False, checkpoint=False):
    components = COMPONENTS[algo]
    swap, avbmc, vmmc = (key in components for key in ("swap", "avbmc", "vmmc"))
    # Nmove=0 skips the checkerboard only when VMMC is enabled. Schedule a
    # dormant VMMC batch after the run to isolate swap and AVBMC rollbacks.
    isolate = rollback and algo in ("swap", "avbmc")
    # Swap-only with Nmove=0 crashes even in the v1.3.1 baseline (pre-existing),
    # so the swap rollback case keeps one checkerboard sweep per step.
    nmove = 0 if (isolate and algo != "swap") or algo == "vmmc-only" else (1 if isolate else 4)
    vmmc_interval = sweeps + 1 if isolate else (1 if rollback else 5)
    avb_interval = 1 if rollback else sample
    swap_interval = 1 if rollback else 5
    temp = 1.0 if rollback else TEMPERATURE
    table = "full" if mode == "reference" else "base"
    settings = f"""&Control_Params
  istep_ini=0, istep_fin={sweeps}, Neq={eq}, Nmove={nmove},
  Nsave={sample}, Ndump={sample}, Nrestart={sweeps if checkpoint else sweeps + eq + 1},
  Npart_types=2, data_file='data.atoms', traj_format='plain', Ecpu_check=.false.,
  vmmc=.{str(vmmc or isolate).lower()}., n_vmmc={vmmc_interval},
  vmmc_nmoves={18 if algo == "vmmc-only" else 8}, vmmc_dmax=0.65,
  vmmc_rotmax=0.8, vmmc_alpha=0.3,
  avbmc=.{str(avbmc).lower()}., ncluster={avb_interval if avbmc else 0},
  rcl={CLUSTER_CUTOFF}, minPts=2, cluster_threshold=2, avbmc_rbind={CLUSTER_CUTOFF},
  avbmc_k_trials=4, avbmc_max_trials={AVB_ATTEMPTS}
/
&MC_Params
  hmax={0.55 / BOX:.10f}, temp0={temp}, temp1={temp}, displ_update=.false.,
  seed={seed}, swap_moves=.{str(swap).lower()}., Nswap=1, Nswapf={swap_interval}
/
&Potential_Params
  model='TABLE', rangepp={LR_CUTOFF}, table_file_mc='{table}'
/
--- LJ SIGMA MATRIX ---
{SIGMA[0]:6.3f}{SIGMA[1]:6.3f}
{SIGMA[1]:6.3f}{SIGMA[2]:6.3f}
--- LJ EPSILON MATRIX ---
{EPSILON[0]:6.3f}{EPSILON[1]:6.3f}
{EPSILON[1]:6.3f}{EPSILON[2]:6.3f}
"""
    if mode in ("zero", "correct"):
        yukawa_settings = override((HERE / "yukawa.nml").read_text(),
                                   yuk_A=250 if rollback else (0 if mode == "zero" else AMPLITUDE),
                                   n_block=5 if mode == "zero" else 1,
                                   lr_subsweeps=2 if mode == "zero" else 0)
        settings += yukawa_settings.replace("/\n", f"  yuk_types=0, lr_check=.{str(rollback).lower()}.\n/\n")
    directory = root / name
    directory.mkdir()
    (directory / "input.nml").write_text(settings)
    write_atoms(directory / "data.atoms", initial_seed, clustered)
    for pair in PAIRS:
        filename = f"{table}{pair}.dat"
        (directory / filename).symlink_to(root / filename)


def prepare(root, suite):
    root.mkdir()
    write_tables(root)
    if suite == "controls_algos":
        for algo in CONTROLS:
            for mode in ("baseline", "off", "zero"):
                name = f"{mode}-{algo}"
                create_case(root, name, algo, 82711, 82711, True, N_CONTROL, 0, 10, mode,
                            checkpoint=True)
                print(name, "baseline" if mode == "baseline" else "option")
    elif suite == "rollback_algos":
        for algo in ALGORITHMS:
            create_case(root, algo, algo, 82711, 82711, True, rollback_sweeps(), 0, SAMPLE,
                        "correct", rollback=True)
            print(algo, "option")
    else:
        seeds, eq, sweeps = ensemble_settings()
        for family in FAMILIES:
            mode, _, algo = family.partition("-")
            if family in ("reference", "plain-zero"):
                algo = "plain"
            for replica in range(seeds):
                seed = seed_for(family, replica)
                name = f"{family}-{replica:02d}"
                # Every arm has the same mix of dispersed and clustered starts.
                create_case(root, name, algo, seed, seed, replica % 2 == 0, sweeps, eq, SAMPLE, mode)
                print(name, "option")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    parser.add_argument("suite", choices=SUITES)
    args = parser.parse_args()
    prepare(args.work.resolve(), args.suite)
