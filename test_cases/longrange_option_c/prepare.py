#!/usr/bin/env python3
"""Generate planar configurations, tables and namelists under scratch."""

import argparse
from itertools import product
import math
from pathlib import Path
import random
import re

HERE = Path(__file__).resolve().parent
WCA_CUTOFF = 2 ** (1 / 6)
LR_CUTOFF = 2.5
LR_AMPLITUDE = 0.15
LR_KAPPA = 1.0
WHOLE_BLOCKS = (1, 2, 5)
PARTIAL_BLOCKS = (1, 2, 4)
ENSEMBLE_CASES = ["reference", *(f"correct-{n}" for n in WHOLE_BLOCKS),
                  *(f"correct-sub-{n}" for n in PARTIAL_BLOCKS)]
MEASURE_CASES = {f"measure-{n}": 2000 // n for n in (*WHOLE_BLOCKS, 10, 50)}
MEASURE_CASES.update({f"measure-sub-{n}": 2000 * (4 // n) for n in PARTIAL_BLOCKS})


def override(text, **values):
    for key, value in values.items():
        text, count = re.subn(rf"\b{key}\s*=\s*[^,\n!]+", f"{key}={value}", text, flags=re.I)
        if count == 0:
            raise ValueError(f"{key} is missing from the source input")
    return text


def lattice():
    rng = random.Random(82711)
    nx, ny, pitch = 12, 10, 1.5
    points = [((i + 0.5) * pitch + rng.uniform(-0.15, 0.15),
               (j + 0.5) * pitch + rng.uniform(-0.15, 0.15))
              for i, j in product(range(nx), range(ny))]
    return (nx * pitch, ny * pitch), points


def table(path, potential):
    cutoff = WCA_CUTOFF if potential == "wca" else LR_CUTOFF
    n, rmin = 60001, 0.65
    lj_cutoff = LR_CUTOFF if potential == "lj" else WCA_CUTOFF
    inv6_cut = lj_cutoff ** -6
    lj_shift = 4 * (inv6_cut**2 - inv6_cut)
    with path.open("w") as out:
        print(f"# {potential}\n\nPAIR\nN {n} R {rmin} {cutoff:.16g}\n", file=out)
        for index in range(n):
            radius = rmin + (cutoff - rmin) * index / (n - 1)
            energy, force = 0.0, 0.0
            if radius < lj_cutoff:
                inv6 = radius ** -6
                energy = 4 * (inv6**2 - inv6) - lj_shift
                force = 24 * inv6 * (2 * inv6 - 1) / radius
            if potential == "reference" and radius < LR_CUTOFF:
                screened = math.exp(-LR_KAPPA * radius) / radius
                energy += LR_AMPLITUDE * (screened - math.exp(-LR_KAPPA * LR_CUTOFF) / LR_CUTOFF)
                force += LR_AMPLITUDE * screened * (LR_KAPPA + 1 / radius)
            print(f"{index + 1} {radius:.15e} {energy:.15e} {force:.15e}", file=out)


def make_case(root, case, input_text, state, potential):
    path = root / case
    path.mkdir()
    (path / "input.nml").write_text(input_text)
    lengths, points = state
    with (path / "data.atoms").open("w") as out:
        print(f"Option C planar configuration\n\n{len(points)} atoms\n1 atom types\n", file=out)
        for axis, length in zip("xyz", (*lengths, 1)):
            print(f"0 {length} {axis}lo {axis}hi", file=out)
        print("\nAtoms # atomic\n", file=out)
        for i, (x, y) in enumerate(points, 1):
            print(f"{i} 1 {x:.9f} {y:.9f} 0", file=out)
    table_name = f"{potential}11.dat"
    (path / table_name).symlink_to(root / table_name)


def prepare(root):
    root.mkdir()
    iso = (HERE / "isotropic.nml").read_text()
    lr = (HERE / "yukawa.nml").read_text()
    state = lattice()
    for potential in ("wca", "lj", "reference"):
        table(root / f"{potential}11.dat", potential)
    short = override(iso, istep_fin=36, Neq=0, Nsave=6, Ndump=6, Nrestart=24)
    lj = override(short, rangepp=LR_CUTOFF, table_file_mc="'lj'")
    zero = override(lr, yuk_A=0, n_block=5, lr_subsweeps=2)
    for variant, base in (("table", lj), ("vmmc", lj.replace(
            "&Control_Params", "&Control_Params\n  vmmc=.true., n_vmmc=2, vmmc_nmoves=4, vmmc_alpha=0.5,"))):
        for case in ("baseline", "off", "zero"):
            make_case(root, f"{case}-{variant}", base + (zero if case == "zero" else ""), state, "lj")

    rollback = override(short, istep_fin=120, hmax=0.06)
    strong = override(lr, yuk_A=100, n_block=3).replace("/\n", "  lr_check=.true.\n/\n")
    make_case(root, "rollback", rollback + strong, state, "wca")
    make_case(root, "rollback-sub", rollback + override(strong, lr_subsweeps=2), state, "wca")

    reference = override(iso, rangepp=LR_CUTOFF, table_file_mc="'reference'")
    make_case(root, "reference", reference, state, "reference")
    for n in WHOLE_BLOCKS:
        make_case(root, f"correct-{n}", iso + override(lr, n_block=n), state, "wca")
    for n in PARTIAL_BLOCKS:
        make_case(root, f"correct-sub-{n}", iso + override(lr, lr_subsweeps=n), state, "wca")

    measure = override(iso, istep_fin=2000, Neq=0, Nsave=100, Ndump=2000, Nrestart=2000, temp0=0.75, temp1=0.75)
    settings = override(lr, lr_mode="'measure'", yuk_A=0.8)
    for case in MEASURE_CASES:
        n = int(case.rsplit("-", 1)[1])
        block = {"lr_subsweeps": n} if "-sub-" in case else {"n_block": n}
        make_case(root, case, measure + override(settings, **block), state, "wca")

    npt = short.replace("&MC_Params", "&MC_Params\n  npt=.true.,")
    hmc = short.replace("&Control_Params", "&Control_Params\n  lammps=.true., Nmc_hmc=3,")
    for case, text in (("invalid-npt", npt + lr), ("invalid-hmc", hmc + lr),
                       ("invalid-sets", short + override(lr, lr_subsweeps=8)),
                       ("invalid-cutoff", short + override(lr, yuk_rc=8)),
                       ("invalid-mode", short + override(lr, lr_mode="'invalid'"))):
        make_case(root, case, text, state, "wca")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    prepare(parser.parse_args().work.resolve())
