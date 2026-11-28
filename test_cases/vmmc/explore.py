"""Screen Palaia bond depths with the direct host VMMC executable."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import os
from pathlib import Path
import re
import shutil
import subprocess

import numpy as np

from vmmc.cases import bond_graph
from vmmc.palaia import random_configuration, write_case


def explore(output, executable, depth, steps, resume):
    seed, n_a = 34091, 400
    length, xy, theta, types = random_configuration(n_a, n_a, seed)
    previous = output / str(depth)
    case = output / (f"{depth}_continued" if resume else str(depth))
    case.mkdir(parents=True, exist_ok=True)
    if resume:
        text = (previous / "input-restart.nml").read_text()
        offset = int(re.search(r"istep_ini\s*=\s*(\d+)", text)[1])
        text = re.sub(r"(istep_fin\s*=)\s*\d+", rf"\g<1>{steps}", text)
        (case / "datos.nml").write_text(text)
        shutil.copyfile(previous / "data.restart", case / "data.restart")
    else:
        offset = 0
        write_case(case, length, xy, theta, types, depth=depth, count=4, mode="vmmc",
                   seed=seed, steps=steps, eq=0, interval=250, nmoves=0, call_interval=1)
    with (case / "host.log").open("w") as log:
        subprocess.run([executable, "vmmc", "datos.nml"], cwd=case,
                       stdout=log, stderr=subprocess.STDOUT, check=True)
    data = np.loadtxt(case / "vmmc_host.dat", ndmin=2)
    count = len(types)
    coords = data[:, 3:3+3*count].reshape(-1, count, 3)[..., :2]*length
    quat = data[:, 3+3*count:].reshape(-1, count, 4)
    angles = 2*np.arctan2(quat[..., 3], quat[..., 0])
    rows = []
    for step, energy, centers, theta in zip(data[:, 0], data[:, 1], coords, angles):
        sizes, winds = bond_graph(centers, theta, types, length)
        rows.append((int(step)+offset, energy, sizes.max()/count, winds))
    np.savetxt(case / "coarsening.csv", rows, fmt="%d,%.8f,%.8f,%d",
               header="batch,energy_per_particle,largest_fraction,winding", comments="")
    print(f"{depth:g} kT after {offset+steps} batches: largest sampled fraction "
          f"{max(row[2] for row in rows):.4f}, winding {any(row[3] for row in rows)}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--depth", type=float, nargs="+", default=(6.0, 7.0, 8.0))
    parser.add_argument("--steps", type=int, default=50000)
    parser.add_argument("--resume", action="store_true", help="continue from the saved configuration")
    args = parser.parse_args()
    if args.steps <= 0 or args.steps % 250:
        parser.error("--steps must be a positive multiple of 250")
    host = Path(os.environ["MCCB_HOST_CHECKS"]).resolve()
    with ThreadPoolExecutor(max_workers=len(args.depth)) as executor:
        jobs = [executor.submit(explore, args.output, host, depth, args.steps, args.resume) for depth in args.depth]
        for job in jobs:
            job.result()


if __name__ == "__main__":
    main()
