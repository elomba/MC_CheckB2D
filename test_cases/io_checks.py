"""Check all frames in the output formats used by the planar examples."""
import subprocess
from pathlib import Path

import numpy as np


def atomic_data(path):
    bounds = {}
    atoms = []
    with path.open() as f:
        for line in f:
            fields = line.split()
            if len(fields) == 4 and fields[2] in ("xlo", "ylo", "zlo"):
                bounds[fields[2][0]] = tuple(map(float, fields[:2]))
            if line.startswith("Atoms"):
                break
        for line in f:
            fields = line.split()
            if not fields:
                if atoms:
                    break
                continue
            atoms.append([float(x) for x in fields[:5]])
    assert atoms, path
    return bounds, np.array(atoms)


def dump_frames(path):
    with path.open() as f:
        for line in f:
            assert line.rstrip() == "ITEM: TIMESTEP", line
            step = int(next(f))
            assert next(f).rstrip() == "ITEM: NUMBER OF ATOMS"
            n = int(next(f))
            assert next(f).startswith("ITEM: BOX BOUNDS")
            bounds = np.array([next(f).split() for _ in range(3)], dtype=float)
            fields = next(f).split()[2:]
            coords = np.array([next(f).split() for _ in range(n)], dtype=float)
            yield step, bounds, coords[:, [fields.index(a) for a in ("x", "y", "z")]]


def data_plane(path):
    bounds, atoms = atomic_data(path)
    assert bounds["z"] == (-0.5, 0.5) and np.all(atoms[:, 4] == 0), path
    return len(atoms)


def check(directory, *, netcdf=True):
    counts = {"data atoms": data_plane(directory / "data.restart")}
    for filename in ("trajectory.lammpstrj", "mclast_conf.lammpstrj"):
        frames = 0
        for _, bounds, coords in dump_frames(directory / filename):
            assert bounds[2].tolist() == [-0.5, 0.5], filename
            assert np.all(coords[:, 2] == 0), filename
            frames += 1
        assert frames > 0, filename
        counts[filename] = frames

    xyz = directory / "movie.xyz"
    frames = 0
    with xyz.open() as f:
        for line in f:
            natoms = int(line)
            next(f)
            assert all(float(next(f).split()[3]) == 0 for _ in range(natoms)), xyz
            frames += 1
    assert frames > 0, xyz
    counts[xyz.name] = frames

    if netcdf:
        # ncdump reads the compressed NetCDF4 file without Python NetCDF bindings.
        data = subprocess.check_output(["ncdump", "-v", "coordinates,cell_origin,cell_lengths,cell_angles",
                                        str(directory / "trajectory.nc")], text=True).split("data:", 1)[1]
        arrays = {}
        for assignment in data.split(";")[:-1]:
            key, values = assignment.split("=", 1)
            arrays[key.strip()] = np.fromstring(values.replace("\n", " "), sep=",").reshape(-1, 3)
        assert len(arrays["coordinates"]) == counts["data atoms"]*len(arrays["cell_lengths"])
        assert np.all(arrays["coordinates"][:, 2] == 0)
        assert np.all(arrays["cell_origin"][:, 2] == -0.5)
        assert np.all(arrays["cell_lengths"][:, 2] == 1)
        assert np.all(arrays["cell_angles"] == 90)
        counts["NetCDF frames"] = len(arrays["cell_lengths"])
    return counts


if __name__ == "__main__":
    import sys

    print(check(Path(sys.argv[1])))
