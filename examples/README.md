# MC_CheckB2D examples

| Directory | Simulation |
| --- | --- |
| [HS2D](HS2D) | Hard disks in NVT |
| [LJ2D](LJ2D) | Shifted Lennard-Jones disks in NVT |
| [TABLE2D](TABLE2D) | Tabulated shifted Lennard-Jones disks with LAMMPS HMC |

Each directory contains a 3D-format `data.atoms` with planar coordinates and a matching `datos.nml`. TABLE2D also includes `pot11.dat`. Run each example from its own directory.

```bash
cd "$HOME/MC_CheckB2D"
export LD_LIBRARY_PATH="$HOME/lammps_previous/build:/usr/local/netcdf-nv/lib:${LD_LIBRARY_PATH:-}"
for model in HS2D LJ2D TABLE2D; do
    (cd "examples/$model" && ../../bin/MCCB-gpu-v3 datos.nml 0)
done
```

The 3D HS, LJ, LJG, SSP, TABLE mixture, and HMC examples belong to the MC_Checkerboard 2.9.2 baseline. The planar examples replace them in this repository. TABLE2D runs the LAMMPS leg on the CPU and the checkerboard moves on the CUDA device.
