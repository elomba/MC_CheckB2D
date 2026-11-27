# Planar patchy acceptance cases

The runner generates seeded namelists, ellipsoid data and rigid-site
configurations in its case work directories. LAMMPS uses the inputs in this
directory, with parameters supplied by the same fixture. Use an executable
with the RIGID and EXTRA-PAIR packages.

| Case | Comparison |
| --- | --- |
| `ssp_static` | Step-zero GPU and CPU energies against LAMMPS `run 0` for 100 particles with four or three patches. Also checks the SB energy and virial, geometry rejections, quaternion projection, and a binary SSP area-move and swap smoke test. |
| `ljg_static` | Step-zero GPU and CPU energies against NumPy, with the molecular pressure checked by finite differences under area scaling. |
| `ssp_quad`, `ljg_quad` | Four seeded two-particle NVT chains against deterministic radial and angular quadrature for total energy, mutual orientation and alignment to the line of centers. Each observable must agree within three standard errors. |
| `ssp_lammps` | Three seeded NVT runs per engine for 256 rigid particles at density 0.4 and temperature 1.25. Energy per particle and pressure must agree within two combined standard errors or 1%. |
| `ssp_avbmc` | Three seeded SSP runs with AVBMC and three without, with energy per particle agreement within three combined standard errors and accepted moves in both directions. |

Static energy comparisons require a relative difference below `1e-5`.
Static site-site pressure checks keep the patch offsets fixed under dilation.
The static LAMMPS pair-only virial independently checks the sum over site
pairs. The equilibrated LAMMPS NVT runs use its full pressure, including the
constraint contribution. Standard errors use 20 contiguous blocks per chain
and also account for variation between seeds.

From the repository root:

```bash
export MCCB_BIN="$PWD/bin_dev/MCCB-gpu-v3"
export LMP="$HOME/bin/lmp"
export LD_LIBRARY_PATH="$HOME/lammps_previous/build:/usr/local/netcdf-nv/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
export OMP_NUM_THREADS=1
export MCCB_TEST_OUTPUT="$(mktemp -d "$PWD/bin_dev/patchy-acceptance.XXXXXX")"
export PYTHONDONTWRITEBYTECODE=1
/usr/bin/python3 test_cases/acceptance.py ssp_static ssp_quad ssp_lammps ljg_static ljg_quad ssp_avbmc
```

The host versions of these cases check initial CPU energies and pressure,
input validation, quadrature convergence, the LAMMPS reference runs and
uniform planar AVBMC orientations. Build the host executable after building
`v3`, then run the same selection with `--host`.

```bash
bash test_cases/build_host_checks.sh
/usr/bin/python3 test_cases/acceptance.py --host ssp_static ssp_quad ssp_lammps ljg_static ljg_quad ssp_avbmc
```
