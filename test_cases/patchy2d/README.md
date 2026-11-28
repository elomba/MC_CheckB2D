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

## Confined 3D acceptance cases

| Case | Comparison |
| --- | --- |
| `orient3d_vs_3Dcode` | Shared 100-particle fixtures at areal density 0.35 with random unit quaternions and tetrahedral patches. Compares initial GPU total energies for SSP, LJG and SB. For torsional LJG it checks the reference binary's step-zero result and the energy increment from a rotation-only sweep. |
| `orient3d_static_lammps` | SSP step-zero energy against a 3D rigid-body LAMMPS `run 0` and NumPy. CPU/GPU energies for LJG with and without torsions and for SB against NumPy. Checks the area derivative at fixed orientations, torsion sign and degenerate projections, restart round-trip, and invalid input diagnostics. |
| `orient3d_quad` | Four seeded two-particle chains for SSP and torsional LJG. Eight independently scrambled Sobol sequences of `2**21` points per model integrate the canonical total energy and the maximum patch alignment to the bond, averaged over the two particles and set to zero outside the interaction disk. The test includes integration uncertainty in the 3-sigma comparison and requires the energy contrast with the z-rotation-only SSP or torsion-free LJG control to exceed 5 sigma. This case needs SciPy. |
| `orient3d_moves` | SSP with or without AVBMC, using three seeds per setting and requiring accepted moves in both directions. Checks the LJG torsional NpT and identity swap paths in a binary mixture. The host check tests the quaternion second moments of the AVBMC sampler. |

Set `MCCB_3D_BIN` if you keep the 3D reference binary outside the default
path `/home/elomba/MC_Checkerboard/bin/MCCB-gpu`. The installed binary at
that path identifies itself as 2.8.0. The runner records the actual version
and supplies a legacy-compatible namelist and a box of height 10. The
reference 3D source uses patch axes in its initial CPU and GPU torsion
evaluators and `ref_tor_vec` in its LJG move evaluator. The cross-check
compares step-zero totals directly when the reference uses the supplied
vectors. For the legacy evaluator it checks the NumPy result using patch
axes and reports the direct gap. The rotation-only sweep compares the 3D
binary's energy increment to the independent projected-reference result
at its initial and final snapshots. LJG torsion fixtures use identical
angle lists on interacting patches and include multiple nonzero angles.

With the environment above, run the confined cases from the repository root.

```bash
export MCCB_3D_BIN=/home/elomba/MC_Checkerboard/bin/MCCB-gpu
export LD_LIBRARY_PATH="$LD_LIBRARY_PATH:$HOME/lammps_latest/build:$HOME/lammps/build"
/usr/bin/python3 test_cases/acceptance.py orient3d_vs_3Dcode orient3d_static_lammps orient3d_quad orient3d_moves
```

Host checks run the CPU/LAMMPS static and restart tests, the Sobol
integrations and the AVBMC quaternion diagnostic.

```bash
bash test_cases/build_host_checks.sh
/usr/bin/python3 test_cases/acceptance.py --host orient3d_static_lammps orient3d_quad orient3d_moves
```
