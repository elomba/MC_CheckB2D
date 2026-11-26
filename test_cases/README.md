# 2D acceptance tests

See [the planar topology checks](topology/README.md) for the v2 development build and results. The measurements linked below were collected for the embedded baseline.

Run these commands from the 2D working copy. The cases use Python with NumPy and SciPy, `ncdump`, and the LAMMPS CLI at `$HOME/bin/lmp` by default.

```bash
cd /home/elomba/MC_CheckB2D
test_cases/build/run.sh
export LD_LIBRARY_PATH="$HOME/lammps_previous/build:/usr/local/netcdf-nv/lib:${LD_LIBRARY_PATH:-}"
export OMP_NUM_THREADS=1

/usr/bin/python3 -B test_cases/lj_lammps/reference.py
/usr/bin/python3 -B test_cases/hard_disks/reference.py

test_cases/build_host_checks.sh
/usr/bin/python3 -B test_cases/acceptance.py --host
/usr/bin/python3 -B test_cases/acceptance.py
```

`build/run.sh` builds the current executable in `bin_dev`. Set `MCCB_BIN="$PWD/bin_dev/MCCB-gpu-v3"` to run it and `MCCB_TEST_OUTPUT="$PWD/test_cases/topology"` to preserve the baseline result files. The acceptance driver creates a separate `work/` directory for each state point or mode, launches the binary there with `datos.nml 0`, and updates each case's `results.json`. Pass case directory names to run a subset. The host driver reuses compiled production Fortran routines and runs the LAMMPS leg on the CPU. Its supplementary results are in `host_results.json`.

Uncertainties are one standard error from 20 contiguous blocks unless specified otherwise. Statistical comparisons use a 95% interval from the combined standard error. The LJ static energy tolerance is `1e-6` relative. The LJ statistical and Henderson comparisons use the plan's 1% criterion.

| Test | Case | Measurements |
| --- | --- | --- |
| 1 | [build](build/README.md) | Clean NVHPC build |
| 2 | [io](io/README.md) | Planar LAMMPS text, XYZ, NetCDF, and restart I/O |
| 3 | [lj_lammps](lj_lammps/README.md) | Identical-configuration LJ energies and LAMMPS NVT/NpT references |
| 4 | [hard_disks](hard_disks/README.md) | Hard-disk pressure versus Henderson and independent MC |
| 5 | [gr](gr/README.md) | Annulus normalization and the contact-pressure relation |
| 6 | [avbmc](avbmc/README.md) | Disk sampling and AVBMC on/off |
| 7 | [hmc](hmc/README.md) | Planar LAMMPS dynamics and HMC on/off |
| 8 | [swap](swap/README.md) | Binary LJ swap on/off |
| 9 | [examples](examples/README.md) | HS2D, LJ2D, and TABLE2D smoke checks |

The checkout passed a create/remove write probe. The sandbox exposed no CUDA devices and mounted `.git` read-only. Every attempted CUDA simulation reached the device check and recorded `No CUDA GPU available`; the nonplanar test stopped at input validation as expected. Git index lock creation failed. See [environment.log](build/environment.log), [GPU results](gpu-results.log), and [host results](host-results.log).

## Changed files

- Planar state and checkerboard moves in `src/Definitions.cuf`, `src/InitializeCheckerboard.cuf`, `src/UpdateCheckerboard.cuf`, `src/Subsweep_Energy_CUDA.cuf`, `src/Volume_move.cuf`, and `src/Main.cuf`.
- Pressure and configuration I/O in `src/energy.cuf`, `src/Tools.cuf`, `src/Read_input_data_nml.cuf`, and `src/netcdf_trajectory.cuf`.
- AVBMC, cluster output, and HMC in `src/mod_avbmc.cuf`, `src/mod_clusters.cuf`, and `src/lammps_hmc_wrapper.cuf`.
- Build and launch in `src/Makefile` and `bin/run_MCGPU`, the target of `bin/run_MCCB-gpu`.
- Documentation and inputs in `README.md`, `INSTALL.md`, `Changelog.md`, and `examples/`. The obsolete 3D example files were removed and the three planar examples added.
- Acceptance scripts, logs, and results in `test_cases/`.

For a file-by-file inventory in the working copy, run `git status --short --untracked-files=all`. `PLAN_2D.md` was already untracked before implementation.
