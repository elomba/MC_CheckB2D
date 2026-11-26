# Planar checkerboard verification

The simulation grid uses eight xy neighbors and four parity sets with `Nl_Cell(2)=1`. Each active cell visits eight neighbor cells versus 26 in the embedded baseline, a 69.2% reduction. The self cell is processed separately. No GPU timings were measured.

## Reproduction

```bash
cd /home/elomba/MC_CheckB2D/src
make v3 -j8 LAMMPS_DIR="$HOME/lammps_previous" BINDIR=/home/elomba/MC_CheckB2D/bin_dev
cd ..
export BINDIR="$PWD/bin_dev"
export MCCB_BIN="$BINDIR/MCCB-gpu-v3"
export MCCB_TEST_OUTPUT="$PWD/test_cases/topology"
export LD_LIBRARY_PATH="$HOME/lammps_previous/build:/usr/local/netcdf-nv/lib:${LD_LIBRARY_PATH:-}"
export OMP_NUM_THREADS=1
test_cases/build_host_checks.sh
"$BINDIR/host_checks" topology
/usr/bin/python3 -B test_cases/acceptance.py --host
```

The host suite reads the existing LAMMPS final configurations and hard-disk frame samples from the baseline work directories. It writes its own work files and JSON reports here.

## Results

- Development executable linked in `bin_dev`. The SHA-256 of the reviewer's `bin/MCCB-gpu-v3` matched before and after. [Build log](build.log) · [Audit](audit.log)
- The 4×4, 6×6, 6×8, 10×12, and 64×64 grid checks passed. They exercise the production builder and NpT rebuild routine and test distinct reciprocal neighbors, periodic displacement vectors, exactly one parity set per cell, disjoint same-set swap pairs, and one cell membership per particle. The host version of the CUDA cluster row builder matched brute-force xy neighbors with deliberately nonzero storage z values. AVBMC tests covered linked and wide-cutoff relocation and periodic cell reassignment. [Topology log](topology.log)
- All seven supplemental host acceptance cases passed. They cover I/O, static LJ, hard-disk pressure, g(r), AVBMC, the CPU LAMMPS HMC leg and cell repopulation, and example initialization. [Host results](host-acceptance.log)
- CUDA kernel execution, GPU cluster count/fill and end-to-end DBSCAN, actual GPU translations and grid shifts, NpT acceptance and resizing on device, swap/AVBMC/HMC statistics, GPU trajectories, and statistical agreement with the embedded GPU baseline are unverified.
- Git staging failed because the sandbox mounts `.git` read-only. HEAD is `29cfb48` and neither the embedded baseline commit nor the topology commits could be created.

## Files changed for v2

- Shared topology and particle routing in `src/Definitions.cuf`, `src/InitializeCheckerboard.cuf`, `src/UpdateCheckerboard.cuf`, and `src/Volume_move.cuf`.
- GPU indexing, sweep order, swaps and shifts in `src/Subsweep_Energy_CUDA.cuf`, `src/MCsweep_Checkerboard.cuf`, `src/Shift_Cells.cuf`, and `src/Main.cuf`.
- Planar analysis, trial-energy search and HMC repopulation in `src/mod_clusters.cuf`, `src/mod_avbmc.cuf`, `src/energy.cuf`, `src/Read_input_data_nml.cuf`, and `src/lammps_hmc_wrapper.cuf`.
- Ignore rules and documentation in `.gitignore`, `README.md`, `INSTALL.md`, and `Changelog.md`.
- Isolated test tooling in `test_cases/build/run.sh`, `test_cases/build_host_checks.sh`, `test_cases/host_checks.cuf`, and `test_cases/acceptance.py`. The test READMEs link to this run and the logs are in `test_cases/topology/`.

The periodic AVBMC trial gave a linked-cell energy change of 35.48315895 versus 35.48315586 from full-system recomputation.
