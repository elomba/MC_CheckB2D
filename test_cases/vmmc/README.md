# VMMC acceptance cases

| Case | Verification |
| --- | --- |
| `vmmc_static` | Palaia WCA, flat well, cosine tail and cutoff against the analytic two-particle energy, with AA and BB controls. The host version also checks restart and parameter validation, incremental energy against independent full recomputation, and VMMC moves with TABLE and confined 3D LJG and SSP. |
| `vmmc_sampling` | Three seeds per method for tiny SSP and LJ systems. Compare energy, pressure and cluster-size, separation and SSP alignment histograms within three combined standard errors. Two-particle SSP also has independent Boltzmann quadrature. The strong LJ fixture (and its tabulated-LJ twin `TABLE4`, which exercises the `TABLE` pair path) uses short single moves and checks that the sampler frequently accepts clusters larger than two. The GPU suite also includes a 128-particle weak-binding SSP mixture and compares plain MC, VMMC-only, MC+VMMC and MC+AVBMC+VMMC. The host suite compares the same VMMC kernel against an independent long plain Metropolis chain for the tiny systems. |
| `vmmc_efficiency` | Two matched seeds with 400 particles of each species, bond depth 8 kT and valence 4. Run plain MC, MC+AVBMC, MC+VMMC and MC+both for 50,000 sweeps. Record energy, mean bond-component size and largest-component fraction against sweeps and wall time. Record winding from the periodic bond graph. |

Replicas are independent only because the host random number generator is seeded
from the input seed (1.3). `MCCB_VMMC_LABELS`, `MCCB_VMMC_MODES`, `MCCB_VMMC_SEEDS`
(and `MCCB_VMMC_EFF_SEEDS` for the benchmark) select cases; `MCCB_VMMC_DUMP=<file>`
writes all comparisons as JSON, also when the test passes. Do not use a single
mode in `MCCB_VMMC_MODES`: every mode is compared with the first one, so a
single mode compares nothing.

Run from the repository root.

```bash
make -C src v3 -j8 LAMMPS_DIR="$HOME/lammps_previous" BINDIR="$PWD/bin_vmmc" BUILDDIR="$PWD/bin_vmmc/build"
BINDIR="$PWD/bin_vmmc/host" BUILDDIR="$PWD/bin_vmmc/build" bash test_cases/build_host_checks.sh
export MCCB_BIN="$PWD/bin_vmmc/MCCB-gpu-v3"
export MCCB_HOST_CHECKS="$PWD/bin_vmmc/host/host_checks"
export MCCB_TEST_OUTPUT="$PWD/bin_vmmc/checks"
export LD_LIBRARY_PATH="$HOME/lammps_previous/build:/usr/local/netcdf-nv/lib:${LD_LIBRARY_PATH:-}"
export LMP="$HOME/bin/lmp" OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
/usr/bin/python3 test_cases/acceptance.py --host vmmc_static vmmc_sampling
/usr/bin/python3 test_cases/acceptance.py vmmc_static vmmc_sampling vmmc_efficiency
```

The benchmark writes a CSV per run, plus `coarsening.md`,
`coarsening.json` in the benchmark's `runs` directory. With Gnuplot
installed it also writes `coarsening.png`.
Set `MCCB_VMMC_BENCHMARK_STEPS` to a multiple of 100 to extend the horizon.
The mean size includes singleton components. Coarsening times are the
first sampled times for a winding cluster or a largest fraction above
0.5. A blank event time indicates that the trajectory ended before this
criterion was observed. Speed-ups use matched seeds and require an
observed event in both runs. The table also reports total wall time,
cumulative CPU time spent in VMMC batches, and the program's CUDA-event
elapsed time, which can include time spent waiting for the host. The
wall-clock sampler is enabled with `MCCB_SAMPLE_WALL_TIME=1`.
Regenerate the table and plot with
`python3 test_cases/vmmc/report.py <runs-directory>`.

To regenerate the example input from the root, run
`python3 test_cases/vmmc/palaia.py examples/PALAIA2D_VMMC`. The generator
accepts a seed, composition, patch count, bond depth and run length.

To reproduce the exploratory host scan of the bond depths at the example's
concentration, run the direct VMMC sampler after building the host checks.

```bash
export PYTHONPATH="$PWD/test_cases"
/usr/bin/python3 -m vmmc.explore bin_vmmc/explore
/usr/bin/python3 -m vmmc.explore bin_vmmc/explore --depth 8 --steps 100000 --resume
```
