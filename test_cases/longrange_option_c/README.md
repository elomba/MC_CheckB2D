# Option C validation

The test cases exercise the [2D Yukawa corrector](../../README.md#option-c-long-range-yukawa-correction).
The suite uses Bash, Python 3 and NVFortran. Each invocation writes its inputs,
potential tables, logs and trajectory files to a fresh `/tmp/mccb2d-longrange.*`
directory on the host that runs it.

## Proposal construction

A complete checkerboard sweep draws a uniform permutation of the four xy
parity sets. Its reverse permutation has the same probability. Within a set,
disjoint active cells update in parallel, and each cell samples particles with
replacement. The signed, configuration-independent cell shift is symmetric.
Each whole-sweep block randomly uses sweep–shift throughout or shift–sweep
throughout, which gives equal weight to the composition and its reverse.
Output, the end of equilibration, hard-disk sampling, and scheduled move
batches can end a block early. The schedule depends on the iteration and
equilibration settings.

In sub-sweep mode every offset is an independent draw from the four parity
sets. A sequence of `k` offsets and its reverse both have probability
`4**(-k)`, so each block needs only its Metropolis draw. The random shift
between iterations translates all particles together, preserving their pair
distances in real arithmetic. Each scheduled identity swap, AVBMC or VMMC
batch is corrected separately, in that order. Swap batches randomly run the
intra-cell or cross-cell pass first. Each pass applies a uniformly shuffled
sequence of four parity sets. AVBMC constructs its graph from the current
state and cluster output runs after the relevant decisions. The construction
assumes reversible short-range move kernels at fixed temperature.

Rollback restores positions, quaternions, types, checkerboard occupancy and
cell ordering, and the short-range energy accumulator. The GPU cell arrays
are refreshed and the short-range energy is recomputed before restoring the
saved accumulator. RNG streams advance on rejected blocks. The AVBMC and
VMMC diagnostic counters describe their inner proposals, and the `LR` report
counts the outer decisions. With zero amplitude, the legacy sequence of moves
and random draws is preserved even if `lr_subsweeps` is set.

## Build and run

From the repository root, build both versions with the same compiler and
architecture. Use `ARCH=v3` on a local AVX2 host. On Ladon use `ARCH=v4`,
load the NVHPC and NetCDF Fortran modules, and choose a shared scratch path
for `buildroot` so the allocated GPU node can see the builds.

```bash
export ARCH=v3
buildroot=$(mktemp -d /tmp/mccb2d-option-c-build.XXXXXX)
mkdir -p "$buildroot/baseline"
git archive v1.3.1 src | tar -xf - -C "$buildroot/baseline"
make -C src -j6 "$ARCH" BUILDDIR="$buildroot/build" BINDIR="$buildroot/bin"
make -C "$buildroot/baseline/src" -j6 "$ARCH" \
    BUILDDIR="$buildroot/baseline/build" BINDIR="$buildroot/baseline/bin"
export BUILD_DIR="$buildroot/build"
export OPTION_BIN="$buildroot/bin/MCCB-gpu-$ARCH"
export BASELINE_BIN="$buildroot/baseline/bin/MCCB-gpu-$ARCH"

test_cases/longrange_option_c/run.sh cpu
test_cases/longrange_option_c/run.sh validation
```

On an interactive GPU host, run the script directly. On Ladon, launch
it from the login node through Slurm after building as above.

```bash
srun -p gpu_short --gres=gpu:1 -c 4 -t 04:00:00 \
    test_cases/longrange_option_c/run.sh all
```

| Test | Script group | Check |
| --- | --- | --- |
| T0 | `controls` | Compare seeded LJ-table and LJ-table plus VMMC runs with the v1.3.1 baseline. Compare the energy/pressure traces, run data, trajectories, restart data and restart namelists byte for byte. |
| T1 | `controls` | Compare the disabled and zero-amplitude variants byte for byte for both cases and check 12/12 accepted blocks in each zero-amplitude run. Reload the enabled controls from their written long-range namelists. |
| T2 | `cpu`, `controls` | Check analytic energy and virial, species filtering, periodic geometry, and acceptance draws. Require host/CUDA relative agreement within `1e-12` for both sums. Require all rejected strong-Yukawa blocks to pass bit-exact rollback checks in whole-sweep and two-sub-sweep modes. |
| T3 | `ensemble` | Compare a WCA plus Yukawa table with six corrected WCA runs using `n_block=1,2,5` and `lr_subsweeps=1,2,4`. Each uses 120 particles, 10,000 equilibration sweeps, and 40,000 production sweeps. Compare total energy per particle, Yukawa energy per particle, and pressure within three combined standard errors using batches of 20 samples. |
| T4 | `measure` | Measure 2,000 sweeps per setting. Verify block counts, unit acceptance, proposal changes divided by temperature, and the reported mean, variance, mean Metropolis probability and Gaussian estimate against the proposal log. |

The CPU-only `validation` group checks the error messages for NpT, HMC with
nonzero Yukawa, invalid sub-sweep counts, a cutoff exceeding half the shorter
xy edge, and an unknown mode.
