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

## Algorithm coverage

The three groups below also run with `all`. They use a 36-particle,
equimolar binary shifted-LJ fluid in an 11.4 × 11.4 periodic box, with
distinct AA, AB and BB well depths. Only AA has the Yukawa interaction
(`yuk_types=0` uses the internal species index).

| Group | Checks |
| --- | --- |
| `controls_algos` | Run swap, AVBMC and VMMC+swap with a fixed seed for 100 sweeps each. Compare the disabled build with v1.3.1 and with the zero-amplitude run using the T0/T1 files and energy/pressure trace. Check AVBMC counters byte for byte, require 20/20 zero-amplitude blocks accepted in each case and reload all three zero-amplitude restarts. |
| `rollback_algos` | Run swap, AVBMC, VMMC-only, checkerboard+VMMC and checkerboard+swap+AVBMC+VMMC with `yuk_A=250` and `lr_check=.true.`. Check the expected number of blocks and match every rejection to a bit-exact record. Require a rejection in each case and at least 300 in aggregate. The swap and AVBMC cases run without checkerboard sweeps or scheduled VMMC batches so their rejections are attributable to those moves. |
| `ensemble_algos` | Compare the five rollback algorithms at `T=0.85`, `yuk_A=1.5` with plain checkerboard MC using the AA LJ+Yukawa table. Compare each zero-amplitude algorithm run with a separate plain LJ reference. VMMC-only uses `Nmove=0` and the mixed cases use `Nmove=4`. |

Ensemble observables are E/N, U_long/N, pressure, and fractions of particles
in connected components of sizes 1, 2, 3 and ≥4. An edge joins centers at
minimum-image distances below 1.5. The analysis checks global composition in
every production frame and compares the mean and variance of the local A
fraction. Each local fraction counts the central particle and its neighbors
within 1.5. Reference U_long/N comes from the AA pairs in the saved frames,
and those same sums also check the corrected runs' reported Yukawa energies.

The ensemble report gives the mean and standard error across independent
replica means. It uses `abs(mean - reference_mean) / hypot(SE, reference_SE)`
and a threshold of 3 for each observable. Replicas start from a mix of
dispersed and clustered configurations. The diagnostics include swap
acceptance, both AVBMC directions and kernels, and the complete VMMC
pseudocluster histogram. VMMC must attempt sizes >2 at least 0.1% of the
time and accept at least one such move. AVBMC's CSV reports attempts by
kernel and direction, and the trajectory gives counts of frames with
components larger than two. The isolated AVBMC rollback run starts with nine
tetramers, which also gives a lower bound on attempts whose actual target
was in a component larger than two. The first attempt of each batch through
the first committed batch sees that initial state. AVBMC and VMMC acceptance
counts describe inner moves, and the corrected runs report outer acceptance
separately.

### Production runs on Ladon

Build and export the binaries as above with `ARCH=v4`. Then run from the
repository root. The defaults are 16 seeds per arm, 1,000 equilibration
sweeps and 4,000 production sweeps, with one sample every 20 sweeps. That is
192 runs and 960,000 sweeps in the ensemble group. The sweep counts are
configurable in multiples of 100 to align with the AVBMC counters. Set
`LR_WORKDIR` to an existing scratch directory if you want to retain logs
outside the node's `/tmp`. The ensemble wall time has yet to be measured on
the RTX PRO 4500.

```bash
export ARCH=v4 LR_SMOKE=0
export LR_SEEDS=16 LR_EQ=1000 LR_SWEEPS=4000 LR_ROLLBACK_SWEEPS=400
srun -p gpu_short -w ladon28 --gres=gpu:1 -c 4 -t 00:10:00 \
    test_cases/longrange_option_c/run.sh controls_algos
srun -p gpu_short -w ladon28 --gres=gpu:1 -c 4 -t 00:10:00 \
    test_cases/longrange_option_c/run.sh rollback_algos
srun -p gpu_short -w ladon28 --gres=gpu:1 -c 4 -t 01:30:00 \
    test_cases/longrange_option_c/run.sh ensemble_algos
```

For a reduced local smoke attempt, use v3 binaries and set
`ARCH=v3 LR_SMOKE=1 LR_SEEDS=2 LR_EQ=100 LR_SWEEPS=200 LR_ROLLBACK_SWEEPS=200`.
Smoke mode reports z-scores above 3 without failing on them and uses a
200-rejection aggregate minimum. The structural and move-coverage checks
still apply.

## Original suite results (2026-12-12)

Run with `ARCH=v4` on a Blackwell RTX PRO 4500 (`ladon28`; `ARCH=v3` on an
RTX A2000 for T0-T2).

| Test | Result |
| --- | --- |
| T0, T1 | 0 byte differences against the v1.3.1 baseline in LJ-table and LJ-table plus VMMC; 12/12 blocks accepted at `yuk_A=0`. |
| T2 | Host and CUDA sums agree (relative error 0 at printed precision); 40/40 whole-sweep and 240/240 sub-sweep rollbacks bit-exact. |
| T3 | All 18 comparisons within 2.04 combined standard errors (`n_block` 1, 2, 5: max 0.87, 0.87, 2.04; `lr_subsweeps` 1, 2, 4: max 0.47, 1.47, 0.45). Acceptance 0.945, 0.938, 0.930 for `n_block` 1, 2, 5 and 0.970, 0.962, 0.951 for 1, 2, 4 sub-sweeps. The `n_block=5` run is about 2 sigma below the reference in total energy and pressure (correlated). |
| T4 | Block counts as scheduled (8000 to 40); sd(dU) rises from 0.30 (1 sub-sweep) to 0.49 (4 sub-sweeps) and from 0.54 (1 sweep) to 1.08 (50 sweeps); unit actual acceptance. |

HMC and NpT with Yukawa are rejected at input.

### Results for swap / AVBMC / VMMC (2026-12-12, local RTX A2000, ARCH=v3)

- `controls_algos`: option off and `yuk_A=0` are byte-identical to v1.3.1 for swap, AVBMC and VMMC+swap (20/20 blocks accepted).
- `rollback_algos`: 1492 bit-exact rollbacks (swap 343, AVBMC 84, VMMC-only 140, VMMC 314, combined 611). The swap case keeps `Nmove=1` because swap-only with `Nmove=0` crashes already in v1.3.1 (pre-existing, unrelated to Option C).
- `ensemble_algos` (24 seeds, 500 eq + 3000 sweeps): swap, AVBMC, VMMC and combined agree with the tabulated-Yukawa reference within 3 sigma. A first 6-seed run gave f3 at 3.0-4.2 sigma, traced to a low fluctuation of the single shared reference; it disappeared with 24 seeds. VMMC-only (`Nmove=0`, 18 moves) deviated by 2.9-3.5 sigma (E/N, f4+), but its `yuk_A=0` control deviated by the same amount relative to plain MC. This was a statistical fluctuation, not an algorithm bias: in the v1.3.1 baseline binary (no Option C, same 36-particle system, T=0.85) 400 seeds per variant give E/N = -0.6648(7) for plain MC, -0.6652(7) for VMMC with `n_vmmc=1` and -0.6670(14) with `n_vmmc=5` (0.4 and 1.4 sigma from plain MC).
