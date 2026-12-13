# MC_CheckB2D

**Version 1.4.0** - GPU-accelerated Monte Carlo for two-dimensional particle systems in NVT and NpT. This port starts from MC_Checkerboard 2.9.2 and retains its CUDA Fortran checkerboard layout and three-coordinate file formats.

Particle centers move in the periodic xy plane. On input, all z coordinates must agree within `1e-6`. The input z bounds are ignored. The code recenters particles to exactly `z = 0` and uses z bounds `[-0.5, 0.5)` for every data file and trajectory. The internal scaled z coordinate is `0.5`. The cell grid is genuinely two-dimensional: one layer along z, eight neighbor cells per cell and four xy parity sets for the checkerboard.

The 2D models include hard disks (`HS`), truncated shifted Lennard-Jones (`LJ`), isotropic tabulated interactions (`TABLE`), and patchy particles with planar or full 3D orientations (`LJG`, `SSP`, and `SB`). Hybrid MC uses LAMMPS in 2D for `TABLE` with an NVE integrator and `fix enforce2d`. SSP rigid-body HMC is unsupported.

## Authors

- **Antonio Díaz-Pozuelo** - adiaz@iqf.csic.es
- **Enrique Lomba** - enrique.lomba@csic.es
- **Eva González Noya** - eva.noya@iqf.csic.es

Instituto de Química Física Blas Cabrera (IQF-CSIC)

**2D port:** November 2026

---

## Overview

This code implements a GPU-parallelized Monte Carlo simulation for systems of patchy particles with Lennard-Jones-Gauss (LJG) potential, Kern-Frenkel (K-F) and Lennard-Jones mixtures, as well as (possibly non-additive) Hard-Sphere (HS) mixtures. The implementation uses a checkerboard cell decomposition scheme [1] to enable conflict-free parallel Monte Carlo moves on GPU, achieving significant speedup compared to traditional CPU implementations.

### Lineage & Original CUDA-C Implementation

This codebase builds upon and expands the original GPU Monte Carlo simulation code written in CUDA-C by **Eva González Noya (E.G. Noya)**, available on GitHub:
- **Original Repository:** [https://github.com/evanoya/MC_GPU](https://github.com/evanoya/MC_GPU)

The foundational methodology, patchy interaction models, and GPU checkerboard algorithms were originally developed and applied in the following works:
1. **E. G. Noya, C. K. Wong, P. Llombart, and J. P. K. Doye**,  
   *"How to design an icosahedral quasicrystal through directional bonding"*,  
   *Nature*, **596**, 367–371 (2021).  
   DOI: [10.1038/s41586-021-03700-2](https://doi.org/10.1038/s41586-021-03700-2)

2. **E. G. Noya and J. P. K. Doye**,  
   *"A One-Component Patchy-Particle Icosahedral Quasicrystal"*,  
   *ACS Nano*, **19**(14), 13714–13722 (2025).  
   DOI: [10.1021/acsnano.4c14885](https://doi.org/10.1021/acsnano.4c14885)

3. **A. Kowaguchi, S. Mehta, J. P. K. Doye, and E. G. Noya**,  
   *"A patchy-particle three-dimensional octagonal quasicrystal"*,  
   *The Journal of Chemical Physics*, **163**(24), 244904 (2025).  
   DOI: [10.1063/5.0292922](https://doi.org/10.1063/5.0292922)

### Note

Lennard-Jones reduced units are used. Potentials are truncated and shifted at rangepp*sigma_ij (note that other codes use by default a single cutoff)

### Key Features

- **GPU Acceleration**: CUDA Fortran implementation with checkerboard parallelization [1]
- **Multiple Potentials**: Hard-sphere (HS, including non-additive mixtures), Lennard-Jones (LJ) mixtures, tabulated potentials (LAMMPS potential tables for isotropic n-component mixtures), and patchy (LJG / SSP / SB) models with two orientation modes
- **GPU-Accelerated Identity Swaps**: Massively parallel identity swap moves for multicomponent mixtures ($N_{\text{species}} \ge 2$, with trial species pairs chosen uniformly at random) across all potential models (Hard Spheres, Lennard-Jones/table, angular patchy, and site-site patchy) leveraging checkerboard cellular decomposition and long-range sublattice swaps [5]
- **Anisotropic Interactions**: Lennard-Jones core with angular or site-site patch interactions
- **Multiple Ensembles**: Supports both NVT (canonical) and NpT (isothermal-isobaric)
- **Aggregation Volume Bias MC (AVBMC)**: AVBMC-1 moves [3] with a fixed mixture of small-cluster and surface-biased proposals, exact forward/reverse selection factors, configurable Rosenbluth trials, and fixed-frequency scheduling
- **Virtual-Move MC (VMMC)**: Host pseudocluster translations and rotations with reverse-balanced links, independent of AVBMC
- **Flexible Particle Models**: Up to 7 patches per particle with customizable geometries
- **Adaptive MC Parameters**: Automatic adjustment of displacement parameters for optimal acceptance rates
- **Temperature Annealing**: Linear temperature ramping capability
- **Efficient Neighbor Lists**: Cell-based neighbor lists with periodic boundary conditions
- **Hybrid Monte Carlo (HMC)**: Integration of GPU MC moves with LAMMPS Molecular Dynamics (MD) rigid body segments [4]
- **Restart Capability**: Checkpoint and restart functionality for long simulations
- **NetCDF Trajectory Output**: Efficient binary format with integrated quaternions and metadata (~35× smaller than text files)

---

## System Requirements

### Hardware
- NVIDIA GPU with CUDA Compute Capability 3.0 or higher
- Minimum 2 GB GPU memory (larger systems require more)

### Software
- NVIDIA HPC SDK (formerly PGI compiler suite) with CUDA Fortran support
- CUDA Toolkit 10.0 or higher
- Linux operating system (tested on CentOS/RHEL and Ubuntu)
- NetCDF-Fortran library (optional, for netCDF trajectory output)

---

## Code Structure

### Main Directory: `./src/`

#### Core Modules
- `Definitions.cuf` - Module definitions (precision, configuration, potential, properties, cell structure)
- `Main.cuf` - Main program with MC loop and simulation control
- `mod_avbmc.cuf` - Aggregation Volume Bias MC (AVBMC) module with cluster-aware target/source selection and configurational bias
- `mod_vmmc.cuf` - Host virtual-move Monte Carlo with linked-cell neighbor search

#### Energy and Interactions
- `energy.cuf` - CPU energy calculation for verification
- `CB_system_energy_gpu.cuf` - GPU energy calculation wrapper
- `Subsweep_Energy_CUDA.cuf` - CUDA kernels for energy and MC moves

#### Checkerboard Implementation
- `InitializeCheckerboard.cuf` - Setup cell decomposition and neighbor lists
- `UpdateCheckerboard.cuf` - Rebuild cells after area changes
- `MCsweep_Checkerboard.cuf` - Perform MC sweeps over checkerboard sets
- `Shift_Cells.cuf` - Random cell boundary shifts to avoid artifacts

#### I/O and Utilities
- `Read_input_data_nml.cuf` - Read input parameters and configurations
- `Volume_move.cuf` - NpT area change moves
- `netcdf_trajectory.cuf` - NetCDF trajectory output module
- Various output routines for trajectories and properties

---

## Compilation

> For a comprehensive, step-by-step installation guide covering HPC module environments, LAMMPS compilation for HMC, Makefile customization, and troubleshooting, see [INSTALL.md](INSTALL.md).

### Prerequisites for NetCDF Support

If you want NetCDF trajectory output, load the NetCDF-Fortran module:

```bash
module load netCDF-Fortran  # or path to your netCDF installation
```

### Using the provided Makefile (check this file for environment variables that must be defined)

```bash
mkdir -p bin
cd src
make
```

The Makefile automatically includes NetCDF libraries if the proper environment variables are set.


### Manual Compilation

```bash
nvfortran -O3 -Mcuda=cc70 -o ../bin/MCCB-gpu *.cuf
```

Adjust `-Mcuda=cc70` to match your GPU architecture:
- Tesla V100: `cc70`
- Tesla P100: `cc60`
- RTX 3090: `cc86`
- A100: `cc80`

---

## Usage

### Input Files

The simulation requires two input files:

1. **`filename.nml`** - Simulation parameters (1st argument of mc_cpu.exe)
   - MC control (steps, moves, frequencies)
   - Temperature, pressure conditions
   - Potential model parameters
   - Particle type definitions
   - Patch geometries and interaction matrix

2. **`data.atoms`** - Initial configuration (Lammps compatible `atom_style ellipsoid`)
   - Number of particles
   - Box matrix (h tensor)
   - Particle positions and types
   - Particle shape and quaternions

### Trajectory Output Formats

Configure output format in `next_input.nml`:
- **`plain`** - Text format (`movie.xyz`, `trajectory.lammpstrj`)
- **`netcdf`** - Binary NetCDF format (`trajectory.nc`) - **Recommended** (35× smaller files)
- **`both`** - Generate both formats

```
Trajectory format (plain, netcdf, both)
netcdf
```

### Running a Simulation

```bash
# Run using the default GPU device (ID 0):
MCCB-gpu filename.nml

# Run using a specific GPU device (e.g., GPU 1):
MCCB-gpu filename.nml 1
```

### Example Input Structure

The runnable examples are [HS2D](examples/HS2D), [LJ2D](examples/LJ2D), and [TABLE2D](examples/TABLE2D). Each directory supplies `datos.nml` and a planar LAMMPS `data.atoms`. TABLE2D also supplies the shifted LJ table used by MC and LAMMPS. See [examples/README.md](examples/README.md) for commands.

### Output Files

**Trajectory Files** (format depends on `traj_format` selection):
- `movie.xyz` - Trajectory in XYZ format (if `plain` or `both`)
- `trajectory.nc` - NetCDF trajectory with coordinates, quaternions, cell data, and metadata (if `netcdf` or `both`)
- `trajectory.lammpstrj` - LAMMPS trajectory with coordinates, quaternions, cell data (if `plain` or `both`)

**Simulation Data**:
- `run-data.dat` - Time series of temperature, areal density, area, box edges, and energy per particle
- `data.restart` - Restart file configuration
- `input-restart.nml` - Restart input file with current parameters
- `clusevol_mc.dat` - Time evolution of clusters showing step, total clusters, maximum cluster size, total number of clustered particles, and percentage of clustered particles.
- `mclast_conf.lammpstrj` - Final full configuration output formatted in LAMMPS trajectory format for VMD visualization.
- `mclast_clconf.lammpstrj` - Final cluster configuration output formatted in LAMMPS trajectory format for VMD visualization.
- `mclast_brdconf.lammpstrj` - Final cluster border configuration based on geometric asymmetry criterion formatted in LAMMPS trajectory format.

**Standard output** reports reduced pressure, the energy per particle for soft potentials, move acceptance, the cell count, and timing at each `Nsave` interval. It reports areal density for NpT and prints production averages at the end.

---

## Simulation Parameters (in namelist)

### Particle Type Indexing Convention

- **LAMMPS Data Files (`data.atoms`, `data.restart`) & Trajectories**: Follow standard 1-based LAMMPS particle type indexing (`1` to `Npart_types`). When reading `data.atoms`, 1-based particle types are converted to internal 0-based types (`itype = ityp - 1`).
- **Main Codebase & Internal Arrays**: Internal memory (`itype`) uses 0-based indexing (`0` to `Npart_types - 1`), where LAMMPS Type 1 corresponds to internal Type 0.
- **Input Namelists (`cluster_types`)**: Supports both 0-based (`0` to `Npart_types - 1`) and 1-based LAMMPS indexing (`1` to `Npart_types`) for user convenience. For example, both `cluster_types = 0` and `cluster_types = 1` target the first species (minority center particles).

### Monte Carlo Control
- `istep_ini`, `istep_fin` - Initial and final step numbers
- `Neq` - Equilibration steps
- `Nmove` - Number of trial moves per particle executed in each MC sweep (step). A single call to `MCsweep()` processes 100% of particles across the four checkerboard sets; every particle is subjected to `Nmove` trial moves (translations for isotropic models, or `Nmove/2` translations + `Nmove/2` rotations for anisotropic patchy models).
- `Nsave`, `Ndump` - Output frequencies
- `Nrestart` - Restart file frequency
- `data_file` - Path to the initial configuration file in LAMMPS format (default: `data.atoms`)
- `ncluster` - Perform cluster analysis every `ncluster` steps (default: `0`, which disables clustering)
- `rcl` - Cutoff distance for clustering (default: `1.8`). For patchy particle models, `rcl` should be set to the patch-patch interaction cutoff distance (e.g. $R_{\text{cut}} \approx 0.337$) to correctly identify physically bonded networks.
- `minPts` - Minimum number of points including the particle itself for a core node in DBSCAN (default `2*ndim_phys+1 = 5`)
- `asym_threshold` - Geometric asymmetry parameter threshold (normalized net neighbor displacement vector magnitude) for identifying surface/border points of clusters (default: `0.5`)
- `cluster_types` - Integer array of up to 10 particle species to include in cluster analysis. Default is `-1` (unspecified). Accepts either 0-based (`0`) or 1-based (`1`) indexing for species selection (e.g., both `cluster_types = 0` and `cluster_types = 1` select the first species).

### Aggregation Volume Bias MC (AVBMC) Control

AVBMC-1 chooses one of two proposal kernels with fixed 50:50 probability.
The small-cluster kernel favors targets in connected components of size 2
through `cluster_threshold`; the surface kernel favors targets in larger
components whose geometric asymmetry exceeds `asym_threshold`. The same
geometry favors isolated source particles for IN moves and small-cluster or
surface source particles for OUT moves. Every eligible particle retains unit
baseline weight; a favored particle has weight 5. Thus every proposal has a
possible reverse even when cluster labels change. The default crossover size
is `2*minPts` (10 with the default `minPts=5`). Connected components use `rcl`
and `cluster_types`. DBSCAN reporting uses the same planar neighbor geometry. The
asymmetry is the magnitude of the mean of the unit xy vectors to the
neighbors, so it ranges from 0 for a balanced neighborhood to 1 for a fully
aligned one. `asym_threshold` (default 0.5), the crossover size, and
`bound_min_neighbors` (default 1) are tunable heuristics. When the clustering
cutoff exceeds the simulation cell width, the analysis uses a full xy
distance search to include particles beyond the adjacent cells.

After target selection, the code chooses an IN move with probability
`avbmc_p_in` or an OUT move otherwise.
For the chosen target, it counts eligible movable particles inside and outside
a minimum-image disk of radius `avbmc_rbind` (default `1.5*rangepp`).
Every attempt uses `avbmc_k_trials` trials in the destination area and the old
state plus `K-1` trials in the source area. Patchy trials draw a uniform planar
angle by default or a uniform 3D quaternion with `orient_3d=.true.`. The full host pair energy includes the core and patch interactions.

Let `T_X(t)` be the normalized target-selection probability and `S_X(j)`
the normalized source-selection probability for the chosen kernel and
direction in the current state; `T_Y(t)` and `S_Y(j)` denote their reverse
counterparts after the trial move. The acceptance factors are:

- IN: `(1-p_in)/p_in * V_in/V_out * T_Y(t)/T_X(t) * S_Y,out(j)/S_X,in(j) * Wnew/Wold`
- OUT: `p_in/(1-p_in) * V_out/V_in * T_Y(t)/T_X(t) * S_Y,in(j)/S_X,out(j) * Wnew/Wold`

Setting the geometry bias to zero reduces the selection probabilities to
uniform in/out counts and recovers the usual AVBMC-1 formulas. The code
updates its proposal graph after every accepted move and evaluates the
hypothetical reverse graph for each trial before acceptance.

`avbmc_target_types` and `avbmc_move_types` use 1-based input type IDs
and default to all particle types.
`avbmc_p_in` defaults to 0.5; `avbmc_k_trials` to 10;
`avbmc_max_trials` to 50; and `avbmc_rbind <= 0` selects the default radius.
The radius must be less than half each box length. Moves run every `ncluster`
sweeps, independent of cluster state. A current cluster graph is built at
each invocation. Legacy `n_avbmc` and `ncluster_init` keys remain accepted
but do not change the move frequency.
`P_AV_in` and `P_AV_out` report separate acceptance fractions.

**Previous AVBMC results are biased toward aggregation.** The former code
inverted proposal volume/count factors and used configuration-dependent
DBSCAN lists without updating them for reverse moves. This affects results in
`test_cases/sb_avbmc_50_50*` and
`test_cases/ssp_avbmc_clusters_benchmark`, and any other run made with AVBMC
before this fix. See `test_cases/avbmc_detailed_balance` for independent
statistical checks.

### Virtual-move Monte Carlo

VMMC proposes rigid translations and rotations of pseudoclusters on the CPU.
It works with LJ, TABLE, LJG and SSP in NVT and NpT. Each batch starts from the
current checkerboard configuration and rebuilds the checkerboard if a move
is accepted. AVBMC can run in the same simulation. Use VMMC when bonded
groups need to diffuse together and AVBMC when particle attachment and
detachment need more proposals. `Nmove=0` with `vmmc=.true.` gives
VMMC-only sampling when AVBMC, swaps, area moves and HMC are off.

Set these keys in `&Control_Params`. They are written to `input-restart.nml`
when VMMC is enabled.

| Key | Default | Meaning |
| --- | --- | --- |
| `vmmc` | `.false.` | Enable host pseudocluster moves |
| `n_vmmc` | 10 | Positive interval in MC sweeps between batches |
| `vmmc_nmoves` | 0 | Attempts per batch. Zero uses the number of particles |
| `vmmc_dmax` | 0.2 | Positive translation disk radius in simulation length units |
| `vmmc_rotmax` | 0.3 | Maximum rotation angle in radians, in the interval (0, π] |
| `vmmc_alpha` | 1.0 | Exponent of the pseudocluster size cap, P(cap ≥ n) = n^(−α), in [0, 1]. 1 is standard VMMC (1/n damping); 0 removes the cap (only moves of the whole system are rejected). The cap is drawn independently of the configuration and applied identically to the reverse move, so detailed balance holds for any α. Experimental for α < 1: α = 1 is fully validated; α = 0.5 and 0 pass the LJ4 strong-binding sampling test against plain MC (see `patches/vmmc_alpha_validation.md`) |

The seed is uniform over particles. Translations are uniform over the disk
and rotations are uniform over the symmetric angle interval about the seed.
Each map has probability 1/2. Both widths are fixed throughout the run.
Rotations left-multiply each orientation by the same z-axis quaternion,
including with `orient_3d`. These z-axis maps preserve particle tilt, so
use ordinary quaternion rotations or AVBMC to sample tilt in confined SO(3)
runs. The seed-centered lift for rotations is restricted
to a disk of radius half the shortest xy edge minus half the maximum
interaction range, with a rounding margin. This disk is invariant under
the move and keeps the interaction image of every internal pair consistent.
Translations wrap by the usual xy periodic boundaries.

The algorithm uses the corrected pre-link and reverse-link procedure of
Whitelam, Feng, Hagan and Geissler, *Soft Matter* **5**, 1251–1262 (2009),
Appendix A. For an interacting old pair, a pre-link forms with
$p_f=\max(0,1-e^{-\beta(u_{\rm virtual}-u_{\rm old})})$.
It becomes a full link with probability $\min(1,p_r/p_f)$, where $p_r$ uses
the inverse virtual move of the first particle from the state in which
both particles have moved. A pre-link that fails the second test is
frustrated. The move is rejected if any frustrated link still crosses the
completed pseudocluster boundary. The same cutoff is used in each
direction. Cluster sizes must be strictly below $\lceil1/\xi\rceil$ and
below the total particle count, with $\xi$ uniform on (0,1). The strict
cutoff gives survival probability $1/n_C$ for an otherwise eligible
cluster of size $n_C$. The additional damping factor is $D(C)=1$.
[Corrected algorithm, Appendix A](https://arxiv.org/abs/0806.3903)

The implementation evaluates Eq. (15) in its reduced log form. For each
cluster–environment pair let $\Delta=u_\nu-u_\mu$ and let $I_\mu,I_\nu$
indicate nonzero pair energy in each state. Internal full and failed
links cancel because their probabilities are $\min(p_f,p_r)$ and
$1-\min(p_f,p_r)$ in both directions. After excluding frustrated
exterior links, every exterior trial must fail outright. The reverse
virtual move of an exterior pair restores its old energy, so the
forward and reverse log failure probabilities are
$-\beta I_\mu\max(\Delta,0)$ and $-\beta I_\nu\max(-\Delta,0)$.
The log acceptance ratio is

$$
\log R=-\beta\sum_{i\in C,j\notin C}
\left[\Delta - I_\mu \max(\Delta,0) + I_\nu\max(-\Delta,0)\right].
$$

Acceptance is $\min(1,R)$ after the cutoff, frustration and overlap checks.
For two interacting endpoints the bracket vanishes. Entering positive
energy from zero contributes a Boltzmann penalty, including for the
finite WCA core. Leaving positive energy for zero gives the reciprocal.
Crossing from zero into attraction or from attraction into zero cancels
with the outright-failure ratio. This gives the positive-energy
crossover product in Eq. (17). See Whitelam and Geissler, *J. Chem. Phys.*
**127**, 154101 (2007), for the original move maps and cutoff.
[Original VMMC study](https://arxiv.org/abs/cond-mat/0508100)

The log prints cumulative attempts, acceptance, mean and maximum
attempted size, cutoff and frustrated rejections, host batch CPU time,
and a final attempted and accepted size histogram. Cutoff-rejected
attempts contribute their size at early termination. With `Ecpu_check`,
the code compares the incrementally updated host energy to the full GPU
energy after the checkerboard rebuild.

The [Palaia–Šarić example](examples/PALAIA2D_VMMC/README.md) provides one
four-patch binary SSP configuration and inputs for plain MC, AVBMC, VMMC
and both methods. The [VMMC acceptance cases](test_cases/vmmc/README.md)
include static energy, canonical sampling and coarsening measurements.

**Validation and limits.** In the GPU acceptance suite (`test_cases/vmmc/`)
VMMC-only, MC+VMMC and MC+AVBMC+VMMC reproduce plain MC (energy, pressure,
cluster-size and structure histograms within three standard errors) for
two- to four-particle SSP and LJ systems (including exact two-particle quadrature
and strong binding with pseudoclusters larger than two), a tabulated shifted LJ and
a 128-particle SSP mixture. Pairs are considered interacting when their pair energy
is not exactly zero, so tabulated potentials with exactly-zero stretches inside the
range, or very large energy steps, are not covered. The host random number
generator is seeded from `seed`, so replicas with different seeds are independent.
Speed-ups depend on the state point. In the 800-particle binary SSP benchmark
(bond depth 8 kT, valence 4, 500,000 sweeps, two seeds) the largest bond component
reaches half the system after 276,000 / 160,000 sweeps with MC+VMMC and 314,000 /
201,000 with MC+AVBMC+VMMC, whereas plain MC and MC+AVBMC never get there
(largest fraction below 0.10 at the end). VMMC therefore speeds up coalescence by at
least 1.8-3.1x in sweeps and 1.6-2.9x in wall time (lower bounds, since plain MC
did not coalesce within the run); the host VMMC costs about 8-13% extra wall time.
See `test_cases/vmmc/README.md`.

### Identity Swap Moves (Multicomponent Mixtures)
- `swap_moves` - Enable GPU-accelerated identity swap moves (`.true.` / `.false.`, default: `.false.`). Supported for multicomponent mixtures ($N_{\text{part\_types}} \ge 2$) across all interaction potentials: Hard Spheres (`HS`), Lennard-Jones (`LJ`), Tabulated potentials (`TABLE`), Angular Patchy (`LJG`), and Site-Site Patchy (`SSP`). In multicomponent systems ($N_{\text{species}} > 2$), the two distinct species involved in each swap attempt are chosen uniformly at random.
  > **Note / Consistency Requirement:** Identity swap moves require at least two species (`Npart_types >= 2`). Setting `swap_moves = .true.` with $N_{\text{part\_types}} < 2$ will trigger an immediate fatal error and cleanly terminate the simulation during input initialization.
- `Nswap` - Number of swap sub-passes executed per swap step (default: `1`). Each sub-pass visits the four sets for intra-cell swaps and again for cross-cell swaps.
- `Nswapf` - Frequency (in MC sweeps) of identity swap moves (default: `1`, i.e., swap moves attempted every sweep when `swap_moves = .true.`).
- **Adaptive Swap Throttling**: When active, the main simulation controller monitors the rolling swap acceptance rate ($P_{\text{swap}}$). If $P_{\text{swap}}$ drops below $0.00005$ due to high-density compositional jamming, `Nswapf` is automatically throttled to `100` sweeps (saving GPU compute time) and automatically restored to `1` if $P_{\text{swap}}$ recovers.

### Hybrid Monte Carlo (HMC) & LAMMPS Moves
- `lammps` - Master logical switch in `&Control_Params` to enable hybrid Monte Carlo moves driven by in-memory LAMMPS molecular dynamics (`.true.` / `.false.`, default: `.false.`).
LAMMPS HMC supports `model = 'TABLE'`. It samples two independent Maxwell velocity components per particle at unit mass, keeps `vz = 0`, and uses the full change in potential and kinetic energy for the Metropolis test.

#### The `&Lammps_Params` Namelist
Internal LAMMPS molecular dynamics parameters can be optionally configured via the dedicated `&Lammps_Params` namelist block:
```fortran
&Lammps_Params
  timestep          = 0.001,      ! Integration timestep for MD trajectory segments (alias: tstep_hmc, default: 0.0025)
  Nmd               = 50,         ! Number of MD steps executed per HMC trajectory (alias: Nmd_hmc, default: 50)
  hmc_freq          = 10,         ! Cadence (in MC sweeps) of HMC trial moves (alias: Nmc_hmc, default: 10)
  neigh_skin        = 0.3,        ! LAMMPS neighbor list skin distance in real units (default: 0.3)
  thermo_freq       = 0,          ! Frequency of LAMMPS internal thermodynamic logging (0 = disabled, default: 0)
  use_gpu           = .true.,     ! Accelerate LAMMPS MD via GPU package (-pk gpu 1) (.true. / .false., default: .true.)
  gpu_id            = -1,         ! Specific GPU device index (-1 = inherit MC_Checkerboard device ID, default: -1)
  table_lammps      = .true.,     ! Force tabulated force representation in LAMMPS (default: .true. for TABLE)
  table_file_lammps = 'pot'       ! Prefix/filename for LAMMPS potential tables (defaults to table_file_mc if empty)
/
```
All parameters are optional and have hard-coded defaults. In restart checkpoints (`input-restart.nml`), the active `&Lammps_Params` block is automatically preserved alongside `lammps = T` in `&Control_Params`.

### Option C long-range Yukawa correction

Add the optional `&LongRange_Params` namelist to an NVT run. The Yukawa
potential applies between particle centres in the periodic xy plane, including
when `orient_3d` is enabled. Both centres must belong to selected species.
Species indices are zero-based.

```fortran
&LongRange_Params
  long_range = .true.
  n_block = 5
  yuk_A = 2.1295
  yuk_kappa = 0.05612
  yuk_rc = 6.0
  yuk_types = 0
/
```

| Parameter | Default | Meaning |
| --- | --- | --- |
| `long_range` | `.false.` | Enable the corrector and write its parameters to restart input. |
| `lr_mode` | `'correct'` | Use `'correct'` for Metropolis decisions or `'measure'` to keep every proposal and log its energy change. |
| `n_block` | `1` | Whole checkerboard sweeps per block. Output, equilibration, and separately scheduled move batches can shorten a block. |
| `lr_subsweeps` | `0` | Use whole sweeps at zero. With nonzero amplitude, `1`, `2`, or `4` overrides `n_block` and gives `4/k` blocks of `k` GPU sub-sweeps in each checkerboard iteration. |
| `yuk_A` | `0` | Amplitude in `U/kT`. Zero preserves the original RNG and move schedule. |
| `yuk_kappa` | `0` | Nonnegative screening parameter in inverse reduced length units. |
| `yuk_rc` | `6` | Positive cutoff in reduced length units. For nonzero amplitude it must be at most half the shorter xy edge. |
| `yuk_types` | `10*-1` | Select all species by default, or list the zero-based species to include. |
| `lr_check` | `.false.` | Compare host and GPU Yukawa sums and verify bit-exact rollback after rejection. |

For a minimum-image xy separation `r < yuk_rc`, the reduced energy is
`T*yuk_A*(exp(-yuk_kappa*r)/r - exp(-yuk_kappa*yuk_rc)/yuk_rc)`.
The energy is zero at and beyond the cutoff. The thermodynamic averages and
`LR sample` lines include the Yukawa energy and its virial contribution
`W_yukawa/(2*area)`. Each sample line gives the step, total energy per particle,
Yukawa energy per particle, and pressure. NetCDF per-atom energies and frame
pressures, and checkpoint drift diagnostics, use the short-range calculation.

Scheduled swap, AVBMC, and VMMC batches each receive their own Yukawa decision.
An uphill change is accepted in `correct` mode with probability
`exp(-delta_U/T)`. Periodic and final reports give the actual acceptance rate,
proposal mean and variance, mean Metropolis probability and
`exp(-Var(delta_U/T)/2)`. Displacement tuning and swap-frequency adaptation
are confined to equilibration when the Yukawa amplitude is nonzero.

NpT with `long_range` enabled and HMC with nonzero Yukawa are unsupported.
See [Option C validation](test_cases/longrange_option_c/README.md) for the
proposal construction and T0–T4 commands.

### Thermodynamic Parameters
- `temp0`, `temp1` - Initial and final reduced temperatures, $k_BT/\epsilon$
- `pres` - Reduced 2D pressure $P\sigma^2/\epsilon$. For hard disks at the default $k_BT=1$, its numerical value is $\beta P\sigma^2$.
- `npt` - Enable NpT ensemble (`.true.` / `.false.`, default: `.false.`)
- `Nvolf` - Interval in sweeps between NpT area proposals (default `1`)

### MC Displacement Parameters
- `hmax` - Maximum translation distance
- `omax` - Planar patchy trials draw an angle uniformly from
  $[-\mathrm{omax}, \mathrm{omax}]$ about z, with `omax` in radians from 0
  to $\pi$. With `orient_3d=.true.`, `omax` is the dimensionless amplitude of
  a quaternion perturbation, from 0 to 0.5. The default is 0.5 in either mode.
  With `displ_update`, patchy translations and rotations are tuned during
  equilibration and proposal widths are fixed during production.
- `iscale = 0` or `1` - Square xy box with symmetric area proposals. `vmax(0)` is the full proposal width in area units.
- `iscale = 2` - Independent proposals for Lx and Ly. `vmax(0:1)` are the full proposal widths in length units.
- `vmax(2)` is ignored. In all modes $A=L_xL_y$, $\rho=N/A$, and the Metropolis log ratio is $-\beta(\Delta U+P\Delta A)+N\ln(A'/A)$.
- `displ_update` - Enable adaptive adjustment

### Potential Model
- **HS (Hard Sphere)**: Isotropic, athermal potential for hard-sphere fluids and **mixtures (not necessarily additive)**. Only the pair diameters `sigma_ij` are read (a full `Npart_types x Npart_types` matrix); there is **no epsilon matrix and temperature is not required** as input. Two particles overlap (forbidden configuration) when their center-center distance is below `sigma_ij`, otherwise the energy is zero. The Metropolis test reduces to a pure overlap test (a translation is accepted iff it creates no overlap). Because the mixture may be non-additive, `sigma_ij` can differ from `(sigma_ii + sigma_jj)/2` and is taken verbatim from the matrix. The contact distance `sigma_ij` also sets the checkerboard cell size, so no `rangepp` is needed.

#### Mathematical Formulation of HS
For the center-center distance $r$ between particles of types $i$ and $j$ with pair diameter $\sigma_{ij}$:
$$V_{ij}(r) = \begin{cases} \infty & r < \sigma_{ij} \\ 0 & r \ge \sigma_{ij} \end{cases}$$
The potential is athermal, so the temperature never enters the Metropolis acceptance in the NVT ensemble; a trial move is accepted if and only if it produces no overlap. For **non-additive** mixtures the cross diameter is independent, $\sigma_{ij} \ne \tfrac{1}{2}(\sigma_{ii}+\sigma_{jj})$, and is read directly from the `--- HS SIGMA MATRIX ---`.

#### Virial Pressure Calculation (All Interaction Potentials)

For all simulated systems (both isotropic simple fluids and anisotropic patchy particles), the exact thermodynamic virial pressure conjugate to area in Monte Carlo NpT simulations ($P = -\partial F/\partial A = (Nk_BT + W/2)/A$) is computed and monitored:

1. **Lennard-Jones (`model = 'LJ'`, `pot_int = 0`)**:
   Smooth continuous pairwise forces are calculated analytically:
   $$w(r) = -r \frac{dV}{dr} = 24\epsilon \left[ 2\left(\frac{\sigma}{r}\right)^{12} - \left(\frac{\sigma}{r}\right)^6 \right], \quad F(r) = \frac{w(r)}{r}$$
   The total scalar virial $W = \sum_{i < j} r_{ij} F(r_{ij})$ is evaluated across all checkerboard cell sets using the dedicated GPU kernel `virialGPU_LJ`. The thermodynamic virial pressure is then given by:
   $$P_{\text{virial}} = \frac{N k_B T + W/2}{A}$$

2. **Tabulated Potentials (`model = 'TABLE'`, `pot_int = 0`)**:
   Pairwise forces $F(r) = -dV/dr$ are parsed from column 4 of LAMMPS table files (`table_F`) and evaluated via Catmull-Rom cubic spline interpolation. The pairwise virial is $w(r) = r \cdot F(r)$, and the total virial is accumulated with GPU acceleration via `virialGPU_LJ`.

3. **Hard Spheres (`model = 'HS'`, `pot_int = -1`)**:
   Because hard-sphere forces are impulsive, there is no smooth pairwise virial to sum. Instead the code uses the exact Lebowitz-Percus contact theorem for a multicomponent hard-sphere mixture:
   $$P = \rho T + \frac{\pi}{2} T \sum_{a,b} \rho_a \rho_b\, \sigma_{ab}^2\, g_{ab}(\sigma_{ab}^+)$$
   where $\rho_a = N_a/A$ is the partial number density of species $a$ and $g_{ab}(\sigma_{ab}^+)$ is the contact value of the pair correlation function for species pair $(a,b)$.
   To achieve maximum precision even at high packing densities near the equation of state divergence, the Virial calculation combines two advanced schemes:
   - **Fine Shell Resolution & Log-Linear Contact Fit**: Pair separations are histogrammed into 10 fine shells of width $\delta_{ab} = 0.0025\,\sigma_{ab}$ right at contact ($r \in [\sigma_{ab},\, 1.025\,\sigma_{ab})$). The contact value $g_{ab}(\sigma_{ab}^+)$ is obtained via a Log-Linear least-squares fit ($\ln g(r) = a + b(r - \sigma_{ab})$), matching the physical exponential decay of pair correlations near contact.
   - Each histogram bin uses the annulus area $\pi(r_{out}^2-r_{in}^2)$. NpT averages weight each count by $1/A$ and average the ideal term over $N/A$. For a monodisperse system, $Z=\beta P/\rho=1+2\eta g(\sigma^+)$ with $\eta=\pi\rho\sigma^2/4$.

4. **Angular Patchy Interactions (`model = 'LJG'`, `pot_int = 1`)**:
   Under virtual center-of-mass scaling $\mathbf{R}_{ij} \to \lambda \mathbf{R}_{ij}$ with fixed molecular orientations (rigid bodies), the center-of-mass direction $\hat{\mathbf{R}}_{ij} = \mathbf{R}_{ij}/r_{ij}$ and inter-patch directional/torsional angles $\Omega_1, \Omega_2, \theta_{\text{tor}}$ are scale-invariant ($\partial \Phi / \partial \lambda = 0$). The molecular virial is derived analytically:
   $$w_{\text{LJG}}(r) = -\left.\frac{dU_{ij}}{d\lambda}\right|_{\lambda=1} = w_{\text{LJ}}(r)\left[ F_{XI}(r) + \Phi F_X(r) \right] - r V_{\text{rad}}(r) (\Phi - 1) \frac{a}{2\cosh^2(a(r - x_{\text{op}}))}$$
   where $\Phi = Vangtor\_max$ is the maximum patch-patch angular factor, $F_X(r) = \frac{1}{2}[1 + \tanh(a(r - x_{\text{op}}))]$, and $w_{\text{LJ}}(r) = -r dV_{\text{rad}}/dr$. Evaluated on GPU via `virialGPU_angular`.

5. **Site-Site Continuous Patchy Interactions (`model = 'SSP'`, `pot_int = 2`; `model = 'SB'`, `pot_int = 3`)**:
   For rigid patchy particles with off-center attractive interaction sites, the molecular virial conjugate to area scaling is:
   $$W = \sum_{i < j} \mathbf{R}_{ij} \cdot \mathbf{f}_{ij}^{\text{CM}} = \sum_{i < j} \left( w_{\text{core}}(r_{ij}) + \sum_{\alpha \in i} \sum_{\beta \in j} F_{\text{patch}}(d_{\alpha\beta}) \frac{\mathbf{R}_{ij} \cdot \mathbf{d}_{\alpha\beta}}{d_{\alpha\beta}} \right)$$
   where $\mathbf{d}_{\alpha\beta} = \mathbf{R}_{ij} + \mathbf{p}_{j,\beta} - \mathbf{p}_{i,\alpha}$, $F_{\text{patch}}(d) = -dV_{\text{patch}}/dd$, and $w_{\text{core}}(r) = -r dV_{\text{core}}/dr$ (WCA + tail for SSP, PHS for SB). Evaluated on GPU via `virialGPU_sitesite`.

   LAMMPS forms the pair virial with the site separation $\mathbf{d}_{\alpha\beta}$ and includes the rigid-body constraint virial in its full MD pressure. In equilibrium the constraint contribution cancels the patch offsets in the pair virial and the rotational kinetic pressure. The resulting pressure uses the molecular center separation and the translational ideal term $\rho T$.

#### GPU Checkerboard Identity Swaps (Multicomponent Mixtures, All Potentials)

In dense multicomponent fluid mixtures ($N_{\text{species}} \ge 2$), traditional single-particle translation moves frequently encounter severe sampling bottlenecks caused by local steric cages (compositional jamming), resulting in sluggish structural relaxation and slow convergence. Identity swap moves ($S_A \leftrightarrow S_B$) [5] overcome this barrier by exchanging particle species identities without displacing atomic center-of-mass positions, dramatically accelerating phase space exploration and thermodynamic equilibration. For mixtures with more than two species ($N_{\text{species}} > 2$), two distinct species $S_A$ and $S_B$ are selected uniformly at random for each trial swap.

**Supported Potential Models:**
- **Hard Spheres (`HS`)**: Overlap rejection test with athermal detailed balance.
- **Lennard-Jones & Tabular (`LJ`, `TABLE`)**: Smooth continuous isotropic pairwise energy difference $\Delta E$ evaluated across neighbor cells.
- **Angular Patchy (`LJG`, `pot_int = 1`)**: Patch-patch angular modulation with orientation matrices reconstructed from quaternions. Mutual pair interactions and all neighbor patch orientations are evaluated before and after the identity swap.
- **Site-Site Patchy (`SSP`, `pot_int = 2`)**: Direct site-site distance evaluations using rotated patch coordinate offsets and radial cutoff factors.

**Checkerboard Parallelization Strategy:**
1. **Intra-Cell Identity Swaps (`subsweep_HS_swap`, `subsweep_LJ_swap`, `subsweep_angular_swap`, `subsweep_sitesite_swap`)**:
   - In each of the four checkerboard sets, all active cells are separated by $\ge 1$ buffer cell from each other, ensuring completely conflict-free parallel execution.
   - For every active cell containing at least two particles, two distinct species $(S_A, S_B)$ are selected at random. If particles of both species are present ($n_A \ge 1$ and $n_B \ge 1$), a candidate pair $(a \in S_A, b \in S_B)$ is chosen uniformly.
   - GPU warp threads concurrently test the central cell and all eight neighboring cells for energy change $\Delta E = E_{\text{new}} - E_{\text{old}}$ (or hard-core overlaps under HS).
   - Because orientations differ between particles $a$ and $b$, their mutual pair interaction $u(a, b)$ is evaluated both before and after the swap:
     $$\Delta E_{ab} = u(a_{\text{new}}, b_{\text{new}}) - u(a_{\text{old}}, b_{\text{old}})$$
   - The move is accepted according to the Metropolis-Hastings criterion:
     $$\alpha = \min\left(1, e^{-\beta\,\Delta E}\right)$$
     (since intra-cell swaps preserve local species numbers $n_A$ and $n_B$, the Hastings ratio is unity).
2. **Long-Range Cross-Cell Identity Swaps (`subsweep_HS_cross_swap`, `subsweep_LJ_cross_swap`, `subsweep_angular_cross_swap`, `subsweep_sitesite_cross_swap`)**:
   - Pairs stay in the same xy parity set and are visited once. For each axis the pairing uses a half-box translation when the number of cells in that parity is even and reflection of the parity indices when it is odd.
   - Active cells are separated by at least two cell indices along an in-plane axis. Their neighborhoods can share read-only buffer cells.
   - A symmetric coin toss selects swap direction ($S_A \to S_B$ in cell 1 and $S_B \to S_A$ in cell 2, or vice versa) to ensure microscopic reversibility.
   - Acceptance satisfies exact detailed balance via the Hastings factor and Boltzmann weight:
     $$\alpha = \min\left(1, \frac{n_{A,1}\, n_{B,2}}{(n_{B,1} + 1)(n_{A,2} + 1)}\, e^{-\beta\,\Delta E}\right)$$
3. **Energy Accumulation & Detailed Balance**:
   - Running simulation energy `En_tot` is updated on the host and GPU directly from the accepted kernel energy differences ($\Delta E$), maintaining strict energy conservation without drift.
   - Preserves exact global species stoichiometry ($\sum N_s = \text{const}$).
   - Achieves sustained throughputs of $\sim 400,000\text{--}500,000$ swap attempts/second on modern GPUs with near-zero computational overhead.

#### Mathematical Formulation of LJ
For distance $r$:
$$V(r) = 4\epsilon \left[ \left(\frac{\sigma}{r}\right)^{12} - \left(\frac{\sigma}{r}\right)^6 - \text{shift\_offset} \right]$$
Where $\text{shift\_offset} = (\sigma/r_{\text{cutoff}})^{12} - (\sigma/r_{\text{cutoff}})^6$ shifts the potential to exactly $0.0$ at the cutoff $r_{\text{cutoff}} = rangepp \cdot \sigma$.

#### Mathematical Formulation of Tabulated Potentials (`TABLE`)
For general multicomponent mixtures interacting via custom or non-analytic pairwise potentials (such as Mie, Yukawa, EXP6, DPD, or numerical effective potentials generated by coarse-graining or LAMMPS `pair_write`), the code natively supports LAMMPS tabulated potential files:
$$V_{ij}(r) = \begin{cases}
V_{ij}(r_{\min}) & r < r_{\min} \\
\mathcal{S}_3\big( \{r_k, V_{ij,k}\}_{k=1}^N \big)(r) & r_{\min} \le r < r_{\max} \\
0 & r \ge r_{\max}
\end{cases}$$
Where $\mathcal{S}_3$ denotes a 4-point cubic Catmull-Rom spline interpolation evaluated directly on the GPU in constant device memory:
$$V(r) = \left(-\frac{1}{2}y_0 + \frac{3}{2}y_1 - \frac{3}{2}y_2 + \frac{1}{2}y_3\right) \xi^3 + \left(y_0 - \frac{5}{2}y_1 + 2y_2 - \frac{1}{2}y_3\right) \xi^2 + \left(-\frac{1}{2}y_0 + \frac{1}{2}y_2\right) \xi + y_1$$
Here $\xi = \text{idx\_real} - \lfloor\text{idx\_real}\rfloor$ is the fractional coordinate within the grid interval.

- **Grid Spacings**:
  - **`RSQ` Style**: Grid points are uniformly spaced in $r^2$ from $r_{\min}^2$ to $r_{\max}^2$ (standard output of LAMMPS `pair_write ... rsq ...` for optimal computational performance). Lookup index is:
    $$\text{idx\_real} = (r^2 - r_{\min}^2) \cdot \frac{N - 1}{r_{\max}^2 - r_{\min}^2}$$
  - **`R` Style**: Linear radial grid spacing:
    $$\text{idx\_real} = (r - r_{\min}) \cdot \frac{N - 1}{r_{\max} - r_{\min}}$$
- **Configuration in `datos.nml`**:
  ```fortran
  &Potential_Params
    model         = 'TABLE',   ! Selects tabulated potential mode
    table_mc      = .true.,    ! Enables MC table potential evaluations
    table_file_mc = 'pot'      ! File prefix (pot11.dat, pot12.dat, pot22.dat) or combined file
  /
  ```
- **Flexible File Discovery**: The loader automatically recognizes separate pairwise files with prefix `table_file_mc` (e.g. `pot11.dat`, `pot12.dat`, `pot22.dat` or `mie11.dat`), case-insensitive keywords (e.g. `mie11`, `POT11`, `1_1`), as well as single unified table files containing all pair sections.
- **Dynamic Interaction Range**: The cutoff for each pair $(i, j)$ is dynamically assigned from the table header $r_{\max}$, automatically establishing the checkerboard cell decomposition and interaction matrices without requiring manual `rangepp` or `sigma_LJ` definitions.

#### Planar patch geometry

With the default `orient_3d=.false.`, LJG, SSP, and SB particles have a single orientation angle $\theta$ about the z
axis. The input keeps the four quaternion columns, in the order
$(\cos(\theta/2), 0, 0, \sin(\theta/2))$. Input quaternions must be finite and
nonzero. After normalization, each of the two transverse components must
have magnitude strictly below `1e-4`. The reader zeros these components and
renormalizes the remaining pair.

Each patch vector must have a nonzero xy projection and `abs(z) < 1e-6`.
The reader normalizes the xy direction and sets its z component to zero.
The planar reader rejects torsions and out-of-plane torsion reference vectors.

#### Confined 3D orientations (orient_3d)

Set `orient_3d=.true.` in `&Potential_Params` for LJG, SSP, or SB with
freely rotating particles whose centers are restricted to the xy plane.
The pair interaction uses the full 3D patch and reference vectors, with
$R_{ij,z}=0$ for the center separation. SSP and SB site separations can have
a nonzero z component. This models confinement of the centers, while the
sites can extend beyond the geometric slab used for I/O. The area, the
two-dimensional checkerboard, and disk-shaped AVBMC trial regions apply in
both modes.

Supply finite nonzero quaternions as `(w,x,y,z)`. The reader normalizes
them. Patch vectors may point in any direction and are normalized on input.
A rotation trial adds `omax` times an independent uniform unit quaternion to
the current quaternion and renormalizes the result. The trial law is
symmetric since the proposal density depends only on the dot product of
the old and new unit quaternions. AVBMC draws a uniform SO(3) orientation.
`input-restart.nml` records the orientation mode and torsion parameters.

Enable LJG torsions with `Bool_tor=1` and a positive `sigma_tor_jon` in radians.
Append the reference vector, the integer angle count, and the allowed angles
in radians to the patch record. The layout is `3F12.8,3F12.8,3X,I3`,
followed by one `F12.6` field per angle on the same line. An omitted or zero
count gives an untwisted patch. Active records require a finite nonzero
reference vector nonparallel to the patch axis and allow up to six angles.
As in the 3D implementation, LJG pairs involving a species with zero or one
patch use the isotropic LJ branch. HMC through LAMMPS remains available for
`TABLE` only.

Both modes report the area pressure $P=\rho T+W/(2A)$ with
$W=\sum_{i<j}\mathbf R_{ij}\cdot\mathbf F_{ij}$, where $\mathbf F_{ij}$
is the net molecular pair force using the same center-separation convention.
An infinitesimal xy dilation scales center separations with the
orientations and site offsets held fixed. LJG angular and torsional factors
are invariant under this dilation. SSP and SB use the full site force
projected against the center separation in the molecular virial.

#### Mathematical Formulation of LJG
For colloid distance $r$:
$$E_{ij}(r, \Omega_i, \Omega_j) = V_{\text{LJ}}(r) \cdot \left[ F^-(r) + V_{\text{ang,tor}}^{\max}(\Omega_i, \Omega_j) F^+(r) \right]$$
Where:
1. **Lennard-Jones Potential**:
   $$V_{\text{LJ}}(r) = 4\epsilon \left[ \left(\frac{\sigma}{r}\right)^{12} - \left(\frac{\sigma}{r}\right)^6 - \text{shift\_offset} \right]$$
2. **Radial Switch Functions**:
   $$F^-(r) = \frac{1 - \tanh[a(r - \sigma_{op})]}{2}$$
   $$F^+(r) = \frac{1 + \tanh[a(r - \sigma_{op})]}{2}$$
   Here, $\sigma_{op} = xop \cdot \sigma$ is the distance where angular patch modulation switches on (with sharpness $a = 1000$). For $r < \sigma_{op}$, $F^-(r) \approx 1$ and $F^+(r) \approx 0$ (isotropic repulsion); for $r > \sigma_{op}$, $F^-(r) \approx 0$ and $F^+(r) \approx 1$ (anisotropic attraction).
3. **Angular and Torsional Modulation**:
   $$V_{\text{ang,tor}}^{\max}(\Omega_i, \Omega_j) = \max_{\alpha, \beta} \left\{ V_{\alpha\beta} \cdot V_{\text{ang}}(\theta_1, \theta_2) \cdot V_{\text{tor}}(\phi) \right\}$$
   * **Angular Alignment**:
     $$V_{\text{ang}}(\theta_1, \theta_2) = \exp\left( -\frac{\theta_1^2 + \theta_2^2}{\sigma_{ij}^{\text{ang}}} \right)$$
     Where $\theta_1$ (or $\theta_2$) is the angle between patch unit vector $\vec{p}_{i,\alpha}$ (or $\vec{p}_{j,\beta}$) and the intercolloid unit vector $\hat{r}_{ij}$ (or $-\hat{r}_{ij}$), and $\sigma_{ij}^{\text{ang}} = 2 \sigma_{\alpha}^{\text{ang}} \sigma_{\beta}^{\text{ang}}$ is the combined width.
   * **Torsional Alignment**. With two active references, rotate both into the lab frame and project each perpendicular to the unit center bond $\hat{\mathbf R}_{ij}$ pointing from $i$ to $j$. Write the projections as $\mathbf u_i,\mathbf u_j$. The signed angle is $\phi=\operatorname{atan2}(\hat{\mathbf R}_{ij}\cdot(\mathbf u_i\times\mathbf u_j),\mathbf u_i\cdot\mathbf u_j)$, so a right-hand rotation about the bond from $\mathbf u_i$ toward $\mathbf u_j$ is positive.
     $$V_{\text{tor}}(\phi) = \max_k\exp\left[-\frac{\operatorname{wrap}(\phi-\phi_{i,\alpha,k})^2}{2\sigma_{\text{tor}}^2}\right]$$
     The angle difference wraps at $\pm\pi$. The legacy convention uses the first patch's list, so assign matching angle lists to interacting torsional patches for an exchange-invariant energy. If either projection vanishes, that patch pair is skipped. The torsional factor is one when `Bool_tor=0` or either patch has zero angles.

#### Palaia parameter mapping

Palaia and Šarić (2022) Eq. 2 specifies patch inner and outer radii 0.05 and
0.15 times the WCA minimum distance; the Fig. 1 caption gives 0.10 and 0.30.
The code defaults follow the caption for backward compatibility. Set
`sigp_factor=0.05, Rcp_factor=0.15` explicitly to use Eq. 2.
The SSP WCA depth defaults to 1 and can be set per type pair with the
optional `-- SSP EPSILON MATRIX --` section after the patch data. Supply
one row per type with positive symmetric entries. The WCA depth in kT
is `epsilon_LJ/temp0`, while `Vpot` controls each patch bond depth.
The input reader checks that `rangeP` covers the two patch offsets plus
`Rcp_factor*Rmin` for each patched type pair.

#### Mathematical Formulation of SSP

1. **Colloid Core-Core interaction**:
   For colloid-colloid center-center distance $r$:
   * $r \le R_c = 2^{1/6}\sigma$ (WCA Core):
     $$V_{\text{core}}(r) = -\epsilon_{\text{tail}} + 4\epsilon \left[ \left(\frac{\sigma}{r}\right)^{12} - \left(\frac{\sigma}{r}\right)^6 + \frac{1}{4} \right]$$
   * $R_c < r \le R_c \cdot Rc\_factor$ (Attractive Cosine-Squared Tail):
     $$V_{\text{core}}(r) = -\epsilon_{\text{tail}} \cos^2\left( \frac{\pi (r - R_c)}{2 (Rc\_factor - 1) R_c} \right)$$
   * $r > R_c \cdot Rc\_factor$:
     $$V_{\text{core}}(r) = 0$$

2. **Patch-Patch interaction**:
   For distance $d_p$ between patch $\alpha$ on particle $i$ and patch $\beta$ on particle $j$:
   * $d_p \le r_{\text{patch}}$:
     $$V_{\text{patch}}(d_p) = -V_{\alpha\beta}$$
   * $r_{\text{patch}} < d_p \le R_{cp}$ (Attractive Cosine-Squared Tail):
     $$V_{\text{patch}}(d_p) = -V_{\alpha\beta} \cos^2\left( \frac{\pi (d_p - r_{\text{patch}})}{2 (R_{cp} - r_{\text{patch}})} \right)$$
   * $d_p > R_{cp}$:
     $$V_{\text{patch}}(d_p) = 0$$
   Where $r_{\text{patch}} = sigp\_factor \cdot R_c$ is the patch radius, $R_{cp} = Rcp\_factor \cdot R_c$ is the patch interaction cutoff, and $V_{\alpha\beta}$ is the interaction strength defined in the `Vpot_matrix`.

#### Aggregation Volume Bias MC (AVBMC) & CBMC Rosenbluth Scheme

The current AVBMC-1 implementation uses a fixed mixture of small-cluster and
large-surface proposal kernels. It moves an eligible particle between the
inside and outside of a selected target's binding disk, using $K$
destination trials and the old configuration plus $K-1$ source trials.
Let $T_X,T_Y$ denote forward and reverse target-selection probabilities,
and $S_X,S_Y$ the corresponding source-particle probabilities. For move
probability $p_{\text{in}}$, the acceptance factors are

$$A_{\text{in}}=\min\left(1,\frac{1-p_{\text{in}}}{p_{\text{in}}}
\frac{V_{\text{in}}}{V_{\text{out}}}
\frac{T_Y S_{Y,\text{out}}}{T_X S_{X,\text{in}}}
\frac{W_{\text{new}}}{W_{\text{old}}}\right),$$

$$A_{\text{out}}=\min\left(1,\frac{p_{\text{in}}}{1-p_{\text{in}}}
\frac{V_{\text{out}}}{V_{\text{in}}}
\frac{T_Y S_{Y,\text{in}}}{T_X S_{X,\text{out}}}
\frac{W_{\text{new}}}{W_{\text{old}}}\right).$$

For $K=1$ the Rosenbluth ratio becomes $\exp(-\beta\Delta E)$. Uniform
selection reduces these expressions to the one-target form of Chen et al.'s
canonical intrabox in/out rules. Positive baseline weights preserve reverse
support when cluster geometry changes.
The earlier border-pool benchmark data must be rerun before quantitative reuse.

#### Mapping SSP to LAMMPS [4]

To simulate this model in LAMMPS [4], we represent each colloid-patch assembly as a rigid molecule (with 1 center site + 4 patch sites) and configure a hybrid pair style:
* **Rigid Bodies**: Use `atom_style molecular` and define the rigid bodies via `fix rigid/nvt/small molecule` (or `fix rigid/small molecule`).
* **Pair Potential**: Use `pair_style hybrid/overlay` to overlay `lj/cut` and `cosine/squared` interactions.
* **WCA Shift**: To reproduce the $+1.0\epsilon$ shift in the core $V_{\text{core}}(r)$ equation, you must add **`pair_modify shift yes`** in the LAMMPS input script. This shifts the truncated `lj/cut` core interaction so that the energy goes smoothly to $0$ at the cutoff $R_c = 2^{1/6}\sigma$.
* **External Potential Scripts**: To keep the potential definition independent of the simulation wrapper, potential parameters are dynamically written at startup to external files and loaded into the LAMMPS execution stream via `include` statements:
  - `potential_ssp_analytic.lmp` is generated and included for site-site analytic hybrid overlay potentials.
  - `potential_ssp_table.lmp` is generated and included for tabulated potentials.


#### Implementing New Interactions

The codebase has a decoupled potential architecture that allows developers to easily add new interactions (CPU and GPU) in a single place:

1. **Namelist Input**: Add any new potential parameters to the `Potential_Params` namelist in [Read_input_data_nml.cuf](MC_Checkerboard/src/Read_input_data_nml.cuf).
2. **Mathematical Definition**: Define the potential math inside [potential_functions.cuf](MC_Checkerboard/src/potential_functions.cuf):
   * Implement a new subroutine declared with `attributes(device, host)` so it can compile for both CPU and GPU execution.
   * To keep it pure and thread-safe, pass all coordinate/orientation arrays and parameter matrices directly as dummy arguments (rather than referencing module globals).
3. **Routing**:
   * **CPU Routing**: In [energy.cuf](MC_Checkerboard/src/energy.cuf), update the master router `ener` to delegate calls to your new potential function based on `pot_int`.
   * **GPU Routing**: In [Subsweep_Energy_CUDA.cuf](MC_Checkerboard/src/Subsweep_Energy_CUDA.cuf), delegate calls inside the helper subroutines (such as `calc_pair_energy_sitesite` or `accumulate_cell_energy_sitesite`) to your new GPU device function.

---

## Checkerboard Decomposition

The checkerboard divides the periodic xy plane into an even grid of at least 4×4 cells.

- Four parity sets use `(ix mod 2, iy mod 2)`. Each sweep visits all four in shuffled order.
- Each cell tracks eight adjacent xy neighbors with precomputed displacement vectors. The third vector component is zero.
- The target cell width is about 1.1 times the maximum interaction range.
- Particle and trajectory records retain three coordinates (z = 0); the cell grid has a single layer along z and every z displacement in the cell map is zero.

The stencil visits eight neighbor cells per active cell instead of the 26 of a 3D grid (a 69.2% reduction in neighbor-cell visits). The self cell is handled separately.

---

## Performance Tips

1. **Cell Grid**: System should have at least 4×4 cells in xy
2. **GPU Memory**: For large systems (>10,000 particles), ensure sufficient GPU memory
3. **Acceptance Rates**: Optimal ~40% for translations/rotations (automatically adjusted if `displ_update=.true.`)
4. **Equilibration**: Allow sufficient equilibration (typically 10⁴-10⁵ sweeps) before production

---

## Typical Workflow

1. **Prepare initial configuration** with desired density and particle orientations
2. **Configure filename.nml** with simulation parameters
3. **Equilibrate** at target temperature
4. **Production run** with trajectory output
5. **Analysis** of structural and thermodynamic properties

---

## Citation & References

If you use this code in your research, please cite:

```
Antonio Díaz-Pozuelo, Enrique Lomba, and Eva González Noya, "GPU-Accelerated Monte Carlo for Simple Fluid and Patchy Particle mixtures: A high-performance GPU-accelerated Monte Carlo simulation code for patchy particle systems with anisotropic interactions and simple mixtures in NVT and NpT ensembles.", CSIC-Madrid (2026)
```

### Foundational CUDA-C Code & Seminal Publications

The core GPU checkerboard Monte Carlo algorithms and patchy particle interactions build directly upon the original CUDA-C implementation by **E. G. Noya**, available on GitHub at [https://github.com/evanoya/MC_GPU](https://github.com/evanoya/MC_GPU). If you use these patchy particle capabilities, please cite the original publications:

1. **E. G. Noya, C. K. Wong, P. Llombart, and J. P. K. Doye**,  
   *"How to design an icosahedral quasicrystal through directional bonding"*,  
   *Nature*, **596**, 367–371 (2021).  
   DOI: [10.1038/s41586-021-03700-2](https://doi.org/10.1038/s41586-021-03700-2)

2. **E. G. Noya and J. P. K. Doye**,  
   *"A One-Component Patchy-Particle Icosahedral Quasicrystal"*,  
   *ACS Nano*, **19**(14), 13714–13722 (2025).  
   DOI: [10.1021/acsnano.4c14885](https://doi.org/10.1021/acsnano.4c14885)

3. **A. Kowaguchi, S. Mehta, J. P. K. Doye, and E. G. Noya**,  
   *"A patchy-particle three-dimensional octagonal quasicrystal"*,  
   *The Journal of Chemical Physics*, **163**(24), 244904 (2025).  
   DOI: [10.1063/5.0292922](https://doi.org/10.1063/5.0292922)

### Methodological References

1. **Checkerboard GPU Decomposition**:
   - J. A. Anderson, E. Jankowski, T. L. Grubb, M. Engel, and S. C. Glotzer, *"Massively parallel Monte Carlo for many-particle simulations on GPUs"*, *Journal of Computational Physics*, **254**, 27–38 (2013). DOI: [10.1016/j.jcp.2013.07.023](https://doi.org/10.1016/j.jcp.2013.07.023)

2. **Site-Site Patchy (SSP) Potential**:
   - I. Palaia and A. Šarić, *"Controlling cluster size in 2D phase-separating binary mixtures with specific interactions"*, *The Journal of Chemical Physics*, **156**, 194902 (2022). DOI: [10.1063/5.0087769](https://doi.org/10.1063/5.0087769)

3. **Aggregation Volume Bias Monte Carlo (AVBMC) Moves**:
   - T. D. Loeffler, A. Sepehri, and B. Chen, *"Improved Monte Carlo Scheme for Efficient Particle Transfer in Heterogeneous Systems in the Grand Canonical Ensemble: Application to Vapor–Liquid Nucleation"*, *Journal of Chemical Theory and Computation*, **11**(2), 542–552 (2015). DOI: [10.1021/ct500958y](https://doi.org/10.1021/ct500958y)
   - B. Chen and J. I. Siepmann, *"Aggregation-Volume-Bias Monte Carlo for Simulating Association in Physical Systems"*, *The Journal of Physical Chemistry B*, **104**(36), 8725–8733 (2000). DOI: [10.1021/jp001952u](https://doi.org/10.1021/jp001952u)

4. **LAMMPS Molecular Dynamics Engine**:
   - A. P. Thompson, H. M. Aktulga, R. Berger, D. S. Bolintineanu, W. M. Brown, P. S. Crozier, P. J. in 't Veld, A. Kohlmeyer, S. G. Moore, T. D. Nguyen, R. Shan, M. J. Stevens, J. Tranchida, C. Trott, and S. J. Plimpton, *"LAMMPS - a flexible simulation tool for particle-based materials modeling at the atomic, meso, and continuum scales"*, *Computer Physics Communications*, **271**, 108171 (2022). DOI: [10.1016/j.cpc.2021.108171](https://doi.org/10.1016/j.cpc.2021.108171)
   - S. Plimpton, *"Fast Parallel Algorithms for Short-Range Molecular Dynamics"*, *Journal of Computational Physics*, **117**, 1–19 (1995). DOI: [10.1006/jcph.1995.1039](https://doi.org/10.1006/jcph.1995.1039)

5. **Identity Swap Monte Carlo Moves**:
   - D. A. Kofke and E. D. Glandt, *"Monte Carlo simulation of multicomponent equilibria in a semigrand canonical ensemble"*, *Molecular Physics*, **64**(6), 1105–1131 (1988). DOI: [10.1080/00268978800100761](https://doi.org/10.1080/00268978800100761)
   - A. J. Schultz and D. A. Kofke, *"Semigrand canonical Monte Carlo simulation: Comparison of methods for identity exchange"*, *The Journal of Chemical Physics*, **133**(10), 104101 (2010). DOI: [10.1063/1.3486085](https://doi.org/10.1063/1.3486085)
   - D. Frenkel and B. Smit, *"Understanding Molecular Simulation: From Algorithms to Applications"*, 2nd ed., Academic Press, San Diego (2002).

---

## License

GNU GENERAL PUBLIC LICENSE Version 3

---

## Troubleshooting

### Common Issues

**"Your system is too small, sorry!"**
- Increase box size or decrease interaction range
- Ensure at least 4 cells per dimension

**"You exceeded the maximum number of Cells"**
- Reduce box size or increase `NCell_max` in code and recompile

**Low acceptance rates**
- Enable `displ_update=.true.` for automatic adjustment
- Manually reduce `hmax`, `omax`, or `vmax`

**GPU memory errors**
- Reduce system size
- Use GPU with more memory

### Getting Help

For questions or issues, contact the authors:
- Antonio Díaz-Pozuelo: adiaz@iqf.csic.es
- Enrique Lomba: enrique.lomba@csic.es
- Eva González Noya: eva.noya@iqf.csic.es

---

## Acknowledgments

This work was supported by CSIC.

Computing resources provided by CSIC.

---

## Version History

For a complete record see [Changelog.md](Changelog.md).

- **V1.4.0** (December 2026) Optional NVT long-range Yukawa block corrector (Option C) with swap, AVBMC and VMMC corrections, plus its validation suite.
- **V1.3.1** (November 2026) `vmmc_alpha` (experimental for α < 1) and the 500,000-sweep VMMC efficiency benchmark.
- **V1.3** (November 2026) Host virtual-move Monte Carlo, with corrected reverse-balanced linking and a binary SSP coarsening example.

- **V1.2** (November 2026) Confined SO(3) orientations for LJG, SSP, and SB, signed LJG torsions, and new confined patch acceptance cases.

- **V1.1** (November 2026) Planar LJG, SSP, and SB patchy models: rotations about z, validation against LAMMPS 2D rigid bodies and exact two-particle quadrature. See [patchy acceptance cases](test_cases/patchy2d/README.md).

- **V1.0** (November 2026) First release of the 2D port of MC_Checkerboard 2.9.2.
  - True 2D cell structure (8 neighbor cells, 4 checkerboard sets), area-based NpT, 2D virial pressure, disk AVBMC, 2D DBSCAN, and LAMMPS `dimension 2` HMC for `TABLE`.
  - Hard-disk contact pressure from an unbiased polynomial fit of g(r); tunable with `MCCB_HS_NBINS`, `MCCB_HS_SHELL`, `MCCB_HS_FIT` (`poly2` default, `poly1`, `log1`).
  - Fixed spurious single-precision overlap flag in the periodic HS energy recomputation (`E_per_atom` overflow in `run-data.dat`; see Changelog).
  - Validation: LAMMPS (LJ and tabulated energies and averages), Kolafa-Rottner hard-disk equation of state, g(r), AVBMC, swaps, HMC. Scripts in `test_cases/`.

### Lineage: MC_Checkerboard (3D) history

The entries below describe the 3D code this port derives from and are kept for reference.

- **V2.8.10** (October 2026) Virial Force & Virial Pressure for All Isotropic Potentials (`HS`, `LJ`, `TABLE`)
  - **Analytical LJ Virial & Table Force Extraction**: Implemented analytical pairwise virial derivation for Lennard-Jones fluids ($w(r) = -r dV/dr = 24\epsilon[2(\sigma/r)^{12} - (\sigma/r)^6]$) and Catmull-Rom cubic spline force interpolation from column 4 of LAMMPS table files.
  - **GPU Accelerated Virial Accumulation**: Added CUDA device kernel `virialGPU_LJ` computing total scalar virial $W = \sum_{i<j} r_{ij} F(r_{ij})$ across checkerboard cells in $\sim 0.3\,\text{ms}$.
  - **Cross-Checked CPU Verification**: Added exact CPU reference routines in `src/energy.cuf` cross-verified against GPU calculations with $|P_{\text{GPU}} - P_{\text{CPU}}| < 10^{-5}$ under `Ecpu_check`.
  - **Integrated Reporting**: Instantaneous virial pressure is reported in the runtime table, accumulated into thermodynamic averages (`Average Pσ³/kT`), and recorded in NetCDF trajectory stress tensors.

- **V2.8.9** (October 2026) Two-Tier Dynamic AVBMC Scheduling & Small-Cluster Nucleation Regime
  - **Two-Tier Dynamic Scheduling**: Introduced automatic switching between Tier 1 (pre-nucleation / small clusters $\le 5$ particles) and Tier 2 (post-nucleation / large condensed clusters).
  - **Small-Cluster Optimization (Tier 1)**: Bypasses DBSCAN BFS queue traversals and surface dipole asymmetry evaluations for small oligomers ($S \le 5$). Uses fast $O(N)$ GPU cell-list neighbor counts to classify bound ($z_i \ge 1$) and isolated ($z_i = 0$) particles.
  - **Configurable Control**: Added namelist parameters `n_avbmc` (default `10`), `ncluster_init` (default `500`), `cluster_threshold` (default `5`), and `bound_min_neighbors` (default `1`).
  - **Automatic Reversibility**: Automatically transitions to Tier 2 when a cluster exceeding `cluster_threshold` is detected, and reverts back to Tier 1 if the cluster evaporates.

- **V2.8.0** (September 2026) Generalized Identity Swap Moves for All Potential Models
  - Extended GPU checkerboard identity swap moves ($A \leftrightarrow B$) from hard spheres to all interaction models: Lennard-Jones/table (`LJ`, `TABLE`), angular patchy (`LJG`), and site-site patchy (`SSP`).
  - Added dedicated CUDA device kernels (`subsweep_LJ_swap`, `subsweep_LJ_cross_swap`, `subsweep_angular_swap`, `subsweep_angular_cross_swap`, `subsweep_sitesite_swap`, `subsweep_sitesite_cross_swap`) with quaternion-based orientation preservation and pairwise energy evaluations.
  - Implemented CPU reference routine `calc_swap_energy_cpu` in `src/energy.cuf` and automated unit test suite `src/test_swap_energy.cuf` validating exact energy conservation and overlap checks across all four interaction models.
  - Integrated GPU running energy accumulation (`En_tot`) and energy drift tracking at simulation checkpoints.

- **V2.7** (September 2026) Standalone Direct Execution & Modernized Build
  - Removed obsolete MPI runtime dependency (`MPI_Init`/`MPI_Finalize`) from `src/Main.cuf`, allowing `MCCB-gpu` to be invoked directly from the command line without `mpirun -np 1`.
  - Updated `Makefile` to use `FC = nvfortran` with automatic detection for standard NVHPC and NetCDF library paths.

- **V2.6** (September 2026) Tabulated Potential Fluid Mixtures (`model = 'TABLE'`)
  - Full GPU-accelerated Monte Carlo support for $n$-component mixtures interacting via LAMMPS potential tables (`RSQ` and linear `R` styles) with Catmull-Rom cubic spline interpolation.
  - Flexible file discovery and keyword loader for multi-component interaction tables.
  - Validated against LAMMPS Mie 50-49 binary fluid mixture benchmark with $< 0.001\%$ energy agreement.

- **V2.5** (August 2026) GPU-Accelerated Identity Swaps, Non-Additive Hard-Sphere Potential & Virial Pressure
  - **GPU Checkerboard Identity Swaps**: Massively parallel identity swap moves for multicomponent mixtures ($N_{\text{species}} \ge 2$, with uniform random species pair selection) using intra-cell checkerboard warp evaluation and long-range disjoint cross-cell swaps with exact Hastings detailed balance across all potential models.
  - **Sanity Checks & Consistency**: Strict input validation enforcing `Npart_types >= 2` with fatal error termination on unsupported configurations.
  - **Contact Overlap Trap Fix**: Resolved exact-contact self-displacement rejection in Hard Sphere CUDA subsweep kernel.
  - **Hard-Sphere (HS) Potential & Virial Pressure**: Athermal HS potential (`pot_int = -1`) for additive/non-additive mixtures, multicomponent contact virial pressure extrapolation (`HS_Virial_Pressure`), and NetCDF stress embedding.
  - **Namelist Parameters**: Added `swap_moves` and `Nswap` to `&MC_Params` and updated `the HS example`.

- **V2.4** (July/August 2026) Aggregation Volume Bias Monte Carlo (AVBMC) & CBMC Rosenbluth Scheme
  - Implemented AVBMC cluster association (bulk $\rightarrow V_{\text{in}}$) and dissociation ($V_{\text{in}} \rightarrow$ bulk) pair moves (`mod_avbmc.cuf`).
  - Integrated Configurable Rosenbluth (CBMC) $K$-trial scheme for probabilistic bulk volume sampling ($W_{\text{new}} = \sum_{m=1}^K \exp(-\beta u_m)$).
  - Added namelist control parameters `avbmc`, `border_criterion`, `energy_border_ratio`, `avbmc_k_trials` (default `10`), and `avbmc_max_trials` (default `50`).
  - Implemented $O(1)$ single-particle cell list updates (`update_single_particle_cell`) with orientation preservation and global grid fallback search.
  - Corrected 0-indexed position array `r` slicing offsets (`(id-1)*ndim : (id-1)*ndim+2`) and replaced boundary wrapping with exact `Floor` functions, achieving 53%+ AVBMC move acceptance.
  - Streamlined main Monte Carlo progress table into a unified single-line format with dynamic cluster and AVBMC metrics.

- **V2.3.1** (July 2026) Cluster Border Points Analysis & Geometric Asymmetry Criterion
  - Implemented geometric asymmetry criterion (normalized net neighbor displacement vector magnitude) to identify surface/border particles in clusters.
  - Added configurable threshold `asym_threshold` (default `0.5`) in `Control_Params` namelist.
  - Renamed final output configuration files to `mclast_conf.lammpstrj`, `mclast_clconf.lammpstrj`, and `mclast_brdconf.lammpstrj` to avoid overwriting outputs when running post-processing utilities like `trj_analysis`.

- **V2.6** (September 2026) Hybrid Monte Carlo (HMC) LAMMPS Overhead, Persistent Memory Wrapper, and Performance Benchmarking for JCTC
  - Recoded the production LAMMPS wrapper (`src/lammps_hmc_wrapper.cuf`) with **persistent in-memory architecture**: system topology, GPU neighbor lists, and potential styles are initialized once (`setup_lammps_system`) and held in memory across all HMC trials. Per-trial disk I/O, `clear`, and ASCII file re-parsing are completely eliminated.
  - State communication between `MC_Checkerboard` and LAMMPS is executed via direct memory injection (`scatter_atoms("x")` / `gather_atoms("x")`), achieving sub-millisecond coordinate synchronization.
  - Implemented robust rigid-body handling across periodic boundaries for patchy models (`pot_int == 2`): dynamically resets atom image flags and rebinds `fix rigid/nve molecule` to prevent unwrap drift or overlaps across successive trials.
  - Generalized HMC LAMMPS moves to plain tabulated potentials (`model = 'TABLE'`) with point particles using `fix nve` on GPU with exact table metadata matching.
  - Implemented compatibility protection: initial verification automatically disables LAMMPS moves for `HS`, `LJ`, and `LJG` with an explanatory notification.
  - Added principal namelist logical control `lammps` (default `.false.`) in `&Control_Params` and comprehensive `&Lammps_Params` namelist for configuring internal LAMMPS parameters (`timestep`, `Nmd`, `hmc_freq`, `neigh_skin`, `thermo_freq`, `use_gpu`, `gpu_id`, `table_lammps`, `table_file_lammps`).
  - Rigorous microsecond profiling of HMC coupling in `MC_Checkerboard` for $N = 7{,}695$ tetrahedral patchy colloids ($38{,}475$ explicit interaction sites) on NVIDIA RTX PRO 4500 (Blackwell architecture).
  - Quantified data transfer channels: direct in-memory API transfers (`scatter_atoms` / `gather_atoms`) achieve $0.43$~ms coordinate exchange, delivering a **$287\times$ speedup** over ASCII disk file I/O ($122.88$~ms).
  - Evaluated task invocation and forking paradigms: persistent in-memory library instances completely eliminate the $351.5$~ms setup penalty caused by `clear` re-initialization and neighbor builds, running **$1.66\times$ faster** than external OS process forks (`mpirun lmp`).
  - Assessed potential representations: GPU-accelerated linear tabular potentials (`pair_style table linear` with GPU neighbor lists) achieve up to **$6.66\times$ acceleration** in pure MD trajectory propagation compared to continuous analytic overlays (`hybrid/overlay lj/cut cosine/squared`).
  - Established crossover scaling: under persistent in-memory execution, coupling overhead is reduced to **$< 1\%$** for all $N_{\mathrm{md}} \ge 25$ steps ($N_{\mathrm{md}}^* \approx 20$ under baseline reset).
  - Standalone JCTC benchmark package archived in `test_cases/hmc_lammps_overhead_benchmark/` (symlinked at `/home/e.lomba/HMC_lammps_jctc_benchmark`) complete with compiled 9-page LaTeX publication manuscript (`hmc_overhead_benchmark.pdf`) and 4-panel 300 DPI publication figure (`hmc_overhead_benchmark_comparison.png`).

- **V2.5** (September 2026) Association Volume Bias Monte Carlo (AVBMC) for Patchy Colloidal Clusters
  - Generalized AVBMC moves to patchy colloidal systems (Palaia site-site SSP model) with geometric dipole asymmetry ($\eta_i \ge \eta_{\text{thresh}}$) to bias moves specifically to cluster surfaces/borders.
  - Formulated and verified microscopic reversibility (detailed balance) with Rosenbluth volume bias ($K$ bulk trials), proving the flux invariant $\text{arg}_{\text{fwd}} \cdot \text{arg}_{\text{rev}} \equiv 1$ to machine precision ($3.17 \times 10^{-17}$).
  - Optimized single-particle neighbor cell energy evaluations ($O(1)$ query on 27-cell neighborhood) with hard-core overlap rejection, completely bypassing PCIe transfer bottlenecks during trial generation.
  - Implemented automatic host-device cell grid synchronization on accepted moves.
  - Added standalone JCTC benchmark test case in `test_cases/ssp_avbmc_clusters_benchmark/` (dilute patchy clusters at $\rho = 0.001218$, $N=7695$) comparing canonical vs.\ AVBMC sampling, with publication-ready LaTeX documentation and 4-panel figures.

- **V2.4** (September 2026) Generalized Identity Swaps for All Potentials
  - Generalization of identity swap moves from hard spheres to all potential types (Lennard-Jones, tabular isotropic, angular patchy, and site-site patchy).
  - Standalone microscopic reversibility test case and performance benchmarks in `test_cases/nahs_swap_benchmark/`.

- **V2.3** (August 2026) Multi-state (S1-A1 to S1-A3, S1-A1 to S2-A2, S2-A2 to S3-A3) and Hybrid (MC to HMC) transitions
  - LAMMPS potential definitions are now stored in external files `potential_ssp_analytic.lmp` and `potential_ssp_table.lmp` and included in the LAMMPS input script.
  

- **V2.2** (July 2026) Table Potential Interpolation and HMC Performance Improvements
  - Implemented prefix-based table potential loading and linear interpolation on both host (CPU) and device (GPU constant/global memory lookup).
  - Modified LAMMPS HMC initialization to use GPU neighbor lists (`neigh yes`) when table potentials are active, achieving a 35%+ speedup in HMC integration.
  - Added CPU/GPU timer measurements and total MD step logging to the HMC acceptance periodic printouts.
  - Reset periodic performance timers after each HMC step to keep MC sweep statistics clean.
  - Refactored table memory structure from dynamic allocation to fixed compile-time size, completely removing dope vector memory lookups inside the GPU lookup kernel.
  - Decoupled LAMMPS force field setups from the Fortran wrapper into separate `.lmp` potential script files (`potential_ssp_table.lmp` and `potential_ssp_analytic.lmp`) loaded dynamically via `include` statements.

- **V2.1** (July 2026) Hybrid Monte Carlo (HMC) strategy and Energy per Site outputs
  - Integrated HMC combining checkerboard GPU MC moves with multi-step LAMMPS Molecular Dynamics (MD) rigid body segments.
  - Enabled GPU targeting for HMC LAMMPS MD segments (via program command line argument) using the LAMMPS GPU package (`-pk gpu`).
  - Implemented exact molecular site-to-particle mapping for HMC SSP systems, treating each colloid particle (center + patches) as a single multi-site LAMMPS molecule.
  - Configured core WCA potential energy shifting (`pair_modify shift yes`) in LAMMPS for exact energy alignment with the MC engine.
  - Added the `En_tot/Ns` (energy per site) column to the periodic terminal output for direct comparison against LAMMPS `E_pair`.
  - Fixed out-of-bounds `itype` array indexing in HMC wrappers.

- **V1.6** (July 2026) Documentation updates for cluster analysis default configurations
  - Clarified targeting of interaction patches (external types 2 and 4, internally 1 and 3) during DBSCAN cluster search.
  - Documented physical setup of the `rcl` cutoff distance using the patch-patch interaction range.

- **V1.5** (July 2026) GPU-accelerated DBSCAN Cluster Analysis
  - Added GPU-accelerated DBSCAN cluster identification using neighbor search and parallel BFS kernels.
  - Periodic cluster analysis triggered via namelist configuration (`ncluster`, `rcl`, `minPts`, `cluster_types`).
  - Output metrics printed to stdout and saved to `clusevol_mc.dat`.
  - Resolved background cell-grid energy accumulation bug.

- **V1.4** (June 2026) Configurable patchy potential scaling and bug fixes
  - Added namelist potential scaling parameters (`sigp_factor`, `Rcp_factor`, `Rc_factor`) for the Palaia site-site potential model.
  - Relocated initialization sanity checks to prevent Segmentation Fault during startup.

- **V1.3** (June 2026) Support for LJ mixture
  - Removed unneeded moves for simple systems
  - Output info adapted to LJ mixture

- **v1.2** (May 2026) Added compatibility with trj_analysis tool.
  - Input files transformed to namelist
  - Configuration files converted to LAMMPS system.data style
  - Output information beautified

- **v1.1** (February 2026) - NetCDF trajectory support
  - Added `netcdf_trajectory.cuf` module for binary trajectory I/O
  - Configurable trajectory format via `traj_format` parameter
  - AMBER-compatible NetCDF structure with quaternions
  - 35× file size reduction vs plain text
  - Verification utilities included
  
- **v1.0** (February 2026) - Initial release
  - GPU-accelerated checkerboard Monte Carlo
  - LJG potential with patches
  - NVT and NpT ensembles
  - Comprehensive code documentation
