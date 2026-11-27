# Plan: genuine 2D patchy models (LJG, SSP, SB) in MC_CheckB2D 1.0 -> 1.1

Repo: /home/elomba/MC_CheckB2D (branch main, tag v1.0). Read README.md, Changelog.md, PLAN_2D.md, PLAN_2D_v2.md first.
Currently patch models (pot_int 1 LJG, 2 SSP, 3 SB) print "WARNING: 2D is only validated for HS, LJ and TABLE.
Patch rotations remain three-dimensional." and are NOT validated. Goal: make them truly planar and validate them.
SSP is the Palaia et al. (2D-origin) 4-patch model; it is the priority. Particles are discs, patches lie IN the xy plane,
orientation is a single angle about z. File formats stay 3D (z=0, quaternion columns kept: q = (cos(a/2), 0, 0, sin(a/2))).

## A. Code changes
1. **Rotation moves about z only.** Everywhere a trial orientation is generated (subsweep_angular, subsweep_sitesite,
   and the torsion/other variants in src/Subsweep_Energy_CUDA.cuf: pattern `Qmove_0 = Q0_old + Rnd_or(0)*omax ...`),
   in 2D replace by: angle d = (2u-1)*omax (u uniform in (0,1)), q_new = q_z(d) (x) q_old, i.e. keep q1=q2=0 exactly and
   only update (q0,q3) = (cos(a/2), sin(a/2)) with a = a_old + d (renormalise). omax is then the maximum angle in radians:
   in Main.cuf allow omax up to pi (currently capped at 0.5) when ndim_phys==2; document `omax` meaning in README.
   The proposal must be symmetric (detailed balance). Check swap kernels and any kernel that copies/keeps orientations.
2. **AVBMC** (mod_avbmc.cuf `avbmc_random_quaternion`): in 2D draw a uniform angle in [0,2pi) and build the z-quaternion.
3. **Input validation (Read_input_data_nml.cuf)**: for pot_int>=1 in 2D (ndim_phys==2): every patch vector must have
   |z|<1e-6 (fatal error otherwise; message names the patch); torsion (Ntor_angle>0) -> fatal "torsions unsupported in 2D";
   input quaternions must be z-rotations (|q1|,|q2| < 1e-4 after normalisation) else fatal; then project exactly
   (q1=q2=0, renormalise). Remove the "only validated for HS, LJ and TABLE" warning for LJG/SSP/SB once tests pass
   (keep it for anything not covered). HMC with SSP stays unsupported (message already exists).
4. **Pressure for patch models in 2D**: audit virial for pot_int 1/2/3 (virialGPU_* and CPU counterparts, CB_system_virial_GPU):
   2D virial pressure is P = rho*T + W/(2*A) with W = sum r_ij.F_ij over centre-centre separation for site-site forces
   (the full pair virial including torque-free rigid-body convention must be the one LAMMPS reports for rigid bodies:
   sum over site-site pairs of r_site-site . f_site-site). Fix any 3D factor (1/3, 1/V).
5. Everything else already 2D (8 neighbour cells, area NpT) must work unchanged with patchy models; Nat_Cell_max estimate etc.
6. Docs: README (patch model section: planar geometry, omax in radians, input constraints), Changelog entry "1.1".
   Bump version strings to 1.1 only at the end (Main.cuf banner, netcdf programVersion).

## B. Validation (put in test_cases/patchy2d/, hook into test_cases/acceptance.py as cases `ssp_static`, `ssp_quad`, `ssp_lammps`, `ljg_static`, `ljg_quad`, `ssp_avbmc`)
Use fixtures.py helpers. Local env: GPU RTX A2000, `$HOME/bin/lmp` (has RIGID), `/usr/bin/python3` (numpy/scipy). Run commands:
`export MCCB_BIN=.../bin/MCCB-gpu-v3 LMP=$HOME/bin/lmp LD_LIBRARY_PATH="$HOME/lammps_previous/build:/usr/local/netcdf-nv/lib:$LD_LIBRARY_PATH" OMP_NUM_THREADS=1`.
1. **ssp_static**: random planar configuration (N~100, density 0.3-0.5, random z-angles), SSP with 4 in-plane patches at 90 degrees
   (also a 3-patch variant). Energy from the MC code at step 0 (initial GPU energy, plus CPU Ecpu_check) vs LAMMPS 2D:
   rigid molecules (1 centre + patch sites), `dimension 2`, `pair_style hybrid/overlay lj/cut` (WCA via shift) + `cosine/squared`
   (follow README section "Mapping SSP to LAMMPS" and the existing generator in src/lammps_hmc_wrapper.cuf), `run 0`, compare pe.
   Relative difference < 1e-5 (single precision on GPU).
2. **ljg_static**: same for LJG against an independent numpy implementation of the LJG formulas in README (no LAMMPS equivalent).
3. **ssp_quad / ljg_quad (sampling correctness)**: N=2 particles in a periodic square box (L~6-8, cells >=4x4 allowed),
   exact canonical <U> and <cos-type orientation observables> by deterministic quadrature in numpy over (relative position in the box
   with minimum image, theta1, theta2) vs MC run (NVT, many sweeps, several seeds, block-average error bars). Agreement within 3 sigma.
   This tests the z-rotation proposal, detailed balance and the patch energy at once. Choose T so that bound pairs matter.
4. **ssp_lammps (thermodynamics)**: NVT, N~256-400, moderate density, T high enough to avoid gelation: MC (omax adaptive) vs LAMMPS rigid-body NVT MD
   (`fix rigid/nvt/small molecule` or `rigid/nve/small` + Langevin/Nose-Hoover, `fix enforce2d`, long enough, several seeds).
   Compare <U/N> and pressure (MC virial pressure vs LAMMPS) within combined error (or <1%/2 sigma). If LAMMPS rigid MD is
   impractical, say so and use ssp_quad with N=3-4 plus a high-T virial/ideal-gas limit instead - but try first.
5. **ssp_avbmc**: AVBMC on/off with SSP in 2D must give statistically identical <U/N> (cf. existing avbmc test for LJ).
6. Existing cases (io, lj_lammps, hard_disks, gr, avbmc, hmc, swap, examples) must still pass.

## Constraints / workflow
- You cannot use the GPU in your sandbox: build (`cd src && make v3 -j8 LAMMPS_DIR=$HOME/lammps_previous BINDIR=/home/elomba/MC_CheckB2D/bin_dev`)
  and write the Python tests + LAMMPS inputs; make them runnable by the reviewer, who runs the GPU tests locally and commits.
  Do not commit and do not touch `bin/` (reviewer swaps binaries); `bin_dev/` is gitignored.
- Do not change behaviour of HS/LJ/TABLE paths. Keep the 3D data layout.
- Report: files changed, how the rotation proposal is symmetric, anything not verifiable without GPU, and test commands.
