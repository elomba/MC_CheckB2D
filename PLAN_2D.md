# Plan: port MC_Checkerboard (3D, CUDA Fortran) to 2D

Working copy: `/home/elomba/MC_CheckB2D` (own git repo; baseline commit = 3D v2.9.2).
Original (read-only reference, DO NOT modify): `/home/elomba/MC_Checkerboard`.

## Build / run environment (verified)
- Build: `cd /home/elomba/MC_CheckB2D/src && make v3 -j8 LAMMPS_DIR=$HOME/lammps_previous`
  (`lammps_latest` does NOT compile with this nvfortran; `lammps_previous` does).
  Binary: `/home/elomba/MC_CheckB2D/bin/MCCB-gpu-v3`.
  Run needs `export LD_LIBRARY_PATH=$HOME/lammps_previous/build:/usr/local/netcdf-nv/lib:$LD_LIBRARY_PATH`.
- GPU: 1x RTX A2000 (cc86). LAMMPS CLI: `/home/elomba/bin/lmp`.
- Usage: `MCCB-gpu-v3 datos.nml 0` inside a case directory (see `examples/*/datos.nml`).

## Design decision: "embedded 2D" (keep the 3D data layout)
Keep `ndim = 3` array layouts (positions r(3N) in scaled coords, quaternions, Sphere_Cell stride ndim+4,
Map_Cell with 26 neighbours, 8 checkerboard sets, `h(0:8)`, `Box(0:2)`). Do NOT rewrite kernels to ndim=2.
Instead make the physics 2D by pinning the z direction:
- Add a module-level constant in `configuration` (Definitions.cuf), e.g. `Integer, Parameter :: ndim_phys = 2`
  and `Real(wp), Parameter :: Lz_2d = 1.0_wp`. Document it.
- z of every particle is always 0 in real units; Lz is always 1.0 (box z-range [-0.5, +0.5)); in scaled
  coordinates (r in [0,1)) z = 0.5. Never perturb z.

### Cell grid (InitializeCheckerboard.cuf, UpdateCheckerboard.cuf, Volume_move.cuf)
- z uses `Nl_Cell(2) = 4` (fixed, even, never "2", never auto-computed from Lz). The 26-neighbour map then
  never double-counts (4 cells ≥ 3), the only populated z-cell is iz=2 (scaled z=0.5), cells iz=1,3 neighbours are empty.
  Because all particles stay in one z-plane the energy/overlap results are exactly the 2D ones.
  All z-related size checks ("system too small", `rangeP_max > W(2)`) must be skipped for the z axis.
- Cell widths W(0), W(1) as before (1.10*rangeP_max); `W(2)=Lz/4` and the `Nl_Cell(2)==2` fatal check must not trigger.
- Check also `Shift_Cells.cuf` (random cell boundary shifts): shifts in z must be 0 (or harmless); and
  `disp_max(2)`.
- `Nat_Cell_max` estimate (uses W(0)*W(1)*W(2) "close packing 3D") must be replaced by a 2D estimate
  (hexagonal close packing in area W0*W1 with a safety margin; keep a floor like 64) — the 3D formula with
  W(2)=0.25 would under-allocate.
- Optional optimisation (only AFTER everything validates): skip the 18 empty z-neighbours.

### Moves
- Translation kernels (Subsweep_Energy_CUDA.cuf, 7230 lines; grep for the random displacement `hmax`/curand
  generation of dx,dy,dz): dz = 0 always. Same for any HMC/AVBMC/swap position update. Rotation moves of patchy
  models: leave as 3D quaternion rotation (positions stay planar) – not validated, print a one-time warning
  at startup if `model` is LJG or SSP that 2D is only validated for HS, LJ, TABLE.
- Volume moves (Volume_move.cuf): box z fixed. Only Lx, Ly change. `iscale=0`: isotropic xy (Lx=Ly);
  `iscale=1`: accept as same as 0 (documented); `iscale=2`: Lx, Ly independent. "Volume" is the AREA
  A=Lx*Ly; acceptance `Arg = -beta*(dE + pres*(A_new-A_old)) + N*log(A_new/A_old)`. Update `vmax` meaning (vmax(2) ignored).
  `pres` is reduced 2D pressure P*sigma^2/eps. Anywhere else a volume/density is computed (properties,
  output, density printouts, averages `Vol_accum`, `lx_av` etc.) must use area, and ρ = N/A.
- Pressure / virial output: every formula that has a 3D factor must be converted:
  ideal part N kT/A; virial part (1/(2A)) Σ r_ij·f_ij  (d=2 → 1/(dV) = 1/(2A)); HS pressure from contact value
  (`mod_hs_virial_accum`, g(σ+) extrapolation): 2D relation  βP/ρ = 1 + (π/2) ρ σ² g(σ+) = 1 + 2η g(σ+)  for monodisperse;
  for mixtures use the 2D analogue (shell area 2πr dr instead of 4πr² dr; sum over pairs of contact counts
  with the d=2 prefactor). Radial histograms / g(r) normalisation: ideal-gas shell area 2π r dr (annulus), not 4π r² dr.
  Energy tail corrections, if any, must use the 2D integral (∫2π r² … dr form) or be disabled in 2D.
- AVBMC (mod_avbmc.cuf, mod_clusters.cuf): the insertion region around the target particle is a SPHERE of radius
  r_c in 3D. In 2D it must be a DISK of area π r_c² (sample r = r_c*sqrt(u), θ uniform; or rejection in the
  disk), and every volume factor in the acceptance/selection ratios (V_in = 4π r_c³/3 etc.) must be the 2D area.
  Shell/“bonded region” volumes become annulus areas. z of the inserted particle = 0. Cluster
  detection (mod_clusters) uses distances only: make sure dz=0 path is fine.
- Identity swaps: no change expected; verify.

### I/O (all external files stay 3D)
- Input data file (LAMMPS `data.atoms`, 3D, `Read_input_data_nml.cuf` ~l.930-1000): read as before, but
  verify |z - z_mid| ≤ 1e-6 style (i.e. all z equal to the same value, normally 0; if not, stop with a clear message),
  then override: Lz = 1.0, z set to 0 (scaled 0.5). Input zlo/zhi may be anything (typically -0.5 0.5) – ignored.
  Also restart files.
- Output: all configurations/trajectories written with z = 0.0 exactly and box z bounds `-0.5 0.5`:
  * data/conf writers (~l.1085-1115: they already use centered xlo=-h/2 convention: keep xy convention, set zlo=-0.5, zhi=0.5, z=0).
  * `trajectory.lammpstrj` and `mclast_conf.lammpstrj` (~l.1137-1175): they currently write box bounds `0 h`
    for each dimension and z=r*h(8): keep x,y convention as is, but z-bounds `-0.5 0.5` and z coordinate 0.0.
  * NetCDF trajectory (`netcdf_trajectory.cuf`): z=0, cell length z = 1.0, angles 90.
  * Any other writer (grep for `write(` of coordinates: Main.cuf, Tools.cuf, lammps_hmc_wrapper.cuf, mod_clusters).
- Namelist: no new mandatory keywords. Optionally a new keyword is NOT needed (the build is 2D-only).

### HMC / LAMMPS (lammps_hmc_wrapper.cuf, ~870 lines)
- LAMMPS must run in 2D: `dimension 2` (before create_box/read_data), `boundary p p p` (z periodic, required by LAMMPS 2D),
  box z from -0.5 to 0.5, all atoms z=0, `fix enforce2d` (after the integrator fix). Velocities: z component 0
  (`velocity ... dim`? or set vz=0 and rely on enforce2d). Forces/energy/virial are then 2D.
  Support for model TABLE (fix nve, pair table) is required; SSP rigid-body HMC: stop with clear error
  "HMC with SSP/rigid bodies not supported in 2D".
- Any 3D-specific constants in the wrapper (degrees of freedom, kinetic energy 3/2 NkT for velocity sampling/Maxwell) → 2 d.o.f. per particle.
- Pressure computed by HMC wrapper (if any) must be 2D.

### Other
- `bin/run_MCCB-gpu`, `bin/run_MCGPU`, launcher: must point to `$HOME/MC_CheckB2D`. Makefile: default `LAMMPS_DIR`
  to `$(HOME)/lammps_previous` if `lammps_latest` fixes don't compile? Simplest: leave `?=` default but change it to
  `$(HOME)/lammps_previous`, with a comment.
- Update README.md (title "MC_CheckB2D", describe 2D port, conventions, supported models, pressure units,
  I/O convention z=0, Lz=1), INSTALL.md (paths), Changelog.md (new entry "2D port"). Remove stale 3D-only example dirs
  that cannot work (LJG, SSP, HMC SSP) or mark them; provide 2D examples (see tests).
- Do not touch /home/elomba/MC_Checkerboard.

## Acceptance criteria / verification (all must be run, results saved under `/home/elomba/MC_CheckB2D/test_cases/<name>/` with a short README.md and scripts)
Always run each case from its own directory with the case's `datos.nml`, 3D-format input `data.atoms` with z=0.

1. **Build** clean with the Makefile command above (no new warnings of consequence).
2. **I/O convention**: for a small LJ run, assert in a Python script that every output (`data` files written by the code,
   `trajectory.lammpstrj`, `mclast_conf.lammpstrj`, NetCDF frames if produced) has z==0 for all atoms in all frames and
   zlo zhi = -0.5 0.5. Also check an input file whose z coordinates are all 0 but zlo zhi = -3 3 is accepted
   and a file with non-planar z is rejected with a clear error.
3. **LJ vs LAMMPS (2D)**: monodisperse LJ (truncated and shifted at 2.5σ as in the code; in LAMMPS use `pair_style lj/cut 2.5` +
   `pair_modify shift yes`), N≈2000–4000, e.g. T*=1.0..1.5, ρ*=0.3 and 0.6 (state points in the liquid/gas 2D region; avoid solid).
   (a) Static test: generate a configuration with MC, evaluate the potential energy of the SAME configuration in the code
   and in LAMMPS (`dimension 2`, read_data with z=0 and box -0.5..0.5, `run 0`) → total energy agree to ≤1e-6 relative.
   (b) Statistical test: NVT MC averages of U/N and P (code's virial pressure) vs a LAMMPS 2D NVT MD run (Nose-Hoover or Langevin, `fix enforce2d`) at the same T,ρ:
   agree within combined statistical error (~1%). Also one NPT MC run at the LAMMPS-NPT-equivalent P: density agrees within ~1%.
4. **Hard disks vs EoS**: monodisperse HS (σ=1) NVT at packing fractions η=πρσ²/4 = 0.1, 0.3, 0.5 (fluid): code's pressure
   Z=βP/ρ compared with Henderson (1975) EoS Z=(1+η²/8)/(1-η)² (accurate to ~1% in the fluid; also matches B2=2η, B3=3.128η²)
   – if you know the more accurate Kolafa–Rottner (2006) or Santos–López de Haro–Yuste EoS use it as well, but do not invent coefficients.
   NPT HS: at reduced pressure βPσ²=… (pick values giving η≈0.3, 0.5 from the EoS) the equilibrium density matches within ~1%.
   Additionally cross-check with a small independent pure-Python/NumPy (or numba) hard-disk MC (N=256, event-free Metropolis)
   at η=0.3 and 0.5 where the contact-value pressure agrees within errors. Also HS binary mixture sanity (2 species, e.g. σ=1, 1.4):
   no overlaps in final configuration (check with Python) and density/pressure finite and reasonable.
5. **g(r) normalisation / contact value** sanity for HS: g(σ+) extrapolated reproduces Z via 1+2ηg for monodisperse case (same test as 4).
6. **AVBMC in 2D**: a detailed-balance/consistency test analogous to existing 3D ones (see
   `/home/elomba/MC_Checkerboard/test_cases/lj_avbmc_validation`, `avbmc_detailed_balance` for what was done in 3D): run LJ 2D
   with AVBMC on and off at the same state point (T*≈0.8–1.0, ρ*≈0.2–0.4): U/N and P (or density in NPT) must agree
   within statistical error. If an existing test is too heavy to port, do this comparison.
7. **HMC 2D** (TABLE model, LJ table via `libpot.py`/`utils`, as in `examples/HMC_table_mixture` but 2D monodisperse or binary,
   z=0): short run works, LAMMPS stays in 2D (check the LAMMPS log: `dimension 2`), acceptance reasonable, U/N and P agree with plain MC
   within error.
8. **Swap moves**: binary LJ 2D with swaps on/off: same averages within error.
9. Existing examples: provide at least `examples/HS2D`, `examples/LJ2D`, `examples/TABLE2D` (inputs `datos.nml` + `data.atoms` with z=0)
   that run; delete/replace the 3D examples that no longer apply (keep a note in examples/README.md).

Report back: list of files changed, per-test numbers (measured vs reference with errors), anything not done or
deviating from this plan, and the exact commands to reproduce.
