# Addendum: true 2D cell structure (supersedes the "Nl_Cell(2)=4 / 26 neighbours" part of PLAN_2D.md)

The user requires the linked-cell and checkerboard algorithms to be genuinely 2D:
**8 neighbour cells (3x3 stencil) and 4 checkerboard sets**, not 26 / 8.
Everything else in PLAN_2D.md (z pinned to 0, Lz=1, I/O conventions, area NPT, 2D pressure, AVBMC disk, HMC dimension 2) stays.
Keep the 3D *data layout* of particles (r(3N), Sphere_Cell stride ndim+4 with z component = scaled 0.5 / real 0), only the cell topology changes.

## Step 0 (do first)
Commit the current working tree (embedded 2D with 26 neighbours, tests running on it) as a baseline commit
`Embedded 2D port (26-neighbour cells, Nl_Cell(2)=4)`. Add `test_cases/*/work/` and `bin/`, `src/build/` to `.gitignore`.
Do NOT stage `test_cases/*/work`. (The acceptance run on this baseline is in progress by the reviewer; LJ/io already passed.)

## Required changes
1. `Cell` module (Definitions.cuf): add `Integer, Parameter :: nnb_cell = 8` (2D neighbours) and use it everywhere the literal 26
   (and 26*3 for DR_Cell, 25 loop bounds, `0:25`/`1,26` loops) appears: Subsweep_Energy_CUDA.cuf (~168 occurrences: every
   `Map_Cell(0:Ntot_Cell*26-1)`, `DR_Cell(0:Ntot_Cell*26*3-1)`, `Indx_Cell*26`, `*26*3`, `Do ICell=0,25` etc.), InitializeCheckerboard.cuf,
   UpdateCheckerboard.cuf, mod_clusters.cuf (gpu_graf_cell, gpu_adj_cell, ...), mod_avbmc.cuf, lammps_hmc_wrapper.cuf, energy.cuf, Volume_move.cuf, CB_system_energy_gpu.cuf, Tools.cuf.
   Use `grep -n -E '\b(26|25|27)\b'` and `grep -n 'Map_Cell\|DR_Cell'` across src/*.cuf to find all of them; none may remain.
   Map_Cell(0:Ntot_Cell*8-1); DR_Cell keeps 3 components per neighbour (dz=0): DR_Cell(0:Ntot_Cell*8*3-1).
2. Cell grid: `Nl_Cell(2)=1` (not 4), `Ntot_Cell=Nl_Cell(0)*Nl_Cell(1)`; the z index of every cell is 0 (ICell/Get_Cell_Indices must keep working with Nl(2)=1).
   Neighbour map: the 8 in-plane neighbours (dx,dy)∈{-1,0,1}²\{(0,0)} with periodic wrap, dz=0. Nl_Cell(0), Nl_Cell(1) even and >=4
   (2 → fatal "system too small", as now) so the 8 neighbours are distinct. Remove all z-related size checks again.
3. Checkerboard: `Nset_Cell=4`, `Nsubset_Cell=Ntot_Cell/4`, `Indx_Set(4,2or3)` = (0,0),(0,1),(1,0),(1,1) parity in x,y; List_CB built over x,y only.
   Replace every hard-coded 8 sets (loops over sets, CB_Set allocations, `Nset_cell=8`, random set ordering/shuffles, subset sizes) by `Nset_Cell`.
   Look at the existing `If(ndim == 2)` stub in InitializeCheckerboard.cuf: it is incomplete/buggy (Offset_CB(0:1), List_CB not allocated) – write it properly, driven by a module constant (e.g. `ndim_phys == 2`).
   Check the loop in List_CB construction: the current `Indx_x = Indx_x + Ix` accumulation looks wrong (accumulates across iterations); verify the sets are a correct partition of all cells and that two cells of the same set are never neighbours (add a host assertion/self-test in debug at init).
4. Shift_Cells.cuf: random cell-boundary shift only in x,y (z shift = 0); Offset_CB size 2 or 3 consistently with kernels.
5. Atom→cell assignment (everywhere cells are built: InitializeCheckerboard, UpdateCheckerboard, kernels that move atoms between cells, mod_avbmc insert/delete, Volume_move rebuild, swap): iz=0 always; no z cell arithmetic.
6. `Nat_Cell_max`: keep the 2D area-based estimate.
7. Cluster analysis / DBSCAN (mod_clusters.cuf): neighbour loops use 8 cells; all distance computations use dx,dy only (slice vectors to 1:2 — see the lesson in
   `/home/elomba/trj_analysis/Changelog.md`: never evaluate Dot_product/minimum-image on uninitialised 3rd components). Reference implementation of 2D/3D linked cells and DBSCAN, 2D-aware:
   `/home/elomba/trj_analysis/src/core/cells.cuf` (`nn = 3**ndim` → 9 incl. self) and `/home/elomba/trj_analysis/src/modules/clusters.cuf`. Read them and mirror their 2D handling.
   Default `minPts` in 2D should be 2*ndim+1 = 5 when not given (document), border/asymmetry detection (`asym_threshold`) must use 2D geometry: audit it (angular/solid-angle or centre-of-mass-based criteria assuming 3D, e.g. 1/3 factors, 4π) and fix.
   AVBMC target search / surface-bias neighbour counting: 2D too (8 neighbour cells; "surface" bias thresholds must be 2D-consistent; document any that remain heuristics).
8. Energy kernels, virial, swap kernels, per-atom energy kernels: all neighbour loops over 8; no kernel may still reference ICell>7.
9. The dz term may stay in distance expressions (dz=0 exactly) – fine and cheap. But make sure minimum-image in z cannot produce nonzero dz.
10. Docs: README/INSTALL/Changelog: say "8 neighbour cells, 4 checkerboard sets"; remove mention of the 4-cell z hack.

## Build without clobbering the reviewer's running tests
The reviewer is running `bin/MCCB-gpu-v3` right now. Build into a separate dir:
`cd /home/elomba/MC_CheckB2D/src && make v3 -j8 LAMMPS_DIR=$HOME/lammps_previous BINDIR=/home/elomba/MC_CheckB2D/bin_dev`
(make sure the Makefile's use of BINDIR works with a command-line override; `bin_dev/` into .gitignore). The reviewer swaps binaries later.
You cannot run on the GPU in your sandbox: the build + host-side checks (`test_cases/build_host_checks.sh`, host acceptance) are what you can do;
add host-side checks for the new topology: a Python or Fortran host test that builds the 8-neighbour map and the 4 sets for several (Nx,Ny) (e.g. 4x4, 6x8, 10x12, 64x64)
and asserts: each cell has 8 distinct neighbours, neighbour relation symmetric, each cell appears in exactly one set, no two cells of the same set are neighbours
(or share a neighbour such that concurrent moves in one set could conflict, per the checkerboard rule of the original 3D code: cells of the same set are ≥2 cells apart).
Also make the performance obvious: report number of neighbour-cell visits per cell (8 vs 26).

## Acceptance (the reviewer runs these on the GPU afterwards)
Same tests 1-9 of PLAN_2D.md must pass; results must agree statistically with the embedded-2D baseline (LJ U/N and P, HS Z, etc.).
Report: files changed, remaining occurrences of 26/8-set assumptions (should be none), what you could and could not verify without GPU, commit hashes.
