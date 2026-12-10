# Plan: port Option C (long-range Yukawa corrector) from MC_Checkerboard 3D to MC_CheckB2D

Reference implementation: `/home/elomba/MC_Checkerboard` (commits 37b2cba, 268cb91; files
`src/mod_longrange.cuf`, `src/Main.cuf`, `src/MCsweep_Checkerboard.cuf`, `src/Read_input_data_nml.cuf`,
`src/Tools.cuf`, `src/mod_clusters.cuf`, `src/Makefile`, `test_cases/longrange_option_c/`, Changelog and README sections).
Use `git diff v2.10.1..HEAD -- src` there to see every change. Target: `/home/elomba/MC_CheckB2D` (v1.3.1).

## Scope
In: NVT only; shifted Yukawa between selected particle centres, 2D minimum image (x,y only, z=0 plane);
block Metropolis correction of the short-range MC (`n_block` whole sweeps, `lr_subsweeps` = 1, 2, 4 sub-sweeps
of the 4-sublattice checkerboard); `lr_mode` correct/measure; host and CUDA energy+virial in double precision;
rollback; statistics report; restart-file output of the namelist; thermodynamic averages that include the
Yukawa energy and virial; correction of swap, AVBMC and VMMC batches as separate blocks.
Out (document as unsupported, abort with a clear message): NpT with Yukawa; HMC with nonzero Yukawa.

## 2D-specific points (do not copy the 3D code blindly)
1. Geometry: positions are `r(0::ndim)` with ndim=2 (z plane stored separately for `orient_3d`); box `Box(0:1)`;
   distance and `rc <= min(Box)/2` use x,y only. Energy keeps the 3D form
   `U = temp*A*[exp(-kappa r)/r - exp(-kappa rc)/rc]` (screened Coulomb of 3D charges confined to a plane).
2. Checkerboard: 2D has 4 sublattice sets (`Nset_Cell`=4, offsets 2x2), not 8. Allowed `lr_subsweeps` = 0, 1, 2, 4;
   a value k gives `4/k` blocks per iteration. Reversal/symmetrisation arguments must be re-derived for 4 sets.
3. Existing 2D features to keep working: area NpT (rejected with Yukawa), planar vs `orient_3d`, VMMC (`vmmc_alpha`),
   AVBMC, swaps, TABLE-only HMC.
4. Virial: 2D pressure uses area; Yukawa virial contribution is `W/(ndim*A)`-consistent with the existing 2D
   short-range virial convention (check `Tools.cuf`/energy code, do not assume the 3D factor).

## Steps
1. New `src/mod_longrange.cuf` (adapt dimension to 2; keep names, namelist `&LongRange_Params`, same defaults).
2. `Read_input_data_nml.cuf`: read, validate (`lr_validate` with 2D box), echo, write to restart input.
3. `MCsweep_Checkerboard.cuf`: `MCsweep(nsub, count_cells)` and the reversible swap-pass ordering for 4 sets.
4. `Tools.cuf`: `Accumulate_averages(..., total_energy)` optional argument.
5. `mod_clusters.cuf`: `run_cluster_analysis(istep, graph_only)` optional argument.
6. `Main.cuf`: block scheduling, energy snapshots and rollback (cells, `R`, `Q`, species, accumulators; recompute with
   `CB_system_energy_GPU(1)`), `lr_report`, `LR sample` line, equilibration/output/HMC interaction as in 3D.
7. `Makefile`: add module and dependencies.
8. Tests in `test_cases/longrange_option_c/` (2D versions of `test_yukawa.cuf`, `prepare.py`, `run.sh`, `summarize.py`):
   T0 option off is byte-identical to the current binary; T1 `yuk_A=0` byte-identical; T2 host/GPU agreement
   (<=1e-12 relative) and bit-exact rollback; T3 ensemble check against a reference run with the Yukawa in
   a tabulated potential (E/N, U_long/N, P within 3 standard errors, n_block 1,2,5 and lr_subsweeps 1,2,4);
   T4 `measure` statistics. Compile with the existing 2D Makefile (ARCH=v4 on ladon, v3 locally if available).
9. Docs: README section, Changelog `[Unreleased]`, `LongRange_Params` table. Do not bump the version.

## Acceptance criteria
- Builds cleanly; with `long_range=.false.` (default) outputs are byte-identical to the current 1.3.1 binary for
  a seeded LJ-table run and a seeded VMMC run.
- T2 and T3 pass as above; no regression in `test_cases` that already exist.
- No change outside the listed files; no commits (Claude reviews and commits).

## Verification (Claude, after Codex)
Review the diff against the 3D code, rebuild, rerun T0-T3 on the GPU node, check the byte-identity controls.
