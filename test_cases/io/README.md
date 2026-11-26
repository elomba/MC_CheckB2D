# 2. Planar I/O

Run `/usr/bin/python3 -B test_cases/acceptance.py io` from the checkout, or add `--host` after building the host harness. The Python verifier checks every atom in every frame, exact z bounds, the NetCDF origin and length, and 90° NetCDF cell angles.

The host checks wrote and verified 64 data atoms, two text trajectory frames, one final dump, two XYZ frames, and two NetCDF frames per case. Standard z bounds and input bounds of -3 to 3 produced the same output convention. The reader accepted the generated restart and rejected an input with a z spread of 0.01. The standard and wide cases both initialized a 4×4×4 grid with all 64 particles in cell layer 2 and 26 distinct neighbors per cell. The executable also rejected the nonplanar input. Full CUDA I/O is pending device access. [Host results](host_results.json) · [CUDA attempt](results.json)
