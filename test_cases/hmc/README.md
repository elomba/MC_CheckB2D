# 7. TABLE HMC

Run `/usr/bin/python3 -B test_cases/acceptance.py hmc`. The on/off comparison uses the same shifted LJ table generated with `utils/libpot.py`. It checks the LAMMPS dimension, the data file plane, HMC acceptance, and agreement in U/N and P with plain MC. CUDA is required for the combined MC/HMC runs.

With `--host`, the production wrapper loaded TABLE in LAMMPS with `dimension 2` and `fix enforce2d`. The harness verified nonzero kinetic energy and actual xy motion. After 20 steps, all 64 particles had exactly zero z position and z velocity. Initial kinetic energy was `70.679063` versus a two-dimensional Maxwell mean of `64` and standard deviation of `8`. The Hamiltonian change was `+0.00038221`, giving a Metropolis probability of `0.999618` for that single trajectory. The executable also rejected SSP rigid-body HMC. [LAMMPS log](host_lammps.log) [Host results](host_results.json) · [CUDA attempt](results.json)
