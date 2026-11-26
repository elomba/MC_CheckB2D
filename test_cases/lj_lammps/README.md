# 3. Shifted LJ versus 2D LAMMPS

Run `/usr/bin/python3 -B test_cases/lj_lammps/reference.py` followed by `/usr/bin/python3 -B test_cases/acceptance.py lj_lammps`. Add `--host` for the static CPU comparison. The GPU test writes an equilibrated MC configuration, reads its restart into both engines, and compares total energies.

The supplemental static check used identical LAMMPS-produced configurations of 2,304 particles at reduced temperature 1.5.

| ρ | MC CPU total U | LAMMPS total U | CPU minus LAMMPS | Relative error |
| --- | ---: | ---: | ---: | ---: |
| 0.3 | -1611.46957181 | -1611.46961350 | +0.00004169 | 2.59×10⁻⁸ |
| 0.6 | -3163.66355808 | -3163.66431687 | +0.00075879 | 2.40×10⁻⁷ |

The reference MD used a 2.5σ shifted cutoff, 30,000 equilibration steps, and 120,000 production steps.

| Ensemble | LAMMPS U/N | LAMMPS P | LAMMPS ρ |
| --- | ---: | ---: | ---: |
| NVT at ρ=0.3 | -0.678132 ± 0.000772 | 0.533990 ± 0.000750 | 0.3 |
| NVT at ρ=0.6 | -1.363447 ± 0.000334 | 1.953301 ± 0.002626 | 0.6 |
| NpT at P=1.95330115 | -1.363544 ± 0.000728 | 1.953485 ± 0.000953 | 0.600092 ± 0.000206 |

The MC-generated static configuration and MC NVT/NpT statistical comparisons require a CUDA device. [Full references](reference.json) · [Static host comparison](host_results.json) · [CUDA attempt](results.json)
