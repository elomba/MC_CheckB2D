# 4. Hard disks versus Henderson

Run `/usr/bin/python3 -B test_cases/hard_disks/reference.py` to generate the Henderson targets and independent 256-particle Python/NumPy Metropolis samples. Run `/usr/bin/python3 -B test_cases/acceptance.py hard_disks` for CUDA cases, or add `--host` to replay the independently sampled configurations through the production pressure estimator.

| η | Production estimator on independent samples, Z | Henderson Z | Independent Z | Relative difference from Henderson |
| --- | ---: | ---: | ---: | ---: |
| 0.1 | 1.2331 ± 0.0051 | 1.236111 | 1.2331 ± 0.0051 | 0.25% |
| 0.3 | 2.0694 ± 0.0101 | 2.063776 | 2.0697 ± 0.0101 | 0.27% |
| 0.5 | 4.1226 ± 0.0204 | 4.125000 | 4.1228 ± 0.0204 | 0.06% |

The Henderson NpT targets are `βPσ²=0.7883041773` and `2.6260565610` for densities `0.3819718634` and `0.6366197724`. The CUDA single-species NVT/NpT measurements and the binary-mixture overlap check require a device. [Independent MC and Henderson references](reference.json) · [Host estimator](host_results.json) · [CUDA attempt](results.json)
