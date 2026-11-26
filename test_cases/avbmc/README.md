# 6. Disk AVBMC

Run `/usr/bin/python3 -B test_cases/acceptance.py avbmc` to compare LJ at ρ=0.25 and T=1.0 with AVBMC off and on. The driver also checks that IN and OUT moves both accept. These measurements require CUDA.

With `--host`, the production proposal routine generated 100,000 positions each inside and outside a periodic disk of radius 1.5. All 200,000 positions were in the correct region at exactly z=0. The mean interior squared radius was `1.127129 ± 0.002058`, compared with the uniform-disk target `1.125` (0.189% relative difference). [Host results](host_results.json) · [CUDA attempt](results.json)
