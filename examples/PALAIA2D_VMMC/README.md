# Four-patch Palaia–Šarić SSP mixture

The example starts from a seeded random configuration of 400 A and 400 B
particles, with a periodic square of side $L=\sqrt{400/0.03}\approx115.47$
in units of the WCA diameter $\sigma$. All center separations are at least
$\sigma$. The planar particles carry four equally spaced patches, at
$0.475\sigma$ from each center. Only unlike species bind. The bond depth
is $8k_BT$ at $T=1$, in the intermediate-binding regime studied
for equal-composition square clusters by Palaia and Šarić.
[J. Chem. Phys. 156, 194902 (2022)](https://doi.org/10.1063/5.0087769)

The input uses $\sigma_{\rm LJ}=2^{-1/6}\sigma$, so the WCA minimum
distance is $\sigma$. The SSP epsilon matrix sets the core depth to 10.
The radial offset factor is $0.475/2^{-1/6}$, and
`sigp_factor=0.05` and `Rcp_factor=0.15` set the two radii in Eq. (2).
The center–center cosine tail is disabled with `epsp_factor=0`.
The AVBMC proposal graph uses a center cutoff of $1.10\sigma$.
The reported bond graph uses unlike patch sites within $0.15\sigma$.

Each namelist uses the same `data.atoms` and eight single-particle
attempts per particle per sweep. VMMC adds 800 pseudocluster attempts
every 10 sweeps. AVBMC adds 50 attempts every 100 sweeps, with 10
Rosenbluth trials in each direction. Run from an independent working
directory for each mode because the executable writes fixed output names.

| Mode | Input |
| --- | --- |
| Plain checkerboard MC | `datos.nml` |
| Checkerboard MC and AVBMC | `datos_avbmc.nml` |
| Checkerboard MC and VMMC | `datos_vmmc.nml` |
| Checkerboard MC, AVBMC and VMMC | `datos_both.nml` |

```bash
export MCCB_BIN="$PWD/bin_vmmc/MCCB-gpu-v3"
case_dir="$PWD/examples/PALAIA2D_VMMC"
for mode in plain avbmc vmmc both; do
    run_dir="$PWD/bin_vmmc/palaia-$mode"
    mkdir -p "$run_dir"
    cp "$case_dir/data.atoms" "$run_dir/"
    input=datos.nml
    if [ "$mode" != plain ]; then input="datos_$mode.nml"; fi
    cp "$case_dir/$input" "$run_dir/"
    (cd "$run_dir" && "$MCCB_BIN" "$input" 0 > mc.log 2>&1)
done
```

The two-seed acceptance benchmark analyzes the unlike patch bond graph
and reports the first sampled frame with a periodic winding or a largest
cluster containing more than half the particles. A host-only screen of bond depths 6, 7 and 8 kT
used the same initial configuration and 50,000 VMMC batches of 800
attempts. The largest sampled fractions were 1.0%, 2.75% and 15.25%,
respectively, with zero winding events. The example uses 8 kT based on
that screen. Continuing that state from its checkpoint first crossed
the majority-cluster threshold at cumulative batch 89,000, with 509
of 800 particles in the largest component. Through batch 150,000,
the largest component reached 609 particles (76.125%), with zero
periodic winding events. The four-way benchmark requires a CUDA device to
measure whether it reaches the threshold and how long each method takes.
See the [VMMC validation instructions](../../test_cases/vmmc/README.md).
