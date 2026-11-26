# 1. Clean v3 build

For the current build, see [the planar topology checks](../topology/README.md). For the embedded baseline, the Makefile built `bin/MCCB-gpu-v3` against `$HOME/lammps_previous` and the NVHPC NetCDF libraries. NVHPC emitted its warning about the CUDA architecture option on the plain LAMMPS Fortran wrapper. See [build.log](build.log) and [environment.log](environment.log).
