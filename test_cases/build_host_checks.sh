#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
nvfortran=${NVFORTRAN:-/opt/nvidia/hpc_sdk/Linux_x86_64/2025/compilers/bin/nvfortran}
lammps_dir=${LAMMPS_DIR:-"$HOME/lammps_previous"}
netcdf_dir=${NETCDF_DIR:-/usr/local/netcdf-nv}
bindir=${BINDIR:-"$(pwd)/../bin_dev"}
builddir=${BUILDDIR:-../src/build/v3}
mkdir -p "$bindir"
objects=()
for object in "$builddir"/*.o; do
    [[ ${object##*/} == Main.o ]] || objects+=("$object")
done
"$nvfortran" -cuda -gpu=cc75,cc86,cc89,cc90,cc120 -cudalib=curand -tp=x86-64-v3 -I"$builddir" -I"$netcdf_dir/include" \
  host_checks.cuf "${objects[@]}" -L"$lammps_dir/build" -llammps \
  -L"$netcdf_dir/lib" -lnetcdff -lnetcdf -o "$bindir/host_checks"
