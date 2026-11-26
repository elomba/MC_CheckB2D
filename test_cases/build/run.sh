#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../.."
mkdir -p test_cases/topology
make -C src v3 -j8 LAMMPS_DIR="$HOME/lammps_previous" BINDIR="$PWD/bin_dev" >test_cases/topology/build.log 2>&1
