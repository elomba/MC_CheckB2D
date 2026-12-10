#!/usr/bin/env bash
# Each invocation writes only to a fresh directory under /tmp.
set -euo pipefail

here=$(cd -- "$(dirname -- "$0")" && pwd)
repo=$(cd -- "$here/../.." && pwd)
suite=${1:-all}
arch=${ARCH:-v3}
option_bin=${OPTION_BIN:-"$repo/bin/MCCB-gpu-$arch"}
build_dir=${BUILD_DIR:-"$repo/src/build/$arch"}
baseline_bin=${BASELINE_BIN:-}
nvfortran=${NVFORTRAN:-nvfortran}
if ! command -v "$nvfortran" >/dev/null && [[ -z ${NVFORTRAN:-} ]]; then
    nvfortran=/opt/nvidia/hpc_sdk/Linux_x86_64/2025/compilers/bin/nvfortran
fi
export PYTHONDONTWRITEBYTECODE=1

case "$suite" in
    all|controls|ensemble|measure|cpu|validation) ;;
    *) printf 'Usage: %s [all|controls|ensemble|measure|cpu|validation]\n' "$0" >&2; exit 2 ;;
esac
work=$(mktemp -d /tmp/mccb2d-longrange.XXXXXX)
printf 'Validation output in %s\n' "$work"
python3 "$here/prepare.py" "$work/cases"
work=$work/cases

run_case() {
    local case=$1 binary=${2:-"$option_bin"}
    if ! (cd "$work/$case" && "$binary" input.nml >run.log 2>&1) ||
        ! grep -q 'Simulation completely finished' "$work/$case/run.log"; then
        tail -n 25 "$work/$case/run.log"
        return 1
    fi
}

reject_case() {
    local case=$1 message=$2
    if (cd "$work/$case" && "$option_bin" input.nml >run.log 2>&1) ||
        ! grep -Fq "$message" "$work/$case/run.log"; then
        tail -n 25 "$work/$case/run.log"
        return 1
    fi
    printf '%s: %s\n' "$case" "$message"
}

if [[ $suite == cpu || $suite == controls || $suite == ensemble || $suite == all ]]; then
    (cd "$work" && "$nvfortran" -cuda -gpu=cc75,cc86,cc89,cc90,cc120 -tp="x86-64-$arch" -I"$build_dir" \
        "$here/test_yukawa.cuf" "$build_dir/mod_longrange.o" -o test_yukawa)
fi
if [[ $suite == cpu || $suite == all ]]; then
    "$work/test_yukawa" host
fi
if [[ $suite == validation || $suite == all ]]; then
    reject_case invalid-npt 'NpT is unsupported with long_range enabled'
    reject_case invalid-hmc 'HMC with nonzero Yukawa is unsupported in 2D'
    reject_case invalid-sets 'lr_subsweeps must be 0, 1, 2, or 4'
    reject_case invalid-cutoff 'yuk_rc exceeds half the shortest xy edge'
    reject_case invalid-mode 'use correct or measure'
fi
if [[ $suite == controls || $suite == all ]]; then
    : "${baseline_bin:?Set BASELINE_BIN to the v1.3.1 build}"
    "$work/test_yukawa" gpu
    for variant in table vmmc; do
        run_case "baseline-$variant" "$baseline_bin"
        run_case "off-$variant"
        run_case "zero-$variant"
    done
    run_case rollback
    run_case rollback-sub
    python3 "$here/summarize.py" "$work" controls
    for variant in table vmmc; do
        original=$work/zero-$variant
        restart=$work/restart-$variant
        mkdir "$restart"
        cp "$original/input-restart.nml" "$restart/input.nml"
        cp "$original/data.restart" "$original/lj11.dat" "$restart/"
        run_case "restart-$variant"
    done
fi
if [[ $suite == ensemble || $suite == all ]]; then
    for case in reference correct-{1,2,5} correct-sub-{1,2,4}; do run_case "$case"; done
    (cd "$work/reference" && "$work/test_yukawa" trajectory >yukawa.dat)
    python3 "$here/summarize.py" "$work" ensemble
fi
if [[ $suite == measure || $suite == all ]]; then
    for case in measure-{1,2,5,10,50} measure-sub-{1,2,4}; do run_case "$case"; done
    python3 "$here/summarize.py" "$work" measure
fi
