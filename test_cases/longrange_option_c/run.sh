#!/usr/bin/env bash
# Each invocation writes to a fresh directory under LR_WORKDIR (default /tmp).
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
    all|controls|ensemble|measure|cpu|validation|controls_algos|rollback_algos|ensemble_algos) ;;
    *) printf 'Usage: %s [all|controls|ensemble|measure|cpu|validation|controls_algos|rollback_algos|ensemble_algos]\n' "$0" >&2
       exit 2 ;;
esac
output=$(mktemp -d "${LR_WORKDIR:-/tmp}/mccb2d-longrange.XXXXXX")
printf 'Validation output in %s\n' "$output"

run_case() {
    local case=$1 binary=${2:-"$option_bin"}
    if ! (cd "$work/$case" && "$binary" input.nml >run.log 2>&1) ||
        ! grep -q 'Simulation completely finished' "$work/$case/run.log"; then
        printf 'Case %s failed. See %s\n' "$case" "$work/$case/run.log" >&2
        grep -m 1 'ERROR STOP' "$work/$case/run.log" >&2 || true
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

run_algorithm_group() {
    local group=$1 work=$output/$1 case implementation
    if [[ $group == controls_algos ]]; then
        : "${baseline_bin:?Set BASELINE_BIN to the v1.3.1 build}"
    fi
    python3 "$here/prepare_algos.py" "$work" "$group" >"$output/$group.manifest"
    printf '%s: %s cases\n' "$group" "$(wc -l <"$output/$group.manifest")"
    while read -r case implementation; do
        if [[ $implementation == baseline ]]; then
            run_case "$case" "$baseline_bin"
        else
            run_case "$case"
        fi
    done <"$output/$group.manifest"
    python3 "$here/summarize_algos.py" "$work" "$group"
    if [[ $group == controls_algos ]]; then
        for case in swap avbmc vmmc-swap; do
            mkdir "$work/restart-$case"
            cp "$work/zero-$case/input-restart.nml" "$work/restart-$case/input.nml"
            cp "$work/zero-$case/data.restart" "$work/zero-$case"/base*.dat "$work/restart-$case/"
            run_case "restart-$case"
            printf 'T1 %s: zero-amplitude restart completed\n' "$case"
        done
    fi
}

if [[ $suite == *_algos ]]; then
    run_algorithm_group "$suite"
    exit
fi

work=$output/cases
python3 "$here/prepare.py" "$work"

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
if [[ $suite == all ]]; then
    for group in controls_algos rollback_algos ensemble_algos; do
        run_algorithm_group "$group"
    done
fi
