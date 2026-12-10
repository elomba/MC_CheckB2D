#!/usr/bin/env python3
"""Check the controls, ensemble agreement and measure statistics."""

import argparse
import math
from pathlib import Path
import re
from statistics import mean, stdev, variance

from prepare import ENSEMBLE_CASES, MEASURE_CASES

TRACE = re.compile(r"^\s+(\d+\s+[-\d]+\.\d{8}\s+[-\d]+\.\d{6})\s+", re.M)
EQUILIBRATION = 10000


def last_stats(log):
    lines = re.findall(r"^ LR final step=.*$", log, re.M)
    # Fortran ES edit descriptors drop the "E" for three-digit exponents (8.8213499-273).
    return {key: float(re.sub(r"(\d)([+-]\d{3})$", r"\1E\2", value))
            for key, value in re.findall(r"(\w+)=\s*(\S+)", lines[-1])}


def samples(path, reference):
    log = (path / "run.log").read_text()
    if reference:
        ul = {}
        for step, energy in (line.split() for line in (path / "yukawa.dat").read_text().splitlines()):
            # The legacy writer can append the final frame under an existing step.
            ul.setdefault(int(step), float(energy))
        rows = [line.split() for line in TRACE.findall(log)]
        values = {int(i): (float(e), ul[int(i)], float(p)) for i, e, p in rows if int(i) > EQUILIBRATION}
    else:
        rows = re.findall(r"^ LR sample (\d+)\s+(\S+)\s+(\S+)\s+(\S+)", log, re.M)
        values = {int(i): tuple(map(float, cols)) for i, *cols in rows}
    return [values[i] for i in sorted(values) if i > EQUILIBRATION]


def batch_stats(values, size=20):
    means = [mean(values[i : i + size]) for i in range(0, len(values) - size + 1, size)]
    assert len(means) >= 10, "too few complete statistical batches"
    return mean(means), stdev(means) / math.sqrt(len(means))


def compare_ensemble(root):
    labels = ("E_total/N", "U_long/N", "P")
    results = {}
    for case in ENSEMBLE_CASES:
        values = samples(root / case, reference=(case == "reference"))
        assert len(values) == 400, (case, len(values))
        results[case] = [batch_stats(series) for series in zip(*values)]
        rate = 1.0 if case == "reference" else last_stats((root / case / "run.log").read_text())["rate"]
        print(case, f"acceptance={rate:.6f}", *(f"{name}={m:.8g} ± {se:.2g}" for name, (m, se) in zip(labels, results[case])))
    failures = []
    for case in ENSEMBLE_CASES[1:]:
        for label, (a, ea), (b, eb) in zip(labels, results["reference"], results[case]):
            z = abs(a - b) / math.hypot(ea, eb)
            print(f"T3 {case} {label}: {z:.2f} combined standard errors")
            if not z <= 3.0:
                failures.append((case, label, z))
    assert not failures, failures


def controls(root):
    outputs = ("run-data.dat", "movie.xyz", "trajectory.lammpstrj", "mclast_conf.lammpstrj", "data.restart")
    for variant in ("table", "vmmc"):
        off = root / f"off-{variant}"
        off_trace = TRACE.findall((off / "run.log").read_text())
        assert len(off_trace) == 6, (variant, off_trace)
        for test, prefix in (("T0", "baseline"), ("T1", "zero")):
            expected = root / f"{prefix}-{variant}"
            names = outputs + ("input-restart.nml",) if test == "T0" else outputs
            for name in names:
                assert (off / name).read_bytes() == (expected / name).read_bytes(), (test, variant, name)
            log = (expected / "run.log").read_text()
            assert off_trace == TRACE.findall(log), (test, variant)
            print(f"{test} {variant}: 0 byte differences in {len(names)} files and {len(off_trace)} energy/pressure rows")
            if test == "T1":
                zero = last_stats(log)
                assert zero["accepted"] == zero["blocks"] == 12 and zero["mean_dU"] == 0.0, zero
                assert "&LONGRANGE_PARAMS" in (expected / "input-restart.nml").read_text().upper()
                print(f"T1 {variant}: {int(zero['accepted'])}/{int(zero['blocks'])} blocks accepted")

    for case, blocks in (("rollback", 40), ("rollback-sub", 240)):
        log = (root / case / "run.log").read_text()
        stats = last_stats(log)
        rejected = int(stats["blocks"] - stats["accepted"])
        verified = len(re.findall(r"^ LR rollback bit-exact at step ", log, re.M))
        assert stats["blocks"] == blocks and rejected == verified > 0, (case, stats, verified)
        print(f"T2 {case}: {verified} bit-exact rollbacks out of {blocks} blocks")


def measure(root):
    print("T4 case blocks mean_dU sd_dU gaussian mean_Metropolis actual")
    for case, blocks in MEASURE_CASES.items():
        log = (root / case / "run.log").read_text()
        stats = last_stats(log)
        proposals = re.findall(r"^ LR proposal (\d+) dU=\s*(\S+) beta_dU=\s*(\S+)", log, re.M)
        assert [int(row[0]) for row in proposals] == list(range(1, blocks + 1)), case
        changes = [float(row[1]) for row in proposals]
        reduced = [float(row[2]) for row in proposals]
        assert all(math.isclose(x / 0.75, y, rel_tol=1e-13) for x, y in zip(changes, reduced)), case
        assert stats["accepted"] == stats["blocks"] == blocks and stats["rate"] == 1, (case, stats)
        expected = {
            "mean_dU": mean(changes),
            "var_dU": variance(changes),
            "sd_dU": stdev(changes),
            "gaussian": math.exp(-0.5 * variance(reduced)),
            "mean_Metropolis": mean(math.exp(-max(0, x)) for x in reduced),
        }
        for key, value in expected.items():
            assert math.isclose(stats[key], value, rel_tol=1e-7, abs_tol=1e-13), (case, key, stats[key], value)
        print(case, blocks, *(stats[key] for key in ("mean_dU", "sd_dU", "gaussian", "mean_Metropolis", "rate")))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    parser.add_argument("suite", choices=["controls", "ensemble", "measure"])
    args = parser.parse_args()
    {"controls": controls, "ensemble": compare_ensemble, "measure": measure}[args.suite](args.work)
