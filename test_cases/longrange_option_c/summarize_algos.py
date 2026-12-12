#!/usr/bin/env python3
"""Check algorithm controls, rollback and independent-replica ensemble means."""

import argparse
from collections import Counter
import csv
import math
import os
from pathlib import Path
import re
from statistics import mean, pvariance, stdev

from prepare_algos import (ALGORITHMS, AVB_ATTEMPTS, BOX, CLUSTER_CUTOFF, COMPONENTS,
                           CONTROLS, FAMILIES, NATOMS, N_CONTROL, SAMPLE, SUITES,
                           ensemble_settings, rollback_sweeps, yukawa)
from summarize import TRACE, last_stats

OUTPUTS = ("run-data.dat", "movie.xyz", "trajectory.lammpstrj",
           "mclast_conf.lammpstrj", "data.restart")
LABELS = ("E/N", "U_long/N", "P", "f1", "f2", "f3", "f4+", "global x_A",
          "local x_A", "local x_A variance")


def controls(root):
    for algo in CONTROLS:
        off = root / f"off-{algo}"
        trace = TRACE.findall((off / "run.log").read_text())
        assert len(trace) == N_CONTROL // 10, (algo, len(trace))
        for mode, test in (("baseline", "T0"), ("zero", "T1")):
            other = root / f"{mode}-{algo}"
            names = OUTPUTS + (("input-restart.nml",) if mode == "baseline" else ())
            if algo == "avbmc":
                names += ("avbmc_diagnostics.csv",)
            for name in names:
                assert (off / name).read_bytes() == (other / name).read_bytes(), (test, algo, name)
            log = (other / "run.log").read_text()
            assert trace == TRACE.findall(log), (test, algo, "energy/pressure trace")
            print(f"{test} {algo}: 0 differences in {len(names)} files and {len(trace)} rows")
            if mode == "zero":
                stats = last_stats(log)
                assert stats["accepted"] == stats["blocks"] == N_CONTROL // 5, (algo, stats)
                assert stats["mean_dU"] == 0, (algo, stats)
                assert "&LONGRANGE_PARAMS" in (other / "input-restart.nml").read_text().upper()
                print(f"T1 {algo}: {int(stats['accepted'])}/{int(stats['blocks'])} blocks accepted")


def rollback(root):
    sweeps = rollback_sweeps()
    total = 0
    for algo in ALGORITHMS:
        has_sweeps = algo in ("swap", "vmmc", "combined")  # swap keeps one sweep per step
        blocks_per_step = len(COMPONENTS[algo]) + has_sweeps
        log = (root / algo / "run.log").read_text()
        stats = last_stats(log)
        rejected = int(stats["blocks"] - stats["accepted"])
        rejected_at_step = Counter(map(int, re.findall(r"^ LR rollback bit-exact at step (\d+)$", log, re.M)))
        verified = sum(rejected_at_step.values())
        assert stats["step"] == sweeps and stats["blocks"] == sweeps * blocks_per_step, (algo, stats)
        assert all(1 <= i <= sweeps and n <= blocks_per_step for i, n in rejected_at_step.items()), algo
        assert rejected == verified > 0, (algo, rejected, verified)
        print(f"{algo}: {verified} bit-exact rollbacks out of {int(stats['blocks'])} blocks")
        if algo == "avbmc":
            path = root / algo
            rows = (path / "data.atoms").read_text().split("Atoms # atomic\n", 1)[1].split()
            atoms = [(int(rows[i+1]), float(rows[i+2]), float(rows[i+3])) for i in range(0, len(rows), 5)]
            assert geometry((BOX, BOX), atoms, False)[4] == 1, "AVBMC must start entirely in tetramers"
            attempts = sum(n for _, n, _ in avbmc_counts(path, 0, sweeps))
            assert attempts == sweeps * AVB_ATTEMPTS, attempts
            first_committed = next((i for i in range(1, sweeps + 1) if i not in rejected_at_step), sweeps)
            print(f"avbmc: {attempts} attempts, at least {first_committed} targeted a cluster of size >2")
        total += verified
    minimum = 300 if os.environ.get("LR_SMOKE") != "1" else 200
    print(f"Total: {total} bit-exact rollbacks (minimum {minimum})")
    assert total >= minimum, total


def trajectory(path):
    with path.open() as stream:
        for header in stream:
            assert header.strip() == "ITEM: TIMESTEP", (path, header)
            step = int(next(stream))
            assert next(stream).strip() == "ITEM: NUMBER OF ATOMS", (path, step)
            count = int(next(stream))
            assert next(stream).startswith("ITEM: BOX BOUNDS pp pp"), (path, step)
            bounds = [tuple(map(float, next(stream).split())) for _ in range(3)]
            box = tuple(hi - lo for lo, hi in bounds[:2])
            columns = next(stream).split()[2:]
            assert columns[:6] == ["id", "mol", "type", "x", "y", "z"], (path, columns)
            atoms = [row.split() for row in (next(stream) for _ in range(count))]
            yield step, box, [(int(a[2]), float(a[3]), float(a[4])) for a in atoms]


def geometry(box, atoms, with_yukawa):
    count_a = sum(species == 1 for species, _, _ in atoms)
    assert len(atoms) == NATOMS and count_a == NATOMS // 2, (len(atoms), count_a)
    assert all(species in (1, 2) and math.isfinite(x) and math.isfinite(y)
               for species, x, y in atoms), atoms
    neighbors = [{i} for i in range(NATOMS)]
    ul = 0.0
    lx, ly = box
    for i, (species, x, y) in enumerate(atoms):
        for j in range(i + 1, NATOMS):
            other_species, other_x, other_y = atoms[j]
            dx = x - other_x
            dy = y - other_y
            distance_sq = (dx - lx * round(dx / lx)) ** 2 + (dy - ly * round(dy / ly)) ** 2
            if distance_sq < CLUSTER_CUTOFF**2:
                neighbors[i].add(j)
                neighbors[j].add(i)
            if with_yukawa and species == other_species == 1:
                ul += yukawa(math.sqrt(distance_sq))[0]
    fractions = [0] * 4
    unseen = set(range(NATOMS))
    while unseen:
        frontier = [unseen.pop()]
        size = 0
        while frontier:
            size += 1
            added = neighbors[frontier.pop()] & unseen
            unseen.difference_update(added)
            frontier.extend(added)
        fractions[min(size, 4) - 1] += size
    local = [sum(atoms[j][0] == 1 for j in group) / len(group) for group in neighbors]
    return (ul / NATOMS, *(n / NATOMS for n in fractions), count_a / NATOMS,
            mean(local), pvariance(local))


def samples(path, log, mode, eq, sweeps):
    expected = set(range(eq + SAMPLE, eq + sweeps + 1, SAMPLE))
    frames = {}
    for step, box, atoms in trajectory(path / "trajectory.lammpstrj"):
        # The final writer can append a configuration with an old step label.
        if step in expected and step not in frames:
            frames[step] = geometry(box, atoms, mode != "zero")
    assert frames.keys() == expected, (path, "missing trajectory steps", sorted(expected - frames.keys()))
    if mode == "correct":
        rows = re.findall(r"^ LR sample (\d+)\s+(\S+)\s+(\S+)\s+(\S+)", log, re.M)
        trace = {int(step): tuple(map(float, (e, ul, p))) for step, e, ul, p in rows if int(step) in expected}
    else:
        trace = {int(step): (float(e), frames[int(step)][0], float(p))
                 for step, e, p in (row.split() for row in TRACE.findall(log)) if int(step) in expected}
    assert trace.keys() == expected, (path, "missing trace steps", sorted(expected - trace.keys()))
    for step in sorted(expected):
        energy, ul, pressure = trace[step]
        ul_positions, *observables = frames[step]
        assert all(map(math.isfinite, (energy, ul, pressure))), (path, step, trace[step])
        assert math.isclose(ul, ul_positions, abs_tol=2e-6), (path, step, ul, ul_positions)
        yield energy, ul, pressure, *observables


def avbmc_counts(path, eq, sweeps):
    by_step = {eq: Counter(), eq + sweeps: Counter()}
    with (path / "avbmc_diagnostics.csv").open() as stream:
        for row in csv.DictReader(stream):
            step = int(row["step"])
            if step in by_step:
                key = (int(row["kernel"]), row["direction"])
                by_step[step][key] = (int(row["attempts"]), int(row["accepted"]))
    for step, counts in by_step.items():
        if step:
            assert len(counts) == 4, (path, step, counts)
    for kernel, direction in by_step[eq + sweeps]:
        key = (kernel, direction)
        attempts, accepted = by_step[eq + sweeps][key]
        prev_attempts, prev_accepted = by_step[eq].get(key, (0, 0))
        yield key, attempts - prev_attempts, accepted - prev_accepted


def integers(pattern, log, path):
    match = re.findall(pattern, log, re.M)
    assert match, (path, pattern)
    return tuple(map(int, match[-1]))


def diagnostics(path, log, algo, mode, eq, sweeps, counts):
    components = COMPONENTS[algo]
    if mode == "correct":
        total_steps = eq + sweeps
        expected = (0 if algo == "vmmc-only" else total_steps)
        expected += total_steps // 5 * sum(a in components for a in ("swap", "vmmc"))
        expected += total_steps // SAMPLE * ("avbmc" in components)
        stats = last_stats(log)
        assert stats["step"] == total_steps and stats["blocks"] == expected, (path, stats, expected)
        counts["lr", "attempts"] += expected
        counts["lr", "accepted"] += int(stats["accepted"])
    if "swap" in components:
        attempts, accepted = integers(r"Identity Swaps \(Production\): Attempted =\s*(\d+), Accepted =\s*(\d+)", log, path)
        counts["swap", "attempts"] += attempts
        counts["swap", "accepted"] += accepted
    if "avbmc" in components:
        avb = list(avbmc_counts(path, eq, sweeps))
        assert sum(attempts for _, attempts, _ in avb) == sweeps // SAMPLE * AVB_ATTEMPTS, (path, avb)
        for key, attempts, accepted in avb:
            counts[key, "attempts"] += attempts
            counts[key, "accepted"] += accepted
    if "vmmc" in components:
        pattern = r"^ VMMC step=(\d+) attempts=(\d+) accepted=(\d+)"
        step, attempts, accepted = integers(pattern, log, path)
        size_rows = [tuple(map(int, row)) for row in
                     re.findall(r"^ VMMC_SIZE\s+(\d+)\s+(\d+)\s+(\d+)$", log, re.M)]
        assert step == eq + sweeps and attempts == (step // 5) * (18 if algo == "vmmc-only" else 8), (path, step, attempts)
        assert sum(r[1] for r in size_rows) == attempts and sum(r[2] for r in size_rows) == accepted, path
        for size, by_size, accepted_size in size_rows:
            counts[size, "attempts"] += by_size
            counts[size, "accepted"] += accepted_size


def acceptance(counts, key):
    attempts, accepted = counts[key, "attempts"], counts[key, "accepted"]
    assert attempts > 0 and 0 <= accepted <= attempts, (key, attempts, accepted)
    return f"{accepted}/{attempts} ({accepted / attempts:.3f})"


def report_diagnostics(family, algo, counts, frames):
    components = COMPONENTS[algo]
    for key in ("lr", "swap"):
        if (key == "lr" and family.startswith("correct-")) or key in components:
            print(f"  {key} acceptance {acceptance(counts, key)}")
    if "swap" in components:
        assert counts["swap", "accepted"] > 0, family
    if "avbmc" in components:
        for direction in ("in", "out"):
            keys = [(kernel, direction) for kernel in (1, 2)]
            for key in keys:
                print(f"  AVBMC kernel={key[0]} {direction} acceptance {acceptance(counts, key)}")
            assert sum(counts[key, "accepted"] for key in keys) > 0, (family, direction)
    if "vmmc" in components:
        sizes = sorted({key for key, _ in counts if isinstance(key, int)})
        total = sum(counts[k, "attempts"] for k in sizes)
        for size in sizes:
            counts["vmmc", "attempts"] += counts[size, "attempts"]
            counts["vmmc", "accepted"] += counts[size, "accepted"]
        print(f"  VMMC acceptance {acceptance(counts, 'vmmc')}")
        print("  VMMC histogram size:accepted/attempted " + " ".join(
            f"{k}:{counts[k, 'accepted']}/{counts[k, 'attempts']}" for k in sizes))
        larger = sum(counts[k, "attempts"] for k in sizes if k > 2)
        accepted_larger = sum(counts[k, "accepted"] for k in sizes if k > 2)
        assert larger / total >= 0.001 and accepted_larger > 0, (family, larger, total, accepted_larger)
    if any(key in components for key in ("avbmc", "vmmc")):
        print(f"  production frames with clusters >2: {frames[0]}/{frames[1]}")
        assert frames[0] > 0, family


def ensemble(root):
    seeds, eq, sweeps = ensemble_settings()
    smoke = os.environ.get("LR_SMOKE") == "1"
    print(f"{'SMOKE ' if smoke else ''}ensemble: {seeds} seeds/arm, {eq} equilibration + "
          f"{sweeps} production sweeps, {sweeps // SAMPLE} frames/seed")
    results = {}
    for family in FAMILIES:
        mode, _, algo = family.partition("-")
        if family in ("reference", "plain-zero"):
            algo = "plain"
        if family == "plain-zero":
            mode = "zero"
        per_seed = []
        counts = Counter()
        clustered_frames = total_frames = 0
        for replica in range(seeds):
            path = root / f"{family}-{replica:02d}"
            log = (path / "run.log").read_text()
            values = list(samples(path, log, mode, eq, sweeps))
            per_seed.append([mean(metric) for metric in zip(*values)])
            diagnostics(path, log, algo, mode, eq, sweeps, counts)
            clustered_frames += sum(row[5] + row[6] > 0 for row in values)
            total_frames += len(values)
        result = [(mean(metric), stdev(metric) / math.sqrt(seeds)) for metric in zip(*per_seed)]
        results[family] = result
        print(f"{family}: " + ", ".join(f"{key}={avg:.8g} ± {se:.3g}" for key, (avg, se) in zip(LABELS, result)))
        if algo != "plain":
            report_diagnostics(family, algo, counts, (clustered_frames, total_frames))

    failures = []
    for mode, reference in (("correct", "reference"), ("zero", "plain-zero")):
        for algo in ALGORITHMS:
            family = f"{mode}-{algo}"
            for label, (a, ea), (b, eb) in zip(LABELS, results[family], results[reference]):
                se = math.hypot(ea, eb)
                z = abs(a - b) / se if se else (0.0 if a == b else math.inf)
                print(f"{family} vs {reference} {label}: z={z:.3f}")
                if z > 3:
                    failures.append((family, label, z))
    if failures:
        print(f"{len(failures)} comparisons exceed z=3" + (" (smoke only)" if smoke else ""))
    if not smoke:
        assert not failures, failures


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    parser.add_argument("suite", choices=SUITES)
    args = parser.parse_args()
    {"controls_algos": controls, "rollback_algos": rollback, "ensemble_algos": ensemble}[args.suite](args.work)
