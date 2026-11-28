"""Summarize Palaia coarsening trajectories and plot both time axes."""
import argparse
import json
from pathlib import Path
import shutil
import subprocess

import numpy as np


def write_report(directory, timings):
    records = {}
    for case in sorted(timings):
        data = np.genfromtxt(directory / case / "coarsening.csv", delimiter=",", names=True, ndmin=1)
        crossed = np.flatnonzero((data["largest_fraction"] > 0.5) | (data["winding"] > 0))
        record = {**timings[case], "max fraction": float(np.max(data["largest_fraction"])),
                  "wrapped": bool(np.any(data["winding"])), "last step": int(data["step"][-1]),
                  "first event step": None, "first event seconds": None}
        if len(crossed):
            record["first event step"] = int(data["step"][crossed[0]])
            record["first event seconds"] = float(data["wall_seconds"][crossed[0]])
        records[case] = record
    headers = ["Mode and seed", "First event sweep", "First event wall (s)", "Largest fraction", "Periodic winding",
               "Wall speed-up vs plain", "Sweep speed-up vs plain", "Process wall (s)",
               "VMMC CPU (s)", "Main-loop CPU (s)", "Main-loop CUDA events (s)"]
    lines = ["| " + " | ".join(headers) + " |", "|" + "|".join([" --- "]*len(headers)) + "|"]
    for case, record in records.items():
        mode, seed = case.split("_")
        base = records[f"plain_{seed}"]
        for unit in ("step", "seconds"):
            key = f"first event {unit}"
            if mode != "plain" and base[key] is not None and record[key]:
                record[f"speed-up {unit}"] = base[key]/record[key]
        values = (case, record["first event step"], record["first event seconds"], record["max fraction"],
                  "yes" if record["wrapped"] else "no",
                  record.get("speed-up seconds"), record.get("speed-up step"), record["process wall seconds"],
                  record["VMMC kernel CPU seconds"], record["main-loop CPU seconds"],
                  record["main-loop CUDA event seconds"])
        lines.append("| " + " | ".join("—" if v is None else f"{v:.4g}" if isinstance(v, float) else str(v)
                                        for v in values) + " |")
    (directory / "coarsening.md").write_text("\n".join(lines) + "\n")
    (directory / "coarsening.json").write_text(json.dumps(records, indent=2) + "\n")
    if shutil.which("gnuplot"):
        plot(directory, records)
    return records


def plot(directory, records):
    modes = ("plain", "avbmc", "vmmc", "both")
    colors = dict(zip(modes, ("#0072B2", "#D55E00", "#009E73", "#CC79A7")))
    commands = [
        "set terminal pngcairo size 1200,900 enhanced",
        'set output "coarsening.png"',
        'set datafile separator ","',
        'set multiplot layout 3,2 rowsfirst',
        "set grid",
    ]
    for row, field in enumerate(("Energy per particle", "Mean component size", "Largest component fraction")):
        commands.append(f'set ylabel "{field}"')
        for axis, xlabel in enumerate(("MC sweeps", "Main-loop wall seconds"), 1):
            commands.append(f'set xlabel "{xlabel}"')
            commands.append("set key" if row == 0 and axis == 2 else "unset key")
            traces = []
            labeled = set()
            for case in sorted(records):
                mode, seed = case.split("_")
                if mode not in modes or not seed.isdecimal():
                    raise ValueError(f"Invalid run name: {case}")
                label = f'title "{mode}"' if mode not in labeled else "notitle"
                traces.append(f'"{case}/coarsening.csv" using {axis}:{row+3} with lines '
                              f'lc rgb "{colors[mode]}" {label}')
                labeled.add(mode)
            if row == 2:
                traces.append('0.5 with lines dashtype 2 lc rgb "#888888" notitle')
            commands.append("plot " + ", ".join(traces))
    commands.append("unset multiplot")
    subprocess.run(["gnuplot"], cwd=directory, input="\n".join(commands), text=True, check=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, help="directory containing the eight run subdirectories")
    args = parser.parse_args()
    timings = json.loads((args.directory / "timings.json").read_text())
    write_report(args.directory, timings)
