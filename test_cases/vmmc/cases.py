"""Static, canonical sampling, and coarsening checks for virtual moves."""
import json
import os
import re
from time import perf_counter

import numpy as np

from fixtures import namelist, write_data, write_table
from lj_lammps.reference import block_stats
from patchy2d.cases import minimum_image, patch_frames, replicated_stats, write_mc
from vmmc import palaia

SEEDS = (34091, 72853, 91129)
# Optional extra statistics for sampling checks: MCCB_VMMC_SEEDS="1 2 3 ..." (default: SEEDS)
STUDY_SEEDS = tuple(int(x) for x in os.environ.get("MCCB_VMMC_SEEDS", "").split()) or SEEDS
SHELLS = (1.0, 1.10, 1.55)
ALIGNMENT = (-0.5, 0.5)


def angle_offsets(theta, count=4):
    angles = theta[:, None] + np.arange(count)*2*np.pi/count
    return 0.475*np.stack((np.cos(angles), np.sin(angles)), axis=-1)


def bond_graph(xy, theta, types, length):
    """Return connected-component sizes and whether any component winds in xy."""
    from scipy.spatial import cKDTree

    wrapped = np.mod(np.mod(xy, length), length)
    pairs = cKDTree(wrapped, boxsize=length).query_pairs(1.10, output_type="ndarray")
    pairs = pairs[types[pairs[:, 0]] != types[pairs[:, 1]]]
    a, b = pairs.T
    patch = angle_offsets(theta)
    shift = np.rint((wrapped[b]-wrapped[a])/length).astype(int)
    dr = wrapped[b]-wrapped[a]-length*shift
    sites = dr[:, None, None, :] + patch[b, None, :, :] - patch[a, :, None, :]
    bonds = np.min(np.sum(sites**2, axis=-1), axis=(1, 2)) < 0.15**2
    neighbors = [[] for _ in xy]
    for i, j, image in zip(a[bonds], b[bonds], shift[bonds]):
        neighbors[i].append((j, -image))
        neighbors[j].append((i, image))
    seen = np.zeros(len(xy), dtype=bool)
    image = np.zeros((len(xy), 2), dtype=int)
    sizes, winds = [], False
    for root in range(len(xy)):
        if seen[root]:
            continue
        seen[root] = True
        queue = [root]
        for i in queue:
            for j, offset in neighbors[i]:
                expected = image[i]+offset
                if seen[j]:
                    winds |= bool(np.any(image[j] != expected))
                else:
                    image[j] = expected
                    seen[j] = True
                    queue.append(j)
        sizes.append(len(queue))
    return np.array(sizes), winds


def radial_observables(radius, alignment):
    shells = np.digitize(radius, SHELLS)
    rotations = np.digitize(alignment, ALIGNMENT)
    return np.stack([shells == i for i in range(4)] +
                    [(rotations == i) & (radius < 1.10) for i in range(3)], axis=-1)


def observables(xy, theta, types, length, model):
    i, j = np.triu_indices(len(xy), 1)
    dr = minimum_image(xy[j]-xy[i], length)
    radius = np.linalg.norm(dr, axis=-1)
    if model == "LJ":
        # The tiny LJ diagnostic uses an LJ well with a cutoff of 1.6.
        bonded = radius < 1.35
        labels = np.arange(len(xy))
        for a, b in zip(i[bonded], j[bonded]):
            labels[labels == labels[b]] = labels[a]
        sizes = np.unique(labels, return_counts=True)[1]
        fractions = np.bincount(sizes, weights=sizes, minlength=5)[1:]/len(xy)
        return np.r_[fractions, np.mean(bonded), np.mean(radius < 1.60)]
    sizes, _ = bond_graph(xy, theta, types, length)
    fractions = np.bincount(np.minimum(sizes, 4), weights=sizes, minlength=5)[1:]/len(xy)
    if len(xy) > 3:
        return fractions
    unlike = types[i] != types[j]
    azimuth = np.arctan2(dr[:, 1], dr[:, 0])
    alignment = np.cos(4*(theta[i]-azimuth))
    return np.r_[fractions, radial_observables(radius[unlike], alignment[unlike]).mean(axis=0)]


def exact_pair(length, depth):
    """Boltzmann quadrature of two unlike SSP particles with four planar patches."""
    from numpy.polynomial.legendre import leggauss

    angle = (np.arange(96)+0.5)*np.pi/(2*96)
    patches = angle_offsets(angle)
    offsets = patches[None, :, None, :, :] - patches[:, None, :, None, :]
    nodes, weights = leggauss(24)
    free_area = length**2-np.pi*SHELLS[-1]**2
    free = np.r_[1.0, 0.0, radial_observables(np.array([2.0]), np.array([0.0]))[0]]
    totals = free_area*free
    edges = (0.5, 0.80, 0.90, 0.95, 1.0, 1.05, 1.10, SHELLS[-1])
    for lo, hi in zip(edges, edges[1:]):
        for radius, weight in zip(lo+(nodes+1)*(hi-lo)/2, weights*(hi-lo)/2):
            distances = np.linalg.norm(offsets+[radius, 0], axis=-1)
            phase = np.pi/2*np.clip((distances-0.05)/0.10, 0, 1)
            energy = 10*max(radius**-6-1, 0)**2 - depth*np.sum(
                np.where(distances < 0.15, np.cos(phase)**2, 0), axis=(2, 3))
            boltzmann = np.exp(-energy)
            indicators = radial_observables(np.full_like(angle, radius), np.cos(4*angle))
            values = np.r_[np.mean(boltzmann), np.mean(boltzmann*energy)/2,
                           np.mean(boltzmann.mean(axis=1)[:, None]*indicators, axis=0)]
            totals += 2*np.pi*radius*weight*values
    return totals[1:]/totals[0]


def host_run(runner, case, mode, nml="datos.nml"):
    code, log = runner.run(case, [str(runner.HOST), mode, nml], "host.log")
    assert code == 0, f"{case}: {log[-2000:]}"
    return log


def diagnostics(log):
    sizes = [[int(n), int(tried), int(acc)] for n, tried, acc
             in re.findall(r"VMMC_SIZE\s+(\d+)\s+(\d+)\s+(\d+)", log)]
    assert sizes and sum(row[2] for row in sizes) > 0
    return sizes


def static_checks(runner, host=False):
    results = {}
    length = 8.0
    # Along a patch axis, the site distance is center separation minus 0.95.
    for label, r, types in (("core", 0.90625, [1, 1]), ("flat", 0.9921875, [1, 2]),
                            ("tail", 1.046875, [1, 2]), ("outside", 1.109375, [1, 2]),
                            ("AA", 1.05, [1, 1]), ("BB", 1.05, [2, 2])):
        case = runner.work("vmmc_static", label)
        palaia.write_case(case, length, np.array([[0, 0], [r, 0]]), np.zeros(2),
                          types, count=4, depth=7, seed=SEEDS[0], steps=1,
                          eq=0, interval=1, mode="vmmc", nmoves=0, call_interval=1)
        if host:
            log = host_run(runner, case, "vmmc")
            energy = float(re.search(r"HOST_ENERGY_PRESSURE\s+(\S+)", log)[1])
            original = (case / "datos.nml").read_text()
            restart = (case / "input-restart.nml").read_text()
            for field in ("vmmc", "n_vmmc", "vmmc_nmoves", "vmmc_dmax", "vmmc_rotmax"):
                assert re.search(rf"\b{field}\s*=", restart, re.I), case
            # Re-read the controls and potential while restoring the original coordinates.
            (case / "restart-check.nml").write_text(re.sub(
                r"(data_file\s*=).*", r"\1 'data.atoms',", restart, flags=re.I))
            log = host_run(runner, case, "energy", "restart-check.nml")
            reloaded = float(re.search(r"HOST_ENERGY_PRESSURE\s+(\S+)", log)[1])
            assert abs(reloaded-energy) < 5e-6, (reloaded, energy)
            assert "SSP EPSILON MATRIX" in restart and "SSP EPSILON MATRIX" in original
        else:
            log = runner.mc(case)
            energy = float(re.search(r"Initial GPU energy =\s+(\S+)", log)[1])
            assert "VMMC host/GPU energy drift" not in log, case
        core = 10*max(r**-6-1, 0)**2
        phase = np.pi/2*np.clip((abs(r-0.95)-0.05)/0.10, 0, 1)
        target = core - (7*np.cos(phase)**2 if types == [1, 2] else 0)
        results[label + " energy"] = {"observed": energy, "reference": target,
                                     "passed": bool(abs(energy-target) < 1e-4)}

    if host:
        original = (case / "datos.nml").read_text()
        for name, before, after in (("n_vmmc", "n_vmmc=1", "n_vmmc=0"),
                                    ("vmmc_nmoves", "vmmc_nmoves=0", "vmmc_nmoves=-1"),
                                    ("vmmc_dmax", "vmmc_dmax=0.5", "vmmc_dmax=-0.5"),
                                    ("vmmc_rotmax", "vmmc_rotmax=0.55", "vmmc_rotmax=4")):
            (case / "invalid.nml").write_text(original.replace(before, after))
            code, log = runner.run(case, [str(runner.HOST), "energy", "invalid.nml"], "invalid.log")
            assert code and name in log, (name, log)
        results["invalid VMMC controls"] = {"passed": True}

    for model in ("TABLE", "LJG", "SSP"):
        case = runner.work("vmmc_static", model)
        length = 12.0
        xy = np.array([[-5.95, 0], [5.0, 0], [-0.5, 1.0], [0.55, 1.0]])
        control = dict(steps=1000, eq=0, nsave=5, ndump=5, seed=SEEDS[1])
        if model == "TABLE":
            write_data(case / "data.atoms", length, np.column_stack((np.ones(len(xy)), xy, np.zeros(len(xy)))))
            write_table(case / "pot11.dat")
            (case / "datos.nml").write_text(namelist(model, length=length, **control))
        else:
            # Nonzero x and y quaternion components exercise z-axis left multiplication.
            qo = np.tile(np.array([0.94, 0.11, 0.14, 0.27]), (len(xy), 1))
            qo /= np.linalg.norm(qo, axis=1)[:, None]
            write_mc(case, model, length, xy, qo, 2.0, orient_3d=True, rotation_max=0.4, **control)
        nml = case / "datos.nml"
        nml.write_text(nml.read_text().replace(
            "&Control_Params", "&Control_Params\n  vmmc=.true., n_vmmc=7, vmmc_nmoves=3,").replace(
            "Ecpu_check=.false.", "Ecpu_check=.true."))
        if host:
            log = host_run(runner, case, "vmmc")
            details = {"maximum absolute drift": float(re.search(r"VMMC_HOST_MAX_DRIFT\s+(\S+)", log)[1])}
        else:
            log = runner.mc(case)
            assert "VMMC host/GPU energy drift" not in log, case
            details = {}
        sizes = diagnostics(log)
        assert sum(row[1] for row in sizes) == 3*(control["steps"]//7), case
        results[model + (" host moves" if host else " GPU moves")] = {**details, "size histogram": sizes}
    return results


def study_input(case, label, mode, seed, eq, steps, interval):
    if label in ("LJ4", "TABLE4"):
        length = 7.2
        xy = np.array([[0, 0], [1.12, 0], [0.56, 0.97], [-2.5, -2.5]])
        types = np.ones(4, dtype=int)
        write_data(case / "data.atoms", length, np.column_stack((types, xy, np.zeros(4))))
        avbmc, vmmc = palaia.MODES[mode] if mode != "only" else (False, True)
        text = namelist("LJ" if label == "LJ4" else "TABLE", length=length, steps=steps, eq=eq, nsave=interval, ndump=interval,
                        seed=seed, temperature=0.35, avbmc=avbmc)
        text = text.replace("rangepp=2.5", "rangepp=1.6").replace(f"hmax={0.6/length}", f"hmax={0.12/length}")
        text = text.replace("Ecpu_check=.false.", "Ecpu_check=.true.").replace(
            "&Control_Params", f"&Control_Params\n  vmmc={'.true.' if vmmc else '.false.'}, "
            f"n_vmmc=1, vmmc_dmax={os.environ.get('MCCB_VMMC_DMAX','0.65')}, "
            f"vmmc_rotmax={os.environ.get('MCCB_VMMC_ROTMAX','0.7')},")
        if mode == "only":
            text = text.replace("Nmove=8", "Nmove=0")
        (case / "datos.nml").write_text(text)
        if label == "TABLE4":
            # The same shifted 12-6 LJ (cutoff 1.6) as LJ4, tabulated on an RSQ grid.
            rmin, rmax, count = 0.8, 1.6, 16001
            shift = 4.0*(rmax**-12-rmax**-6)
            with (case / "pot11.dat").open("w") as f:
                f.write(f"# Shifted LJ, cutoff {rmax}\n\n1_1\nN {count} RSQ {rmin} {rmax}\n\n")
                for k, rsq in enumerate(np.linspace(rmin**2, rmax**2, count), 1):
                    radius = np.sqrt(rsq)
                    f.write(f"{k} {radius:.14g} {4.0*(rsq**-6-rsq**-3)-shift:.14g} "
                            f"{24.0*(2.0*rsq**-6-rsq**-3)/radius:.14g}\n")
        return length, types, "LJ"

    if label == "SSP128":
        length, xy, theta, types = palaia.random_configuration(64, 64, seed)
        depth, call_interval = 2.5, 10
    else:
        n = int(label[-1])
        length = 5.5
        xy = np.array([[-2.55, 0], [1.92, 0], [0, 0.5]])[:n]
        theta = np.array([0.05, 0.12, 0.23])[:n]
        types = np.array([1, 2, 1])[:n]
        depth, call_interval = 5.0, 1
    palaia.write_case(case, length, xy, theta, types, count=4, depth=depth,
                      seed=seed, steps=steps, eq=eq, interval=interval,
                      mode="vmmc" if mode == "only" else mode, nmoves=0 if mode == "only" else 8,
                      call_interval=call_interval, dmax=0.85, rotmax=0.9, single_dmax=0.65, avbmc_attempts=5)
    return length, types, "SSP"


def check_equilibrium(runner, host=False):
    results = {}
    labels = os.environ.get("MCCB_VMMC_LABELS", "").split() or (("SSP2", "SSP3", "LJ4", "TABLE4") + (() if host else ("SSP128",)))
    for label in labels:
        modes = tuple(os.environ.get("MCCB_VMMC_MODES", "").split()) or (("plain", "only") if host else ("plain", "only", "vmmc", "both"))
        eq, steps, interval = (30000, 450000, 50) if host else (16000, 160000, 80)
        if label == "SSP128":
            eq, steps, interval = 10000, 40000, 200
        if label in ("LJ4", "TABLE4") and not host:
            eq, steps = 40000, 400000
        samples, sizes = {}, {}
        for mode in modes:
            replicates, histograms = [], []
            for seed in STUDY_SEEDS:
                case = runner.work("vmmc_sampling", f"{label}_{mode}_{seed}")
                length, types, model = study_input(case, label, mode, seed, eq, steps, interval)
                alpha = os.environ.get("MCCB_VMMC_ALPHA")
                if alpha and mode != "plain":
                    nml = (case / "datos.nml").read_text()
                    nml, count = re.subn(r"(vmmc_rotmax\s*=\s*[^,\n]+,)", lambda m: m[1] + f" vmmc_alpha={alpha},", nml, count=1)
                    assert count == 1, case
                    (case / "datos.nml").write_text(nml)
                n = len(types)
                if host:
                    log = host_run(runner, case, "vmmc_reference" if mode == "plain" else "vmmc")
                    data = np.loadtxt(case / "vmmc_host.dat")
                    xy = data[:, 3:3+3*n].reshape(-1, n, 3)[..., :2]*length
                    quat = data[:, 3+3*n:].reshape(-1, n, 4)
                    theta = 2*np.arctan2(quat[..., 3], quat[..., 0])
                    geom = [observables(x, a, types, length, model) for x, a in zip(xy, theta)]
                    stats = block_stats(np.column_stack((data[:, 1:3], geom)))
                else:
                    log = runner.mc(case)
                    assert "VMMC host/GPU energy drift" not in log, case
                    thermo = runner.mc_stats(case, eq)
                    geom = [observables(x, a, types, length, model) for step, x, a
                            in patch_frames(case / "trajectory.lammpstrj") if step > eq]
                    assert len(geom) == steps//interval, case
                    stats = np.vstack((thermo["U/N"], thermo["P"], block_stats(geom)))
                if mode != "plain":
                    histograms.append(diagnostics(log))
                replicates.append(stats)
            samples[mode] = replicated_stats(replicates)
            sizes[mode] = histograms

        names = ["U/N", "P", "size 1", "size 2", "size 3", "size >=4"]
        if model == "LJ":
            names += ["pair r<1.35", "pair r<1.60"]
        elif len(types) <= 3:
            names += [f"distance bin {i+1}" for i in range(4)] + [f"alignment bin {i+1}" for i in range(3)]
        for mode in modes[1:]:
            for metric, estimate, target in zip(names, samples[mode], samples["plain"]):
                results[f"{label} {mode} {metric}"] = runner.comparison(estimate, target, sigma=3)
            if label == "SSP2":
                quadrature = exact_pair(length, 5.0)
                for index, target in zip([0, *range(6, 13)], quadrature):
                    results[f"{label} {mode} quadrature {names[index]}"] = runner.comparison(
                        samples[mode][index], [target, 0.0], sigma=3)
        strong = sizes.get("only", []) if label in ("LJ4", "TABLE4") else []
        if strong:
            trials = sum(t for hist in strong for _, t, _ in hist)
            large = sum(a for hist in strong for n, _, a in hist if n > 2)
            results[label + " cluster-size coverage"] = {"histograms": sizes, "accepted size >2": large,
                                                    "fraction of attempts": large/trials,
                                                    "passed": large/trials > 0.001}
    if os.environ.get('MCCB_VMMC_DUMP'):
        import json
        json.dump(results, open(os.environ['MCCB_VMMC_DUMP'], 'w'), indent=1, default=str)
    return results


def efficiency(runner):
    from vmmc.report import write_report

    directory = runner.work("vmmc_efficiency", "runs")
    steps = int(os.environ.get("MCCB_VMMC_BENCHMARK_STEPS", "50000"))
    interval = 100
    if steps < interval or steps % interval:
        raise ValueError("MCCB_VMMC_BENCHMARK_STEPS must be a positive multiple of 100")
    results = {}
    eff_seeds = tuple(int(x) for x in os.environ.get("MCCB_VMMC_EFF_SEEDS", "").split()) or SEEDS[:2]
    for seed in eff_seeds:
        length, xy, theta, types = palaia.random_configuration(400, 400, seed)
        for mode in palaia.MODES:
            case = directory / f"{mode}_{seed}"
            case.mkdir(exist_ok=True)
            palaia.write_case(case, length, xy, theta, types, count=4, depth=palaia.DEPTH, seed=seed,
                              steps=steps, eq=0, interval=interval, mode=mode, cpu_check=False)
            start = perf_counter()
            log = runner.mc(case, env={**os.environ, "MCCB_SAMPLE_WALL_TIME": "1"})
            elapsed = perf_counter()-start
            assert "VMMC host/GPU energy drift" not in log, case
            times = {int(step): float(seconds) for step, seconds in re.findall(r"WALL_SAMPLE\s+(\d+)\s+(\S+)", log)}
            data = {int(row[0]): row[-1] for row in np.loadtxt(case / "run-data.dat", ndmin=2)}
            rows = []
            for step, coords, angles in patch_frames(case / "trajectory.lammpstrj"):
                if step not in data:
                    continue
                size, winds = bond_graph(coords, angles, types, length)
                rows.append((step, times[step], data[step], np.mean(size), np.max(size)/len(types), int(winds)))
            assert len(rows) == len(times) == steps//interval, case
            np.savetxt(case / "coarsening.csv", rows, delimiter=",", comments="",
                       header="step,wall_seconds,energy_per_particle,mean_cluster_size,largest_fraction,winding")
            host_times = re.findall(r"cpu_seconds=\s*(\S+)", log)
            results[f"{mode}_{seed}"] = {
                "process wall seconds": elapsed, "VMMC kernel CPU seconds": float(host_times[-1]) if host_times else 0.0,
                "main-loop CPU seconds": float(re.search(r"Total CPU Time spent in main loop =\s+(\S+)", log)[1]),
                "main-loop CUDA event seconds": float(re.search(r"Total GPU Time spent in main loop =\s+(\S+)", log)[1]),
            }
    (directory / "timings.json").write_text(json.dumps(results, indent=2) + "\n")
    return write_report(directory, results)
