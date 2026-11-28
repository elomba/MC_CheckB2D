"""Planar patch fixtures, independent references and acceptance cases."""
import math
import re
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss

from fixtures import lattice, namelist
from lj_lammps.reference import block_stats, lammps

HERE = Path(__file__).resolve().parent
RMIN = 2**(1/6)
RIN, ROUT = 0.1*RMIN, 0.3*RMIN
OFFSET = 0.5
WIDTH = 0.25
CUTOFF = {"SSP": 1.5, "LJG": 1.75, "SB": 1.5}
SEEDS = (4129, 11267, 39233, 94751)


def axes(count):
    return np.arange(count)*2*np.pi/count


def random_configuration(count, density, seed, min_distance=0.91):
    rng = np.random.default_rng(seed)
    length = np.sqrt(count/density)
    xy = []
    while len(xy) < count:
        candidate = rng.uniform(-length/2, length/2, 2)
        if xy:
            delta = minimum_image(candidate - xy, length)
            if np.any(np.sum(delta**2, axis=1) < min_distance**2):
                continue
        xy.append(candidate)
    return length, np.array(xy), rng.uniform(0, 2*np.pi, count)


def minimum_image(delta, length):
    return delta - length*np.rint(delta/length)


def write_mc(case, model, length, xy, theta, depth, count=4, *,
             frozen=False, cpu=False, patch_z=0, torsions=0, qx=0, rotation_max=0.8,
             adaptive=False, avbmc_interval=100, types=None, orient_3d=False,
             patch_vectors=None, ref_vectors=None, angles=(), width=WIDTH, torsion_width=0.35,
             z_length=1.0, reference_3d=False, **params):
    text = namelist(model, length=length, **params).split("--- LJ SIGMA MATRIX ---")[0]
    # A negative auxiliary width selects the explicit patch-width and diameter sections.
    sigma_aux = -width if reference_3d else width
    text = text.replace("rangepp=2.5,", f"rangepp={CUTOFF[model]}, sigma_jon_aux={sigma_aux}, "
                        "Rc_factor=1.0, epsp_factor=0.0, eps_R=1.0, eps_CSW=1.0, rc_CSW=0.30, bool_tor=0,")
    text = text.replace("Ecpu_check=.false.", f"Ecpu_check={'.true.' if cpu else '.false.'}")
    text = text.replace("omax=0.5", f"omax={0 if frozen else rotation_max}")
    if frozen:
        text = text.replace(f"hmax={0.6/length}", "hmax=0.0")
    if orient_3d or reference_3d:
        orientation = "orient_3d=.true., " if orient_3d else ""
        text = text.replace("bool_tor=0,", f"{orientation}bool_tor={int(bool(angles))}, "
                            f"sigma_tor_jon={torsion_width},")
    if adaptive:
        text = text.replace("displ_update=.false.", "displ_update=.true.")
    if params.get("avbmc"):
        text = text.replace(f"ncluster={params['nsave']},", f"ncluster={avbmc_interval},")
    species = params.get("species", 1)
    if types is None:
        types = np.ones(len(xy), dtype=int)
    counts = [count] if species == 1 else [count, 3]
    text += "--- TOPOLOGY AND PATCH GEOMETRY DATA ---\n" + " ".join(map(str, counts)) + "\n"
    for patch_count in counts:
        for i, angle in enumerate(axes(patch_count)):
            vector = (np.cos(angle), np.sin(angle), patch_z if i == 0 else 0.0)
            if patch_vectors is not None:
                vector = patch_vectors[i]
            text += "".join(f"{value:12.8f}" for value in vector)
            if angles or reference_3d:
                # The 3D reader normalizes the reference vector even with zero torsion angles.
                ref = ref_vectors[i] if angles else (0.0, 0.0, 1.0)
                text += "".join(f"{value:12.8f}" for value in ref)
                text += f"   {len(angles):3d}" + "".join(f"{phi:12.6f}" for phi in angles)
            elif i == 0 and torsions:
                text += f"{0.:12.8f}{0.:12.8f}{1.:12.8f}   {torsions:3d}"
            text += "\n"
    site_count = sum(counts)
    text += "--- VPOT MATRIX ---\n" + ((" ".join([str(depth)]*site_count) + "\n")*site_count)
    if reference_3d:
        text += "-- sigmas_ang --\n" + "".join(f"{width:6.3f}"*n + "\n" for n in counts)
        text += "-- sigma_LJ --\n" + (f"{1.0:6.3f}"*species + "\n")*species
    (case / "datos.nml").write_text(text)
    data = f"Planar patch particles\n\n{len(xy)} atoms\n{len(xy)} ellipsoids\n{species} atom types\n\n"
    data += box_header(length, z_length) + "\nAtoms # ellipsoid\n\n"
    data += "".join(f"{i} {kind} 1 1.0 {x:.12f} {y:.12f} 0\n"
                    for i, (kind, (x, y)) in enumerate(zip(types, xy), 1))
    # The original 3D reader only recognises the exact line "Ellipsoids" (otherwise it silently keeps identity quaternions).
    data += ("\nEllipsoids\n\n" if reference_3d else "\nEllipsoids # quaternions\n\n")
    if np.ndim(theta) == 1:
        half_angle = theta/2
        quat = np.stack((np.cos(half_angle), np.zeros(len(xy)), np.zeros(len(xy)), np.sin(half_angle)), axis=1)
        quat[0, 1] = qx
    else:
        quat = theta
    for i, q in enumerate(quat, 1):
        data += f"{i} 1 1 1 " + " ".join(f"{value:.12f}" for value in q) + "\n"
    (case / "data.atoms").write_text(data)


def box_header(length, z_length=1.0):
    return ("".join(f"{-length/2:.12f} {length/2:.12f} {dim}lo {dim}hi\n" for dim in "xy") +
            f"{-z_length/2:.12f} {z_length/2:.12f} zlo zhi\n")


def write_rigid(case, length, xy, theta, count):
    data = f"Planar rigid molecules\n\n{len(xy)*(count+1)} atoms\n2 atom types\n\n"
    data += box_header(length) + "\nAtoms # molecular\n\n"
    atom = 0
    for mol, (center, angle) in enumerate(zip(xy, theta), 1):
        angles = angle + axes(count)
        offsets = OFFSET*np.stack((np.cos(angles), np.sin(angles)), axis=-1)
        for index, site in enumerate(np.vstack((center, center+offsets))):
            atom += 1
            data += f"{atom} {mol} {1 if index == 0 else 2} {site[0]:.12f} {site[1]:.12f} 0\n"
    (case / "rigid.data").write_text(data)


def lmp_ssp(case, length, xy, theta, count, depth, *, stage, **params):
    write_rigid(case, length, xy, theta, count)
    variables = dict(rmin=RMIN, rin=RIN, rout=ROUT, depth=depth, sites=count+1, **params)
    settings = "".join(f"variable {key} index {val:.16g}\n" for key, val in variables.items())
    lammps(case, settings + (HERE / "ssp_pair.in").read_text() +
           (HERE / f"ssp_{stage}.in").read_text(), stage)


def cosine_well(distance, inner, outer, depth):
    phase = np.pi/2*np.clip((distance-inner)/(outer-inner), 0, 1)
    return np.where(distance < outer, -depth*np.cos(phase)**2, 0)


def pair_energy(model, dx, dy, theta1, theta2, depth, count=4, dilation=1.0, scale_sites=False):
    """Evaluate the analytic potential with numpy broadcasting in the pair variables."""
    radius = np.hypot(dx, dy)
    inv6 = radius**-6
    if model == "LJG":
        shift = CUTOFF[model]**-12 - CUTOFF[model]**-6
        radial = 4*(inv6*(inv6-1)-shift)
        crossover = (0.5*(1+np.sqrt(1+4*shift)))**(-1/6)
        switch = 0.5*(1+np.tanh(1000*(radius-crossover)))
        phi = np.arctan2(dy, dx)
        sector = 2*np.pi/count
        a1 = (theta1-phi+sector/2) % sector - sector/2
        a2 = (theta2-phi-np.pi+sector/2) % sector - sector/2
        alignment = depth*np.exp(-(a1*a1+a2*a2)/(2*WIDTH**2))
        return np.where(radius < CUTOFF[model], radial*(1-switch+switch*alignment), 0)
    if model == "SB":
        # Pseudo-hard core with eps_R=1 and sigma=1.
        core = np.where(radius < 50/49, 50*(50/49)**49*(radius**-50-radius**-49)+1, 0)
    else:
        core = np.where(radius < RMIN, (2*inv6-1)**2, 0)
    energy = core + np.zeros(np.broadcast_shapes(radius.shape, np.shape(theta1), np.shape(theta2)))
    for p in axes(count):
        for q in axes(count):
            site_dx = OFFSET*(np.cos(theta2+q) - np.cos(theta1+p))
            site_dy = OFFSET*(np.sin(theta2+q) - np.sin(theta1+p))
            factor = dilation if scale_sites else 1.0
            separation = np.hypot(dx+factor*site_dx, dy+factor*site_dy)
            if model == "SB":
                csw = lambda r: 0.5*(1-np.tanh((r-0.12)/0.005))
                energy += np.where(separation < 0.30, -depth*csw(separation), 0)
            else:
                energy += cosine_well(separation, RIN, ROUT, depth)
    return energy


def total_energy(model, length, xy, theta, depth, count, dilation=1.0, scale_sites=False):
    i, j = np.triu_indices(len(xy), 1)
    dx, dy = dilation*minimum_image(xy[j]-xy[i], length).T
    return np.sum(pair_energy(model, dx, dy, theta[i], theta[j], depth, count, dilation, scale_sites))


def quadrature(model, length, temperature, depth, radial_order, angular_order):
    """Integrate using relative polar coordinates in the interaction disk.

    The disk lies strictly inside the minimum-image square. Outside it the
    Boltzmann weight is one, and the two angular observables integrate to zero.
    Four-fold patch symmetry reduces each angle to one period.
    """
    rc = CUTOFF[model]
    free_area = length**2 - np.pi*rc**2
    angle = (np.arange(angular_order)+0.5)*np.pi/(2*angular_order)
    a, b = angle[:, None], angle[None, :]
    mutual = np.cos(4*(a-b))
    bond = (np.cos(4*a)+np.cos(4*b))/2
    nodes, weights = leggauss(radial_order)
    totals = np.array([free_area, 0, 0, 0])
    # Split around the repulsive core and the sharp LJG radial switch.
    edges = [0, 0.9, 0.99, 1.0, 1.01, 1.03, 1.08, RMIN, 1.2, 1.34, rc]
    for lo, hi in zip(edges, edges[1:]):
        for r, weight in zip(lo+(nodes+1)*(hi-lo)/2, weights*(hi-lo)/2):
            u = pair_energy(model, r, 0, a, b, depth)
            boltzmann = np.exp(-u/temperature)
            totals += 2*np.pi*r*weight*np.array([np.mean(boltzmann), np.mean(boltzmann*u),
                                                np.mean(boltzmann*mutual), np.mean(boltzmann*bond)])
    return totals[1:]/totals[0]


def virial_pressure(model, length, xy, theta, depth, count, temperature, scale_sites=False):
    # Central difference with respect to a uniform linear dilation. In 2D
    # dA/d(dilation) = 2A. Keep rigid site offsets fixed for molecular pressure.
    step = 1e-5
    up = total_energy(model, length, xy, theta, depth, count, 1+step, scale_sites)
    down = total_energy(model, length, xy, theta, depth, count, 1-step, scale_sites)
    return (len(xy)*temperature-(up-down)/(4*step))/length**2


def compare_exact(observed, reference, tolerance, *, relative=False):
    return {"measured": float(observed), "reference": float(reference),
            "passed": bool(abs(observed-reference) < tolerance*(abs(reference) if relative else 1))}


def static_checks(name, runner, host):
    results = {}
    models = [("SSP", 4), ("SSP", 3), ("SB", 4)] if name == "ssp_static" else [("LJG", 4)]
    for model, count in models:
        label = f"{model.lower()}_{count}"
        case = runner.work("patchy2d", ("host_" if host else "") + label)
        length, xy, theta = random_configuration(100, 0.4, 709)
        if model == "SB":
            length, xy, theta = 8.0, np.array([[-1.05, 0], [-0.07, 0], [1.05, 0]]), np.zeros(3)
        depth = 1.6
        write_mc(case, model, length, xy, theta, depth, count,
                 steps=1, eq=0, nsave=1, ndump=1, frozen=True, cpu=True)
        ref = total_energy(model, length, xy, theta, depth, count)
        pressure = virial_pressure(model, length, xy, theta, depth, count, 1.0)
        if model == "SSP":
            lmp_ssp(case, length, xy, theta, count, depth, stage="static")
            pe, raw = map(float, re.search(r"^STATIC_SSP (\S+) (\S+)$",
                                         (case / "static.log").read_text(), re.M).groups())
            results[f"{label} LAMMPS vs NumPy PE"] = compare_exact(pe, ref, 1e-8, relative=True)
            raw_ref = virial_pressure(model, length, xy, theta, depth, count, 0, scale_sites=True)
            results[f"{label} raw site virial"] = compare_exact(raw, raw_ref, 1e-6)
            ref = pe
        if host:
            code, log = runner.run(case, [str(runner.HOST), "geometry", "datos.nml"], "host.log")
            assert code == 0, log
            cpu, p_cpu = map(float, re.search(r"HOST_ENERGY_PRESSURE\s+(\S+)\s+(\S+)", log).groups())
            results[f"{label} CPU pressure"] = compare_exact(p_cpu, pressure, 7e-5)
        else:
            log = runner.mc(case)
            cpu = float(re.search(r"Total energy of the initial configuration :\s+(\S+)", log)[1])
            gpu = float(re.search(r"Initial GPU energy =\s+(\S+)", log)[1])
            p_gpu = float(re.search(r"^\s*1\s+[-+.\d]+\s+([-+.\d]+)\s+[-+.\d]+\s+[-+.\d]+", log, re.M)[1])
            results[f"{label} GPU PE"] = compare_exact(gpu, ref, 1e-5, relative=True)
            results[f"{label} GPU pressure"] = compare_exact(p_gpu, pressure, 7e-5)
            assert "VIRIAL CHECK WARNING" not in log, case
        results[f"{label} CPU PE"] = compare_exact(cpu, ref, 1e-5, relative=True)
    if name == "ssp_static":
        results.update(input_checks(runner, host))
        if not host:
            results["SSP area moves and identity swaps"] = npt_swap_check(runner)
    return results


def input_checks(runner, host):
    cases = [("patch_z", {"patch_z": 1e-6}, "Type 1, patch 1"),
             ("torsions", {"torsions": 1}, "torsions unsupported in 2D"),
             ("tilted_quat", {"qx": 0.001}, "Input quaternions must be z-rotations"),
             ("hmc", {"hmc": True}, "HMC with SSP/rigid bodies not supported in 2D")]
    for label, params, message in cases:
        case = runner.work("patchy2d", "reject_" + label)
        write_mc(case, "SSP", 8.0, np.array([[0, 0], [1.1, 0]]), np.zeros(2), 1.0,
                 count=1, steps=1, eq=0, nsave=1, **params)
        if host:
            code, log = runner.run(case, [str(runner.HOST), "energy", "datos.nml"], "host.log")
            assert code and message in log, log
        else:
            runner.mc(case, expect=message)
    case = runner.work("patchy2d", "host_projection" if host else "projection")
    write_mc(case, "SSP", 8.0, np.array([[0, 0], [1.1, 0]]), np.zeros(2), 1.0,
             steps=1, eq=0, nsave=1, ndump=1, frozen=True, qx=5e-5, patch_z=5e-7)
    if host:
        code, log = runner.run(case, [str(runner.HOST), "io", "datos.nml"], "host.log")
        assert code == 0, log
    else:
        runner.mc(case)
    frames = list(patch_frames(case / "trajectory.lammpstrj"))
    assert frames and all(np.all(theta == 0) for _, _, theta in frames)
    return {"input validation and quaternion projection": {"passed": True}}


def npt_swap_check(runner):
    case = runner.work("patchy2d", "ssp_npt_swap")
    length, atoms = lattice(8, 0.35, species=2)
    theta = np.random.default_rng(4129).uniform(0, 2*np.pi, len(atoms))
    write_mc(case, "SSP", length, atoms[:, 1:3], theta, 1.25,
             steps=1000, eq=200, nsave=20, ndump=100, seed=4129, pressure=0.9,
             swaps=True, species=2, types=atoms[:, 0].astype(int), vmax0=1.0)
    log = runner.mc(case)
    counts = re.search(r"Identity Swaps \(Production\): Attempted =\s+(\d+), Accepted =\s+(\d+)", log)
    assert counts, case
    areas = np.loadtxt(case / "run-data.dat")[:, 3]
    frames = sum(1 for _ in patch_frames(case / "trajectory.lammpstrj"))
    return {"area range": [float(areas.min()), float(areas.max())], "accepted swaps": int(counts[2]),
            "passed": bool(frames == 10 and np.all(np.isfinite(areas)) and np.ptp(areas) > 0 and int(counts[2]) > 0)}


def patch_frames(path, *, full_rotation=False, confined=True):
    # The code appends a duplicate final frame labelled istep_ini+istep_fin (inherited from the 3D code):
    # only frames with strictly increasing step numbers are kept.
    last = -1
    with path.open() as f:
        for line in f:
            assert line.strip() == "ITEM: TIMESTEP", path
            step = int(next(f))
            assert next(f).strip() == "ITEM: NUMBER OF ATOMS", path
            count = int(next(f))
            assert next(f).startswith("ITEM: BOX BOUNDS"), path
            bounds = np.array([next(f).split() for _ in range(3)], dtype=float)
            if confined:
                assert np.array_equal(bounds[2], [-0.5, 0.5])
            columns = next(f).split()[2:]
            rows = np.array([next(f).split() for _ in range(count)], dtype=float)
            rows = rows[np.argsort(rows[:, columns.index("id")])]
            if "quatw" in columns:
                q = rows[:, [columns.index(k) for k in ("quatw", "quati", "quatj", "quatk")]]
            else:  # isotropic models (LJ, TABLE) write no quaternions: identity orientation
                q = np.tile([1.0, 0.0, 0.0, 0.0], (count, 1))
            assert np.all(abs(np.linalg.norm(q, axis=1)-1) < 2e-6), path
            if not full_rotation:
                assert np.all(q[:, 1:3] == 0), path
            z = rows[:, columns.index("z")]
            if confined:
                assert np.all(z == 0), path
            else:
                assert np.max(abs(minimum_image(z-z[0], np.ptp(bounds[2])))) < 1e-5, path
            if step <= last:
                continue
            last = step
            orientation = q if full_rotation else 2*np.arctan2(q[:, 3], q[:, 0])
            yield step, rows[:, [columns.index(k) for k in ("x", "y")]], orientation


def replicated_stats(replicates):
    """Use both within-trajectory block errors and between-seed variation."""
    samples = np.array(replicates)
    mean = np.mean(samples[..., 0], axis=0)
    between = np.std(samples[..., 0], axis=0, ddof=1)/np.sqrt(len(samples))
    within = np.linalg.norm(samples[..., 1], axis=0)/len(samples)
    return np.stack((mean, np.maximum(between, within)), axis=-1)


def quad_checks(model, runner=None):
    length = 8.0
    temperature, depth = (0.85, 4.0) if model == "SSP" else (0.5, 2.5)
    coarse = quadrature(model, length, temperature, depth, 16, 64)
    reference = quadrature(model, length, temperature, depth, 24, 96)
    results = {"quadrature convergence": {"coarse": coarse.tolist(), "fine": reference.tolist(),
                                          "passed": bool(np.max(abs(coarse-reference)) < 2e-5)}}
    if runner is None:
        return results
    replicates = []
    eq, steps, sample = 20000, 160000, 16
    for seed in SEEDS:
        rng = np.random.default_rng(seed)
        case = runner.work("patchy2d", f"{model.lower()}_quad_{seed}")
        xy = np.array([[0.0, 0.0], [1.11, 0.0] if seed % 3 else [3, 3]])
        write_mc(case, model, length, xy, rng.uniform(0, 2*np.pi, 2), depth,
                 steps=steps, eq=eq, nsave=sample, ndump=sample, seed=seed, temperature=temperature,
                 rotation_max=np.pi)
        runner.mc(case)
        data = np.loadtxt(case / "run-data.dat")
        u = {int(row[0]): 2*row[-1] for row in data if row[0] > eq}
        samples = []
        for step, positions, theta in patch_frames(case / "trajectory.lammpstrj"):
            dx, dy = minimum_image(positions[1]-positions[0], length)
            phi = np.arctan2(dy, dx)
            bond = np.mean(np.cos(4*(theta-phi))) if np.hypot(dx, dy) < CUTOFF[model] else 0
            samples.append((u[step], np.cos(4*(theta[0]-theta[1])), bond))
        assert len(samples) == len(u) == steps//sample
        replicates.append(block_stats(samples))
    measured = replicated_stats(replicates)
    for label, mc, target in zip(("U", "cos(4(theta1-theta2))", "bond alignment"), measured, reference):
        results[label] = runner.comparison(mc, [target, 0], sigma=3)
    return results


def lammps_checks(runner, host):
    md_samples, mc_samples = [], []
    temperature, depth = 1.25, 1.25
    length, atoms = lattice(16, 0.4)
    xy = atoms[:, 1:3]
    for seed in SEEDS[:3]:
        theta = np.random.default_rng(seed).uniform(0, 2*np.pi, len(xy))
        case = runner.work("patchy2d", f"ssp_md_{seed}")
        lmp_ssp(case, length, xy, theta, 4, depth, stage="nvt", seed=seed, temperature=temperature,
                equilibration=30000, production=180000)
        series = np.loadtxt(case / "series.dat")[:, 1:]
        assert series.shape == (1800, 2) and np.all(np.isfinite(series)), case
        md_samples.append(block_stats(series))
    md = replicated_stats(md_samples)
    if host:
        return {"LAMMPS rigid NVT": {"U/N": md[0].tolist(), "P": md[1].tolist()}}
    for seed in SEEDS[:3]:
        # A different random stream and starting orientations for the MC replicate.
        theta = np.random.default_rng(seed+1).uniform(0, 2*np.pi, len(xy))
        case = runner.work("patchy2d", f"ssp_mc_{seed}")
        eq = 12000
        write_mc(case, "SSP", length, xy, theta, depth, steps=60000, eq=eq,
                 nsave=50, ndump=6000, seed=seed+1, temperature=temperature, adaptive=True)
        runner.mc(case)
        assert sum(1 for _ in patch_frames(case / "trajectory.lammpstrj")) > 0
        stats = runner.mc_stats(case, eq)
        mc_samples.append([stats["U/N"], stats["P"]])
    measured = replicated_stats(mc_samples)
    results = {}
    for label, mc, target in zip(("U/N", "P"), measured, md):
        result = runner.comparison(mc, target, sigma=2)
        result["passed"] |= result["relative error"] < 0.01
        results[label] = result
    return results


def avbmc_checks(runner, host):
    if host:
        case = runner.work("patchy2d", "host_ssp_avbmc")
        write_mc(case, "SSP", 8.0, np.array([[0, 0], [1.1, 0]]), np.zeros(2), 1.0)
        code, log = runner.run(case, [str(runner.HOST), "patch_avbmc", "datos.nml"], "host.log")
        assert code == 0, log
        moments = list(map(float, re.search(r"AVBMC_ANGLE_MOMENTS +(.+)", log)[1].split()))
        # A uniform angle has zero first and second Fourier moments, with
        # variance 1/2 for each summand in 100,000 independent trials.
        return {"uniform planar orientations": {"moments": moments,
                                                "passed": max(map(abs, moments)) < 4/math.sqrt(200000)}}

    results, samples = {}, {}
    temperature, depth = 1.0, 2.0
    length, atoms = lattice(8, 0.3)
    xy = atoms[:, 1:3]
    for enabled in (False, True):
        replicates = []
        for seed in SEEDS[:3]:
            case = runner.work("patchy2d", f"ssp_avbmc_{'on' if enabled else 'off'}_{seed}")
            eq, steps = 8000, 40000
            theta = np.random.default_rng(seed+int(enabled)).uniform(0, 2*np.pi, len(xy))
            write_mc(case, "SSP", length, xy, theta, depth, steps=steps, eq=eq, nsave=50,
                     ndump=1000, seed=seed+int(enabled), temperature=temperature, avbmc=enabled)
            diagnostics = case / "avbmc_diagnostics.csv"
            previous_size = diagnostics.stat().st_size if diagnostics.exists() else 0
            runner.mc(case)
            assert sum(1 for _ in patch_frames(case / "trajectory.lammpstrj")) == steps//1000
            replicates.append(runner.mc_stats(case, eq)["U/N"])
            if enabled:
                assert diagnostics.stat().st_size > previous_size, case
                counts = np.genfromtxt(diagnostics, delimiter=",", names=True, dtype=None, encoding=None)[-4:]
                assert len(counts) == 4 and np.all(counts["step"] == eq+steps), case
                accepts = {direction: int(counts["accepted"][counts["direction"] == direction].sum())
                           for direction in ("in", "out")}
                results[f"accepted {seed}"] = {**accepts, "passed": min(accepts.values()) > 0}
        samples[enabled] = replicated_stats(replicates)
    results["U/N"] = runner.comparison(samples[True], samples[False], sigma=3)
    return results
