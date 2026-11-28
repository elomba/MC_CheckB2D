"""Confined SO(3) reference energies, quadrature, and GPU acceptance cases."""
import os
import re
from pathlib import Path

import numpy as np

from fixtures import lattice
from lj_lammps.reference import block_stats, lammps
from patchy2d.cases import (
    CUTOFF, OFFSET, RIN, RMIN, ROUT, SEEDS, axes, box_header, compare_exact,
    cosine_well, minimum_image, patch_frames, random_configuration,
    replicated_stats, write_mc,
)

HERE = Path(__file__).resolve().parent
REFERENCE = "/home/elomba/MC_Checkerboard/bin/MCCB-gpu"
PATCHES = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]])/np.sqrt(3)
REFS = np.array([[2, 1, 3], [-1, 3, 2], [2, -3, 1], [1, 2, -4]], dtype=float)
REFS /= np.linalg.norm(REFS, axis=1)[:, None]
ANGLES = (0.73, 2.21, -1.37)
WIDTH, TORSION_WIDTH = 0.48, 0.35


def rotations(q, vectors):
    q = q/np.linalg.norm(q, axis=-1, keepdims=True)
    w, v = q[..., None, :1], q[..., None, 1:]
    cross = np.cross(v, vectors)
    return vectors + 2*(w*cross + np.cross(v, cross))


def uniform_quaternions(u):
    a, b = np.sqrt(1-u[..., 0]), np.sqrt(u[..., 0])
    theta, phi = 2*np.pi*u[..., 1], 2*np.pi*u[..., 2]
    return np.stack((b*np.cos(phi), a*np.sin(theta), a*np.cos(theta), b*np.sin(phi)), axis=-1)


def random_quaternions(count, seed):
    return uniform_quaternions(np.random.default_rng(seed).random((count, 3)))


def projections(d, p1, p2):
    return np.clip(p1 @ d[..., None], -1, 1)[..., 0], np.clip(-p2 @ d[..., None], -1, 1)[..., 0]


def pair_energy(model, delta, q1, q2, depth, patches, refs=None, angles=ANGLES):
    """Compute the pair potential using projected reference vectors for torsion."""
    r = np.linalg.norm(delta, axis=-1)
    inv6 = r**-6
    p1, p2 = rotations(q1, patches), rotations(q2, patches)
    if model == "LJG":
        d = delta/r[..., None]
        a1, a2 = map(np.arccos, projections(d, p1, p2))
        alignment = np.exp(-(a1[..., :, None]**2+a2[..., None, :]**2)/(2*WIDTH**2))
        if refs is not None:
            u1, u2 = rotations(q1, refs), rotations(q2, refs)
            u1 -= np.sum(u1*d[..., None, :], axis=-1, keepdims=True)*d[..., None, :]
            u2 -= np.sum(u2*d[..., None, :], axis=-1, keepdims=True)*d[..., None, :]
            p, q = u1[..., :, None, :], u2[..., None, :, :]
            sine = np.sum(np.cross(p, q)*d[..., None, None, :], axis=-1)
            cosine = np.sum(p*q, axis=-1)
            phi = np.arctan2(sine, cosine)
            torsion = np.zeros_like(phi)
            for target in angles:
                distance = (phi-target+np.pi) % (2*np.pi)-np.pi
                torsion = np.maximum(torsion, np.exp(-distance**2/(2*TORSION_WIDTH**2)))
            alignment = np.where((sine == 0) & (cosine == 0), -np.inf, alignment*torsion)
        factor = depth*np.max(alignment, axis=(-1, -2))
        shift = CUTOFF[model]**-12-CUTOFF[model]**-6
        crossover = (0.5*(1+np.sqrt(1+4*shift)))**(-1/6)
        switch = 0.5*(1+np.tanh(1000*(r-crossover)))
        radial = 4*(inv6*(inv6-1)-shift)
        energy = np.where(factor < 0, 0, radial*(1-switch+switch*factor))
        return np.where(r < 0.98, radial, np.where(r < CUTOFF[model], energy, 0))
    site_delta = delta[..., None, None, :] + OFFSET*(p2[..., None, :, :]-p1[..., :, None, :])
    site_distance = np.linalg.norm(site_delta, axis=-1)
    if model == "SB":
        core = np.where(r < 50/49, 50*(50/49)**49*(r**-50-r**-49)+1, 0)
        site_energy = np.where(site_distance < 0.30,
                               -depth*0.5*(1-np.tanh((site_distance-0.12)/0.005)), 0)
    else:
        core = np.where(r < RMIN, (2*inv6-1)**2, 0)
        site_energy = cosine_well(site_distance, RIN, ROUT, depth)
    return np.where(r < CUTOFF[model], core+site_energy.sum(axis=(-1, -2)), 0)


def total_energy(model, length, xy, quats, depth, refs=None, *, dilation=1.0, angles=ANGLES):
    i, j = np.triu_indices(len(xy), 1)
    delta = minimum_image(xy[j]-xy[i], length)*dilation
    delta = np.column_stack((delta, np.zeros(len(delta))))
    return pair_energy(model, delta, quats[i], quats[j], depth, PATCHES, refs, angles).sum()


def write_fixture(case, model, length, xy, quats, depth, *, refs=None, patches=PATCHES,
                  rotation_max=0.5, reference_3d=False, **params):
    write_mc(case, model, length, xy, quats, depth, count=len(patches),
             orient_3d=not reference_3d, reference_3d=reference_3d,
             patch_vectors=patches, ref_vectors=refs, angles=ANGLES if refs is not None else (),
             width=WIDTH, rotation_max=rotation_max, torsion_width=TORSION_WIDTH, **params)


def write_reference_fixture(case, model, length, xy, quats, depth, *, refs=None):
    write_fixture(case, model, length, xy, quats, depth, refs=refs, reference_3d=True, z_length=10,
                  steps=1, eq=0, nsave=1, ndump=1, cpu=True, frozen=True)
    path = case / "datos.nml"
    # Keep the input compatible with 2.8 as well as 2.9.2.
    text = re.sub(r"  ncluster=0, rcl=1.5, avbmc_rbind=1.5,\n  avbmc_k_trials=.*\n", "", path.read_text())
    if refs is not None:
        # Rotation-only sweep to check the reference binary's use of ref_tor_vec
        # in its energy increments. All pair centre displacements stay planar.
        text = text.replace("omax=0,", "omax=0.5,").replace("Nrestart=1,", "Nrestart=10,")
    path.write_text(text)


def step_zero(log, gpu=True):
    label = "Initial GPU energy =" if gpu else "Total energy of the initial configuration :"
    return float(re.search(label + r"\s+(\S+)", log)[1])


def static_fixture():
    length, xy, _ = random_configuration(100, 0.35, 709, min_distance=1.025)
    return length, xy, random_quaternions(len(xy), 1803), 2.5


def cross_checks(runner):
    binary = Path(os.environ.get("MCCB_3D_BIN", REFERENCE)).resolve()
    assert binary.is_file(), f"Missing 3D reference binary {binary}"
    fixture = static_fixture()
    length, xy, quats, depth = fixture
    results = {}
    for model, refs, label in (("SSP", None, "SSP"), ("LJG", None, "LJG"),
                               ("LJG", REFS, "LJG torsion"), ("SB", None, "SB")):
        case = runner.work("patchy2d", "cross_" + label.replace(" ", "_"))
        case_3d = runner.work("patchy2d", "cross_3d_" + label.replace(" ", "_"))
        params = dict(steps=1, eq=0, nsave=1, ndump=1, cpu=True, frozen=True)
        write_fixture(case, model, *fixture, refs=refs, **params)
        write_reference_fixture(case_3d, model, *fixture, refs=refs)
        log_2d = runner.mc(case)
        code, log_3d = runner.run(case_3d, [str(binary), "datos.nml", "0"], "mc.log")
        if code or "Simulation completely finished" not in log_3d:
            tail = "\n".join(log_3d.splitlines()[-12:])
            raise AssertionError(f"3D reference failed in {case_3d} (exit {code})\n{tail}")
        version = re.search(r"Version\s+([\d.]+)", log_3d)
        results["3D reference version"] = version[1] if version else "unknown"
        e2, e3 = step_zero(log_2d), step_zero(log_3d)
        if refs is None:
            results[label + " step-zero 2D vs 3D"] = compare_exact(e2, e3, 1e-5, relative=True)
            continue

        expected = total_energy(model, length, xy, quats, depth, refs)
        legacy = total_energy(model, length, xy, quats, depth, PATCHES)
        assert abs(expected-legacy) > 1e-4*abs(expected), "Torsion fixture cannot distinguish the two vector choices"
        results[label + " 2D vs projected references"] = compare_exact(e2, expected, 1e-5, relative=True)
        if abs(e3-expected) < 1e-5*abs(expected):
            results[label + " step-zero 2D vs 3D"] = compare_exact(e2, e3, 1e-5, relative=True)
        else:
            results[label + " legacy 3D step-zero using patch directions"] = compare_exact(
                e3, legacy, 1e-5, relative=True)
            results[label + " direct step-zero gap"] = e2-e3
        _, final_xy, final_q = next(patch_frames(case_3d / "trajectory.lammpstrj",
                                                 full_rotation=True, confined=False))
        final_energy = float(re.search(r"Final energy after MC moves =\s+(\S+)", log_3d)[1])
        increment = total_energy(model, length, final_xy, final_q, depth, refs)-expected
        assert abs(increment) > 1e-3, "3D rotation-only sweep has no measurable torsion increment"
        results[label + " 3D rotation energy increment"] = compare_exact(
            final_energy-e3, increment, 3e-5*abs(expected))
    return results


def rigid_reference(case, length, xy, quats, depth):
    centers = np.column_stack((xy, np.zeros(len(xy))))
    offsets = rotations(quats, PATCHES)*OFFSET
    data = f"Confined rigid molecules\n\n{5*len(xy)} atoms\n2 atom types\n\n"
    data += box_header(length, 10) + "\nAtoms # molecular\n\n"
    lines = []
    for mol, (center, patches) in enumerate(zip(centers, offsets), 1):
        for i, site in enumerate(np.vstack((center, center+patches))):
            lines.append(f"{len(lines)+1} {mol} {1 if i == 0 else 2} "
                         + " ".join(f"{x:.12f}" for x in site))
    (case / "rigid.data").write_text(data+"\n".join(lines)+"\n")
    variables = dict(rmin=RMIN, rin=RIN, rout=ROUT, depth=depth)
    settings = "".join(f"variable {key} index {val:.16g}\n" for key, val in variables.items())
    pair = (HERE / "ssp_pair.in").read_text().replace("dimension 2", "dimension 3")
    stage = (HERE / "ssp_static.in").read_text().replace("fix plane all enforce2d\n", "")
    lammps(case, settings+pair+stage, "static")
    return float(re.search(r"^STATIC_SSP (\S+)", (case / "static.log").read_text(), re.M)[1])


def host_energy(runner, case, mode="geometry", namelist="datos.nml"):
    code, log = runner.run(case, [str(runner.HOST), mode, namelist], mode + ".log")
    assert code == 0, f"Host check failed in {case}. See {mode}.log."
    return tuple(map(float, re.search(r"HOST_ENERGY_PRESSURE\s+(\S+)\s+(\S+)", log).groups()))


def static_checks(runner, host):
    fixture = static_fixture()
    length, xy, quats, depth = fixture
    results = {}
    for model, refs, label in (("SSP", None, "SSP"), ("LJG", None, "LJG"),
                               ("LJG", REFS, "LJG torsion"), ("SB", None, "SB")):
        case = runner.work("patchy2d", "orient_static_" + label.replace(" ", "_"))
        write_fixture(case, model, length, xy, 1.7*quats, depth, refs=refs, steps=1, eq=0,
                      nsave=1, ndump=1, cpu=True, frozen=True)
        energy = total_energy(model, *fixture, refs=refs)
        if model == "SSP":
            pe = rigid_reference(case, *fixture)
            results["confined SSP LAMMPS vs NumPy"] = compare_exact(pe, energy, 1e-8, relative=True)
            energy = pe
        step = 1e-5
        up = total_energy(model, *fixture, refs=refs, dilation=1+step)
        down = total_energy(model, *fixture, refs=refs, dilation=1-step)
        pressure = (len(xy)-(up-down)/(4*step))/length**2
        if host:
            cpu, p = host_energy(runner, case, "io" if refs is not None else "geometry")
            results[label + " host pressure"] = compare_exact(p, pressure, 7e-5)
            if refs is not None:
                restart, p_restart = host_energy(runner, case, "geometry", "input-restart.nml")
                results["LJG torsion restart energy"] = compare_exact(restart, energy, 1e-5, relative=True)
                results["LJG torsion restart pressure"] = compare_exact(p_restart, pressure, 7e-5)
        else:
            log = runner.mc(case)
            cpu, gpu = step_zero(log, gpu=False), step_zero(log)
            results[label + " GPU energy"] = compare_exact(gpu, energy, 1e-5, relative=True)
            p = float(re.search(r"^\s*1\s+[-+.\d]+\s+([-+.\d]+)\s+[-+.\d]+", log, re.M)[1])
            results[label + " GPU pressure"] = compare_exact(p, pressure, 7e-5)
            assert "VIRIAL CHECK WARNING" not in log, case
            if refs is not None:
                restart = runner.mc(case, namelist="input-restart.nml")
                results["LJG torsion GPU restart energy"] = compare_exact(
                    step_zero(restart), energy, 1e-5, relative=True)
        results[label + " CPU energy"] = compare_exact(cpu, energy, 1e-5, relative=True)
    results.update(torsion_convention_checks(runner, host))
    results.update(input_checks(runner, host))
    return results


def torsion_convention_checks(runner, host):
    x, y, z = np.eye(3)
    radius = 1.12
    centers = np.array([[0, 0], [radius, 0]])
    identity = np.array([1., 0, 0, 0])
    depth = 2.5
    radial = 4*(radius**-12-radius**-6-CUTOFF["LJG"]**-12+CUTOFF["LJG"]**-6)
    results = {}
    for label, phi in (("preferred", ANGLES[0]), ("opposite", -ANGLES[0]), ("parallel to bond", 0)):
        if phi:
            patches, refs = np.array([x, y]), np.array([z, x])
            # Rotate patch +x to -x with a pi rotation about z, then twist
            # the reference about the +x bond axis by phi.
            q2 = np.array([0, 0, -np.sin(phi/2), np.cos(phi/2)])
            offset = 0 if phi > 0 else min(abs(phi-target) for target in ANGLES)
            expected = depth*radial*np.exp(-offset**2/(2*TORSION_WIDTH**2))
        else:
            patches, refs = np.array([y, z]), np.array([x, x])
            q2 = identity
            expected = 0.0
        case = runner.work("patchy2d", "orient_torsion_" + label.replace(" ", "_"))
        write_fixture(case, "LJG", 8, centers, np.array([identity, q2]), depth, patches=patches,
                      refs=refs, steps=1, eq=0, nsave=1, ndump=1, cpu=True, frozen=True)
        if host:
            value, _ = host_energy(runner, case)
        else:
            value = step_zero(runner.mc(case))
        results["torsion " + label] = compare_exact(value, expected, 2e-5)
    return results


def input_checks(runner, host):
    cases = [
        ("planar_patch", "SSP", None, False, "set orient_3d=.true."),
        ("zero_ref", "LJG", np.zeros_like(REFS), True, "reference vector must be finite and nonzero"),
        ("parallel_ref", "LJG", PATCHES, True, "reference vector must not be parallel"),
        ("antiparallel_ref", "LJG", -PATCHES, True, "reference vector must not be parallel"),
        ("ssp_torsion", "SSP", REFS, True, "torsions require the LJG model"),
        ("rotation_cap", "SSP", None, True, "orient_3d omax must be between 0 and 0.5"),
        ("planar_ref", "LJG", None, False, "set orient_3d=.true."),
        ("hmc", "SSP", None, True, "HMC with SSP/rigid bodies not supported in 2D"),
    ]
    for label, model, refs, full, message in cases:
        case = runner.work("patchy2d", "orient_reject_" + label)
        planar = np.column_stack((np.cos(axes(4)), np.sin(axes(4)), np.zeros(4)))
        kwargs = dict(orient_3d=full, count=4, steps=1, eq=0, nsave=1, hmc=label == "hmc",
                      rotation_max=0.6 if label == "rotation_cap" else 0.5,
                      patch_vectors=planar if label == "planar_ref" else PATCHES,
                      ref_vectors=refs, angles=ANGLES if refs is not None else ())
        write_mc(case, model, 8, np.array([[0, 0], [1.1, 0]]), np.zeros(2), 1.0, **kwargs)
        if label == "planar_ref":
            file = case / "datos.nml"
            text = file.read_text().splitlines()
            start = text.index("--- TOPOLOGY AND PATCH GEOMETRY DATA ---")+2
            text[start] += f"{0.:12.8f}{0.:12.8f}{1.:12.8f}   {0:3d}"
            file.write_text("\n".join(text)+"\n")
        if host:
            code, log = runner.run(case, [str(runner.HOST), "energy", "datos.nml"], "host.log")
            assert code and message in log, f"{case}: expected {message}. See host.log."
        else:
            runner.mc(case, expect=message)
    return {"confined input validation": {"passed": True}}


def bond_alignment(delta, q1, q2, patches):
    radius = np.linalg.norm(delta, axis=-1)
    d = delta/radius[..., None]
    c1, c2 = projections(d, rotations(q1, patches), rotations(q2, patches))
    return (c1.max(axis=-1)+c2.max(axis=-1))/2


def boltzmann_sums(energy, alignment, temperature):
    weight = np.exp(-energy/temperature)
    return np.array([weight.sum(), (weight*energy).sum(), (weight*alignment).sum()])


def quadrature(model, length, temperature, depth, patches, refs):
    from scipy.stats import qmc

    # Eight independent scrambles of 2**21 points each. Integrate the free area
    # analytically, and sample r**2 uniformly in the disk. Rotational invariance
    # removes the bond azimuth; the other six coordinates sample two Haar SO(3)s.
    rc = CUTOFF[model]
    area = np.pi*rc**2
    rows, controls = [], []
    for seed in range(8):
        sobol = qmc.Sobol(d=7, scramble=True, seed=9127+seed)
        totals = np.zeros((2, 3))
        for _ in range(2**5):
            points = sobol.random(2**16)
            delta = np.zeros((len(points), 3))
            delta[:, 0] = rc*np.sqrt(points[:, 0])
            q1, q2 = uniform_quaternions(points[:, 1:4]), uniform_quaternions(points[:, 4:7])
            alignment = bond_alignment(delta, q1, q2, patches)
            energy = pair_energy(model, delta, q1, q2, depth, patches, refs)
            totals[0] += boltzmann_sums(energy, alignment, temperature)
            if refs is not None:
                energy = pair_energy(model, delta, q1, q2, depth, patches)
            else:
                a, b = np.pi*points[:, 1], np.pi*points[:, 4]
                zero = np.zeros(len(points))
                z1 = np.stack((np.cos(a), zero, zero, np.sin(a)), axis=-1)
                z2 = np.stack((np.cos(b), zero, zero, np.sin(b)), axis=-1)
                energy = pair_energy(model, delta, z1, z2, depth, patches)
                alignment = bond_alignment(delta, z1, z2, patches)
            totals[1] += boltzmann_sums(energy, alignment, temperature)
        totals *= area/2**21
        totals[:, 0] += length**2-area
        values, control = totals[:, 1:]/totals[:, :1]
        rows.append(values)
        controls.append(control)

    def estimate(samples):
        return np.stack((np.mean(samples, axis=0),
                         np.std(samples, axis=0, ddof=1)/np.sqrt(len(samples))), axis=-1)

    return estimate(rows), estimate(controls)


def quad_checks(runner, host):
    length = 8
    results = {}
    for model, temperature, depth, patches, refs in (
            ("SSP", 0.85, 5.5, PATCHES[:2], None),
            ("LJG", 0.65, 4.0, PATCHES[:2], REFS[:2])):
        reference, control = quadrature(model, length, temperature, depth, patches, refs)
        if not host:
            replicates = []
            eq, steps, interval = 40000, 320000, 32
            for seed in SEEDS:
                case = runner.work("patchy2d", f"orient_quad_{model}_{seed}")
                xy = np.array([[0, 0], [1.12, 0] if seed % 3 else [3, 3]])
                write_fixture(case, model, length, xy, random_quaternions(2, seed), depth,
                              patches=patches, refs=refs, steps=steps, eq=eq, seed=seed,
                              nsave=interval, ndump=interval, temperature=temperature)
                runner.mc(case)
                data = np.loadtxt(case / "run-data.dat")
                energies = {int(row[0]): 2*row[-1] for row in data if row[0] > eq}
                samples = []
                for step, positions, q in patch_frames(case / "trajectory.lammpstrj", full_rotation=True):
                    delta = np.append(minimum_image(positions[1]-positions[0], length), 0)
                    alignment = (bond_alignment(delta, q[0], q[1], patches)
                                 if np.linalg.norm(delta) < CUTOFF[model] else 0)
                    samples.append((energies[step], alignment))
                assert len(samples) == len(energies) == steps//interval, case
                replicates.append(block_stats(samples))
            measured = replicated_stats(replicates)
            for label, mc, target in zip(("U", "bond alignment"), measured, reference):
                results[f"confined {model} {label}"] = runner.comparison(mc, target, sigma=3)
        else:
            measured = reference
        # On the GPU, check that the sampled energy also resolves the control.
        delta = abs(measured[0, 0]-control[0, 0])
        combined = np.hypot(measured[0, 1], control[0, 1])
        results[f"confined {model} model contrast in U"] = {
            "full SO(3)": measured[0].tolist(), "control": control[0].tolist(),
            "control model": "no torsion" if refs is not None else "z rotation only",
            "sigma": float(delta/combined), "passed": bool(delta > 5*combined)}
    return results


def move_checks(runner, host):
    if host:
        case = runner.work("patchy2d", "orient_host_avbmc")
        write_fixture(case, "SSP", 8, np.array([[0, 0], [1.1, 0]]), random_quaternions(2, 39), 1)
        code, log = runner.run(case, [str(runner.HOST), "quat_avbmc", "datos.nml"], "host.log")
        assert code == 0, log
        moment = np.array(re.search(r"AVBMC_QUAT_MOMENTS +(.+)", log)[1].split(), dtype=float)
        return {"AVBMC SO(3) quaternion second moments": {
            "measured": moment.tolist(), "passed": bool(np.max(abs(moment-0.25)) < 4/(4*np.sqrt(100000)))}}

    length, atoms = lattice(8, 0.3)
    xy = atoms[:, 1:3]
    samples, results = {}, {}
    for enabled in (False, True):
        replicates = []
        for seed in SEEDS[:3]:
            case = runner.work("patchy2d", f"orient_avbmc_{enabled}_{seed}")
            eq = 10000
            write_fixture(case, "SSP", length, xy, random_quaternions(len(xy), seed), 2.0,
                          steps=40000, eq=eq, nsave=40, ndump=5000, seed=seed,
                          avbmc=enabled, avbmc_interval=20)
            runner.mc(case)
            replicates.append(runner.mc_stats(case, eq)["U/N"])
            if enabled:
                diagnostic = np.genfromtxt(case / "avbmc_diagnostics.csv", delimiter=",",
                                           names=True, dtype=None, encoding="utf-8")
                for direction in ("in", "out"):
                    assert diagnostic["accepted"][diagnostic["direction"] == direction].sum() > 0, case
        samples[enabled] = replicated_stats(replicates)
    results["confined SSP AVBMC on/off U/N"] = runner.comparison(samples[True], samples[False], sigma=3)

    case = runner.work("patchy2d", "orient_npt_swap")
    # LJG with torsion exercises both angular swap paths and area energy recalculation.
    length, atoms = lattice(8, 0.35, species=2)
    write_fixture(case, "LJG", length, atoms[:, 1:3], random_quaternions(len(atoms), 4129), 1.25,
                  refs=REFS, steps=1000, eq=200, nsave=20, ndump=100, seed=4129,
                  pressure=0.9, swaps=True, species=2, types=atoms[:, 0].astype(int), vmax0=1.0, cpu=True)
    log = runner.mc(case)
    swaps = int(re.search(r"Identity Swaps \(Production\): Attempted =\s+\d+, Accepted =\s+(\d+)", log)[1])
    areas = np.loadtxt(case / "run-data.dat")[:, 3]
    frames = list(patch_frames(case / "trajectory.lammpstrj", full_rotation=True))
    results["confined LJG NpT and swaps"] = {"accepted swaps": swaps, "frames": len(frames),
                                          "area range": [float(areas.min()), float(areas.max())],
                                          "passed": bool(swaps > 0 and len(frames) == 10
                                                         and np.all(np.isfinite(areas)) and np.ptp(areas) > 0)}
    return results
