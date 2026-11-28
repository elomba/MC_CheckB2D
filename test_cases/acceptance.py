"""Run the two-dimensional port acceptance cases from isolated working directories."""
import argparse
import json
import math
import os
import re
import shutil
import subprocess
from pathlib import Path
from types import SimpleNamespace

import numpy as np

from fixtures import ROOT, setup_case
from gr.check_gr import contact_blocks, replay_contacts
from hard_disks.reference import henderson
from hard_disks.kolafa_rottner import Z_of_eta as kolafa_rottner
from io_checks import atomic_data, check, data_plane
from lj_lammps.reference import TEMPERATURE, block_stats, static
from patchy2d import cases as patchy, orient3d
from vmmc import cases as vmmc

BASE = Path(__file__).resolve().parent
BIN = Path(os.environ.get("MCCB_BIN", ROOT / "bin/MCCB-gpu-v3")).resolve()
HOST = Path(os.environ.get("MCCB_HOST_CHECKS", ROOT / "bin_dev/host_checks")).resolve()
ISOLATED_RUN = os.environ.get("MCCB_TEST_OUTPUT")
OUTPUT = Path(ISOLATED_RUN).resolve() if ISOLATED_RUN else BASE
ESCAPES = re.compile(r"\x1b\[[0-9;]*m")
GPU_FINISHED = "Simulation completely finished"
RESULTS = {}


class NoGPU(Exception):
    pass


def work_path(test, label):
    if ISOLATED_RUN:
        return OUTPUT / "work" / test / label
    return BASE / test / "work" / label


def work(test, label):
    case = work_path(test, label)
    case.mkdir(parents=True, exist_ok=True)
    return case


def read_log(case, name):
    return ESCAPES.sub("", (case / name).read_text())


def run(case, command, name, *, env=None):
    with (case / name).open("w") as log:
        result = subprocess.run(command, cwd=case, stdout=log, stderr=subprocess.STDOUT, env=env)
    return result.returncode, read_log(case, name)


def mc(case, *, namelist="datos.nml", expect=None, env=None):
    code, log = run(case, [str(BIN), namelist, "0"], "mc.log", env=env)
    if expect:
        assert code and expect in log, f"{case}: expected {expect}. See mc.log."
        return log
    if "No CUDA GPU available" in log:
        raise NoGPU(str(case))
    assert code == 0 and GPU_FINISHED in log, f"{case}: MCCB failed, see mc.log"
    return log


def try_mc(case, unavailable):
    try:
        return mc(case)
    except NoGPU as error:
        unavailable.append(str(error))
        return None


def mc_stats(case, eq, *, hs=False):
    data = np.loadtxt(case / "run-data.dat")
    rows = {int(row[0]): row for row in data if row[0] > eq}
    pressure = {}
    for line in read_log(case, "mc.log").splitlines():
        fields = line.split()
        if len(fields) > 5 and fields[0].isdigit() and int(fields[0]) in rows:
            pressure[int(fields[0])] = float(fields[1 if hs else 2])
    assert len(pressure) == len(rows) and len(rows) >= 20, case
    points = [[rows[step][-1], pressure[step], rows[step][2]] for step in sorted(rows)]
    return dict(zip(("U/N", "P", "rho"), block_stats(points).tolist()))


def comparison(observed, reference, *, relative=None, sigma=1.96):
    value, err = map(float, observed)
    target, target_err = map(float, reference)
    absolute = abs(value-target)
    combined = math.hypot(err, target_err)
    rel_error = absolute/abs(target) if target else None
    passed = (sigma is None or absolute <= sigma*combined) and (
        relative is None or rel_error <= relative)
    result = {"measured": [value, err], "reference": [target, target_err], "difference": value-target,
              "combined SE": combined, "relative error": rel_error, "passed": passed}
    return result


def io_test(host=False):
    test = "io"
    engine = [str(HOST), "io", "datos.nml"] if host else None
    label = "host_" if host else ""
    bad = work(test, label + "nonplanar")
    setup_case(bad, "LJ", 8, 0.35, z=0.01)
    if host:
        code, log = run(bad, engine, "host.log")
        assert code and "Non-planar input" in log
    else:
        mc(bad, expect="Non-planar input")
    RESULTS["nonplanar"] = "rejected at |delta z| = 0.01"

    unavailable = []
    for ident, z_bounds in (("standard", (-0.5, 0.5)), ("wide", (-3, 3))):
        case = work(test, label + ident)
        setup_case(case, "LJ", 8, 0.35, z_bounds=z_bounds, traj="both", steps=40, eq=10, ndump=10)
        if host:
            code, log = run(case, engine, "host.log")
            assert code == 0, log
        elif try_mc(case, unavailable) is None:
            continue
        RESULTS[ident] = check(case)
        if host:
            RESULTS[ident]["checkerboard"] = list(map(int, re.search(r"PLANAR_CELL_GRID([ 0-9]+)", log)[1].split()))

    if unavailable:
        raise NoGPU(", ".join(unavailable))

    restart = work(test, label + "restart")
    if host:
        shutil.copyfile(case / "data.restart", restart / "data.atoms")
        shutil.copyfile(case / "datos.nml", restart / "datos.nml")
        code, log = run(restart, engine, "host.log")
        assert code == 0, log
    else:
        shutil.copyfile(case / "data.restart", restart / "data.restart")
        shutil.copyfile(case / "input-restart.nml", restart / "datos.nml")
        mc(restart)
    RESULTS["restart"] = check(restart)


def lj_test(host=False):
    test = "lj_lammps"
    if host:
        for density in (0.3, 0.6):
            reference_case = BASE / test / "work" / f"nvt_{density}"
            case = work(test, f"host_{density}")
            shutil.copyfile(reference_case / "md_final.data", case / "data.atoms")
            shutil.copyfile(reference_case / "datos.nml", case / "datos.nml")
            code, log = run(case, [str(HOST), "energy", "datos.nml"], "host.log")
            assert code == 0, log
            energy = float(re.search(r"HOST_ENERGY_PRESSURE\s+(\S+)", log)[1])
            target = static(case, "data.atoms")
            RESULTS[str(density)] = comparison([energy, 0], [target, 0], relative=1e-6, sigma=None)
        return
    references = json.loads((BASE / test / "reference.json").read_text())
    unavailable = []
    for density in (0.3, 0.6):
        case = work(test, f"mc_{density}")
        eq = 5000
        setup_case(case, "LJ", 48, density, temperature=TEMPERATURE, steps=20000, eq=eq,
                   nsave=50, ndump=25000)
        if try_mc(case, unavailable) is None:
            continue
        samples = mc_stats(case, eq)
        for quantity in ("U/N", "P"):
            RESULTS[f"{density} NVT {quantity}"] = comparison(samples[quantity], references[str(density)][quantity],
                                                             relative=0.01)
        static_case = work(test, f"static_{density}")
        shutil.copyfile(case / "data.restart", static_case / "data.atoms")
        text = (case / "datos.nml").read_text().replace("istep_fin=20000, Neq=5000", "istep_fin=0, Neq=0")
        (static_case / "datos.nml").write_text(text)
        log = mc(static_case)
        value = float(re.search(r"Initial GPU energy =\s+(\S+)", log)[1])
        target = static(static_case, "data.atoms")
        RESULTS[f"{density} static total PE"] = comparison([value, 0], [target, 0], relative=1e-6, sigma=None)
    case = work(test, "mc_npt")
    eq = 5000
    setup_case(case, "LJ", 48, 0.6, temperature=TEMPERATURE, steps=20000, eq=eq,
               nsave=50, ndump=25000, pressure=references["0.6"]["P"][0])
    try_mc(case, unavailable)
    if unavailable:
        raise NoGPU(", ".join(unavailable))
    RESULTS["NPT rho"] = comparison(mc_stats(case, eq)["rho"], references["npt"]["rho"], relative=0.01)


def hard_disks():
    test = "hard_disks"
    references = json.loads((BASE / test / "reference.json").read_text())
    eq = 4000
    unavailable = []
    for eta in (0.1, 0.3, 0.5):
        rho = 4*eta/math.pi
        case = work(test, f"nvt_{eta}")
        setup_case(case, "HS", 24, rho, steps=18000, eq=eq, nsave=100, ndump=40)
        if try_mc(case, unavailable):
            mean, err = mc_stats(case, eq, hs=True)["P"]
            z = [mean/rho, err/rho]
            RESULTS[f"{eta} Z vs Kolafa-Rottner"] = comparison(z, [kolafa_rottner(eta), 0], relative=0.01, sigma=None)
            if eta > 0.1:
                RESULTS[f"{eta} Z vs independent MC"] = comparison(z, references[str(eta)]["independent MC"]["Z"])
        if eta > 0.1:
            case = work(test, f"npt_{eta}")
            setup_case(case, "HS", 24, rho*1.02, steps=18000, eq=eq, nsave=100, ndump=22000,
                       pressure=rho*kolafa_rottner(eta), iscale=1, vmax0=round(2.3/(rho*1.02), 4))
            if try_mc(case, unavailable):
                RESULTS[f"{eta} NPT rho"] = comparison(mc_stats(case, eq, hs=True)["rho"], [rho, 0],
                                                        relative=0.01, sigma=None)

    case = work(test, "binary")
    setup_case(case, "HS", 20, 0.30, species=2, steps=4000, eq=1000, nsave=50, ndump=5000,
               pressure=0.65, iscale=2)
    try_mc(case, unavailable)
    if unavailable:
        raise NoGPU(", ".join(unavailable))
    measured = mc_stats(case, 1000, hs=True)
    bounds, atoms = atomic_data(case / "data.restart")
    assert bounds["z"] == (-0.5, 0.5) and np.all(atoms[:, 4] == 0)
    lengths = np.array([b[1]-b[0] for b in (bounds["x"], bounds["y"])])
    pairs = atoms[:, None, 2:4]-atoms[None, :, 2:4]
    pairs -= lengths*np.rint(pairs/lengths)
    d = np.linalg.norm(pairs, axis=-1)
    species = atoms[:, 1].astype(int)-1
    sigma = np.array([[1, 1.2], [1.2, 1.4]])[species[:, None], species[None, :]]
    minimum = float(np.min((d-sigma)[np.triu_indices(len(d), 1)]))
    RESULTS["mixture"] = {"P": measured["P"], "rho": measured["rho"], "min gap": minimum,
                          "passed": minimum >= 0.0 and 0 < measured["rho"][0] < 1 and
                          0 < measured["P"][0] < 10}


def gr_test():
    for eta in (0.1, 0.3, 0.5):
        case = work_path("hard_disks", f"nvt_{eta}")
        if "No CUDA GPU available" in read_log(case, "mc.log"):
            raise NoGPU(str(case))
        contact = contact_blocks(case / "trajectory.lammpstrj")
        g, err = float(np.mean(contact)), float(np.std(contact, ddof=1)/np.sqrt(len(contact)))
        rho = 4*eta/math.pi
        p, p_err = mc_stats(case, 4000, hs=True)["P"]
        RESULTS[str(eta)] = {"g_contact": [g, err],
                             **comparison([p/rho, p_err/rho], [1+2*eta*g, 2*eta*err])}


def move_test(test):
    model = "TABLE" if test == "hmc" else "LJ"
    nside = 12 if test == "hmc" else 20
    species = 2 if test == "swap" else 1
    density, temp = (0.25, 1.0) if test == "avbmc" else (0.4, 1.2)
    eq = 4000
    stats = {}
    options = {"avbmc": "avbmc", "swap": "swaps", "hmc": "hmc"}
    unavailable = []
    for enabled in (False, True):
        case = work(test, "on" if enabled else "off")
        setup_case(case, model, nside, density, temperature=temp, species=species, steps=16000,
                   eq=eq, nsave=50, ndump=10000, seed=4325+int(enabled), **{options[test]: enabled})
        log = try_mc(case, unavailable)
        if log is None:
            continue
        stats[enabled] = mc_stats(case, eq)
        if enabled:
            if test == "avbmc":
                diagnostics = np.genfromtxt(case / "avbmc_diagnostics.csv", delimiter=",", names=True, dtype=None, encoding=None)
                accepts = {k: int(sum(diagnostics["accepted"][diagnostics["direction"] == k])) for k in ("in", "out")}
                RESULTS["accepted"] = {**accepts, "passed": min(accepts.values()) > 0}
            elif test == "swap":
                matches = re.search(r"Identity Swaps \(Production\): Attempted =\s+(\d+), Accepted =\s+(\d+)", log)
                assert matches, "Missing swap statistics"
                _, atoms = atomic_data(case / "data.restart")
                initial_composition = np.bincount(atomic_data(case / "data.atoms")[1][:, 1].astype(int))
                final_composition = np.bincount(atoms[:, 1].astype(int))
                RESULTS["accepted"] = {"attempted": int(matches[1]), "accepted": int(matches[2]),
                                       "passed": int(matches[2]) > 0 and
                                       bool(np.array_equal(initial_composition, final_composition))}
            else:
                n_accept, n_reject = log.count("] ACCEPTED | E_pe"), log.count("] REJECTED | E_pe")
                acceptance = n_accept/(n_accept+n_reject)
                assert "dimension 2" in read_log(case, "lammps_run.log")
                data_plane(case / "lammps_hmc.data")
                RESULTS["HMC acceptance"] = {"measured": acceptance, "passed": 0.2 <= acceptance <= 1.0}
    if unavailable:
        raise NoGPU(", ".join(unavailable))
    for quantity in ("U/N", "P"):
        RESULTS[quantity] = comparison(stats[True][quantity], stats[False][quantity])


def hmc_host():
    unsupported = work("hmc", "ssp")
    setup_case(unsupported, "SSP", 8, 0.35, hmc=True)
    mc(unsupported, expect="HMC with SSP/rigid bodies not supported in 2D")
    RESULTS["SSP HMC"] = "rejected with the planar rigid-body diagnostic"
    case = work("hmc", "host")
    setup_case(case, "TABLE", 8, 0.35, hmc=True)
    code, log = run(case, [str(HOST), "hmc", "datos.nml"], "host.log")
    assert code == 0, log
    assert "dimension 2" in read_log(case, "lammps_run.log")
    assert "all z positions and velocities are exactly zero" in log
    delta_h, probability = map(float, re.search(r"HMC_DELTA_H_AND_PROBABILITY\s+(\S+)\s+(\S+)", log).groups())
    kinetic_energy = float(re.search(r"HMC_INITIAL_KINETIC_ENERGY\s+(\S+)", log)[1])
    RESULTS["2D MD"] = {"steps": 20, "max |z|": 0, "max |vz|": 0, "atoms": data_plane(case / "lammps_hmc.data"),
                        "initial kinetic energy": kinetic_energy, "Maxwell kinetic energy mean and SD": [64, 8],
                        "delta H": delta_h, "single-trajectory Metropolis probability": probability}


def hs_host(test):
    env = None
    if test == "gr":
        # Match the ten-shell log fit used by the independent replay reference.
        env = dict(os.environ, MCCB_HS_NBINS="10", MCCB_HS_SHELL="0.0025", MCCB_HS_FIT="log1")
    for eta in (0.1, 0.3, 0.5):
        rho = 4*eta/math.pi
        case = work("hard_disks", f"host_{eta}")
        setup_case(case, "HS", 16, rho)
        if ISOLATED_RUN:
            source = BASE / "hard_disks" / "work" / f"host_{eta}" / "hs_frames.bin"
            shutil.copyfile(source, case / "hs_frames.bin")
        code, log = run(case, [str(HOST), "hs_hist", "datos.nml"], "host.log", env=env)
        assert code == 0, log
        z = np.array([float(x) for x in re.findall(r"HS_BLOCK_PRESSURE\s+(\S+)", log)])/rho
        assert len(z) == 20
        result = [float(np.mean(z)), float(np.std(z, ddof=1)/np.sqrt(len(z)))]
        if test == "gr":
            lengths = np.array(re.search(r"HS_BOX_LENGTHS\s+(\S+)\s+(\S+)", log).groups(), dtype=float)
            g = replay_contacts(case / "hs_frames.bin", lengths, 256)
            g_mean, g_se = float(np.mean(g)), float(np.std(g, ddof=1)/np.sqrt(len(g)))
            actual_rho = 256/np.prod(lengths)
            z_ref = [(1+np.pi/2*actual_rho*g_mean)*actual_rho/rho, np.pi/2*actual_rho**2*g_se/rho]
            RESULTS[str(eta)] = {"g_contact": [g_mean, g_se],
                                 **comparison(result, z_ref, relative=1e-4, sigma=None)}
        else:
            RESULTS[str(eta)] = comparison(result, [kolafa_rottner(eta), 0], relative=0.01, sigma=None)


def avbmc_host():
    case = work("avbmc", "host")
    setup_case(case, "LJ", 8, 0.35)
    code, log = run(case, [str(HOST), "avbmc", "datos.nml"], "host.log")
    assert code == 0, log
    values = list(map(float, re.search(r"AVBMC_R2\s+(\S+)\s+(\S+)", log).groups()))
    RESULTS["disk mean squared radius"] = comparison(values, [1.5**2/2, 0], relative=0.01, sigma=None)
    RESULTS["inside and outside"] = {"positions checked": 200000, "max |z|": 0}
    linked, full = map(float, re.search(r"AVBMC_TRIAL_ENERGY_DELTAS\s+(\S+)\s+(\S+)", log).groups())
    RESULTS["periodic trial energy"] = {"linked delta U": linked, "full-system delta U": full}


def examples(host=False):
    unavailable = []
    for label in ("HS2D", "LJ2D", "TABLE2D"):
        case = work("examples", ("host_" if host else "") + label)
        for source in (ROOT / "examples" / label).iterdir():
            if source.name in ("data.atoms", "datos.nml", "pot11.dat"):
                shutil.copyfile(source, case / source.name)
        if host:
            code, log = run(case, [str(HOST), "geometry", "datos.nml"], "host.log")
            assert code == 0, log
            grid = list(map(int, re.search(r"PLANAR_CELL_GRID([ 0-9]+)", log)[1].split()))
            RESULTS[label] = {"atoms": data_plane(case / "data.atoms"), "checkerboard": grid}
        elif try_mc(case, unavailable):
            RESULTS[label] = {"atoms": data_plane(case / "data.restart")}
    if unavailable:
        raise NoGPU(", ".join(unavailable))


PATCHY_RUNNER = SimpleNamespace(work=work, run=run, mc=mc, HOST=HOST,
                               mc_stats=mc_stats, comparison=comparison)


def patchy_case(name, host=False):
    if name.endswith("_static"):
        results = patchy.static_checks(name, PATCHY_RUNNER, host)
    elif name.endswith("_quad"):
        results = patchy.quad_checks(name.split("_")[0].upper(), None if host else PATCHY_RUNNER)
    elif name == "ssp_lammps":
        results = patchy.lammps_checks(PATCHY_RUNNER, host)
    else:
        results = patchy.avbmc_checks(PATCHY_RUNNER, host)
    RESULTS.update(results)


TESTS = {"io": io_test, "lj_lammps": lj_test, "hard_disks": hard_disks, "gr": gr_test,
         "avbmc": lambda: move_test("avbmc"), "hmc": lambda: move_test("hmc"),
         "swap": lambda: move_test("swap"), "examples": examples}
HOST_TESTS = {"io": lambda: io_test(host=True), "lj_lammps": lambda: lj_test(host=True),
              "hard_disks": lambda: hs_host("hard_disks"), "gr": lambda: hs_host("gr"),
              "avbmc": avbmc_host, "hmc": hmc_host, "examples": lambda: examples(host=True)}

PATCHY_CASES = ("ssp_static", "ssp_quad", "ssp_lammps", "ljg_static", "ljg_quad", "ssp_avbmc")
TESTS.update({name: (lambda name=name: patchy_case(name)) for name in PATCHY_CASES})
HOST_TESTS.update({name: (lambda name=name: patchy_case(name, host=True)) for name in PATCHY_CASES})

ORIENT3D_CASES = {"orient3d_static_lammps": orient3d.static_checks,
                  "orient3d_quad": orient3d.quad_checks, "orient3d_moves": orient3d.move_checks}
TESTS.update({name: (lambda check=check: RESULTS.update(check(PATCHY_RUNNER, False)))
              for name, check in ORIENT3D_CASES.items()})
HOST_TESTS.update({name: (lambda check=check: RESULTS.update(check(PATCHY_RUNNER, True)))
                   for name, check in ORIENT3D_CASES.items()})
TESTS["orient3d_vs_3Dcode"] = lambda: RESULTS.update(orient3d.cross_checks(PATCHY_RUNNER))

VMMC_CASES = {"vmmc_static": vmmc.static_checks, "vmmc_sampling": vmmc.check_equilibrium}
TESTS.update({name: (lambda check=check: RESULTS.update(check(PATCHY_RUNNER)))
              for name, check in VMMC_CASES.items()})
HOST_TESTS.update({name: (lambda check=check: RESULTS.update(check(PATCHY_RUNNER, host=True)))
                   for name, check in VMMC_CASES.items()})
TESTS["vmmc_efficiency"] = lambda: RESULTS.update(vmmc.efficiency(PATCHY_RUNNER))

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--host", action="store_true", help="run supplemental direct host checks")
    parser.add_argument("tests", nargs="*", help="case directories to run (default all)")
    args = parser.parse_args()
    tests = HOST_TESTS if args.host else TESTS
    failed = False
    for name in args.tests or tests:
        RESULTS.clear()
        try:
            tests[name]()
            status = "passed" if all(not isinstance(x, dict) or x.get("passed", True)
                                     for x in RESULTS.values()) else "failed"
        except NoGPU as error:
            status = "blocked"
            RESULTS["detail"] = str(error)
        except Exception as error:
            status = "failed"
            RESULTS["detail"] = repr(error)
        record = {"status": status, **RESULTS}
        print(name, json.dumps(record), flush=True)
        result_dir = OUTPUT / name
        result_dir.mkdir(parents=True, exist_ok=True)
        (result_dir / ("host_results.json" if args.host else "results.json")).write_text(
            json.dumps(record, indent=2) + "\n")
        failed |= status != "passed"
    raise SystemExit(int(failed))
