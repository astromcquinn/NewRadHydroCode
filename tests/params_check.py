#!/usr/bin/env python3
"""The drivers' parameter handling (docs/production_run.md section 11).

usage: params_check.py --rt RT_DRIVER [--radhydro RADHYDRO] [--hydro HYDRO_DRIVER]
                       [--pm PM_DRIVER] --src SOURCE_DIR --work WORKDIR

1. A --set key that no parser of the driver knows is an error (exit code
   != 0, the message names the key and, for a misspelling, the key meant).
2. A malformed number is an error: trailing characters, an empty value, NaN,
   an infinity, a fraction or an exponent in an integer.
3. Fortran exponents (3d-1, 3D-1) are read as before: the run with
   c_reduced = 3D-1 writes the same stats.txt as the run with 0.3.
4. An unknown key in params.txt is a warning (exit 0) and an error with
   --strict-params.
5. params_effective.txt (Log/params_effective.txt for radhydro) lists every
   key of the driver's parsers (found in the sources: `key == "name"`) with
   its value and origin, and no other key.
"""
import argparse
import os
import re
import shutil
import subprocess
import sys

fails = []


def run(cmd):
    r = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    return r.returncode, r.stdout, r.stderr


def expect_error(name, cmd, *needles):
    """the driver exits with an error (not a crash) and names the needles"""
    rc, out, err = run(cmd)
    if rc == 0 or rc < 0:
        fails.append(f"{name}: exit code {rc}, expected an error")
    for n in needles:
        if n not in err:
            fails.append(f"{name}: the message does not name '{n}': {err.strip()[-300:]}")
    print(f"  {name}: exit {rc}: {err.strip().splitlines()[-1] if err.strip() else ''}")


def expect_ok(name, cmd):
    rc, out, err = run(cmd)
    if rc != 0:
        fails.append(f"{name}: exit code {rc}: {err.strip()[-300:]}")
    return out, err


def parser_keys(src, files):
    keys = set()
    for f in files:
        text = open(os.path.join(src, f)).read()
        keys |= set(re.findall(r'\bkey == "([A-Za-z0-9_]+)"', text))
        keys |= set(re.findall(r'\bk == "([A-Za-z0-9_]+)"', text))
    return keys


def effective(path):
    """key -> (value, origin) and the derived.* entries"""
    kv, derived = {}, {}
    for line in open(path):
        if line.startswith("#") or "=" not in line:
            continue
        body, _, origin = line.rstrip("\n").partition("#")
        k, _, v = body.partition("=")
        (derived if k.strip().startswith("derived.") else kv)[k.strip()] = (v.strip(), origin.strip())
    return kv, derived


def check_keys(name, path, expected):
    kv, _ = effective(path)
    missing = sorted(expected - set(kv))
    extra = sorted(set(kv) - expected)
    if missing:
        fails.append(f"{name}: parser keys missing from {os.path.basename(path)} "
                     f"(add them to the record_*_params function): {missing}")
    if extra:
        fails.append(f"{name}: keys in {os.path.basename(path)} that no parser knows: {extra}")
    print(f"  {name}: {len(kv)} keys in {os.path.relpath(path)}")
    return kv


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rt", required=True)
    ap.add_argument("--radhydro")
    ap.add_argument("--hydro")
    ap.add_argument("--pm")
    ap.add_argument("--src", required=True)
    ap.add_argument("--work", required=True)
    a = ap.parse_args()
    src, work = os.path.abspath(a.src), os.path.abspath(a.work)
    if os.path.isdir(work):
        shutil.rmtree(work)
    os.makedirs(work)
    T = os.path.join(src, "tests")

    # the keys of the group parsers, from the sources
    G = {g: parser_keys(src, [f"src/{g}.cpp"]) for g in
         ["rt_moments", "recomb_rad", "otvet_closure", "rt_backend", "plane_parallel", "cosmology", "cosmo_params",
          "pm_backend", "amrex_state", "hydro_unsplit", "hydro_backend", "xray_background", "halo_sources"]}
    G["pm_backend"].add("zoom_gas_ics")  # matched in a loop over names
    rtm = G["rt_moments"] | G["recomb_rad"] | G["otvet_closure"]
    cosmo = G["cosmology"] | G["cosmo_params"]
    am = {"am_l0", "am_l1", "am_l2", "am_a0", "am_a1", "am_m0", "am_m1", "am_b"}  # LuvModel::name

    # ------------------------------------------------------------------ rt_driver
    print("rt_driver")
    prob = os.path.join(T, "problems", "uniform_1src")
    rt = [a.rt, prob]
    o = os.path.join(work, "rt")
    expect_error("unknown --set key", rt + [o + "_e", "--set", "legacy_phyics=0"], "legacy_phyics", "legacy_physics")
    for bad in ["c_reduced=0.3extra", "c_reduced=", "c_reduced=nan", "c_reduced=inf", "c_reduced=-inf",
                "c_reduced=0.3 0.4", "N=16.9", "nsteps=1e1", "threads=2x", "moment_nsub=4.0", "T_min=1e4K",
                "omegam=0.3x", "omegam=nan", "plane_gamma12=inf", "rt_cells_per_substep=", "ray_rotate_seed=1.5"]:
        expect_error(f"--set {bad}", rt + [o + "_e", "--set", bad], bad.split("=")[0])
    expect_error("--set without =", rt + [o + "_e", "--set", "legacy_rt"], "legacy_rt")
    expect_error("--nsteps 1x", rt + [o + "_e", "--nsteps", "1x"], "--nsteps")
    if os.path.exists(o + "_e"):
        fails.append("rt_driver: a refused run created its output directory")
    # the Fortran forms give the run of the C form
    stats = {}
    for tag, val in [("c", "0.3"), ("d", "3d-1"), ("D", "3.D-1"), ("e", "+3.0E-1")]:
        expect_ok(f"c_reduced={val}", rt + [f"{o}_{tag}", "--nsteps", "2", "--set", f"c_reduced={val}",
                                            "--set", "legacy_rt = 0"])
        stats[tag] = open(os.path.join(f"{o}_{tag}", "step_0002", "stats.txt")).read()
        kv, derived = effective(os.path.join(f"{o}_{tag}", "params_effective.txt"))
        if kv.get("c_reduced") != ("0.3", "--set"):
            fails.append(f"rt_driver c_reduced={val}: params_effective.txt has {kv.get('c_reduced')}")
    if len(set(stats.values())) != 1:
        fails.append("rt_driver: c_reduced = 0.3, 3d-1, 3.D-1, +3.0E-1 give different runs")
    kv = check_keys("rt_driver", os.path.join(o + "_c", "params_effective.txt"),
                    parser_keys(src, ["src/io.cpp"]) | rtm | G["rt_backend"] | G["plane_parallel"] | cosmo)
    for k, want in [("N", ("32", "params.txt")), ("nsteps", ("2", "--nsteps")), ("legacy_rt", ("0", "--set")),
                    ("legacy_physics", ("1", "default")), ("rt_method", ("rays", "default")),
                    ("photon_conserve", ("0", "derived: follows legacy_physics"))]:
        if kv.get(k) != want:
            fails.append(f"rt_driver params_effective.txt: {k} = {kv.get(k)}, expected {want}")
    if "Nray_max" not in "".join(derived):
        fails.append("rt_driver params_effective.txt: no derived.Nray_max")
    # params.txt: an unknown key warns, --strict-params refuses; a bad number is an error
    p2 = os.path.join(work, "prob_unknown")
    shutil.copytree(prob, p2)
    with open(os.path.join(p2, "params.txt"), "a") as f:
        f.write("legacy_phyics = 0   # misspelled\nsome_other_code_key = 1\n")
    out, err = expect_ok("params.txt with unknown keys", [a.rt, p2, o + "_u", "--nsteps", "1"])
    if "legacy_phyics" not in err or "some_other_code_key" not in err or "warning" not in err:
        fails.append(f"rt_driver: no warning for the unknown params.txt keys: {err.strip()[-300:]}")
    if err.count("warning") != 1:
        fails.append("rt_driver: the unknown params.txt keys are not reported in one warning")
    expect_error("params.txt with unknown keys, --strict-params",
                 [a.rt, p2, o + "_e", "--nsteps", "1", "--strict-params"], "legacy_phyics", "some_other_code_key")
    out, err = expect_ok("--strict-params, known keys only", rt + [o + "_s", "--nsteps", "1", "--strict-params"])
    if "warning" in err:
        fails.append("rt_driver: a warning for a params.txt of known keys")
    p3 = os.path.join(work, "prob_badnum")
    shutil.copytree(prob, p3)
    with open(os.path.join(p3, "params.txt"), "a") as f:
        f.write("c_reduced = 0.3 extra\n")
    expect_error("params.txt with a malformed number", [a.rt, p3, o + "_e", "--nsteps", "1"], "c_reduced")

    # ------------------------------------------------------------------ hydro_driver
    if a.hydro:
        print("hydro_driver")
        prob = os.path.join(T, "problems_hydro", "sod_x")
        h = [a.hydro, prob]
        o = os.path.join(work, "hydro")
        expect_error("unknown --set key", h + [o + "_e", "--quiet", "--set", "hydro_shceme=unsplit"],
                     "hydro_shceme", "hydro_scheme")
        expect_error("another driver's key", h + [o + "_e", "--quiet", "--set", "legacy_physics=0"], "legacy_physics")
        for bad in ["nsteps=2.5", "unsplit_cfl=0.4x", "unsplit_cfl=nan", "dual_energy=", "omegab=inf"]:
            expect_error(f"--set {bad}", h + [o + "_e", "--quiet", "--set", bad], bad.split("=")[0])
        expect_ok("unsplit_cfl=4d-1", h + [o, "--quiet", "--nsteps", "1", "--set", "hydro_scheme=unsplit",
                                           "--set", "unsplit_cfl=4d-1"])
        kv = check_keys("hydro_driver", os.path.join(o, "params_effective.txt"),
                        {"N", "z_init", "nsteps", "timestep", "da_sim"} | G["hydro_unsplit"] | G["hydro_backend"]
                        | cosmo)
        for k, want in [("unsplit_cfl", ("0.4", "--set")), ("hydro_scheme", ("unsplit", "--set")),
                        ("nsteps", ("1", "--nsteps"))]:
            if kv.get(k) != want:
                fails.append(f"hydro_driver params_effective.txt: {k} = {kv.get(k)}, expected {want}")

    # ------------------------------------------------------------------ pm_driver
    if a.pm:
        print("pm_driver")
        prob = os.path.join(T, "problems_pm", "pancake_x")
        pm = [a.pm, prob]
        o = os.path.join(work, "pm")
        expect_error("unknown --set key", pm + [o + "_e", "--quiet", "--set", "pm_refin=2"], "pm_refin", "pm_refine")
        expect_error("unknown argument", pm + [o + "_e", "--quiet", "--sett", "pm_refine=1"], "--sett")
        for bad in ["nsteps=2.5", "Ngas=abc", "da_sim=1e-3x", "pk_every=", "mf=1 0", "pm_mlmg_tol=nan"]:
            expect_error(f"--set {bad}", pm + [o + "_e", "--quiet", "--set", bad], bad.split("=")[0])
        expect_ok("--nsteps 1", pm + [o, "--quiet", "--nsteps", "1", "--set", "pm_mlmg_tol=1D-6"])
        kv = check_keys("pm_driver", os.path.join(o, "params_effective.txt"),
                        parser_keys(src, ["apps/pm_driver.cpp"]) | G["pm_backend"] | G["rt_backend"] | cosmo)
        if kv.get("pm_mlmg_tol") != ("1e-06", "--set"):
            fails.append(f"pm_driver params_effective.txt: pm_mlmg_tol = {kv.get('pm_mlmg_tol')}")

    # ------------------------------------------------------------------ radhydro
    if a.radhydro:
        print("radhydro")
        prob = os.path.join(T, "problems_full", "smoke")
        rh = [a.radhydro, prob]
        o = os.path.join(work, "full")
        expect_error("unknown --set key", rh + [o + "_e", "--quiet", "--set", "legacy_phyics=0"],
                     "legacy_phyics", "legacy_physics")
        expect_error("another driver's key", rh + [o + "_e", "--quiet", "--set", "nsteps=3"], "nsteps")
        for bad in ["c_reduced=0.3extra", "restart_every=2.9", "N=16.0", "zdata1=30,2x", "fof_min_npart=8.5",
                    "xray_dlog=nan", "omegam=inf", "c_reduced_schedule=1,0.5x,0.3", "movie_dz=", "box=0",
                    "amrex_refine_box=0,0,0,7,7,7.5", "sf_efficiency=1e-2 x", "am_norm_z=8,9x", "f_esc=0.1.2",
                    "xray_st=0.3,0.6,p", "unsplit_cfl=0,4", "ray_dump_every=2.5", "T_max=1e7K"]:
            expect_error(f"--set {bad}", rh + [o + "_e", "--quiet", "--set", bad], bad.split("=")[0])
        if os.path.exists(o + "_e"):
            fails.append("radhydro: a refused run created its output directory")
        sets = ["--set", "run_steps=1", "--set", "c_reduced=3D-1", "--set", "fof_min_npart=8d0",
                "--set", "c_reduced_schedule=1 0.5 3d-1", "--set", "f_esc=1.5d-1", "--set", "movie_dz = 5.0D-1",
                "--set", "movie_fields=fHI"]
        expect_ok("Fortran numbers", rh + [o, "--quiet"] + sets)
        own = parser_keys(src, ["apps/radhydro.cpp"])
        kv = check_keys("radhydro", os.path.join(o, "Log", "params_effective.txt"),
                        own | rtm | G["plane_parallel"] | G["rt_backend"] | G["pm_backend"] | G["amrex_state"]
                        | G["hydro_unsplit"] | G["hydro_backend"] | cosmo | G["xray_background"] | G["halo_sources"]
                        | am)
        _, derived = effective(os.path.join(o, "Log", "params_effective.txt"))
        for k, want in [("N", ("16", "params.txt")), ("c_reduced", ("0.3", "--set")),
                        ("c_reduced_schedule", ("1 0.5 0.3", "--set")), ("fof_min_npart", ("8", "--set")),
                        ("f_esc", ("0.15", "--set")), ("movie_dz", ("0.5", "--set")), ("run_steps", ("1", "--set")),
                        ("zdata1", ("30 20", "params.txt")), ("source_mode", ("legacy", "params.txt")),
                        ("hydro_scheme", ("legacy", "default")), ("omegam", ("0.27", "default")),
                        ("movie_z0", ("30", "derived: the first zdata1 redshift")),
                        ("photon_conserve", ("0", "derived: follows legacy_physics")),
                        ("thermal_floor", ("1", "derived: follows thermal_init"))]:
            if kv.get(k) != want:
                fails.append(f"radhydro params_effective.txt: {k} = {kv.get(k)}, expected {want}")
        for k in ["derived.Nray_max", "derived.ranks", "derived.threads", "derived.restart_from"]:
            if k not in derived:
                fails.append(f"radhydro params_effective.txt: no {k}")
        # the record is not among the files a restart check compares: it is in Log/
        if os.path.exists(os.path.join(o, "params_effective.txt")):
            fails.append("radhydro: params_effective.txt outside Log/")
        # params.txt: unknown keys warn once; --strict-params refuses
        p2 = os.path.join(work, "full_unknown")
        os.makedirs(p2)
        for f in os.listdir(prob):
            if f != "params.txt":
                os.symlink(os.path.join(prob, f), os.path.join(p2, f))
        with open(os.path.join(p2, "params.txt"), "w") as f:
            f.write(open(os.path.join(prob, "params.txt")).read() + "legacy_phyics = 0\nNgas = 16\n")
        out, err = expect_ok("params.txt with unknown keys", [a.radhydro, p2, o + "_u", "--quiet",
                                                             "--set", "run_steps=1"])
        if "legacy_phyics" not in err or "Ngas" not in err or err.count("warning") != 1:
            fails.append(f"radhydro: no single warning for the unknown params.txt keys: {err.strip()[-300:]}")
        expect_error("params.txt with unknown keys, --strict-params",
                     [a.radhydro, p2, o + "_e", "--quiet", "--set", "run_steps=1", "--strict-params"],
                     "legacy_phyics", "Ngas")

    for f in fails:
        print("FAIL", f)
    print("OK" if not fails else f"{len(fails)} failure(s)")
    if not fails:
        shutil.rmtree(work, ignore_errors=True)
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
