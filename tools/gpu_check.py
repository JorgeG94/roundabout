#!/usr/bin/env python3
"""Build the test branch for an NVIDIA GPU, check each unmerged change, name the one behind a failure.

    python3 tools/gpu_check.py                     # build, run, one line per change
    python3 tools/gpu_check.py --only 456 ice-open # only the checks of these changes
    python3 tools/gpu_check.py --no-build          # run again without compiling
    python3 tools/gpu_check.py --full              # then the whole unit suite
    python3 tools/gpu_check.py --mpi               # then 1 rank against 2 (needs 2 GPUs)
    python3 tools/gpu_check.py --cpu               # the same checks on a gfortran build

Run it on a node with a GPU, in the shell that provides CMake, nvfortran and NetCDF. It configures
`build_<arch>` (`--arch`, read from nvidia-smi by default) if that tree does not exist yet, and
builds only what the checks need. Tests run one at a time: they share the GPU.

What is run:
  * the unit tests of each change. Where one program tests several changes, every test case is
    listed here under the change that added it;
  * one day of the small polynya example with frazil, with an open edge and with both, compared
    with CPU values (`CPU_REFERENCE`). A field that was not copied to or from the device shows up
    here even when nothing crashes;
  * the self-tests of the two tools that make edge files;
  * tests of code that several changes touch. A failure there is listed under `shared`, with the
    changes that touch the code.

Logs and `summary.txt` go to `tmp_local_artifacts/gpu_check/`. Exit code: 0 if everything passed,
1 if a check failed, 2 if nothing could be run. Standard library only.

This script belongs to the test branch and is not meant for beta.
"""

import argparse
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "validation_examples/ocean/frazil_polynya"))
from make_frazil_cases import set_key

OUT = ROOT / "tmp_local_artifacts" / "gpu_check"
SHARED, COMBINED = "shared", "combined"

# name on the command line and in the summary: (branch, what it does)
PRS = {
    "454": ("fix/test-device-map-order", "tests map arrays before device kernels (PR 454)"),
    "nu4": ("fix/smag-ah-nu4-background", "nu_4 stays a floor under smag_ah and leith_biharm"),
    "456": ("feat/suspended-frazil", "suspended frazil (PR 456)"),
    "buoyancy": ("feat/frazil-buoyancy", "frazil crystals lighten the water"),
    "ice-open": ("feat/ice-open-boundaries", "sea ice crosses open edges, inverse barometer"),
    "ice-files": ("feat/ice-boundary-files", "sea ice beyond open edges from files"),
    "ocean-files": ("feat/ocean-boundary-files", "ocean values at open edges from files"),
    COMBINED: ("", "frazil and an open edge in one run"),
    SHARED: ("", "code that several changes touch"),
}

# program -> (owner of its cases, {case: change} for the cases another change added)
FRAZIL_ENGINE_CASES = (
    "suspended_frazil_freezeup_closure suspended_frazil_refusals suspended_frazil_restart "
    "suspended_frazil_branch_on_off"
)
ICE_FILE_CASES = "file_as_prescribed file_in_time file_refusals"
TESTS = {
    "test_ocean_top_drag": ("454", {}),
    "test_ocean_periodic": ("454", {}),
    "test_ocean_smag_ah": ("nu4", {}),
    "test_ocean_meke_backscatter": ("nu4", {}),
    "test_ice_frazil_suspended": ("456", {}),
    "test_ocean_density_salinity": ("buoyancy", {}),
    "test_ice_obc": ("ice-open", dict.fromkeys(ICE_FILE_CASES.split(), "ice-files")),
    "test_ocean_obc_data": ("ocean-files", {}),
    "test_cice_engine": (SHARED, {
        **dict.fromkeys(FRAZIL_ENGINE_CASES.split(), "456"),
        "suspended_frazil_buoyancy": "buoyancy",
    }),
    "test_ocean_obc_baroclinic": (SHARED, {}),
    "test_cice_forcing": (SHARED, {}),
    "test_ice_fast": (SHARED, {}),
    "test_ocean_data_input": (SHARED, {}),
    "test_ocean_restart_engine": (SHARED, {}),
    "test_ocean_diag": (SHARED, {}),
    "test_ocean_pgf_fv_mom6": (SHARED, {}),
    "test_ocean_epbl": (SHARED, {}),
    "test_ocean_kappa_shear": (SHARED, {}),
    "test_ocean_redi": (SHARED, {}),
    "test_ocean_isopycnal_slopes": (SHARED, {}),
}
# changes to the code behind a shared check
SUSPECTS = {
    "test_cice_engine": "456, ice-open",
    "test_ocean_obc_baroclinic": "ice-open, ocean-files",
    "test_cice_forcing": "ice-open",
    "test_ice_fast": "ice-open",
    "test_ocean_data_input": "ice-files, ocean-files",
    "test_ocean_restart_engine": "456, ocean-files",
    "test_ocean_diag": "456, buoyancy",
    "test_ocean_pgf_fv_mom6": "buoyancy",
    "test_ocean_epbl": "buoyancy",
    "test_ocean_kappa_shear": "buoyancy",
    "test_ocean_redi": "buoyancy",
    "test_ocean_isopycnal_slopes": "buoyancy",
}
# decomposition cases of test_ocean_decomp_bitid_mpi. The filter matches substrings, so
# `cice_ice_obc` also runs its variants, whose failures are listed on their own.
MPI_CASES = [
    ("456", "cice_ice_frzsus"),
    ("456", "cice_ice_fold_frz"),
    ("ice-files", "cice_ice_obc_file_led"),
    ("ice-files", "cice_ice_fold_obc_file"),
    ("ice-open", "cice_ice_obc"),
    ("ice-open", "cice_ice_fw_mass_obc"),
    ("ice-open", "cice_ice_fold_obc_led"),
    ("ocean-files", "obc_data"),
]
# source file (part of the name) -> change, for compile errors; first match wins
SOURCES = [
    ("rdb_ice_frazil_suspended", "456"),
    ("rdb_ocean_density_salinity", "buoyancy"),
    ("rdb_ice_obc_input", "ice-files"),
    ("rdb_ice_obc", "ice-open"),
    ("rdb_ice_remap_flux", "ice-open"),
    ("rdb_ocean_p_surf", "ice-open"),
    ("rdb_ocean_obc", "ocean-files"),
    ("rdb_ocean_lateral_mix", "nu4"),
    ("rdb_ocean_horizontal_viscosity", "nu4"),
]
# self-tests of the tools: ctest name -> (change, program to build)
TOOLS = {
    "rdb_ice_edge_to_model_selftest": ("ice-files", "ice_edge_to_model"),
    "rdb_ocean_edge_to_model_selftest": ("ocean-files", "ocean_edge_to_model"),
}

# ---- example runs -----------------------------------------------------------
EXAMPLE = ROOT / "validation_examples/ocean/frazil_polynya/frazil_polynya.toml"
COMMON = [
    ("time", "t_end", "86400.0"),
    ("logging", "status_interval", "21600.0"),
]
FRAZIL = [("ocean.ice_frazil", "enable", "true")]
OPEN_EDGE = [
    ("ocean.bc", "north", '"open"'),
    ("ocean.bc", "north_inflow_T", "-1.85"),
    ("ocean.bc", "north_inflow_S", "34.3"),
    ("ocean.ice_obc", "north", '"zero_gradient"'),
]
RUNS = {
    "polynya_reference": (SHARED, []),
    "polynya_frazil_weightless": ("456", [*FRAZIL, ("ocean.ice_frazil", "buoyancy", "false")]),
    "polynya_frazil": ("buoyancy", FRAZIL),
    "polynya_open_edge": ("ice-open", OPEN_EDGE),
    "polynya_frazil_open_edge": (COMBINED, FRAZIL + OPEN_EDGE),
}
TOLERANCE = 0.01
# The last history record of the runs above: {run: {field: (min, max, mean)}}, serial gfortran 15.3.
# TOLERANCE is relative to maximum - minimum of the field. Two CPU runs whose wind stress differs
# by one part in 1e8 agree to 4e-4 or better in all of these.
CPU_REFERENCE = {
    "polynya_reference": {
        "temperature": (-2.10319, -1.85, -1.85905),
        "salinity": (34.261, 34.4122, 34.3163),
        "KE": (0.0, 0.0358437, 0.00130791),
        "aice": (0.0988725, 0.999997, 0.805426),
        "hi": (0.00556799, 1.33072, 0.151445),
        "congel": (0.0, 11.5701, 6.09794),
        "fhocn_ai": (-1.84771e-05, 7.67172e-71, -1.46063e-06),
    },
    "polynya_frazil": {
        "temperature": (-2.10319, -1.85, -1.86088),
        "salinity": (34.261, 34.4082, 34.3143),
        "KE": (0.0, 0.0367043, 0.0013549),
        "aice": (0.0817634, 0.999996, 0.787616),
        "hi": (0.00460668, 1.18316, 0.132955),
        "congel": (0.0, 11.5509, 6.2463),
        "fhocn_ai": (-2.22352e-05, 0.0, -1.77665e-06),
        "frazil_conc": (0.0, 0.000593546, 2.07617e-05),
        "supercooling": (-0.155749, 0.0034022, -0.0751632),
        "frazil_inv": (4.02473, 6.51099, 5.37209),
        "frazil_rise": (0.0, 0.001244, 0.000916471),
    },
    "polynya_landfast": {
        "temperature": (-2.10319, -1.85, -1.85905),
        "salinity": (34.261, 34.4314, 34.3163),
        "KE": (0.0, 0.0715889, 0.00126349),
        "aice": (0.0989686, 1.0, 0.809635),
        "hi": (0.005574, 1.32962, 0.151222),
        "congel": (0.0, 12.086, 6.1377),
        "fhocn_ai": (-3.0702e-05, 1.15219e-64, -1.38745e-06),
        "fast_prod": (0.0, 0.266993, 0.062624),
        "fast_tauy": (0.0, 0.978475, 0.0314111),
        "fast_hold": (0.0, 1.0, 0.0526316),
        "fast_hi": (0.0, 0.161669, 0.00832969),
    },
    "polynya_frazil_landfast": {
        "temperature": (-2.10319, -1.85, -1.86088),
        "salinity": (34.261, 34.4258, 34.3143),
        "KE": (0.0, 0.0677864, 0.00129147),
        "aice": (0.0811171, 1.0, 0.7906),
        "hi": (0.00457123, 1.18069, 0.132809),
        "congel": (0.0, 11.7465, 6.27269),
        "fhocn_ai": (-3.1159e-05, 1.15227e-64, -1.6196e-06),
        "frazil_conc": (0.0, 0.000628287, 2.0734e-05),
        "supercooling": (-0.155814, 0.00364189, -0.075168),
        "frazil_inv": (3.71017, 7.6471, 5.36492),
        "frazil_rise": (0.0, 0.00131681, 0.000916102),
        "fast_prod": (0.0, 0.250091, 0.157023),
        "fast_tauy": (0.0, 0.944311, 0.0307433),
        "fast_hold": (0.0, 1.0, 0.0526316),
        "fast_hi": (0.0, 0.151758, 0.00737627),
    },
}


class Report:
    """The checks done so far: (change, name, status, detail)."""

    def __init__(self, only):
        self.only, self.rows = only, []

    def wants(self, pr):
        return not self.only or pr in self.only

    def add(self, pr, name, ok, detail=""):
        """`ok`: True, False, or None for a check that did not run."""
        if not self.wants(pr):
            return
        self.rows.append((pr, name, ok, detail))
        word = {True: "pass", False: "FAIL", None: "not run"}[ok]
        if ok is not True or not name.startswith("  "):
            print(f"    {word:8}{name.strip()}{'  (' + detail + ')' if detail else ''}", flush=True)

    def text(self, header):
        lines = [*header, ""]
        for pr, (branch, title) in PRS.items():
            rows = [r for r in self.rows if r[0] == pr]
            if not self.wants(pr):
                continue
            bad = [r for r in rows if r[2] is False]
            missing = [r for r in rows if r[2] is None]
            if bad:
                verdict = "FAIL"
            elif missing or not rows:
                verdict = "NOT RUN" if len(missing) == len(rows) else "PARTLY"
            else:
                verdict = "PASS"
            count = f"{sum(r[2] is True for r in rows)}/{len(rows)}"
            lines.append(f"  {verdict:8} {pr:12} {count:>8}  {title}")
            if bad and branch:
                lines.append(f"             branch {branch}")
            for _, name, ok, detail in bad + missing:
                word = "failed" if ok is False else "not run"
                lines.append(f"             {word}: {name.strip()}{': ' + detail if detail else ''}")
        return "\n".join(lines) + "\n"


def run(cmd, log, cwd=ROOT, env=None, timeout=None):
    """Run `cmd` with its output in `log`; return (exit code, output, seconds)."""
    start = time.time()
    with open(log, "w", encoding="utf-8") as fh:
        try:
            code = subprocess.run(
                [str(c) for c in cmd], stdout=fh, stderr=subprocess.STDOUT, cwd=cwd,
                env={**os.environ, **(env or {})}, timeout=timeout, check=False,
            ).returncode
        except subprocess.TimeoutExpired:
            code = "timeout"
        except OSError as err:
            fh.write(str(err))
            code = "cannot start"
    text = Path(log).read_text(encoding="utf-8", errors="replace")
    return code, re.sub(r"\x1b\[[0-9;]*m", "", text), time.time() - start


def query(cmd):
    """First line `cmd` prints, or '' if it cannot run."""
    try:
        out = subprocess.run(cmd, capture_output=True, text=True, cwd=ROOT, check=False)
    except OSError:
        return ""
    lines = [line for line in out.stdout.splitlines() if line.strip()] if out.returncode == 0 else []
    return lines[0].strip() if lines else ""


def reason(text):
    """The line of a log that says what went wrong."""
    for pattern in (
        r"FATAL ERROR.*|.*CUDA_ERROR.*|.*not found on device.*|.*partially present.*",
        r".*(?:SIGSEGV|[Ss]egmentation fault|out of memory).*",
        r"FAIL.*|.*NVFORTRAN-[SF]-.*|.*Error:.*",
        r"ERROR STOP.*|.*[Ee]rror.*",
    ):
        hit = re.search(pattern, text)
        if hit:
            return " ".join(hit.group(0).split())[:160]
    return "see the log"


# ---- build ------------------------------------------------------------------
def configure(build, args):
    # a configure that failed leaves the cache but no Makefile
    if any((build / name).exists() for name in ("Makefile", "build.ninja")):
        cache = (build / "CMakeCache.txt").read_text(errors="replace")
        gpu = re.search(r"^RDB_ENABLE_GPU:BOOL=(ON|TRUE|1)$", cache, re.MULTILINE) is not None
        if gpu == args.cpu:
            sys.exit(f"{build.name} is a {'GPU' if gpu else 'CPU'} build; pass another --build-dir")
        return
    cmd = ["cmake", "-B", build, "-S", ROOT]
    if args.cpu:
        cmd += ["-DCMAKE_Fortran_COMPILER=gfortran", "-DRDB_ENABLE_GPU=OFF"]
    else:
        cmd += ["-DCMAKE_Fortran_COMPILER=nvfortran", "-DRDB_ENABLE_GPU=ON",
                f"-DRDB_GPU_ARCH={args.arch}"]
    if build.name.endswith("_mpi"):
        cmd += ["-DRDB_ENABLE_MPI=ON", "-DRDB_ENABLE_MPI_TESTS=ON"]
    print(f"==> configuring {build.name}", flush=True)
    code, text, _ = run(cmd, OUT / f"configure_{build.name}.log")
    if code != 0:
        print("\n".join(text.rstrip().splitlines()[-25:]))
        print(f"configure failed; log: {OUT / f'configure_{build.name}.log'}")
        sys.exit(2)


def compile_targets(build, targets, args, report, owner):
    """Build the targets; report those that fail to compile and return the ones that are there."""
    print(f"==> building {len(targets)} programs in {build.name} with {args.jobs} jobs", flush=True)
    base = ["cmake", "--build", build, "--parallel", args.jobs, "--target"]
    log = OUT / f"build_{build.name}.log"
    code, text, secs = run([*base, "rdb"], log)
    if code != 0:
        blame = {pr for part, pr in SOURCES for line in text.splitlines()
                 if part in line and re.search(r"NVFORTRAN-[SF]-|Error", line)}
        report.add(blame.pop() if len(blame) == 1 else SHARED, "compile the model", False,
                   f"{reason(text)}; log {log.name}")
        return set()
    keep_going = ["--", "-k", "0"] if (build / "build.ninja").exists() else ["--", "-k"]
    code, text, more = run([*base, *targets, *keep_going], log)
    print(f"    built in {(secs + more) / 60:.0f} min", flush=True)
    done = set(targets)
    if code != 0:
        for target in targets:
            log = OUT / f"build_{target}.log"
            code, text, _ = run([*base, target], log)
            if code != 0:
                done.discard(target)
                report.add(owner(target), f"compile {target}", False,
                           f"{reason(text)}; log {log.name}")
    return done


# ---- checks -----------------------------------------------------------------
def case_results(build, name, only=None):
    """Run a test program through ctest: ({case: (verdict, message)}, cases, exit code, log text).

    A case that stopped the program has the verdict STOPPED, cases after it have none. `only` runs
    that single case.
    """
    cmd = ["ctest", "--test-dir", build, "-V", "--no-tests=error", "-R", f"^rdb_{name}$"]
    code, text, _ = run(cmd, OUT / (f"{name}.{only}.log" if only else f"{name}.log"),
                        env={"RDB_TEST_CASE": only or ""}, timeout=3600)
    text = re.sub(r"^\d+: ?", "", text, flags=re.MULTILINE)
    started = re.findall(r"^\s*Starting (\S+) \.\.\. \((\d+)/(\d+)\)", text, re.MULTILINE)
    results = {case: (verdict, message) for case, verdict, message in re.findall(
        r"^\s*\.\.\. (\S+) \[([A-Z ]+)\](?:\n\s*Message: (.*))?", text, re.MULTILINE)}
    stopped = [only] if only else [case for case, _, _ in started]
    why = "ran out of time" if code == "timeout" else f"stopped the program: {reason(text)}"
    for case in stopped:
        results.setdefault(case, ("STOPPED", why))
    return results, int(started[0][2]) if started else 0, code, text


def unit_test(build, name, report):
    """Run a test program and give each of its cases to the change that owns it."""
    start = time.time()
    owner, others = TESTS[name]
    results, total, code, text = case_results(build, name)
    if len(results) < total or not total:
        # A device error ends the whole program: run the cases it did not reach one by one.
        source = (ROOT / "tests" / f"{name}.F90").read_text(encoding="utf-8")
        for case in re.findall(r'new_unittest\("(\w+)"', source):
            if case not in results and code != "timeout":
                results.update(case_results(build, name, case)[0])
    print(f"  {name}: {len(results)} cases, {time.time() - start:.0f} s", flush=True)
    suspects = f"; code changed by: {SUSPECTS[name]}" if name in SUSPECTS else ""
    for case, (verdict, message) in results.items():
        pr = others.get(case, owner)
        if verdict == "SKIPPED":
            report.add(pr, f"  {name} {case}", None, message or "skipped by the test")
        else:
            ok = verdict in ("PASSED", "EXPECTED FAIL")
            tail = suspects if pr == SHARED else ""
            report.add(pr, f"  {name} {case}", ok, "" if ok else message[:160] + tail)
    for case, pr in others.items():
        if case not in results:
            report.add(pr, f"  {name} {case}", None, "not reached")
    bad = any(verdict not in ("PASSED", "EXPECTED FAIL", "SKIPPED")
              for verdict, _ in results.values())
    if not results or (code != 0 and not bad):
        report.add(owner, f"{name} exit code", False, reason(text) + suspects)


def last_record(text):
    """{field: (min, max, mean)} of the last `[diag]` line of every field."""
    number = r"\s*(\S+)"
    line = rf"^\[diag\] t=\s*\S+ (\S+) \[.*?\]\s+min={number}\s+max={number}\s+mean={number}"
    return {m[0]: m[1:] for m in re.findall(line, text, re.MULTILINE)}


def differences(found, wanted):
    """Fields outside TOLERANCE, as text."""
    out = []
    for field, ref in wanted.items():
        try:
            got = [float(x) for x in found[field]]
        except (KeyError, ValueError):
            out.append(f"{field} is {' '.join(found.get(field, ['missing']))}")
            continue
        scale = ref[1] - ref[0]
        # `not <=` so that NaN is a difference
        if not all(abs(a - b) <= TOLERANCE * scale for a, b in zip(got, ref)):
            out.append(f"{field} max {got[1]:.4g} mean {got[2]:.4g}, "
                       f"CPU {ref[1]:.4g} and {ref[2]:.4g}")
    return out


def example_runs(build, report):
    """One day of the polynya example, with and without the new physics, against the CPU values."""
    where = OUT / "runs"
    shutil.rmtree(where, ignore_errors=True)
    where.mkdir(parents=True)
    for name, (pr, edits) in RUNS.items():
        if not report.wants(pr):
            continue
        lines = EXAMPLE.read_text(encoding="utf-8").splitlines()
        own = [("ocean.diag", "filename", f'"{name}"'), ("output", "output_dir", f'"./{name}"')]
        for edit in [*COMMON, *own, *edits]:
            lines = set_key(lines, *edit)
        (where / f"{name}.toml").write_text("\n".join(lines) + "\n", encoding="utf-8")
        code, text, secs = run([build / "rdb", f"{name}.toml"], where / f"{name}.log", cwd=where,
                               env={"OMP_NUM_THREADS": "1"}, timeout=3600)
        found = last_record(text)
        print(f"  {name}: {secs:.0f} s", flush=True)
        if code != 0:
            report.add(pr, f"{name} runs", False, f"exit {code}: {reason(text)}")
            continue
        bad = differences(found, CPU_REFERENCE[name])
        shown = "; ".join(bad[:3]) + (f"; and {len(bad) - 3} more fields" if len(bad) > 3 else "")
        report.add(pr, f"{name} agrees with the CPU to {TOLERANCE:.0%}", not bad, shown)


def tool_tests(build, built, report):
    for name, (pr, program) in TOOLS.items():
        if not report.wants(pr) or program not in built:
            continue
        cmd = ["ctest", "--test-dir", build, "-V", "--no-tests=error", "-R", f"^{name}$"]
        code, text, _ = run(cmd, OUT / f"{name}.log", timeout=900)
        report.add(pr, name, code == 0, "" if code == 0 else reason(text))


def full_suite(build, args, report):
    """Every other unit test, by exit code."""
    print("==> whole unit suite", flush=True)
    log = OUT / "build_full.log"
    code, text, _ = run(["cmake", "--build", build, "--parallel", args.jobs], log)
    if code != 0:
        report.add(SHARED, "compile the unit suite", False, f"{reason(text)}; log {log.name}")
        return
    _, text, _ = run(["ctest", "--test-dir", build, "-LE", "^mpi$", "--output-on-failure"],
                     OUT / "ctest_full.log")
    count = re.search(r"(\d+) tests failed out of (\d+)", text)
    failed = re.findall(r"^\s*\d+ - (\S+) \((.*?)\)", text, re.MULTILINE)
    for name, how in failed:
        report.add(SHARED, f"unit suite {name}", False, f"{how}; does it fail on beta too?")
    if not failed:
        report.add(SHARED, f"unit suite, {count.group(2) if count else '?'} tests",
                   count is not None and count.group(1) == "0", "" if count else reason(text))


def mpi_checks(args, report):
    """1 rank against 2 ranks, bit for bit, one GPU per rank."""
    build = ROOT / f"{args.build_dir.name}_mpi"
    name = "test_ocean_decomp_bitid_mpi"
    configure(build, args)
    if not args.no_build and not compile_targets(build, [name], args, report, lambda _: SHARED):
        return
    where = OUT / "mpi"
    where.mkdir(exist_ok=True)
    pin = ('export CUDA_VISIBLE_DEVICES=${OMPI_COMM_WORLD_LOCAL_RANK:-${MPI_LOCALRANKID:-'
           '${SLURM_LOCALID:-0}}}; exec "$0"')
    program = build / "tests" / name
    cmd = ["mpirun", "-np", "2"]
    cmd += [program] if args.cpu else ["bash", "-c", pin, program]
    for pr, case in MPI_CASES:
        if not report.wants(pr):
            continue
        code, text, secs = run(cmd, OUT / f"mpi_{case}.log", cwd=where, timeout=14400,
                               env={"RDB_BITID_CASES": case, "OMP_NUM_THREADS": "1"})
        print(f"  {case}: {secs:.0f} s", flush=True)
        ok = code == 0 and "all checks PASSED" in text
        fails = [line for line in text.splitlines() if line.startswith("FAIL ")]
        longer = [c for _, c in MPI_CASES if c != case and c.startswith(case)]
        if not ok and fails and all(any(c in line for c in longer) for line in fails):
            ok = True  # only a variant failed; it has its own entry
        report.add(pr, f"{case}: 2 ranks equal 1 rank", ok, "" if ok else reason(text))


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--only", nargs="+", default=[], metavar="NAME",
                        help=f"only these: {' '.join(PRS)}")
    parser.add_argument("--arch", help="cc70, cc80, cc90 (default: from nvidia-smi)")
    parser.add_argument("--build-dir", type=Path, help="default: build_<arch>")
    parser.add_argument("--jobs", default=str(os.cpu_count() or 4), help="compile jobs")
    parser.add_argument("--no-build", action="store_true", help="use what is already compiled")
    parser.add_argument("--full", action="store_true", help="also the whole unit suite")
    parser.add_argument("--mpi", action="store_true", help="also 1 rank against 2")
    parser.add_argument("--cpu", action="store_true", help="gfortran build, to test this script")
    args = parser.parse_args()
    args.only = [p.lstrip("#") for p in args.only]
    if set(args.only) - set(PRS):
        parser.error(f"--only takes: {' '.join(PRS)}")

    gpu = query(["nvidia-smi", "--query-gpu=name", "--format=csv,noheader"])
    if args.cpu:
        args.arch = "gfortran"
    elif not gpu:
        print("nvidia-smi shows no GPU here. Run this on a GPU node (or with --cpu).")
        return 2
    elif not args.arch:
        cap = query(["nvidia-smi", "--query-gpu=compute_cap", "--format=csv,noheader"])
        if not re.fullmatch(r"\d+\.\d", cap):
            print("Could not read the GPU architecture; pass --arch cc70, cc80 or cc90.")
            return 2
        args.arch = "cc" + cap.replace(".", "")
    args.build_dir = (args.build_dir or ROOT / f"build_{args.arch}").resolve()
    if args.mpi and not args.cpu:
        count = len(subprocess.run(["nvidia-smi", "-L"], capture_output=True, text=True,
                                   check=False).stdout.splitlines())
        if count < 2:
            print("--mpi needs two GPUs, one per rank.")
            return 2
    OUT.mkdir(parents=True, exist_ok=True)

    compiler = query(["gfortran" if args.cpu else "nvfortran", "--version"])
    commit = query(["git", "rev-parse", "--short=10", "HEAD"])
    header = [
        f"Checks of the unmerged branches, commit {commit}, {time.strftime('%Y-%m-%d %H:%M')}",
        f"{'CPU' if args.cpu else gpu + ', ' + args.arch}; {compiler}; {args.build_dir.name}",
    ]
    print("\n".join(header), flush=True)
    report = Report(args.only)
    tests = [t for t, (pr, other) in TESTS.items()
             if any(report.wants(p) for p in {pr, *other.values()})]
    targets = tests + [program for pr, program in TOOLS.values() if report.wants(pr)]

    tool_owner = {program: pr for pr, program in TOOLS.values()}
    configure(args.build_dir, args)
    if args.no_build:
        built = set(targets)
        have_model = (args.build_dir / "rdb").exists()
    else:
        built = compile_targets(args.build_dir, targets, args, report,
                                lambda t: TESTS[t][0] if t in TESTS else tool_owner[t])
        have_model = not any(name == "compile the model" for _, name, _, _ in report.rows)
    if have_model:
        print("==> unit tests", flush=True)
        for name in tests:
            if name in built:
                unit_test(args.build_dir, name, report)
        print("==> example runs and tools", flush=True)
        example_runs(args.build_dir, report)
        tool_tests(args.build_dir, built, report)
        if args.full:
            full_suite(args.build_dir, args, report)
        if args.mpi:
            mpi_checks(args, report)

    summary = report.text(header)
    (OUT / "summary.txt").write_text(summary, encoding="utf-8")
    print(f"\n{'=' * 78}\n{summary}\nLogs and this summary: {OUT.relative_to(ROOT)}/")
    if any(row[0] == SHARED and row[2] is False for row in report.rows):
        print("A `shared` failure can also come from beta: build origin/beta and run the same test.")
    if any(row[2] is False for row in report.rows) or not have_model:
        return 1
    return 0 if report.rows else 2


if __name__ == "__main__":
    sys.exit(main())
