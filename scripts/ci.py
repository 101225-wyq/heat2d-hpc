"""Exercise a CI profile and reject disabled, missing, skipped or duplicate tests."""
import argparse
from collections import Counter
import json
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import sys
import xml.etree.ElementTree as ET

# Linux with default optional kernels (SIMD and counters OFF).
EXPECTED = {"serial": 85, "sanitize": 85, "parallel": 359, "full": 359}
SMOKE = (
    "serial_pulse_and_stability", "serial_convergence", "implicit_balance",
    "omp_2", "mixed_omp_verify", "nonuniform_omp_verify", "material_omp_2",
    "mpi_2", "mpi_overlap_verify", "mpi_reject_empty", "mixed_mpi_2",
    "nonuniform_mpi_3", "material_mpi_2", "material_mpi_wall-reuse_2",
    "material_mpi_operator_3", "material_operator_records",
    "hybrid_fields_2x1", "hybrid_convergence", "mixed_hybrid_verify",
    "nonuniform_hybrid_fields_2x2",
)


def run(*command, **kwargs):
    argv = [str(arg) for arg in command]
    print("+", shlex.join(argv), flush=True)
    return subprocess.run(argv, check=True, **kwargs)


def verify(build, profile, jobs):
    ctest = ["ctest", "--test-dir", build, "--no-tests=error"]
    inventory = run(*ctest, "--show-only=json-v1", stdout=subprocess.PIPE)
    tests = json.loads(inventory.stdout)["tests"]
    names = {case["name"] for case in tests}
    if len(tests) != EXPECTED[profile] or len(names) != len(tests):
        raise SystemExit(f"{profile}: expected {EXPECTED[profile]} distinct tests, "
                         f"found {len(names)} in {len(tests)} entries")
    for case in tests:
        props = {prop["name"]: prop["value"] for prop in case["properties"]}
        if props.get("DISABLED") or not case.get("command"):
            raise SystemExit(f"disabled or unbuilt test: {case['name']}")
    if profile in ("parallel", "full") and not set(SMOKE) <= names:
        raise SystemExit(f"missing parallel checks: {sorted(set(SMOKE) - names)}")
    if profile in ("parallel", "full"):
        registered = {case["name"]: case["command"] for case in tests}
        for team in ("1x8", "2x4", "3x2", "4x2", "4x1"):
            for group in range(4):
                name = f"mixed_hybrid_{team}_group{group}"
                if registered.get(name, [])[-2:] != ["--group", str(group)]:
                    raise SystemExit(f"missing or misconfigured exchange group: {name}")
    if profile == "parallel":
        names = set(SMOKE)
        ctest.extend(["-R", "^(" + "|".join(SMOKE) + ")$"])
    report = build / f"ctest-{profile}.xml"
    print(f"registered={len(tests)} selected={len(names)}", flush=True)
    run(*ctest, "--output-on-failure", "-j", jobs, "--output-junit", report)
    cases = ET.parse(report).findall(".//testcase")
    if Counter(case.attrib["name"] for case in cases) != Counter(names):
        raise SystemExit("executed tests do not match the requested set")
    for case in cases:
        if case.get("status") != "run" or any(case.find(tag) is not None
                                             for tag in ("failure", "skipped", "error")):
            raise SystemExit(f"test not passed: {case.get('name')}")
        # A WILL_FAIL test must not pass because of a sanitizer failure.
        output = case.findtext("system-out", "")
        if profile == "sanitize" and any(x in output for x in
                                         ("AddressSanitizer", "LeakSanitizer", "runtime error:")):
            raise SystemExit(f"sanitizer diagnostic: {case.get('name')}")
    print(f"registered={len(tests)} executed={len(cases)} passed={len(cases)}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("profile", choices=EXPECTED)
    parser.add_argument("--build", type=Path, required=True, help="use a fresh directory per toolchain")
    parser.add_argument("--jobs", type=int, default=2)
    parser.add_argument("--test-only", action="store_true", help="reuse an existing build")
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("jobs must be positive")
    build = args.build.resolve()
    parallel = args.profile in ("parallel", "full")
    if parallel:
        # Allow correctness tests above the number of slots on small CI runners.
        os.environ.update(OMP_DYNAMIC="false", OMP_WAIT_POLICY="PASSIVE",
                          OMPI_MCA_rmaps_base_oversubscribe="1",
                          OMPI_MCA_hwloc_base_binding_policy="none")
    sanitize = args.profile == "sanitize"
    if sanitize:
        os.environ.update(ASAN_OPTIONS="detect_leaks=1:abort_on_error=1",
                          UBSAN_OPTIONS="halt_on_error=1:abort_on_error=1:print_stacktrace=1")
    if not args.test_only:
        compiler = shutil.which(os.environ.get("CXX", "g++"))
        if not compiler:
            parser.error("C++ compiler not found, set CXX to the compiler executable")
        run(compiler, "--version")
        flags = "-Wall -Wextra -Wpedantic -Werror -ffp-contract=off"
        extra = []
        if sanitize:
            extra = ["-DCMAKE_CXX_FLAGS_DEBUG=-Og -g -fno-omit-frame-pointer "
                     "-fsanitize=address,undefined -fno-sanitize-recover=all -fno-pie",
                     "-DCMAKE_EXE_LINKER_FLAGS=-no-pie"]
        enabled = "ON" if parallel else "OFF"
        run("cmake", "-S", Path(__file__).resolve().parents[1], "-B", build, "-G", "Ninja",
            "-DCMAKE_BUILD_TYPE=" + ("Debug" if sanitize else "Release"),
            f"-DCMAKE_CXX_COMPILER={compiler}", f"-DCMAKE_CXX_FLAGS={flags}",
            f"-DPython3_EXECUTABLE={sys.executable}", "-DBUILD_TESTING=ON",
            "-DHEAT2D_REQUIRE_PYTHON_TESTS=ON", "-DHEAT2D_SIMD=OFF", "-DHEAT2D_COUNTERS=OFF",
            f"-DHEAT2D_OPENMP={enabled}", f"-DHEAT2D_MPI={enabled}", *extra)
        run("cmake", "--build", build, "-j", args.jobs)
    verify(build, args.profile, args.jobs)


if __name__ == "__main__":
    main()
