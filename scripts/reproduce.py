"""Run two serial verification cases and prepare a local, reviewable report."""
import argparse
import csv
import math
import os
from pathlib import Path
import re
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]


def revision():
    # Archives can be extracted inside another Git repository.
    if (ROOT / ".git").exists():
        try:
            sha = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT,
                                          stderr=subprocess.DEVNULL, timeout=5).strip()
            if re.fullmatch(rb"[0-9a-f]{40}", sha):
                return sha.decode("ascii")
        except (OSError, subprocess.SubprocessError):
            pass
    else:
        try:
            raw = (ROOT / "STUDY_REVISION").read_bytes()
            if re.fullmatch(rb"[0-9a-f]{40}\n", raw):
                return raw.strip().decode("ascii")
        except OSError:
            pass
    return "unknown"


def toolchain(build):
    """Read only known fields. Never execute CMake files or report raw cache entries."""
    def read(path):
        try:
            return path.read_text(encoding="utf-8", errors="replace")
        except OSError:
            return ""

    def extract(pattern, text):
        match = re.search(pattern, text, re.M)
        return match.group(1) if match else "unknown"

    cache = read(build / "CMakeCache.txt")
    mode = extract(r"^CMAKE_BUILD_TYPE:STRING=(Debug|Release|RelWithDebInfo|MinSizeRel)$", cache)
    parts = [extract(rf"^CMAKE_CACHE_{key}_VERSION:INTERNAL=([0-9]{{1,4}})$", cache)
             for key in ("MAJOR", "MINOR", "PATCH")]
    if "unknown" in parts:
        return f"CMake unknown, C++ unknown, build type {mode}"
    version = ".".join(parts)
    spec = read(build / "CMakeFiles" / version / "CMakeCXXCompiler.cmake")
    compiler = extract(r'^set\(CMAKE_CXX_COMPILER_ID "(GNU|Clang|AppleClang|IntelLLVM)"\)$', spec)
    number = extract(r'^set\(CMAKE_CXX_COMPILER_VERSION "([0-9]{1,4}(?:\.[0-9]{1,4}){1,3})"\)$', spec)
    compiler = compiler if number == "unknown" else f"{compiler} {number}"
    return f"CMake {version}, C++ {compiler}, build type {mode}"


def check(ok):
    if not ok:
        raise ValueError("unexpected case output")


def numbers(path, header, count):
    with path.open(encoding="utf-8", newline="") as f:
        reader = csv.reader(f, strict=True)
        columns = header.split()
        check(next(reader, None) == columns)
        rows = list(reader)
    check(len(rows) == count)
    result = []
    for i, values in enumerate(rows):
        check(len(values) == len(columns))
        if columns[-1] == "order" and i < 2:
            check(values.pop() == "")  # First two refinement levels have no order.
        row = dict(zip(columns, map(float, values)))
        check(all(map(math.isfinite, row.values())))
        result.append(row)
    return result


def composite(output):
    rows = numbers(output / "composite.csv",
                   "hot_C steps dt_s max_error_K stored_J source_J left_J right_J residual_J order", 4)
    for steps, r in zip((100, 200, 400, 800), rows):
        check(r["hot_C"] == 100 and r["steps"] == steps and r["dt_s"] == 0.2 / steps)
        check(0 <= r["max_error_K"] <= 1e-12 and abs(r["residual_J"]) <= 1e-12)
        balance = math.fsum([r["stored_J"], -4, -r["left_J"], -r["right_J"]])
        check(r["source_J"] == 4 and abs(balance) <= 1e-12 and balance == r["residual_J"])
        if steps >= 400:
            check(0.95 <= r["order"] <= 1.05)
    return [f"- Composite, 100 °C wall, 100–800 steps. Max discrete error "
            f"{max(r['max_error_K'] for r in rows):.6g} K, max |balance| "
            f"{max(abs(r['residual_J']) for r in rows):.6g} J, "
            f"final time order {rows[-1]['order']:.6f}."]


def cooling(output):
    rows = numbers(output / "cooling" / "summary.csv",
                   "h_W_m2K peak_C mean_C source_J stored_J loss_J residual_J max_error_K "
                   "grid_order time_order", 2)
    check(rows[0]["peak_C"] > rows[1]["peak_C"] and rows[0]["mean_C"] > rows[1]["mean_C"])
    lines = []
    for h, r in zip((250, 2500), rows):
        check(r["h_W_m2K"] == h and 25 < r["mean_C"] < r["peak_C"])
        check(1.9 <= r["grid_order"] <= 2.1 and 0.95 <= r["time_order"] <= 1.05)
        check(0 <= r["max_error_K"] <= 1e-9 and abs(r["residual_J"]) <= 1e-8)
        check(abs(r["source_J"] - 160) <= 1e-8 and r["stored_J"] > 0 and r["loss_J"] > 0)
        balance = math.fsum([r["stored_J"], r["loss_J"], -r["source_J"]])
        check(abs(balance) <= 1e-8 and balance == r["residual_J"])
        lines.append(f"- Plate, h = {h} W/(m² K). Peak {r['peak_C']:.6f} °C, "
                     f"max discrete error {r['max_error_K']:.6g} K, balance {r['residual_J']:.6g} J, "
                     f"grid/time orders {r['grid_order']:.4f}/{r['time_order']:.4f}.")
    return lines


def report(build, output):
    os_name = {"linux": "Linux", "darwin": "macOS"}.get(sys.platform, "unknown")
    arch = os.uname().machine
    if arch not in ("x86_64", "aarch64", "arm64", "riscv64", "ppc64le"):
        arch = "unknown"
    python = ".".join(map(str, sys.version_info[:3]))
    lines = ["### Heat2D serial checks", "", f"- Source revision `{revision()}`",
             f"- {os_name} {arch}, Python {python}, {toolchain(build)}"]
    # The case drivers validate full fields and energy budgets before exporting.
    # Recheck the compact summaries and format only numbers for the public report.
    stage = "locating heat2d_material"
    try:
        check((build / "heat2d_material").is_file())
        for name, driver, args, summarize in (
            ("composite", "research_case.py", ["--csv", output / "composite.csv"], composite),
            ("cooling", "cooling_plate.py", ["--output", output / "cooling"], cooling),
        ):
            stage = f"running {name}"
            subprocess.run([sys.executable, "-B", ROOT / "scripts" / driver, "--build", build, *args],
                           stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
                           check=True, timeout=300)
            stage = f"checking {name} summary"
            lines.extend(summarize(output))
    except (OSError, ValueError, csv.Error, OverflowError, subprocess.SubprocessError):
        return lines + [f"- FAIL while {stage}. Checks stopped."], 1
    return lines + ["- PASS for both serial cases."], 0


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build", type=Path, required=True, help="CMake binary directory")
    parser.add_argument("--output", type=Path, required=True, help="new or empty directory")
    args = parser.parse_args()
    try:
        args.output.mkdir(parents=True, exist_ok=True)
        if any(args.output.iterdir()):
            parser.error("--output must be new or empty")
        lines, status = report(args.build.resolve(), args.output.resolve())
        with (args.output / "report.md").open("x", encoding="utf-8") as f:
            f.write("\n".join(lines) + "\n")
    except OSError:
        parser.exit(1, "Could not prepare the local report. Check paths and permissions.\n")
    print(lines[-1])
    print("Review report.md locally. Nothing was uploaded.")
    if status:
        print("For diagnostics rerun the failing case following docs/reproduction.md.")
    return status


if __name__ == "__main__":
    sys.exit(main())
