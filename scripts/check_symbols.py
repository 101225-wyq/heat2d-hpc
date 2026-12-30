"""Reproduce the GCC cold-branch parsing issue on a Release SIMD build."""
import argparse
import hashlib
from pathlib import Path

from overlap_run import PROGRAM, assembly, kernel_body, output


def check(build):
    exe = build / PROGRAM
    print(f"{PROGRAM} sha256={hashlib.sha256(exe.read_bytes()).hexdigest()}")
    sections = output("objdump", "-dC", exe).split("\n\n")
    assembly(build)  # Also check ISA width, FMA policy and scalar control.
    for name in ("auto256", "auto256_rows"):
        header = f"<heat2d::detail::{name}("
        old = [s for s in sections if header in s.splitlines()[0] and "[clone" not in s]
        body = kernel_body(sections, name)
        lines = body.splitlines()
        mul = [s.strip() for s in lines if "vmulpd" in s and "ymm" in s]
        print(f"{name} whole_section={len(old)} header_only=1 ymm_vmulpd={len(mul)}")
        print(lines[0])
        print(*[s.strip() for s in lines[1:] if "[clone" in s][:1], *mul, sep="\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build", type=Path)
    check(parser.parse_args().build)
