"""Inventory local Heat2D evidence. Archiving requires an explicit output name."""
import argparse
from collections import defaultdict
import csv
from hashlib import sha256
from pathlib import Path
import re
from zipfile import ZIP_DEFLATED, ZipFile

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT/"evidence"
CATEGORIES = ("verification", "performance", "records", "derived", "review")
COLUMNS = ("path", "bytes", "sha256", "category", "duplicate_of", "group_test_refs")


def test_references():
    # Conservative directory-level hints. Detect both "evidence/set" and
    # "evidence" / "set". Dynamic paths and dependencies via imports need review.
    pattern = re.compile(r"""["']evidence(?:/|["']\s*/\s*["'])([\w.-]+)""")
    refs = defaultdict(set)
    for path in (ROOT/"tests").rglob("*.py"):
        for group in pattern.findall(path.read_text(encoding="utf-8")):
            refs[group].add(path.relative_to(ROOT).as_posix())
    return refs


def classify(path, duplicate):
    name = path.name
    if path.suffix in {".png", ".svg"}:
        return "derived"
    numerical = {"implicit", "material", "mixed", "nonuniform", "neumann", "robin"}
    if path.parts[1] in numerical and path.suffix == ".csv":
        return "verification"
    if (name.startswith(("balance", "convergence")) or name in {
            "consistency.csv", "pulse.csv", "heat.csv", "independent.csv", "interface.csv",
            "contact.csv", "validation.log", "fields.log", "numeric.log", "scale.csv"}):
        return "verification"
    if duplicate or name.startswith(("ctest-", "build-")) or name in {
            "grid.log", "serial.log", "release.log", "openmp.log", "strict.log", "affinity.log"}:
        return "review"
    if name.endswith(("summary.csv", "effects.csv")) or name in {
            "comparison.csv", "overhead.csv", "phases.csv", "performance.csv", "savings.csv"}:
        return "performance"
    # Unrecognized files are retained as source records until manually reviewed.
    return "records"


def digest(stream):
    h = sha256()
    for block in iter(lambda: stream.read(1024*1024), b""):
        h.update(block)
    return h.hexdigest()


def inventory():
    if not DATA.is_dir() or DATA.is_symlink():
        raise ValueError("expected a local evidence directory")
    groups, seen = test_references(), {}
    for path in sorted(DATA.rglob("*")):
        if path.is_symlink():
            raise ValueError(f"symlink in evidence tree: {path.name}")
        if path.is_dir():
            continue
        rel = path.relative_to(ROOT)
        name = rel.as_posix()
        if not path.is_file() or any(c in name for c in "\r\n\\"):
            raise ValueError(f"unsupported evidence path: {name!r}")
        with path.open("rb") as f:
            checksum = digest(f)
        duplicate = seen.get(checksum, "")
        seen.setdefault(checksum, name)
        yield dict(path=name, bytes=path.stat().st_size, sha256=checksum,
                   category=classify(rel, duplicate), duplicate_of=duplicate,
                   group_test_refs="|".join(sorted(groups[rel.parts[1]])))


def checksums(rows):
    return "".join(f"{r['sha256']}  {r['path']}\n" for r in rows).encode("utf-8")


def verify(archive, rows):
    # Check against the source snapshot, never trust paths in an archive.
    # Verification streams directly from the ZIP. Nothing is extracted.
    with ZipFile(archive) as z:
        names = ["SHA256SUMS"] + [r["path"] for r in rows]
        if z.namelist() != names:
            raise ValueError("archive membership or order differs from the selected source files")
        expected = checksums(rows)
        if z.getinfo("SHA256SUMS").file_size != len(expected) or z.read("SHA256SUMS") != expected:
            raise ValueError("archive manifest differs from the source inventory")
        for r in rows:
            name = r["path"]
            if z.getinfo(name).file_size != r["bytes"]:
                raise ValueError(f"length mismatch for {name}")
            with z.open(name) as f:
                if digest(f) != r["sha256"]:
                    raise ValueError(f"checksum mismatch for {name}")
    print(f"Verified {len(rows)} file sizes and SHA-256 digests | {archive}")


def ensure_output(path):
    if path.resolve().is_relative_to(DATA.resolve()):
        raise ValueError("outputs must be outside evidence/")
    if path.exists() or path.is_symlink():
        raise FileExistsError(f"use a new output path: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--csv", type=Path, help="new inventory file, outside evidence/")
    parser.add_argument("--category", choices=CATEGORIES, action="append",
                        help="include this category, repeatable (default: all)")
    parser.add_argument("--group", action="append", help="top-level name under evidence/, repeatable")
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--archive", type=Path, help="create a new ZIP and verify it")
    group.add_argument("--verify", type=Path, help="check this ZIP against the current source tree")
    args = parser.parse_args()

    rows = list(inventory())
    if args.group:
        unknown = set(args.group) - {Path(r["path"]).parts[1] for r in rows}
        if unknown:
            parser.error(f"unknown evidence groups: {sorted(unknown)}")
        rows = [r for r in rows if Path(r["path"]).parts[1] in args.group]
    if args.category:
        rows = [r for r in rows if r["category"] in args.category]
    if not rows:
        raise ValueError("no evidence files selected")
    for category in CATEGORIES + ("all",):
        subset = [r for r in rows if category == "all" or r["category"] == category]
        print(f"{category:14s} {len(subset):5d} paths {sum(r['bytes'] for r in subset):12d} bytes")
    copies = [r for r in rows if r["duplicate_of"]]
    print(f"{len(copies)} paths duplicate an earlier path in the full inventory "
          f"({sum(r['bytes'] for r in copies)} bytes)")

    if args.csv:
        ensure_output(args.csv)
        with args.csv.open("x", encoding="utf-8", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=COLUMNS, lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
    if args.archive:
        ensure_output(args.archive)
        with ZipFile(args.archive, "x", compression=ZIP_DEFLATED) as z:
            z.writestr("SHA256SUMS", checksums(rows))
            for row in rows:
                z.write(ROOT/row["path"], row["path"])
    if args.archive or args.verify:
        verify(args.archive or args.verify, rows)


if __name__ == "__main__":
    main()
