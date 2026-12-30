"""Offline checks for repository links, quick-start examples and recorded data."""
import argparse
import csv
from functools import lru_cache
import io
from pathlib import Path
import re
import subprocess
from urllib.parse import unquote, urlsplit

ROOT = Path(__file__).resolve().parents[1]


def require(condition, message):
    if not condition:
        raise ValueError(message)


def prose(text):
    return re.sub(r"^```.*?^```[ \t]*$", "", text, flags=re.M | re.S)


@lru_cache(maxsize=None)
def anchors(path):
    result = set()
    for line in prose(path.read_text(encoding="utf-8")).splitlines():
        if re.match(r"^#{1,6} ", line):
            title = line.lstrip("# ").strip().lower()
            base = re.sub(r"[^\w -]", "", title).replace(" ", "-")
            slug = base
            i = 1
            while slug in result:
                slug = f"{base}-{i}"
                i += 1
            result.add(slug)
    return result


def links():
    files = sorted(ROOT.glob("*.md"))
    for folder in ("docs", ".github", "examples"):
        files.extend(sorted((ROOT/folder).rglob("*.md")))
    count = 0
    problems = []
    for path in files:
        source = path.read_text(encoding="utf-8")
        for ref in re.findall(r"\]\(([^()\n]+)\)", prose(source)):
            url = urlsplit(ref)
            if url.scheme in {"https", "http", "mailto"}:
                continue
            target = (path.parent/unquote(url.path)).resolve() if url.path else path
            if url.scheme or url.netloc or not target.is_relative_to(ROOT) or not target.exists():
                problems.append(f"{path.relative_to(ROOT)} -> {ref}")
            elif url.fragment and target.suffix == ".md" and unquote(url.fragment) not in anchors(target):
                problems.append(f"{path.relative_to(ROOT)} -> {ref} (heading)")
            count += 1
    require(not problems, "\n".join(problems))
    books = [(ROOT/n).read_text(encoding="utf-8") for n in ("README.md", "README.zh-CN.md")]
    blocks = [re.findall(r"```bash\n(.*?)\n```", book, re.S) for book in books]
    require(len(blocks[0]) == 2 and blocks[0] == blocks[1], "README command blocks differ")
    for block in blocks[0]:
        subprocess.run(["bash", "-n"], input=block, text=True, check=True)
    # Check every timed row quoted in the landing pages against the archive.
    samples = {}
    with (ROOT/"evidence/hybrid/summary.csv").open() as source:
        for r in csv.DictReader(source):
            if r["n"] == "1024" and r["steps"] == "192":
                key = (r["backend"], r["ranks"], r["threads"], r["batch"])
                samples[key] = float(r["median_ms"])
    for backend, ranks, threads in (("serial", "1", "1"), ("omp", "1", "8"), ("mpi", "8", "1"),
                                    ("hybrid", "2", "4"), ("hybrid", "4", "2")):
        values = [samples[backend, ranks, threads, order] for order in ("forward", "reverse")]
        row = f"| {ranks} × {threads} | {values[0]:.2f} | {values[1]:.2f} |"
        require(all(row in text for text in books), f"stale timing row {row}")
    print(f"{len(files)} Markdown files, {count} local links, matching commands and benchmark rows")


def numerical(build):
    def solve(*args):
        got = subprocess.check_output([build/"heat2d_solve", *args], text=True)
        return list(csv.DictReader(io.StringIO(got)))
    pulse = solve("pulse", "4", "1", "0.0078125")
    with (ROOT/"evidence/pulse.csv").open() as f:
        require(pulse == list(csv.DictReader(f)) and len(pulse) == 25, "pulse field")
    rows = solve("verify")
    require([int(r["N"]) for r in rows] == [16, 32, 64, 128], "refinement levels")
    require(f'{float(rows[-1]["max_error"]):.5e}' == "5.68705e-06" and
            f'{float(rows[-1]["order"]):.5f}' == "2.00016", "documented sine verification")
    print("25 pulse values and four sine refinements match the landing pages")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build", type=Path, help="also run the documented serial checks")
    args = parser.parse_args()
    links()
    if args.build:
        numerical(args.build.resolve())
