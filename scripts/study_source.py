"""Package a small, auditable subset of the committed Heat2D sources for Pages."""
import gzip
import io
from pathlib import Path
import re
import subprocess
import tarfile

ROOT = Path(__file__).resolve().parents[1]
NAME = "heat2d-study"
MEMBERS = (
    "LICENSE", "CITATION.cff", "CMakeLists.txt", "cmake/*.cmake",
    "src/*.cpp", "src/*.hpp", "include/heat2d/*.hpp",
    "tools/*.cpp", "tools/*.hpp", "examples/two_layer.csv",
    "scripts/cooling_plate.py", "scripts/research_case.py", "scripts/reproduce.py",
    "scripts/plate_series.py", "tests/cooling_plate.py", "tests/reproduce.py",
)
README = """# Heat2D serial plate studies

This source subset supports the two serial studies below. For CTest, optional
parallel builds, installation instructions and the full experiment archive,
use the [complete repository](https://github.com/101225-wyq/heat2d-hpc/tree/{sha}).
The C++ sources and CMake files are unchanged. Keep BUILD_TESTING off in this subset.

On Ubuntu 24.04 install g++, cmake, ninja-build and python3. Run from this directory
as a regular user. Choose a fresh check directory for each run.

```bash
cmake -S . -B build-study -G Ninja -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=OFF
cmake --build build-study --target heat2d_material -j 2
python3 -B scripts/reproduce.py --build build-study --output build-study/check-01
cat build-study/check-01/report.md
```

Look for PASS for both serial cases. For additional checks run
`python3 -B tests/cooling_plate.py --build build-study` and
`python3 -B tests/reproduce.py --build build-study`.
With NumPy installed, run
`OPENBLAS_NUM_THREADS=1 python3 -B scripts/plate_series.py --case build-study/check-01/cooling`.

The report is local. Review it before sharing. See the
[reporting guide](https://github.com/101225-wyq/heat2d-hpc/blob/{sha}/docs/reproduction.md)
for the expected results and troubleshooting. Source revision is recorded in STUDY_REVISION.
"""


def archive(revision):
    if not re.fullmatch("[0-9a-f]{40}", revision):
        raise ValueError("expected a complete commit ID")
    # git archive ignores local changes, user inputs and untracked build products.
    source = subprocess.check_output(["git", "archive", "--format=tar", revision, "--", *MEMBERS],
                                     cwd=ROOT)
    buffer = io.BytesIO()
    with tarfile.open(fileobj=io.BytesIO(source), mode="r:") as original, \
            tarfile.open(fileobj=buffer, mode="w", format=tarfile.USTAR_FORMAT) as output:
        def add(name, content):
            entry = tarfile.TarInfo(NAME + "/" + name)
            entry.size = len(content)
            output.addfile(entry, io.BytesIO(content))

        add("README.md", README.format(sha=revision).encode())
        add("STUDY_REVISION", (revision + "\n").encode())
        for entry in original:
            if entry.isdir():
                continue
            if not entry.isfile() or entry.name.startswith("/") or ".." in entry.name.split("/"):
                raise ValueError(f"unexpected archive entry {entry.name}")
            add(entry.name, original.extractfile(entry).read())
    return gzip.compress(buffer.getvalue(), compresslevel=9, mtime=0)
