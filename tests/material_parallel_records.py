"""Recompute the evidence and confirm a bad heat budget or timing cannot pass."""
import csv
from pathlib import Path
from shutil import copyfile
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"scripts"))
from material_parallel_report import read, summarize


def test(data):
    expected = (data/"summary.csv").read_bytes()
    assert summarize(data).encode() == expected
    with TemporaryDirectory() as tmp:
        dest = Path(tmp)
        for file in ("interface", "balance", "scale", "load", "samples"):
            copyfile(data/(file+".csv"), dest/(file+".csv"))
        for name, index, field, value in (
                ("samples", 0, "dt", "1"), ("samples", 0, "max_previous", "nan"),
                ("samples", 0, "halo", "0.001"), ("samples", 1, "compute", "0"),
                ("samples", -1, "slot", "0"), ("load", 0, "mean_busy", "0.5"),
                ("scale", 0, "max_slab", "1"), ("scale", 4, "dt", "0"),
                ("balance", 0, "max_node", "1"), ("balance", -1, "abs_overlap", "0"),
                ("interface", -1, "order_flux", "2.3"), ("interface", 0, "csv_identical", "0"),
                ("interface", 1, "relative_cut_flux_error", "0.1")):
            source = data/(name+".csv")
            target = dest/source.name
            rows = read(source)
            rows[index][field] = value
            with target.open("w", newline="") as f:
                out = csv.DictWriter(f, fieldnames=rows[0])
                out.writeheader()
                out.writerows(rows)
            try:
                summarize(dest)
            except ValueError:
                pass
            else:
                raise AssertionError(f"accepted corrupted {field}")
            copyfile(source, target)


if __name__ == "__main__":
    test(ROOT/"evidence/material-parallel")
