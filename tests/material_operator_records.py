"""Check the replay, including setup count and physical array comparisons."""
from material_wall_records import ROOT, test
from material_operator_report import summarize

if __name__ == "__main__":
    test(ROOT/"evidence/material-operator", summarize, (
        ("calls.csv.gz", "build", "0", {"probe": "1", "arm": "four-operator", "call": "1"}),
        ("calls.csv.gz", "compare", "0", {"probe": "1", "arm": "sixteen-reuse", "call": "2", "rank": "0"}),
        ("calls.csv.gz", "compare", "1e-8", {"probe": "1", "arm": "sixteen-operator"}),
        ("calls.csv.gz", "build", "1e-6", {"probe": "0"}),
    ))
