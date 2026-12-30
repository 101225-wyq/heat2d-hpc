"""Exercise the actual Pages generator with a fresh cooling_plate.py result."""
import argparse
import csv
import hashlib
import subprocess
import tarfile
from pathlib import Path
import shutil
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import build_site as site  # noqa: E402


class SiteTests(unittest.TestCase):
    def setUp(self):
        work = tempfile.TemporaryDirectory()
        self.addCleanup(work.cleanup)
        root = Path(work.name)
        self.case = root / "case"
        self.case.mkdir()
        for name in site.COLUMNS:
            shutil.copyfile(self.results / (name+".csv"), self.case / (name+".csv"))
        self.out = root / "output"
        self.commit = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=site.ROOT, text=True).strip()

    def render(self):
        site.build(self.case, self.out, self.commit)

    def test_only_public_files_and_pinned_links(self):
        (self.case / "report.md").write_text("not for publication")
        self.render()
        bundle = self.out / f"heat2d-study-{self.commit[:9]}.tar.gz"
        digest = hashlib.sha256(bundle.read_bytes()).hexdigest()
        self.assertIn(digest, (self.out / "reproduce.html").read_text())
        with tarfile.open(bundle) as archive:
            self.assertTrue(all(m.isfile() and m.name.startswith("heat2d-study/") and
                                ".." not in Path(m.name).parts for m in archive))
            self.assertIn("heat2d-study/LICENSE", archive.getnames())
            self.assertEqual(archive.extractfile("heat2d-study/STUDY_REVISION").read(),
                             (self.commit+"\n").encode())
        self.assertEqual({p.name for p in self.out.iterdir()},
                         {"index.html", "verification.html", "reproduce.html", "style.css",
                          "summary.csv", "field.csv", "history.csv", bundle.name})
        home = (self.out / "index.html").read_text()
        self.assertEqual(home.count("<rect "), 1666)
        for page in self.out.glob("*.html"):
            text = page.read_text()
            self.assertIn("/blob/"+self.commit+"/", text)
            self.assertNotIn("not for publication", text)
            self.assertNotIn("/main/", text)
            self.assertEqual(text.count('aria-current="page"'), 1)
        for name in site.COLUMNS:
            self.assertEqual(site.load_table(self.case, name), site.load_table(self.out, name))
        with self.assertRaises(ValueError):
            self.render()

    def test_damaged_results_do_not_publish(self):
        for name, row, col, value in (("field", 1, 3, "nan"), ("field", 46, 2, "1.0"),
                                      ("field", 10, 3, "33"), ("summary", 1, 5, "0"),
                                      ("summary", 2, 7, "2e-9"), ("history", 18, 2, "42"),
                                      ("history", 3, 2, "=1+2")):
            with self.subTest(name=name, row=row, column=col):
                path = self.case / (name+".csv")
                original = path.read_bytes()
                with path.open(newline="") as file:
                    rows = list(csv.reader(file))
                rows[row][col] = value
                with path.open("w", newline="") as file:
                    csv.writer(file).writerows(rows)
                with self.assertRaises(ValueError):
                    self.render()
                self.assertFalse(self.out.exists())
                path.write_bytes(original)

    def test_bad_revision(self):
        self.commit = "main"
        with self.assertRaises(ValueError):
            self.render()

    def test_broken_links(self):
        for target in ("missing.html", "index.html#none", "/style.css", "../report.md",
                       site.REPO+"/blob/main/README.md"):
            with self.subTest(target=target), self.assertRaises(ValueError):
                site.check_links({name+".html": f'<a href="{target}">Link</a>'
                                  for name in site.PAGES}, self.commit)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", required=True, type=Path)
    SiteTests.results = parser.parse_args().case
    unittest.main(argv=[sys.argv[0]])
