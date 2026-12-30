"""Render a small GitHub Pages site from verified cooling plate results."""
import argparse
import csv
import hashlib
import math
import re
from html.parser import HTMLParser
from pathlib import Path
from string import Template
from urllib.parse import urlsplit

import study_source

ROOT = Path(__file__).resolve().parents[1]
WEB = ROOT / "web"
REPO = "https://github.com/101225-wyq/heat2d-hpc"
PAGES = ("index", "verification", "reproduce")
FILMS = (250, 2500)
COLUMNS = {
    "summary": "h_W_m2K,peak_C,mean_C,source_J,stored_J,loss_J,residual_J,max_error_K,grid_order,time_order",
    "history": "h_W_m2K,time_s,peak_C,mean_C",
    "field": "h_W_m2K,x_mm,y_mm,temperature_C",
}
# Shared linear temperature scale in degrees Celsius.
COLORS = ("#37458e", "#167f9a", "#57c1b6", "#ffe499", "#ff904e", "#db3926")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def load_table(folder, name):
    path = folder / (name + ".csv")
    require(not path.is_symlink() and path.stat().st_size < 200000, f"unexpected {path}")
    with path.open(encoding="utf-8", newline="") as file:
        reader = csv.reader(file)
        require(next(reader, []) == COLUMNS[name].split(","), f"{name} header")
        rows = []
        for line in reader:
            require(len(line) == len(COLUMNS[name].split(",")), f"{name} width")
            row = tuple(map(float, line))
            require(all(map(math.isfinite, row)), f"{name} nonfinite")
            rows.append(row)
    return rows


def validate(tables):
    """Reject stale or inconsistent reports, even when each CSV parses."""
    summary, history, field = (tables[key] for key in COLUMNS)
    require((len(summary), len(history), len(field)) == (2, 18, 1666), "row counts")
    for n, film in enumerate(FILMS):
        h, peak, mean, source, stored, loss, residual, err, grid, time = summary[n]
        require(h == film and 25 < mean < peak < 50, "temperature range")
        require(abs(source - 160) < 1e-9 and min(stored, loss) > 0 and
                math.fsum([stored, loss, -source]) == residual and abs(residual) <= 1e-8, "heat balance")
        require(0 <= err <= 1e-9 and 1.9 <= grid <= 2.1 and .95 <= time <= 1.05, "verification")
        points = field[833*n:833*(n+1)]
        total = 0.
        for k, (hh, x, y, temp) in enumerate(points):
            j, i = divmod(k, 49)
            require(hh == h and abs(x-i*1.25) < 1e-10 and abs(y-j*1.25) < 1e-10 and
                    25 <= temp <= peak + 1e-9,
                    "node coordinates or temperature")
            total += temp * (.5 if i in (0, 48) else 1) * (.5 if j in (0, 16) else 1)
        require(abs(points[416][3] - peak) < 1e-9 and abs(total/768 - mean) < 1e-9 and
                abs((mean - 25) * 8.64 - stored) <= 1e-8, "inconsistent field")
        trace = history[n*9:(n+1)*9]
        for second, (hh, t, hot, avg) in enumerate(trace):
            require(hh == h and t == second and 25 <= avg <= hot <= peak + 1e-9, "time series")
            if second:
                require(hot > trace[second-1][2] and avg > trace[second-1][3], "warming")
            else:
                require(avg == hot == 25, "initial condition")
        require(abs(trace[-1][2]-peak) < 1e-9 and abs(trace[-1][3]-mean) < 1e-9, "final sample")
    require(summary[0][1] > 45 > summary[1][1] and summary[0][2] < 45 and summary[0][5] < summary[1][5], "cooling response")


def color(temp):
    scaled = (temp-25)/5
    index = min(4, int(scaled))
    a, b = COLORS[index:index+2]
    frac = scaled - index
    return "#" + "".join(f"{round(int(a[k:k+2],16)*(1-frac)+int(b[k:k+2],16)*frac):02x}"
                         for k in (1, 3, 5))


def plate(points):
    # The display covers the nodal control volumes. Edge nodes get half widths.
    bars = ['<svg viewBox="0 0 576 192" shape-rendering="crispEdges" aria-hidden="true">']
    for _, x, y, temp in points:
        i, j = round(x/1.25), round(y/1.25)
        w = 6 if i in (0, 48) else 12
        h = 6 if j in (0, 16) else 12
        bars.append(f'<rect x="{max(0,i*12-6)}" y="{max(0,(16-j)*12-6)}" '
                    f'width="{w}" height="{h}" fill="{color(temp)}"/>')
    return "".join(bars) + "</svg>"


def graph(history):
    parts = ['<svg viewBox="0 0 500 236" role="img" aria-label="Peak temperature in degrees '
             'Celsius over eight seconds for the two cooling coefficients">']
    for t in range(25, 51, 5):
        y = 194 - (t-25)*7
        parts.append(f'<path d="M40 {y}h426" stroke="#d3dedf"/><text x="10" y="{y+5}">{t}</text>')
    for t in range(0, 9, 2):
        parts.append(f'<text x="{40+53*t}" y="220" text-anchor="middle">{t} s</text>')
    for h, ink in zip(FILMS, ("#c24716", "#006f76")):
        xy = [(40+53*t, 194-(temp-25)*7) for film, t, temp, _ in history if film == h]
        coords = " ".join(f"{x:g},{y:.2f}" for x, y in xy)
        dash = 'stroke-dasharray="7 4"' if h == 2500 else ""
        parts.append(f'<polyline points="{coords}" stroke="{ink}" stroke-width="3" {dash} fill="none"/>')
        for x, y in xy:
            parts.append(f'<circle cx="{x:g}" cy="{y:.2f}" r="4" fill="{ink}"/>')
    return "".join(parts) + "</svg>"


def values(tables, rev):
    data = dict(repo=REPO, blob=f"{REPO}/blob/{rev}", rev=rev, short=rev[:9],
                graph=graph(tables["history"]), scale=", ".join(COLORS))
    for idx, row in enumerate(tables["summary"]):
        h, peak, mean, _, stored, loss, residual, error, grid, time = row
        data.update({f"plate{idx}": plate(tables["field"][idx*833:(idx+1)*833]),
                     f"peak{idx}": f"{peak:.2f}", f"mean{idx}": f"{mean:.2f}",
                     f"stored{idx}": f"{stored:.2f}", f"loss{idx}": f"{loss:.2f}",
                     f"share{idx}": f"{100*stored/160:.4f}%", f"res{idx}": f"{abs(residual):.2e}",
                     f"error{idx}": f"{error:.2e}", f"grid{idx}": f"{grid:.4f}",
                     f"time{idx}": f"{time:.4f}"})
    data["drop"] = f'{tables["summary"][0][1]-tables["summary"][1][1]:.2f}'
    return data


class Links(HTMLParser):
    def __init__(self):
        super().__init__()
        self.ids = set()
        self.urls = []

    def handle_starttag(self, tag, attrs):
        attrs = dict(attrs)
        if "id" in attrs:
            require(attrs["id"] not in self.ids, "duplicate id")
            self.ids.add(attrs["id"])
        self.urls.extend(attrs[k] for k in ("href", "src") if k in attrs)


def check_links(files, rev):
    seen = {}
    for page in PAGES:
        parser = Links()
        parser.feed(files[page+".html"])
        parser.close()
        seen[page+".html"] = parser
    for source, parser in seen.items():
        for url in parser.urls:
            if url == REPO or url.startswith(REPO+"/"):
                for key in ("blob", "tree"):
                    if url.startswith(f"{REPO}/{key}/"):
                        prefix = f"{REPO}/{key}/{rev}/"
                        require(url.startswith(prefix) and (ROOT/urlsplit(url[len(prefix):]).path).exists(), url)
                continue
            ref = urlsplit(url)
            page = ref.path or source
            require(not ref.netloc and not ref.scheme and page in files, f"{source} -> {url}")
            require(not ref.fragment or ref.fragment in seen[page].ids, f"missing anchor {url}")


def build(folder, output, revision):
    require(re.fullmatch("[0-9a-f]{40}", revision), "provide a full Git commit ID")
    require(not output.is_symlink() and (not output.exists() or not any(output.iterdir())),
            "use a new or empty site directory")
    tables = {name: load_table(folder, name) for name in COLUMNS}
    validate(tables)
    args = values(tables, revision)
    bundle = study_source.archive(revision)
    name = f"heat2d-study-{revision[:9]}.tar.gz"
    args.update(archive=name, digest=hashlib.sha256(bundle).hexdigest(), kib=round(len(bundle)/1024))
    files = {"style.css": (WEB/"style.css").read_text(encoding="utf-8"), name: bundle}
    # Re-serialize only finite, schema-checked numbers. Never copy the report directory.
    for name, rows in tables.items():
        lines = [COLUMNS[name]] + [",".join(map(str, row)) for row in rows]
        files[name+".csv"] = "\n".join(lines) + "\n"
    layout = Template((WEB/"layout.html").read_text(encoding="utf-8"))
    for slug, title in zip(PAGES, ("Cooling plate", "Verification", "Reproduce")):
        page = Template((WEB/(slug+".html")).read_text(encoding="utf-8")).substitute(args)
        nav = []
        for route, label in zip(PAGES, ("Cooling plate", "Verification", "Reproduce")):
            active = ' aria-current="page"' if slug == route else ""
            nav.append(f'<a href="{route}.html"{active}>{label}</a>')
        files[slug+".html"] = layout.substitute(args, title=title, content=page, nav="".join(nav))
    check_links(files, revision)
    output.mkdir(parents=True, exist_ok=True)
    for name, text in files.items():
        with (output/name).open("xb") as f:
            f.write(text if isinstance(text, bytes) else text.encode("utf-8"))
    print(f"Pages {revision} | {len(files)} files | {sum(p.stat().st_size for p in output.iterdir())} bytes")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--revision", required=True)
    options = parser.parse_args()
    build(options.case, options.output, options.revision)
