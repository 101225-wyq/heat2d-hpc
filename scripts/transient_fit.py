"""Freeze and independently replay the local PCG transient model (standard library)."""
import argparse
from functools import lru_cache
from itertools import accumulate
from math import cos, exp, isclose, log, pi
from pathlib import Path
from statistics import quantiles

from direction_report import read
from geometry_report import predict as geometry
from selector_report import gaps
from transient_run import CONTROLS, GRIDS, KNOTS, METHODS, MODES, UNSEEN

ROOT = Path(__file__).resolve().parents[1]/"evidence"
X, Y, OLD, NEW = METHODS


def split(s, m):
    if s in UNSEEN:
        return "interpolated"
    return "fit" if m in MODES[:3] else "new-mode"


def key(r):
    return int(r["n"]), int(r["steps"]), r["mode"]


def fit(rows):
    if [key(r) for r in rows] != list(CONTROLS):
        raise ValueError("incomplete or misordered controls")
    anchors = {}
    for r in rows:
        n, s, m = key(r)
        if split(s, m) == "fit":
            anchors[n, s, m] = round(log(int(r["iy"])/int(r["ix"])), 5)
    # Archived per-case advance time per iteration. Exclude automatic timings.
    prev = read(ROOT/"geometry"/"summary.csv")
    t = [[float(r["advance_us_per_iter"]) for r in prev if r["method"] == method]
         for method in (X, Y)]
    if not len(t[0]) == len(t[1]) == 16:
        raise ValueError("expected 16 prior fixed pairs")
    unit = round(quantiles([x/y for x, y in zip(*t)], method="inclusive")[2], 5)
    return anchors, unit


@lru_cache(maxsize=None)
def energy(n, m):
    # Rebuild physical face weights directly, independent of the C++ CSR.
    name, rx, ry = GRIDS[n]
    dx, dy = [gaps(n, name, r, a) for r, a in ((rx, "x"), (ry, "y"))]
    def axis(h):
        return [pi*x for x in accumulate(h, initial=0.)], [(l+r)/2 for l, r in zip([0.]+h, h+[0.])]
    x, wx = axis(dx)
    y, wy = axis(dy)
    def value(u, v):
        if m in ("x", "y"):
            return .25*cos(2*(u if m == "x" else v))
        base = cos(u)*cos(v)
        if m == "mix":
            return base+.10*cos(3*u)*cos(2*v)+.05*cos(2*u)
        if m == "smooth":
            return base
        return base+.05*cos(2*(u if m == "tilt-x" else v))
    u = [[value(a, b) for a in x] for b in y]
    ex = sum(wy[j]*(row[i+1]-row[i])**2/h for j, row in enumerate(u) for i, h in enumerate(dx))
    ey = sum(wx[i]*(u[j+1][i]-u[j][i])**2/h for j, h in enumerate(dy) for i in range(n+1))
    return ex/(ex+ey)


def reconstruct(rows):
    gains, price = fit(rows)
    for r in rows:
        n, s, m = key(r)
        lo = min(60, 4*(s//4))
        def interpolate(mode):
            return ((lo+4-s)*gains[n, lo, mode]+(s-lo)*gains[n, lo+4, mode])/4
        ex = energy(n, m)
        weight = abs(2*ex-1)
        g = (1-weight)*interpolate("smooth")+weight*interpolate("x" if ex > .5 else "y")
        old, old_cost, used = geometry(n, *GRIDS[n], OLD)
        if not used or abs(old_cost-1) > .015:
            raise ValueError("outside near-tie domain")
        predicted = exp(-g)
        for k, v in (("share", ex), ("old_iter", old), ("old_cost", old_cost),
                     ("new_iter", predicted), ("new_cost", price*predicted)):
            if not isclose(float(r[k]), v, rel_tol=1e-11, abs_tol=1e-13):
                raise ValueError(f"invalid {k} for {key(r)}")
        if (r["old"], r["new"], r["split"]) != ("X" if old_cost < 1 else "Y",
                                                "X" if price*predicted < 1 else "Y", split(s, m)):
            raise ValueError("wrong choice or calibration split")
    return gains, price


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data", type=Path, default=ROOT/"transient")
    data = read(p.parse_args().data/"controls.csv")
    anchors, price = reconstruct(data)
    print(len(data), "controls,", len(anchors), "anchors, upper quartile", price)
    for n in GRIDS:
        for mode in MODES[:3]:
            print(n, mode, *[anchors[n, s, mode] for s in KNOTS])
    for group in ("fit", "new-mode", "interpolated"):
        sub = [r for r in data if r["split"] == group]
        def mae(k):
            return sum(abs(float(r[k])-int(r["ix"])/int(r["iy"])) for r in sub)/len(sub)
        print(group, len(sub), "iteration ratio MAE", mae("old_iter"), mae("new_iter"))
