"""Rebuild temperatures and independent discrete references from raw geometry runs."""
import argparse
from pathlib import Path

from cost_verify import verify
from geometry_report import CASES, METHODS, expected, summarize, replay
from geometry_probe import design, folder
from selector_verify import check_fields


def interpolation_check():
    """Optional independent check of the Python reconstruction, including the hull."""
    import math
    import scipy
    from scipy.interpolate import LinearNDInterpolator
    from geometry_report import coefficients, interpolation
    from geometry_fit import KNOTS

    model = coefficients()
    errors = []
    outside = 0
    for k in (3, 4):
        triangles = {n: LinearNDInterpolator(list(KNOTS), [model[(k, n, *xy)] for xy in KNOTS])
                     for n in (28, 32, 36)}
        for n in range(28, 37):
            lo = 28 if n <= 32 else 32
            name = f"run-{n//4}-{n//4}-{k}"
            for x in range(15, 34):
                for y in range(7, min(18, x)):
                    gain = ((lo+4-n)*float(triangles[lo](x, y))+
                            (n-lo)*float(triangles[lo+4](x, y)))/4
                    value = interpolation(n, name, x, y)
                    if math.isnan(gain) != (value is None):
                        raise ValueError("different calibration domains")
                    if value is None:
                        outside += 1
                    else:
                        if not abs(gain-value) < 1e-12:
                            raise ValueError("different interpolation results")
                        errors.append(abs(gain-value))
    print("SciPy", scipy.__version__, "LinearNDInterpolator inside", len(errors),
          "outside", outside, "max delta", max(errors))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--raw", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--probe", type=Path)
    p.add_argument("--check-interpolation", action="store_true")
    args = p.parse_args()
    if args.check_interpolation:
        interpolation_check()
    verify(args.raw, args.out, CASES, METHODS, expected, summarize, replay)
    if args.probe:
        from cost_report import METHODS as original, expected as resolve
        errors = []
        for key in design():
            chosen = {m: resolve(*key, m)[0] for m in original[-2:]}
            exact, diffs = check_fields(args.probe/folder(key), *key, original, chosen)
            if not 0 < exact <= .003:
                raise ValueError("probe outside accuracy budget")
            errors.extend(diffs.values())
        print("probe two-layer spectral checks", len(errors), "max absolute error", max(errors))
