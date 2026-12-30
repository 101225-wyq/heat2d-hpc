"""Optional full-field cross-check via the eigenbasis of the Dirichlet Laplacian."""
import argparse
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from scipy.fft import dstn, idstn


def verify(build, nx=2048, ny=2048):
    # The DST-I uses the interior nodes only. The mesh has nx+1 intervals.
    x = np.arange(1, nx+1)/(nx+1)
    y = np.arange(1, ny+1)[:, None]/(ny+1)
    base = (1+x+y/2)*np.sin(np.pi*x)*np.sin(np.pi*y)
    wx, wy = (nx+1)**2, (ny+1)**2
    gain = 1-(wx*np.sin(np.pi*x/2)**2 + wy*np.sin(np.pi*y/2)**2)/(wx+wy)
    if not np.all((gain>=0) & (gain<=1)):
        raise ValueError("unstable modal factors")
    with TemporaryDirectory(dir=build) as tmp:
        refs = Path(tmp)/"fields"
        subprocess.run([build/"hybrid_batch", str(nx), str(ny), refs, "reference"], check=True)
        for case in range(1, 7):
            field = base.copy()
            field[(7-case)*ny//7, case*nx//7] = 2+case
            spectrum = dstn(field, type=1, norm="ortho")
            serial = np.fromfile(refs/f"{nx}x{ny}-{case}.bin", dtype=np.float64)
            for step, layer in zip((96,95), serial.reshape(2,ny+2,nx+2), strict=True):
                interior = idstn(spectrum*gain**step, type=1, norm="ortho")
                error = np.max(np.abs(np.pad(interior,1)-layer))
                if not 0<=error<=1e-12:
                    raise ValueError(f"case {case} step {step}: DST-I error {error}")
                print(f"{nx}x{ny} case={case} step={step} max_abs_diff={error:.9g}", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build", type=Path)
    args = parser.parse_args()
    verify(args.build)
