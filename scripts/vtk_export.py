"""Export one Heat2D field CSV as a 2D VTK XML rectilinear grid (.vtr)."""
import argparse
from array import array
from base64 import b64encode
import csv
import struct
import sys
from math import isfinite
from pathlib import Path

HEADERS = (["i", "j", "u"], ["i", "j", "x", "y", "u"],
           ["i", "j", "x", "y", "k", "capacity", "source", "u"])


def read_grid(source, unit_square):
    x, y, temperatures = (array("d") for _ in range(3))
    reader = csv.reader(source, strict=True)
    header = next(reader, None)
    if header not in HEADERS:
        raise ValueError("expected a Heat2D field CSV with i,j indices and u values")
    if unit_square != (header == HEADERS[0]):
        raise ValueError("--unit-square is required for i,j,u and forbidden when x,y are given")

    width = 0
    for line, row in enumerate(reader, 2):
        if len(row) != len(header):
            raise ValueError(f"wrong column count on line {line}")
        i, j = map(int, row[:2])
        values = tuple(map(float, row[2:]))
        if not all(map(isfinite, values)):
            raise ValueError(f"nonfinite value on line {line}")
        if header == HEADERS[2] and min(values[2:4]) <= 0:
            raise ValueError(f"invalid material on line {line}")
        xx, yy = (i, j) if unit_square else values[:2]
        if i == 0:
            if j != len(y) or width != len(x) or (y and yy <= y[-1]):
                raise ValueError(f"incomplete or misordered row on line {line}")
            width = 0
            y.append(yy)
        if i != width or not y or j != len(y)-1 or yy != y[-1]:
            raise ValueError(f"unexpected indices or y coordinate on line {line}")
        if j == 0:
            if x and xx <= x[-1]:
                raise ValueError(f"x coordinates must increase on line {line}")
            x.append(xx)
        if i >= len(x) or xx != x[i]:
            raise ValueError(f"inconsistent x coordinate on line {line}")
        temperatures.append(values[-1])
        width += 1
    if min(len(x), len(y)) < 3 or width != len(x):
        raise ValueError("expected a complete grid of at least 3 x 3 points")
    if unit_square:
        x = [i/(len(x)-1) for i in range(len(x))]
        y = [j/(len(y)-1) for j in range(len(y))]
    return x, y, temperatures


def write_array(f, name, data):
    # Each inline VTK block begins with its byte length, excluding the header.
    values = array("d", data)
    if sys.byteorder != "little":
        values.byteswap()
    payload = struct.pack("<Q", len(values)*8) + values.tobytes()
    print(f'<DataArray type="Float64" Name="{name}" format="binary">', file=f)
    print(b64encode(payload).decode("ascii"), file=f)
    print("</DataArray>", file=f)


def export(source, target, unit_square=False):
    if target.suffix != ".vtr":
        raise ValueError("output filename must end in .vtr")
    with source.open(encoding="utf-8", newline="") as f:
        x, y, t = read_grid(f, unit_square)
    extent = f"0 {len(x)-1} 0 {len(y)-1} 0 0"
    # Keep j as the outer index so x varies fastest.
    with target.open("x", encoding="ascii") as f:
        print('<?xml version="1.0"?>', file=f)
        print('<VTKFile type="RectilinearGrid" version="0.1" byte_order="LittleEndian" header_type="UInt64">', file=f)
        print(f'<RectilinearGrid WholeExtent="{extent}"><Piece Extent="{extent}">', file=f)
        print('<PointData Scalars="temperature">', file=f)
        write_array(f, "temperature", t)
        print("</PointData><CellData/><Coordinates>", file=f)
        for name, values in (("X", x), ("Y", y), ("Z", [0.0])):
            write_array(f, name, values)
        print("</Coordinates></Piece></RectilinearGrid></VTKFile>", file=f)
    print(f"{len(x)} x {len(y)} points | temperature [{min(t):.8g}, {max(t):.8g}] | {target}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="one Heat2D field snapshot in CSV")
    parser.add_argument("target", type=Path, help="new .vtr file, never overwritten")
    parser.add_argument("--unit-square", action="store_true", help="infer unit axes for i,j,u only")
    args = parser.parse_args()
    try:
        export(args.source, args.target, args.unit_square)
    except (ValueError, OSError, csv.Error) as error:
        parser.error(str(error))
