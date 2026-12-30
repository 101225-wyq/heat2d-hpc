"""VTK export round trips, with an optional independent ParaView reader."""
import argparse
from base64 import b64decode
import csv
import struct
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import xml.etree.ElementTree as ET

HERE = Path(__file__).resolve()
EXPORT = HERE.parents[1]/"scripts"/"vtk_export.py"


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def check_xml(target, points):
    x, y, t = points
    extent = f"0 {len(x)-1} 0 {len(y)-1} 0 0"
    root = ET.parse(target).getroot()
    require(root.get("type") == "RectilinearGrid", "wrong grid type")
    require(root.get("byte_order") == "LittleEndian" and root.get("header_type") == "UInt64", "encoding")
    grid = root.find("RectilinearGrid")
    piece = grid.find("Piece")
    require(grid.get("WholeExtent") == extent and piece.get("Extent") == extent, "bad extent")
    axes = piece.findall("Coordinates/DataArray")
    field = piece.find("PointData")
    require(field.get("Scalars") == "temperature" and len(axes) == 3, "axes or scalar")
    for node, name, values in zip(axes+[field.find("DataArray")],
                                   ("X", "Y", "Z", "temperature"), (x, y, [0.0], t)):
        require(node.get("type") == "Float64" and node.get("Name") == name, "array metadata")
        require(node.get("format") == "binary", "expected binary doubles")
        payload = b64decode(node.text.strip(), validate=True)
        size = struct.unpack_from("<Q", payload)[0]
        require(size == len(payload)-8 == 8*len(values), "invalid VTK data length")
        require(struct.unpack_from(f"<{len(values)}d", payload, 8) == tuple(values),
                f"wrong values for {name}")


def read_in_paraview(directory):
    from paraview.simple import XMLRectilinearGridReader, Delete
    for name, (x, y, t) in json.loads((directory/"expected.json").read_text()).items():
        reader = XMLRectilinearGridReader(FileName=[str(directory/name)])
        reader.UpdatePipeline()
        # Check the local reader output directly. Fetch also applies a reduction
        # filter which changed the last two samples on the 6 x 3 case in 5.11.2.
        grid = reader.GetClientSideObject().GetOutputDataObject(0)
        require(grid.GetDimensions() == (len(x), len(y), 1), "reader dimensions")
        values = grid.GetPointData().GetArray("temperature")
        require(values.GetNumberOfTuples() == len(t), "reader temperature count")
        for p, value in enumerate(t):
            require(grid.GetPoint(p) == (x[p % len(x)], y[p // len(x)], 0.0), "reader coordinates")
            require(values.GetTuple1(p) == value, f"{name} temperature mismatch at point {p}")
        Delete(reader)
        print(f"ParaView readback | {name} | {len(t)} points checked")


def test(build, folder, pvpython):
    def export(name, source, *flags, reject=False):
        target = folder/name
        existing = target.read_bytes() if target.exists() else None
        result = subprocess.run([sys.executable, "-B", EXPORT, source, target, *flags],
                                capture_output=True, text=True, timeout=15)
        if reject:
            require(result.returncode == 2 and "error:" in result.stderr, f"accepted {name}")
            after = target.read_bytes() if target.exists() else None
            require(existing == after, "failed export modified output")
        else:
            require(result.returncode == 0, result.stderr)
            check_xml(target, expected[name])

    pulse = folder/"pulse.csv"
    layers = folder/"layers.csv"
    sample = HERE.parents[1]/"examples"/"two_layer.csv"
    pulse.write_bytes(subprocess.check_output([build/"heat2d_solve", "pulse", "4", "1", "0.0078125"]))
    layers.write_bytes(subprocess.check_output([build/"heat2d_material", "solve", sample, "100",
                                               "0.002", "D:100", "D:20", "N:0", "N:0"]))
    rect = folder/"rect.csv"
    rect.write_text("i,j,x,y,u\n" + "".join(
        f"{i},{j},{x},{y},{i-10*j}\n" for j, y in enumerate([0, 0.3, 2])
        for i, x in enumerate([-1, -0.2, 0.4, 2])))

    def values(path):
        return [float(row["u"]) for row in csv.DictReader(path.read_text().splitlines())]

    unit = [0, 0.25, 0.5, 0.75, 1]
    expected = {"pulse.vtr": [unit, unit, values(pulse)],
                "layers.vtr": [[i/5 for i in range(6)], [0, 0.35, 1], values(layers)],
                "rect.vtr": [[-1, -0.2, 0.4, 2], [0, 0.3, 2], values(rect)]}
    export("pulse.vtr", pulse, "--unit-square")
    export("layers.vtr", layers)
    export("rect.vtr", rect)
    export("pulse.vtr", pulse, "--unit-square", reject=True)
    export("missing-axes.vtr", pulse, reject=True)
    export("replace-axes.vtr", layers, "--unit-square", reject=True)
    export("other.vtk", rect, reject=True)
    rows = rect.read_text().splitlines()
    for i, bad in enumerate((rows[:-1], rows[:5]+rows[6:], rows[:1]+rows[2:],
                             rows[:-1]+["3,2,1,2,0"], rows[:-1]+["3,2,2,3,0"],
                             rows[:-1]+["3,2,2,2,nan"], rows[:-1]+["3,2,2,2,inf"])):
        rect.write_text("\n".join(bad)+"\n")
        export(f"bad-{i}.vtr", rect, reject=True)
    print("VTK | 3 field round trips | 11 invalid or overwrite attempts rejected")
    if pvpython:
        (folder/"expected.json").write_text(json.dumps(expected))
        subprocess.run([pvpython, HERE, "--read", folder], check=True, timeout=90)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--build", type=Path, help="CMake binary directory")
    mode.add_argument("--read", type=Path, help=argparse.SUPPRESS)
    parser.add_argument("--pvpython", help="also read the grids with ParaView's Python executable")
    args = parser.parse_args()
    if args.read:
        read_in_paraview(args.read)
    else:
        with TemporaryDirectory() as tmp:
            test(args.build.resolve(), Path(tmp), args.pvpython)
