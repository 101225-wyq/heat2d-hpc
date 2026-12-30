# Open Heat2D temperatures in ParaView

The [standalone exporter](../scripts/vtk_export.py) converts a single complete CSV snapshot to a VTK XML **rectilinear grid** (`.vtr`). It needs only Python's standard library. No solver rebuild or VTK library is required for conversion. The VTK file stores x and y coordinates, a single z plane at zero and the point scalar `temperature` as binary Float64 arrays.

## Write a snapshot

Follow the [serial build](examples.md) and run these commands in the repository root. Use new `.vtr` names on subsequent runs. The exporter refuses to overwrite files.

```bash
build-serial/heat2d_material solve examples/two_layer.csv 100 0.002 D:100 D:20 N:0 N:0 > build-serial/plate.csv
python3 -B scripts/vtk_export.py build-serial/plate.csv build-serial/plate.vtr
```

The file contains 6 × 3 points. The y coordinates are **0, 0.35 and 1**. Treating the points as evenly spaced would place the middle row at 0.5 and distort the geometry.

| Solver CSV header | Coordinates | Export option |
|---|---|---|
| `i,j,x,y,k,capacity,source,u` | Explicit, possibly nonuniform | None |
| `i,j,x,y,u` | Explicit, possibly nonuniform | None |
| `i,j,u` | Uniform unit square, including both endpoints | `--unit-square` required |

For example, export the one-step pulse with its physical unit-square coordinates.

```bash
build-serial/heat2d_solve pulse 4 1 0.0078125 > build-serial/pulse.csv
python3 -B scripts/vtk_export.py build-serial/pulse.csv build-serial/pulse.vtr --unit-square
```

The CSV must contain a full rectangle of at least 3 × 3 nodes with zero-based `i` increasing fastest. The exporter rejects duplicate or missing indices, inconsistent coordinate axes and nonfinite values. It does not infer a simulation time, convert units or store material properties. Keep the CSV and boundary settings for restarting. Memory use grows with the total point count, so convert one snapshot at a time.

## Inspect the result

1. Choose **File → Open**, select `plate.vtr` and click **Apply**.
2. Use **Surface With Edges** and look along the z axis. Check that the middle y row is closer to the bottom than to the top.
3. In the coloring menu select **temperature** under point data and rescale to the data range. The plate should span 20 to 100.
4. Switch to **SpreadSheet View** and choose **Point Data**. With x varying fastest, point 16 should be at $(0.8,1,0)$ with temperature approximately 23.509618. Point 17 should read 20.
5. To inspect a profile, apply **Plot Over Line** from $(0,0.35,0)$ to $(1,0.35,0)$. Compare the six nodal values with [the reference profile](examples.md#2-two-materials-and-an-internal-heat-source). The filter interpolates between nodes. For exact checks use point data.

## Verify without a display

The first command uses the standard library. The second additionally requires ParaView's `pvpython` executable. Both run the pulse and plate solvers and check an asymmetric rectangular fixture with nonuniform x and y. No graphical display is needed.

```bash
python3 -B tests/vtk_export.py --build build-serial
python3 -B tests/vtk_export.py --build build-serial --pvpython pvpython
```

The [test](../tests/vtk_export.py) checks extents, scalar type, decoded byte counts, ordering, every coordinate and every temperature. It also checks 11 rejection cases. The optional pass checks all 55 points through the local ParaView XML reader.

**Reader caveat** — On the tested ParaView 5.11.2 installation, `servermanager.Fetch` returned zeros for the last two temperatures in the 6 × 3 case for both text and binary VTK files. The native VTK reader and the local ParaView reader output preserved both values. The test therefore examines the local source output directly via `GetClientSideObject().GetOutputDataObject(0)`. It does not validate a remote server or distributed dataset merge.
