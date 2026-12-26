# Export list views

`API.view.write(tag, path)` exports one list view as text. The extension
selects the format. Setting `PostProcessing.Binary` produces a warning
and the writer still emits text. Format and data checks run before the
destination is opened.

| Format | Best suited to | Append with `API.view.write(tag, path, true)` |
| --- | --- | --- |
| `.pos` | Parsed list views with annotations and no interpolation matrices | Yes |
| `.msh` | Mesh-based export of supported linear and higher-order records | No |
| `.txt`, `.csv` | Numeric rows, including mixed component counts | Yes |
| `.vtk` | Linear cells with a common component count | No |

For [model-based views](model_view_exports.md), CSV and VTK use different
layouts. To export the current mesh, use [`API.write`](model_export.md).

## POS and MSH

POS preserves the view name, supported list records, `T2` and `T3`
annotations and declared times, including times on empty views.
[POS import](session_pos_import.md) can read interpolation matrices, but
the session POS writer rejects views with those matrices.

MSH output always uses ASCII 2.2 and warns when `Mesh.MshFileVersion`
specifies another version. Identical coordinates share a node. Each
record becomes an element in stored node order, with one `ElementNodeData`
section per step. The shape and geometry node count must correspond to a
supported MSH element type.

By default, `InterpolationScheme` stores the two value matrices for each
bound family. Additional geometry matrices are omitted. Set
`PostProcessing.SaveInterpolationMatrices = 0` to omit the scheme.
The first populated record type sets the component count for every row.
The writer truncates wider rows and pads shorter rows with zeros. Use
TXT or CSV to retain mixed scalar, vector and tensor widths.

## TXT, CSV and VTK

TXT and CSV write one row per element and time step. Each node contributes
`step time 0 element x y z value...`. Step and element indices start at zero.
TXT uses whitespace and CSV uses commas. Numbers use 17 significant digits.
Scalar, vector and tensor values have 1, 3 and 9 components respectively.
If a scheme has different counts of geometry and value nodes, the writer
includes only pairs for which both coordinates and values exist.

VTK writes an ASCII legacy unstructured grid. Each element owns its points,
so coincident coordinates can carry different values. Supported shapes are
linear points, lines, triangles, quadrangles, tetrahedra, hexahedra, prisms
and pyramids. A view with a bound scheme, a higher-order suffix or mixed
component counts cannot be exported as VTK. The global `TIME` array stores
the physical times. Arrays `step_0`, `step_1` and so on use `SCALARS`,
`VECTORS` or a nine-component `FIELD` for nonsymmetric tensors.

A view has as many steps as its record type with the fewest steps, and
every format writes these steps. Files contain the [imported
times](view_data.md#Time-steps) where available and the step index for missing times.
MSH, TXT, CSV and VTK omit text annotations.

See the [Gmsh list-data tutorial](https://gmsh.info/doc/texinfo/gmsh.html#x3),
[VTK legacy format](https://docs.vtk.org/en/latest/vtk_file_formats/vtk_legacy_file_format.html)
and [VTK cell types](https://github.com/Kitware/VTK/blob/master/Common/DataModel/vtkCellType.h).
