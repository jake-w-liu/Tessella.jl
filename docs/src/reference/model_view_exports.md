# Export views of a model as CSV or VTK

`API.view.write(tag, "result.vtk")` or `"result.csv"` saves a view with
`NodeData`, `ElementData` or `ElementNodeData` of a model. The files are text,
also with `PostProcessing.Binary = 1`, and cannot be appended to. All data are
checked before a file is opened. For the other formats and for
views of lists, see [list views](list_view_exports.md).

## VTK

The file is a legacy VTK file with an unstructured grid, as ParaView reads it.
It has all nodes of the mesh, also those without a value.

| Data | Where they are in the file |
| --- | --- |
| `NodeData` | Point data |
| `ElementData` | Cell data |
| `ElementNodeData` | Point data. Each element has its own points, so values can jump between elements |

The values of step 3 are in the array `step_3`. A node or element without a value
has NaN there and 0 in the array `present_3`. The arrays `STEP` and `TIME`
list the steps and their times.

The grid can have complete elements of every order: up to 10 for lines, triangles,
quadrangles and tetrahedra, and up to 9 for hexahedra, prisms and pyramids. VTK does not
say in which order a pyramid of a higher order (cell type 74) has its nodes. Tessella
writes corners, edges, faces and the inside, as for the other cells. Of the elements
without face or volume nodes, those of order 2 are written: quadrangles with 8,
hexahedra with 20, prisms with 15 and pyramids with 13 nodes.

A view with data on several meshes gives one file for each: `result_0.vtk`, `result_1.vtk`
and so on.

## CSV

The table is made for scripts. Its first column says what a row is, and cells that
do not apply are empty:

| `record` | Row |
| --- | --- |
| `range` | The first and last step on one mesh |
| `node` | A node: tag, entity and coordinates |
| `cell` | An element: tag, entity, type, physical group and node tags, separated by semicolons |
| `data` | The values of one node or element in one step: `step`, `time`, `uid`, `value_1` and so on. For `ElementNodeData` there is a row for each node, `value_node` counts them from 0 |

The column `dataset` numbers the meshes of the view from 0, and `model` has the name of
the model. Numbers have 17 digits.
