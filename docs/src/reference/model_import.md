# Open a model file

`Tessella.API.open(filename)` loads a file into the session, selects the
imported model and returns `nothing`. It reuses an empty current model.
Otherwise it adds a model and keeps the earlier models and their views.
Use [`API.merge`](model_merge.md) to add data to the current model.

```julia
using Tessella: API
API.initialize()
try
    API.open("model.msh")
    API.option("Mesh.SaveAll", 1)
    API.write("copy.msh")
finally
    API.finalize()
end
```

The model name defaults to the filename stem. GEO `SetName` can override
it, even with an empty name. Duplicate names are allowed. The associated
filename is the path passed to `open`. A successful open starts a fresh GEO
namespace. Numeric and string variables from a previous script are cleared.

## Input formats

`API.open` and `API.merge` select readers by case-insensitive extension.
For an unknown or missing extension, they check the beginning of the file
for MSH or POS headers and otherwise execute it as GEO. Only use trusted
inputs. A recognized header still has to pass the selected reader's checks.
For example, a file written as `.msh41` is recognized by its MSH header.
[Export extensions](model_export.md) differ from input extensions.

| Format | Input extensions | What is loaded |
| --- | --- | --- |
| GEO | `.geo` | A script executed by `GeoExec.execute_geo` |
| [POS](session_pos_import.md) | `.pos` | Parsed list views, including supported text and interpolation schemes. Opening creates an empty model for the file. |
| CAD | `.step`, `.stp`, `.iges`, `.igs`, `.brep`, `.xao` | Native CAD entities, ready for meshing |
| Gmsh MSH | `.msh` | Classified mesh and supported model data views |
| [MED and CGNS](hierarchical_meshes.md) | `.med`, `.mmed`, `.omm`, `.cgns` | Unstructured mesh, requires HDF5.jl |
| I-DEAS Universal | `.unv` | Element groups, including group zero. Set `Mesh.ReadGroupsOfElements = 0` to use the elementary and material fields instead. |
| Medit | `.mesh`, `.meshb` | ASCII or binary mesh with reference tags |
| Solver formats | `.su2`, `.bdf`, `.nas`, `.inp`, `.neu` | SU2 markers, Nastran property IDs, Abaqus sets or Gambit groups and boundaries map to mesh entities or physical groups |
| PLOT3D | `.p3d` | Structured blocks converted to quadrangles or hexahedra |
| MAIL, Iridium and Diffpack | `.mail`, `.ir3`, `.diff` | A triangulated surface, tagged elements or subdomains |
| Legacy VTK | `.vtk` | ASCII unstructured grids or polydata. Field data are ignored. |
| STL | `.stl` | Welded facets on one discrete surface |
| Other surface and line formats | `.off`, `.obj`, `.ply`, `.ply2`, `.wrl` | Supported surface records or VRML indexed face and line sets |

STL imports combine ASCII solids or consecutive binary solids into a
single surface. Tessella welds matching vertices across solids and
rejects repeated triangles. For overlapping physical groups, use MSH
to preserve shared faces and their memberships.

Like Gmsh, OFF and OBJ imports keep the vertices that no face uses on the
surface, while PLY and PLY2 imports drop them. All four keep the vertex
numbers of the file. A mesh file without content in a format other than
MSH, an STL solid without facets, or the empty VRML point list that Gmsh
writes for a mesh without faces opens as an empty model.

The session skips MED node groups by default. Set
`API.option("Mesh.MedImportGroupsOfNodes", 1)` before opening or merging
to import grouped nodes as point elements. The standalone reader
`Tessella.IO.read_med(path)` enables this conversion by default. Pass
`node_groups=false` to disable it.

STEP, IGES and BREP use the native importer behind
`API.model.occ.import_shapes` and synchronize the imported entities. XAO
binds entity names and physical groups to embedded or separately stored
BREP topology. To obtain a mesh directly from supported STEP or IGES
solids, see [STEP and IGES solids as a mesh](cad_mesh_imports.md).

For STEP solids and sheets, `API.model.occ.import_shapes`, `API.open` and
`API.merge` convert declared SI and conversion-based lengths to millimetres.
The importer scales geometry before joining coincident vertices and uses
each assembly frame's own length unit for its origin. Cone semi-angles use
the declared plane-angle unit. A shape without a declared length context
keeps its file coordinates.

A STEP assembly gives a volume for each use of a part, at its place, also through
nested assemblies and mapped items. Unlike Gmsh, Tessella applies the scale of a mapped
item, which can also mirror the part. Faces swept by an ellipse or a spline are read as exact spline
surfaces.

The names and colors of the parts of a STEP file go to its volumes, surfaces and
curves. As in Gmsh, `synchronize` finds the entity by its bounding box, so a part
keeps both after a Boolean. `Geometry.OCCImportLabels = 0` leaves them out. Names
and colors of IGES files are not read.

These options repair an imported CAD file. They work with the distance
`Geometry.Tolerance` (default 1e-8), so set it to the size of the gaps first.

| Option | Effect when it is 1 |
| --- | --- |
| `Geometry.OCCSewFaces` | Surfaces that are not connected share the points and curves that lie closer than the tolerance. A plane surface that is there twice is kept once. |
| `Geometry.OCCMakeSolids` | Every closed shell of surfaces becomes a volume. |
| `Geometry.OCCFixSmallEdges`, `Geometry.OCCFixSmallFaces` | Curves shorter and surfaces narrower than the tolerance are left out. |

Unlike Gmsh, sewing keeps the volumes of the file.

An invalid STEP or IGES root leaves the existing OCC model unchanged.
The importer rejects cycles in STEP assemblies and IGES composite curves
before publishing any shapes.

## MSH files

The reader accepts ASCII and binary MSH 2.x and 4.1 files. Later 4.x
versions use the 4.1 layout. Files of MSH 1, 3 (text and binary) and 4.0
(text) are converted while they are read. The parts of a partitioned MSH 3 file
are left out with a warning, and binary 4.0 files are unsupported.

- MSH 2.x derives node ownership from element connectivity. It drops
  unreferenced nodes and rejects data or retained periodic links that
  refer to them. To read MSH 2.2 periodic links, set
  `API.option("Mesh.IgnorePeriodicity", 0)` before reading. The default
  skips these links. `Mesh.SwitchElementTags = 1` swaps the physical and
  elementary tags on input. Old partition numbers become partition entities.
  Merging such a file assigns existing unpartitioned elements to partition 1.
  If partition conversion fails, the current model and its mesh stay unchanged.
- MSH 4.1 can retain classified unused nodes, periodic pairs, partition
  parents and memberships, and ghost records. A counted membership of zero
  creates physical group zero. A physical name tagged zero receives an
  automatically assigned tag.
- Both layouts retain supported public tags and physical names. Import
  accepts some geometrically degenerate meshes, including flat tetrahedra.
  It rejects nonfinite coordinates and unsupported special cell types.

Supported `NodeData`, `ElementData` and `ElementNodeData` sections create
views bound to the model. Sections with the same name and type share a view.
Explicit element-node rows must follow the element's connectivity order.
Binary data sections use signed 32-bit tags. For values with time and
component count, use `API.view.get_model_data_full(tag, step)`.

Views appended by `API.view.write(tag, path, true)` can share the first
mesh in an MSH 2.x or 4.1 file. If an appended view includes a mesh, its
layout, tags, coordinates and connectivity must match the first mesh.
With `PostProcessing.SaveMesh = 0`, the view must use the tags stored in
the file.

With `Geometry.MatchGeomAndMesh = 1` and existing model entities, opening
an MSH file matches the mesh to those entities and replaces the mesh on
matched entities. This preserves the current model and filename. Matching
uses `Geometry.MatchMeshScaleFactor` and `Geometry.MatchMeshTolerance` and
does not support partitioned input.

## Failure and replacement

If file preparation fails, the session keeps its models, meshes, options,
GEO variables and views. Opening an existing file resets the previous error
count and last error before parsing. During `API.open` and `API.merge`,
the value of `General.AbortOnError` at each GEO error determines whether
execution continues. Values of 2 or greater stop the script immediately.
Under a lower value, a later assignment cannot turn a logged diagnostic
into an exception. External actions such as `Save` and `System` that have
already run cannot be rolled back.

To replace the current model's contents with a GEO script and retrieve
the detached execution result, use `API.open_geo!(path; mesh_dim=0)`.
