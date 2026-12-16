# Export the current mesh

`Tessella.API.write(filename)` writes the current model's mesh and returns
`nothing`. It combines the cached mesh with nodes and elements added through
the API. It leaves the model, mesh cache, tags, counters, views and associated
filename unchanged. Use `API.view.write(tag, filename)` to export a selected
[list view](list_view_exports.md) or [model view](model_view_exports.md).

```julia
using Tessella
API.initialize()
try
    API.open("model.msh")
    API.option("Mesh.SaveAll", 1)
    API.option("Mesh.Binary", 1)
    API.write("copy.msh41")
finally
    API.finalize()
end
```

## Choose a format

The filename extension is case insensitive. [Import](model_import.md) and
[merge](model_merge.md) support a different set of extensions.

| Format | Output extensions | What the file contains |
| --- | --- | --- |
| Gmsh MSH | `.msh`, `.msh2`, `.msh22`, `.msh4`, `.msh41` | ASCII or binary mesh and supported metadata |
| [MED and CGNS](hierarchical_meshes.md) | `.med`, `.mmed`, `.omm`, `.cgns` | Unstructured mesh, requires HDF5.jl |
| I-DEAS Universal | `.unv` | Node and element datasets and optional groups |
| Medit | `.mesh`, `.meshb` | ASCII or binary records, respectively |
| Solver formats | `.su2`, `.bdf`, `.nas`, `.inp`, `.neu` | SU2, Nastran (`.bdf` and `.nas`), Abaqus or Gambit Neutral |
| Other mesh formats | `.ir3`, `.diff`, `.dat`, `.m`, `.key`, `.rad` | Iridium, Diffpack, TOCHNOG, MATLAB, LS-DYNA or Radioss |
| Legacy VTK | `.vtk` | ASCII unstructured grid with `CellEntityIds` when physical tags are present |
| Surface formats | `.stl`, `.mail`, `.off`, `.obj`, `.ply2` | Explicit surface elements, with cell types depending on the format |
| VRML and X3D | `.wrl`, `.vrml`, `.x3d` | VRML line and face sets or an X3D scene with a companion `*_x3d.html` file |

PLOT3D (`.p3d`) needs structured grids and CELUM (`.celum`) needs surface
normals and principal curvatures. The mesh available to `API.write` lacks
those records, so both requests fail before writing. Unsupported extensions
also fail, including `.msh1`, `.msh3`, `.msh40`, `.ply` and CAD formats.

## Select elements

By default, physical groups select the elements to save. With no physical
memberships, or with `Mesh.SaveAll = 1`, all elements are eligible.
`Mesh.ScalingFactor` multiplies the exported vertex coordinates only.

Writers can still omit unsupported element families. For example, MAIL and
PLY2 write triangles. For first-order meshes, STL writes selected triangles
and splits quadrangles along the first-to-third vertex diagonal. It does
not extract boundary faces from volume cells. Selecting only a physical
volume can therefore produce an STL with zero facets. Include the surface
elements in a physical group or enable `Mesh.SaveAll` if they already exist.

Use MSH 4.1 to retain mesh metadata. MED and CGNS reject unreferenced nodes,
periodic links, partitions and attached data sections. Other formats can
discard metadata or physical names. UNV and Abaqus support
`Mesh.SaveGroupsOfElements` and `Mesh.SaveGroupsOfNodes` for group output.
`Mesh.Binary` selects ASCII (0) or binary (1) for MSH and STL.

## Choose an MSH version

`.msh` uses `Mesh.MshFileVersion` (default 4.1). A versioned extension
overrides this option for one write.

| Version | Forced by | Numbering and groups |
| --- | --- | --- |
| 4.1 | `.msh4`, `.msh41` | Preserves public node and element tags, explicit physical group zero and unused nodes on selected entities. Supports partition and ghost records. |
| 2.2 | `.msh2`, `.msh22` | Writes only referenced nodes, with dense node and element numbering by default. Zero denotes no group. `Mesh.SaveAll = 1` clears element memberships while retaining physical names. |

For MSH 2.2, `API.option("Mesh.PreserveNumberingMsh2", 1)` keeps stored
element tags that fit in a positive signed 32-bit integer. Nodes still use
dense numbering. Prefer MSH 4.1 when preserving element data or multiple
physical memberships.

If selection would omit a node in a retained periodic pair or a node or
element referenced by a data section, export fails. Try `Mesh.SaveAll = 1`
and MSH 4.1. Declared periodic curves and surfaces need mesh links before
export. MSH 2.2 cannot store partition or ghost metadata.

The MSH writer validates and writes a temporary file before replacing the
destination. On a partitioned mesh, `Mesh.PartitionTopologyFile = 1` writes
`<stem>_topology.pro` separately after the mesh file.
