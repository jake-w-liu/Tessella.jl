# Export geometry or a mesh

`Tessella.API.write(filename)` selects the writer by extension and returns
`nothing`. For mesh files it combines the cached mesh with nodes and elements
added through the API. It leaves the model, mesh cache, tags, counters, views and associated
filename unchanged. Use `API.view.write(tag, filename)` to export a selected
[list view](list_view_exports.md) or [model view](model_view_exports.md).

```julia
using Tessella: API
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

## Export CAD geometry

Use `.step` (or `.stp`), `.brep` or `.xao` to save the synchronized geometry.
No mesh is needed, and mesh options such as `Mesh.ScalingFactor` have no
effect.

```julia
using Tessella: API
API.initialize()
try
    API.model.occ.add_box(0, 0, 0, 20, 10, 5)
    API.model.occ.add_cylinder(10, 5, -1, 0, 0, 7, 2)
    API.model.occ.cut([(3, 1)], [(3, 2)])
    API.model.occ.synchronize()
    API.write("block.step")
finally
    API.finalize()
end
```

The files contain the volumes, and the surfaces, curves and points that belong
to nothing else, with their exact curves and surfaces. Intersection curves that
have no exact form become B-splines. Set `Geometry.OCCExportOnlyVisible = 1` to
leave hidden entities out.

| Format | What else to know |
| --- | --- |
| STEP | Coordinates are written as millimetres. Volumes do not share their boundaries: call `occ.remove_all_duplicates` after reading the file to join them again |
| BREP | The format of OpenCASCADE. `Geometry.OCCBrepFormatVersion` is 1, 2 or 3 |
| XAO | A BREP file with the names, mesh sizes and physical groups of the entities |

The built-in kernel can save volumes with planar faces and straight edges, as
[faceted STEP solids](https://steptools.com/docs/stp_aim/html/t_faceted_brep_shape_representation.html).
Each volume needs one connected shell, and its faces can have polygonal holes.
If something cannot be written, an existing file is left unchanged.

## Choose a mesh format

The filename extension is case insensitive. [Import](model_import.md) and
[merge](model_merge.md) support a different set of extensions.

| Format | Output extensions | What the file contains |
| --- | --- | --- |
| Gmsh MSH | `.msh`, `.msh1`, `.msh2`, `.msh22`, `.msh3`, `.msh4`, `.msh40`, `.msh41` | ASCII or binary mesh and supported metadata |
| [MED and CGNS](hierarchical_meshes.md) | `.med`, `.mmed`, `.omm`, `.cgns` | Unstructured mesh, requires HDF5.jl |
| I-DEAS Universal | `.unv` | Node and element datasets and optional groups |
| Medit | `.mesh`, `.meshb` | ASCII or binary records, respectively |
| Solver formats | `.su2`, `.bdf`, `.nas`, `.inp`, `.neu` | SU2, Nastran (`.bdf` and `.nas`), Abaqus or Gambit Neutral |
| Other mesh formats | `.ir3`, `.diff`, `.dat`, `.m`, `.key`, `.rad` | Iridium, Diffpack, TOCHNOG, MATLAB, LS-DYNA or Radioss |
| Legacy VTK | `.vtk` | ASCII unstructured grid with `CellEntityIds` when physical tags are present |
| Surface formats | `.stl`, `.mail`, `.off`, `.obj`, `.ply2` | Explicit surface elements, with cell types depending on the format |
| VRML and X3D | `.wrl`, `.vrml`, `.x3d` | VRML line and face sets or an X3D scene with a companion `*_x3d.html` file |
| Mesh statistics | `.pos` | A post-processing view with one record per saved element |
| Model script | `.geo_unrolled` | The geometry, physical groups and size fields as an unrolled GEO script. A model with OpenCASCADE shapes only is saved to a `.xao` file that the script loads |
| Options | `.opt` | The options that differ from their defaults, as GEO statements |

PLOT3D (`.p3d`) files have the structured grids of the transfinite Surfaces
and Volumes. The request fails if there are none. CELUM (`.celum`) makes two
files: `<name>.celum_f` with the triangles, and `<name>.celum_s` with their
nodes, normals and principal curvatures, which need a geometry. Other
extensions, such as `.ply` and `.iges`, fail before writing.

## Select elements

By default, physical groups select the elements to save. With no physical
memberships, or with `Mesh.SaveAll = 1`, all elements are eligible.
`Mesh.ScalingFactor` multiplies the exported vertex coordinates only.

Writers can still omit unsupported element families. For example, MAIL and
PLY2 write triangles. STL writes the corners of the selected triangles, also
for high-order cells, and splits quadrangles along the first-to-third vertex
diagonal. It does not extract boundary faces from volume cells. Selecting only
a physical volume can therefore produce an STL with zero facets. Include the
surface elements in a physical group or enable `Mesh.SaveAll` if they already
exist.

For `API.write`, `Mesh.StlOneSolidPerSurface` controls how STL facets are
grouped. The default (0) writes a single solid. Value 1 writes a solid
per selected face using its entity name. Value 2 writes a solid for each
physical surface group, including shared faces in each group they belong
to. This mode requires physical surface groups even with `Mesh.SaveAll`.
Unnamed faces and groups receive labels based on their tags. Each binary
solid has its own 80-byte header and facet count.

Use MSH 4.1 to retain mesh metadata. MED and CGNS reject unreferenced nodes,
periodic links, partitions and attached data sections. Other formats can
discard metadata or physical names. `Mesh.Binary` selects ASCII (0) or binary
(1) for MSH and STL.

UNV and Abaqus support `Mesh.SaveGroupsOfElements` and `Mesh.SaveGroupsOfNodes`
for group output. A positive value writes the groups of every dimension. In a
negative value the last decimal digit stands for points, the one before it for
curves, and so on. A digit 1 writes the groups of that dimension. For Abaqus, a
digit 2 in `Mesh.SaveGroupsOfNodes` writes a node set for each entity, and a
digit 0 in `Mesh.SaveGroupsOfElements` leaves out the elements of that dimension.

TOCHNOG files list the elements of the groups, and `Mesh.SaveGroupsOfNodes` adds
their nodes in the same way. For LS-DYNA and Radioss that option is a sum: 2
lists the elements of the groups and 1 their nodes. These two formats have lines
only for curves in a group, since other lines would be beams along the edges.

`Mesh.SaveElementTagType` chooses the number stored with each Nastran, Medit and
Iridium element: its elementary entity (1, the default), the first physical
group of the entity (2) or, except for Iridium, its partition (3).
`Mesh.BdfFieldFormat` selects free (0), small (1, the default) or large (2)
Nastran fields. When the first group of an entity holds it with a negative tag,
as in `Physical Surface(4) = {-1};`, its Nastran and Medit elements are written
with the opposite orientation.

## Save from a GEO file

`Save "name.ext";` and `Print "name.ext";` write the model of the running
script with the same writers and the options the script has set, so
`Mesh.SaveAll`, `Mesh.Binary` and `Mesh.ScalingFactor` apply as above.
A relative name is resolved against the script. A versioned extension such as
`.msh2` also sets `Mesh.MshFileVersion` for later `.msh` files, as in Gmsh.

The statistics view in a `.pos` file holds the elementary entity tag of each
element. `Print.PostElement`, `Print.PostSICN`, `Print.PostSIGE`,
`Print.PostGamma` and `Print.PostDisto` add the element number and quality
measures; `Print.PostElementary = 0` removes the entity tag.

`Save View[i] "name.ext";` exports a post-processing view instead: parsed text
for `.pos`, an MSH file for `.msh`, the surface elements for `.stl`
and one row per element and step for `.txt` and any other extension.

## Choose an MSH version

`.msh` uses `Mesh.MshFileVersion` (default 4.1). A versioned extension
overrides this option for one write.

| Version | Forced by | Numbering and groups |
| --- | --- | --- |
| 4.1 | `.msh4`, `.msh41` | Preserves public node and element tags, explicit physical group zero and unused nodes on selected entities. Supports partition and ghost records. |
| 2.2 | `.msh2`, `.msh22` | Writes only referenced nodes, with dense node and element numbering by default. An element has one record for each group of its entity, with its nodes reversed where the group holds the entity reversed. Zero denotes no group. `Mesh.SaveAll = 1` writes each element once, without a group, and keeps the physical names. |
| 4.0, 3, 1 | `.msh40`, `.msh3`, `.msh1` | For older programs: the content of 4.1 (4.0 and 3) or 2.2 (1) in the older layout. MSH 1 is text and has no names of groups. |

For MSH 2.2, `API.option("Mesh.PreserveNumberingMsh2", 1)` keeps the stored
node and element tags, which must fit in a positive signed 32-bit integer.
For ordinary elements, the copies for different group memberships share the
original element tag. Special element blocks use only the first group. Prefer
MSH 4.1 to preserve element data or multiple physical memberships.

If selection would omit a node in a retained periodic pair or a node or
element referenced by a data section, export fails. Try `Mesh.SaveAll = 1`
and MSH 4.1. Declared periodic curves and surfaces need mesh links before
export.

MSH 2.2 has no partition entities. In such a file each element of a
partitioned mesh names its partition and the partitions with a ghost copy of
it. The generated interface cells are left out, and the export logs a
warning. With `Mesh.PartitionSplitMeshFiles = 1` a partitioned mesh is
written to [one MSH file for each partition](partitions.md).

Like Gmsh, the file holds no parametric node coordinates by default. The
command-line flag `-save_parametric` or `Mesh.SaveParametric = 1` in a GEO file
adds them for nodes on curves and surfaces.

The MSH writer validates and writes a temporary file before replacing the
destination. On a partitioned mesh, `Mesh.PartitionTopologyFile = 1` writes
`<stem>_topology.pro` separately after the mesh file.
