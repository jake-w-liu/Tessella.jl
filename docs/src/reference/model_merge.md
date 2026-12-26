# Merge a file into the current model

`Tessella.API.merge(filename)` uses the [input formats](model_import.md)
supported by `API.open` and returns `nothing`. It keeps the current model,
its name, its associated filename and existing view bindings. A model without
a name takes both names from the file. GEO `SetName` can change the model
name. Other models remain available.

```julia
using Tessella: API
API.initialize()
try
    API.open("part.msh")
    API.merge("results.pos")  # Adds list views without replacing the mesh.
    tags = API.view.get_tags()
finally
    API.finalize()
end
```

## Mesh tags and data

The merge combines the cached mesh with nodes and elements added through
the API, including classified unused nodes. The input format determines
how Tessella handles incoming tags.

- **MSH** keeps file node and element tags. A tag already used by another
  node or element of the same kind causes the merge to fail. Use disjoint
  tag ranges when combining independently numbered meshes. Incompatible
  partition counts or conflicting partition parents and memberships also
  cause an error.
- **Other mesh formats**, including [MED and CGNS](hierarchical_meshes.md),
  offset incoming node and element labels by the current tag maxima.
  This offset does not give every entity or physical group a new tag.
  Enable `Mesh.MedImportGroupsOfNodes` to import MED node groups as point
  elements. STL, OFF, OBJ, PLY and PLY2 files add one discrete surface,
  tagged one past the largest surface tag of the model as in Gmsh. STL
  welds its incoming facets on that surface.
- **MSH data sections** add views for incoming data only. Existing data
  sections and views are retained without creating duplicate views.
  [POS files](session_pos_import.md) add list views only.

Set `API.option("Mesh.IgnorePeriodicity", 0)` before merging to include
MSH 2.2 periodic links. MSH 4.1 retains supported periodic links and
partition and ghost records. With `Geometry.MatchGeomAndMesh = 1` and
existing entities, the MSH reader replaces the mesh on matched entities.
Matching requires unpartitioned MSH input.

If a view cannot find a node added through the API after an earlier import,
call `API.mesh.rebuild_node_cache(false)` before writing the view.

## Geometry and scripts

STEP, IGES, BREP and XAO imports add native CAD entities and synchronize
them while keeping the current mesh and fields. XAO can add members to
an existing physical group.

A GEO script can use the current entities, mesh, fields, options and GEO
variables, including lists, strings and macros from earlier scripts.
Allocators such as `newp` account for existing tags. Merging a mesh
also preserves this namespace, including during geometric matching.
Opening a new file resets it.

GEO can change the current model explicitly, including through
`Delete Meshes` and `Delete Model`. Geometry-only periodic declarations
can precede meshing. A script that changes retained data sections while
adding new ones fails if the importer cannot identify the new sections.

Parsing, tag checks and view preparation finish before the merge changes
the current model. If preparation fails, the model, fields, options and
views stay unchanged. External effects of GEO commands such as `Save`
or `System` cannot be rolled back.
