# Checking boundary incidence during partitioning

The `strict_brep=true` keyword on `Tessella.API.mesh.partition` selects
the partitioner that validates a discrete boundary representation (BRep).
It checks the declared entities against their cells and preserves shared
boundaries. This path also handles ghost cells and supported higher-order
meshes.

## Tetrahedra with a triangular boundary

For a classified region of linear tetrahedra, each exterior triangle must
match an outward tetrahedron facet. The original triangle and tetrahedron
tags, connectivity, parent entities and physical groups stay with the
corresponding partition children. Adjacent regions list their common
interface with opposite signs.

If an existing surface already supplies an interface triangle, its child
can carry both partition memberships with one cell. The default
Gmsh-compatible construction can create an additional interface entity
along the existing boundary. Choose the strict path when the application
needs a single shared cell.

An interface can form a closed seam on one surface or [cross several
surfaces](partitioned_open_seams.md). For boundaries with explicit curves,
points, junctions or higher-order elements, see [declared
topology](partitioned_declared_brep.md).

## Reading the result

Use `API.model.get_parent` and `API.model.get_partitions` to look up an
entity's origin and membership. Use `API.model.get_boundary` with orientation
enabled to recover the signs. `API.mesh.unpartition()` removes the generated
interface and ghost entities and returns surviving cells to their original
parents. MSH4 carries the signed boundary records and partition metadata
through export and import.
