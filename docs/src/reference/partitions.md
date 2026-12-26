# Partition a mesh

After you generate or open a mesh, divide it into parts:

```julia
using Tessella
const A = Tessella.API
A.initialize()
try
    A.model.occ.add_box(0, 0, 0, 1, 1, 1)
    A.model.occ.synchronize()
    A.mesh.generate(3)
    A.mesh.partition(2)
    for (dim, tag) in A.model.get_entities(3)
        println((dim, tag), " ", A.model.get_partitions(dim, tag), " of ", A.model.get_parent(dim, tag))
    end
    A.write("parts.msh")
    A.mesh.unpartition()
finally
    A.finalize()
end
```

This works for meshes of lines, surfaces and volumes with elements of any type
and order. The parts are those of Gmsh: METIS looks for the least cut.
`Mesh.MetisAlgorithm` selects recursive bisection (1, the default) or k-way
partitioning (2), and `Mesh.MetisMaxLoadImbalance` limits how much the sizes of
the parts can differ.

For parts of your own, give a partition number for every element of the mesh,
also for points, lines and boundary faces:

```julia
A.mesh.partition(2, element_tags, partition_numbers)
```

## What the model contains afterwards

Each entity has one new entity for every part it belongs to. The elements move
there and keep their tags. `API.model.get_partitions` gives the parts of an
entity and `API.model.get_parent` the entity it comes from. The original
entities stay in the model without elements until `API.mesh.unpartition()`
gives them back.

Where two parts meet there are new surfaces, curves and points with elements of
their own. They belong to all parts beside them. In the boundaries of two volumes,
`API.model.get_boundary([(3, tag)], false, true)`, the surface between them has opposite
signs. Set
`Mesh.PartitionCreateTopology` to 0 to leave these interfaces out.

With `Mesh.PartitionCreateGhostCells = 1`, set before the call, each part also
lists the elements of its neighbours that touch it.
`API.mesh.get_ghost_elements(dim, tag)` reads them from the entities of type
`"Ghost volume"` (or curve or surface). A ghost element has the tag of the
element it stands for.

## Files

| Format | What it keeps |
| --- | --- |
| MSH 4.1 | The parts, their parents, the interfaces and the ghost elements |
| MSH 2.2 | The partition of each element, and the parts in which it is a ghost. The elements of the interfaces are left out, with a warning |

`API.open` restores the parts from both. MSH 1, 3 and 4.0 files lose them.

`Mesh.PartitionSplitMeshFiles = 1`, or the flag `-part_split` of the command
line, writes `<name>_1.msh`, `<name>_2.msh` and so on: one file for each part. A
node has the same number in all of them, and no two elements share a number.
MSH 4.1 files include the interfaces, MSH 2.2 files only the elements that the part owns.

## One element where a boundary is an interface

If a surface of the model lies between two parts, for example the common face
of two volumes, Gmsh and Tessella add a second surface with the same triangles
as the interface. Some solvers need a single element there. Use

```julia
A.mesh.partition(2, element_tags, partition_numbers; strict_brep=true)
```

Then the surface of the model is the interface and belongs to both parts. This
method compares the boundary of every entity with its elements first. If an element is
missing there, or if the sign of a curve or surface does not fit, it throws an error and
leaves the mesh as it was. It works on a mesh that was generated in the session. Meshes of
OpenCASCADE models that were read from a file are refused, because the signs in the file
follow the surfaces and not the elements. Second-order elements without face
nodes (`Mesh.SecondOrderIncomplete`) are refused, too.
