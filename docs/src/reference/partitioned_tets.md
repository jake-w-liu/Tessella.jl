# Partitioning a tetrahedral mesh

After generating or opening a mesh, call `Tessella.API.mesh.partition(2)` to
divide it into two parts. For a prescribed split, supply one partition number
for every element tag, including boundary elements.

```julia
A = Tessella.API
A.mesh.partition(2, element_tags, partition_numbers)
A.write("parts.msh")
A.mesh.unpartition()
```

`Mesh.PartitionCreateTopology` defaults to 1. With the default settings,
Tessella follows Gmsh's partition construction for classified meshes of any
element type and order. It creates partition children and connects them
through interfaces. Set the option to 0 to omit the interfaces while
retaining ownership in MSH4.

## Preserving declared boundaries

Use `A.mesh.partition(2, element_tags, partition_numbers; strict_brep=true)`
for an incidence check on a discrete surface or volume mesh. The check
compares the declared boundary to the actual cells before replacing the
mesh. Use a complete assignment and make sure each part owns a cell of
the top dimension. The [boundary representation guide](partitioned_brep.md)
describes shared surfaces and the treatment of coincident cells.

## Ghost cells and export

`Mesh.PartitionCreateGhostCells` defaults to 0. Set it to 1 to query
neighboring cells through ghost entities. The owned mesh holds a single
copy of each material cell. Ghost records reference the same element tags.

Choose MSH4 for partition entities, parents and ghost records. MSH2 files
store the owner and negative ghost destinations in each element's tags. They
omit generated interface cells. Use `API.open` to import MSH2 partition tags
into a session.

`Mesh.PartitionSplitMeshFiles = 1`, or the CLI's `-part_split` option, writes
`<name>_1.msh`, `<name>_2.msh` and so on: one file for each partition. MSH4
files include the shared interfaces when topology is enabled. MSH2 files hold
the elements that the partition owns. A node has the same number in all of
them, and no two elements share a number.
