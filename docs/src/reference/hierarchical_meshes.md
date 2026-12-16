# MED and CGNS exchange

Install HDF5.jl in the same environment as Tessella. Tessella implements
the mesh layouts and node permutations in Julia. HDF5.jl supplies the
container library. No MED, CGNS or Gmsh installation is required.

```julia
using Pkg
Pkg.add(["Tessella", "HDF5"])
```

## Convert a mesh

```julia
using Tessella, HDF5

mesh = read_mixed_msh("box.msh")
Tessella.IO.write_med("box.med", mesh)
back = Tessella.IO.read_med("box.med")
@assert validate(back).ok
Tessella.IO.write_cgns("box.cgns", back)
@assert validate(Tessella.IO.read_cgns("box.cgns")).ok
```

The readers return a `MixedMesh`. Writers accept a `Mesh` or `MixedMesh`
and stage the new file beside its destination. [Open](model_import.md),
[merge](model_merge.md) and [write](model_export.md) also support these
formats. For a session export, set `Mesh.SaveAll` to 1 to include cells
outside physical groups. GEO scripts can use `Merge` and `Save`.

To enable these formats on the command line, start Julia in the same
environment and load HDF5 before calling the CLI.

```sh
julia -e 'using HDF5, Tessella; Tessella.CLI.main(ARGS)' -- box.msh -save -format med -o box.med
```

## Supported layouts

| | MED | CGNS |
| --- | --- | --- |
| Filename | `.med`, `.mmed`, `.omm` | `.cgns` |
| Container | Read MED 3 or 4, write 4.1 | HDF5 mapping with unstructured zone, writer declares 3.4 |
| Geometry | One static Cartesian mesh, nodal connectivity | One base, one zone, Cartesian coordinates, fixed-type sections with contiguous disjoint ranges |
| Cell groups | Element families, up to 80 bytes per group name | Family names and element-centered boundary groups with disjoint point ranges or lists. Export uses ASCII names of up to 32 bytes without slashes |
| Numbering | Explicit positive node and element numbers when present, signed 32-bit on export | Dense one-based indices in zone order, highest-dimensional cells first |
| MSH element types | 1–13, 15–19 | 1–18, 21, 26, 29, 36 |

The readers reconstruct discrete entities from families. A vertex shared
by multiple cells is classified on the lowest-dimensional incident entity.
Groups without a name are exported as `Physical_N` for tag `N`. Tessella
keeps numeric physical tags in extra attributes. Other applications may
renumber groups or discard those attributes. Use names to associate
materials and boundaries across applications.

`Tessella.IO.read_med` converts grouped nodes into point elements by
default. Pass `node_groups=false` to skip them. Session imports follow
the Gmsh default of skipping node groups. Set
`API.option("Mesh.MedImportGroupsOfNodes", 1)` before opening the file
to import them.

## Limits

Both writers require nonempty fixed-size blocks and referenced vertices.
They reject partition metadata, periodic links and attached data sections.
Use MSH 4.1 when those records or explicit classification must survive
conversion. Mesh exchange does not reconstruct CAD, parametric coordinates
or zone connectivity. The readers reject MED solution fields and CGNS
flow solutions. They do not translate solver-specific metadata.
