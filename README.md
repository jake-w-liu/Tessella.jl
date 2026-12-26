# Tessella.jl

Tessella is a Julia-native mesh generator with exact geometric predicates,
conforming boundary recovery, CAD modeling, and explicit failure diagnostics.
Production meshing runs in Julia without an external mesher or CAD executable.
Tessella requires Julia 1.12 or later. CI covers Julia 1.12 and 1.13.

Tessella follows Gmsh 4.15.2 conventions, with support varying by geometry and
operation. The [feature reference](docs/src/reference/index.md) describes supported
contexts and limits. Algorithms can differ in element numbering and connectivity.

[Stable manual](https://jake-w-liu.github.io/Tessella.jl/stable/) ·
[Development manual](https://jake-w-liu.github.io/Tessella.jl/dev/) ·
[CI and coverage reports](https://github.com/jake-w-liu/Tessella.jl/actions/workflows/ci.yml) ·
[Gmsh benchmark and reproducible results](benchmark/README.md)

## Install

Tessella is in Julia's General registry:

```julia
using Pkg
Pkg.add("Tessella")
```

The installation compiles the package and a set of common meshing calls. On a
desktop PC this took 16 minutes and up to 14 GB of memory. Later sessions load
in about four seconds and make their first mesh in a tenth of a second.

If your computer has less memory, switch the meshing calls off before you
install. Write these lines to a file `LocalPreferences.toml` beside the
`Project.toml` of your environment:

```toml
[Tessella]
precompile_workload = false
```

The installation then takes about a minute and 1 GB, but the first mesh of each
session takes four to five minutes and 4 GB. For the development version use
`Pkg.add(url="https://github.com/jake-w-liu/Tessella.jl")`.

## Generate a mesh

```julia
using Tessella

const A = Tessella.API
A.initialize()
try
    A.model.occ.add_box(0, 0, 0, 1, 1, 1)
    A.model.occ.synchronize()
    A.mesh.generate(3)
    A.write("box.msh")
finally
    A.finalize()
end
```

The model, mesh, option, field, view, and plugin APIs follow Gmsh conventions
with Julia-style names. Native capabilities include 2-D/3-D meshing,
structured grids, recombination, high-order elements, size fields, periodic
and embedded constraints, partitions, and STEP/IGES import. For closed
solids with planar faces and straight edges, use [STEP export](docs/src/reference/model_export.md)
to share the geometry before meshing. Unsupported
contexts return explicit errors. See the [feature reference](docs/src/reference/index.md)
for API examples and supported domains.

## Choose a meshing workflow

- Refine or coarsen a triangular or tetrahedral mesh around an interface
  with [GEO `AdaptMesh`](docs/src/reference/cli_controls.md#adapting-a-mesh-in-geo).
- Preserve embedded curves and points while
  [recombining a curved face](docs/src/reference/occ_surface_recombination.md).
- Build a [round wire along a polyline](docs/src/reference/cli_controls.md#round-tubes-from-a-polyline)
  with hemispherical ends and shared edges at each bend.
- Use [advancing-front generation](docs/src/reference/frontal_volume.md)
  or [metric adaptation](docs/src/reference/metric_volume.md) for volumes
  bounded by triangles. Both algorithms run in Julia.
- Load HDF5.jl for [MED and CGNS exchange](docs/src/reference/hierarchical_meshes.md).
  The default mesher needs neither HDF5 nor a native mesh format library.

See the [0.3 release guide](docs/src/release.md) for compatibility details.

## Use a mesh in Gridap

With the optional Gridap package loaded, `gridap_model` reads a mesh directly
into a Gridap discrete model. This path requires neither GridapGmsh nor a
Gmsh installation. It also accepts a Tessella `Mesh` or `MixedMesh`.

```julia
using Tessella, Gridap

model = gridap_model("box.msh")
space = TestFESpace(model, ReferenceFE(nedelec, Float64, 0); conformity=:Hcurl)
```

Use complete Lagrange simplices and one order for all top-dimensional cells.
The importer carries physical groups into Gridap, orders curved edge nodes
with their corners, and checks periodic edge and face identifications.
For a solver that applies its own Bloch phase, pass `identify_periodic=false`
to keep the two sides separate.
See the [Gridap example](docs/src/index.md#use-a-mesh-in-gridap).

## Command line

With Tessella 0.2 or later in your active Julia environment, run

```sh
julia -m Tessella -3 file.geo -o mesh.msh
```

To install a standalone command, run `using Pkg; Pkg.Apps.add("Tessella")`
in Julia and add the Julia depot's `bin` directory (usually `~/.julia/bin`)
to your `PATH`. Then use `tessella -3 file.geo -o mesh.msh`.

Native `.geo` execution supports modeling, sizing, physical groups, meshing,
and post-processing. The CLI accepts `-1`, `-2`, `-3`, `-format msh2|msh4`,
`-bin`, `-order`, and other [documented controls](docs/src/reference/cli_controls.md).
The MSH catalog covers orders 1–10 for lines, triangles, quadrangles and
tetrahedra, and 1–9 for hexahedra, prisms and pyramids. Curved node
placement also depends on the geometry. Use `-help` for usage or
`file.msh -check` to check mesh structure and duplicate cells.

## Test and contribute

```sh
julia --project=. --startup-file=no --check-bounds=yes -e 'using Pkg; Pkg.test()'
```

The default tests use small real fixtures and analytic/topological checks.
They select minimal compilation automatically and need no external mesher.
Optimized compiler checks and extended campaigns are described in
[test/README.md](test/README.md). See the
[contribution guide](docs/src/contributing.md) for development and documentation commands.

Jake Liu maintains Tessella. AI tools including Codex, OpenCode and Devin
contributed to the meshing algorithms, geometry and file format support,
compatibility APIs, tests and documentation.

## License

Tessella is distributed under [GPL-3.0-or-later](LICENSE) because it includes
source adaptations from Gmsh, OCCT, and libstdc++. Independently authored
Tessella material retains its MIT grant when used separately. See the
[license and provenance inventory](LICENSES/README.md) for component terms.
