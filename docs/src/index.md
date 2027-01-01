# Tessella.jl

Tessella generates meshes in Julia, with exact geometric predicates, CAD
modeling, size fields, and boundary recovery. Production meshing requires no
external mesher or CAD executable. Tessella requires Julia 1.13 or later. CI tests
the latest stable Julia 1.x release on Linux, Windows, and macOS.

The [0.3 release guide](release.md) covers adaptive sizing, curved
quadrangles, tetrahedron generation, mesh exchange and changes affecting
existing scripts.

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

## Generate a volume mesh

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

The session API follows Gmsh conventions with Julia-style names. The
[feature reference](reference/index.md) describes supported geometry, fields,
constraints, formats, and post-processing. The API pages publish docstrings
for the top-level functions and all submodules, including internal helpers.
Support varies by geometry and operation. Check the limits for your
geometry before relying on a particular algorithm or file format.

`Tessella.API` is one process-global session, like Gmsh's. Do not run
independent sessions in several tasks at once. A task that called
`initialize()` gets an `ArgumentError` once another task resets or
finalizes that session; tasks that did not call it use the open session.
For concurrent meshing, mesh separate `GeoModel` objects or use separate
processes. CLI commands that need their own session, such as `-part` or
`-refine`, refuse to run while an API session is open in the process.

## Use a mesh in Gridap

Install Gridap alongside Tessella to enable [`gridap_model`](@ref).
The conversion runs in the calling Julia process, without a Gmsh library
or GridapGmsh. It leaves the active Tessella session untouched.

```julia
using Tessella, Gridap

model = gridap_model("box.msh")
element = ReferenceFE(nedelec, Float64, 0)
space = TestFESpace(model, element; conformity=:Hcurl)
```

Pass an MSH 2.2 or 4.1 file, a `Mesh`, or a `MixedMesh`. The top-dimensional
elements must use a single complete Lagrange simplex type, such as linear
or quadratic tetrahedra. The importer sorts the corner vertices and applies
the corresponding permutation to high-order nodes for conforming edge spaces.
Physical group names become Gridap tags. Equal numeric IDs in different
dimensions can refer to different groups. Equal names share a Gridap tag.
A shared name is ordered by its first physical number in the highest
dimension where it occurs, so a new surface group cannot reorder materials. A cell written once per physical group
in MSH 2.2 occupies one cell in the model.

Neighboring curved cells must share interpolation nodes on their common
edges and faces. A linear boundary element can label a curved face by its
corner nodes. A higher-order boundary element must match the cell order
and share its nodes.

For a conducting wall, use `dirichlet_tags="wall"` when constructing the
space. Unmarked edges and vertices inherit the tags common to their incident
marked surfaces. For example, adding a patch tag to part of a wall preserves
the wall condition along the patch boundary. Surface tags take priority
over inherited volume tags. Explicit curve and point groups take
precedence. Label the intersections of distinct walls explicitly if the
boundary condition must constrain those edges too.

Periodic meshes retain physical coordinates on each side. Gridap identifies
each edge and face by its corner vertices. If identifying opposite sides
would collapse a cell or merge unrelated edges or faces, the importer
rejects the mesh. For example, pairing the three edges of a triangle leaves
its face interior independent. Declare a periodic surface map to identify
the whole face, or refine the mesh to keep distinct faces distinguishable.
Convert a global mesh before partitioning it.

For a Bloch or Floquet solve, use
`gridap_model("cell.msh"; identify_periodic=false)`. This preserves separate
facets and degrees of freedom on both sides so the solver can pair the
master and slave tags and apply a phase shift. The importer checks the
geometry against any supplied affine map in either mode.

## Use Gmsh's Julia names

`Tessella.gmsh` exposes supported operations under the Gmsh 4.15.2 module
paths. It shares the `Tessella.API` session and runs entirely in Julia.
Using the module does not install or load Gmsh.

```julia
using Tessella: gmsh

gmsh.initialize()
try
    gmsh.model.add("line")
    geo = gmsh.model.geo
    a = geo.addPoint(0, 0, 0, 0.25)
    b = geo.addPoint(1, 0, 0, 0.25)
    geo.addLine(a, b)
    geo.synchronize()
    gmsh.model.mesh.generate(1)
    node_tags, coordinates, parameters = gmsh.model.mesh.getNodes()
finally
    gmsh.finalize()
end
```

As in Gmsh, `gmsh.model.mesh.generate`, `refine`, `affineTransform` and
`embed` return `nothing`. To get a mesh directly from generation or refinement,
use `Tessella.API.mesh.generate` or `Tessella.API.mesh.refine`.

Use `gmsh.option.setNumber(name, value)` for a session option and
`gmsh.view.option.setNumber(tag, name, value)` for a single view.
`gmsh.option` also accepts a name such as `View[0].NbIso` for the first
view. View options start with Gmsh's defaults. `Min`, `Max`, their visible
counterparts and the extents `MinX` to `MaxZ` are computed from the data.
A view and its aliases share one name.
`gmsh.view.getModelData(tag, step)` returns the data type, tags, rows,
time and component count. `getHomogeneousModelData` returns the same
fields with a flat data vector and zero padding for shorter rows.

The API, `.geo` scripts and the command line know every option of
Gmsh 4.15.2 and refuse any other name. An option that changes meshes,
geometry or files in Gmsh but has no effect in Tessella prints one warning
per session when it is set to something else than its default.

After `gmsh.logger.start()`, `gmsh.logger.get()` returns the messages of the
session, including those of opened, merged and parsed scripts. Setting
`General.Terminal` to 0 keeps these messages off the terminal, but not out of
the list. A script that fails leaves this list as it was, and
`gmsh.logger.getLastError()` returns its error.

Repeated `gmsh.initialize()` calls keep an existing session. The command-line,
configuration and GUI arguments are accepted for compatibility and have no
effect. Use `Tessella.CLI.main` for command-line processing.
The one function of Gmsh's API that is missing is
`gmsh.model.occ.importShapesNativePointer`, which takes a pointer to an
OpenCASCADE C++ object. Write the shape to a BREP file and use
`importShapes` instead.

`gmsh.model.geo` continues what an opened or merged `.geo` script declared.
`geo.addGeometry` defines a sphere or a surface with parametric equations,
and `geo.addPointOnGeometry` puts points on it. Lines and splines between such
points follow it, and a surface bounded by them is a part of it.
Use `geo.addSurfaceLoop` with signed surface tags to define a shell, then
`geo.addVolume` with the exterior shell first and any cavities after it.
`geo.addPhysicalGroup` reserves a tag and makes the group name available
immediately. Call `geo.synchronize()` to publish the entities and group
memberships before meshing. The tag counters read by `geo.getMaxTag` and
set by `geo.setMaxTag` use dimensions -1 and -2 for curve and surface loops.

The OCC adapters accept positional options such as
`gmsh.model.occ.fillet([volume], [edge], [radius], false)`, which retains
the source solid. `addSurfaceFilling` lays a plate through any closed wire, as
Gmsh does. A flat wire gets a plane face, where Gmsh has a spline patch that is
larger than the face. `addBSplineFilling` and `addBezierFilling` give Gmsh's
patches of three or four curves in the styles "Stretch", "Coons" and "Curved".
`gmsh.model.occ.addTrimmedSurface(surface, [outer, hole])` uses the first
wire as the exterior and any following wires as holes. By default the
wire coordinates are surface parameters. Pass `wire3D=true` to project
spatial wires onto the surface while retaining the original curves.
`addPipe` takes curves and surfaces, also with holes; neighbours share their walls.

## Add boundary layers

Run the `BoundaryLayer` plugin on an existing mesh. For a volume mesh,
select wall surfaces and the receiving volume. For example, to grow
three layers from surface 5 into volume 1, use the following settings.

```julia
plugin = Tessella.API.plugin
plugin.set_string("BoundaryLayer", "Surfaces", "5")
plugin.set_string("BoundaryLayer", "Volumes", "1")
plugin.set_number("BoundaryLayer", "Size", 0.01)
plugin.set_number("BoundaryLayer", "Ratio", 1.2)
plugin.set_number("BoundaryLayer", "Thickness", 0.04)
plugin.run("BoundaryLayer")
```

The first layer has width 0.01. Each subsequent width grows by a factor
of 1.2 while the total fits within 0.04. Triangular walls generate prisms
and quadrilateral walls generate hexahedra. Select the receiving volume
explicitly for an internal wall. For a surface mesh, select `Curves` as the
walls, use `Surfaces` for the receiving faces and leave `Volumes` empty.

The plugin rebuilds high-order supports for meshes of uniform order.
Ambiguous interfaces, inverted cells, partitioned meshes, periodic links
and attached mesh data sections prevent the update. Apply the layers
before attaching field data or partitioning. The resulting prisms and
hexahedra fall outside the simplex types accepted by `gridap_model`.

## Command line

Run the module from an environment that contains Tessella 0.2 or later.

```sh
julia -m Tessella -3 file.geo -o mesh.msh
```

To get the `tessella` command, run `using Pkg; Pkg.Apps.add("Tessella")`
in Julia. See [CLI controls](reference/cli_controls.md) for installation
details and options, or run `julia -m Tessella --help`.

Jake Liu maintains Tessella. Development includes substantial AI assistance.

## License

See the [package license](https://github.com/jake-w-liu/Tessella.jl/blob/main/LICENSE)
and [third-party source notices](https://github.com/jake-w-liu/Tessella.jl/blob/main/LICENSES/README.md)
for redistribution terms.
