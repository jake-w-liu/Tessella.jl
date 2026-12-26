# CLI controls

See [MED and CGNS exchange](hierarchical_meshes.md) for the optional
HDF5.jl setup used with `-format med` and `-format cgns`.

## Running Tessella

From a Julia environment with Tessella 0.2 or later, use the module entry
point. In a source checkout, add `--project=.` before `-m`.

```sh
julia -m Tessella --version
julia -m Tessella -3 file.geo -o mesh.msh -format msh2 -nopopup
```

To use four threads for eligible meshing operations, start Julia with
four threads and request them in the CLI.

```sh
julia --threads=4 -m Tessella -nt 4 -3 file.geo -o mesh.msh
```

`-nt` sets `General.NumThreads` for this run. A GEO script can limit the
worker count separately for each dimension with `Mesh.MaxNumThreads1D`,
`Mesh.MaxNumThreads2D` and `Mesh.MaxNumThreads3D`. When you call
`Tessella.CLI.main` from Julia, these settings stay local to the CLI run.

To install a `tessella` command with [Pkg Apps](https://pkgdocs.julialang.org/v1/apps/),
run the following in Julia.

```julia
using Pkg
Pkg.Apps.add("Tessella")
```

For a local checkout, use `Pkg.Apps.develop(path=pwd())` from the repository
root to run the command directly from the working tree.

Add the `bin` directory of your first Julia depot to `PATH`. Run
`joinpath(first(DEPOT_PATH), "bin")` in Julia to find it. The command
accepts the same arguments as the module.

```sh
tessella --version
tessella -3 file.geo -o mesh.msh -format msh2 -nopopup
```

Both commands return exit status zero on success. A failed run reports a
diagnostic on standard error and returns a nonzero status. Inside Julia,
`Tessella.CLI.main(args)` returns the output path or informational text
on success and raises an exception on failure.

## Geometry output

Run `tessella part.geo -0` to write `part.geo_unrolled`. The geometry can also
be saved as [STEP, BREP or XAO](model_export.md) without generating a mesh.

```sh
tessella part.geo -0 -o part.step
tessella part.geo -0 -format stp
tessella part.geo -0 -format brep
tessella part.geo -0 -format xao
```

The last three commands write `part.stp`, `part.brep` and `part.xao`.
BREP and XAO require OpenCASCADE geometry.
Inside a GEO file, `Save "part.step";`
writes the current geometry relative to the script. STEP coordinates are in
millimetres. Only XAO files have physical groups.

## Mesh generation

`tessella file.geo -1|-2|-3` generates a mesh. Use `-o output.msh`,
`-format msh2|msh4` and `-bin` to choose its destination and MSH encoding.
`-vmsh 2` and output names such as `part.msh3` select the version too.
If `-o` or `-format` occurs more than once, the last value wins. A script that
assigns `Mesh.MshFileVersion` or `Mesh.Binary` overrides these flags. Files
after the first input are merged into it. The CLI
rejects an output path that aliases its input. With no batch action, the
CLI executes the script and returns its input path. To choose an output
format, request generation or another action that writes a file. For
example, `tessella file.msh -save -format msh2 -o copy.msh` converts an
existing mesh without regenerating it.

An explicit `-format` overrides the output suffix. For example,
`tessella file.msh -part 2 -savePartTopology -format msh4 -o result.dat`
writes an MSH 4.1 mesh to `result.dat` and the partition groups to
`result_topology.pro`.

| Flag | Meaning | Accepted values |
| --- | --- | --- |
| `-clscale` | Mesh size factor after bounds | Finite, positive |
| `-clmin` | Minimum mesh size | Finite, nonnegative |
| `-clmax` | Maximum mesh size | Finite, positive, at least the minimum |
| `-order` | Generated element order | Integer 1–10; generated family support applies |

`-setnumber name value` and `-setstring name value` set an option, a variable
of the script or, if the name has a slash, an ONELAB parameter:
`-setnumber Parameters/Height 2` sets the `h` of
`DefineConstant[ h = {1, Name "Parameters/Height"} ];`.

Command-line values are set before the input is read, as in Gmsh 4.15.2.
A later script assignment, or an alias of it, overrides them. The MSH
catalog includes orders 1–10 for lines, triangles, quadrangles and
tetrahedra and 1–9 for hexahedra, prisms and pyramids. Generation can
still reject an unsupported placement of curved nodes.

`-help`/`--help` prints and returns usage; `-version`/`--version` prints and
returns the package version. Use an informational flag alone, without a file.
Numeric values, duplicates and incompatible bounds are checked before parsing
the input or replacing output.

Flag meanings follow the [Gmsh command-line manual](https://gmsh.info/doc/texinfo/gmsh.html#Gmsh-command_002dline-interface).

## Choosing a volume algorithm

For an unstructured volume, select a method with `-algo` or assign
`Mesh.Algorithm3D` in the GEO file. Tessella runs these methods in Julia.

| CLI value | GEO value | Behavior |
| --- | --- | --- |
| `del3d` | `1` | Generate a Delaunay mesh and refine it using the size field. This is the default. |
| `initial3d` | `3` | Stop after the initial conforming fill. |
| `front3d`, `netgen` | `4` | [Advance a triangular front](frontal_volume.md) into a conforming tetrahedral mesh. |
| `mmg3d` | `7` | [Adapt tetrahedra to a metric](metric_volume.md) while holding the surface mesh fixed. |
| `rtree3d` | `9` | Use Delaunay refinement with optional 3D recombination. |
| `hxt` | `10` | Mesh regions connected by shared surfaces together using HXT. The boundary must be triangulated. |

The advancing-front generator runs in Julia and can produce different
connectivity from Netgen. The native Netgen optimizer operates on an
existing mesh. The metric remesher also runs in Julia and can produce
different meshes from MMG3D.

For `rtree3d`, Tessella builds the same initial tetrahedral mesh as
`del3d`. Use `Recombine Volume{tag};` or `Mesh.Recombine3DAll = 1;` to
combine compatible tetrahedra into hexahedra. Gmsh's experimental
`Filler3D` point placement and post-combination relocation are absent,
so node and cell counts can differ.

Set `Mesh.MaxIterDelaunay3D` in GEO to limit Delaunay refinement after
the initial fill. A positive value counts insertion attempts, including
rejected candidates. Tessella keeps the mesh when it reaches the limit
and continues with the configured smoothing and optimization. The default
value of `0` leaves the number of attempts unrestricted.

### Adapting a mesh in GEO

The CLI flag `-4` adapts tetrahedral regions using the active size field.
It leaves a surface-only mesh unchanged. To adapt triangles, use the
`AdaptMesh` statement in a GEO script.

`AdaptMesh` accepts a list of techniques, signed scalar `Levelset` tags,
one parameter list per tag, and `{iterations, meshAll}`. For example, on a
unit square meshed with triangles, the following statement requests edges
as short as 0.05 across the line `x = 0.5`. The target size grows to 0.25
at a distance of 0.2 from the line.

```geo
Mesh 2;
Levelset Plane(1) = {1, 0, 0, -0.5};
AdaptMesh {1} {1} {{0.2, 0.05, 0.25}} {2, 0};
```

The supported signed functions are `Plane`, `Sphere` and `MathEval`.
For example, `Levelset Sphere(2) = {{0.5, 0.5, 0}, 0.3};` uses signed
distance to the sphere and `Levelset MathEval(3) = "x*x + 2*y*y";`
defines a scalar for Hessian adaptation. MathEval derivatives use centered
differences, so the expression must be finite in a neighborhood of the mesh.
When combining techniques, Tessella intersects the metrics at each sample.

| Technique | First parameter | Metric |
| --- | --- | --- |
| 1 | Interface width | Coupez interpolation of size in the normal direction |
| 2 | Positive target element count | Absolute Hessian scaled by integrated metric area or volume |
| 3 | Interface width | Frey curvature correction to the normal metric |
| 4 | Positive-side width | Interpolated normal metric and curvature in principal tangent directions |
| 5 | Positive-side width | Normal size growth using `log(Mesh.SmoothRatio)` and tangential curvature |
| 6 | Positive-side width | Isotropic linear size interpolation |

Parameters two and three are positive minimum and maximum sizes.
If omitted, set `Mesh.MeshSizeMin` and `Mesh.MeshSizeMax` to positive
values before adapting. Techniques 3–5 accept a fourth parameter for
elements per circle (default 15). Techniques 4–6 accept a fifth parameter
for the opposite width, which defaults to the first width. Technique 6
ignores the circle count. The target count in technique 2 sets the scale
before size limits and conformity constraints, so actual counts can differ.

With `meshAll = 0`, Tessella adapts coplanar triangles and tetrahedra by
splitting long edges and collapsing short interior edges. The planar pass
also flips edges that raise the worst metric quality of their two
triangles, so a narrow stretched band does not fill with needles. Because
bisection overshoots, it then collapses edges shorter than 1/√2 in the
metric wherever every new edge stays within the target. Existing boundary
nodes and surviving vertices keep their positions, so a planar result has
more triangles than a remeshing that moves vertices. The
volume pass swaps poor-quality tetrahedra but has no metric swaps, so it
approaches a stretched band with many small tetrahedra and can leave edges
above the target with a warning. Use `meshAll = 1` for such a band in a
volume. Splitting subdivides coincident lower-dimensional cells.
Coarsening preserves boundary nodes, embedded points and material interfaces.
These native operations preserve entity ownership and physical groups.
They use straight edges and do not reproduce BAMG or MMG connectivity.
On repeated adaptation, surviving nodes and unchanged elements retain
their tags. New tags start above the previous maximum for each kind.

A nonzero `meshAll` regenerates every dimension from the CAD model, as in
Gmsh. Each pass builds the metric again, so a technique 2 target is scaled
by the current mesh. It installs the metric as the only background field and meshes curves, surfaces and volumes with
algorithm 7, an integration precision of 1e-4 and no point sizes. The
loop stops after `iterations` passes, or after more than three passes once
the element count changes by less than one percent. The previous options
are then restored and tags are numbered afresh. Unlike Gmsh, which deletes
every `Field` after `AdaptMesh`, Tessella keeps them. Gmsh meshes such a volume
with MMG, so compare sizes and counts of tetrahedra, not connectivity. Discrete entities have no CAD to regenerate from, so use
`meshAll = 0` for them. If a pass fails, the previous mesh, its tags and
the options are restored.

For existing Tessella scripts, `AdaptMesh {1} {} {{}} {2, 0};` retains
the background sizing field. A single `Field` tag with optional
`{minimum, maximum}` bounds also works if no `Levelset` has that tag.

## Round tubes from a polyline

Build a solid wire with one full cylinder per straight segment and one
full sphere at each vertex, including both ends. Give all primitives the
same radius and fuse them in a single operation. For example, this wire
turns through 90 degrees and has hemispherical ends.

```geo
SetFactory("OpenCASCADE");
Mesh.MeshSizeMax = 0.2;
Mesh.MeshSizeMin = 0.025;
Cylinder(1) = {0,0,0, 1,0,0, 0.1};
Cylinder(2) = {1,0,0, 0,1,0, 0.1};
Sphere(3) = {0,0,0, 0.1};
Sphere(4) = {1,0,0, 0.1};
Sphere(5) = {1,1,0, 0.1};
wire[] = BooleanUnion{ Volume{1}; Delete; }{ Volume{2,3,4,5}; Delete; };
Physical Volume("wire",1) = {wire[]};
```

Tessella constructs the exposed spherical patch at each bend and shares
the inner elliptical edge between the two cylindrical faces. The same
construction works with `model.occ.fuse` and with bends in different planes.
The centreline must be an open chain. Each turn through angle `a` uses
`radius * tan(a/2)` of each incident segment, so the two turns at a
segment's ends must fit within its length. The construction also checks
separation from remote parts of the path. Branches, closed paths,
reversals and self-contact fall outside this construction and can fail
in the general Boolean kernel. The 62-operand Boolean limit allows up to
30 straight segments with all 31 spheres in a single sweep.

## Splitting solids and sheets in GEO

For an axis-aligned assembly, `BooleanFragments` can split a line at a
material interface while keeping both sides conforming. For example, the
following unit cube has a shared midplane and a line through its centre.

```geo
SetFactory("OpenCASCADE");
Box(1) = {0,0,0,1,1,1};
Rectangle(7) = {0,0,0.5,1,1};
Point(50) = {0.5,0.5,0};
Point(51) = {0.5,0.5,1};
Line(55) = {50,51};
BooleanFragments{ Volume{1}; Delete; }{
    Surface{7}; Curve{55}; Point{50,51}; Delete;
}
parts[] = Volume In BoundingBox{-0.01,-0.01,-0.01,1.01,1.01,1.01};
wall[] = Surface In BoundingBox{-0.01,-0.01,0.49,1.01,1.01,0.51};
probe[] = Curve In BoundingBox{0.49,0.49,-0.01,0.51,0.51,1.01};
Physical Volume("air",11) = {parts[]};
Physical Surface("wall",12) = {wall[]};
Physical Curve("probe",13) = {probe[]};
Mesh 3;
```

Use the standalone statement with all solids in the first operand. Supply
points or axis-aligned lines in the second operand, optionally with
axis-aligned sheets. Set `Delete` on each nonempty operand. A single list
of volumes, curves and points followed by an empty `{}` tool block uses
the CAD kernel. Apply groups, mesh controls
and periodicity afterwards. Tessella
constructs new elementary entities and may divide a planar face into several
rectangles. Select by position and use physical groups when passing the mesh
to a solver. A selected group can contain more than one elementary face.

This path requires closed orthogonal shells in an unmeshed model. It limits
the partition to 256 intervals per axis, 100,000 coordinate cells and 512
tool curves, with an additional work limit based on the number of entities.
For a diagonal feed or a captured result, the same preflight checks run
before the CAD kernel splits the geometry. This example embeds a diagonal
line and imprints its two endpoints on opposite faces.

```geo
SetFactory("OpenCASCADE");
Box(1) = {0,0,0,1,1,1};
Point(50) = {0.2,0.2,0};
Point(51) = {0.8,0.7,1};
Line(55) = {50,51};
parts() = BooleanFragments{Volume{1}; Delete;}{Curve{55}; Point{50,51}; Delete;};
```

The list contains one tag per distinct dimension and entity, in traversal
order. A tag can occur in different dimensions. Gmsh can also repeat visits
to the same entity. Use the session API when the dimension or the origin of
each piece matters.

`API.model.occ.fragment` accepts point and curve operands alongside faces
and solids. The second return value maps each input, objects first and
tools second, to its surviving entities. A crossing can split a curve into
several pieces. A line between boundary points can split a planar face.
When a volume contains an embedded line, query the line boundary for its
endpoints. Fresh entity numbering and wire start positions may differ
from Gmsh.

GEO also accepts points and curves on either side of a fragment. For
example, two crossing lines produce four edges sharing a single vertex.
Mixed operations with points or curves require automatic result numbering
and removal of both operand sets. Overlapping curves, closed cuts inside
a face and cuts through a nonplanar face are unsupported. A rejected
operation preserves the original geometry. In GEO, the diagnostic gives
the reason before
`Could not apply boolean operator`.

## Protecting input files

Use different paths for input files, output, `-log` and `-statreport`.
The CLI checks aliases before opening a log or writing statistics.
This includes both CELUM files (`_f` and `_s`), the numbered mesh files
requested by `-part_split` and the `_topology.pro` file requested by
`-savePartTopology`. Unrolled geometry reserves `<output>.xao` for
OpenCASCADE shapes. For MSH output from a GEO script, keep log and statistics
paths clear of `<stem>_topology.pro` and `<stem>_<part>.msh` even when
partition flags are absent. The script can enable these files after logging
starts. A `-part` count greater than one limits the reserved part numbers
to that count. The CLI checks the actual partition paths again before export.
A repeated `-o` selects the last destination. A GEO script can still
write files itself through commands such as `Save`.

## Checking a mesh

`file.msh -check` reads MSH2.2/4.1 ASCII or binary and returns the input path
without generating or writing a mesh. It checks finite coordinates, connectivity,
positive unique stored UIDs, aligned ownership/periodic/partition/data metadata,
and duplicate cells. Missing references and repeated cells raise errors.
This mode rejects generation, sizing and output flags. It checks structure;
this mode does not certify curved Jacobians or reproduce Gmsh diagnostic ordering.
