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

## Mesh generation

`tessella file.geo -1|-2|-3` generates a mesh. Use `-o output.msh`,
`-format msh2|msh4` and `-bin` to choose its destination and MSH encoding.
If `-o` or `-format` occurs more than once, the last value wins. The CLI
rejects an output path that aliases its input. Without a dimension flag,
the CLI executes the script and returns its input path. Output-format
flags require a dimension.

| Flag | Meaning | Accepted values |
| --- | --- | --- |
| `-clscale` | Mesh size factor after bounds | Finite, positive |
| `-clmin` | Minimum mesh size | Finite, nonnegative |
| `-clmax` | Maximum mesh size | Finite, positive, at least the minimum |
| `-order` | Generated element order | Integer 1–10; generated family support applies |

Command-line values are set before the input is read, as in Gmsh 4.15.2: a
later script assignment, or an alias of it, overrides them. Curve generation supports orders 1–10;
Surface/Volume orders retain the [supported domains](index.md).
Unsupported generated families/orders fail explicitly.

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

### Adapting a mesh in GEO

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

Tessella adapts coplanar triangles and tetrahedra by splitting long
edges and collapsing short interior edges. The volume pass also swaps
poor-quality tetrahedra. Splitting subdivides coincident lower-dimensional cells.
Coarsening preserves boundary nodes, embedded points and material interfaces.
These native operations preserve entity ownership and physical groups.
They use straight edges and do not reproduce BAMG or MMG connectivity.
On repeated adaptation, surviving nodes and unchanged elements retain
their tags. New tags start above the previous maximum for each kind.
Use `meshAll = 0`. A nonzero value emits a warning and still adapts the
current simplices, without regenerating all dimensions from CAD.

For existing Tessella scripts, `AdaptMesh {1} {} {{}} {2, 0};` retains
the background sizing field. A single `Field` tag with optional
`{minimum, maximum}` bounds also works if no `Levelset` has that tag.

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

Use the standalone statement with all solids in the first operand and
axis-aligned sheets plus points or lines in the second. Set both `Delete`
flags. Apply groups, mesh controls and periodicity afterwards. Tessella
constructs new elementary entities and may divide a planar face into several
rectangles. Select by position and use physical groups when passing the mesh
to a solver. A selected group can contain more than one elementary face.

This path requires closed orthogonal shells in an unmeshed model. It limits
the partition to 256 intervals per axis, 100,000 coordinate cells and 512
tool curves, with an additional work limit based on the number of entities.
It does not implement ordered return lists, arbitrary CAD intersections,
or the corresponding mixed point and curve operations in the session API.

## Protecting input files

Use different paths for input files, output, `-log` and `-statreport`.
The CLI checks aliases before opening a log or writing statistics.
Partition files produced by `-part_split` must also leave inputs intact.
A repeated `-o` selects the last destination. A GEO script can still
write files itself through commands such as `Save`.

## Checking a mesh

`file.msh -check` reads MSH2.2/4.1 ASCII or binary and returns the input path
without generating or writing a mesh. It checks finite coordinates, connectivity,
positive unique stored UIDs, aligned ownership/periodic/partition/data metadata,
and duplicate cells. Missing references and repeated cells raise errors.
This mode rejects generation, sizing and output flags. It checks structure;
this mode does not certify curved Jacobians or reproduce Gmsh diagnostic ordering.
