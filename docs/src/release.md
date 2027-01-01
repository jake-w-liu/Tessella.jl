# What changed in 0.3

Tessella 0.3 adds meshing algorithms and file formats to the Julia
implementation. Starting with Tessella 0.3.3, Julia 1.13 or later is required. The mesher runs
without a Gmsh, Netgen or MMG executable or library.

## Choosing a method

| If you need to… | Use | Constraint |
| --- | --- | --- |
| Export the geometry before meshing | [STEP, BREP or XAO](reference/model_export.md) via `API.write`, GEO `Save` or CLI `-0` | OpenCASCADE shapes. The built-in kernel saves volumes with planar faces and straight edges as STEP |
| Adapt a mesh to a scalar field | [GEO `AdaptMesh`](reference/cli_controls.md) | `meshAll` zero adapts existing coplanar linear triangles or linear tetrahedra. A nonzero `meshAll` regenerates every dimension from the CAD model with algorithm 7, as Gmsh does |
| Split solids with sheets, lines and points | [GEO `BooleanFragments`](reference/cli_controls.md) or `model.occ.fragment` | Set `Delete` on an operand to remove the originals. The session API returns the pieces belonging to each input |
| Sweep a round wire along a path | [GEO `BooleanUnion`](reference/cli_controls.md) or `model.occ.fuse` | Join equal-radius cylinders with spheres at the ends and bends. Make the segments long enough for the bends |
| Refine around an arc or a sphere | [Distance and Threshold](reference/distance_fields.md) | Approximation depends on the sampling density and surface triangulation |
| Preserve a point or curve inside a curved patch | [OCC surface recombination](reference/occ_surface_recombination.md) | Full-quad modes 2 and 3 require a bounded nonperiodic B-spline or Bézier chart |
| Advance a front from a triangulated boundary | [Volume algorithm 4](reference/frontal_volume.md) | Uses a conforming tetrahedral fill and scalar target sizes |
| Adapt a volume while retaining surface triangles | [Volume algorithm 7](reference/metric_volume.md) | Scalar and anisotropic metrics guide local operations on interior tetrahedra |
| Exchange a static unstructured mesh | [MED or CGNS](reference/hierarchical_meshes.md) | Load HDF5.jl. Use MSH 4.1 for periodic, partitioned or field data |

The selectors `-algo netgen` and `-algo mmg3d` choose native algorithms
4 and 7. Both were previously rejected. Existing scripts that depended
on a rejection should select their intended algorithm explicitly.
Use signed volumes, surface coverage and element quality to compare
outputs. Neither selector promises an external mesher's exact connectivity.

## Meshing

- Each kind of face has one mesher, a Julia version of Gmsh's own. Plane,
  ruled, discrete and OpenCASCADE faces take `Mesh.Algorithm` 1 (MeshAdapt),
  2, 3, 5, 6, 7 (BAMG) and 8 (frontal for quadrangles).
- A volume is always filled from the meshes of its surfaces, also by
  `mesh_model_volume` on a `GeoModel`. Primitives and Boolean results used
  to have ready-made tetrahedra that ignored the mesh sizes.
- Boundary recovery follows TetGen and can add points inside the volume.
  Volumes with pyramids and touching solids of an assembly use it too.
- `Mesh.RefineSteps`, `Mesh.SmoothRatio`, `Mesh.RandomFactor`,
  `Mesh.CheckSurfaceNormalValidity` and
  `Mesh.MeshSizeFromCurvatureIsotropic` take effect.
- `mesh.importStl` meshes the curves and faces of a CAD model within
  `Mesh.StlLinearDeflection` and `Mesh.StlAngularDeflection`. The faces share
  their nodes, which Gmsh leaves to `mesh.removeDuplicateNodes`.
- Extruded and revolved OpenCASCADE faces report the parameters, boxes and
  types of OpenCASCADE. Skew lines and tilted circles can be revolved.
- Boolean operations return tags and image maps in Gmsh's order. They take
  bodies whose faces are B-splines, as many STEP files have them, and bodies
  converted to NURBS.
- `model.occ.fillet` and `model.occ.chamfer` also take concave edges, circular
  rims, arcs, and edges that go on smoothly in one another.
- `model.occ.defeature` removes faces of every kind: holes, bosses, pockets, grooves,
  fillets and chamfers, also through an edge or on a curved face. The faces around
  them grow or shrink until they meet again. Where they cannot, it is an error.
- With `removeVolume=false`, `model.occ.fillet` and `model.occ.chamfer` share the
  faces, curves and points that do not change between the old and the new volume,
  as in Gmsh. A solid that is chamfered beside another one keeps their common face.
- Built-in curves, surfaces and volumes can use the entities of a mesh that was
  read or made discrete.
- After Gmsh's optimizer a volume mesh can keep flat tetrahedra. They give way to
  better ones where the cells around them allow it (`Mesh.OptimizeThreshold`).
- When a warped boundary quadrangle cannot support a valid linear pyramid,
  the volume mesher splits it into two triangles. Curving a higher-order
  element can still fold it. Check the mesh warnings and `minDetJac` after
  raising the order.
- Element quality queries evaluate complete and incomplete cubic prisms
  without constructing face permutations. For quadratic hexahedra, interval
  bounds on the Jacobian coefficients reduce the need for exact arithmetic.
- Ruled faces can be recombined to quadrangles only, and so can the
  triangles at the poles of spheres and cones.
- The faces of a classified STL file have curvature, which sizes their mesh
  under `Mesh.MeshSizeFromCurvature`. MSH 4.1 files keep their geometry
  (`$Parametrizations`), so a reopened file can be meshed again.
- Pointed cones can be meshed with `Mesh.MeshSizeFromCurvature`. The sizes stop
  at a ten thousandth of the cone from its tip, where the curvature has no bound.
- `Mesh.MeshSizeFromCurvature` acts by direction along curves with
  algorithm 7. A Point also takes the curvature of the faces beside its
  straight edges.
- Every option of Gmsh 4.15.2 can be set and read by its name. An unknown
  name is an error.
- Edges and faces keep their mesh when only attributes such as sizes or
  groups change.
- Hexahedra, prisms, pyramids and trihedra can be partitioned.
- MSH 1, 3 and 4.0 files are read and written besides 2.2 and 4.1. The parts of
  a partitioned mesh are kept only by 4.1 (and, for each cell, by 2.2).
- STEP files can have faces swept by ellipses and splines, and mapped parts.
  Faces, loops and edges that a file holds the wrong way round are turned on
  reading, so that volumes are positive and normals look out of the solid.
  Faces whose loops leave out a seam or a pole get these edges, and a closed
  surface without edges is read as a whole.
- STEP files give their parts names and colors (`Geometry.OCCImportLabels`).
  Small edges and faces are left out, faces sewn and closed shells made solid
  under `Geometry.OCCFixSmallEdges`, `OCCFixSmallFaces`, `OCCSewFaces` and
  `OCCMakeSolids`, and in a script by `HealShapes`.
- Curves and points inside a face follow its extrusion. Layers of tetrahedra
  around an axis fill the volume.
- A script sees the views of the mesh files that it merges.
- MSH files keep the attributes of a model (`model.set_attribute`). `open`
  and `merge` read unknown sections of a file as attributes, unless
  `Mesh.IgnoreUnknownSections` is set.
- `open` and `merge` read files under all options of the session.

## Removed

| Removed | Use instead |
| --- | --- |
| `recover_boundary`, `recover_segment3`, `recover_triangle3`, `BoundaryRecovery` | `tetrahedralize`, which recovers the surface itself, or `recover_boundary_cdt` for exact arithmetic |
| `tetrahedralize_conforming_exact` | `tetrahedralize_conforming` |
| `delaunay3d` options `perturb` and `preserve_input_rows` | No replacement needed: ties are decided exactly and rows are kept |
| `tetrahedralize` options `rng_seed` and `optimize`; `rng_seed` of `tetrahedralize_multi`, `tetrahedralize_conforming` and `mesh_volume` | The result does not depend on a seed. Call an optimizer on the mesh |
| `max_predicate_tests` of the exact recovery functions | `max_recovery_tests` |
| `SizeField.metric_aniso_cap` | `Mesh.AnisoMax` |
| `snapshots` keyword of `boolean_volumes_multi!` | None |

## Limits

- A `Compound Surface` and other parametrized discrete surfaces refuse
  full-quad recombination (`Mesh.RecombinationAlgorithm` 2 and 3).
- Faces with a period or a seam refuse full-quad recombination.
- A shared face between two volumes must keep its triangles when the
  volume mesher builds pyramids from boundary quadrangles. Recombine
  the exterior faces only.
- For tetrahedra of orders nine and ten, converting sampled Jacobians
  to Bézier coefficients can lose the sign in double precision.
  `validate(mesh; certify_jacobians=true)` reports an inconclusive
  certificate as a failure. A sampled reversal still identifies a fold.
- Full-quad recombination is also refused on a face with a `BoundaryLayer`
  field.
- `Mesh.Algorithm` 9 (packing of parallelograms, on which Gmsh 4.15.2 mostly
  crashes) and 11 (quasi-structured quadrangles) are refused.
- Volume algorithms 4 and 7 are not Netgen and MMG3D. Compare sizes and
  quality with Gmsh's meshes, not counts.
- `mesh.optimize` refuses `"HighOrderFastCurving"`, `"QuadQuasiStructured"` and
  `"UntangleMeshGeometry"`. For high-order meshes, `"HighOrder"` and `"HighOrderElastic"`
  are available.
- Ordinary `mesh.refine` refuses a mesh so coarse on a curved face that a
  refined cell would be flat or folded. Generate it with smaller cells first.
  With `Mesh.SubdivisionAlgorithm = 2`, Tessella keeps the hexahedral split
  and warns if any child has a nonpositive corner Jacobian. A positive total
  volume or eight positive corners cannot certify the interior. Check
  `minDetJac` before solving. If a faceted boundary is acceptable,
  `Mesh.SecondOrderLinear = 1` keeps the new edge nodes on the chords.
- `Mesh.MetisObjective` and `Mesh.MetisMinConn` do not change a partition: it
  has the least cut.
- An option that has an effect in Gmsh and none here prints a warning with
  the reason when it is first changed.
- Flow solutions of CGNS files, fields of MED files and names and colors of IGES
  files are not read, and models are not written as IGES.
- `model.occ.fillet` and `model.occ.chamfer` follow the intersection of
  round bodies, including a branch on a cylinder or an off-axis hole in a
  sphere. A blend along such a contour can close on itself or end on one
  face at either end. It cannot cross another edge or end at a corner
  shared by several other faces.
- `model.occ.fillet` takes two radii for a straight edge between planes, the first
  at its start. Two such blends that meet in a corner are refused.
- `occ.addThickSolid` takes full solids of revolution with coaxial cylinders,
  cones, spheres, tori and end planes. The wall must stay connected, reach
  the openings and preserve the faces in its axial section. On convex
  polyhedra, edges between faces moved outward must meet at right angles.
- `geo.extrudeBoundaryLayer` takes curves that lie in one plane.
- A Boolean that cuts an imported part along one of its edges is refused when the
  file places that edge more than about 1e-6 of the part's size beside its faces.

## Existing meshes and scripts

- The entities that `geo.extrude`, `geo.copy` and other edits of the built-in
  kernel make appear in `getEntities` after the next `geo.synchronize`, as in
  Gmsh. Earlier versions listed them at once.
- Entities can be given as `[[2, 1], [2, 2]]` or `[2, 1, 2, 2]` besides
  `[(2, 1), (2, 2)]`, and a float without a fraction counts as an integer.
- A Boolean whose result does not fit the requested tag raises an error when
  `General.AbortOnError` is at least 2, the default of the API.
- A `MathEvalAniso` field whose matrix is not positive definite is an
  error that names the point and the formula. Entries that are not set
  have Gmsh's default `F2 + Sin(z)`, so set all six.
- `API.mesh.get_duplicate_nodes` and `remove_duplicate_nodes` compare
  boxes expanded in each coordinate by `Geometry.Tolerance` times the
  model diagonal. Removal keeps the first representative of each group
  and renumbers surviving nodes when `Mesh.Renumber` is enabled.
- A curve with `setReverse` enabled reverses its current line elements on
  each generation call, including surface and volume generation. Retained
  CAD faces follow changes to the requested orientation.
- [Model import](reference/model_import.md) now applies STEP length units
  to OCC shapes and assembly placements. GEO scripts opened or merged
  through the API stop at the first error with `General.AbortOnError >= 2`.
- Repeated adaptation replaces the old elements in the session and retains
  the tags of surviving nodes and unchanged cells. Coarsening protects
  boundaries, embedded vertices and material interfaces. If rounding a
  midpoint would reverse a triangle, best-effort refinement leaves that
  edge unresolved. Strict refinement reports the failure.
- Plane boundaries can meet at a declared CAD point. Tessella checks the
  number of incident triangle fans against the boundary loops. A standalone
  mesh without CAD information still requires a connected link at each
  vertex. Boolean face classification now probes near each wire so small
  through holes retain both annular end faces.
- Boolean sections use the radius of the intersecting conic to set the
  fitting tolerance. Plane and cylinder integrals use local coordinates
  to reduce cancellation on small components far from the origin.
  Reversed circular boundaries now follow their signed traversal.
- MSH 2.2 export preserves elementary owners and overlapping memberships
  from MSH 4, MED and CGNS entity tables even on nonperiodic meshes.
  Element data now follows the emitted element number, including
  preserved sparse IDs. For a cell emitted once per physical group, its
  original data row refers to the first copy. Use MSH 4.1 for a single
  cell with all of its memberships. Direct exports from MED, CGNS and
  MSH 4.1 retain elementary ownership in MSH 2.2 even without periodic links.
- `API.open` and `API.merge` both inspect the header for unknown extensions.
  A renamed MSH or POS file can therefore select a different reader than
  in 0.2.
- Boolean operations now accept coaxial cylinders of equal radius,
  whose lateral faces lie on one cylindrical surface, and cylinder legs
  of the tube radius meeting a torus at an end meridian. Coaxial
  connectors with dielectric sleeves and torus bends therefore fragment
  and fuse as in OpenCASCADE. A ball of the cylinder radius on its axis
  and sections through both poles of a sphere are also supported.
- Bodies and sheets may touch without crossing: circles, ellipses and lines
  in one plane, parallel or crossing cylinders, spheres, and planes on a
  torus. The contact becomes a shared vertex or edge. A solid may be pinched
  along such an edge, as the wall between two cylinders that touch inside.
- The curve in which two curved walls meet lies on both within 1e-9 of their
  size (1e-7 before), with fewer poles. A face that ends at such a curve can be
  extruded, revolved, swept and lofted.
- Section tolerances follow the size of the intersecting features rather
  than the distance from the origin. Small components far from the
  origin keep their sections, masses and centroids. Solid measures of
  planar and spherical shells use a local origin.
- MED and CGNS readers reject profiles, field and motion nodes and
  boundary data instead of ignoring them.
- Volume meshing with `General.NumThreads` above one reproduces the
  single-thread mesh exactly.
- Gridap tags with the same name share memberships. When a boundary and
  a volume share a name, the volume's physical number determines its
  position among materials. Check material vectors previously built by
  enumerating tags. For Bloch conditions use
  `gridap_model(path; identify_periodic=false)` before building the
  phase constraints.
- CLI input files, logs, reports and partition outputs must use separate
  destinations. The CLI now checks for aliases. Options supplied before
  unrolling a GEO model take effect during execution. GEO `Exit` stops
  automatic batch output and leaves existing destinations intact.

## Verification

The [testing guide](https://github.com/jake-w-liu/Tessella.jl/blob/main/test/README.md)
lists the standard, optional extension and extended tests.
The [benchmark guide](https://github.com/jake-w-liu/Tessella.jl/blob/main/benchmark/README.md)
describes workloads and distinguishes kernel timings from first-use compilation.
