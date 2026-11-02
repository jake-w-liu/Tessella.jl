> Historical record preserved from `PLAN.md` at commit `a3c4ac37af44bcfe30b5bc7976a284b65f53a9a4`.
> Dated claims below are historical evidence, not the current work plan. See [current development instructions](../README.md).

# Tessella.jl architecture and scope

Tessella is a Julia-native mesh generator for the ASCENT electromagnetics workflow.
It is an independent implementation informed by Gmsh's architecture. The original
simplex-mesher roadmap is complete; the active goal is full Gmsh 4.15.2 feature
and behavioral parity, prioritized by ASCENT meshing value. All P1–P6 parity tracks
remain **in progress**.

The 2026-10-11 Main integration includes Devin's hybrid/import/lifecycle work
and reviewed curved, periodic, matching and writer fixes. The concise default
suite now passes 224 assertions on Julia 1.12.7 and 1.13.1. Ordinary
`Pkg.test()` automatically selects minimal compilation; test bodies took
11.5 and 10.6 seconds. Cold package runs took 45.21 and 38.38 seconds including
precompilation.
Expensive validation campaigns are opt-in. Full Gmsh parity is still open. The
[current handoff](HANDOFF.md#takeover-2026-10-11) records verified scopes,
and [test/README.md](../../../test/README.md) describes routine and extended tests.
The current [Devin checklist](DEVIN_HANDOFF.md) records all known remaining work
and prepared next designs for the user-requested transfer.
[`STATUS.md`](STATUS.md) retains dated verification evidence. Supported runtimes
remain Julia 1.12.x and 1.13.x.

## Target scope

The parity end state includes:

- Gmsh's geometry/entity model, built-in geometry kernel, OpenCASCADE-facing CAD
  capabilities, transformations, Boolean operations, imports, and `.geo` language;
- all supported element families, orders, structured/unstructured algorithms,
  recombination, boundary layers, adaptation, partitioning, periodicity, embedding,
  sizing fields, and optimization operations;
- compatible model/mesh APIs, options, physical groups, file formats, views, plugins,
  command-line behavior, GUI/post-processing, and parallel workflows;
- differential conformance against the pinned Gmsh release, in addition to Tessella's
  stronger exact-predicate and validated-or-explicit-failure contracts.

This supersedes the former non-goal boundary around OpenCASCADE/NURBS, mixed elements,
GUI/post-processing, and long-tail formats. Those capabilities are now pending work,
not exclusions. Reimplementation remains independent; calling Gmsh as the production
meshing backend would not resolve the ASCENT failure that motivated Tessella.

## Implemented architecture

```text
Tessella
├── core/
│   ├── Predicates  adaptive exact orient2/orient3 (Shewchuk stages A–D in
│   │               allocation-free Float64 expansions with a guarded exact-dyadic
│   │               fallback), filtered incircle/insphere with exact-dyadic
│   │               fallback, exact diametral test, exact rationals, and SoS
│   ├── MeshTypes   compact simplex storage, topology, scale-robust quality,
│   │               CRC, and mutation-safe validation
│   ├── MeshEntityTopology deterministic global edge/face identifiers and insertion
│   │                     and orientation-stable lookup
│   ├── MeshPointLocation deterministic AABB lookup, scaled affine inversion,
│   │                    and exact-rational numerical fallbacks
│   ├── MeshElementQuality Gmsh-shaped simplex measures with scaled and
│   │                     exact/BigFloat-certified numerical fallbacks
│   ├── MeshReferenceGeometry forward simplex maps and Gmsh-shaped
│   │                        Jacobians with certified numerical fallbacks
│   ├── MeshQuadrature bounded Gmsh-shaped fixed-family reference integration rules
│   ├── MeshFunctionSpaces actual- and explicit-order fixed-family nodal and
│   │                     hierarchical H1/Whitney bases, orientations, and global
│   │                     vertex/edge/face/bubble keys
│   ├── Elements    immutable fixed/special Gmsh catalog, owned mixed metadata,
│   │               periodic links, and ASCII/binary MSH I/O
│   └── Transform   validated affine transforms for finalized simplex meshes
├── fields/
│   ├── SizeField   scalar/anisotropic field graph, validated mesh adapters, and context resolvers
│   └── SizeFieldCatalog analytic, sampled, anisotropic, and process fields with
│                        certified overflow/cancellation fallbacks for metric lengths
├── geometry/
│   ├── Geometry    native box/cylinder/cone/geodesic-sphere surfaces
│   ├── CAD         analytical surfaces, projection, imprints
│   ├── NURBS       native B-spline/NURBS curve and surface evaluation
│   ├── BRep        classified STEP/IGES solid and NURBS import/export
│   ├── Heal        surface defect and meshability diagnostics
│   ├── Model       tagged geometry/entity kernel, solids, Booleans, embeds,
│   │               and classified mixed-mesh projection
│   ├── ModelTopologyQueries explicit entity enumeration, boundaries, and adjacencies
│   ├── ModelIdentity entity names and atomic live-reference retagging
│   ├── ModelRemoval ordered dependency-safe recursive removal
│   ├── ModelSpatialQueries analytical bounding boxes and containment selection
│   ├── ModelEntityMetadata native types, plane equations, and nonpartition ownership
│   ├── ModelEntityEvaluation exact evaluation, projection, reparametrization,
│   │                          and trimmed OCC-face classification
│   ├── ModelEntityState visibility, colors, coordinates, and attributes
│   └── GeoExec     bounded `.geo` execution
├── meshing/
│   ├── PipelineSupport checked top-level input conversion, resource accounting,
│   │                   layer construction, and edge-bound certificates
│   ├── Mesh1D      validated, scale-robust Gmsh-style curve grading
│   ├── Mesh3D      dimensional volume meshing and recovery workspace
│   ├── Mesh2D      owned/validated Delaunay, CDT, and refinement topology
│   ├── MeshSurface validated planar, cylinder, and regular parametric meshing
│   ├── ExactMesh3D/RecoverCDT exact Delaunay and conforming recovery
│   ├── Recombine   validated greedy/blossom surface triangle pairing
│   ├── Refine      deterministic uniform linear-simplex refinement
│   ├── HighOrder   globally certified quadratic-tetrahedron conversion
│   ├── Optimize validated, deterministic, scale-robust tet quality and smoothing
│   └── BoundaryLayer/Periodic boundary-layer and periodic constraints
├── structured/
│   ├── Transfinite/TransfiniteTriangle/TransfiniteQuad planar structured patches
│   ├── TransfiniteCurve Progression/Bump/Beta laws and HWall variants
│   └── TransfiniteVolume/TransfinitePrism/TransfiniteHex structured volumes
└── interfaces/
    ├── IO          strict/atomic MSH v2.2/v4.1, STL, bounded `.geo` scan
    ├── Post        owned scalar nodal views and synchronized in-process plugins
    ├── API         model/mesh/option façade
    ├── APIGenerate01/APITaggedCache/Mutations detached generation and public IDs
    ├── APIMixedCache/Queries/Advanced/Refine native classified mixed lifecycle
    ├── CLI         `tessella file.geo -1|-2|-3` entry
    └── GUI         headless command/state machine
```

The native field graph includes geometric/composite, analytic and derivative,
coordinate-map, structured-grid, entity-aware, sampled-view, anisotropic,
boundary-layer scalar-law, discrete automatic-sizing analogue, and external-process
fields. Discrete point/segment/triangle distance queries use a deterministic AABB
hierarchy. `FunctionSize` remains the checked callback extension point. Generic fields
may return zero (for example, distance on a target); only `AbstractSizeField` reaches a
meshing kernel, where `size_at` enforces a finite `h > 0` contract.

## Design contracts

1. Exactness is used for topology-changing geometric decisions. Floating filters are
   permitted only with exact fallback or an exact post-certificate.
2. A public meshing operation returns a validated result or a precise explicit
   failure. It never reports a silent empty region, partial complex, or
   nonconforming fallback.
3. Boundary recovery is independently certified against the input PLC, including
   manifold vertex links and every required facet/interface.
4. Size-control operations verify their output bound and preserve lower-dimensional
   cells, physical tags, conformity, and region volume.
5. Resource counts are checked before conversion/allocation; connectivity uses Int32,
   compact flat records, reusable scratch, and bounded retry loops. Hot kernels are
   allocation-audited: no closure-boxed locals (`Core.Box` in lowered code is
   treated as a defect), per-element decisions use adaptive predicates rather than
   `Rational{BigInt}`, and exact rational or `BigFloat` arithmetic is reserved for
   guarded fallbacks and certificates. The 2-D Ruppert loop resumes its quality
   scan from the lowest slot that may have changed and caches the sorted
   constraint list, reproducing the full-scan insertion order exactly.
6. File output is validated before an atomic replacement of the destination.

## Completed baseline stages

| Stage | Exit condition | State |
|---|---|---|
| 0 | exact predicates, mesh validation/CRC, MSH/STL round trip | DONE |
| 1 | arbitrary PSLG Delaunay/CDT and bounded quality refinement | DONE |
| 2 | graded curves and planar/cylinder/parametric surfaces | DONE |
| 3 | 3-D Delaunay, volume fill, exact conforming recovery, enclosure case | DONE |
| 4 | uniform/callback sizing, quality reports, flips and sliver reduction | DONE |
| 5 | native primitives, analytical CAD/imprints, healing gates, mesh CSG | DONE |
| 6 | globally certified P2 elements, solver I/O, 22 geometry regressions | DONE |

Current bounded additions include [CLI sizing/order controls](../../reference/cli_controls.md),
[model CSV/VTK exports](../../reference/model_view_exports.md)
and [one translated copied Surface pair in a hybrid Region](../../reference/periodic_hybrid_boundaries.md).
Complete Quad9, Hex27 and Prism18 and edge-only Quad8, Hex20, Prism15 and
Pyramid13 VTK layouts, planar STEP/IGES Face holes, and
[one embedded Point in a convex hybrid Region](../../reference/embedded_hybrid_points.md)
are also implemented. Current additions include catalogued high-order VTK,
retained Point/Curve collections and endpoint-only3–6-vertex Tri3 disks, and one
translated copied Surface pair per separate hybrid Region, and one
proper-rigid copied Surface pair per hybrid Region (quarter-/half-turn
certified affines with derived cross-side Curve transport). Incomplete
high-order formats, shared/cross-Region and general-affine periodic Region
composition, broader
hybrid recovery and full CAD/NURBS assembly topology remain open.

## Gmsh parity tracks

| Track | Exit condition | State |
|---|---|---|
| P1 | full scalar/isotropic/anisotropic field catalog and field-driven 1-D/2-D/3-D sizing | IN PROGRESS — native catalog, strict field graph, entity-aware mesher integration, model-level `.geo` `Mesh 0`/`Mesh 1` grading with stored `curve_params` boundary reuse, `.pos`-backed `PostView` scalar/vector/tensor size fields with Gmsh dominant-component selection, tensor-to-metric `PostViewAnisoField` evaluation, and a documented multi-surface discrete `AutomaticMeshSizeField` analogue — sphere-fit curvature, facing-triangle `nPointsPerGap` local feature size, `hBulk` fallback, and edge-`gradation`/`smoothing` — resolved from model surfaces in `.geo` and API-session background-field contexts, plus explicit constant `Metric3` box and shared-material/void grid generation with certified actual edge bounds |
| P2 | general entity model and every Gmsh element family/order in memory and MSH I/O | IN PROGRESS — 125 fixed-node types with canonical family/order lookup and detached property metadata plus special records, mixed MSH I/O with cumulative repeated-node sections, declared MSH2 elementary ownership, persistent MSH2/MSH4 periodic links, Gmsh-compatible MSH4 surface/embedded-curve metadata, structural MSH4 partition metadata (`$PartitionedEntities`/`$GhostElements`), and verbatim ancillary/unknown-section plus tag-remapped view-data preservation across ASCII and binary MSH 2.2/4.1 round trips, plus a tagged point/curve/surface/surface-loop/volume kernel with owned entity names, presentation state, attributes, finite Point-coordinate updates, atomic live-reference retagging, dependency-safe recursive removal, explicit topology, spatial, type, plane-property, and nonpartition metadata queries, and native Point/Line/Circle/Ellipse-arc/Spline/BSpline/Bezier/Nurbs/Plane evaluation and surface reparametrization, plus exact tensor-Bernstein minimum-Jacobian certification for P2 quadrangle, hexahedron and prism, and rational collapsed-map Pyramid14 certificates for new API products |
| P3 | built-in/OCC-equivalent CAD, BREP/NURBS, imports, Booleans, transforms, `.geo` execution | IN PROGRESS — NURBS evaluation and STEP/IGES NURBS import (B_SPLINE / IGES 126/128) with IGES export, classified STEP/IGES box/sphere/cylinder/cone solids, expression-, numeric-list-, and tracked-tag-allocator-backed Point/Line/Circle/Ellipse/Spline/BSpline/Bezier/Nurbs/Loop/Plane Surface/Surface/Ruled Surface/Surface Loop/Volume with checked `SetMaxTag`, positive Point `MeshSize`, explicit-topology `PointsOf`, topology-derived Physical groups, global automatic Physical tags, owned operation-time Boolean operands with complete Delete cleanup, N-way
multi-operand BooleanDifference/Union/Intersection/Fragments with OCC
membership-cell decomposition and preserve-numbering tag rebinding, Box/Cylinder/Sphere/Cone/Torus/Boolean `.geo` solids with materialized Gmsh 4.15.2 OCC boundary layouts (rim/pole Points, closed-circle and degenerate edges, Cylinder/Sphere/Cone/Torus and Plane faces, signed surface loops), with Cylinder/Sphere/Cone retaining their compact encodings for the analytic mesher, explicit-entity Translate/Dilate/Rotate/Symmetry with Gmsh's shape-list grammar/Duplicata/Coherence, translational, rotational, and twist `Extrude` for points/curves/planar surfaces with Gmsh's tag allocation, output lists, signed-generatrix and merge semantics plus `Layers`/`Recombine`/`ScaleLastLayer`/`QuadTri*`/`Using` parameters, `Circle`/`Ellipse` arcs with Gmsh's `EndCurve` control-point/`Plane`-normal semantics and `Surface`/`Ruled Surface` filling including `In Sphere`/`Using Point` sphere-center metadata, straight/curved curve or planar-surface periodic `.geo` execution, analytic OCC evaluation/reparametrization on all materialized face kinds (Cylinder/Sphere/Cone/Torus/Plane) with OCCT's `ElSLib` contractions, stored-pcurve `CurveOnSurface` semantics, `Extrema` elementary-surface projectors, and `BRepClass_FaceClassifier` wire containment, the `.geo` meshing-constraint family (`Transfinite Curve`/`Surface`/`Volume` with signed tags, wildcards, HWall and grammar-only laws, `TransfQuadTri`, `Recombine`, `Smoother`, `MeshAlgorithm`, `MeshSizeFromBoundary`, `Reverse`/`ReverseMesh`, `Degenerated`, `Compound`, and validating `Relocate`/`Reorient`/`RecombineMesh` forms), `Delete`/`Recursive Delete`/`Delete Embedded` with `GEO_Internals::remove` per-entity semantics plus the named `Delete` lifecycle forms, and explicit `SetTag` rejection, plus mesh Booleans/transforms and classified STEP/IGES ring-torus (`TOROIDAL_SURFACE`, IGES 160/198), pole-certified closed-face `SPHERICAL_SURFACE` full sphere, rim-circle-certified `CYLINDRICAL_SURFACE`+cap-shell full cylinder, rim/apex-certified `CONICAL_SURFACE`+cap-shell full cone or frustum, meridian-certified `TOROIDAL_SURFACE`+cap-shell partial-angle torus segment, closed planar polyhedral shell (`MANIFOLD_SOLID_BREP`/`FACETED_BREP`/`BREP_WITH_VOIDS`), closed-CIRCLE-trimmed tubed shells (drilled/multi-hole plates, hollow cylinders, boss plates) and two-cap prismatic shells with LINE/open-arc/closed-circle/degree-1-B-spline cap trims plus a bounded sampled whole-domain higher-degree-B-spline tier on planar, cylindrical or ruled SURFACE_OF_LINEAR_EXTRUSION walls (non-coaxial arcs, slit walls, stadium/D/slotted/rounded profiles, degree-2-bulge spline plate) import; auxiliary `GEOMETRICALLY_BOUNDED_WIREFRAME_SHAPE_REPRESENTATION` products are admitted without solid selection; multiple explicit recognized roots certified geometrically independent or conforming-contact-welded return classified mixed meshes (see [scope](../../reference/cad_mesh_imports.md)); planar outer/inner wires including IGES143 boundaries, checked141/142 representations and explicit190 Form1 UV charts with proper rigid124 transform chains are supported; closed shells mixing `ADVANCED_FACE`s on `B_SPLINE_SURFACE_WITH_KNOTS` (direct or complex-rational) with `PLANE` faces import through a per-face nonlinear-uv constrained-Delaunay chart — Gauss–Newton boundary projection with an on-surface lift certificate, geometric-seam detection with periodic wire unwrapping, hole-wire containment ordering, metric-scaled interior seeding and positional weld — and single-face closed-NURBS shells plus periodic B-spline tube walls mesh and tetrahedralize (bump plate, capped pipe, two-patch pillow; Gmsh 4.15.2/OCC 7.8.1 accepts all three as closed solids); ELLIPSE trims (closed ellipses and open arcs through per-geometric-ellipse frame grouping, exact-twice interval coverage and canonical welded sampling on cap wires and swept walls), partial-domain B-spline uses (unique on-curve parameter inversion + knot-aligned interval sampling; mismatched intervals reject), multi-chain swept rims (N contiguous pieces congruent under one axial offset) and rational curve/surface weights propagated through sampled trims and trimmed patches all import (elliptical pipe, ellipse-arc plate, elliptical-hole plate, partial-spline plate, two-piece-rim extrusion, rational-bulge plate, rational bump; Gmsh 4.15.2/OCC accepts each as a closed solid); NURBS faces on non-PLANE neighbours, B-spline surfaces bounded by explicit 2-D pcurves, the general analytic Face/Curve registry, general CAD assembly and unrecognized topology remain pending implementation |
| P4 | structured/unstructured algorithms, recombination, layers, adaptation, periodic/embedded constraints | IN PROGRESS — plus blossom/full-quad surface pairing, recombined three-sided transfinite patches, Point/Line-In-Surface embeddings, Point/Line/Surface-In-Volume recovery with nested constraints and holed planar sheets, explicit planar shell/cavity volumes, holed plane surfaces, recombined hexahedra, prismatic 3-D layers with certified remaining-core tet fill and cavity walls, 2-D quad/fan layers, general-affine periodic node-pair certification/snapping, persistent native straight/curved curve relations for boundary or embedded curves with reusable masters and chains or cycles, synchronized planar periodic boundary surfaces on explicit volumes under translation and general affine (rotation) transforms with surface-derived curve masters matching upstream `setMeshMaster`, expression/list-backed `.geo` periodic entities and transforms, and classified surface/volume projection with MSH2 cell ownership and supported MSH4 periodic/embedding metadata, plus joined multi-region 3-D boundary-layer fans stitched along shared edges and multi-arc vertices with certified core fill, warped four-sided transfinite patches on ruled surfaces via 3-D Coons interpolation with exact boundary-simplicity, orientation, and fold audits, and six-face transfinite volumes interpolating all six canonical boundary face grids — warped/non-affine blocks included — via Gmsh's `transfiniteHex` Coons volume with chord-length parameters and bitwise shared-edge/corner certification, and curved-boundary planar surface PSLG meshing with native-parameter frames, sampled chains, ownership-masked pinch audits, and bitwise periodic affine copies, plus curved `Curve In Volume` and nested `Curve In Surface`-in-Volume embedding with seeded stored discretizations, straight-chord tetrahedral edge-chain recovery, closed/self-overlapping loops, and chain-based mixed projection |
| P5 | complete API/options/formats, partitioning/parallel paths, views/plugins, CLI/GUI/post-processing | IN PROGRESS — synchronized model/mesh API with detached cache, session-independent fixed element type/property, bounded fixed-family quadrature and actual- and explicit-order nodal reference functions, atomic whole-cache uniform refinement, affine transformation, and clearing, detached bulk/connectivity-derived data, automatic and manual global edge/triangular/quadrangular-face catalogs, hierarchical H1 bases at orders 1:15 over Point, Line, Triangle, Tetrahedron, Quadrangle, Hexahedron, and Prism reference families with hierarchical H(curl) bases at orders 0:11 on Line/Triangle/Tetrahedron and 0:10 on Quadrangle/Hexahedron/Prism, orientations, and vertex/edge/face/bubble keys, plus robust cached linear-simplex point location, local coordinates, and named element qualities, deterministic topology/spatial/type/plane-property/nonpartition queries, Point/Line/Circle/Ellipse-arc/Spline/BSpline/Bezier/Nurbs/Plane evaluation and surface reparametrization, materialized OCC circle-edge and Cylinder/Sphere/Cone/Torus/Plane-face evaluation, projection, reparametrization, and wire-classified containment, owned visibility/color/attribute state, finite Point-coordinate updates, entity-name/tag/removal lifecycle, Physical-group queries, Point `set_size`, deterministic contiguous-block `task`/`num_tasks` partitioning for detached bulk/connectivity-derived, Jacobian, orientation, and element-quality queries, and periodic-map ownership, non-destructive bounded CLI with periodic/embedded surfaces, embedded volumes, and periodic explicit-shell metadata output, validated headless GUI state, owned scalar nodal views, `.pos` list-format view read/write feeding `PostView` size fields, including order-2 `X2` records and two-/four-matrix `INTERPOLATION_SCHEME` bindings evaluated exactly by `PostViewField` (scalar/vector/tensor, curved geometry maps, closest-node fallback), entity-pair `model_distance`/`get_distance` queries, and synchronized in-process plugins |
| P6 | tutorial/API corpus and requirement-by-requirement differential conformance to Gmsh 4.15.2 | IN PROGRESS — size-field/transfinite/range differentials plus expression- and numeric-list-backed geometry/entity lists, explicit model-topology, entity-identity/removal, spatial-query, native-metadata lifecycle including plane properties, Point/Line/Plane evaluation and surface reparametrization, presentation/coordinate/attribute state, cached-refinement/clearing/affine-transform lifecycle, fixed element type/property, fixed-family quadrature, and actual- and explicit-order nodal lookup, bulk/connectivity-derived mesh-data, automatic/manual global edge/face topology, simplex and non-simplex H1 basis/orientation/key queries, higher-order hierarchical H1 and H(curl) basis/orientation/key queries across every Gmsh reference family, cached simplex point-location/local-coordinate queries, and linear-simplex quality queries, spatial and explicit-topology Point mesh sizes, topology-derived Physical groups, global automatic Physical tags, tracked tag allocators and `SetMaxTag`, t1 square, t4 hole, classified Point/Line-In-Surface, nested and holed Surface-In-Volume, and explicit Surface Loop/Volume MSH lifecycles, materialized OCC cylinder/sphere/cone/torus evaluation, derivative, projection, reparametrization, and trimmed-face containment, native and projected single-/two-direction periodic surfaces, embedded, reusable-master/chained, and expression/list-backed periodic curves and surfaces, planar periodic explicit-volume boundaries, low-level translation/rotation-periodic curves with MSH2/MSH4 lifecycle, 2-D boundary-layer quads, API box, OCC cylinder/cone, IGES-128 bilinear patch, Boolean snapshot/Delete lifecycle corpus, MSH ancillary/view-data section preservation across ASCII and binary source/output modes, and MSH partition-metadata preservation through ASCII and binary MSH 4.1 round trips, plus entity-level `.geo` differentials covering Translate/Dilate/Rotate/Symmetry, Duplicata, selectors, coherence, and Physical groups, and translational, rotational, and twist `Extrude` (entity tags, point coordinates, curve/surface/volume boundary wiring, spline generatrices, and `out[]` result lists bit-for-bit), and `Circle`/`Ellipse`/`Surface`/`Ruled Surface` arc evaluation, type strings, and sorted loop boundaries bit-for-bit, and `Spline`/`BSpline`/`Bezier`/`Nurbs` entity state, evaluations, derivatives, second derivatives, curvature, parametrization bounds, bounding boxes, `parFromPoint`/`getClosestPoint`/`isInside`, and oriented surface boundaries bit-for-bit, and `.geo` meshing-constraint/Delete differentials over entity inventory, physical state, transfinite mesh node sets, and error paths, plus entity-pair distance checks pinned to Gmsh 4.15.2 `occ.getDistance` oracle values |

Explicit [constant-tensor box grids](../../reference/constant_metric_boxes.md) now generate
direction-aware meshes, including shared material interfaces and voids. They
use conservative axis-aligned grids. Variable tensors also drive the explicit
planar Surface constructor and API below, the native Delaunay/Frontal surface
arms (per-cell pulled-back metric through `refine!`, `74436ac`), the
metric-Delaunay alg-7 producer with certified coarsening (`4cef4d1`), and the
volume edge fill's local metric bound; OCC-curved alg-7 and native 3-D hybrid
tensor sizing remain classified open scope.
Single convex hybrid Regions admit negative normal-offset Pyramid factors and
nonnegative values with actual relocation or the separate
[Winslow optimizer](../../reference/hybrid_winslow.md) at `1.0`, retaining existing
certificates. [Generation option snapshots](../../reference/geo_pyramid_option_scope.md)
keep API and GEO/CLI contexts independent. [Region batches](../../reference/hybrid_batch_pyramids.md)
transport nonzero Pyramid settings for separate and shared-Triangle components;
shared-Quad two-Region components retain the pinned native unsupported error. Explicit [IGES plane charts](../../reference/iges_plane_charts.md)
map bounded UV wires with proper rigid124 plane transform chains. A
[certified rigid-prism fill](../../reference/prismatic_fill.md) handles matching literal
cap supports before exact recovery, retaining source XYZ and full PLC
certificates. General curved trims and CAD registry reconstruction remain open.
Bare positive Tet4 Regions now produce actual inter-partition Tri3 interfaces
and ghost aliases with MSH4 transport; [partition scope](../../reference/partitioned_tets.md)
records the retained assignment default. [Lower-BRep production](../../reference/partitioned_brep.md)
adds complete Tri3 Surface children and closed interface seams.
[Open seams](../../reference/partitioned_open_seams.md) additionally preserve partial
original Surface borders by literal incidence. [Declared lower BRep](../../reference/partitioned_declared_brep.md)
Line2 Curve and
Point15 Point topology now partitions into signed Curve→Point and
Surface→Curve child closures with literal shared `partitions` and unchanged
original cell/node UIDs. MSH4 import preserves signed non-partition
`boundary` tags, so imported declared-BRep meshes partition through the
unchanged certificate. The declared-BRep producer now covers every linear
cell family — Quad4 surfaces and Hex8/Prism6/Pyr5 volumes — through the
canonical `MeshEntityTopology` facet cycles and per-type interface blocks,
and every complete second-order family — Line3 curves, Tri6/Quad9 surfaces
and Tet10/Hex27/Prism18/Pyr14 volumes — through derived MSH pointsGenerators
facet layouts, edge-node border certification and Line3 seams. Multi-volume
junction fans now partition under a manifold rim certificate (each incident
volume contributes exactly two facets on the edge): junction seams are
shared by all incident interfaces with Surface-or-Region parents, and
valence-≥3 seam vertices emit Point15 junction entities with signed
junction-curve bounds. A declared Surface cell coinciding with a
cross-partition facet keeps its cell and UID, merges the incident partition
membership and binds both Region children with opposite signs — no
duplicate interface entity or cell is emitted. Every complete third-order
family — Line4 curves, Tri10/Quad16 surfaces and Tet20/Hex64/Prism40/Pyr30
volumes — now partitions through generic order-p facet derivation with
tuple-valued edge-node certification, Tri10/Quad16 interfaces and Line4
seams. Periodic `MixedPeriodicLink` records and `model.periodic`
constraints now transport through partition bound to the original entity
tags (the Gmsh 4.15.2 convention), `unpartition()` rebuilds them against
restored node rows, and parametric `node_parametric` rows travel with
their vertices — reclassifying only to same-dimension children of their
own original owner so the parametric-length invariant holds.
`General.NumThreads` now requests parallel workers for both producers'
O(cells) extraction stages — disjoint `Threads.@threads` writes merged
serially in traversal order, byte-identical output verified under real
concurrency. Every catalogued complete family now partitions at any
order — admitted types derive from `MSH_CATALOG` and facet orientation
permutations derive from the monomial lattice rather than per-order
tables — so Tri15/Quad25 interfaces and Line5+ seams emit through the
same certificate; incomplete/serendipity high-order cells and bare
non-Tet4 volumes remain open.

An explicit [variable-tensor ordinary Surface constructor](../../reference/metric_model_surfaces.md)
consumes actual lower Point/Line products and certifies the sampled world metric
on every emitted edge. The [explicit API endpoint](../../reference/api_metric_surfaces.md)
uses the selected session tensor background and publishes classification and
UIDs atomically. Ordinary native algorithm dispatch remains unchanged.
[Atomic model opening](../../reference/model_import.md) imports true GEO/MSH/POS files while
retaining prior slots/views and stages all API option/cache/diagnostic publication.
[Atomic session merging](../../reference/model_merge.md) executes real GEO against existing
entities/fields or merges literal MSH records while retaining current slot identity.
[POS list imports](../../reference/session_pos_import.md) retain all24 plain linear families,
names and physical times; POS merging publishes only prepared views.
[CLI mesh checks](../../reference/cli_controls.md) validate MSH structure without generation.

P1 does not yet claim octree-identical parity with Gmsh's HXT/p4est
`AutomaticMeshSizeField` internals (the native field remains a documented
closest-vertex discrete analogue, though curvature, `nPointsPerGap`
local-feature-size, `hBulk`, and `gradation`/`smoothing` stages are
implemented and wired into `.geo` and API-session model contexts),
materially warped
quadrangles beyond transfinite ruled-surface patches, full native tensor or
metric-algorithm parity, or full
`.geo`/CAD-model execution. Mixed-element generation now flows through the
model pipeline — recombined surfaces and transfinite volumes merge into
`MixedMesh` products with per-entity blocks, classified projection, and
v2.2/v4.1 serialization — but P2 does not yet claim general recombination
beyond the validated surface pairing and structured-volume masks,
integration of mixed blocks into the unstructured meshing kernels, curved
high-order Jacobian certification beyond second-order segments, triangles,
tetrahedra, quadrangles, hexahedra, prisms, and pyramids, internal indexing
beyond `Int32`, or lossless multi-physical-group projection through MSH v2.2.
Ancillary and unknown MSH sections now round trip verbatim — payload bytes,
binary mode, and source anchor position — while parsed
`$NodeData`/`$ElementData`/`$ElementNodeData` view sections remap their tag
columns into the output file's tag space. Gmsh's connectivity-implied
`$ElementNodeData` dialect is recognised in ASCII and binary input and is the
only dialect emitted into Gmsh-compatible output; explicit-tag sections whose
node lists differ from the element connectivity raise an explicit
`ArgumentError` under `gmsh_compatible=true` and are written only for
`gmsh_compatible=false` Tessella-to-Tessella round trips. Unparseable view
sections degrade to verbatim ancillary preservation rather than silent data
loss, and binary-captured payloads with non-text bytes fail explicitly for
ASCII output. Binary input honours the MeshFormat data-size word, decoding
4-byte `size_t` entities, nodes, elements, periodic links, and view-data rows as
well as the usual 8-byte width. Output defaults to the 8-byte width of Gmsh's
own 64-bit writer; `size_t_bytes=4` emits the narrower MSH 4.1 encoding for
Tessella-to-Tessella serialization only — Gmsh 4.15.2 rejects a 4-byte
`size_t` data size on 64-bit builds, and binary-captured ancillary payloads fail
explicitly since they cannot be re-encoded.
Variable-connectivity types 34/35/69 and parent/domain links are lossless in MSH2
ASCII. Binary MSH2 has fixed widths and supports only fixed special records and parent
links; MSH4 supports fixed unlinked special records. MINI basis-selector types
138/139 serialize as fixed-width link-free records — a Tessella-only extension,
because pinned Gmsh has no mesh-record case for them (`Unknown type of element
138`). Type 69, the MINI selectors, and some registered fixed
tags require explicit Tessella-only output because Gmsh 4.15.2 cannot consume them
safely. Pinned Gmsh 4.15.2 also corrupts distinct parent links when it rewrites MSH2
binary, while Tessella's binary round trip and Gmsh's ASCII rewrite preserve them.
Declared positive MSH2 elementary tags persist independently of physical tags and
convert to MSH4 discrete entities when each entity has one legacy physical
membership. MSH2 has no entity-topology record for signed boundaries or embeddings.
Gmsh 4.15.2's temporary MSH4 encoding covers Curve-In-Surface only: its ASCII reader
reconstructs the relation and its binary reader drops it with a warning, while
Tessella decodes both. Point-In-Surface remains represented by its classified point
node and point element because the pinned format writes no point-embedding relation.
Nonzero-physical special MSH4 output requires compatible node/entity classification
metadata for Gmsh-safe rewrites. P3 currently provides the native analytical and
polyhedral path used by ASCENT, including boxes, cylinders, cones, geodesic spheres,
projection/imprint curves, cavities, mesh Booleans, and validated translation,
rotation, dilation, reflection, and general affine transforms of finalized simplex
meshes. Classified ISO-10303-21 STEP and IGES solids that are axis-aligned blocks,
spheres, right circular cylinders, right circular cones, or ring tori are
imported and filled, as are closed planar polyhedral shells
(`MANIFOLD_SOLID_BREP`/`FACETED_BREP`/`BREP_WITH_VOIDS` bounded by planar
`FACE`/`FACE_SURFACE`/`ADVANCED_FACE` records, with void shells subtracted);
STEP `B_SPLINE_CURVE_WITH_KNOTS` / `B_SPLINE_SURFACE_WITH_KNOTS` (including
complex rational instances) and IGES 126/128 import as native NURBS objects, with
IGES NURBS export. Any other topology is
an explicit failure listing the seen entity types. Multiple recognized explicit roots
certified geometrically independent, conforming-contact-welded, nested
(enclosed Region with joint filled conforming interfaces), coplanar
imprinted (non-conforming contacts on one support plane retessellated
over a shared constrained-Delaunay arrangement into welded coincident
pieces), isolated-T-junction imprinted (off-plane vertex or edge contacts
inserted as Steiner vertices and constrained chords, staying unwelded)
or
interpenetrating in any mixture (cut-facet pieces classified against
every shell by containment signature regroup into region shells —
covering crossings composed with welds, overlays, imprints or
enclosures, aligned positive-area overlaps, wholly coincident embedded
subshells, enclosure with contact, and region boundaries self-touching
at isolated vertices — recursing through the ordinary pipeline where
coincident interfaces weld at shared Surfaces) return
classified mixed meshes;
supported planar Faces can retain disjoint inner wires and triangulate their
holes. [Mapped STEP occurrences](../../reference/step_mapped_occurrences.md) additionally
consume one explicit representation root and nested rigid axis-placement maps,
including proper rigid and uniform-scale [Cartesian targets](../../reference/step_cartesian_rigid_targets.md).
[Direct product-usage assemblies](../../reference/step_relationship_assemblies.md) now bind
complete NAUO/CDSR/IDT forests and actual rigid frames, with
[SI source/placement length transport](../../reference/step_relationship_si_units.md) into
millimetre output coordinates. Nested product-usage DAGs expand every reachable
root-to-leaf path with per-edge contexts/frames, path-order rigid composition and
single leaf scaling. Multiple independent roots, per-definition solids and
`MAPPED_ITEM` occurrences inside product representations emit separate
occurrences with transitive mapped sources carrying their own SI contexts.
Ordinary/mapped roots and assembly records convert declared SI and
`CONVERSION_BASED_UNIT` length contexts once to millimetres, with prefixed
angular units, factor-resolved uncertainty aliases and ambiguous-member-context
rejection. Other assembly
transformations and analytic Face maps remain open. See
[mesh import scope](../../reference/cad_mesh_imports.md). The entity kernel records native
boxes, cylinders, spheres, cones, toruses, Boolean volumes (operation-time
operand snapshots for meshing plus a materialized result boundary for
topology), and connected
planar surface-loop volumes with cavity shells. Bounded `.geo` execution covers
Point/Line/Circle/Ellipse/Spline/BSpline/Bezier/Nurbs/Loop/Plane Surface/Surface/Ruled Surface/Surface Loop/Volume, Box/Cylinder/Sphere/Cone/Torus, BooleanDifference/Union/Intersection/Fragments
of those solids — operand groups accept multi-entity `Volume{a,b,…}` lists and
optional `Delete;` suffixes per group, N-way operations decompose the operand
arrangement into membership-labeled cells like OCC, result pieces preserve or
rebind operand tags under Gmsh 4.15.2's preserve-numbering rules (unmodified
operands kept, unique sole-image modifications rebound, shared-image and
multi-source pieces allocated fresh after the surviving maximum, explicit-tag
requests binding the first top-dim piece while the recoverable `_multiBind`
`Msg::Error` reports the dropped remainder like upstream), and `v[] = BooleanX{…}{…}` plus
`v() = BooleanX{…}{…}` capture the result list for later statements —
Translate of remaining native solids,
Dilate about a center, and coordinate-axis rotations by integer multiples of π/2
of native primitives; boxes remain axis-aligned. Explicit-entity `Translate`,
`Dilate`, arbitrary-angle `Rotate`, and `Symmetry` statements move Points and
the boundary-owned point sets of Curves, Surfaces, and explicit Volumes in
place with Gmsh's deduplicated shared-vertex semantics and exact ordered
matrix pipeline — Rotate runs Gmsh's three sequential translate/Gram-Schmidt
passes and Symmetry follows the `F = -2/p` plane form including the zero-normal
identity floor. `MultipleShape` lists follow Gmsh's grammar: a list may
contain `Point`/`Curve`/`Line`/`Surface`/`Volume` entities, `:` wildcards,
`Physical`/`Parent` selectors, and inline entity definitions, or be a single
nested `Duplicata`/`Boundary`/`CombinedBoundary`/`OrientedBoundary`/
`OrientedCombinedBoundary`/`PointsOf` action; the two forms cannot mix.
`Duplicata` reproduces Gmsh's shared `NEWREG` tag counters and per-curve
control-point allocation exactly, including the orphan control points that
move with the copy. Every enclosing transform ends with Gmsh's global
`Geometry.AutoCoherence` merge, and standalone `Coherence`/`Coherence
Point{...}` statements snap-and-merge on demand. Translational `Extrude
{dx,dy,dz} { ListOfShapes ExtrudeParameters }` and rotational `Extrude
{{axis}, {point}, angle} {..}` run Gmsh's built-in kernel
semantics for points, curves, and planar surfaces — signed generatrices
follow the reversed-record rules, the shared `NEWREG`/dedicated `NEWPOINT`/
volume allocation order is reproduced exactly (including the transient
surface tag burn, top-surface re-tag, and the axis-center point burned
after each swept-arc tag), and the returned list appends the
top/body pair plus lateral entities under `Geometry.ExtrudeReturnLateralEntities`.
Revolved points produce `Circle` arcs wired `[start, axis-center, end]`
with the `EndCurve` fallback normal, on-axis/zero/full-turn collapses return
the source tag with the unmerged copies left behind, and OCC generatrix
records transform with their copies.
Post-extrusion coherence merges directed curve records (a reversed copy joins
the surviving reversed record and rewires loops to `∓keep`) and compares
surfaces as sorted absolute generatrix multisets, so merged laterals drop
their body entry exactly like Gmsh. `Layers` (all three forms), `Recombine`,
`ScaleLastLayer`, `QuadTri*`/`RecombLaterals`, and `Using name[i]` parse into
per-entity meshing parameters; `Layers`/`Recombine` then drive the
structured sweep at mesh time (`meshGRegionExtruded`/`MeshExtrudedSurface`
parity: every swept corner is the `Extrude(u,·)` transform evaluation —
triangle generatrices sweep to prisms, recombined quadrilaterals to
hexahedra, non-recombined triangles subdivide prisms to tetrahedra through
the global phase-1/2/3 shared-diagonal pass with lateral-surface remeshing,
and `setAllVolumesPositive` fixes orientation). `QuadTriAddVerts` consumes
the actual lateral/top diagonals, retaining unconstrained prism/hex cells
and introducing centroid tetrahedron/pyramid fans at divided cells;
`RecombLaterals` controls free lateral recombination. `QuadTriNoNewVerts`
has its separate diagonal-selection kernel for one isolated source triangle or quadrangle
with normalized positive layer groups. General source categories and neighboring
region propagation remain pending. `ScaleLastLayer` and
`Using name[i]` remain mesh-inert outside their boundary-layer paths.
Extrude terms nested inside numeric entity-tag expressions execute natively;
bare nested shape-list blocks and Volume sources reject like Gmsh.
Boundary-layer and pipe extrusion remain pending. `Circle`/`Ellipse`
records store Gmsh's control points ([start, center, end] and
[start, center, major, end] respectively, with the three-tag ellipse form
duplicating start as major) plus the optional `Plane{..}` fallback normal,
and reproduce `EndCurve` arithmetic — including the `sys2x2`
multiply-by-reciprocal solve and singularity threshold — bit-for-bit.
Invalid arcs (unknown points, zero radius, non-cocircular circle, unsolvable
ellipse) fail at parse time where Gmsh logs and keeps the entity.
`Spline`/`BSpline`/`Bezier`/`Nurbs` statements store Gmsh's built-in-kernel
control-point records and report the shared `Nurb` type: `Spline` evaluates
as Catmull–Rom with linearly extrapolated ghost endpoints (cyclic ghosts
when the first and last control tags coincide), `BSpline` runs the
piecewise `mat` cubic matrices including the right-extremity reflection and
the small-count special matrices, `Bezier` runs full-list De Casteljau, and
`Nurbs` stores the float32-rounded `Knots {}` vector with inferred degree
`nknots - npoints - 1` and raw knot-interval bounds while evaluating but
ignoring `Order`; empty `Knots {}` produces the plain BSpline record, and
malformed knot vectors fail at parse time where Gmsh silently stores them.
All four evaluate bit-for-bit against the pinned binary — including its
compiler FMA-contraction patterns — along with their finite-difference
derivatives, second derivatives, and curvature, 10-sample bounding boxes,
multi-seed damped-Newton parametrization, scan-plus-golden-section closest
points, and `XYZToU` containment; reversed copies mirror the Nurbs record's
knots and bounds per `CreateReversedCurve`.
`Surface`/`Ruled Surface` filling types the first wire as triangular
(3 generatrices) or ruled (4) like `addSurfaceFilling`, and `In Sphere`/
`Using Point` store the sphere-center point. Curve-loop tags allocate from
their own namespace and members chain-sort by signed-endpoint connectivity
per `SortEdgesInLoop`. Arc and spline-family metadata survives transforms,
Duplicata,
coherence merges, retagging, and removal; meshing paths that cannot honor a
curve's geometry fail explicitly rather than approximating curves as chords.
The `.geo` meshing-constraint statements record Gmsh's `GEO_Internals`
setter semantics: `Transfinite Curve` stores the signed-type semantics of
`setTransfiniteLine` (a negative list tag reverses the distribution while
`coef` stays raw, and an entry truncating to 0 applies to every current
curve) over `Progression`/`Power`/`Bump`/`Beta`, the three `_HWall`
wall-height variants, and the grammar-only `Beta_Symmetrical` forms;
`Transfinite Surface` takes `Left`/`Right`/`Alternate*` arrangements with a
3- or 4-corner list validated only against surfaces that exist at execution
time; `Transfinite Volume` accepts 6- or 8-corner lists and silently keeps
the method for other counts; `TransfQuadTri` preserves actual surface
diagonals with centroid tetrahedron/pyramid transitions in six-face blocks
and collapsed five-face prisms, retaining interior hexes/prisms; compact
five-face prisms use their ordinary recombination branch like upstream;
`Recombine`, `Smoother`,
`MeshAlgorithm`, `MeshSizeFromBoundary`, `Reverse`/`ReverseMesh`,
`Degenerated`, and `Compound` (including the `MeshAlgorithm` suffix marker)
apply Gmsh's tag-0-wildcard and signed-lookup rules with the `{:}`/`"*"`/
`"all"` wildcards expanded over entities present when the statement runs.
`RelocateMesh`, `ReorientMesh`, and `RecombineMesh` validate their operand
lists but change nothing — no mesh exists mid-`.geo`. `Delete{…}` and
`Recursive Delete{…}` reproduce `GEO_Internals::remove` per entity in list
order: points and curves match by absolute tag, surfaces and volumes compare
signed (negative entries skip), removal is refused while a surviving entity
owns the boundary reference, recursive deletion pre-collects the transitive
boundary, and each removal decrements that dimension's counter only when the
tag was its maximum. Dangling loop records survive, physical groups keep
their stale member integers (a re-created tag resurrects membership), and a
`Physical` selector inside the list resolves through live members. `Delete
Embedded{…}` clears embeddings on the listed surfaces/volumes; the named
forms `Delete All|Model|Physicals|Variables|Options|Meshes|Struct`,
`Delete Field[i]`, `Delete <variable>`, and `Delete <name>~{expr}` follow
`ClearProject`, `GModel::destroy`, `resetPhysicalGroups`, and symbol-table
rules — `Delete Model` keeps physical names, `Delete All` clears them along
with every variable. `SetMaxTag` is an unconditional assignment under the
built-in kernel and `max(current, value)` under OpenCASCADE; `SetTag` fails
explicitly, matching Gmsh's always-unknown mid-parse model retag.
Transform failures are
atomic: malformed lists, unknown entities, nonfinite results, and
nonrepresentable implicit-solid transforms fail before mutation. Point-In-Surface embeddings force
the classified point to appear as a mesh node; Line-In-Surface embeddings recover the curve as an
interior constrained edge chain without creating a hole; Point-In-Volume embeddings
insert a Steiner vertex by a tet split; Line-In-Volume and Surface-In-Volume recover
interior edge chains and open planar triangle sheets, including sheets with holes,
as tet faces without removing volume. Numeric parameters, entity tags, and entity
lists in every supported geometry, Boolean, transformation, embedding, physical,
and periodic statement use the scanner's bounded constant-expression semantics,
including prior scalar bindings and pure numeric functions. Bounded numeric lists
support zero-based indexing, cardinality, copying, concatenation, selection,
whole-list append/removal, and indexed or selected mutation. Known lists expand in
field options, geometry/entity memberships, embeddings, Physical groups, and
periodic slave/master sets; entity ranges — literal or variable-backed — share
the list-size limit.
Boolean results own operation-time operand surface snapshots. An operand `Delete`
removes its visible volume, every native solid encoding for that tag, target volume
embeddings, and dimension-3 Physical memberships; empty groups and their names are
removed, while automatic tag counters remain monotonic. Deleted tags can therefore
be reused without changing an earlier Boolean result.
`SetMaxTag Point|Curve|Surface|Volume` follows the active factory: Built-in can set
or lower a geometric allocation counter, while OpenCASCADE only raises it. Allocator
reads use the greatest counter among activated factories, and primitive
allocation still accounts for occupied tags. `Box` and Cylinder/Sphere/Cone/Torus
boundaries are materialized in the native model exactly like Gmsh's OCC
layouts — rim/pole Points, closed-circle and degenerate edges, Cylinder/
Sphere/Cone/Torus lateral faces, Plane caps, and signed surface loops — and
Boolean volumes materialize their result boundary into explicit Points, Curves,
Curve Loops, Surfaces, Surface Loops, and shell-grouped Volumes matching Gmsh's
OCC output for every supported section pair: plane×plane (including coincident
same-domain imprinting and union/intersection face unification), plane×cylinder
axial sections, plane×sphere (latitude circles and meridian great circles),
plane×cone axial sections, sphere×sphere, and coaxial cylinder×sphere. Disjoint
solids materialize as separate component volumes sharing the operation's
snapshot; cavities attach as inner shells; a geometrically empty result binds
nothing. Pairs with no closed-form section — oblique plane×cylinder ellipses,
non-axial plane×cone conics, off-axis cylinder×sphere, sphere×cone,
cone×cylinder, cylinder×cylinder, torus sections, and every
tensor-BSpline/Bézier×analytic or tensor×plane combination — trace through the
generic marching-squares level-set section on the better-conditioned partner
chart and lift into shared-parameter fitted pcurves with periodic seam
unwrapping; genuinely degenerate cases (coincident same-domain faces, tangent
sphere contact, coaxial cylinders) still raise explicit errors.
`MeshSize {points} = value` and `Characteristic Length` store finite positive
constraints on existing explicit Points selected by `:`, bounded numeric expressions
and ranges, whole/selected numeric-list variables, or inline `PointsOf` blocks.
`PointsOf` accepts Point, Curve/Line, Surface, and explicit Volume entity blocks,
normalizes signed tags, and recursively selects boundary Points. Hole boundaries are
included; embedded entities are not. The direct model update is atomic, and
`API.mesh.set_size` invalidates its detached mesh cache only after a successful
update. The planar surface path extends the positive constraints
piecewise-linearly over its deterministic initial constrained triangulation;
generated straight-curve subdivision nodes interpolate their endpoint sizes, and
uniform constraints retain the exact constant-size path. Coincident PSLG inputs use
the smaller constraint. Boolean result volumes resolve `PointsOf` and `Boundary`
selectors through their materialized boundary like any explicit volume. Exact Gmsh
mesh topology remains pending;
nonpositive values and Gmsh's silent missing-Point behavior are deliberately not
claimed. Physical declarations
accept an explicit literal tag (including zero and negatives, as in Gmsh's raw
`(int)` cast), with an optional name, or a nonempty name with an
automatic tag from the global Physical namespace; an already-bound name resolves
to its existing tag (`setPhysicalName` semantics). Compound `+=`/`-=` modify
existing memberships (`+=` appends without dedup; `-=` deletes an emptied group
and is a silent no-op on a missing group), while `*=`/`/=` and `+=` on a missing
group are recorded errors — duplicate `=` declarations likewise stay recoverable
diagnostics rather than aborting the run. Physical Point accepts inline `PointsOf`;
Physical Point/Curve/Surface accept inline `Boundary` and `CombinedBoundary` over
Curve/Line, Surface, and explicit Volume entities, respectively. `Boundary` collects
immediate boundaries before physical membership is deduplicated; `CombinedBoundary`
keeps tags with odd multiplicity. Hole and cavity boundaries participate, while
embeddings do not. Boolean volumes answer boundary queries through their
materialized result shells; empty combined boundaries and unsupported
dimensions fail explicitly.
Model and session API queries return detached, sorted groups, memberships,
reverse memberships, names, and name-selected entities. Names are unique within one
dimension. Name removal and selective/all-group removal leave geometry intact, and
the global automatic Physical-tag counter remains monotonic across removals.
Those APIs also enumerate explicit entities, report the greatest
entity dimension, return direct or recursive boundaries with Gmsh-compatible
ordering, orientation, and combined-incidence cancellation, and return direct upward
and downward adjacencies. `is_entity_orphan` reports whether an entity lies
outside the transitive downward boundary closure of every highest-dimension
entity, matching Gmsh 4.15.2's embedding-excluding connectivity. These read-only queries preserve the session mesh cache and
exclude mesh embeddings from topology. Box and Cylinder/Sphere/Cone/Torus volumes expose their materialized
Gmsh-exact OCC boundary topology, and Boolean volumes expose their
materialized result boundary — kept operand-face regions rebuilt as Points,
Curves, Loops, Surfaces, and shell-grouped Volumes — so their boundary,
adjacency, and orphan queries resolve like any other explicit topology.
They also return exact bounding boxes for explicit straight-edge and arc
topology and
analytical native primitives, plus the union over a nonempty model. Boolean boxes
are derived from the owned operation-time result snapshot. Finite containment queries
select entities whose complete box lies inside the query box, do not enlarge a target
for its embeddings, and preserve the session mesh cache. Unlike Gmsh's OpenCASCADE
model, Tessella adds no shape-tolerance padding (`1e-7` in the pinned fixtures). It
rejects nonfinite boxes and dimensions outside `-1` or `0:3`, while Gmsh treats other
filter dimensions as an all-entity query. Materialized Box, Cylinder/Sphere/Cone/Torus, and Boolean
result subentities participate like other explicit entities.
Type queries classify the native entity families as `Point`, `Line`, `Circle`,
`Ellipse`, `Plane`, `Surface`, `Cylinder`, `Sphere`, `Cone`, `Torus`, and
`Volume` — `Surface` covering Gmsh's ruled and triangular filling records,
the analytic OCC names marking materialized primitive faces, and `Unknown`
marking degenerate apex/pole edges; the compatibility `get_type` call
shares the same implementation. Native
plane-property queries return detached unit-normal coefficients `[a,b,c,d]` for
`a*x+b*y+c*z=d`, oriented by the exterior loop. Other visible native types have
empty property vectors. Ordinary unpartitioned CAD entities have parent
`(-1,-1)` and no partition memberships; models without partition metadata or
assignments have partition count zero. Generated and imported partition entities
retain their actual parent/membership receipts. These metadata queries are
read-only and keep the session mesh cache intact. Imported `MixedMesh` partition metadata is
structural: `partition_data` carries the MSH 4.1 `$PartitionedEntities` records
(parent links, partition memberships, bounds, physical tags, and boundary or
embedded-curve relations) plus `$GhostElements` ownership lists resolved to flat
internal element indices, and `write_mixed_msh` re-emits both sections in ASCII
and binary MSH 4.1 — verified end-to-end by the Gmsh 4.15.2 partition-metadata
differential. The API now produces actual bare-Tet4 child/interface/ghost
entities; [partition scope](../../reference/partitioned_tets.md) records supported behavior.
[Complete Tri3 BRep](../../reference/partitioned_brep.md) additionally produces Surface
children and closed seam Curves; multi-Surface open seams retain actual
original borders. Remaining lower-topology, mixed/high-order and parallel
contexts retain their explicit guards.
Native geometry evaluation covers Points, straight Lines, Circle and Ellipse
arcs, explicit Planes, and the analytic OCC circle edges and
Cylinder/Sphere/Cone/Torus and Plane faces of materialized primitives.
It provides values, first and second derivatives, curvature, plane principal
curvatures and normals, physical-to-parametric conversion, parameter bounds,
containment counts, and closest-point projection through direct and synchronized
session APIs. Lines and arcs use `[0,1]`; arcs evaluate through Gmsh's
`InterpolateCurve` frame (bit-exact against the pinned release, including the
finite-difference derivatives and the compiled `sincos` fusion), and arc
physical-to-parametric conversion and closest-point projection follow Gmsh's
`parFromPoint`/`XYZToU` multi-seed Newton and scan-plus-golden-section search;
Planes use the deterministic Gmsh-compatible
orthonormal frame derived from their exterior loop. Physical Plane containment uses
the exact trimmed interior and excludes outer and hole boundaries, while parametric
containment uses the inclusive rectangular parameter bounds. Line closest points are
clamped to the segment; Plane projections are untrimmed. Materialized OCC faces
evaluate through the `ElSLib` formulas with OCCT's coefficient contractions and
periodicity, project through `Extrema_ExtPS` elementary-surface extrema (plane
orthogonal projection, revolution-surface seed lattices) with the
`XYZtoUV` Newton fallback, and classify containment through the
`BRepClass_FaceClassifier` wire chain — pcurve-bbox `UVBounds`, probing rays,
`Geom2dInt_GInter`/`IntConicConic` line-line and line-circle intersections,
and `TopTrans` edge transitions — where IN and ON both report inside for both
parametric and projected 3-D queries; unsupported pcurve kinds fail explicitly.
Queries are read-only and
reject malformed, nonfinite, implicit, degenerate, or unrepresentable geometry
instead of returning approximate fallback data. Other curved entities and general
CAD parametrization remain pending.
Point and straight-Line parameters can also be reparametrized on any explicit Plane,
including sources outside its topology or plane. This composes native evaluation
with orthogonal Plane parametrization. On materialized OCC faces, vertex
reparametrization resolves the first incident face-edge's stored pcurve and edge
reparametrization evaluates the stored forward (`which=0`) or reversed
(`which=1`) pcurve of edges lying on the face — `CurveOnSurface`'s PCurve2
semantics — falling back to the surface projector for sources off the face.
Native entities also own optional visibility and RGBA color state. Visibility
defaults to `1`, colors to `(0,0,255,0)`, and recursive setters walk only explicit
boundary topology. Both states follow retagging, are removed with their entities,
and leave the session mesh cache intact. Global model attributes own detached,
NUL-free string vectors under lexically ordered string names and are also read-only
with respect to the mesh cache. Finite Point-coordinate updates preserve all tag-owned
metadata and invalidate a synchronized mesh only after success; dependent native
Line and Plane queries immediately observe the new coordinates. Gmsh 4.15.2 retains
stale Plane parameter bounds in the measured equivalent update. Box and Cylinder/Sphere/Cone/Torus volumes
present their materialized OCC boundary entities, and Boolean volumes present
their materialized result boundary the same way.
The synchronized mesh API routes linear-simplex refinement through the canonical
uniform-refinement kernel and supports native mixed P1/P2 refinement to linear
Point, Line, Triangle, Quadrangle, Tetrahedron, Hexahedron, Prism, and Pyramid
children. It commits only after successful validation and resource preflight,
and returns detached storage. Whole-cache clearing is idempotent
and leaves model geometry intact. Entity-selective clearing removes only the cells
classified on the listed entities and the nodes they owned, retaining boundary-owned
nodes under their own classification as Gmsh 4.15.2 does; entities owning no cells
are no-ops. Point selections can remove actual Point15 cells in tagged caches;
boundary entities absent from a legacy tet-only cache remain no-ops.
It also
routes strict 12-/16-entry Gmsh row-major or native 4×4 affine transforms through the
canonical transform kernel, atomically caches a detached validated result, and
rewinds orientation-reversing simplex connectivity. Entity-selective transforms move
only the nodes classified on the listed entities and rewind only cells whose every
node moved, matching Gmsh 4.15.2's per-entity node storage on the flat shared-node
cache. Singular, nonfinite, malformed, unknown-entity, and output-invalid transforms
leave the prior cache unchanged. `remove_elements` drops listed public tags or every
cell on an entity while retaining nodes. Tagged caches preserve surviving labels;
legacy dense caches re-index their cells. `reverse` and
`reverse_elements` flip first-order simplex orientation with Gmsh's vertex
conventions, `reorder_elements` permutes an entity-local element block with Gmsh's
zero-based source-position ordering, `set_node`/`renumber_nodes`/`renumber_elements`
apply validated coordinate and label updates, with sparse renumbering on tagged
caches and dense permutations on legacy caches. `remove_embedded` drops embedding
records from parent entities, and `get_duplicate_nodes`/`remove_duplicate_nodes`/
`remove_duplicate_elements` report and repair exact-coordinate or same-entity
connectivity duplicates. `get_periodic` maps each entity to its periodic master
(or itself), `remove_constraints` is a validated no-op matching Gmsh 4.15.2's
per-entity meshing-attribute scope (periodic relations, embeddings, and Point
sizes are retained), `compute_renumbering` returns a reverse Cuthill-McKee
node renumbering over the shared-element adjacency graph for all or a selected
subset of elements, `optimize` runs the validated boundary-preserving
tetrahedral optimizer, and `set_visibility`/`get_visibility` track raw
per-element display state with Gmsh's unknown-tag semantics. The session owns a
multi-model list matching Gmsh 4.15.2: `model.add` always appends a fresh named
model and selects it (duplicate names allowed), `set_current` selects the first
slot with a matching name, `remove` deletes the current slot and selects the
last remaining one, and each slot preserves its geometry, mesh cache, and
element visibility state across switches. `get_current`/`set_current` and
`get_file_name`/`set_file_name` operate on the current slot, and
`model.set_visibility_per_window` plus `mesh.set_visibility_per_window` store
per-window display state. This is a mesh-only
operation: geometry and periodic relations remain unchanged, and the index-aligned
entity-classification snapshot is retained through the transform.
The remaining Gmsh 4.15.2 `model.mesh` surface is implemented through
discrete-entity storage and per-entity meshing attributes.
`model.add_discrete_entity` registers parametrization-free entities with
optional boundary dimTags, and `add_nodes`/`add_elements`/
`add_elements_by_type` attach tag-addressed node and element records that
share the model's non-dense tag space; `import_stl` loads the model file's
STL into a discrete surface. `create_topology` rebuilds BRep topology from
the mesh records, `classify_surfaces` groups discrete faces by dihedral
angle, `create_geometry` derives chord/PCA parametrizations for discrete
curves and surfaces, the homology calls emit GF(2) simplicial chain
generators inside new physical groups, and `compute_cross_field` fills a
session-owned view with a smoothed element-wise frame field.
The `.geo` layer reaches the same machinery: `Homology`/`Cohomology`/`Betti`
queue `addHomologyRequest` requests (bare `0:3` dims, `{dom}` and
`{{dom},{sub}}` list forms, `(dims){dom,sub}`) that run inside `Mesh n` like
`GModel::computeHomology`. `Mesh n`/`mesh_dim=n` mesh every entity of
dimension ≤ n through `_geo_mesh_model` regardless of entity count — vertex
parts (orphan `Point` entities included, matching upstream's per-entity
emission), graded curve parts, surface parts, and volume parts merge into one
execution mesh whose per-entity decomposition stays on
`GeoExecution.mesh_parts` for classified `model_to_mixed` projection — empty
domains cover the top-dimensional
entities, `Betti` stores nothing, and generators land in
`H_k{dom[,sub]}i`/`H^k{…}i` physical groups named and allocated like the
pinned binary (which itself drops the mesh on output — Tessella keeps it);
`CreateTopology{,a,b}`, `ClassifySurfaces{a,b,c[,d]}`, and
`CreateGeometry{,shapes}` dispatch likewise. `.geo` `Merge "file.msh"`
imports `GModel::readMSH`-style: elementary (MSH2, missing → tag 0) or
entity (MSH4) cell ownership becomes discrete entities holding their cells,
with MSH4 tags, node classification, parametric coordinates, and declared
boundaries preserved, physical memberships and names merged, and only the
simplex cells folded into the mid-file mesh (meshing the discrete entities
themselves stays unimplemented).
`set_transfinite_*` (curves, surfaces, and volumes), `set_recombine`,
`set_algorithm`, `set_smoothing`, `set_reverse`, `set_outward_orientation`,
`set_compound`, `set_size_at_parametric_points`, `set_size_from_boundary`,
and the size-callback pair are consumed by the generators: transfinite
curves drive surface and volume grids, surfaces route through TFI —
four-sided loops through the Coons grid and three-sided loops through the
`Mesh.TransfiniteTri` option — the legacy collapsed-quadrilateral `0`
algorithm by default, or the compact `1` patch —
smoothing steps run after filling, `reverse`/`outward_orientation` flip
entity meshes, compounds merge member entities into one classification,
per-entity sizes and boundary point sizes propagate through composed size
fields. Native tagged `set_order` converts catalogued family orders1–10
independently of the generation option; the legacy compact overlay admits
orders1/2. Public API smoothing applies only to Surfaces and reverse applies to
Curves/Surfaces; region-level setters are native no-ops. Direct `GeoModel`
volume attributes remain Tessella extensions. `set_order` retains the supported
legacy simplex P2 overlay that survives supported
refinement, transforms, renumbering, and optimization.
Its reference maps, inverse coordinates, location, orientations, keys and
connectivity-derived queries evaluate the retained Tri6/Tet10 nodes. Quadratic
simplex quality queries use actual affine derivative fields: nodal samples for
SICN/SIGE, Bernstein coefficients for scaled Jacobian, and adaptive Bernstein
bounds for determinant extrema and isotropy. Triangle area uses the order-five
rule; tetrahedron volume follows Gmsh's corner-volume convention.
Explicit-order nodal keys retain actual interpolation nodes independently of
the requested basis count. Nodal key metadata omits an incomplete group;
hierarchical metadata retains the submitted length with a `(0, 0)` tail,
following the distinct pinned upstream branches.
`recombine` pairs flagged entities' triangles into quadrangle records and
`split_quadrangles` splits them back, both on the entity's discrete record.
`get_periodic_keys` pairs master/slave periodic nodes into function-space
key sequences, and `optimize` accepts Gmsh's method names with entity
scoping through `dimTags`.
Native mixed caches retain the actual standard linear/full quadratic block
families and classification. They support order changes, affine transforms,
duplicate removal, deterministic partitioning, and uniform refinement (pyramids
yield four pyramids plus eight tetrahedra). Native higher-order factories
already use supported Surface geometry evaluation/projection. Unsupported
curved refinement and legacy-overlay placement contexts reject before mutation;
straight planar extruded faces and discrete geometry remain supported.
Planar/native bounded optimization, record-based quadrangle splitting and
recombination, Tri3 cross fields and selected non-simplex quality metrics
already exist. Remaining curved/hybrid contexts and unsupported quality
measures require their own implementations and qualification.
Read-only bulk cache queries return detached flat coordinates, MSH type blocks,
connectivity, and public node/element labels. Legacy caches use dense tags;
tagged caches retain their stored labels, including sparse tags. Numeric MSH
family query order is independent of internal block positions, and
whole-dimension element filters preserve each cell's public label. Known
fixed-node types absent from the simplex cache return empty blocks. A nonnegative
`tag` filters elements, types, nodes, and the type-funnel queries onto the
`(dim, tag)` model entity through the `model_to_mixed` classification snapshot
stored with the cache; `dim=-1` ignores `tag`, `include_boundary` appends
transitive boundary-entity nodes after the entity's own, and unknown entities
fail explicitly. `get_element` resolves one public element tag to its type,
connectivity, and owning entity, `get_node` resolves one public node tag to
its coordinates, owning entity, and stored or owner-parametrized coordinates, and
`get_nodes_for_physical_group` emits each member entity's own, transitive
boundary, and transitively embedded nodes as one sorted unique set.
`get_embedded` reports the model's embedding records for an entity and
`get_sizes` reports Point mesh sizes (zero elsewhere, matching Gmsh 4.15.2's
silent zeros). `get_nodes` reparametrizes every returned node
on the queried Line or Plane entity — one `u` or `(u, v)` per node — while
Points, Volumes, and all-dimension queries emit no parameters, matching Gmsh
4.15.2's unparametrized cases; `get_nodes_by_element_type` packs each repeated
node's parameters on its owning entity in entry order. This query selects the
element family across polynomial orders and includes each actual interpolation
node. Exact-type connectivity and reference queries keep their type filter.
Detached bulk/connectivity-derived,
Jacobian, orientation, and quality queries accept nondefault `task`/`num_tasks` and
return the contiguous Gmsh block slice (`begin=(task*count)÷num_tasks` through
`end=((task+1)*count)÷num_tasks`); quality validation is slice-scoped over the
requested tags, `task>=num_tasks` is the empty slice, and negative, zero-count,
or non-integer task arguments fail explicitly. Gmsh 4.15.2's unguarded quality
loop reads out of bounds for `task>=num_tasks` (observed `Unknown element 0`)
and its hierarchical orientation loop segfaults there; Tessella deterministically
returns the empty slice instead.
Connectivity-derived queries return repeated per-element node coordinates,
normalized or fast-sum barycenters, and edge/face nodes in Gmsh's local ordering.
The `primary` selector returns corner nodes only; full quadratic edge/face
queries include the associated interpolation nodes in Gmsh order.
Coordinate sums that cannot be represented as finite
`Float64` values fail explicitly.
Reference function-space queries provide actual- and explicit-order Lagrange
functions and gradients for every fixed-node Point, Line, Triangle, Quadrangle,
Tetrahedron, Hexahedron, Prism, and Pyramid type. Unqualified
isoparametric/Lagrange aliases use the input type's complete or serendipity order;
explicit numeric names use the complete family type. Hierarchical H1
functions and gradients cover orders 1:15 on Line, Triangle, Tetrahedron,
Quadrangle, Hexahedron, and Prism families and the order-independent Point
basis on type 15; order-one H1 values
repeat the reference family's vertex functions once per orientation, with Point H1
key metadata reporting order 0 and the verified zero Point H1 gradient (the pinned
release answers [1,0,0] there). Hexahedron H1 orientation counts use 8!, matching
the pinned release's basis count rather than its uninitialized-memory metadata
read. Pyramid and Trihedron hierarchical bases stay rejected: the pinned release
defines no Pyramid hierarchical family and no Trihedron basis. Hierarchical
H(curl) functions and curls cover orders 0:11 on Line, Triangle, and Tetrahedron
and orders 0:10 on Quadrangle, Hexahedron, and Prism.
Values use Gmsh's orientation-major layout. Hierarchical orientation indices are
lexicographic ranks of primary public node tags. Lagrange keys identify actual
stored interpolation nodes independently of the requested basis order.
Hierarchical H1/H(curl) keys follow Gmsh's
getKeys layout: vertex keys are node tags, edge and face keys are
global topology identifiers created lazily only for the requested type or element
and located at stable midpoints or centroids, and bubble keys are public element
tags. Key metadata reports owning entity dimension and
order for complete element-sized groups, with any incomplete hierarchical tail
retained as `(0, 0)`. Session-independent reference quadrature
covers every fixed-node Point, Line, Triangle, Quadrangle, Tetrahedron, Hexahedron,
Prism, and Pyramid type. `GaussN` preserves every Gmsh 4.15.2 economical table,
including Triangle through order 20 and Tetrahedron through order 21; higher
orders use Gmsh's tensor transitions, and Prism composes the matching Triangle
and Line rules.
Bounded `CompositeGaussN` rules use native Gauss--Legendre, Duffy, and
Gauss--Jacobi construction with checked point counts. Gmsh 4.15.2 defines no
Trihedron integration rule or Pyramid/Trihedron hierarchical spaces; their
explicit rejection matches the pinned release rather than representing a
missing parity implementation. `get_basis_functions_orientation` accepts nondefault
`task`/`num_tasks` (contiguous slice; `task>=num_tasks` is empty where Gmsh 4.15.2
segfaults); reference quadrature, basis-function, and key queries take no task
parameters in Gmsh 4.15.2 and neither do these.
Whole-cache edge and face creation assigns positive global identifiers to missing
primary cell topology in first-encounter cache order; legacy simplex caches visit
segments, triangles, then tetrahedra.
Manual insertion atomically attaches explicit positive identifiers to node pairs,
triangles, or quadrangles; face identifiers share one namespace across both face
types. Exact association repeats are idempotent, and later creation preserves manual
entries while filling missing primary edges and faces. Automatic candidates
start at the relevant catalog size plus one and skip identifiers already in use.
Edge lookup returns the same tag for either direction and orientation `+1` for
ascending node tags or `-1` for descending tags. Both face types preserve Gmsh
4.15.2's zero orientation result.
All-entity results are tag-sorted instead of exposing Gmsh's hash iteration; their
tag-to-node maps match. Query results are detached, and every cache replacement
invalidates both catalogs. Tessella deliberately rejects zero or conflicting
identifiers, repeated or unknown nodes, and malformed or partly invalid batches
atomically; Gmsh 4.15.2 accepts or partially applies those cases. Entity-selective
creation adds only the cells classified on the listed entities in canonical order,
matching Gmsh 4.15.2's `createEdges`/`createFaces` dimTags selection; entities
owning no cells contribute nothing.
Point-location queries use lazily cached deterministic lookup over simplex and
native mixed caches. Linear maps use AABB bounds; curved quadratic maps use
conservative candidate bounds and isoparametric inversion. They return public
element labels in decreasing dimension and increasing public tags, or the
first such match with detached type, connectivity,
and local coordinates. Segment coordinates use `[-1,1]`; triangle and tetrahedron
coordinates use the unit simplex. The strict search uses Gmsh 4.15.2's default
`1e-6` reference tolerance. Relaxed search widens it by decades through `1.0` and
stops at the first nonempty level. Scaled affine filters have exact-rational
fallbacks; segment and triangle off-span queries use stable orthogonal projection
instead of Gmsh's measured inversion artifacts. Cache replacement, refinement,
transformation, clearing, and model-invalidating mutations discard the locator.
`get_element` resolves a public element tag to its type, connectivity, and
owning entity through the classification snapshot; an unclassifiable cache
fails explicitly.
The immutable element catalog also owns family/order-to-type lookup and detached
property metadata for all 125 fixed types. The Gmsh-shaped API accepts canonical
family names case-insensitively and follows the complete-type fallback for an
unavailable serendipity type. Tessella returns its verified high-order-prism and
trihedron layouts where Gmsh 4.15.2's property call fails. Only special records for
which Gmsh reports zero-node metadata expose properties; the others fail explicitly.
Entity names are dimension-scoped metadata owned only by existing positive-tag
entities; names need not be unique, can be replaced or cleared per entity, and can be
removed by exact value across dimensions. Atomic retagging moves every live reference:
Point/Curve/Surface/Volume topology, Point sizes, Physical memberships, embedding
sources and targets, periodic slaves and masters, primitive encodings, Boolean-result
snapshots, the entity name, visibility, and color. Allocation counters remain
monotonic. Boolean operand tags remain operation-time provenance rather than live
references. This bounded model
uses positive `Int32` tags in dimensions 0 through 3. It deliberately differs from
Gmsh 4.15.2 by rejecting nonpositive retag targets, rejecting invalid dimensions,
ignoring names assigned to missing entities, and migrating names during retagging.
Ordered entity removal skips entities that remain on an explicit higher-dimensional
boundary or remain embedded in a surviving target. Recursive removal processes each
removed entity's explicit boundary down to Points; it does not remove embeddings.
The complete input is validated before an atomic commit, but dependency skips are
normal no-ops and request order remains observable as in Gmsh. Removed entities are
also removed from names, visibility, colors, and Physical memberships; empty groups
and names, target embeddings, affected periodic relations, primitive encodings,
Boolean-result snapshots, and construction loops made invalid by boundary recursion
are cleaned.
Counters remain monotonic. Tessella deliberately owns this mutation in its native
kernel; unlike Gmsh's model-only removal, a later CAD synchronization cannot recreate
the entity. Box and Cylinder/Sphere/Cone/Torus boundaries recurse through the materialized
shell; Boolean result boundaries recurse through their materialized shells the
same way, while the operation-time operand snapshots and component links are
cleaned with the volume. Gmsh's independent entity/Physical name maps and stale periodic-master
state after removal are not copied.
It does not yet claim a general OpenCASCADE BREP kernel, NURBS CAD of
unclassified topology, transformations of arbitrary CAD entities, or complete `.geo`
execution. The `.geo` scanner evaluates finite arithmetic constants, pure numeric
functions, comparison/logical/ternary operators, prior scalar bindings, and explicit
field/physical tags with resource
bounds. Finite `start:end[:increment]` lists — literal or variable-backed — are
expanded in recognized numeric field options and field selectors; entirely numeric
Physical memberships are
range-checked but remain geometry data. The executor runs
`If`/`ElseIf`/`Else`/`EndIf` and `For name In {start:end[:increment]}`/`EndFor`
with the built-in kernel's semantics (ranges evaluated once at entry, the loop
variable left at its first out-of-range value), plus a bounded `While`/`EndWhile`
extension that pinned Gmsh lacks. `Function name ... Return` registers a
zero-argument body — the statements up to the first `Return` marker, matching
Gmsh's token-level capture — and `Call name;` re-executes it in the shared
variable scope with bounded recursion depth; `Macro` blocks share the same
capture-and-call mechanism, names are identifiers or quoted
string literals, and redefinition, call-before-definition, stray `Return`, and
missing `Return` all fail like Gmsh. Number and string option reads and writes
resolve through the vendored Gmsh option table. Translational, rotational, and
twist `Extrude`
run as both a
statement and a side-effecting value term (`out[] = Extrude{..}{..}`,
`x = Extrude{..}{..}`) — the twist motion group binds translation, axis
direction, and point-on-axis in the order `GEO_Internals::twist` forwards to
`ExtrudeShapes`, and point sweeps materialize the `Spline` generatrix through
`Geometry.ExtrudeSplinePoints` (default 5) incrementally rotated-translated
control points. The scanner deliberately rejects
boundary-layer and pipe (`Using Wire`) extrusion forms,
`Fillet`/`Chamfer`, allocator reads after
untracked topology-changing declarations (tracked Boolean operand `Delete`,
`SetMaxTag` counters, and coherence-invalidating transform/Duplicata/Coherence/
Extrude statements stay live or invalidate correctly), and geometry-derived Physical
right-hand sides beyond the documented inline topology queries instead of pretending
to be a complete interpreter.

P4 currently covers validated, deterministic pairing of adjacent same-physical-tag
surface triangles into first-order quadrangles, with unpaired triangles and boundary
segments retained. `:greedy` accepts candidates in shape-score order; `:blossom` runs
Edmonds maximum-cardinality matching on the dual of eligible pairs, and `full_quad`
requires a perfect matching. It also covers one-level uniform refinement of linear segments,
triangles, and tetrahedra with Gmsh 4.15.2 child templates, shared lexicographic edge
midpoints, compacted unused nodes, parent-tag preservation, and atomic session-cache
integration. Normalized affine-line
transfinite parameters cover Gmsh's Progression/Power, Bump, and Beta laws plus
their HWall variants, with signed orientation and representability gates.
`Mesh.FlexibleTransfinite` scales declared transfinite counts by the
`Mesh.CharacteristicLengthFactor`/`Mesh.MeshSizeFactor` divisor (a single
upstream `lcFactor` under two names), applies the recombined-boundary
odd-count rule when the integrated density exceeds 0.75, keyed on
`Mesh.RecombinationAlgorithm`, `Mesh.RecombineAll`, and adjacent recombine-flagged
faces, and clamps the truncated count to the
endpoint-only curve Gmsh emits below two nodes. Three-sided
and four-sided planar transfinite
patches implement Gmsh's specific triangular and average-chord Coons interpolation
for already-discretized, count-matched boundary chains. Four-sided ruled surfaces
(`Surface`/`Ruled Surface` fillings) with genuinely non-coplanar boundaries mesh
as warped transfinite patches — the same Coons interpolation evaluated in 3-D,
audited by an exact orient3 boundary-simplicity pass, per-triangle nonzero-area
certification, an area-weighted orientation check against the ring's Newell
normal, and a fold audit on every shared grid edge; `Plane Surface` keeps its
planar requirements while `Surface … In Sphere` (and four concentric arc
generatrices, auto-detected like gmsh's `ruledSurface::checkSphere`) evaluate
the ruled surface's own `S(u,v)` for interior nodes — the `TransfiniteQua`
blend projected onto the sphere through the center at radius |S0−O| — leaving
boundary nodes on their true curves, including on non-coplanar boundaries and
inside transfinite-volume face grids; a corner reorder or degenerated boundary
skip is rejected precisely since it would desynchronize the evaluation frame. Four-sided grids can also be
emitted as Gmsh-compatible first-order quadrangles with exact projected
corner-Jacobian certification. Three-sided grids can also be emitted with
Gmsh's arrangement-dependent mix of first-order triangles and quadrangles,
including the shared alternate layout and
the central `Left` zigzag, with exact projected corner-Jacobian and atomic-coverage
certification. Three-sided ruled surfaces (`Surface` fills, including
`In Sphere` and concentric-arc sphere patches) interpolate their interior
through Gmsh's real-space `TRAN_TRI` chain — the interpolated Cartesian point
is inverted through `GFace::XYZtoUV` with the loose off-surface settings
(`Precision = 1e-3`, `MaxIter = 10`, fixed 9×9 restart grid, silent
last-iterate fallback) and re-evaluated as `point(Up,Vp)` on the ruled
parametrization (`TransfiniteTriB` plus `TransfiniteSph` sphere projection),
in both the collapsed and compact `TransfiniteTri` kernels. Positively
ordered eight-corner blocks
implement Gmsh's unrecombined six-tetrahedron transfinite volume subdivision.
The model path meshes every boundary face with the four-sided patch kernel
(required, matching Gmsh's incompatible-surface gate), reindexes each into its
canonical slot through the eight dihedral permutations, and interpolates the
interior with Gmsh's `transfiniteHex` Coons volume — six face interpolants
minus twelve edge interpolants plus the trilinear corner term — parameterized
by chord-length ratios along the s0s1/s1s2/s1s5 edge chains, with bitwise
shared-edge/corner certification, bitwise boundary-node reuse, and the
canonical conforming boundary split audited strictly outward. Affine blocks
retain the exact-dyadic remote-grid interpolation and a represented-volume
conservation audit on the kernel's direct path;
canonical triangular prisms implement both of Gmsh's five-face
tetrahedral paths, mapped onto the degenerate
hexahedral slot layout (`s3≡s0`, `s7≡s4`). The legacy collapsed-grid
subdivision (`Mesh.TransfiniteTri = 0`) meshes the two
triangular boundary faces with the collapsed-grid kernel (its node-count
corner rotation honored), reindexes all five face grids onto the canonical
slots, certifies every shared edge and corner bitwise, and interpolates the
interior through the same `transfiniteHex` Coons formula — curved, warped,
and ruled boundaries included — while the corner-only path keeps its affine
certification and represented-volume audit. The compact subdivision
(`Mesh.TransfiniteTri = 1`, upstream's `transfinite3`) meshes the triangular
faces with the compact equal-side lattice, expands each into the square
slots with upper-triangle slots welded bitwise onto the diagonal vertices,
keeps the distinct diagonal-plane interior evaluations unmerged exactly like
upstream, and emits the `SIM_7`–`SIM_12` template set (three tetrahedra on
diagonal cells, six on strictly lower cells) — boundary grids and GEdgeLoop
canonicalization match between the standalone surface meshes and the volume
face reads so shared entities weld bitwise. Both prism paths also emit
Gmsh's recombined five-face cells through `mesh_transfinite_prism`'s
`recombine=` mask: the collapsed layout accepts all five faces recombined
(wedge prisms plus `CREATE_HEX` interior hexahedra) or the three axial
quadrilateral faces alone (`CREATE_PRISM_1`/`CREATE_PRISM_2` pairs), while
the compact layout recombines with all three axial faces and free
triangular-face flags (`CREATE_PRISM_4` diagonal cells plus
`CREATE_PRISM_3`/`CREATE_PRISM_4` strict-lower pairs, with Gmsh 4.15.2's
observed `(c,a,g,f,d,h)` strict ordering); every emitted cell's tetrahedron
decomposition is certified against the unrecombined partition, the boundary
sheets emit type-3 quadrangles or outward triangles with exact coverage
audits, and every other partial mask fails with Gmsh's "Wrong surface
recombination in transfinite volume" diagnostic; positively ordered affine eight-corner blocks can also be emitted
as first-order recombined hexahedra with type-3 boundary quadrangles. The
six-face volume kernel carries Gmsh's full recombination decision tree on
`mesh_transfinite_volume`'s `recombine=` mask in canonical face order:
all six faces recombined emits one `CREATE_HEX` per cell with quadrangles
on every face; exactly one opposite face pair unrecombined emits the
matching prism pair per cell — `(F,T,F,T,T,T)`/`(T,F,T,F,T,T)` spanning
v/u through the orientation-fixed `MPrism` ordering Gmsh applies to the
literal macro tuples, and `(T,T,T,T,F,F)` emitting `CREATE_PRISM_1`/
`CREATE_PRISM_2` — while every other partial mask throws the same "wrong
surface recombination in transfinite volume" rejection. Each emitted cell
carries a certified tetrahedral shadow decomposition (checked
tet-for-tet against the reference six-tet partition where the tilings
coincide), the boundary audits emitted triangles and quadrangles against
the shadow's exterior faces, and both the affine path and the
`transfiniteHex` warped-face path share the emission machinery. Planar
polylines with an explicit oriented plane normal extrude to type-3 quadrangles
along left-normals, with optional convex-corner fans of first-layer triangles and
subsequent ring quadrangles. Their emitted coordinates receive scale-aware
planarity and exact projected corner-Jacobian certification. `periodic_identify`
validates and exactly snaps an explicit one-to-one translated node pairing;
`periodic_identify_affine` accepts Gmsh's row-major homogeneous representation and
certifies any finite nonsingular affine pairing with exact-dyadic cancellation
fallbacks. Both preserve node numbering, connectivity, and tags; the caller retains
the pair map and transformation. `MixedPeriodicLink` provides an owned persistent
representation of 0-D through 3-D entity transforms and compact node pairs;
Gmsh 4.15.2 itself only emits dimensions 0, 1, and 2, while dimension-3 records
from other writers round trip structurally. MSH2
retains aligned elementary-entity tags and its standard ASCII periodic section in
both file modes; MSH4 uses its ASCII or native-endian binary section, with
opposite-endian binary input decoded under cumulative resource limits. The CRC
is pair-order independent. `GeoModel` owns validated affine relations with one
master per slave, reusable masters, and master/slave chains or cycles; independent
relations may meet at corners. Planar surface meshing synchronizes boundary or
embedded curve subdivisions across each dependency graph through bounded remeshing
and exposes the certified node map through
the direct and session APIs. Bounded `.geo` execution accepts expression/list-backed
`Periodic Line`, `Periodic Curve`, and `Periodic Surface` statements —
`Periodic Volume` is a `syntax error (Volume)` like upstream's grammar —
covering `Translate`, `Rotate`, `Affine`, the transform-free
orientation-only curve form, and the `Periodic Surface j {c} = k {c}`
edge-counterpart form that derives a translation or rotation from the mapped
boundary vertices. Affine arity follows Gmsh's parser: curve transforms under
twelve entries report the arity error yet still record the orientation-only
relation, twelve-to-fifteen or over-sixteen entries run the endpoint check
and drop on the exact-16 storage requirement, while surface transforms need at
least twelve entries and zero-pad to the verbatim 16-entry record. Signed
entity tags resolve through `abs` for lookup and set the orientation flag
through the tag sign product; entity sets accept bounded ranges and numeric
list variables. Planar periodic
surface pairs require disjoint, affine-equivalent boundary and embedded topology,
either bounding one explicit volume or standalone in a multi-surface projection. Periodic volume relations are stored, reported, and carried
through retag/removal lifecycle as a Tessella extension — Gmsh 4.15.2 has no
`Periodic Volume` grammar production and its `setPeriodic` API silently ignores
dimension 3. Volume meshing
copies each master's facet topology to its slave
and certifies the resulting tetrahedron-boundary node map. `model_to_mixed` projects
a native planar triangle mesh into point,
boundary/embedded-line, and triangle blocks with MSH2 elementary ownership and MSH4
point/curve/surface classification. It retains signed outer/hole boundaries,
Point/Line-In-Surface cells, physical memberships and names, and
periodic curve/node links. Embedded points that split an embedded curve
remain point-classified while both adjacent line cells keep curve ownership. When
periodic directions meet at corners, their point relations use a deterministic
one-master-per-slave spanning
forest; the curve links retain every stored pair. The bounded CLI uses that
projection for periodic or embedded `-2` output. The dimension-explicit form
projects native tetrahedron meshes into point, line, surface, and volume blocks
after certifying the selected solid fill, with MSH2 elementary ownership and MSH4
entity classification. Explicit planar shells classify every tetrahedron boundary
face exactly once and retain signed outer/cavity surface boundaries. Nested
Point/Line-In-Surface constraints are certified against the sheet face complex, and
the sheet may contain interior loops. MSH4 retains the nested Curve-In-Surface
relation. Periodic explicit shells also emit the original surface maps and a
deterministic one-master-per-slave forest for their induced boundary point/curve
relations through MSH2/MSH4; the CLI uses this path for classified `-3` output.
Standalone periodic surfaces — pairs not bounding a volume — project through
the multi-surface `model_to_mixed` overload, which merges the per-surface
meshes on shared nodes, emits each shared entity's cells once, and serializes
the surface map plus its induced boundary links and any explicit curve
relations spanning the projected surfaces.
Gmsh 4.15.2 serializes
those entities and cells but no
Point/Line/Surface-In-Volume relation. `Plane Surface` transfinite
boundaries follow upstream `planeSurface`/`computeMeanPlane` semantics:
the declared plane comes from the first non-collinear triple of on-curve
boundary samples at 1/3 and 2/3 parameter — off-plane control points never
enter — and the patch projects side chains onto it for (u,v) bookkeeping
and interior interpolation while emitted boundary nodes keep true
positions (planar interior, warped boundary band). Transfinite volume
boundaries may therefore carry curved edges whose arcs leave an adjacent
face's plane; the boundary-fold audit certifies each emitted boundary
triangle by the incident tet's apex and rejects only a true
edge-through-triangle pierce, so benign inward/outward bulges mesh while
genuinely self-intersecting configurations — including ones Gmsh 4.15.2
emits silently — stay rejected. P4 does not
yet claim
non-affine CAD curve integration or size-map curve laws,
quasi-transfinite patches, general CAD parameterizations,
and corner-reordered fills (three- and four-sided ruled/spherical fills
are supported); unstructured `In Sphere`
surface meshing still interpolates on the
best-fit plane (gmsh projects interior nodes
onto the sphere — it needs the ruled
param-domain mesher),
volume/hybrid recombination beyond the
model-wired transfinite masks (`Recombine
Surface`/`Mesh.RecombineAll` now drive
recombined unstructured surfaces, patch
kernels, and five-/six-face transfinite
volumes through `execute_geo`'s MixedMesh
merge; `model_to_mixed` volume projection
now classifies recombined tet/hex/prism
parts end to end, and unstructured volume
hex-dominant recombination is untouched),
selective or
high-order refinement, coarsening, 3-D multi-wall boundary-layer fans, curved
periodic surfaces,
or allocator reads after untracked
topology-changing declarations. The
filled extrusion (`mesh_boundary_layer_filled`) certifies the remaining core with per-wall shell
and global fill volume identities and an interface tiling gate; its core engine
covers Delaunay-friendly caps (planar/primitive walls) directly and smaller
smooth caps through bounded exact-rational recovery — larger smooth caps fail
explicitly, naming both stages, rather than producing a defective mesh.

The external reference solve campaign remains tracked in [`ASCENT.md`](ASCENT.md); it is a
consumer-side validation track, not a substitute for the parity work above.

## Continuation priorities (2026-10-11)

The complete P1–P6 target remains open. The previous session's prepared Source
has been integrated into Main, with selected curved, periodic, matching,
compact-cap coverage and writer fixes. Follow the
[current handoff](HANDOFF.md#takeover-2026-10-11) for the actual integrated
checks, publication status and remaining work.

Published increments already add Curve CLI/version/binary/sizing controls,
list/model CSV/VTK export, recognized independent CAD roots and planar holes,
plane UV/rigid matrix chains, one periodic hybrid pair, embedded Point/Curve/Surface,
nonzero Pyramid Region batches, constant-tensor grids and bare/complete-Tri3
partition topology. Direct model MSH export, multiple Point/Curve constraints,
open partition seams and literal prismatic fill are implemented within their
linked scopes. Translated periodic pairs in separate Region components, the
explicit tensor API, atomic session merging and read-only CLI mesh checks are
also implemented. Proper unit-scale Cartesian STEP targets, endpoint-only
3–6-vertex retained planar sheets and atomic list-POS importing are implemented.
Direct product-usage STEP assemblies retain actual rigid placement graphs and
SI source/placement length transport. Actual view-time metadata/selection,
model-data kind reset bounds and atomic list/model representation replacement
are implemented. Connected hybrid Regions can retain translated periodic
copies while sharing literal Tri interfaces. The complete remaining checklist
and next prepared designs are in [the Devin handoff](DEVIN_HANDOFF.md). Broader
sheet/metric/native algorithm contexts remain genuine Source work.

Use small functional regressions for routine verification, then normally commit
and push verified implementations to `main`. Native-oracle sweeps, resource and
source audits, solver runs and the historical whole-public campaigns are opt-in.
Do not infer broad parity from a bounded regression. Continue the [concrete remaining implementations](HANDOFF.md#remaining-implementations-after-this-increment)
after publishing each verified increment. Algorithm, field, CAD, element order,
partition, format and post-processing scope remains open.

## Historical implementation record (through 2026-10-09)

The following records retain their original bounded scopes, counts and worktree
provenance. Pending or in-progress candidate states describe those checkpoints;
they are not the continuation queue. The 2026-10-11 handoff supersedes their next-step statements.

Synchronized API generation in dimensions zero and one is implemented in
`APIGenerate01.jl`, with detached preparation and atomic publication. Tagged
Point15/Line1/Line8 caches retain sparse source identity through queries and
supported mutations, with one authoritative source for mirrored records.
`APITaggedMutations.jl` reconstructs existing native boundary provenance for
dimension-one transitions and provides detached public-label renumbering.
Immediate `set_order` is independent of `Mesh.ElementOrder`. The raw session
field adapter leaves clipping/scaling to the shared 1-D evaluator.
Legacy higher-dimensional caches with nonempty native attached records have
no reliable allocation provenance, so the dimension-one transition rejects
that source state before mutation. Complete 2-D/3-D public tag tracking remains pending.
Tests, differential fixtures, and typed hashes live in
`test/interfaces/api_generate01_test.jl`, `validation/api_generate01/`, and
`test/artifacts/api_generate01_crc.txt`; release evidence is in STATUS.md.

The independent `QuadTriNoNewVerts` planner now handles one isolated source
triangle or quadrangle with only its three or four boundary vertices. A packed,
independently certified full-hex relation and three-state cap chain choose
conforming quadrangle-source faces without new vertices. Recombined laterals
retain earlier hexes and record the final unsliceable cell before introducing
its certified centroid fan. The true six-corner prism relation has 13 admissible
patterns; free triangular-source laterals use three existing-corner tetrahedra
per interval, while recombined laterals retain a prism. Triangular caps need no
diagonal chain, and this source category adds no nodes. One completed
operation plan drives the actual boundary and classified projection; no persistent
geometry-sensitive plan survives edits. A bounded exact convex-hull separation
certificate rejects uncertified layer intersections before publication.
The first bounded source grid contains two conforming Tri3 cells on a strictly
convex four-corner planar transfinite surface under axis-aligned normal
translation in either direction. A joined prism relation chooses the common
swept face once for the entire region, using the actual source-cell identities.
The actual source complex and strictly ordered column product certify all
cross-cell and cross-layer contacts. Free laterals emit `6N` Tet4 cells;
recombined laterals emit `2N` Pri6 cells; both use exactly `4(N+1)` nodes.
Direct indexed output avoids temporary coordinate-cell arrays and volume
coordinate welding. The assembled typed face complex additionally verifies
opposite outward cycles on every internal face.
The bounded 2-by-2 recombined TF3 source patch is implemented and verified.
Nine retained nodes and four actual convex Quad4 cells share
one interior source pivot. Actual sampled native three-node Line chains and
the complete source complex certify the axis-normal product, including
rounded straight-edge samples. Constant phase selections preserve physical
pivot diagonals and native corner-fan priority. Free laterals emit
`(24N-8)` Tet4 plus four Pyr5; recombined laterals emit `4(N-1)` Hex8 plus
twelve Pyr5, with exactly `9(N+1)` primary nodes and no added centroid.
Direct indexed volume/cap/lateral output and actual three-node projection
chains preserve complete boundary and P2 support identity. Both normal,
bounds-checked package gates pass 591,635 assertions; new and old resource
regressions and the full strict Gmsh differential pass on unchanged 422 inputs.
Actual P1 hex, pyramid, and prism Jacobian checks cover the whole reference
cell; positive tetrahedral partition volumes alone do not certify these maps.
The bounded two-quadrangle strip retains six actual boundary source nodes and
opposite native two-/three-node Line chains. A packed nine-state joined cap
relation selects both macro templates with one conforming swept shared face.
Free laterals retain `6(N+1)` primary nodes and at most `12N` cells. Recombined
laterals retain `2(N-1)` Hex8 and introduce exactly two representable terminal
centroids with four Tet4 and ten Pyr5 cells. Direct indexed output and actual
variable-width curve projection preserve source/cap and lower-dimensional
carriers. Independent saved native P1/P2 maps include warped Prism6 and Pyr5
faces. Actual P2 support graphs contain `30N+15` or `30N+31` nodes respectively.
Final normal bounds-checked package gates pass 641,183 assertions on both
supported runtimes; all six resource regressions, strict native replay and
affected API/curve differentials pass on unchanged 429 frozen inputs.
Larger source grids and neighboring-region propagation remain unfinished.
AddVerts also certifies actual retained factory cells. Newly constructed API
full-P2 maps pass complete reference-domain checks for all seven standard
families before publication, including the Pyramid14 rational map. Legacy
simplex mutation rebuilds prepare their P2 overlays before changing the cache.
These conversion checks do not implement native curved-CAD node placement.

P2 carriers come from actual classified primary edges and boundary triangles
or quadrangles. Simplex and native mixed refinement inherit actual child edge,
triangle and quadrangle supports through primary identity and sparse node-tag
maps; node and cell edits
preserve or remap them by primary identity. Quadratic boundary queries include
the requested entity's full boundary closure. Endpoint labels alone cannot
establish whether an edge lies on a curve, surface or volume.
Native mixed construction uses these supports for edge and face nodes after
compaction, retaining the original carrier even when a merged Point belongs
to another CAD entity's boundary.

Continue with the upstream category, pivot, neighbor-constraint, and layer-face
phases for source grids, mixed roots, collapsed columns, shared
regions, copied-source chains, and cyclic sweeps. Preserve source identities,
certify complete boundary tiling, and restrict centroids to verified unsliceable
cases. Gmsh's pointer-sensitive alternatives require measured admissible cell
sets and invariant checks instead of one accidental process result. The existing
precise blockers remain on these unfinished categories.

The bounded three-Quad source strip is implemented and verified: eight actual
boundary vertices, native four-/two-node chains, a coupled 27-state cap relation,
and three strictly representable terminal means under recombined laterals.
Preserve both simultaneous shared-face choices. Extend the category and
joined face-state propagation
using actual source incidence, one column matrix, complete source-complex and
stored-column certificates, and the existing whole-cell map checks. General
transformed grids, mixed roots and shared regions remain separate phases.
The catalog, solver, direct emission and classified projection are implemented.
Independent checks cover all 233,280 factory transitions and exhaustive short
paths under all six source-cell permutations. The new geometry suite passes
1,580 assertions and the API suite passes 75,709 on each supported runtime.
Sixteen saved primary P1/P2 captures certify actual maps and supports; all 24
new CRC records match across runtimes without repinning prior artifacts.
Finite actual terminal means near `1e308` use an exact overflow-only fallback;
1,996 permanent regression assertions pass on each line, including all 16
large-coordinate products, healthy bit parity and zero warmed allocation.
Final package gates pass 721,230/721,230 assertions on each supported runtime;
strict native replay passes all 146 scoped cases, the shared AddVerts
differential passes 32 cases and all eight resource gates pass on unchanged
438 frozen production/test/validation inputs and scoped index.

The bounded four-Quad checkpoint implemented: ten actual boundary
vertices, native five-/two-node chains and an 81-state cap relation coupling
three shared faces. Eight original and 16 geometric variants have independent
primary map/capacity/support proofs. Its preparatory source-only comparison passed
416 checks at unchanged tolerance. Geometry passes 5,607 checks on both
supported runtimes, including 192 actual finished products and 256 catalog-only
frames. All 8,398,080 production transitions and 6,400 scalar rank checks match
the independent export across separate 256-frame and 1,024-preference domains,
rather than their Cartesian product;
2,429 permanent short-path checks cover all 24 original source-cell orders.
The permanent API suite passes 133,284 checks on each runtime; focused wrappers
add nine retained-artifact checks and pass 133,293. All 24 new CRC rows agree across
runtimes, bringing the total to 193 (184 NoNew plus nine API01), with all prior
169 rows and both immutable tables unchanged. The full 170-case native differential
passes in 312.551s, and the new resource gate passes 14,958,057 assertions on each line,
including six P2 rows and 41 actual methods with no true `Core.Box`.
All ten resource gates pass 78,290,194 assertions with unchanged growth bounds
and 240 matching corresponding P1 rows and retained P2 audits. Normal bounds
package verification passes 862,550 assertions on each supported runtime,
in 30m53.1s/22m32.1s (wrappers 1,858.0566338s/1,357.1686771s), preserving
all 446 frozen inputs and the scoped index. The verified worktree is
`C:/tmp/tessella_nonew_four_quad_strip`, based on pushed `0f9601f`.
The twelve-field ranking initializer uses `Val(12)` to avoid a confirmed
13 MB fixed allocation while preserving exact factory and tie selection.
The dynamic rectangular Quad-grid implementation is wired into source
certification, physical face planning, indexed emission and classified
projection in `C:/tmp/tessella_nonew_rectangular_grid`, based on `78af21d`.
It retains actual original source identities and native four-Line chains,
and certifies a coherent strict convex regular disk with a Jordan boundary
before accepting strictly ordered axis-normal stored columns. Skew, trapezoid,
rounded and graded grids are admitted by the same actual-input checks.
B3 corners, adjacent-B2 edge cells and B0 interior cells share one physical
edge decision per interval. The planner uses finite immutable corner factories
and linear cap carry, without a global exponential state search or centroid.
For `F=ab`, `B=2(a+b)` and N intervals, recombined products contain
`F(N-1)` Hex8, `4F-2B` Tet4 and `F+B` Pyr5 cells. P1 and P2 node counts are
`(a+1)(b+1)(N+1)` and `(2a+1)(2b+1)(2N+1)`.
Twenty-four saved primary controls and independent actual P1/P2 map certificates
cover both lateral policies, normal signs, coordinate planes and graded sources.
Focused geometry passes 37,773 and API passes 162,172 on each supported runtime.
The permanent independent planner suite passes 25,471 on each runtime. Forty-eight
new native CRC rows agree across runtimes, giving 241 total rows: 232 NoNew and
nine API01. Previous 193 rows and both immutable tables remain unchanged.
V2 full strict replay passes all 194 cases; both rectangular resource gates
pass 8,483,845 assertions, 36 matching geometry/support/owner records and all
unchanged growth bounds. All 459 frozen inputs remain unchanged. A confirmed
boxed curve-parameter scan and repeated Mixed validation container growth are
fixed without changing original source parameters or validation semantics.
All twelve frozen resource gates pass 95,257,884 assertions; corresponding
geometry/support records match across runtimes. Full normal bounds-checked
package tests pass 1,089,298 assertions each on Julia1.12.7 and1.13.1;
all459 frozen inputs and index guards pass.
Upstream primary pointer minima are not public-tag minima. Native original
source-column ordinal ranking is consistent across eligible terminal caps and
interior shared laterals; saved upstream products are checked for existence of
one global rank rather than pinned to one process's free connectivity.
Verified and pushed `5479d73` extends the actual source certificate to arbitrary-length
one-cell-wide recombined B4 strips, with at least five source Quads. One
terminal mean per original cell supplies a certified seven-cell fan; earlier
intervals remain whole Hex8 cells. Checked capacities, shared boundary sheets
and actual primary/support carriers use the same dynamic-grid interface.
For M source cells and N intervals, the family counts are 2M Tet4,
M(N-1) Hex8 and 5M Pyr5; primary and quadratic node counts are
2(M+1)(N+1)+M and (12M+6)N+14M+3. The implementation and its permanent
geometry/API, strict differential and resource checks passed in
`C:/tmp/tessella_nonew_b4_strip`, from verified and pushed `9806d5b`.
Both supported runtimes passed 1,311,533 package assertions, the strict replay
passed 206 cases, and all 14 resource gates passed 101,383,766 actual checks.
The preserved free B4 checkpoint in `C:/tmp/tessella_nonew_b4_free` completed
physical face propagation before final factory dispatch. An actual retained
problem emits its certified mean-centered fan in any interval, including
nonterminal intervals and later factory-eligible masks. Node/cell admission
reserves `V(N+1)+MN` and `12MN` before level/column allocation. The permanent
factory/fan/preflight tests passed 58,593 on each supported runtime; complete
geometry/API/P2, strict and resource release verification was still pending at
that checkpoint. Later selected retained/direct checks are recorded in the
2026-10-10 handoff and do not qualify the whole Root V24 or release V6 integration.
B1 categories, other source topologies, transformed products, mixed roots and
shared neighbors/regions remain unfinished phases with precise blockers.

That preserved joint candidate implemented geometry-preserving native public
label plans, Point identity binding before record cleanup and API recombination
allocation/angle contracts. Its combined actual AST scan passed 234 bodies
on both supported runtimes with no Core.Box. Final joint package, strict and
resource release checks were pending at that checkpoint; subsequent scoped
recombination evidence and remaining callers are tracked in the 2026-10-10 handoff.

The historical isolated `C:/tmp/tessella_onlyempty_higher` checkpoint addressed
checked per-entity products and higher generation reuse/OnlyEmpty. Repeated 2D
Curve primary retention and global quadratic elevation of independent discrete
Curves were unfinished there. Later selected lifecycle and retained-generation
checks are recorded separately in the 2026-10-10 handoff; complete affected public
suites and final combined verification remain required. Actual 3D Source/cap/lateral
ingestion, generation completion status and extruded-region phase priority must
follow the pinned independent authority.

Native curved-CAD P2 placement/refinement, remaining higher-dimensional public
tag lifecycle, general duplicate-Point admission/lifecycle, cross-Surface
periodicity, meshing algorithms and fields, broad formats/API, and UI/postprocessing
remain unfinished broad tracks. The corrected curved and periodic candidates
require whole public qualification; already verified bounded Point and retained
controls do not close the general tracks. Unsafe raw native P2 fixtures that crash
the pinned Gmsh library remain recorded oracle gaps.

## Verification discipline

Every change follows:

`spec → independent oracle → implementation → CRC test → bounds-checked recheck`

Independent evidence includes exact-rational predicates, analytic area/volume,
Euler/manifold/link invariants, empty-circle/sphere checks, PLC facet conservation,
quality monotonicity, MSH round trips, and Gmsh cross-validation. The mandatory gates
are:

Run them with Julia 1.12.x and Julia 1.13.x, the supported runtime lines:

```sh
julia --project --check-bounds=yes -e 'using Pkg; Pkg.test()'
julia --project --check-bounds=yes validation/run_all.jl
```

The aggregate validation launches the Gmsh 4.15.2 size-field, constant-range,
geometry-expression, numeric-list, spatial and explicit-topology Point-mesh-size,
dynamic-tag/`SetMaxTag`, model-topology, model-entity-identity,
model-entity-removal, model-spatial-query, model-entity-metadata,
model-entity-evaluation,
model-entity-state,
uniform-refinement and session-cache lifecycle, whole-mesh affine transformation,
bulk and connectivity-derived node/element data queries,
cached automatic/manual global edge/face topology creation, insertion, and lookup,
cached simplex point-location and local-coordinate queries,
cached linear-simplex element-quality queries,
fixed element type/property and fixed-family reference-quadrature lookup,
four-sided transfinite, straight and curved transfinite curve-law/HWall,
unrecombined/recombined three-sided transfinite,
recombined-quadrangle, affine transfinite-volume, affine and curved/warped
five-face-prism in both the collapsed and compact `Mesh.TransfiniteTri`
subdivisions (explicit and auto-detected corners, loop-sign
canonicalization, and Gmsh's matching "Incompatible surface" rejection),
recombined five-face-prism masks in both subdivisions (ordered
prism/hexahedron connectivity, per-face boundary sheets, and the invalid
masks' matching "Wrong surface recombination" rejections),
recombined six-face volume masks (all-hex, all three opposite-face-pair
prism patterns, per-face triangle/quadrangle boundary sheets, and the
invalid masks' matching rejections), and
recombined-hexahedron differentials, plus native `.geo` and projected
single-/two-direction periodic surfaces, embedded, reusable-master/chained, and
expression/list-backed periodic curves, low-level translation/rotation-periodic curves
and planar periodic explicit-volume boundaries with the MSH2/MSH4 lifecycle, and
classified Point/Line-In-Surface MSH4
projection and embedding-metadata round trips, plus the classified
Surface-In-Volume MSH2/MSH4 lifecycle with nested point/curve constraints, as
well as the holed-sheet lifecycle, as required bounds-checked children,
together with the P6 t1-square, OCC-cylinder, OCC-cone, IGES-128 bilinear,
Boolean snapshot/Delete lifecycle, and 2-D boundary-layer differentials. A missing or
wrong-version Gmsh runtime, a failed probe, or a parity mismatch makes the
aggregate command fail.

See [`DEVELOPMENT.md`](DEVELOPMENT.md) for the non-negotiable anti-false-positive
rules and [`STATUS.md`](STATUS.md) for the last measured gate.

The frozen October 3 increment passes the Julia 1.12.7 package gate with
453,047/453,047 assertions and Julia 1.13.1 with 453,085/453,085, including
38 optional source-provenance checks. All 67 original aggregate child drivers
passed through exact resumptions: prefix 10 + A 11 + B 23 + C 23. This was not
one uninterrupted aggregate process. The five original analytic benchmarks and
the final coax forensic probe also completed.

## Standing acceptance case

The enclosure/coax feed-through remains the reason-to-exist regression. gmsh 4.13.1
and 4.15.2-git leave its solid regions empty; Tessella reconstructs a conforming,
tagged, all-filled native mesh which is loadable and solvable in ASCENT. The package
regression is in `test/` and the external proof chain is in `validation/` and
[`ASCENT.md`](ASCENT.md).
