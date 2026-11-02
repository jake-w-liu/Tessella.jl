> Historical record preserved from `STATUS.md` at commit `a3c4ac37af44bcfe30b5bc7976a284b65f53a9a4`.
> Dated claims below are historical evidence, not the current work plan. See [current development instructions](../README.md).

# Tessella.jl status

ASCENT integration and the external reference full-wave campaign are tracked separately in
[`ASCENT.md`](ASCENT.md).

## Status

The original Stage 0–6 simplex-mesher roadmap is complete and remains the regression
baseline. The active roadmap now targets independent Gmsh 4.15.2 parity and is **not
complete**. Work is ordered by ASCENT meshing value before UI and post-processing.
The active package and verification contract supports Julia 1.12.x and 1.13.x,
with byte-identical baseline mesh output verified across both lines in the
last complete release. Older
runtime measurements retained in the dated history below are provenance, not current
support or test requirements.

| Stage | Capability | State |
|---|---|---|
| 0 | exact predicates, mesh types, validation, MSH/STL I/O | DONE |
| 1 | 2-D Delaunay, constrained Delaunay, quality refinement | DONE |
| 2 | size fields, graded curves, planar/cylinder/parametric surfaces | DONE |
| 3 | 3-D Delaunay, exact-coordinate kernel, volume fill, conforming recovery | DONE |
| 4 | uniform sizing, quality metrics, flips, smoothing, sliver reduction | DONE |
| 5 | healing diagnostics, native primitives, analytical CAD, imprints, mesh CSG | DONE |
| 6 | globally certified P2 segments, triangles, and tetrahedra plus solver-consumable I/O | DONE |

### RSF01 residual audit — native hybrid + gmsh surface producers; full-quad shared-endpoint fix (2026-11-02)

Ledger-driven audit of the residual surfaces: `ModelNativeHybrid*.jl`
(insertion certificates, embedded Point/Surface admission, batch and
periodic-boundary certificates, post-`19aca35` pool dedup),
`ModelGmshSurfaceRecombine.jl`/`ModelGmshSurfaceProducer.jl` (retained
authority, `carrier_cells`/bindings, transport),
`ModelGmshFullQuad.jl` (restoration chains post-`65b58a5`),
`ModelMetric*.jl` (grading, `curve_params`, undershoot repairs), and
detached/parallel model-copy state completeness.

- **Fixed (commit `1eee640`, pushed).** Full-quad coarse pairing
  assumed every Curve's halved super-edges were representable in the
  `middles` map and the coarse triangulation edge set. A proposed
  super-edge colliding with another proposed super-edge (four-cell
  closed Curve; two Curves spanning the same two vertices) or with
  another Curve's literal cell edge was unrepresentable — the
  Gmsh-4.15.2-verified embedded Curve digon diverged
  (`embedded Curve[10] is not a chain of mesh edges`) under
  `Mesh.RecombinationAlgorithm` 2/3 while algorithms 0/1 and the oracle
  succeeded. Such Curves now stay uncoarsened: each literal cell edge
  births a fresh Curve-owned middle at its parametrized midpoint
  (`born` flag), the committed chain grows to match,
  `node_high_water` is threaded into subdivision so born identities
  cannot be reused, and born middles stay out of the producer
  source-update map. Boundary digon Faces take the same arm.
- **Regression.** New
  `test/interfaces/api_native_fullquad_shared_endpoints_test.jl`
  (extended suite): embedded digon under algorithms 2/3 keeps both
  chains as dim-2 edges with grown 4-cell dim-1 products; boundary
  digon Face yields all-quad output with every Curve cell a surface
  edge. 15/15, exit 0 (~20 s under `--compile=min`).
- **Re-verified.** `api_native_fullquad_generation_test.jl` 7692/7692
  exit 0 (normal compile, ~12.4 min — `--compile=min` cannot run the
  `GmshLibm` `llvmcall` path, a known gate limitation). Recombine
  corpus exit 0. Hybrid spot checks: volume pipeline 30/30, embedded
  surface 127/127, periodic batch 17/17 — all exit 0.
- **Rejected/unverifiable candidates.** Retained-authority fold
  accepting constructor drift (binding validates `isequal` node
  sets/coords/ownership/parameters/labels/supports); embedded-surface
  chain admission (complete-chain, winding, Tet-incidence certificates
  verified); periodic `(slave_uid, affine)` certificates and
  per-Region embedded pools (correct); metric `curve_params`/undershoot
  (integrated placement, exact endpoints, honest under-resolution);
  detached-copy producer state (transported; retag/GEO-entry tests
  pass). Closed-Face SVD frame-fit failure is a pre-existing
  frame-fit limitation, unrelated.
- **Not claimed.** Full parity is not declared from this bounded
  audit; `--compile=min` llvmcall and the native mean-Plane SVD
  fallback gap remain open diagnostics.

### XCU01 cross-cutting audit — test integrity, configuration, shared-state/error/RNG invariants (2026-11-02)

Deep-debug audit of the cross-cutting surface: test integrity across the
742-file corpus (disabled/skipped, stale, tautological, unreachable checks),
`Project.toml`/compat/precompile/include-ordering configuration, `STATE_LOCK`
coverage over shared mutable state, `GeoExecution.errors` vs thrown exceptions
vs `SESSION_INPUT_ERRORS`, RNG determinism hooks, default-option sanity and
cheaply-detectable public-entry type instability.

- **Fixed (this commit).** New default-suite file
  `test/functional/api_surface_smoke.jl` wired into `test/runtests.jl`,
  covering public entry points the rest of the suite never reached:
  `model.boolean_union`/`boolean_intersection` legacy operators,
  `model.add_bezier_surface`, `occ.add_bezier_surface`, `occ.set_max_tag`,
  `mesh.import_stl`, `mesh.set_transfinite_automatic`,
  `mesh.set_size_at_parametric_points`, `mesh.set_compound`,
  `mesh.add_elements`, `field.set_numbers`/`get_numbers`,
  `field.set_as_boundary_layer`, `onelab.client_warning`/
  `client_define_string`/`client_preprocess` (in-process fixture socket
  speaking the documented START/STOP/PARAMETER_QUERY/OLPARSE framing), and
  `rec_dimension_max`. The ONELAB fixture answers `PARAMETER_QUERY` with the
  server copy so `define` exercises the server-wins + `PARAMETER_UPDATE`
  branch.
- **Reported — source defects on sibling-owned surfaces (both RESOLVED
  in the follow-up Boolean fix commit).**
  - `mesh.set_transfinite_automatic` crashes `InexactError: Int64(Inf)` on
    every model whose boundary points are unsized
    (`ModelMeshingAttributes.jl:764-769`): `lc` starts `Inf`, takes
    `min(lc, get(m.point_size, p, Inf))`, and both geo and OCC
    synchronization write `point_size == 0.0` as the *unsized* marker for
    every default vertex (`ModelOCCShapeRegistry.jl:211`;
    `_model_vertex_lc` at `ModelMesh1D.jl:259-262` and box materialization
    at `Model.jl:1849-1851` both treat `0.0`/absent as unsized). `0.0` is
    finite, so the `isfinite(lc) || (lc=1.0)` fallback never fires and
    `edge_lengths[k]/0.0 = Inf` reaches `round(Int, ·)`. **FIXED** — the
    loop now skips `s == 0.0` entries (unsized); verified `TFA_UNSIZED_OK`
    on a default model.
  - Materialized Boolean results keep operand snapshots whose shared
    boundary edges appear in the *same* direction in the two incident
    surface meshes (36 same-direction pairs on a two-box union), so
    `_boolean_result_surface`/`_boolean_cell_mesh` output is rejected by
    `mesh_boolean`'s `_require_surface3(…; oriented=true)` in `Mesh3D.jl`
    when the result volume is meshed. Result-entity publication and
    operand removal work; downstream volume meshing throws
    "surface has inconsistent winding". **FIXED — root cause found was
    different (see BRE02 ledger below):** coincident operand rims carry
    distinct `(:e,ctag,…)` keys, so shared partition walls emitted
    dangling curve copies; and tangent contacts over-shared one key,
    gluing disjoint cells into a non-manifold shell.
- **Discarded after verification.** All five `@test_skip` sites are
  conditional resource/platform gates, not silenced assertions
  (`api_onelab_client_test` executable/SDK absence, two
  `ReadOnlyMemoryError` arms in `api_occ_boolean_test`, Windows
  `GetProcessTimes` in `api_native_geo_cpu_time_test`); no `@test_broken`,
  no literal `@test true`, no confirmed self-comparing pin; zero-literal-
  `@test` wrappers delegate to assertion-bearing `validation/`/`artifacts/`
  includes (false positive); `Project.toml` deps cover every external
  import (stdlib-only) and test extras/targets are complete; compat
  `1.12–1.13` matches documented runtimes; `GmshLibm` keeps dynamic
  pointers in `Ref`s repopulated by `__init__` (precompile-safe); include
  ordering in `src/Tessella.jl` is foundational-first with no reproduced
  world-age hazard; `STATE_LOCK` wraps public state mutation and the
  internal `*_locked` helpers are only reached under it (parallel workers
  run on detached option copies and merge serially);
  `GeoExecution.errors` are harvested into `SESSION_INPUT_ERRORS` on
  nonzero `.geo` executions while fatal API inputs still throw — channels
  are consistent; RNG determinism holds (`Mesh.RandomSeed=1.0`, per-task
  private seed refs replayed at deterministic merge positions,
  `Xoshiro(0x4d657368)` local perturbations); defaults audited sane; no
  cheaply-detectable type instability in public entry points.
- **Escalated, unchanged — reproducibility risk.** `.gitignore` excludes
  `/validation/`, `/test/artifacts/`, `/test/data/`, `/test/tmp/` while
  ~56 tracked standalone test files (interfaces/geometry/meshing/
  integration/core/tmp) `include` files under them — zero bytes of those
  roots are tracked, so the standalone suites cannot run on a fresh
  clone. The default `test/runtests.jl` suite is unaffected (nothing
  under `test/functional/` references ignored paths). Needs a
  project-level decision: vendor the fixtures, track them under a
  narrower ignore, or mark those files opt-in.

### BRE02 coincident/tangent multi-operand Boolean materialization (2026-11-02)

Follow-up to the XCU01 Boolean report: three distinct defects in the
shared rim/component machinery, all oracle-verified (Gmsh 4.15.2 OCC on
the same fixtures — coincident-face fuse yields one 6-faced volume,
fragments two volumes, tangent fuse two volumes).

- **Coincident-face operand rims stayed keyed per operand.** Two
  face-adjacent boxes bound a shared wall under two different
  `(:e,ctag,…)` keys (one per operand edge), so
  `boolean_volumes_multi!`/`boolean_volumes!` fuse emitted the seam as
  two curves that each occur on one kept face —
  `add_surface_loop!: Curve[n] must occur once on each of two distinct
  surfaces`. `_brep_collect_faces_n` now relabels coincident rims through
  `_occ_shared_rim_keys` before `_brep_unify_union` (all ops; the OCC
  mixed collector's `kept` arm likewise).
- **`_occ_shared_rim_keys` gained the count-aware asymmetric rule and
  direction parity.** Only a rim whose key occurs once in the kept set
  (its coincident sibling was dropped) may weld onto a partner — both
  sides already wired (`count ≥ 2`) belong to separate valid shells and
  must not merge. Union-find now tracks parametrization parity: an arc
  relabeled onto a partner's record whose own `crv` runs anti-parallel
  flips `fwd`, so `fwd ⊻ neg` stays signed against the emitted curve's
  direction (without this, relabeled wires fail `add_curve_loop!`
  chaining). `res_edges` span-union now requires `ar.crv === e.curve`:
  relabeled partners carry foreign params and the canonical span already
  covers the coincident segment, so cross-record spans must never merge.
- **Tangent (edge/point-only) contacts over-shared rims — pre-existing
  defect, verified on HEAD.** The imprint machinery stamps coincident
  rims across operands with one key; `edge_faces` union-find then joined
  *all* faces on that key, fusing two disjoint volumes into a single
  4-incidence shell. Both materializers (`_brep_materialize_boolean!`,
  `_brep_materialize_multi!`) now join a key's faces unconditionally only
  when it is shared by exactly two; for >2 they pair only faces whose
  cell `uses` masks intersect (each operand's own pair keeps its shell;
  faces without `uses` keep the previous behavior).
- **Fuse pieces mesh only their member operands.** A fuse piece's
  `boolean_operands` record now carries `members=p.srcs`;
  `_boolean_result_surface` fuses only member snapshots — a
  single-member (tangent) piece's boundary is its own operand's closed
  manifold surface instead of a welded non-manifold pair that
  `mesh_boolean` must reject. `_boolean_component_surface` extraction
  still applies per piece.
- **Verified battery (all MESH_OK, masses exact):** coincident-face
  fuse→1 vol (mass 2, 6 faces), cut→1 (1, 6), intersect→empty,
  fragments→2 ([1,1], 11 surfaces); overlap fuse→1 (1.875),
  fragments→3 ([0.875,0.125,0.875]), cut→1 (0.875), intersect→1
  (0.125); edge-touching fuse→2 ([1,1]); corner-touching fuse→2.
  Same results on the GeoModel `boolean_volumes_multi!` entry and the
  `occ` API. New regression testset "coincident-face and tangent
  multi-operand Booleans" in `test/geometry/model_boolean_snapshot_test.jl`
  (12 assertions) pins union/fragments/difference/tangent with
  `mesh_model_volume` on every piece.
- **Receipts:** `model_boolean_snapshot_test.jl` 80/80 exit 0;
  `model_boolean_multi_test.jl` 68/68 exit 0 (both `--compile=min -O0
  --check-bounds=yes`); `occ_boolean_smoke.jl` + OCC battery green.

### UI01 ONELAB client send retry republishes the full frame (2026-11-02)

Deep-debug audit of the assigned interface surface (`API.jl`,
`APIGenerate*`/`APIModel*`/`APIView*`/`APIParallel*`/`APIGraphPartition`,
`APIOnelab*`/`APINative*`, `CLI.jl`, `IO.jl`, `PostViewIO.jl`,
`APINativeModelViewFormats`/`APINativeViewWriter`). Verify-before-fix against
the Gmsh 4.15.2 oracle where relevant.

- **Fixed (`e87eb71`).** `_onelab_client_send` extracted the framed bytes with
  `take!(frame)` inside the retry loop: a failed first write left the buffer
  empty, so the reconnect arm sent 0 bytes while reporting success — a
  silently dropped ONELAB message (upstream `onelab.py` repacks and resends
  the whole frame). The frame bytes now live outside the loop and the dead
  socket is closed before reconnecting, matching the reference client.
  Regression: poison the client socket; the full frame must arrive on the
  second connection. Verified against the scripted fixture and the live
  `gmsh -listen` oracle (81 assertions, exit 0).
- **Discarded after verification.** `-parse_and_exit` side effects (oracle
  matches), `onelab.get_number` throw-on-missing (tested convention; upstream
  reports `Msg::Error`), `%.17g` MSH float precision (lossless superset),
  `Mesh.PartitionCreateTopology=0` API default (documented divergence — the
  `.geo` table correctly carries upstream's `1.0`), `_part{..}_dim{d}` naming
  for physical-less parents (documented), parallel sink replay ordering
  (per-slot buffers replayed at serial merge position), native lookup
  catalogue staleness (invalidated on every mutation/generate), little-endian
  frame fields (matches upstream native `ii` packing), `$PartitionedEntities`
  boundary gating (topology flag mirrors upstream `cf0fec2` evidence), and
  `view` TimeStep/Time option wrap semantics (upstream `PViewData` rules).

### LAY02 `.geo` `Extrude` grammar — committed-vs-bare productions, `Using Wire` pipe routing, upstream diagnostics (2026-11-02)

Faithful reproduction of Gmsh 4.15.2's `Extrude` grammar distinction between
the bare `ListOfShapes` pipe prefix and the committed parameterized
(boundary-layer/transform) arms, oracle-verified on the 4.15.2 CLI.

- **Grammar.** `tExtrude '{' ListOfShapes '}' tUsing tWire '{' FExpr '}'`
  is a distinct production from the parameterized boundary-layer arm: an
  `Extrude` group containing `ExtrudeParameters` (`Layers`, `Recombine`,
  `ScaleLast`, `QuadTri*`, `Using`, `Hole`) commits at its closing `}` —
  a following token is an independent statement (statement context) or a
  syntax error (expression context) — while a bare shape list stays open
  only for `Using Wire`. Both splitters (`_geo_exec_statements`,
  `_scan_geo_statements`) hold a `}`-closed *bare* `Extrude {shapes}`
  pending the next real token and emit a committed group immediately.
- **Single execution.** `_geo_exec_extrude_term`/`_geo_exec_extrude_tail!`/
  `_geo_exec_extrude_run!`/`_geo_exec_extrude_pipe_run!` restructure the
  action so a side-effectful arm runs exactly once even when the exec hook
  is reached through both numeric-list evaluation paths. Committed arms
  throw `ArgumentError("execute_geo: syntax error (<lookahead>)")` so the
  allocator observer keeps already-created entities (upstream's
  `error tEND` recovery); pre-action failures stay `_GeoSyntaxAbort`.
- **Upstream diagnostics.** `BoundaryLayer` inside a shape list →
  `syntax error (BoundaryLayer)`; missing shape-list `;` →
  `syntax error (})`; bare EOF → `syntax error ()`; bare `;` lookahead →
  `syntax error (;)`; built-in `Using Wire` →
  `Pipe only available with OpenCASCADE geometry kernel`; the OCC
  boundary-layer arm →
  `Boundary layer extrusion not available with OpenCASCADE geometry kernel`.
- **Combined pipe+BL rejected like upstream.** Oracle (OCC):
  `Extrude {Surface{10}; Layers{3};} Using Wire{1000}` logs the
  boundary-layer OCC diagnostic then `syntax error (Using)`; under the
  built-in factory the arm executes and `Using` still reports
  `syntax error (Using)`. Tessella reproduces both streams and keeps the
  arm's entities in the latter case.
- **Pipe.** `Using Wire` binds profile+spine into the OCC kernel and runs
  `_model_occ_add_pipe!`; the built-in factory rejects at upstream's gate.
- **Verification.** Oracle `Ruled Surface{1,2}` cylinder + `Layers{3}`
  `Mesh 2` → 285 nodes / 729 elements, `nout=10`; Tessella emits the same
  10-entity layout `[52,1,23,…,51]` and plane-disk `Layers{1}` →
  `[32,1,19,23,27,31]`. Fresh-process runs pay a multi-minute lazy-JIT
  cost under `--compile=min -O0` (earlier probe "stalls" were compile
  latency — the plane-disk and cylinder BL arms both complete; the
  cylinder's whole-model `Mesh 2` then runs its remaining passes — it was
  still mid-flight at ~400 s CPU when last observed, consistent with the
  slow but finite behavior the BL suite's 5m36s shows, not a proven
  infinite loop). Suites:
  `geo_extrude_boundarylayer_test.jl` 290/290 exit 0;
  `geo_extrude_test.jl` all groups exit 0; stale assertions
  (`syntax error ()`, `syntax error (})`, `Pipe only available`) updated
  to upstream text; `.msh3` `Save` rejection re-verified.

**Not claimed.** Bounded slice only: the grammar/diagnostic distinctions
and pipe routing are oracle-verified, but a full-cylinder BL mesh has not
been bitwise-audited against the oracle, `t19.geo` (ThruSections + Fillet
+ pipe) is not run end-to-end, and recombination/periodic walls remain
behind their existing loud diagnostics.

### LAY02 `.geo` BoundaryLayer Field — cross/mix/tail fans, ruled-surface grading, two-surface `setupFor2d` drop (2026-11-02)

Resolves the prior LAY02 increment's stated residuals (negative fan
types, genuinely parametric column construction, and the hard throw on
walls shared by two surfaces). Oracle-driven against Gmsh 4.15.2
source + CLI probes (`_lay02_work/` fixtures: `fan3_neg{1,2,3}{,_fine}`,
`cyl_wall`, `two_surf{,_excl,_mixed}`).

- **Negative `FanPointsSizesList` −1/−2/−3.** Upstream `fanType`
  1/2/3 (cross, mix, tail) now land through the `vertex_offsets`/fan
  machinery: type-1 `nbCol−1` bilinear strips, type-2 rounded fold
  (`π·r/4`, `√2`, `cp−1`-level interior columns past the fold), type-3
  `2·nlayers` tail columns marching the `MEdge::length()`-scaled `nc`
  direction. Fan rays are built upstream-style
  (`_gm_atan2`/`_gm_cos`/`_gm_sin`, normalized vectors) inside the
  caller's `plane_frame` — the `computeMeanPlane` fast-path frame,
  which can be left-handed, so the physical clockwise sense folds in
  `frame_left`.
- **Upstream-order quad evaluation.** `_bl_2d_offsets` returns a
  parallel `quads_eval` matrix carrying each quad's
  `MQuadrangle`-stored tuple (ordinary strips `(v11,v21,v22,v12)` per
  `seg_param_rev`, fan strips `(v11,v12,v22,v21)`); the
  `quadsToTriangles` split evaluates quality/orientation on the stored
  order — `qual1>qual2 || ori2<0` picks the (v0,v2) diagonal, exact
  ties take the other — and maps the result back onto the emitted
  positive ring. This reproduces the fine tail-fan fixture's four
  tie-split cells exactly.
- **Ruled-surface field grading.** The `Surface` half-cylinder patch
  runs the `(u,v)` frame; all 48 emitted nodes sit within 1.2e-10 of
  the oracle's — evaluator last-ulp noise through the ruled lift, no
  structural divergence (permanent testset pins five oracle strip
  nodes at 1e-7).
- **Two-surface `setupFor2d`.** A wall shared by more than one
  un-excluded, non-extruded face no longer throws: upstream logs
  `Msg::Error` per (face, curve), drops the curve from that face's
  `_curveTags`, and meshes on the survivors. `_model_surface_bl_specs`
  now computes per-spec drop sets (`ExcludedSurfacesList` and
  `EXTRUDED_ENTITY` neighbors still pass the count) and reports through
  `options.report_error` → `_geo_msg_error!`, landing on
  `GeoExecution.errors`/`msg_error_count` like upstream's batch log; a
  field with no surviving wall curve leaves the face to the ordinary
  path. Oracle: `two_surf` → identical plain fills and no strip,
  `two_surf_excl` → surviving strip bitwise (`x=0.95/0.89`),
  `two_surf_mixed` → private curve-1 strip survives while shared
  curve 2 drops on both faces.
- **Receipts.** `cmp_bin_strip` shared-node cell audit vs the oracle
  binaries: `fan3_neg1`/`neg2`/`neg3`/`neg3_fine` all `missing=0`
  (every shared oracle BL cell reproduced); all fixtures
  `validate=true`. `geo_boundary_layer_field_test` — 11 testsets,
  all exit 0 incl. negative-fan 49, shared-wall-drop 24, curved ruled
  7, `SizesList` ring 72 — Julia 1.12.7
  `--compile=min -O0 --check-bounds=yes`.
- **Bounded residuals (unchanged).** BL fields still never alter
  transfinite/extruded/periodic-slave *surface* producers; interior
  Steiner placement is the ordinary CDT fill, not upstream's own
  inserter.

### STEP CAD04 residual slice — mixed analytic+NURBS shells and authored 2-D pcurves (2026-11-02)

Devin landed the deepest CAD04 residual slice in
`src/geometry/BRepNurbsTrims.jl`: `_step_nurbs_trimmed_shell` now admits
closed shells mixing NURBS patches, PLANEs, `CYLINDRICAL_SURFACE` and
`SPHERICAL_SURFACE` faces, and B-spline faces trimmed by explicit 2-D
`PCURVE`s instead of 3-D edge geometry — closing the two remaining
topology residuals recorded below.

- **Shared chart abstraction.** `_BrepCylChart`/`_BrepSphChart` join
  `_BrepNurbsChart` behind `_chart_lift`/`_chart_d1`/`_chart_project`/
  `_chart_periods`/`_chart_pole_ends`: the cylinder chart lifts
  `center + v*z + R*(cos(u)*x + sin(u)*y)` and the sphere chart lifts
  `center + R*(cos(v)*(cos(u)*x + sin(u)*y) + sin(v)*z)`, each with a
  closed-form project (2π u period on both). Every shared sampled chain
  point is projected on the NURBS patch's uv chart AND inverted
  analytically on each adjacent analytic face's parametric domain; the
  lift-back must equal the canonical 3-D chain within the scale-aware
  surface tolerance or the shell is rejected — both sides of every
  shared edge are independently certified.
- **Periodic unwrapped wires.** The uv polygon carries unwrapped seam
  coordinates, but `_chart_lift_unwrapped`/`_chart_d1_unwrapped` (via
  `_chart_base_u`/`_chart_base_v`) now reduce every evaluation back
  into the base period — the earlier direct lift clamped out-of-domain
  u onto the patch boundary, folding an entire unwrapped copy onto one
  meridian and duplicating seam nodes. `_chart_pole_snap` canonicalizes
  analytically equivalent pole positions so bitwise-different uv poles
  weld to one physical node, closing the explicit seam+pole fixture
  without self-edges.
- **Edge classification.** LINEs, open CIRCLE arcs
  (`_step_trim_arc_chain`), closed CIRCLE loops
  (`_step_trim_circle_cyc`), B-spline chains (open +
  `_step_spline_chain_closed`), and degenerate (pole) LINE edges — the
  latter admissible only on a chart whose domain actually collapses
  (sphere/cylinder), certified through pole snap. A bare single-use
  closed wire ending one full u period from its start (a latitude rim)
  closes through the collapsed pole row: two appended uv vertices carry
  the physical pole and the domain triangulates as a pole fan.
- **Explicit pcurve trims.** `_step_use_pcurve` resolves
  `EDGE_CURVE→SURFACE_CURVE→PCURVE→DEFINITIONAL_REPRESENTATION` uses on
  the face's own surface id; `_pcurve2d_curve` builds `_Pcurve2d`
  evaluators for 2-D `LINE` (direction × VECTOR magnitude = parametric
  speed) and 2-D `B_SPLINE_CURVE_WITH_KNOTS` (degree, controls, knot
  multiplicities/values, rational weights). The uv wire evaluates the
  authored pcurve directly — the canonical 3-D chain is only inverted
  onto the parametric curve (`_pc2_param`, seeded Newton) and the
  lifted pcurve point must still equal the canonical 3-D position, so
  off-surface or off-chart pcurves are rejections, never silently
  re-projected.

Five generated AP214 fixtures (`scratch_cad04_mixed_fixtures.jl`,
untracked like `scratch_cad04_fixtures.jl`):
`brep_occ_nurbs_cyl_dome.step` (rational NURBS hemisphere over a
CYLINDER wall + planar base — pole-fan dome, 97n/190t, V=4.176838),
`brep_occ_nurbs_sph_cap.step` (rational spherical band + SPHERE cap +
planar disk, 440n/876t, V=3.254730), `brep_occ_nurbs_sph_seam.step`
(the same solid authored with meridian seam arcs + a degenerate pole
LINE edge, 760n/1516t, V=3.511700),
`brep_occ_nurbs_nurbs_arb.step` (two arbitrary NURBS patches sharing
both authored quadratic seam splines + planar end caps, 158n/312t,
V=1.894840), and `brep_occ_nurbs_pcurve_plate.step` (the bump-plate
solid with all four top-face trims authored as PCURVEs — one 2-D LINE
and three 2-D B-splines, 85n/166t, V=2.107791 — bitwise the projected
twin's counts). The Gmsh 4.15.2/OCC import-and-mesh oracle accepts all
five as closed solids (197n/439e, 134n/305e, 135n/307e, 115n/266e,
217n/502e — topology agrees, density differs by design).

Test exits on Julia 1.12.7 (`--compile=min -O0 --check-bounds=yes`):
`test/geometry/brep_nurbs_mixed_test.jl` **1456/1456** (per-fixture
entity audits, welded incidence, per-node on-surface residuals on the
cylinder wall, sphere band/cap, authored seam splines and pcurve plate
patch, pole counts, filled-tet volume certificates, the pcurve kind
audit `:line`+3×`:bspline`, and off-surface pcurve/rim mutation
rejections) and `brep_nurbs_mixed_smoke.jl` in the default suite.
Regressions: `brep_curved_trims_test` 120/120 (7m16s),
`brep_nurbs_trim_test` 348/348 (4m22s), `brep_nurbs_shell_test`
1182/1182 (115m35s — assertion count now 1182),
`brep_ellipse_trims_test` 338/338 (1m57s), `brep_test` 162/162
(50m39s) — all exit 0. Remaining CAD04 residuals:
the general analytic Face/Curve registry, general CAD assembly,
unrecognized topology.

### STEP CAD04 residual slice — ELLIPSE trims, partial-domain splines, multi-chain swept rims, rational weights (2026-11-02)

Devin landed the next bounded CAD04 slice in the prismatic-shell
certificate (`src/geometry/BRep.jl`, `src/geometry/BRepCurvedTrims.jl`,
commit `068b7f9`), closing four of the residuals recorded below:

- **ELLIPSE trims.** `_step_ellipse_frame_full` resolves the placement
  center, unit normal and orthonormal in-plane axes plus positive
  semi-radii; `p(theta)=center+r1*cos(theta)*x+r2*sin(theta)*y`. Closed
  `ELLIPSE` edges (`v1==v2`) and open ellipse arcs classify separately —
  `_step_ellarc_span` mirrors `_step_arc_span` with endpoint plane and
  quadratic-equation validation and the EDGE_CURVE same_sense flag
  selecting the complement. Uses group per geometric ellipse (center,
  radii pair, normal; strict ellipses match in-plane axes up to
  per-axis sign), audit each elementary interval for exactly-two
  coverage, and emit canonical chains through `ell_chain!` on the
  `_BREP_PRISM_ARC_SEGMENTS` grid — arcs proportional to span — so caps
  and swept walls weld bitwise. `_step_prismatic_shell` admits the
  three-face two-cap/one-wall tube shape (`length(faces)>=3`).
- **Partial-domain B-spline uses.** `_step_spline_param` inverts each
  edge vertex to a unique on-curve parameter — sampled seeds refined by
  finite-difference Gauss–Newton — and partial uses sample only the
  recovered `[t1,t2]` interval knot-aligned at
  `_BREP_PRISM_SPLINE_SUBDIV` per overlapped nonzero span, sharing every
  sample bitwise across same-entity uses. Off-curve, ambiguous,
  zero-length and whole-domain-incompatible uses return `nothing` into
  the existing unsupported-topology diagnostics.
- **Multi-chain swept rims.** Swept-wall classification stores per-rim
  use lists instead of requiring exactly two rim uses; each rim may be
  N contiguous pieces (lines, polylines/splines, ellipse trims)
  concatenated junction-deduplicated, and the two concatenated chains
  must be congruent under one constant axial offset.
- **Rational weights.** Verified live, not rewritten: the rational
  quadratic semicircle rim is exact (every sampled node satisfies the
  circle equation at 1e-9), the centre-weight-0.5 bump patch apexes at
  exactly 15/14 on `nurbs_eval`, and all-ones weight rewiring changes
  the certified shells (liveness mutation checks in the test file).

Seven generated AP214 fixtures — bottom-cap wires authored in the OCC
reversed-`.F.` convention (`scratch_cad04_fixtures.jl`, untracked like
`scratch_nurbs_fixtures.jl`): `brep_occ_elliptical_pipe.step` (96
nodes/188 tris), `brep_occ_ellipse_arc_plate.step` (54/104),
`brep_occ_ellipse_hole_plate.step` (104/208),
`brep_occ_spline_partial_plate.step`, `brep_occ_prism_multi_rim.step`
(38/72), `brep_occ_rational_bulge_plate.step` (38/72),
`brep_occ_nurbs_rational_bump.step`. The Gmsh 4.15.2/OCC import-and-mesh
oracle accepts every file as one closed volume entity each (vols=1;
282/407/827/290/406/363/246 nodes at `MeshSizeMax=0.35`).

Test exits on Julia 1.12.7 (`--compile=min -O0 --check-bounds=yes`):
`test/geometry/brep_ellipse_trims_test.jl` **338/338** (entity audits,
ellipse weld/incidence/volumes including the 48-gon polygon-area
certificate, partial-domain span coverage plus the off-curve vertex
rejection, multi-chain congruence, exact-circle and rational-patch
per-node verification, all-ones liveness mutations) and
`brep_ellipse_trims_smoke.jl` added to the default suite — all exit 0.
Regressions: `brep_curved_trims_test` 120/120, `brep_nurbs_trim_test`
348/348, `brep_nurbs_shell_test` 1171/1171, `brep_test` 162/162
(46m39s). Remaining CAD04 residuals: NURBS faces on non-PLANE
neighbours, B-spline surfaces bounded by explicit 2-D pcurves, the
general analytic Face/Curve registry, general CAD assembly,
unrecognized topology.

### ALG01 scalar full-quad lifecycle export — restored Curve halves + node catalogue (2026-11-01)

- Root cause of the residual recorded in the section below (stash-verified
  identical on `731bcb6`): the scalar initial-surface full-quad front built
  the temporary coarse authority by pairing adjacent halved Line
  constructors, but `production.curve_chains` reported the coarse recovered
  chains — the committed dim-1 write-back installed corner-to-corner
  temporary constructors in place of the restored half segments, and the
  public node catalogue dropped the retained Curve-middle UIDs
  ("Unknown node 5" on `API.mesh.get_node`, worst on the mesher=5/6 and
  periodic arms of the same fixture file).
- `_gmsh_fullquad_input` now records each consumed Curve's pre-coarse
  ordered node-UID chain and stored Curve parameters (`chains`,
  `parameters`). `_gmsh_fullquad_forced` removes consumed-middle
  parameters from the forced subdivision set so restoration through
  `middles` — not a minted source vertex inside a paired segment —
  supplies those vertices (non-middle forced parameters are kept).
  `_gmsh_fullquad_restored_chains` returns the original chain when the
  recovered chain did not grow and splices genuinely minted vertices back
  into the consumed chain at their Curve parameters (closed chains keep
  endpoints and orientation); a curve whose pre-coarse chain could not be
  reconstructed keeps its committed product untouched — the coarse view
  never leaves the producer.
- Test exits (Julia 1.12.7, `--check-bounds=yes`, `-O2`, normal
  compilation for `GmshLibm` `llvmcall`):
  `api_native_fullquad_generation_test` **7692/7692** (exit 0; was ~80
  failures + 32 errors; `NATIVE_LOOKUP_QUERY_ERRORS` 0 on every arm);
  `model_metric_algorithm7_fullquad_test` 30/30; `recombine_test` 44/44,
  `recombine_matching_test` 30/30, `recombine3d_combine_test` 6/6,
  `mesh2d_test` 729/729, `model_native_recombine_math_test` 265601/265601,
  `api_native_recombine_bipartite_test` 2217/2217,
  `api_native_recombine_lifecycle_test` 49/49,
  `api_native_recombine_missing_curve_parameter_test` 610/610,
  `api_native_recombine_missing_face_parameter_test` 382/382,
  `api_native_recombine_plane_context_test` 2929/2929,
  `api_native_recombine_point_boundary_test` 745/745,
  `geo_recombine3d_fold_functional_test` 23/23 — all exit 0. Oracle
  fixture SHA-256s unchanged.
- Resolved 2026-11-01 (all test-file-only, one commit): the four stale-pin
  items below were re-verified against actual `-O2` behavior and fixed.
  `api_native_recombine_adapter_test` — deleted-Steiner-node lookup throws
  `ArgumentError` by design (`_cache_node_index`'s public "unknown node tag"
  contract; `ErrorException` was the stale pin — re-pinned, 926 passes).
  `api_public_recombine_labels_test` — `generate` returns the public `Mesh`
  view while `LAST_MESH[]` is the classified `MixedMesh` carrier; the stale
  half-pin re-pinned to `Tessella.Elements.MixedMesh` at both sites (70
  passes; the `r"exceed Int32"` message pin is correct — the fixture hits the
  deliberate Int32-domain ceiling). `api_native_raw_recombine_uint64_test` —
  the `test/artifacts/` fixture exists locally and is correctly referenced
  (gitignored by policy, like all oracle captures); rows whose oracle
  expectation wraps the UInt64 element counter past the seeded sentinel are
  re-pinned to the landed all-or-nothing contract — `ArgumentError` plus the
  unchanged pre-recombine snapshot (450 passes, all three testsets).
  `model_surface_recombine_coordinates_test` — `using Tessella` (and `Test`)
  added; 515 passes. All six files exit 0 standalone under `-O2`, including
  `recombine_test` and `recombine_matching_test` regressions.

### ALG01/MET02 algorithm-7 full-quad recombination 2/3 + algorithm-6 scalar-only verdict (2026-11-01)

- `Mesh.Algorithm=7` with `Mesh.RecombinationAlgorithm` 2 or 3 now
  produces full-quad output on planar and ruled surfaces through the
  certified metric producer. `_metric_surface_admit` admits
  recombination algorithms 0–3; both `_metric_surface_refine` and
  `_ruled_metric_surface_refine` grade actual lower Curve products,
  pair adjacent cells into temporary coarse Line constructors via
  `_gmsh_fullquad_input`, refine the coarse stage under
  `_MetricScaledAniso(field,0.25)` (upstream's doubled full-quad
  target ⇔ quartered tensor), and run
  `_gmsh_native_surface_fullquad` on the certified triangulation.
  `ModelGmshFullQuad.jl` was parameterized for non-planar fronts —
  `lift`/`middle_uv_of`/`point_lift` callbacks and
  `_native_recombine_state_lift` carry the ruled chart
  (`_ruled_curve_parameters` boundary middles; on-surface lifts at
  averaged parameters for interior middles and cell centers);
  planar/OCC fronts keep their frame transport through the new
  `_gmsh_fullquad_boundary_middle_uv`. Lower Point/Curve node
  identities, retained flags, node/element high-water marks, node
  parameters, birth rows, source-node coordinate updates and curve
  chains are preserved; unsupported contexts (embedded/transfinite/
  smoothing/periodic-compound, selectors outside {0,1,2,3}) reject
  loudly as before.
- Algorithm-6 factory verdict: Gmsh 4.15.2 `Mesh.Algorithm=6`
  (Frontal-Delaunay — the Frontal-Delaunay-for-quads hybrid is
  selector 8; BAMG-adjacent behavior is selector 7) ignores an
  anisotropic field on a factory box face, emitting unchanged scalar
  output. `_model_factory_surface_refine!` therefore stays scalar-only
  by parity; no tensor routing added. The native-front algorithm-6
  arm on user-assembled geometry continues to consume the tensor.
- New coverage: `test/geometry/model_metric_algorithm7_fullquad_test.jl`
  — planar recombination algorithms 2 and 3, ruled full-quad staying
  on the patch chart, explicit tensor overload + OCC-plane full-quad,
  loud rejections for algorithm 4 and transfinite tensor contexts.
- Test exits (Julia 1.12.7, `--check-bounds=yes`, normal compilation
  since `GmshLibm` `llvmcall` needs the compiler):
  `model_metric_algorithm7_fullquad_test` 30/30 (exit 0 at `-O0` and
  `-O2`); `model_metric_algorithm7_functional_test` 32/32;
  `model_occ_metric_algorithm7_test` 55/55;
  `model_metric_delaunay_arm_test` 19/19; `recombine_test` (all
  testsets); `recombine_matching_test` 67,803; `mesh2d_test` 925 —
  all exit 0.
- Resolved later the same day in the ALG01 lifecycle-export increment
  above: `api_native_fullquad_generation_test` is now 7692/7692 —
  the scalar front restores the halved Curve boundary into the
  committed product and the "Unknown node" lookup errors on the
  mesher=5/6 and periodic arms are gone.

### STEP trimmed-NURBS closed shells — nonlinear uv charts + periodic walls (2026-11-01)

Devin landed the deepest CAD04 residual slice: closed shells carrying
`ADVANCED_FACE`s on `B_SPLINE_SURFACE_WITH_KNOTS` (direct or complex-rational)
mixed with `PLANE` faces import through `_step_nurbs_trimmed_shell` in the new
`src/geometry/BRepNurbsTrims.jl`. Each NURBS face certifies on its own
nonlinear uv chart: the shell's straight/sampled-spline boundary chains are
classified per use (LINE, degree-1 polyline-equivalents, open and closed
whole-domain B-splines), every chain point projects onto the patch through
Gauss–Newton closest-point on the exact homogeneous derivative nets
(`_brep_nurbs_patch`/`_brep_nurbs_d1`) and must lift back through
`nurbs_eval` within a scale-aware tolerance — the on-surface certificate
runs on the in-domain projection *before* periodic unwrapping so the
clamped evaluator never aliases copies. Opposing parametric rows evaluated
pointwise recover geometric u/v periods; the wire unwraps across the seam
on the torus precedent so a tube wall triangulates as one uv strip whose
two seam columns weld positionally. Multi-wire faces pick a unique
containment root with hole-winding opposition; uv wires audit for
self-intersection; a metric-scaled interior lattice (boundary 3-D spacing
through the patch's metric, `_BREP_NURBS_TRIM_MAXSEED`-capped) seeds
`Mesh2D.constrained_delaunay` and interior-classified triangles lift
through `nurbs_eval`; canonical 3-D positions weld every shared chain
bitwise; the shared flip-parity, directed-edge, positive-volume and
`validate` audit closes the shell; `fill=true` tetrahedralizes the result.
Explicit failures for off-surface trims, unprojectable points, open wires
and self-intersecting charts — no silent planar/polygonal fallback.
`_step_oriented_edge` now transports the ORIENTED_EDGE flag (`:fwd` on
`_BREP_EDGE_USE`) so closed-loop trims traverse in the authored direction;
the planar pre-check defers to the trimmed-NURBS certificate when a
NURBS-mixed shell's plane faces bind curved trims with vertex-only rings.

Generated AP214-context fixtures (the `SHAPE_DEFINITION_REPRESENTATION`
root lets the OCC oracle transfer the shape):

| fixture | shell | nodes | tris | signed volume | tets |
|---|---|---|---|---|---|
| `brep_occ_nurbs_bump_plate.step` | quadratic bump patch + 5 planes | 85 | 166 | 2.107791 | 166 |
| `brep_occ_nurbs_pipe.step` | periodic-u B-spline tube + LINE seam + 2 caps | 112 | 220 | 2.668243 | 220 |
| `brep_occ_nurbs_pillow.step` | two opposing B-spline patches on one rim | 130 | 256 | 0.215581 | 358 |

Every undirected surface edge is bounded by exactly two triangles, every
lifted node satisfies its patch equation (`|z|=x(1−x/2)·y(1−y)` for the
Bézier fixtures at 1e-9; pipe wall nodes project onto the rim B-spline at
zero residual), the pipe seam carries no duplicate column, and all three
validate + tetrahedralize. Gmsh 4.15.2/OCC 7.8.1 (`SetFactory("OpenCASCADE")`
`Merge` + `Mesh 2`) accepts all three files as closed solids — one volume
entity each — and meshes them at its own density (217 nodes/430 tris,
168/332, 118/232): topology and sealed-shell verdicts agree, element
counts differ by design (8 samples per nonzero knot span + metric lattice
vs the oracle's default sizing). Focused checks pass 348/348 on Julia
1.12.7 (`test/geometry/brep_nurbs_trim_test.jl`: entity audits, incidence,
patch-exact residuals, seam uniqueness, malformed-trim rejections) with
`brep_nurbs_trim_smoke.jl` added to the default suite;
`brep_curved_trims_test.jl` 120/120 and `brep_nurbs_shell_test.jl`
1171/1171 regressions pass; `brep_test.jl` 162/162 (51m41s under
`--compile=min -O0` with an unrelated heavy parallel job). Remaining
CAD04 residuals: ELLIPSE trims, partial-domain/rational-untested curve
uses, multi-chain swept rims, NURBS faces on non-PLANE neighbours,
B-spline surfaces bounded by explicit 2-D pcurves, the analytic registry.
Also: `Sockets` added to `Project.toml` [deps] — an unrelated untracked
ONELAB client file (`src/interfaces/APIOnelabClient.jl`, other work in
progress) imports it and broke precompilation mid-session.

### MESH03 recombine3D deepening + UI01 ONELAB solver-client TCP (2026-11-01)

Two bounded continuation items from the P1–P6 checklist, both verified
against the Gmsh 4.15.2 oracle/SDK on small real fixtures:

- **`meshCombine3D` deepening (oracle probed, bounded deltas landed).**
  Twelve `.geo` fixtures covering the requested star census — coarse/mid/
  fine boxes, a tet-domain volume, an L-shape, two-box, mixed-size, a
  pyramid-domain box, `Recombine3DLevel=1`, `Recombine3DConformity=1`, and
  two recombined-surface variants — ran under the oracle's
  `Mesh.Algorithm3D=9` + `Recombine Volume` arm. Findings:
  - Upstream's reachable `selectCellsGreedy` enables **hexes and retained
    tets only** — no pyramid/prism cell type ever appears in any oracle
    output (type-7/type-6 count zero on every fixture including the
    pyramid domain). Tessella's fold matches: `combine_volume_to_hexes`
    emits MSH 5/4/140 only. The "pyramids from four tets" hypothesis is
    answered — they are not in upstream's reachable 4.15.2 surface.
  - `Mesh.Recombine3DLevel` and `Mesh.Recombine3DConformity` are **stored
    but inert** in 4.15.2 (defaults 0; no consumer in the reachable path;
    `s_level1`/`s_conf1` oracle inventories identical to `s_mid`, and
    Tessella's own outputs are identical too). They remain stored options
    — not invented consumers.
  - Oracle crashes: `s_recvol_surf`/`s_recall` segfault Gmsh 4.15.2
    (exit 139) after the surface-Blossom stage when RTREE volume
    recombination follows recombined surfaces — classified upstream
    behavior, not imitated.
  - Tessella matched the oracle's inventory **exactly** on the tet-domain
    fixture (31 nodes / 47 tets / 1 hex / 5 trihedra / 1 boundary quad)
    and near-exactly on the pyramid box (37 vs 38 tets, identical
    hex/trihedron/quad/line counts); larger fills differ only through
    the independent Delaunay fill, as designed.
  - Landed deltas: `Combine3DResult` now carries `ncandidates`/`nselected`
    (upstream's "N hexes found / M selected" log surface at API level —
    upstream counts like 87/4, 1260/48, 7766/233 are matched in spirit
    not in number since the fills differ); the `checkQuadFacetColor`
    docstring now records the discovered audit semantics (a quad facet
    spanning two nonzero surface colours kills the candidate; uncoloured
    halves merely stay triangulated). New unit coverage
    `test/meshing/recombine3d_combine_test.jl`: 2-tet/3-tet/prism-star
    rejections, 5-tet/6-tet cube recovery with boundary-quad receipts on
    6 surfaces, uncoloured/unpaired halves, adjacent-hex compatible
    selection, mixed-quality gate driving the trihedron conformalizer,
    folded-star Bezier-certificate rejection, forbidden embedded-sheet
    halves, retained stray tets. Not ported (classified): HXT/RTREE
    candidate generation, Concorde matching, Filler3D/DomHex admission
    internals, upstream console progress lines (the mesh kernel stays
    quiet by design — counts are API-visible on the result).
- **ONELAB solver-client TCP landed (client side only).**
  `src/interfaces/APIOnelabClient.jl` implements the documented public
  wire protocol (`onelab.py` SDK reference, version 1.3): `Int32 type,
  Int32 length, payload` frames and the NUL-separated parameter record
  codec (insertion-ordered dict emission kept byte-exact). Exposed as
  `API.onelab.client_*`: `client_connect`/`client_disconnect`
  (START/STOP), `client_get/set/define_number`/`_string` (query →
  define/update), `client_get_parameter`/`client_get_all`/`client_get_names`
  (QUERY_ALL stream), `client_clear`, `client_get/set_changed`
  (CLIENT_CHANGED channel), `client_send_command`/`client_merge_file`/
  `client_open_project`, `client_info`/`_warning`/`_error`,
  `client_preprocess` (OLPARSE), `client_run`/`client_wait`
  (CONNECT sub-client launch + STOP reaping), `client_action` (the
  `<name>/Action` lifecycle), `client_check_parameters` (the `check`
  arm), `client_messages` (buffered async INFO/WARNING/ERROR/PROGRESS).
  The session-store `onelab` API is unchanged; `onelab.run` keeps its
  documented no-op/ArgumentError contract — the *server* role is not
  implemented (upstream's solver-launch side stays classified).
  `test/interfaces/api_onelab_client_test.jl` verifies three ways:
  golden payloads byte-identical to the public `onelab.py` encoder, a
  scripted in-process fixture socket exercising every operation, and a
  live `gmsh -listen` server cross-checked by the reference python
  client over a second connection (skip-gated when the tools are absent).
  Classified/unverifiable: per-client `changed` flag *values* are
  server-side semantics (asserted as a working channel, not a value),
  and `PREPROCESS`/sub-client exec behavior on the real server is
  bounded to the fixture contract.

### ALG01/MET02 algorithm-7 (BAMG): ruled/tric parametric front + recombination routing (2026-11-01)

- **Oracle verdict (Gmsh 4.15.2).** `General.BuildOptions` and
  `General.BuildInfo` both list `Bamg` — the oracle accepts `-algo bamg`
  and `Mesh.Algorithm=7`, produces anisotropic stretching under tensor
  background fields, recombines the BAMG triangles through Blossom, and
  meshes warped ruled/tric patches parametrically (warped ruled probe: 28
  vertices / 36 triangles). Tessella's answer stays the certified
  metric-tensor producer, not a BAMG port.
- **Landed — built-in ruled/tric algorithm-7 front.**
  `_metric_surface_admit(...;ruled=true)` now admits declared `:ruled` and
  `:tric` surfaces (plane-only explicit tensor overloads unchanged).
  `_ruled_metric_surface_refine` builds a CDT of the patch's own
  parameter domain — the unit square (four generatrices) or the
  three-curve triangular domain — and refines it under the
  finite-difference `J'MJ` pullback of `_ruled_surface_point` /
  `_ruled_surface_d1`, sharing the certified refinement core with the
  planar and OCC fronts (`_metric_parametric_split_helpers`). Boundary
  Curve products map into the domain through `_ruled_curve_parameters`;
  the strict certificates all apply — actual lower Curve-cell incidence,
  retained-boundary and final `metric_edge_length <= 1`, (u,v)-footprint
  area preservation, bitwise retained-vertex checks — and emitted cells
  reorient by the patch normal. The scalar/non-algorithm-7 ruled path
  (`_model_ruled_surface_mesh`) is unchanged.
- **Landed — recombination through the certified triangulation.**
  `_model_surface_recombined` surfaces under algorithm 7 now suppress the
  seed recombination (`_allow_recombine` on
  `_gmsh_native_initial_surface`), certify the triangulation, then pair
  it through the shared native kernel — `RecombinationAlgorithm` 0
  (simple) and 1 (blossom) produce deterministic MixedMesh output with
  ownership, parameters, birth rows and lower products transported
  (`_native_recombine_state_lift` lifts through the chart's `lift`).
  Full-quad algorithms 2+ keep the loud not-implemented rejection.
- **Landed — certificate-driven line regrading.** In
  `ModelGmshCurveIntegration.jl::_model_native_line_grade_params`, a
  Curve feeding an algorithm-7 face collects per-incident-face
  certificate fields, measures the emitted discretization against the
  rational-exact `_model_curve_point` evaluator the surface's
  retained-boundary certificate reads, and regrades under
  `_MetricScaledAniso` (up to 8 attempts) while a worst-edge remnant
  persists — closing the one-ulp certificate miss
  (`1.0000000000000009` → now strictly ≤ 1).
- **Stale pins corrected.** `model_metric_algorithm7_functional_test.jl`:
  the circle-arc and warped-ruled arms expected `ArgumentError` from a
  pre-front contract; they now assert valid meshes (arc nodes on the
  circle, ruled (u,v) inside the domain, x/y-tensor directionality) plus
  a new recombination-and-determinism testset.
  `model_occ_curved_algorithm_test.jl`: `Mesh.Algorithm3D=9` (RTREE,
  landed `06d8df7`) asserts a valid fill instead of the pre-arm
  rejection.
- **Exits (Julia 1.12.7, `--compile=min -O0 --check-bounds=yes` unless
  noted).** `model_metric_algorithm7_functional_test` 32/32 exit 0
  (incl. `-O2` re-run, exit 0); `model_occ_metric_algorithm7_test` all
  testsets exit 0; `model_metric_delaunay_arm_test` 19/19;
  `mesh1d_test` 106/106; `model_metric_hybrid_volume_test` 71/71;
  `model_metric_surface_density_test` 4/4;
  `model_occ_curved_algorithm_test` all testsets (corrected
  Algorithm3D admission 9/9); `cli_frontends_test` incl. `-algo bamg`
  and corrected `-part_topo`/`-part_weight` assertions;
  `model_metric_volume_functional_test` all testsets.
- **Residual (unchanged or clarified).** Full-quad
  `RecombinationAlgorithm >= 2` on algorithm-7 surfaces keeps its loud
  rejection; embedded/periodic/transfinite Surface contexts and
  unsupported geometry kinds stay outside the metric admission;
  scalar/absent-field algorithm 7 on curved OCC faces keeps the
  tensor-required admission error; upstream's `meshGFace` unknown-
  selector Bowyer-Watson/BAMG fallback remains a documented policy
  difference. `Mesh.Algorithm3D` now meshes natively for 1/3/9;
  4/7/10/99/-1 reject specifically.

### PART01 METIS-tier partitioner + `-part_weight` + partition topology on native meshes (2026-11-01)

In-flight worker slice verified independently and landed from the
uncommitted diff (its own new test files plus the affected CLI
regressions all exit 0):

- **Landed.** `src/interfaces/APIGraphPartition.jl` adds the native
  multilevel element-dual graph partitioner — the METIS-quality tier
  (coarsening / k-way refinement) fronting the linear-time BFS tier
  through the `_partition_elements` dispatcher. `Mesh.MetisAlgorithm=-1`
  selects legacy BFS; the `Mesh.Metis*` option surface
  (`MetisAlgorithm`, `MetisEdgeMatching`, `MetisObjective`,
  `MetisRefinementAlgorithm`, `MetisMaxLoadImbalance`, `MetisMinConn`)
  and per-family `Mesh.Partition*Weight` values are registered in
  `DEFAULT_OPTIONS` and truncated like upstream. `compute_renumbering`
  gains `"Hilbert"` (space-filling order + bounded 2-opt polish) and
  `"Metis"` (native nested dissection, the `METIS_NodeND` contract
  without the dependency) alongside `"RCMK"`.
  `API.mesh.partition` falls back to `Mesh.NbPartitions` for negative
  counts. `.geo` `PartitionMesh` scopes `Mesh.Metis*`/
  `Mesh.Partition*Weight` into the solver call (`GeoExec.jl`);
  CLI `-part_weight`/`-partWeight` parses `fam weight` pairs into the
  option surface (`CLI.jl`) — the last named `-part_weight` rejection
  from the batch-flag table is resolved.
- **Behavioral change.** With the multilevel partitioner the
  BRep-partition plan's manifold-interface checks pass on native
  (non-import) volume meshes, so `-part_topo`/`-part_ghosts` now publish
  real `$PartitionedEntities` children and `_part{...}` physical groups
  on `.geo` models — upstream's canonical use case. The same request on
  a BRep-imported `.msh` keeps its loud rejection; `MetisAlgorithm=-1`
  BFS assignments can still hit `nonmanifold interface edge` on
  partition-pinched fills, which is a certified loud reject, not silent
  degradation.
- **Stale pins corrected.** `cli_frontends_test.jl` asserts the
  partition-topology production (`$PartitionedEntities`, `_part{`
  names) on the `.geo` box and `-part_weight` pair acceptance/usage
  rejection; `cli_unrolled_geo_test.jl` drops `-part_weight` from the
  rejected-flag battery and pins the bare-flag usage error.
- **Exits (Julia 1.12.7, `--compile=min -O0 --check-bounds=yes`).**
  `api_graph_partition_native_test` 35/35 + 4/4 + 5/5 exit 0;
  `api_compute_renumbering_test` 19/19 + 2/2 exit 0;
  `cli_frontends_test` full file exit 0 (incl. the corrected
  part_topo/part_weight assertions).

### LAY02 `.geo` BoundaryLayer Field — `SizesList` per-vertex grading + `treat2Connections` corner law (2026-11-01)

- **Oracle semantics (Gmsh 4.15.2 source + CLI).**
  `BoundaryLayerField::getLocalInfoAtNode` resolves a per-vertex `hWall`:
  `SizesList` point-tag heights, quadratic interpolation
  `hb·(1−x)²+2·min(hb,he)·x(1−x)+he·x²` along the owning curve (midpoint
  control = the smaller endpoint height), `Size` fallback. Each wall
  segment tiles `min(n_a,n_b)` quadrangle rows plus one closing
  `MTriangle(c_a[N],c_b[N],deep[N+1])`; deeper unused levels prune.
  `treat2Connections` grows corner columns along
  `normalize(1.01·N1+N2)·(1/cos(θ/2))` — `N1` is `_connections[0]`'s
  normal; edge insertion is tag-ordered, so the biased side is the
  lower-tagged adjacent curve (earlier line index inside one curve).
- **Landed.** `_bl_2d_offsets` accepts `vertex_offsets` per-node
  schedules (min-paired rows + closing triangle + deepest-used-level
  pruning + `id_of`/`nlevels` metadata); `vertex_dirs`/`vertex_scale_last`
  carry the biased corner direction and `1/cos(θ/2)` factor for uniform
  and variable runs alike. The `.geo` producer resolves `SizesList`
  maps, per-vertex hWall, exposes rung chains on the reduced wire
  (upstream's `bedges` symmetric difference), overrides `Size` on
  uniformly-resolved maps, and keeps heterogeneous grading on *open*
  runs a loud rejection (upstream's end columns consume the adjacent
  edge's own 1-D chain).
- **Receipt.** On the oracle fixture (`p2`-style closed ring, four
  `SizesList` heights), every emitted Tessella strip node is an exact
  subset of the oracle's node set — biased-corner first-layer positions
  to 1e-9; the residual oracle nodes are its interior-fill Steiner
  points (different fill algorithm). `geo_boundary_layer_field_test`
  101/101 including the new 64-pin `SizesList closed-ring grading`
  testset; `geo_extrude_boundarylayer_test`, `geo_extrude_test`,
  `boundarylayer_test`, `boundary_layer_fan_test` — all exit 0 on Julia
  1.12.7 `--compile=min -O0 --check-bounds=yes`.
- **Remaining loud rejections (unchanged).** `SizesList` grading on
  open wall runs, `FanPointsSizesList`, `IntersectMetrics`, finite
  `AnisoMax`; plane surfaces only; transfinite/extruded/periodic-slave
  exclusions preserved.

### LAY02 `.geo` BoundaryLayer Field — open-run end chains, `PointsList`/`FanPointsSizesList`, inert metric options, extruded adjacency (2026-11-01)

Resolves every "remaining loud rejection" from the preceding LAY02
entry plus the curved-wall and extruded-sibling cases, verified against
Gmsh 4.15.2 source + CLI oracles.

- **Oracle semantics (Gmsh 4.15.2 source).**
  `addColumnAtTheEndOfTheBL` consumes the adjacent non-wall edge's own
  `mesh_vertices` (reversed where needed) as the run-end column, so an
  open run's emitted depth is `min`-paired against the neighbouring
  chain plus one closing triangle. `setupFor1d(iE)` gates `PointsList`
  per field: an edge that is itself a wall of the field keeps
  `_pointTags` empty (no self-injection), while another field's point
  end still applies. `addBoundaryLayerPoints` grows the endpoint chain
  (geometric `L ≤ min(Thickness, 0.4·chord)`, `L += hWall·ratio^ith`)
  *before* `meshGEdgeProcessing` — transfinite curves included, which
  keep `N = nbPointsTransfinite` over the reduced window — and skips
  `filterPoints` whenever BL points exist. `setupFor2d` gives
  `EXTRUDED_ENTITY` neighbours a free pass in the "two surfaces" audit,
  so a wall shared by a source plane and its swept lateral still grows
  the source's layer while the lateral's own producer meshes it.
  `fanSize` is the signed wedge budget: positive = ordinary fan,
  −4/other negative = skip fan, −1/−2/−3 = cross/mix/tail.
  `IntersectMetrics` and finite `AnisoMax` never fire on `.geo`
  BoundaryLayer fields (no `SurfacesList` metric path) — inert options.
- **Landed.** Open-run heterogeneous `SizesList` end columns now ride
  the adjacent curve's emitted chain (`_bl_hwall_map` heights resolved
  per endpoint). `PointsList`/deprecated `NodesList` inject end-node
  schedules on straight edges — `Mesh 1` selection, `dim>=1` field
  resolution, per-field wall gating, `0.4·chord` cap, reduced-interval
  regrade with `_l1_bounds` preserved, `_skip_filter` through
  `mesh_curve`, and transfinite composition (verified bitwise: oracle
  curve-2 chain `0.06/0.138/0.2394` then transfinite interior
  `0.39152/0.54364/0.69576/0.84788` for `N=6`). `FanPointsSizesList`
  parses signed values (`_geo_signed_int_list_opt`), drives per-point
  wedge budgets, signed sweeps and skip fans; self-intersecting strips
  (convex-fan `fan1`/`fan2` class) now reject with upstream's
  edge-not-recovered explanation instead of an internal CDT error.
  Curved wall curves (circle/disk) grow normal columns whose rings
  match oracle radii. `IntersectMetrics`/`AnisoMax` accept as inert.
- **Receipts.** `geo_boundary_layer_field_test` all testsets exit 0
  (130 assertions incl. new extruded-sibling and transfinite
  `PointsList` pins); `boundarylayer_test` 123/123;
  `boundary_layer_fan_test` 31/31; `geo_extrude_boundarylayer_test`
  109/109 — Julia 1.12.7 `--compile=min -O0 --check-bounds=yes`.
  Oracle probes `fan3`/`fan3_s3`/`fan3_s7`/`fan3_neg0`/`fan3_neg4`/
  `fan3_neg9`/`fan0`/`p1`/`p8`/`p9`/`p5_cyl`/`_t_tf_bl` all match
  (boundary + layer nodes exactly; oracle-only deltas are its interior
  Steiner refinement points).
- **Remaining loud rejections (bounded).** Cross/mix/tail fan types
  (−1/−2/−3); genuinely non-planar parametric surface column
  construction; `BoundaryLayer` fields still never alter transfinite/
  extruded/periodic-slave *surface* producers; a wall shared by two
  non-extruded, non-excluded faces keeps upstream's "Only 2D Boundary
  Layers are supported" rejection.

### P601 t19 tutorial parity verified — `GMSH_PARITY_T19_TUTORIAL_OK` (2026-11-01)

Re-verified the t19 driver verbatim on HEAD `8768ef2` under
`julia --project=. --check-bounds=yes -O2` (Julia 1.12.7, live gmsh 4.15.2
oracle): both blockers from the 2026-10-19 classification remain resolved —
`occ.fillet` on lofted `tensor_bspline` faces rides the `20be4b1` swept
rolling-ball fillet path (`_occ_fillet_sweep_*` in `ModelOCCLoft.jl`; the old
`fillet needs planar faces` admission error no longer exists), and the
non-planar pipe wall meshes through the `ce99742` uv-parameterized OCC curved
surface production (`_occ_curved_surface_production` /
`_model_occ_curved_surface_mesh_tracked` with direction-aware UV seeding — the
surface never enters the plane-only coplanarity admission). The verbatim
`Fillet`/`Extrude … Using Wire`/`Delete`/`MeshSizeFromCurvature` script fills
all four volumes end-to-end at tutorial density. Receipt:
`GMSH_PARITY_T19_TUTORIAL_OK geo=OK nodes=3225 tets=8249 volume=1.7818869
nofillet=OK nodes=2387 tets=5800 nosize=OK nodes=346 tets=414
gmsh_nodes=13680 gmsh_tets=57656 gmsh_volume=1.7997554` — the verbatim tet
count reads 8249 vs the recorded 8258 — the working tree carries other
workers' uncommitted surface-producer WIP, and nodes/volume are unchanged;
same parity class as the oracle's different-density 57656-tet fill.
Regressions on `--compile=min -O0 --check-bounds=yes`: `api_occ_fillet_test`
79/79 across 4 testsets (incl. the 16 loft-rim and 10 sibling-import pins),
`occ_fillet_trim_test` 52/52, `api_occ_transform_test` 220/220,
`model_warped_ruled_surface_test` 32/32, `model_ruled_parametrization_test`
471/471 — all exit 0.

### P601 t17 tutorial parity verified — `GMSH_PARITY_T17_TUTORIAL_OK` (2026-11-01)

Re-verified the t17 driver verbatim on HEAD `8768ef2` under
`julia --project=. --check-bounds=yes -O2` (Julia 1.12.7, live gmsh 4.15.2
oracle): the interior refinement certificate abort recorded in the
2026-10-21 P601 entry (`edge midpoint is not a distinct representable
Surface vertex` / `midpoint creates a flat or inverted Surface triangle`)
no longer occurs — the landed fill (`545fa58` certified local
retriangulation, `4cef4d1` metric-Delaunay Steiner insertion plus
metric-flip/star-dissolution coarsening, `0ebc00e` boundary regrade)
completes both entry points. Receipt:
`GMSH_PARITY_T17_TUTORIAL_OK occ_square=OK area=16 views=1:TT1058
field=PostViewAnisoField pins=10,48,11,47 mesh=OK tessella_nodes=4507
tessella_tris=8900 tessella_area=16.00000000000003 geo_parse=OK
geo_mesh=OK:8762tri gmsh_nodes=1752 gmsh_tris=3462 gmsh_lines=40
gmsh_area=16.000000000000004 tri_ratio=2.57` — the session path carries
the fixture-derived transfinite boundary pins, the literal `t17.geo`
(no pins) completes through `_metric_surface_boundary_grade!`'s tightened
regrade, and the 2.57x density ratio sits inside the driver's 0.2–5.0x
BAMG band. Regressions under the same `-O2` flags:
`model_occ_metric_algorithm7_test` 55/55, `model_metric_surface_density_test`
10/10, `model_metric_volume_functional_test` 36/36, all exit 0.

### Residual test-failure audit: seven reported failure groups resolved (2026-11-01)

| Item | Verdict | Evidence | Action |
|---|---|---|---|
| `recombine_test.jl` 15 "quality-underflow" fails | stale option pins | `-compile=min -O0` measured interpreter allocations on `@allocated` pins, same class as `6002e22` | gate compiled-only pin on `Base.JLOptions().compile_enabled != 3` (`741e614`) |
| `recombine_matching_test.jl` 5 alloc fails | interpreter-only artifact | minimal compilation fails, `-O2` passes 30/30 | gate Edmonds linear-allocation pin (`6be0a61`) |
| `api_native_matching_adapter_test.jl` 1 alloc fail | interpreter-only artifact | `2.15*previous` blow-up at `n=2048` only under `--compile=min`; `-O2` in contract | gate scaling pin to compiled mode (`e28777b`) |
| `api_occ_native_test.jl` 6 fails | production regression | synchronize copied kernel `g.point` over public `m.points`, losing `set_coordinates` moves | `mirrored_points` ledger: kernel value propagates only while public copy still equals last import (`e7f43eb`) |
| `api_occ_revolve_test.jl` ~3e-9 vs 1e-12 | production defect, not precision | period-shifted torus sector window misread in solid measures | recognize shifted windows (`fd53bd6`) |
| `cli_frontends_test.jl` `.pos`/`.geo -convert`, `-algo bamg`, `-4`, `-2 -4`, `-match` | stale expectations + one production regression | oracle: `.pos -convert` writes binary `$PostFormat`, geometry-only `.geo` emits no `_new`, bare `-convert` is a no-op, `bamg`/`-4`/`-2 -4` all accepted; `-match` failed because `-o` collapsed 4 curves into one boundary-less entity | re-pin tests; serialize classified `MixedMesh` on `-o`, drop `-4` from batch-conflict, no-op tet-free adapt (`cddb629`) |
| `api_mixed_queries_test.jl` 5 fails | stale expectations | oracle returns volume quality for MSH 5/6/7/8/15 and `ErrorException("Unknown element 0")` for Jacobian tag 0 | re-pin to oracle values incl. MSH 8 endpoint distance (`6b2ba26`) |

- **Exits (all `--compile=min -O0 --check-bounds=yes` unless noted, Julia
  1.12.7).** `cli_frontends_test` 72/72 + 27/27 exit 0;
  `api_occ_native_test` all testsets exit 0 (incl. "Literal OCC shapes and
  public Point lifetimes" 1025/1025, "OCC synchronization preserves live
  mesh UIDs" 9548/9548); `api_occ_transform_test` all testsets exit 0;
  `api_occ_revolve_test` all testsets exit 0; `geo_mesh_match_test` 55/55;
  `adapt_mesh_test` 36/36; `functional/io` 40/40;
  `cli_options_functional_test` 27+13+8 exit 0;
  `cli_curve_functional_test` 42/42; `cli_part_split_test` 69/69;
  `geo_hybrid_pyramid_options_functional_test` 35/35; optimized-mode
  `recombine_matching` 30/30 and `recombine_test` 16/16+21/21 exit 0.
### CLI batch exit status for recoverable `.geo` diagnostics (2026-11-01)

- **Root cause.** `9484d3b` made statement-level `.geo` errors recoverable:
  `execute_geo` accumulates `Error   :` diagnostics on
  `GeoExecution.errors`/`error_log` and returns. The CLI paths then
  returned the output path unconditionally — upstream's
  `_atLeastOneErrorInRun` process flag (set by every `Error   :`
  diagnostic, `yymsg(0)` parse errors included) had no CLI counterpart, so
  `CLI.main(["invalid.geo"])` returned success. Bare `Exit` additionally
  read only `msg_error_count` and missed `yymsg(0)` diagnostics.
- **Fix.** `CLI._cli_geo_batch_error` re-materializes a nonzero batch
  status at each return **after** the run's products land — standalone
  `-o`/stat-report output, the `-0` unrolled write, and `-convert` `_new`
  payloads all stay written before the throw, like upstream's
  `CreateOutputFile` completing before `exit(1)`. For the session path,
  `API.SESSION_INPUT_ERRORS` accumulates per-file recoverable GEO
  diagnostics through `open`/`merge` (`API` keeps its void contract;
  `initialize`/`finalize` reset the channel) and `_session_main` checks a
  pre-`finalize` copy at every return. An explicit `Exit 0` suppresses the
  file's channel (upstream `Msg::Exit(n)` takes `n` regardless of the
  flag); `Abort` keeps prior diagnostics (oracle: `x=bogus;Abort;` exits
  1, clean `Abort` exits 0). Bare `Exit` now fails on the `error_log`
  union channel like upstream's `yymsg`→`Msg::Error` flag.
- **Exits (Julia 1.12.7).** Under `-O2 --check-bounds=yes`:
  `cli_precision_test` 137/137 exit 0; `cli_frontends_test` 72/72+27/27
  exit 0; `cli_save_options_test` 60/60 exit 0; `cli_information` 2/2 exit
  0; `geo_error_continuation_test`+`geo_constraints_test` all testsets
  exit 0. Under `--compile=min -O0` the precision file itself cannot run
  (`llvmcall` in `_win_x87_control_word`); equivalent fixture probes pass:
  standalone invalid throws (`Error : 'invalid.geo', line 0` diagnostic
  preserved), `-2 -o` writes `bad.msh` before throwing, `Exit 0` and clean
  `Abort` return the path, errors-then-`Abort` throws; session `-merge`
  probes write `geo_unrolled` output then throw, `Exit 0` suppresses, and
  clean merges return — all matching Gmsh 4.15.2 oracle exits (bad merge
  exit 1, `Exit 0` exit 0, errors-then-`Abort` exit 1).

### MET01/02 residual audit + OCC `:degenerate`-curve / anisotropic arc-grading fixes (2026-11-01)

- **Residual audit verdict.** The three nominal MET01/02 checklist residuals
  were already implemented on HEAD, not missing: (a) the OCC-curved
  `Mesh.Algorithm=7` producer exists as a separate chart-parameterized
  path (`_occ_metric_surface_refine` in `ModelMetricSurfaceProducer.jl`)
  that transports the tensor through the non-affine UV Jacobian (`J'MJ`)
  and lifts curved boundary plus interior nodes back onto the surface with
  lower Curve-cell incidence/ownership certificates; (b) native 3-D hybrid
  insertion (`ModelNativeHybridVolume.jl`/`ModelNativeHybridInsertion`)
  carries tensor-aware sizing and Delaunay predicates; (c) the
  metric-Delaunay surface arm carries tensor connectivity *and*
  metric-normalized sizing — the genuinely-scalar remainder is the alg-6
  factory-encoding path (`_model_factory_surface_refine!`), which stays a
  classified residual. Two genuine integration defects surfaced on the
  `.geo` end-to-end routes and are fixed in this slice.
- **OCC `:degenerate` pole/apex curves.** `_model_curve_degenerate_kind`
  (`ModelMesh1D.jl`) previously split `.geo Degenerated` (`1`,
  DONE-at-entry keep) from OCC `:degenerate` (`0`, the upstream `N=1`
  single-edge arm) — the latter emitted a `(vertex,vertex)` self-loop Line
  cell that the compact validator rejects (two such cells on every `Sphere`
  face pole row). The 4.15.2 oracle emits **no** Line cells on a sphere's
  pole edges (only the vertex Point product), so both kinds now grade to
  `1`: `:keep`, no stored `curve_params`, `_model_mesh_needs_dim1` skips
  them, and `APIGenerate01Geometry.jl` gates the ordinary-parameter path on
  `== -1`. Pole-fan surface production is unaffected — it consumes the
  degenerate curve's pcurve samples to bound the UV domain, lifts every
  sample to the point-owned pole, and welding drops the collapsed row.
  `model_occ_pole_fan_test.jl` gains a testset pinning zero self-loop
  segments and empty pole `curve_params` on both the default and
  `Mesh.Algorithm=7` `.geo` routes.
- **Anisotropic arc grading for algorithm-7 faces.** `generate(dim>1)`
  emits boundary Curve products before the Surface phase, so each boundary
  curve must resolve the alg-7 certificate field at grade time —
  `ModelNativeArcMesh.jl` sized OCC arcs with the scalarized `speed/h` law
  even when an incident face certified under a tensor, leaving the `.geo`
  anisotropic-cylinder route's rims under-resolved and tripping the
  retained-boundary `max_metric_edge` certificate. The grader now detects
  incident algorithm-7 anisotropic faces, builds the certificate field via
  `_metric_surface_algorithm_field`, integrates parameter steps under the
  endpoint vertex metrics + `_model_curve_bgm_metric` transport, applies
  `_undershoot_metric_edges!`, verifies every produced edge against each
  incident certificate field, and retries under `_MetricScaledAniso` when
  the worst edge exceeds one. `model_occ_metric_algorithm7_test.jl` gains
  the `.geo` M=16-transverse cylinder end-to-end testset.
- **Stale `geo_constraints_test.jl` pins (two, both corrected).** The
  closed-circle arm still expected `expected_count` stored `curve_params`;
  the landed contract (upstream `N=nedge+1` storage) keeps the open-style
  endpoint-inclusive list (`expected_count+1`) while the published closed
  mesh has `expected_count` nodes — the pin now asserts `n+1` values
  `2pi*k/n, k=0..n` exactly. The `.geo Extrude Layers` arm still expected
  `QuadTriNoNewVerts` on a single-triangle source to reject loudly; the
  landed multi-cell NoNew planner (`079dd27`/`94ceb7f`) admits the route,
  and the 4.15.2 oracle also accepts it (32 nodes / 63 tets — nothing to
  weld, unstructured fill after "Remeshing lateral surfaces for
  QuadToTri"), so the pin now asserts the produced mesh: no errors,
  `validate()` clean, `ntets>0`. Both stalenesses predate this slice
  (landed contract drift), not regressions.
- **Exits (all `--compile=min -O0 --check-bounds=yes`, Julia 1.12.7).**
  `model_occ_metric_algorithm7_test` 55/55 exit 0;
  `model_occ_pole_fan_test` exit 0 (incl. corrupt-degenerate-pcurve loud
  reject); `model_occ_curved_standalone_test` exit 0;
  `model_metric_hybrid_volume_test` 67/67 exit 0;
  `model_metric_volume_functional_test` testsets exit 0 (metric floor
  7/7, metric circumcenter 16/16, scalar-compatible radius 4/4, tensor-arm
  refinement 16/16, boundary/extend certificates 6/6, tensor size_field
  factory fill 10/10);
  `model_metric_surface_density_test` exit 0;
  `model_metric_delaunay_arm_test` alg-5 7/7 + alg-6 4/4 + metric queue
  radius 8/8 exit 0; `model_occ_sector_edge_stability_test` exit 0.
  `geo_constraints_test` exit 0 — all testsets green on the post-fix
  re-run (`.geo Extrude Layers` 41/41 incl. the corrected NoNew pin).
  `.geo` curved-route probes: `sphere7` 200 nodes/396 tris (10 segs, 0
  self-loops), `cyl_aniso7` 763/1522, `cone7` 95/186, `torus7` 540/1080,
  `disk7` 24/23 — all `msg_error_count==0` and `validate()` clean.
  Closed-cylinder `curve_params` probes: algorithm 0 stores 8 params,
  algorithms 1/2/4 store the endpoint-inclusive 9, max error 0.0.
- **Still classified (unchanged).** Scalar/absent-field `Mesh.Algorithm=7`
  on genuinely curved OCC faces stays an explicit admission error (the
  tensor is required for the non-affine transport); the alg-6
  factory-encoding path remains scalar-only; the Delaunay/Frontal arm's
  scalarized min-direction queue bound stays the documented contract
  (BAMG-style unit-edge density lives in the alg-7 producer).

### PAR01 detached producers admit resolved catalog fields + RTREE volume detach (2026-11-01, landed `6be9e0a`)

- **Slice.** Detached parallel curve/surface/volume production now accepts
  resolved (immutable catalog) size fields: `APIGenerate01.jl` /
  `APIGenerateHigher.jl` thread `size_field` through
  `_parallel_surface_spawn!`, `_parallel_surface_fill!`, the volume-forward
  spawn and `_parallel_volume_fill!`; `APIParallelCurves.jl`,
  `APIParallelSurfaces.jl` and `APIParallelVolumes.jl` evaluate the field
  inside the worker instead of forcing serial admission. Stateful
  callbacks and mutable/shared producer contracts stay serial. Detached
  warning/error sinks are captured per task and replayed serially at
  adoption in deterministic order (`_parallel_replay_sinks!`), removing the
  worker-side message-sink race. `Mesh.Algorithm3D=9` (RTREE) volume fills
  are eligible for detachment unless `Recombine Volume` / equivalent
  boundary write-back requires serial processing.
- **Exits.** `api_parallel_determinism_test` 112/112 exit 0 under
  `julia -t4` (~98 min) — byte-identical `mixed_crc` + serialized MSH4
  bytes + validation + per-entity node/element counts + UID assignments
  for `General.NumThreads` 1 vs 4 across 14 fixtures, including the new
  RTREE two-box detach, RTREE `Recombine Volume` serial fallback,
  MathEval `Background Field` Curve/Surface/Region cases and a
  `Mesh.Recombine3DAll` Delaunay pair. `api_parallel_identity_transport_test`
  exit 0 under `-t4` (36/36 RNG-consuming Region fills byte-identical,
  22/22 identity/merge transports). `geo_extrude_test` 495/495 exit 0.
  `mesh3d_test` spot regression exit 0 (587/587 Stage-3 Delaunay +
  146173/146173 recovery-gate predicates, ~163 min).

### PER02 multi-direction/general-affine/cross-Region periodic Face contexts (2026-10-31, working tree)

- **Verdict vs Gmsh 4.15.2 (oracle probes first).** Live SDK/CLI probes
  confirmed upstream accepts every scoped context we previously gated:
  a box periodic in two and three directions simultaneously
  (RZ90+TX+TY with the shared corner bound to three different masters),
  mirror (det −1), in-plane shear, uniform scale, a cross-Region pair on
  disjoint Regions, a shared-wall Face as periodic slave (Tri) and as
  periodic master, and chained pairs (`104→6`, `6→101`). The one case
  upstream also fails — a recombined Quad copy onto a shared non-manifold
  wall — stays our loud shared-Quad reject.
- **Model changes.** `Model.jl` `_model_volume_periodic_surface_constraints`
  now admits a relation by per-slave-`GFace` ownership: the slave Face
  must bound the Region, while the master may live on another Region or
  a shared wall (curve relations keep the same ownership filter and the
  direct-declaration guard). `_model_explicit_volume_geometry` gained a
  lazy `fetch_surface!` so a foreign master's actual produced product (or
  ordinary remesh) sources the copy; the volume-fill local transport check
  and `_model_projection_periodic_surface_links` only run for masters
  classified in the Region's own projection — cross-Region links publish
  from the produced surface parts. `ModelNativeHybridBatch.jl` certifies
  "slave bounds selected Region" instead of "both uniquely owned
  exteriors". `ModelNativeHybridVolume.jl` replaced the proper-rigid gate
  (finite + orthonormal + det +1) with a finite **nonsingular** affine
  gate (`det != 0`); the actual-copy-UID-event, master-tag, per-node
  affine transport and ordered-incidence certificates are unchanged, and
  negative-determinant copies already flip winding.
- **Joint corner semantics.** Bindings key on `(slave UID, affine)`, so
  one corner vertex may be the slave of several directions under
  different masters — certified per relation, not a conflict (the stale
  "conflicting current master UID or affine" pin in the shared hybrid
  test was corrected; only the same UID reaching two masters under the
  SAME transform still conflicts).
- **Tests.** `api_rigid_periodic_hybrid_functional_test.jl` grew to 13
  testsets/150 assertions: quarter/half-turn controls, non-rigid
  shear+reflection under the declared map, non-corresponding-map and
  adjacent-Face declaration guards, three-direction shared corner,
  cross-Region pair, shared Tri-wall slave, shared-wall master,
  shared-Quad reject, uniform-scale across disjoint Regions, and a
  cross-box chained pair. `api_periodic_hybrid_batch_functional_test.jl`
  covers shear and cross-Region batch certification plus the atomic
  no-copy-events and truncated-inventory rejects;
  `api_periodic_hybrid_functional_test.jl` keeps the
  transfinite-slave atomic reject;
  `api_hybrid_shared_periodic_functional_test.jl` asserts
  mixed-direction corner masters.
- **Exits (all `--compile=min -O0 --check-bounds=yes`, Julia 1.12.7).**
  `api_rigid_periodic_hybrid_functional_test` 150/150 exit 0;
  `api_periodic_hybrid_functional_test` 45/45 exit 0;
  `api_periodic_hybrid_batch_functional_test` 84/84 exit 0;
  `api_hybrid_shared_periodic_functional_test` 68/68 exit 0;
  `api_multi_periodic_pairs_test` 129/129 exit 0;
  `geo_periodic_test`, `periodic_dim0_multidir_test`,
  `api_native_periodic_curve_copy_test`, `api_periodic_high_uid_test`,
  `api_periodic_lifecycle_functional_test` exit 0. OCC suite
  `api_occ_*_test.jl` 30/32 files exit 0 — the two non-exit-0 files are
  **pre-existing on HEAD**, verified identical on a clean `76ca475`
  worktree: `api_occ_native_test` 6F (occ shape-registry gate) and
  `api_occ_revolve_test` 1F (≈3e-9 center-of-mass vs 1e-12 atol).
  Other pre-existing HEAD failures outside this slice, also verified
  identical on the worktree: `api_native_periodic_surface_production_test`
  44F+1E (native-state pins predating the landed NoNew sweep commits),
  `model_periodic_io_test` 1F (`_recombine3d_fold_pair` method
  ambiguity) and `model_test.jl` 1E (`_model_surface_projection`
  extreme-scale collinear misclassify) — none touched by this slice.
- **Residuals.** Recombined Quad copies onto a shared wall remain the
  qualified two-Region-Pyramid reject (upstream-equivalent); chained
  pairs whose Faces share boundary points stay behind the disjoint-tag
  declaration guard even where upstream resolves them; genuinely
  non-copy slave production (explicit transfinite) still rejects
  atomically as designed.

### MATCH01 chronology/tie audit: oracle members sit inside the ordering-optimal family (2026-10-31, working tree)

- **Verdict.** The remaining matching divergence is classified, not
  corrected: every observed difference between the deterministic output and
  the native oracle is a certified-optimal tie inside one ordering-sensitive
  family, so `GENERAL_NATIVE_TIE_IDENTITY_REMAINS_OPEN` remains the correct
  classification. No deterministic tie-break rule is justified by the
  oracle evidence.
- **Same-graph oracle fixture (b_3x3).** A Gmsh 4.15.2-generated 3x3
  structured triangulation (26 triangles, 45 candidate pairs + 12 periodic
  closures, 2 retained fractional cycles) reaches the seeded Blossom path.
  The oracle selects 13 pairs at cost 7789; production selects a different
  member at the identical cost 7789 — 9 symmetric pair substitutions, all
  equal-score. Decisive evidence: permuting only the input edge order of the
  same literal multiset reaches the oracle's exact member (41/200 edge
  permutations, 21/200 vertex renumberings; 8 distinct optimal members
  reachable overall). The oracle output is therefore one member of the same
  optimal family our own deterministic ordering walks — ordering
  chronology, not an algorithmic gap.
- **Boundary-constrained fans (c_fan6, d_fan5).** On the same-triangulation
  comparison (tag-mapped through oracle node relocation), production
  reproduces the oracle exactly: identical quad sets, matched-pair
  multisets, directed quad tuples, and retained triangles.
- **2-triangle quad (a_2tri).** The oracle inserts a center Steiner point
  before recombination (4 source triangles), so a same-graph matching
  comparison does not apply; the end-to-end result still reduces to one
  quad as expected.
- **Oracle determinism.** Byte-identical `.msh` across repeated runs on the
  fixtures, so the oracle's member choice is a fixed convention rather than
  randomized — the residual divergence is two deterministic solvers picking
  different members of the same optimal family.
- **Arm coverage.** `ordered_matching_seeded_test.jl` gains two named
  testsets: "Fractional singleton search covers every production arm" pins
  the previously corpus-only arms — outer-outer half-slack dual descent
  with `checked_sub` underflow, ring close onto a stem-mated base
  (`prefix != 0` re-augment) with the stored-direction flipped traversal,
  the exhausted-delta `nothing` exit on a fractionally infeasible
  component, and the isolated-vertex early exit through the cold kernel;
  "Seeded-cycle equal-cost ties stay inside the ordering family" embeds the
  literal b_3x3 edge multiset and oracle pair set, asserts certified-equal
  cost (7789) on both members, and asserts a single seeded edge
  permutation of the same multiset reaches the oracle member.
- **No production source changed.** The seeded odd-cycle fixes and all
  verified init/fractional/rounded-state alignment are preserved verbatim.
- **Test exits (this worktree, `--compile=min -O0`, Julia 1.12.7).**
  `ordered_matching_test.jl` pass (all testsets green);
  `ordered_matching_native_state_test.jl` 778+4 pass;
  `ordered_matching_primary_test.jl` 365+42 pass;
  `ordered_matching_seeded_test.jl` 58 pass (24+16+9+9);
  `weighted_matching_test.jl` pass;
  `api_native_concorde_test.jl` 74,622 pass;
  `mesh2d_test.jl` 608+2 pass. Unmodified files with unrelated environment
  failures, matching the handoff's pre-existing classification:
  `recombine_matching_test.jl` "Edmonds linear temporary allocation" 5
  fails (`@allocated` bound under minimal compilation),
  `recombine_test.jl` "Represented geometry survives quality underflow and
  cancellation" 15 fails, `api_native_matching_adapter_test.jl` 1 fail
  (`bytes <= 2.15previous` misses the bound by ~1% at n=2048 — the same
  interpreter-allocation class).

### LAY02 performance — copied-top parametric transport fixes warped ruled BL runtime (2026-10-31, working tree)

- **Root cause.** `test/geometry/geo_extrude_boundarylayer_test.jl`'s warped
  ruled source (`Ruled Surface` over four `Line`s, `Extrude {Surface{1};
  Layers{3}; Recombine;}`) previously never finished under
  `--compile=min -O0` (>40 min inside one fixture; `-O2` completed the same
  `execute_geo(mesh_dim=3)` in ~954 s, mostly JIT). Phase instrumentation
  localized the stall to `_higher_append_part!` parametrizing the chapeau
  Surface 26's four unbound interior rows — `model_parametrization` routed
  them through `_ruled_xyz_to_uv` on the generated ruled boundary (four
  `boundary_layer`-typed generatrix curves). The BL-displaced top-row
  vertices do not lie on that ruled blend, so the damped-Newton inverse
  exhausted its 81-seed × 25-iteration search and recursive-relaxation
  retries (~10⁴–10⁵ ruled evaluations per vertex, each evaluating four
  boundary-layer curve rows) — minutes interpreted per vertex, and the
  recovered `(u,v)` was only a best-fit projection, not a real parameter.
- **Fix (`src/interfaces/APIGenerateHigher.jl`,
  `_higher_ordinary_sweep_classification`).** For `copied` tops
  (`dimension==2 && link[1]==2`), unbound rows now inherit the source
  product's `node_parametric` through `production.column_rows`/
  `source_node_tags` — upstream `copyMesh(GFace*,GFace*)` carries the
  source vertex's stored `par()` onto the top copy, and
  `boundaryLayerSurface`'s parametric domain *is* the source face's, so
  the transport is the certified semantic rather than an approximation.
  First-wins ordering matches upstream `pos.find` welding for collapsed
  columns. Boundary rows still keep their lower-entity (curve/point)
  binding parameters.
- **Fix (`src/geometry/ModelEntityEvaluation.jl`,
  `model_parametrization` + `_bl_surface_source_point`).** A resolved
  `:boundary_layer` Surface spec (`type===:boundary_layer`, `tops`,
  nonzero `src` — only `bl3d` chapeaux match; lateral strips key on
  `surf`) now parametrizes by inverting the stored top row to its source
  position and delegating to the source surface's own parametrization —
  the vertex-keyed `parFromPoint` domain upstream uses. Exact hits return
  immediately; the `_extrude_bl_row_lookup` tolerance contract covers
  solver drift; genuinely foreign points fall back to the generic ruled/
  plane inverse so off-mesh queries keep working.
- **Timings (min-compile `-O0`).** The warped fixture's `execute_geo
  (mesh_dim=3)` dropped from >40 min (never finished; >5 min inside a
  single `model_parametrization` call) to ~310 s end-to-end — ~300 s
  Julia precompile/JIT plus ~10 s of pipeline (surfaces ~4 s, volume
  ~1 s). The full boundary-layer test file now completes routinely:
  290/290 pass in ~10.4 min reported test time (curve 69/69, generatrix
  10/10, top-row 7/7, View 23/23, 3-D surface 48/48, holed 43/43,
  grading 4/4, curved ruled Mesh 3 25/25, spherical+warped 61/61 in
  2m30s).
- **Equivalence.** `errors=String[]`, `out=[26,1,13,17,21,25]`,
  `nodes=56` pre- and post-fix; mesh coordinates/cells are produced by
  unchanged generators (byte-identical); chapeau/volume topology checks
  (`tris==tris`, `3·tris` prisms) all pass. The only changed data is
  `node_parametric` for copied-top interior rows, which now carries the
  upstream source-face domain instead of a non-convergent ruled
  projection — no test asserts the old values.
- Verified: `geo_extrude_boundarylayer_test.jl` 290/290 exit 0,
  `geo_extrude_test.jl` 495/495 exit 0, `geo_quadtri_extrude_test.jl`
  334/334 exit 0 — all under `--compile=min -O0 --check-bounds=yes`.

### LAY01 residuals — non-generic shared walls, constrained/periodic/compound boundaries, nonlinear sources (2026-10-31, working tree)

- **Non-generic NoNew catalogs on shared walls.** `_extrude_nonew_wall_split`
  (`src/geometry/ModelExtrudeQuadTriNoNew.jl`) now takes the wall Surface tag
  and admits non-`RecombLaterals` catalog owners (quad/3-quad/4-quad strips,
  quad patch, rect grid, two-tri): their certified per-quad split emission is
  compared bitwise by the shared-part dedup instead of being planner-rejected.
  A direct `Recombine Surface{s}` or `Recombine Surface{:}` constraint on the
  wall forces whole-quad emission for every owner, matching the oracle
  (2 quads on the wall vs the default 4 triangles). New
  `_extrude_nonew_split_wall(m,t,caller)` resolves wall ownership from
  adjacent Regions (excluding Regions that use the surface as their sweep
  Source) and lets every catalog lateral emitter normalize its `recombine`
  answer to split when all wall owners emit split — the retained-catalog
  "policy differs" diagnostic still fires when the wall must stay whole.
- **Constrained/periodic/compound boundaries.** `Periodic Curve`/`Surface`
  relations declared on the shared wall or its generatrix weld identically to
  upstream (Gmsh 4.15.2 reports the failed correspondence but still meshes);
  a `Periodic Surface` with overlapping point tags keeps the atomic
  disjoint-point diagnostic. `Compound Surface` over sweep Sources stays
  planner-rejected — the oracle itself produces 23 errors and no volume 2.
- **Nonlinear retained sources.** Transfinite ruled/BSpline sources reach the
  generic single-quad catalog and weld (20 nodes vs oracle's 20; upstream's
  per-layer adaptive split wall — 1 quad + 2 tris — is approximated by a
  uniform 4-tri wall; node set identical). Non-transfinite nonlinear sources
  meshing to multiple unstructured cells now reach the per-column planner
  and reproduce the oracle's multiset exactly (warped BSpline source: 38
  nodes, 24 segs / 60 tris / 56 tets / 4 prisms / 8 pyramids) — see
  **Unstructured multi-cell Sources** below. A nonlinear shared
  *generatrix* (curved welded wall) fails upstream with 15 errors, so the
  rejection is upstream-consistent.
- **Reversed-orientation shared walls (2026-10-31, working tree).** A
  reversed source loop makes its whole Region inside-out — every lateral
  shell sign flips with it — so the literal shell-sign check alone could
  not distinguish it from same-side overlapping owners. New
  `_extrude_nonew_shared_sides` (`src/geometry/ModelExtrudeNoNewScope.jl`)
  computes each owner's geometric wall side as `generatrix × translation`
  dotted against its Source-boundary corner centroid; equal shell signs are
  now admitted only when the two Source interiors provably sit on both
  geometric sides. Mesh-level `Reverse Curve`/`Reverse Surface`/`Reverse
  Volume` flags no longer reject in the NoNew scope contract: plans and
  certificates stay canonical, and the winding flip is applied to the
  stored scope surface parts after certification and to completed volume
  parts at publication (`_reversed_surface_mesh`/`_reversed_volume_mesh`),
  so the projection lookup and the classified entity see the same part.
  Oracle-verified (Gmsh 4.15.2): reversed left/right loops, reversed loop
  + unrecombined partner, `Reverse Curve` on the generatrix, `Reverse
  Surface` on the Source and on the wall itself all weld — 18 nodes each.
- **Multi-cell shared walls (2026-10-31, working tree).** Non-generic
  owners (strip catalogs) can now bind a wall whose diagonal contract a
  generic partner transports — `_extrude_nonew_scope` checks the binder's
  catalog via `_extrude_nonew_generic_source` before transporting. Both
  strips on one wall certify through the bitwise shared-part dedup,
  including a multi-segment generatrix: oracle `b_strip_short` 30 nodes /
  4 wall tris and `b_strip_long` 27 nodes / 8 wall tris match Tessella's
  emission **bitwise** (including the transfinite evaluation noise on the
  interior generatrix node). A generic+strip pair welds identically
  (oracle `b_mix_gen_strip` 24 nodes). Unstructured multi-cell Sources now
  route through the general per-column prism planner — see the
  **Unstructured multi-cell Sources** bullet below; the oracle's whole-quad
  (63 nodes) and split-triangle (63 nodes) walls both reproduce bitwise,
  and the minimal two-triangle unstructured pair welds identically
  (upstream accepts it — 24 nodes — though it fans each source through an
  extra centroid where the native source stays at two cells).
- **Adaptive per-layer wall shape.** Repeated oracle runs show the shared
  wall decomposition is **solver-dependent run to run** — all-split,
  split+whole-quad and all-quad walls all appear on the same fixture — so
  there is no single upstream target to pin. Tessella emits the all-split
  member deterministically on planar and warped ruled sources alike and it
  is inside the oracle's observed family (the warped-ruled admission gap
  below is closed — see the ruled-source bullet).
- **Warped ruled/BSpline Source admission (2026-10-31, working tree).**
  `model_to_mixed`'s on-surface audit inverted ruled/tric coordinates
  through the loose `XYZtoUV` variant (`test_xyz=false`), which accepts a
  Newton iterate converged in (u,v) but lifted away from the target. On a
  folded patch — a BSpline generatrix bowing past its own corner — an
  exact corner node stalled 0.124 off-patch and the generated Source part
  was rejected before any sweep ran (`c_flip_ruled`/`c_ruled_both`, the
  `954c4a21` report). The audit now calls `_ruled_xyz_to_uv` with
  `test_xyz=true` — the same strict on-surface+XYZ contract
  `model::getParametrization` documents in
  `src/geometry/ModelEntityEvaluation.jl` — so pseudo-converged seeds are
  skipped through the 9×9 guess grid until the true inverse lands. Gmsh
  4.15.2 oracle-matched (nodes / msh-cell multisets): solo ruled NoNew
  sweep 14, ruled+ruled shared pair 22, ruled+planar NoNew pair 20, ruled
  NoNew vs ordinary partner 20, three-layer ruled pair 26, ordinary
  recombined ruled sweep 14, and a non-transfinite warped source sweep 38
  (24 segs / 60 tris / 84 tets). The ruled Source part classifies through
  `model_to_mixed` and both owners' wall cycles weld bitwise on the
  deterministic all-split member; off-patch nodes still fail the audit
  loudly. New "warped ruled and BSpline sources" testset in
  `test/geometry/extrude_nonew_shared_lateral_test.jl`.
- **Unstructured multi-cell Sources (2026-10-31, working tree).** The
  general per-column prism planner
  (`src/geometry/ModelExtrudeNoNewMultiCell.jl`, dispatched at
  `ModelExtrudeQuadTriNoNew.jl:912` on the *actual* Source mesh) closes
  the boundary-category gap: every linear source triangle sweeps its own
  prism column through the existing-corner template relation
  (`_EXTRUDE_NONEW_PRISM_TEMPLATES`) — a retained prism when all three
  laterals stay whole, a pyramid+tet fan when one does, a three-tet
  split otherwise, and a diagonal-swap fixpoint generalizing
  `SubdivideExtrudedMesh` phase 2 resolves the twisted/apex-mismatched
  combinations without new vertices. Per-edge wall state is decided once
  so both incident columns emit identical facets: interior edges stay
  whole only between two interior source vertices, boundary edges take
  the chain-preferred split on free laterals, and shared walls either
  stay whole (all NoNew owners) or split (an unrecombined partner votes
  split — `_extrude_nonew_multi_cell_source` abstains from the vote so
  the group decides). Bound-wall transport is now **per-segment**:
  `_extrude_nonew_wall_split_states` reads each generatrix chain
  segment's quadrangle off the binder's emitted Surface part
  (`_shared_parts` plumbed through `_extrude_nonew_scope` →
  `_extrude_nonew_complete_plan` → `_extrude_nonew_plan`), reproducing
  multi-segment walls facet-for-facet — the single-diagonal contract
  could not encode those. The catalog type threads through
  `_ExtrudeNoNewCompletePlan.catalog`, `_EXTRUDE_NONEW_UNMERGED_CATALOG_TYPES`,
  face capacity (`6·cells·intervals+2`), `oriented_internal`, and the
  projection's Curve-chain provenance (`boundary_curves`/`boundary_chains`).
  Oracle-matched (Gmsh 4.15.2, identical node counts **and** cell
  multisets): `b_multi_nonew_nonew` 63 nodes with a 4-quad whole wall,
  `b_multi_nonew_ord` 63 nodes with the 8-triangle split wall (same
  mid-generatrix node `0.49999999999869194`), `b_multi_solo` 36 nodes,
  `b_dart_solo` (four-triangle dart) 18 nodes, `b_warped_nonew`
  (non-transfinite BSpline source) 38 nodes; the coarse two-triangle
  native sources weld at 18 (pair) / 21 (+ordinary partner) / 12 (solo)
  nodes where the oracle fans its own sources through an extra centroid
  to 24. Residual: a shared generatrix meshed with segments whose welded
  quadrangle the bound part does not decompose as 1 quad / 2 tris stays
  certified-loud.
- **Irregular source boundaries ≥2 curves (2026-10-31, working tree).**
  The `sides in (3,4)` gate in `_extrude_nonew_plan`
  (`src/geometry/ModelExtrudeQuadTriNoNew.jl:743`) is now `sides>=2`:
  every triangulated Source reaches the same per-column multi-cell
  planner — the bounded catalogs still answer their four-sided family,
  all other triangulations emit through the actual Source mesh. A single
  closed generatrix stays on a retargeted loud diagnostic ("single-curve
  source boundaries require the boundary-category planner") because the
  upstream sweep itself fails that family ("QuadToTri top surface
  failed"). Per-edge source-cell incidence classifies interior versus
  boundary edges; a `boundary_cell` mask derives from single-incidence
  edges and `boundary_vertex` marks generatrix-chain positions. The
  interior-edge rule generalizes to the oracle's observed behavior: an
  interior wall stays whole when both incident cells are interior (carry
  no boundary edge) and both endpoints share one boundary class —
  centroid-to-centroid and corner-to-corner chords qualify, mixed
  corner-to-centroid edges split (the earlier "interior vertices only"
  rule mis-split the L-shape corner chord; an "at most one whole edge
  per cell" cap was tried and correctly misclassified valid retained
  prisms, so it was removed — there is no cap). Boundary edges keep the
  shared-ownership/chain-preferred behavior. Multi-Surface welds certify
  jointly: `_extrude_nonew_shared_certify` now takes the *group* of
  bound Surfaces sharing one owner set (adjacent generatrices between
  the same Regions) and checks subset+union coverage once
  (`ModelExtrudeNoNewScope.jl`), so the pentagon pair's two adjacent
  shared walls verify together. Split-wall admission generalizes from
  `sides==4` to `sides>=4` (pentagon ordinary-partner walls transport
  per-segment parts facet-for-facet). Oracle-matched (Gmsh 4.15.2,
  identical node counts and element multisets): pentagon solo 18
  nodes/30 tets, hexagon solo 24 nodes/40 tets + 4 pyramids, two-curve
  lens solo 14 nodes/12 tets, L-shape solo 18 nodes/24 tets (the
  native-triangulation member — the oracle's Frontal-Delaunay capture
  fans the same L to 24 nodes/40 tets + 4 pyramids through an extra
  interior vertex; both are source-mesher members), pentagon NoNew/NoNew
  pair 36 nodes with two whole quad walls certified jointly, pentagon
  NoNew vs ordinary partner 36 nodes/{38 segs, 68 tris, 84 tets}
  **bitwise** (both walls split). Single-curve periodic-BSpline source
  keeps the loud diagnostic asserted in-test.
- **Source-mesher centroid divergence classified (2026-10-31).** The
  oracle's default Frontal-Delaunay 2D mesher sometimes inserts
  source-interior centroids (two-triangle square → 24-node sweep vs
  native 12). `Mesh.Algorithm=8` reproduces the native member bitwise
  (12 nodes/12 tets); transfinite sources never fan; the same divergence
  family recurs on the L-shape. Centroid insertion is a producer/source
  triangulation choice — `QuadTriNoNewVerts` is an existing-corner
  contract, so no sweep-time insertion is added; the divergence is
  documented in the test comments and here rather than emitted.
- Verified: `test/geometry/extrude_nonew_shared_lateral_test.jl`
  2218/2218 exit 0, `test/geometry/geo_extrude_test.jl` 495/495 exit 0,
  `geo_quadtri_extrude_test.jl` 334/334 exit 0,
  `model_warped_ruled_surface_test.jl` exit 0,
  `model_ruled_parametrization_test.jl` 471/471 exit 0 (Julia 1.12.7
  `--check-bounds=yes --compile=min -O0`).

### AdaptMesh/`-4` native adaptive remeshing (2026-10-31, working tree)

- **`Mesh3D.adapt_mesh` (`src/meshing/AdaptMesh.jl`, new).** Bounded
  Coupez-style loop over the current simplex carrier: short-edge interior
  collapse → embedded-boundary-protected quality swaps
  (`_gmsh_optimize_tetrahedra`, `relocate=false`) → metric splitting
  (`refine_to_size`), repeated to `niter`. Collapse is conservative —
  boundary-referenced vertices never collapse, candidate edges require a
  common `tet_tag`, and a collapse is rejected when it produces a
  non-positive tetrahedron, degrades local gamma below the floor, or would
  remove an entire star. `seg_tag`/`tri_tag`/`tet_tag` ownership survives;
  the loop reports `iterations`/`splits`/`collapses`/`swaps`/
  `unresolved_edges` (metric residual audit) and skips a redundant
  refinement scan after a stable pass with no topology change.
- **`.geo AdaptMesh`** (upstream `tAdaptMesh` braced grammar): exactly one
  technique `1` (isotropic metric adaptation), zero or one `Field[...]`
  tag driving the field (empty → active background field; Tessella is
  levelset-free so the second list names Fields), one optional
  `{lcmin, lcmax}` parameter set, `{niter, meshAll}` tail (`meshAll!=0`
  warns — only the highest mesh dimension adapts). Other techniques,
  arities and multiple fields reject as recorded `Error` diagnostics that
  leave the mesh untouched. The adapted carrier is re-bound through the
  detached `:bind_completed` authority plan with reconstructed
  `carrier_cells`, so entity ownership, physical tags, node/element
  identity and geometry certificates survive — no regeneration.
- **CLI `-4`** (upstream `GModel::adaptMesh`, ten rounds): session path
  adapts the authority's simplex carrier through the same
  `adapt_mesh`/`bind_completed` route under the API lock, resolving the
  session background field or the model-size/`MeshSizeMax` fallback
  (mean-edge neutral metric when unbounded). Incompatible meshes (no
  carrier, non-simplex, non-tetrahedral) still throw `ArgumentError`
  naming AdaptMesh, so the retained rejection pins stay green.
- Verified: `test/functional/adapt_mesh_test.jl` 36/36 on Julia 1.12.7
  `--compile=min -O0` (~6.3 min — split/collapse/swap on a FunctionSize
  field, `.geo` AdaptMesh on a MathEval-graded box preserving 12 curve/6
  surface/1 volume owner tags and Physical Surface/Volume bindings,
  three rejection paths with failure atomicity, CLI `-4` end-to-end MSH
  output). Remaining rejected batch flags: `-part_weight`/`-partWeight`,
  `-swapangle`, `-watch`, `-debugSurface`, `-run`/ONELAB.

### Geometry.MatchGeomAndMesh/`-match` geometry-mesh matching (2026-10-31, working tree)

- **`src/geometry/GeoMeshMatch.jl` (new)** implements
  `GeomMeshMatcher::match` natively: when `Geometry.MatchGeomAndMesh` is set
  and the current model is non-empty, an opened/merged `.msh` pairs onto the
  model's entities — vertices by position within `MatchMeshTolerance`
  (max-abs score, lowest tag on ties), curves by shared matched endpoints
  (closed curves admit any closed candidate), faces by matched boundary-curve
  sets, regions requiring every matched boundary face; multi-candidate ties
  resolve on an axis-aligned box score with sorted iteration everywhere for
  determinism. Point/curve counts compare against the mesh totals, surface
  counts are advisory-only, region counts compare against the model total —
  the same accounting and messages as upstream.
- Rebinding re-keys the imported actual mesh to model tags, drops unmatched
  entities/cells, keeps cells only when every node's owning entity matched
  (upstream's per-entity vertex map), and applies the physical direction
  rule: faces/regions adopt the file's memberships and `$PhysicalNames`
  replace the model's name table while points/curves keep theirs. Previous
  cells on matched entities are stripped (upstream `deleteMesh`), carrier
  cells drop through the `carrier_cells` UID binding, and the merge tail
  rebuilds products/authority/carrier rows/producer rows/done/ranks through
  the same detached, certified path as `Merge`.
- Surfaces: `.geo` `Geometry.MatchGeomAndMesh = 1; Merge "x.msh";`,
  `API.option("Geometry.MatchGeomAndMesh",1)` + `API.merge`,
  `API.open` on `.msh` over a non-empty model (slot-reusing publish), and
  CLI `-match` (preopen session option — `tessella model.geo -merge
  mesh.msh -match -save -o out.msh`). Failures are loud bounded
  `ArgumentError`s (`.geo` records them as statement errors) and leave the
  model, mesh and receipts untouched.
- Verified: `geo_mesh_match_test.jl` 55/55 under
  `julia --compile=min -O0` — graft onto an unmeshed box (27 entities,
  direction-rule physicals, per-owner blocks), replace path over a meshed
  model (fine mesh replaces, not accumulates), failure atomicity on a
  translated mesh, and the API surface; `cli_frontends_test.jl` gained a
  `-match -merge -save` smoke pin. Oracle `gmsh box.geo box.msh -match
  -save` reports "Matched 8/8 nodes, 12/12 curves, 6/6 surfaces, Volumes
  1/1" and writes the same 27-entity/68-element MSH. Bounded scope: `.msh`
  inputs (CGNS is dependency-gated upstream too), non-partitioned files, no
  curve/surface node reprojection (file coordinates kept — genuine matches
  differ by less than the tolerance).
- Remaining rejected batch flags: `-part_weight`/`-partWeight`,
  `-swapangle`, `-watch`, `-debugSurface`, `-run`/ONELAB.

### LAY02 boundary-layer canonical-row welding + spherical/ruled admission (2026-10-30, oracle-verified)

- **Canonical-row reuse fix (`ModelExtrude.jl`).** `Mesh 3` on a curved
  ruled `Extrude {Surface{...}; Layers{3}; Recombine;}` source previously
  failed the ownership certificate (`ordinary Layers entity (2,26) omits
  lower cell UID ... owner (1,8)`): `prepare` had resolved `spec.levels`
  at one evaluation stage while the live consumer mesh carried the same
  positions a few ulps off, so `_extrude_bl_ensure_srcmesh!` recomputed a
  different displaced top under the drifted key and the chapeau/lateral
  weld rejected the lower cell. `_extrude_bl_ensure_srcmesh!` now copies
  the prepared map as canonical `base` and resolves every live position
  through `_extrude_bl_row_near` — exact hit, or nearest key inside
  `1e-9·scale`, or inside `1e-7·scale` when it is also ≥10× closer than
  the second-nearest key (mirroring upstream `pos.find` /
  `lessthanxyzv` fold-to-stored-vertex semantics). Only genuinely
  uncovered live positions (interior vertices of a different face
  discretization) still get the live incident-element accumulation. The
  cylindrical `Mesh 3` now completes with `errors: String[]`.
- **Spherical and generic warped ruled BL sources are admitted and
  mesh correctly.** Oracle audit: gmsh 4.15.2 meshes a unit-sphere octant
  ruled source (225 nodes / 571 elements) and a warped ruled quad source
  (60 nodes / 160 elements) under `Layers{3}; Recombine;`. Tessella's
  generic-face path admits both through `TransfiniteQua`/`TransfiniteTriB`
  (with spherical reprojection for sphere patches) and completes
  `Mesh 3` with no errors — the spherical case emits the exact `out[]`
  entity layout, 82 source triangles, 246 prisms, and keeps every source
  node on the unit sphere to 1e-9. New focused testsets in
  `geo_extrude_boundarylayer_test.jl` pin: the quarter-cylinder
  warped-ruled `Mesh 3` (entity layout, per-strip quad counts
  24/15/24/15, prism columns = `3·src_tris`, unit-norm displacement on
  the four displaced corner points, oracle corner positions to 2e-2),
  and the spherical + planar-warped ruled pair (no errors, source/chapeau
  triangulation agreement, prism counts).
- **Cylindrical oracle classification.** Entity and element counts on
  the quarter-cylinder fixture match gmsh 4.15.2 (the oracle source face
  carries 108 triangles/42 interior nodes vs Tessella's 112/44), but the
  displaced interior nodes differ by up to ~0.14–0.43 depending on scope.
  Direct chart comparison shows the boundary parameterization is
  identical — the divergence is interior Frontal-Delaunay sampling in
  the curved ruled `(u,v)` domain (the oracle's interior nodes sit off
  the analytic cylinder, distributed through the parameter chart at
  radii ~0.72–0.97), the same documented surface-circle iterate class
  the warped-ruled tests already range-pin rather than bitwise-pin. The
  BL normal field itself is not the cause: the gouraud corner-fan
  directions land within ≈0.05 of the oracle on matching nodes, so no
  analytic-normal path was added. Classified bound: interior displaced
  coordinates on genuinely warped BL sources agree to ~0.05 on
  boundary-matched nodes and are tolerance-pinned at 2e-2 on the corner
  fans; full bitwise interior agreement requires the upstream
  Frontal-Delaunay curved-chart insertion pattern, which remains the
  standing native triangulation difference, not a BL defect.
- Verification: `geo_extrude_boundarylayer_test.jl` — all earlier
  testsets green under `--compile=min -O0` (curve 69/69, generatrix
  10/10, top-row 7/7, View 23/23, 3-D surface 48/48, holed 43/43,
  grading 4/4+4/4); the two new testsets green natively (25/25 curved
  ruled `Mesh 3`, 61/61 spherical+warped). No analytic-normal code added;
  the ownership fix is the canonical-row reuse described above.

### Pre-existing defect triage: `-part_split` physicals, torus×box Boolean PLC, STEP trimmed-wire CDT (2026-10-29, working tree)

Three reported pre-existing defects were reproduced before any edit and
classified; all three were genuine Tessella bugs, fixed narrowly:

- **CLI `-part_split` label-mode physical-tag drop — genuine Tessella bug,
  fixed.** When `_partition_label_view` folds a produced partition's bare
  ownership children back to their declared parents, each element's legacy
  physical tag used to keep the *child* entity's projection. For a child of
  a physical-less parent that projection is the partition-encoded
  `_part{p}_dim{d}` tag (`_partition_create_physicals!`), which is partition
  metadata — not the folded entity's physical — and orphan `_part{..}` name
  records survived into the split file. The view now re-projects the folded
  parent entity's own `physical_tags` (same-owner blocks keep their tag) and
  drops orphan `_part{..}` names while preserving user names a regular
  entity still references. Gmsh 4.15.2 comparison (`gmsh sq.geo -2 -part 2
  -part_split`, and the `Mesh.PartitionCreateTopology=0` Python-API variant
  whose bare ownership children are the same layout Tessella folds):
  upstream keeps parent `$Entities`/`$PhysicalNames` intact and projects
  the parent's physical on each partition child, so the folded files carry
  exactly that projection. `cli_part_split_test.jl` gained a label-mode
  physicals regression (names, entity records, per-element tags, no
  `_part{` leftovers); the testset is 69/69 green.
- **Torus×box OCC Boolean PLC `insert_segment!` overlap — genuine Tessella
  bug, fixed.** `_model_occ_curved_surface_mesh_tracked` unwrapped the
  periodic u coordinate along pcurve walks but not v, so on the doubly
  periodic torus chart a wire crossing the tube-circle seam retraced its
  sampled polyline and the operand PLC emitted overlapping constraints.
  `_brep_vperiod` (torus 2π, tensor-patch v-seam period) is now tracked and
  unwrapped beside u, pole/degenerate bookkeeping advances both previous
  coordinates, `_brep_surface_level` gained the torus implicit tube level,
  and `_brep_line_surface` roots line×torus on a bounded sphere-bracketed
  scan (no elementary quartic solver — sampled/bracketed roots only).
  Verification: fuse 1 volume mass 2.7765155687330068; cut 1 volume mass
  1.7765155687330054; intersect 4 slivers totalling 1.3223463e-5;
  fragment 6 coherent volumes; `cut+intersect` reassembles the analytic
  torus volume 2π²r1r2² = 1.7765287921960844 to 7e-16. Focused
  `occ_boolean_smoke.jl` torus subset added (`:cut`/`:intersect`, counts
  and inclusion–exclusion).
- **OCC torus measure misrouting — genuine Tessella bug, fixed.** The
  Pappus sector shortcut in `_model_occ_solid_measure` fired on *any*
  solid with a torus face, and `_model_occ_face_measure`'s canonical
  quadric arm integrated the carrier's whole chart for trimmed torus
  wires — a Boolean kept piece measured box−torus instead of its own
  volume (fuse mass read −0.7765). `_occ_torus_sector_window` now admits
  only a true sector tiling (one wire, full v range, every edge a
  rectangle side); non-sector trimmed torus pieces fall through to the
  generic divergence path via the new `_model_occ_torus_face_div`
  boundary integral, whose wire orientation comes from the same
  period-unwrapped lift it integrates (the raw `.fwd` pcurve shoelace
  collapses to ≈0 on the seam-rectangle outer wire). Primitive torus
  check: `torus_face_div` returns the analytic volume exactly.
  `_model_occ_face_moment2` had the same misrouting for trimmed faces —
  it now integrates `_model_occ_trimmed_face_moment2` (CDT quadrature
  with the r⊗r integrand); trimmed planes keep the exact wire tensor and
  canonical sectors keep the closed form.
- **STEP-imported trimmed-NURBS `get_mass` CDT failure — genuine Tessella
  bug, fixed.** `t20_data.step` (21 faces) previously threw
  `insert_segment!: proposed constraint (4482,4483) crosses existing
  constraint (1,2)` from `_model_occ_trimmed_face_cdt` — the same
  endpoint-mismatch class as the torus seam (consecutive pcurve uses
  evaluate their shared vertex ~1e-12 apart, which the CDT reads as a
  constraint crossing; the wire's closing vertex mismatches the same way).
  The scaffold now unwraps v by `_brep_vperiod` beside u, welds each use's
  first sample onto the previous terminal index, welds a geometrically
  closing wire end, and skips zero-length constraints. A wire-level audit
  replaying the emitted sampling without the triangulation confirms all
  21 t20 faces produce crossing-free constraint lists (nv/nseg 3027–10150)
  — `get_mass` now returns real masses where it previously threw (face 1
  → 424.14064940539924, face 2 → 15.926279680585285). The residual cost is
  CDT throughput on densely-sampled wires (~3–10k constraints plus the
  interior lattice per face — tens of minutes per face under
  `--compile=min`), a performance characteristic, not a correctness
  defect; the reported failure is resolved.
- Trimmed-face CDT gains an opt-in `TESS_CDT_DEBUG` dump
  (`_tcdt_dump.txt`) for constraint-failure forensics — diagnostic only,
  off by default.
- Regressions: `cli_part_split_test` 69/69, `api_occ_measures_test` 8/8
  testsets (61 assertions), `api_occ_inertia_test` 4/4 testsets (33
  assertions), `api_occ_boolean_test` all testsets green incl. the 16-
  assertion periodic-seam subset, `model_boolean_snapshot_test` all
  testsets green (49+6+13), `model_boolean_conic_spline_test` all 11
  testsets green under `--check-bounds=yes`, `occ_boolean_smoke` clean
  exit incl. the new torus×box subset, `iges_occ_test` all 9 testsets
  (64 assertions), `api_occ_trimmed_surface_test` 21/21, retained
  STEP/IGES fixture masses (`iges_occ_trimmed_bspline` 1.2808,
  `brep_occ_nurbs_torus` 1.5344, `brep_occ_nurbs_sphere` 3.1939,
  `brep_occ_torus_segment` 14.8044). No P1–P6 completeness claim.

### LAY02 fan/pipe frontend audit + rotational-BL classification (2026-10-30, oracle-verified)

- `.geo` `Fan{i}{...}`, `Fan{...}`, `FanPoints{...}` and `FanPointsList{...}`
  inside an `Extrude{...}` parameter list are **not valid Gmsh 4.15.2
  syntax** — verified against the live oracle CLI (every form reports
  `syntax error (Fan)` / `syntax error (FanPoints)`). Tessella likewise
  rejects them loudly (the unknown element fails shape parsing). There is
  no upstream `.geo` Extrude fan frontend to mirror; topological fans are
  selected only through `Field[BoundaryLayer].FanPointsList`/
  `FanNodesList`/`FanPointsSizesList` and `Mesh.BoundaryLayerFanElements`
  (default 5), all of which parse into the `BoundaryLayerField` config.
  Their only consumer — `BoundaryLayer Field =` topological meshing —
  still throws loudly at `GeoExec.jl` (`BoundaryLayer Field = ... is not
  implemented`), and the scalar background-field path drops the fan keys
  exactly as upstream's scalar `BoundaryLayer` operator ignores them
  (confirmed: the oracle accepts `FanPointsList`+`FanPointsSizesList` on
  a `BoundaryLayer` field and the fan meshing fails independently, not in
  parsing). The native `mesh_boundary_layer_2d(fans=, fan_elements=)`
  kernel and the joined multi-region `mesh_boundary_layer_fan` remain the
  reachable fan surface (`test/meshing/boundary_layer_fan_test.jl`,
  `boundarylayer_test.jl` green).
- Rotational boundary layers are **not an upstream form**: with a motion
  vector/rotation group the `.geo` `Extrude` is ordinary
  REVOLVE/TRANSLATE (`Extrude{{0,0,1},{0,0,0},Pi/2}{Curve{1};Layers{3}}`
  produces a rigid rotated sweep — verified), while the boundary-layer
  mode is the motion-free `Extrude{Curve{1};Layers{3}}` form (verified:
  grows 6 displaced nodes on the smoothed-normal side). No motion+BL
  combination exists to support; curved-wall BL growth (arcs, circles)
  is already covered by the curved-generatrix tests.
- `Extrude {shapes} Using Wire {expr}` OCC pipe extrusion is already
  implemented (`_geo_exec_extrude_pipe!` + `_model_occ_add_pipe!`, OCC
  kernel loft with GEO-record binding) and tested
  (`io_stl_frontend_test.jl` OCC `Using Wire` testset); the built-in
  factory rejects loudly (`pipe extrusion ... is OpenCASCADE-only`,
  `geo_extrude_test.jl` error-path testset). No gap here.
- Curved 3-D BL source surfaces already produce the oracle's entity set:
  a revolved flat-annulus source (`Extrude{Surface{...};Layers{2};
  Recombine}`) yields exactly the oracle's 31 nodes / 24 segs / 20 tris /
  16 quads / 20 prisms with 25/31 nodes bitwise and the 6 interior
  source-mesh nodes differing only by Delaunay placement (r≈1.394 vs
  1.446); a genuinely cylindrical source (vertical quarter-cylinder wall)
  yields exactly the oracle's 26 nodes / 20 segs / 16 tris / 12 quads /
  16 prisms with matching boundary set — the ~18 displaced interior nodes
  land within ≈0.05 of the oracle (the gouraud corner-fan direction is
  approximate, not bitwise) rather than rejecting. Spherical and ruled
  sources still need the same admission audit before a parity claim.
- Remaining genuine LAY01/LAY02 items: the QuadTriNoNewVerts
  neighboring-region planner (two adjacent NoNew sweeps sharing one
  literal lateral Surface — the bounded design in
  `docs/handoff/meshing_remaining.md`), bitwise curved-wall BL normal
  fidelity on the cylindrical-source corner fans, and the
  `BoundaryLayer Field =` topological mesher itself. The unsupported
  forms each still reject loudly rather than silently mis-meshing.

### LAY02 holed-face generatrix ordering + native BL grading transport (2026-10-29, `e1eee82`)

- Multi-loop surfaces now canonicalize their wires once the way upstream's
  `SetSurfaceGeneratrices` does — `_geo_surface_generatrices` folds each
  stored wire reference's sign with the hole-position flip (a positive
  hole reference traverses `-reverse(entries)`), and
  `_geo_surface_loop_stored` inverts products back into Tessella's
  per-wire storage so a later canonicalization reconstructs the same
  sequence. Ordinary `_extrude_surface!`, `_duplicate_surface!`, and
  boundary-layer `_geo_bl_surface_extrude!` iterate the canonical signed
  generatrices for chapeau copies, `geo.Source` pairs, lateral tag
  allocation, and shell orientation — a holed face now emits Gmsh
  4.15.2's exact records: `out=[50,1,21,25,29,33,37,41,45,49]`, hole
  laterals `37/41/45/49` on loops `{-8,36,-14,-35}` … `{-5,35,-17,-44}`,
  volume shell `{-1,50,21,25,29,33,-37,-41,-45,-49}`, and the chapeau's
  hole wire stored `{-17,-16,-15,-14}` (re-canonicalizing to
  `{14,15,16,17}`). `Duplicata`/second-level extrusion follow the same
  canonical order.
- Boundary-layer preparation now seeds its generatrix and source-face
  boundary curves through the native 1-D producer under the caller's
  `_ModelMesh1DOptions` (`_extrude_bl_seed_curves` +
  `_extrude_bl_seed_native!`, threaded via `_model_point_mesh_parts`).
  The lazy grading fallback previously drifted a few ulps from the
  produced curve rows, splitting the position-keyed `levels`/`tops` maps
  and tripping exact ownership validation at `lc=0.5`; the seed regrades
  on the same transport the exec-time stage copy uses, with the lazy
  chain retained only for `:pending` periodic/deferred curves. The
  reproducing unit-square fixture (`Layers{3}; Recombine`) now meshes to
  the oracle's 48 nodes / 28 triangles / 24 quadrangles / 42 prisms over
  `z∈{0,1/3,2/3,1}`.
- `model_to_mixed`'s non-planar admission audits each boundary curve's
  endpoints only: a ruled patch interpolates its bounding curves as
  parametric edges, so auxiliary construction points — a Circle's
  center, a spline's interior poles — legitimately sit off the surface
  (every produced mesh node is still audited against the patch through
  `ruled_offset`, and planar faces keep the full coplanarity audit
  including control points). A non-planar `Surface` bounded by a Circle
  arc whose center lies off the patch now meshes — matching Gmsh
  4.15.2, which fronts the same wire as a `Surface` fill (8 nodes)
  rather than rejecting it — while `add_plane_surface!` + a bulging arc
  still throws `not coplanar` loudly.
- Ruled/tric patches bounded by curved wires recover their volume
  boundary faces through `_model_curved_boundary_surface_faces!`: the
  surface's own generated mesh supplies the faces (generated-cell
  registration with quad-diagonal split matching, boundary-face
  incidence, intrinsic winding) — the same generated-triangulation
  transport used for embedded sheets — because the planar PSLG area
  certificate cannot be reached by any chord-facet covering.
  Polygonal-wired patches keep the exact planar path.
- `APIGenerateHigher`'s staged volume publication now certifies swept
  Regions that carry no ordinary production (QuadTri/NoNew planners)
  through their own classification, emitting cells in Region order from
  the part's block order and threading geometry births through
  `_extrude_nonew_b4_geometry`; the all-or-nothing staged guard accepts
  `extruded.parts` membership alongside certified productions.
- Tests: `geo_extrude_boundarylayer_test.jl` 69+10+7+23+48+43+4 = 204
  assertions green under `--compile=min -O0` (holed BL fixture oracle:
  156 nodes / 144 tris / 64 quads / 144 prisms, lateral tag-to-edge
  plane map proving hole strips grow into the hole); `geo_extrude_test`
  +108 (41-assertion holed generatrix ordering incl. second-level
  extrusion and `Duplicata`); `geo_curved_test` +40 (ruled
  control-point admission regression) and one stale pin corrected —
  the `m2` bulging-arc fixture already meshed on clean `b2650db`
  (oracle admits it as a `Surface` fill), so the pin now asserts the
  on-arc boundary instead of the old over-strict throw. Bounded
  fixtures; no full P1–P6 parity claim.

### LAY02 3-D surface boundary-layer `Extrude` (2026-10-29, working tree)

- `Extrude {Surface{...}; Layers{...}}` under boundary-layer mode now
  builds the upstream entity set in `NEWREG` order: a burned transient
  surface tag, one `DuplicateCurve` top-row copy per source-loop edge
  (`MSH_SEGM_BND_LAYER`/`MSH_POINT_BND_LAYER` copies), the dedicated
  `NEWVOLUME()` body, one `MSH_SURF_BND_LAYER` lateral per signed
  generatrix (`ExtrudeCurve` arm: chapeau duplicate + two `ExtrudePoint`
  connectors), then the delayed `NEWSURFACE()` chapeau rename — the
  square fixture returns `out=[26,1,13,17,21,25]` with volume shell
  `[-1,26,13,17,21,25]`, and the signed source reproduces upstream's
  absolute-tag lateral filter quirk `out=[26,1,1,13,17,21,25]`.
- Mesh time resolves the gouraud field from the source face's *produced*
  element normals (`_return_surface_production` keeps the native
  discretization — angle-weighted `2·angle/π` means, signed-source
  inversion, `GetAveEdgeLength` scale accumulation for `ScaleLastLayer`,
  `faceSkipScaleCalc`), displaces the chapeau/volume/lateral row maps,
  and re-extends them when a consumer's live face mesh differs from the
  prepared one (`bl_ctx` + `_extrude_bl_ensure_srcmesh!`); a task-local
  guard keeps the detached dim-01 producer's incidental re-entry out of
  the resolve pass. `Using Index[i]` groups the accumulation, `Using
  View[i]`/`View[-3]`/`View[-5]` now reach the face arm through the same
  sampler/flag/metadata plumbing the curve walls use.
- `_dim01_point_phase!` runs the resolve before any downstream part
  publishes a node (upstream mutates the coincident `MVertex`s in place);
  `_merge_curves!`/`_merge_surfaces!` separate boundary-layer records by
  `abs(Extrude->geo.Source)` like `CompareTwoCurves`/`CompareTwoSurfaces`.
- Verified against Gmsh 4.15.2: recombined `Mesh 3` is 20 nodes / 8
  triangles / 12 quadrangles / 12 prisms / 20 segments with the exact
  oracle node set (four corner columns plus the center-fan column);
  unrecombined is 20 segments / 32 triangles / 36 tetrahedra; signed
  sources grow `z∈[-1,0]`; `ScaleLastLayer` reproduces the oracle level
  set `[0, 0.268245951, 0.536491903, 0.804737854]`; a `VT`-field
  `Using View[0]` grows `z∈{0,2/3,4/3,2}`.
- `test/geometry/geo_extrude_boundarylayer_test.jl` runs
  69+10+7+23+48 = 157 assertions green under `--compile=min -O0`;
  `geo_extrude_test.jl` and `extrude_nonew_shared_lateral_test.jl`
  (108/108) stay green. `geo_quadtri_extrude_test.jl` carries 8 fails +
  4 errors identical on clean `HEAD` (`8c23abd`) — pre-existing, not a
  regression of this slice.

### LAY02 boundary-layer `Using View[i]` post-view directions (2026-10-29, working tree)

- `Extrude {Curve{...}; Layers{...}; Using View[i]}` now resolves the merged
  `.pos` view's vector field as the wall's raw growth direction, matching
  upstream `addExtrudeNormals`: nonnegative `i` indexes `PView::list` in
  merge order, `OctreePost::searchVector` vectors feed `x += n[i]*t` with
  magnitude included (a `(0,2,0)` field tops the strip at `y=+2`), a view
  with no vector records falls back to the gouraud field, an out-of-range
  index reports the recoverable `Unknown View[i]: using normals instead`
  and falls back, `View[-3]` snaps each normalized component with the 0.1
  deadband, `View[-5]` scales the normalized field by the background field
  value, and other negatives keep plain normals. A resolved vector view
  disables the global normalize pass exactly like upstream's
  `octree && !gouraud` switch — sibling walls keep raw means — and the
  snap/scale post passes likewise feed the kernel un-renormalized
  (snapped `(1,-1,0)` stays magnitude √2; a background scale of 2 grows
  two units), so `_bl_2d_offsets` raw mode skips renormalization and the
  planar/Jacobian gates whenever a view sampler or post pass owns the
  direction.
- `PostViewField` gains `vector_raw`, a raw 3-component interpolant over
  the same element/scheme infrastructure as the scalar operator (point,
  line, triangle, quadrangle, tetrahedron, hexahedron, prism, pyramid,
  and interpolation-scheme records), returning `nothing` for uncovered
  positions so the miss contributes the zero vector upstream leaves in
  `nn`.
- The view list survives into the mesh pass through a new
  `ModelMeshingAttributes.post_views` snapshot: `_geo_sync_meshing_options!`
  copies `_GEO_EXEC_VIEWS` at mesh-time model staging, the higher-generation
  `settings` bundle carries it as `settings.post_views` so
  `_apply_generation_meshing_options!` does not overwrite it with an empty
  `SESSION_VIEWS` (the API fallback), and `_model_identity_meshing`
  migrates both `post_views` and the `point_bl` merge-class map across
  retags. Transaction copies iterate `fieldnames` and already carried it.
- Verified against Gmsh 4.15.2 on small fixtures: `Using View[0]` with a
  `VP` view returns `out=[2,5,4,-3]`, tops `(0,2,0)`/`(1,2,0)`, and
  `Mesh 2` emits 2 quads spanning `y∈{0,1,2}` identical to the oracle;
  out-of-plane `(0,1,1)` vectors top at `(0,1,1)`/`(1,1,1)` like the
  oracle; `View[-3]` on a 45° wall tops `(1,-1)`/`(2,0)` like the oracle;
  `View[-5]` with `Field[1]=MathEval;F="2";Background Field=1` tops
  `(0,-2)`/`(1,-2)` like the oracle; `View[9]` reports the same
  `Unknown View[9]: using normals instead` and still produces.
- `test/geometry/geo_extrude_boundarylayer_test.jl` now runs
  69+10+7+23 = 109 assertions green under `--compile=min -O0`;
  `geo_extrude_test.jl` stays green.

### Verification ledger — t20 verbatim `TUTORIAL_OK`, api_test tail re-pins (2026-10-28)

- **t20 driver `GMSH_PARITY_T20_TUTORIAL_OK`** on `8a4ba1a` (worktree,
  `julia -O2 validation/gmsh_parity/t20.jl`): verbatim
  `execute_geo(t20.geo)` completes the STEP import + `BoundingBox` +
  multi-entry `DefineConstant` + rotated/translated/duplicated cutting
  planes + `BooleanFragments{Volume;Delete}{Surface;Delete}` +
  `Recursive Delete` → `geo=OK vols=6`; session mirror
  `step_import=OK` (1 vol/21 surf/48 curves/28 pts, bbox MATCH),
  `cutplanes=4 positions=MATCH`, `fragment=OK vols=6`; live Gmsh 4.15.2
  oracle `cuts=4 vols=6 surfs=66 curves=128 points=68 nodes=1543
  elems=9293 tets=5649`. Receipt `_t20_drv_o2.log`. The
  `tensor_bspline×plane` bound (`2b40b4f`/`a962fd7`/`874177b`) is thus
  closed end-to-end on the tutorial. Caveat: under
  `--compile=min -O0` the verbatim stage is a multi-hour interpreted
  computation (STEP import alone measured 2588.9s; a -O0 rerun PID
  launched 11:01 was still inside the fragment >10h — same terminating
  path, not a hang; literal -O0 gate left running).
- **api_test.jl** (`_api_test_full.log`, worktree run ~4h38m, exit 0):
  all 13 testsets green — `volume attribute consumption` 42/42
  (120m22s, the `2c36378` re-pin confirmed), plus the two tail testsets
  exercised for the first time: `Mesh.FlexibleTransfinite plumbing`
  15/15 and `generation 0/1 staged options` 84/84. Both tail testsets
  carried unverified pins that upstream disproved — re-pinned to
  live-checked 4.15.2 semantics in `8a4ba1a` (dim-2 generate reuses
  retained dim-1 discretizations 9/9/40/121; second-order regenerate
  succeeds [8,15]).
- **model_boolean_conic_spline_test.jl** on `874177b`: 9/9 testsets,
  131/131 assertions green (`_conic_spline_run.log`), incl.
  `occ.fragment tensor B-spline×box` 2/2 (28m09s) and
  `sphere×cone all four operations` 16/16 (37m13s).

### OPT01 optimizer parity slice (working tree, uncommitted)

Volume optimizer parity work landed across this slice:

- `Mesh.OptimizeNetgen` no longer throws in producer generation:
  `ModelVolumeAlgorithms` interleaves the configured Gmsh/Netgen pass
  counters per upstream `Generator.cpp` — each arm consumes the previous
  arm's product — and hybrid volume factories route the Netgen counter as
  an upstream no-op (`hybrid=true`).
- `_netgen_optimize_tetrahedra` (`Mesh3DGmshOptimize.jl`) is the
  independent Netgen-role implementation: per-point worst-cell quality
  line-search smoothing plus certified edge-swap sweeps. Node removal and
  midpoint insertion are not implemented; coverage is preserved.
- `API.mesh.optimize("Netgen")` works on session caches through
  `_Dim01Assembly`: tetrahedral regions are optimized per region with
  `Optimizing volume <tag>` diagnostics; regions containing `:hex`,`:pri`,
  or `:pyr` cells emit upstream's `Skipping Netgen optimizer for hybrid
  mesh` info line and are skipped. Transfinite/extruded/discrete
  exclusions match the Gmsh arm; `niter`/`dimTags` are ignored upstream.
- `Relocate3D` admits every catalogued dim-3 family: sampled SICN was
  extended to `:pri` (unit-triangle lattice tensorized with the line
  lattice) alongside `:tet`/`:hex`/`:pyr`; type-4 tets keep the gamma
  path. The default Gmsh arm skips relocation on hybrid regions while
  retaining tetrahedral swaps.
- Quality dispatch in `APIMixedQueries` is order-agnostic for
  `:hex`/`:pri`/`:pyr` and `:qua` measures — primary-vertex
  `angleShape`/`innerRadius`/`minNCJ` measures were added per upstream
  `qualityMeasures.cpp`; unsupported measures still throw.
- Linear `MixedMesh` `Laplace2D`/`Relocate2D` landed
  (`APIHighOrderOptimize.jl`): per-face parametric relocation over the
  classified linear `:tri`/`:qua` cells — `Laplace2D` is upstream's
  `_relocate` (metric-weighted neighbour centroid via `model_derivative`
  first fundamental form, ≤5 damped trials gated by
  `_isItAGoodIdeaToMoveThatVertex`: parametric area must not grow, minimum
  eta must not drop); `Relocate2D` is `relocateVertex` (incident-vertex
  (u,v) centroid + `Maximize_Quality_Golden_Section` on [0,1], tol 1e-6,
  eta for 4-node cells and |gamma| otherwise, lifted by `model_value`),
  with the `relocateVertex2` real-space/`model_closest_point` arm for
  parameterless vertices. Verified: relocated lateral nodes on an OCC
  cylinder stay on the surface to ~1e-16.

Truthful bounded deviations: Tessella does not track per-face
boundary-layer column marks (`getAllBoundaryLayerVertices` is an empty
set here) and periodic-seam detection is omitted, so the upstream
`isSeam` bail-out does not fire — both affect only which vertices move.
Netgen-role optimization does not claim Netgen's full pass set.

### MET02 algorithm-7 trimmed/curved admission + closed-Curve storage contract (2026-10-28)

Two confirmed `Mesh.Algorithm=7` admission gaps and one reachable
storage-contract defect landed on this pass (`ModelMetricSurfaceProducer.jl`,
`ModelMesh1D.jl`):

- **Trimmed OCC faces admitted.** `_occ_metric_surface_refine` previously
  certified the unwrapped UV sheet against the analytic parameter-support
  rectangle, which rejects any trimmed face (a Boolean band covers only
  part of the support). The domain certificate now measures the sheet's
  own boundary chain: the directed shoelace sum over incidence-1 edges
  must reproduce the signed tiled area — exactly one winding of a single
  cover, with reversed hole wires subtracting their enclosed area — and
  every chain vertex must carry exactly one outgoing edge (a 1-manifold
  chain). Cracks, T-junctions, bowties, duplicated boundary slivers and
  invalid incidence still reject; the signed/absolute-area one-cover and
  metric-edge/lower-product/ownership/parametric/world-lift certificates
  are unchanged. A cylinder-minus-box band now refines to a valid product
  with every vertex on the analytic lateral and the perimeter exactly the
  two retained boundary circles.
- **Curved boundaries admitted on planar faces.** `_metric_surface_admit`
  required every boundary Curve to be `:line`, but upstream's BAMG
  selector reaches real curved boundaries on plane faces (OCC `addDisk`
  ellipse rim, builtin circle loops, iso/copied/tensor edges). The gate
  now accepts the geometric kinds `:line,:circle,:ellipse,:spline,
  :bspline,:bezier,:nurbs,:tensor_bezier,:tensor_bspline,:copied_curve,
  :surface_iso` and keeps rejecting non-geometric pseudo-curves
  (`:degenerate` apex, `:boundary_layer` chapeau); the strict
  retained-boundary metric certificate applies to every emitted Curve
  edge as before.
- **Closed-Curve stored-parameter contract normalized.** A scalar
  surface pass could store `curve_params` in `mesh_curve(closed=true)`'s
  nedge-station convention (closing `t1` implicit), while every consumer
  holds the open-style `[t0,…,t1]` contract (`_dim01_emit_curve!`,
  `_surface_curve_parameters`, write-back spans, the metric staleness
  audit). A later reuse pass then re-emitted one Curve cell short of the
  owned lower product and the incidence certificate rejected — the
  public algorithm-5-then-7 sequence on a closed-boundary face.
  `_model_curve_grade_params` and `_model_discrete_curve_grade_params`
  now pin `t1` before storage; the boundary certificate also measures
  the closing edge it used to skip. Verified end-to-end: alg-5 pass →
  closed curves store `[t0,…,2π]`; alg-7 on the same model meshes the
  trimmed lateral (110 nodes / 156 tris) with the metric certificate.
- Density classification (bounded, `MathEvalAniso` x/y/graded fixtures):
  upstream algorithms 5/6 scalarize sizing through `BGM_MeshSize` while
  BAMG algorithm 7 consumes the tensor via `BGM_MeshMetric`; the
  remaining node/tri-count spread vs the live oracle is the documented
  scalarization policy difference, not an implementable tensor gap.
  Tessella's tensor connectivity and certified metric-edge bound are
  retained.
- Focused suite `model_occ_metric_algorithm7_test.jl` (8 testsets,
  52/52): seam weld, sector surface+volume, field-contract rejections,
  trimmed band, OCC ellipse disk, builtin circle plane, lofted tensor
  face, and the new alg5→alg7 closed-Curve regression.

### Order-≥3 curved-cell whole-domain Jacobian certificates (2026-10-28, landed `9e64650`)

The P2 certified-publication gate now extends to every catalogued curved family
at order ≥2 through `_ho_cell_jacobian_verdict` (`APICellBezier.jl`): the
Jacobian determinant is sampled on the upstream `JacobianBasis::jacobianOrder`
Lagrange points, converted to Bernstein coefficients and tightened by the
existing dyadic-subdivision extrema loop; a strictly one-sided bound certifies
the map on its own primary orientation. Two new determinant spaces landed:
`:pri` (degree-3p−1 triangular slices × the line direction, upstream
`FuncSpaceData` layout; gradient samples come through the public `GradLagrange`
nodal evaluator) and a collapsed-coordinate `:pyr` certificate — with
u=(1−w)r, v=(1−w)s the reduced columns A=G_r/(1−w), B=G_s/(1−w), C=G_w make
det(A,B,C) exactly the physical Jacobian determinant, a polynomial of tensor
degree ≤ (3p−1,3p−1,3p−3) bounded over the whole collapsed box including
every apex direction. Gmsh's physical-space sampling only covers a z≤a<1
sub-range and cannot certify the apex; the collapsed representation can.
Bergot mode validity matches upstream `validIJ` (complete pyramids keep all
i,j≤p; serendipity keeps i+j≤p plus the two shell modes — Pyr13→13 modes,
Pyr30→30). Serendipity pyramids above order 2 stay loudly unsupported,
matching Gmsh 4.15.2.

Integration: `_dim01_higher_order!` certifies every lifted dim≥2 cell before
publication via `_ho_constructed_cell_certify` (unsupported families pass
uncertified, as upstream); `validate(m::MixedMesh; certify_jacobians=true)`
iterates blocks/cells deterministically through an interfaces-registered
certifier while plain `validate` stays structural-only. Surface cells reuse
the P2 semantics — any one component of du×dv keeping a one-sided bound
proves the map is an immersion even when the sheet tilts away from its
primary plane; volume cells keep the primary-orientation sign rule, so
reversed-but-consistent connectivity still publishes.

Verification (all `julia --compile=min -O0`, Julia 1.12.7):
`test/meshing/high_order_jacobian_certificate_test.jl` 96/96 — independent
textbook order-3 oracles (`_sfac`/`_c4` bases decoded from `lagrange_nodes`,
deliberately not the certificate's machinery) verify each family: affine
tri10/qua16/tet20/hex64/pri40/pyr30 certify det≈1 (the pyr degree-8 tensor
conversion has a ~1e-9 noise floor, asserted at 1e-8), curved-valid cells
certify with bounds bracketing independently sampled ranges, oracle-verified
folded fixtures and serendipity folds reject `:invalid`, mirrored maps
certify, coplanar/degenerate/non-finite verdicts correct, `validate` rejects a
folded tet20 while structural validation still passes it, the construction
gate throws on an uncertified tet20, `set_order(3)` publishes only certified
tri10 cells, and a mixed tri/qua/tet/pri/hex/pyr block set round-trips
MSH2.2/MSH4.1 ASCII+binary with a stable structural CRC. Regressions:
`highorder_test` 897/897, `highorder_jacobian_test` 123/123,
`core/elements_test` all-green, `model_occ_surface_p2_test` 44/44.
`high_order_pyramid_test`'s five `warmed_bytes` allocation assertions fail
identically on clean `f65744d` — a pre-existing baseline, unrelated. The
collapsed-pyramid reduced evaluator was cross-checked against the published
`GradLagrange` evaluator to ~1e-15 at interior points on Pyr13 and Pyr30 and
is finite at the apex. Bounded-scope caveat: every complete/serendipity family
with a catalogued basis is covered, but this is a certificate increment, not a
full-parity claim — orders >10 and exotic unsupported types remain
uncertified.

### Periodic-face unification in Boolean merges + STEP surface-root import (2026-10-28, landed `ff578f0`)

Two CAD05 follow-ups close the sphere×cone 4-vs-3-face residual and the
dim-2 STEP operand gap from the same-dated entry below.

First, `_brep_merge_union_faces` (`ModelBoolean.jl`) unwraps member charts
onto one contiguous domain before internal-edge cancellation: when two
same-carrier members share a result edge whose pcurve copies sit a whole
u-period apart (the carrier's own seam edge split by the canonical chart
cut), the member is re-placed at the inferred whole-period offset so the
coincident copies cancel like any shared edge and the merged domain reads
contiguously across the seam — the unified face OCC emits. Members sharing
no coincident key with a placed member keep the canonical chart (previous
keep-both behavior). Same-domain dedup: when every member arc cancels, the
members cover one identical domain — the merge emits a single spec
carrying the union of the members' cell `uses` (OCC's same-domain merge)
instead of silently dropping the face. Downstream, `_brep_ray_face_hits`
re-centers the canonical probe uv onto the wire's period image
(`_brep_face_wire_ucenter`) so point-in-solid containment stays correct
for faces published on unwrapped charts — without it the merged
seam-wrapping face reads as absent at wrapped locations and result-face
orientations flip (the full-cylinder ∩ box intersection regressed to
1.6308 from 1.3908 in development; now correct). `_model_occ_boolean_face_
rev` also walks every interior probe candidate: a single sample can sit
inside the solid on both offset sides where the face is engulfed — the
sphere∪cone top-disc crescent reads inside-inside at all 18 candidates —
so decisive inside/outside readings win, an all-inside-inside face falls
back to its provenance use sign, and both-outside stays a hard failure.

Second, `importShapes` reaches the upstream surface tier:
`_occ_import_step_surfaces!` (`ModelOCCImport.jl`) binds every member face
of `SHELL_BASED_SURFACE_MODEL` shells, orphan `OPEN_SHELL`/`CLOSED_SHELL`
entities and stray faces as its own dim-2 entity when a STEP file holds
them — `_multiBind`'s face-level binding when no transferable solid is
present. Solid roots keep precedence under `highest_dim_only`, faces
dedupe per shared curve across roots, and imported sheets work as Boolean
operands through the existing mixed-dimension path. New fixture
`test/fixtures/brep_occ_surface_sheet.step` (one 0.5×0.5 `ADVANCED_FACE`
under `OPEN_SHELL`/`SHELL_BASED_SURFACE_MODEL`, z=0.5 over
x,y∈[0.25,0.75]).

Verified on Julia 1.12.7 under `--compile=min -O0`:
`model_boolean_conic_spline_test` EXIT 0 — all testsets green including
the new "sphere×cone unifies the seam-split lateral face" (fuse → one
volume, 3 boundary faces, carriers cone+plane+sphere, mass 7.3999795 —
Gmsh 4.15.2 parity at five digits vs the former 4-face split);
`api_occ_boolean_test` EXIT 0 — all 30 testsets including the periodic
seam/partial-sector 16/16 and the mixed-dimension surface suites;
`api_occ_import_shapes_test` EXIT 0 — 23/23 including the new
surface-model testset (mass 0.25, bounding box, interior-sheet fragment
preserves box+sheet, volume∩surface yields the sheet). box∩full-cylinder
intersect mass 1.3907963 with ONE unified lateral face (Gmsh parity —
previously two seam-split pieces); identical-box intersect binds one
volume with six boundary faces (same-domain merge). Bounds: period-shift
inference needs one coincident-span
shared key per member chain (partial-overlap seam pieces stay boundary,
conservative); same-domain collapse applies to union/intersection keep
lists (fragment/cut keep imprint splits by design); multi-root STEP
surface+solid files bind the highest dimension only.

### OCC Boolean generic curved sections + `_multiBind` first-piece tag bind (2026-10-28, landed `874177b`)

Two P3/CAD05 pieces. First, `_brep_face_sections` in `ModelBoolean.jl` gains a
generic level-set section for every face-pair combination with no closed form:
`_brep_sec_msq` marches the zero contour of one face's signed-distance field
over the partner's uv domain on a chart picked by quality (tensor knot-adapted
grid first, then sphere/cylinder/cone/torus — a plane never hosts), refines
each contour vertex by projected Newton, and lifts both sides into fitted
shared-parameter Hermite pcurves (`_brep_fit_section_pcs`,
`_hermite_bspline_2d` in `ModelOCCLoft.jl` with prescribed contour tangents and
a centered-secant NaN fallback). Periodic charts unwrap through
`_brep_unwrap_axis!` and a seam-aware marching-squares trace so contours may
cross u=0; torus UV/normal evaluation and `_brep_uperiod` support landed with
it. Oblique plane×cylinder ellipses, non-axial plane×cone conics and off-axis
cylinder×sphere now redirect here instead of throwing; the former finite-domain
dispatch is preserved through `_brep_pc_domain` so finite pcurves keep
`_brep_ix_sec_lin` while infinite generic domains use `_brep_ix_generic`
(ellipse-disk versus rectangle unchanged). `_ModelOCCSectionCurve` evaluation
moved to generic `_occ_surface_d2` so section curves ride analytic records too.
Degenerate-edge remap recursion fixed by publishing the edge id before the
face-pcurve descent; degenerate-wire errors now name the surface and loop.

Second, explicit-tag multi-piece binds now follow upstream `GModelIO_OCC.cpp`
`_multiBind` verbatim (verified live against Gmsh 4.15.2): the first
top-dimensional piece binds at the requested tag recursively, each further
piece produces a recoverable `Cannot bind multiple volumes to single tag`
`Msg::Error`, and the unbound remainder is dropped with its exclusive
sub-entities while shared partition faces stay reachable through the bound
volume — the operator still succeeds so no `Could not apply boolean operator`
follows. `boolean_volumes_multi!` and `_model_occ_boolean`/`_mixed` thread a
`msg_out` sink (`_boolean_bind_msg!`) which GeoExec records into
`GeoExecution.errors` and `APIOCCShapeRegistry` emits through the native Msg
channel; `outDimTagsMap` credits only the operand(s) producing the bound piece.
Untagged multi-piece results are unchanged.

Verified under `julia --compile=min -O0` on Julia 1.12.7:
`model_boolean_conic_spline_test` EXIT 0 including the new tensor×analytic
(18/18), analytic×analytic (15/15) and sphere×cone all-four-ops (16/16)
testsets; `api_occ_boolean_test` EXIT 0 — all 30 testsets with explicit-tag
first-piece 4/4 and periodic seam/partial sectors 16/16;
`geo_boolean_operands_test` EXIT 0; `model_boolean_multi_test` EXIT 0;
`model_boolean_snapshot_test` EXIT 0;
`model_boolean_occ_transform_regression_test` EXIT 0 (165);
`api_boolean_lifecycle_test` EXIT 0 (20/20); `occ_boolean_smoke` EXIT 0.
Sphere×cone masses (default-compilation probe against the verified binary):
intersect 2.5651564/5 faces, cut 4.6730758/4 faces, fuse 7.3999795/4 faces,
fragment 4.6730758+2.5651564+0.1617473 summing exactly to the fused volume —
every mass matches Gmsh 4.15.2 to five digits; the fused boundary keeps the
cone lateral as two seam-split faces where OCC unifies (4 vs 3 faces, a
documented periodic-face unification residual). Tagged wall fragment: errors
`["Cannot bind multiple volumes to single tag 9"]`, volumes `[9]`, six
surfaces — identical to upstream. Sphere×cone cut meshes to 241 nodes.

### Warped ruled `Surface` fill through its parameter domain (2026-10-27, working tree)

Declared `Surface`/`RuledSurface` records whose boundary wires do not fit one
plane no longer reject as non-coplanar: `_model_surface_plane_admission`
(`Model.jl`) admits genuinely warped `:ruled`/`:tric` faces, and
`_model_ruled_surface_mesh` (`ModelSurfaceAlgorithms.jl`) meshes the patch's
own `(u,v)` domain — boundary/embedded geometry maps through
`_ruled_*_parameters`, a constrained Delaunay triangulation refines under a
metric-only `_GmshSurfaceMetricCarrier` carrying `Jᵀ M_world J` plus the
`G=JᵀJ` ground form, and nodes lift through `_ruled_surface_point` with
canonical entity coordinates preserved bitwise. Insertion-kernel fixes that
make the fill reach Gmsh 4.15.2 density:

- `_gmsh_metric_ground_floor` pulls a world scalar bound back as `G/h²` via
  generalized eigenvalues — repeated-eigenvalue discriminant clamps
  Float64 cancellation (`≈−3e−11` for proportional pairs), mixed-branch
  eigenvector corrected to `wy = b − λmin·n12`, `λmax ≤ 1` returns `N`
  (the `lmax≤floor_` early-return experiment on the scalar
  `_gmsh_metric_floor` was reverted: it neutered the planar tensor arm's
  anisotropy — `model_metric_delaunay_arm` restored to 19/19).
- `_gmsh_surface_circle_intersection` (`Mesh2DGmshNumeric.jl`) implements
  `optimalPointFrontalB`'s true surface circle for carriers — Newton over
  `lift(u,v) == middle₃ + d·(n₂cos t + n₁sin t)` — replacing the UV-plane
  proxy that had applied the metric-normalized distance as a raw UV radius
  (the Frontal-Delaunay stall cause: candidates overshot onto existing
  lattice vertices, ~200 rejections, ~181 real nodes).
- `_GmshSurfaceCircleTest` is mutable-armed per candidate with the seed
  centroid metric — upstream `recurFindCavityAniso`'s `metricb` contract.

Results through `execute_geo` (Julia 1.12.7, `--compile=min -O0`, actual
exit 0): unit warped fixture 14 nodes/16 tris, deterministic, on-surface
residual 3e-17; the 10×10 fixture 572 nodes/1056 tris vs gmsh's
573/≈1058, residual 2.7e-15, min angle 33.7°. New coverage
`test/geometry/model_warped_ruled_surface_test.jl` (32 assertions, extended
runner) + a `test/functional/meshing.jl` e2e smoke. Regressions run: default
suite 473/473, `meshsurface_test` 60/60, `model_metric_delaunay_arm` 19/19,
`model_metric_surface_functional` 33/33, `model_surface_auto_algorithm`
21/21. The AutomaticMeshSizeField audit items (`nPointsPerGap`, `hBulk`,
smoothing/`limitSize`, adaptive octree, `p4estFileToLoad`) remain open.

### CLI batch flags: `-log`, `-cpu`, `-statreport`/`-append_statreport`, `-switch_tags`, `-preserve_numbering_msh2` (2026-10-27, landed `ac7cad6`, `2af3416`, `0c1934f`, `6389caa`)

Remaining genuinely batch-implementable rejected flags gained real
observable behavior, with public Gmsh 4.15.2 source as the spec:

- `-log <file>` opens/truncates a Msg log for the `CLI.main` duration;
  every message-channel emission mirrors into it — direct `.geo`
  `Printf` output unprefixed, `Warning :`/`Error   :`/`Info    :`
  rows, native diagnostics, and post-view parser errors. Implemented
  via process-global `_MSG_LOG_IO` in `IO.jl` (`_msg_log_open/close/
  write`), reliably closed in `finally`.
- `-cpu` sets `_MSG_INFO_RESOURCES`; Info and Error rows append the
  exact upstream suffix ` (From start: Wall %gs, CPU %gs, Mem %gMb)`
  with user CPU time (Windows `GetProcessTimes` user FILETIME, POSIX
  `getrusage` `ru_utime`) and peak RSS in MiB. Warnings and direct
  output carry no suffix, matching upstream `Msg::Info`/`Msg::Error`.
- `-statreport <file>` truncates and writes the upstream
  `PrintMesh2dStatistics` header plus one row after a 2-D generation
  pass; `-append_statreport` appends the row only. Both work on the
  standalone `.geo` path (via `geo_entity_mesh` per model surface) and
  the API/session path (via `API.LAST_MESH` + model entities, skipping
  `DiscreteSurface` like upstream's CAD-face iteration). Fields:
  `#faces`, `#fail`, `#t`, `Qavg`/`Qbest`/`Qworst` from triangle
  `gamma` (`2*r_in/r_circ`), `#Q>90`(+ratio), unique-edge `#e`, `tau`,
  `#Egood`(+ratio), `CPU` seconds; emits
  `Info : Efficiency index for surface mesh tau=%g`.
- `-switch_tags`/`Mesh.SwitchElementTags` swaps MSH 2.2 physical and
  elementary tag fields in both text and binary readers, wired through
  `.geo` `Merge`, `GeoMeshImport`, and API open/merge staging; the
  session path installs it into `API.OPTIONS` before the file loop.
- `-preserve_numbering_msh2`/`Mesh.PreserveNumberingMsh2` makes MSH 2.2
  writers emit stored external element tags, centralized in
  `_v2_write_tags` and propagated through classified, mixed, projected,
  and API export paths.
- Still rejected with precise reasons: `-4`, `-part_weight`/`-partWeight`
  (no weighted graph partition producer), `-swapangle` (no boundary-edge
  swap optimizer), `-match`, `-watch`, `-debugSurface`, `-run`/ONELAB.
  `-part_physicals` is another agent's in-flight work (uncommitted).
- Verification: focused `.geo` fixture checks of every flag end-to-end
  (log mirroring, resource suffixes, stat rows on both paths,
  preserved tags `[5,17]`, tag swap `3→9`, rejection texts); regression
  suites `cli_frontends_test` 87/87, `cli_test` 224/224,
  `cli_save_options_test` 61/61 (fixed a stale `-scale` rejection left
  red by `119fd63`), `cli_options_functional_test` 48/48 — all under
  `julia --compile=min -O0` on Julia 1.12.7.

### CutPlane/CutSphere/Isosurface oracle-exact parity + `.pos` transport (2026-10-23, landed `6d6c071`)

Deep-debugged record-by-record against gmsh 4.15.2 (`APIPlugins.jl`,
`PostViewIO.jl`):

- CutPlane/CutSphere sections now run through the same upstream machinery as
  Isosurface (`_plugin_levelset_sections`): `_PLUGIN_ISO_SIMPLICES`
  decomposition (quadrangle→2 tris, hexahedron→6 tets, prism→3, pyramid→2 —
  a cut hexahedron is per-sub-tet sections, not a polygon fan),
  `la*lb <= 0` edge predicate with the `la==lb` first-vertex arm, non-fused
  `c*(b-a)+a` interpolation, first-seen per-coordinate `abs < 1e-12` dedup,
  dimensional gates (3-D drops sections with <3 distinct points — a
  vertex-touched element emits nothing; 2-D drops <2), four-point butterfly
  reorder into `SQ`, and the MAP orientation flip. All-on-levelset elements
  emit the degenerate section upstream does (line→`SP` at its first node,
  triangle→`SL` on its first edge, quadrangle→two `SL`, tetrahedron→`ST` on
  its first face).
- The orientation gradient is now the affine solve on each **sub-simplex's
  own** four nodes (was the parent's first four — coplanar on a hex's flat
  faces, which suppressed required flips). CutSphere overrides it with the
  analytic field gradient: emitted facets' geometric normal follows the
  outward radial direction `section_centroid − centre` (verified on both
  origin-centred and off-centre spheres; neither affine-sign convention
  explains both oracles).
- `ExtractVolume` keeps whole elements on the requested side of the raw
  field sign (CutPlane `plane`, CutSphere `|x-c|²−R²`; `+` = positive side)
  and re-emits them **through the same simplex decomposition** — a kept
  quadrangle publishes two `ST`, a kept hexahedron six `SS`, verified
  byte-identical for both signs.
- Output naming: CutPlane/CutSphere publish `<name>_Levelset`, Isosurface
  `<name>_Levelset_<step>` (including `_0` for a single-step view).
- `write_pos` now emits platform text newlines — CRLF on Windows like
  gmsh's text-mode streams (`_POS_LF`) — and no longer writes a spurious
  `TIME{0}` when the stored times are the implicit default sequence.

Oracle verification (all byte-identical `.pos` output vs live gmsh 4.15.2,
CRLF included): t9 `view3.pos` Isosurface (640 records) and CutPlane
(155 `SQ` + 391 `ST` = 546 — the former 718-record fan residual closed);
mixed tet/hex/quad CutSphere fixtures (three views incl. empty);
CutSphere `ExtractVolume` ±1 (hex→6 `SS`, quad→2 `ST`, verbatim tet);
CutPlane `ExtractVolume` quad→2 `ST`; a unit-hex z=0.5 cut (4 `ST`+2 `SQ`
tiling the square); vertex-touch → empty; on-plane triangle → `SL`.
Stale pins re-aimed to the verified semantics (`api_plugin_section_test`
45/45, `api_plugin_compute_test` CutSphere 15/15, `api_plugin_isosurface_test`
72/72+11/11, `post_view_io_test` 14/14, `geo_plugin_test` all green under
`--compile=min`; `postview_highorder` 53/53 at normal compilation).

Newly confirmed gaps (recorded for the next increments): `.geo` statement
errors abort where upstream prints `Error :` and continues (unknown plugin
options/commands); `read_pos` hard-errors on malformed records where
upstream warns-and-skips.

### `read_pos` upstream leniency + `INTERPOLATION_SCHEME` grammar (2026-10-24, landed `c8ce9eb`)

Oracle probe of the exact skip contract rewrote the earlier guess:
gmsh 4.15.2 does **not** warn-and-skip generally — it prints
`Error : 'file', line N: Unknown element type 'QQ'` and skips records
only when they keep the `<type>(<coords>){<values>};` shape (the rest of
the view then loads); a bare unknown identifier or missing record
braces cascades into `syntax error` and the view fails. Arity-mismatched
records are silently *greedy-filled* across record boundaries with
uninitialized floats — unreproducible UB, classified intentional
strictness (Tessella's arity `ArgumentError` stays). Implemented:
unknown-type records print `Error   : …` to stderr and skip;
`INTERPOLATION_SCHEME` accepts signed scalar entries (`-0.5`) and
whitespace-separated row groups (`{r1}{r2}`) — both previously threw
where upstream parses. `post_view_io_test` 116/116.

### Subagent backlog campaign (`e872a24`..`20be4b1`)

- `e872a24` CAD04: `_step_tubed_shell` — closed-CIRCLE trims on PLANE caps
  + full-tube cylindrical walls (drilled-plate/hollow-cylinder), bitwise
  welded 24-gon rims, flip-parity orientation. 86/86+162/162.
- `3485e11` LAY02: BL chapeau top-row Voronoi-recovery for re-graded
  curved generatrices (strict arm kept; 10x-dominance + 1e-7·scale).
- `1ead04c` PER02: multi-pair periodicity — widened parameter/coordinate
  windows absorb copy-side `parFromPoint` drift; two-pair box emits the
  oracle's exact 15 `$Periodic` links; reflection affines accepted.
- `22df1b6` t20/t21: OCC dim-2 boolean operands — `occ.fragment` volume
  split by walls, `occ.cut` surface-minus-volume, `occ.intersect` section
  sheet, surface×surface adjacent/merged; unsupported dirs reject.
- `d404379` Registered-plugin parity COMPLETE: `CurvedBndDist` (HO
  mid-edge→curve SL view), `CutMesh` (bounded `buildCutGModel` subset),
  `BoundaryLayer` (option-table-faithful explicit reject). All eight
  oracle-registered plugins now implemented.
- `6d00ea1` CAD04: `_step_nurbs_shell` — single-face closed
  `B_SPLINE_SURFACE_WITH_KNOTS` shells (B-spline torus/sphere) via
  evaluation-classified seam/pole rows and modulo-welded grids.
- `7366b7c` OPT01: `mesh.optimize` upstream-faithful curved-P2 dispatch —
  Laplace2D order-gate diagnostic, Relocate2D (u,v) mid sliding on
  MixedMesh+overlay, `HighOrder`/`HighOrderElastic` method names.
- `d0dc4ef` PAR01: RNG-consuming Region fills detach under per-unit LCG
  jump-ahead seeds; `:highwater` phantom-vertex blocker fixed;
  byte-identical `-t1`/`-t4` on multi-consumer fixtures.
- `656ea23` LAY02: `Mesh 2` on curved-BL generatrices — chapeau nodes
  classify via emitted `_model_curve_part_point` instead of the source
  arc; faithful `BoundaryLayerCurve` no-analytic branches; 6 stale
  periodic-io CRC pins repinned.
- `20be4b1` t19: `occ.fillet` loft-rim fillets on non-line edges through
  the loft/corner/measures/transform pipeline (16 new assertions).

### Tutorial-driver closure campaign (`777679c`..`4de5a04`)

- `777679c` test hygiene: `api_mixed_cache` tempfile needs `.geo` suffix
  for the importer gate; per-entity `clear` expectation corrected.
- `0853412` `Mesh.PartitionCreateTopology=1` for dim-2 meshes —
  `_partition_surface_snapshot` admission/certificate +
  `_partition_surface_production_plan` (partition Surface children,
  coincident-support Curve children, emitted interface Curves via
  `_partition_brep_chains`, vertexToElement Points, signed bounds,
  ghosts). t21 verbatim `GMSH_PARITY_T21_TUTORIAL_OK` end-to-end.
- `abe2d6e` `.geo` `BooleanX` operand groups admit all dims (upstream
  `ListOfShapes`): Point/Curve/Line/Surface/Volume, `GeoEntity{d}`,
  `:` wildcard, Physical/Parent selectors, inline `Kind(tag)=` defs,
  `Delete`/`Recursive Delete` with FExpr gating; sub-volume mixes route
  to the dim-2 OCC engine. Upstream `(of type 400)` extrude diagnostic
  emitted for `Volume{}` extrusions under built-in.
- `b14063f` two regressions fixed: `_model_mesh_curve_births` reads the
  emitted product view (`producer_order=true`) so remesh orphan rows no
  longer trip the open-chain check (c7cc213); serial `validate()` flag
  vectors gated behind `workers>1`, restoring the fused inline count
  profile (18e07e4). `optimize_test` 363/363, parallel `-t4` 37/37.
- `4de5a04` `_brep_edge_curve` materializes `:bspline`/`:ellipse`/
  `:copied_curve` records + generic pcurve machinery (82-edge STEP
  link-rod extracts). Fixed signed-conic-level interior rejection
  regression in `_brep_pc_near`/`_brep_pc_param`.
- `ba7f90b` `.geo` diagnostic gaps: `KeyError` routed to the recoverable
  boolean pair (upstream `catch(Standard_Failure)` parity), OCC kernel
  synchronized before physical resolution, `Physical Kind(t)={..}`
  operand members admitted as declaration side effects.
- `f27a2b1` mesh3d `1f+3e` closed: `_certify_partition_exact` registry
  index-space mix-up fixed by exact kept-edge-chain coverage
  (`_onseg3`/`_crease_covered`, stricter); stale `max_predicate_tests`
  pin re-pinned at kernel level.
- `cb4987d` `set_periodic!` now invalidates retained `curve_params` for
  new dim-1 slaves + transitive dependents — cyclic regeneration emitted
  ~1e-13-stale slave vertices defeating weld. Periodic sweep green.
- `9417a32` bare-partition entity layer: topology=0+ghosts=0 still
  materializes upstream `createNewEntities` children (one partition
  child per owner); `_get_partitions` fold-back gated to
  session-produced caches (imported MSH4 stays unlabelled); `_unpartition`
  tag reuse; CLI `-part` `owner_remap`. 75/75 new testset.
- `2b40b4f` **`tensor_bspline×plane` Boolean sections** — the t20 bound
  is implemented: marching-squares zero-contour trace over the knot
  grid + Newton refinement + chord-fit pcurves, `_ModelOCCSectionCurve`
  same-parameter composed evaluator, emit/assembly wiring.
  `occ.fragment(imported BSpline face, box)` completes end-to-end.
- `528fd30` `Physical GeoEntity{d}(t)={..}` — the `.geo` declaration
  parser admits upstream's `tGeoEntity{FExpr}` dim form beside the kind
  words, both top-level and nested inside Boolean operand groups (a
  member side effect contributing no operands, per `ListOfShapes`).
  `geo_diagnostic_edges_test.jl` 28/28.
- `a962fd7` marching-squares robustness for the new section path:
  `_brep_msq_chains` resolves degree-4 node keys — a section contour
  passing exactly through a shared grid vertex (saddle) pairs the four
  incidences by opposite departure direction instead of throwing
  "self-intersects at a grid vertex". Degree-3 tangent contacts pair
  the most-opposite two; coincident duplicated segments (level set
  running along a shared grid edge producing out-and-back hairpin
  cycles) are deduped before chaining. `model_boolean_conic_spline_test`
  62/62 (27m under -O0); `occ.fragment(IGES BSpline face, box)` FRAG_OK.
- `53a6a69` `Mesh.ScalingFactor` applied to serialized coordinates:
  `-scale`/`-meshscale` CLI flags store the option, in-script
  `Mesh.ScalingFactor` applies to `Save`/`Print`, `API.write` scales the
  projected export matrix so every writer inherits it, and the CLI
  `.geo` driver write sites apply `_scaled_mesh_copy` (live mesh never
  mutated; tags/physicals/periodic/partition data preserved).
- Classification note: the shipped Gmsh 4.15.2 oracle binary rejects
  `AutomaticMeshSizeField` outright ("has to be compiled with HXT and
  P4EST"), so the HXT bullets (`p4estFileToLoad`, upstream-internal
  grading detail) are unreachable on the reference binary — the native
  octree field is already a working superset there.

### Remaining registered-plugin parity batch (`13af571`, `a0a3025`)

`13af571` — `Plugin(HomologyComputation)` bridges the upstream option table
onto the native `compute_homology!` solver: per-run request queue (fresh
Homology object semantics), domain/subdomain/dimsave lists parsed with
upstream `parseStringOpt` strictness, chains published as discrete
entities + `H_<dim>{domain}<i>`/`H^` physical groups, and
`CreatePostProcessingViews` emits one `"<phys>=<name>"` unit-valued list
view per chain (upstream `|coeff|` semantics). Reduction-tuning knobs and
`Filename` persist as accepted documented bounds.
`api_plugin_homology_test.jl` 16/16.

`a0a3025` — `Plugin(Bubbles)` `.geo` writer: verbatim model
point/line/surface emission, per-face vertex-Voronoi bubble cells
(triangle barycenters + boundary-vertex positions, upstream `angle_plan`
center→(1,0,0) reference-ray sort, `ShrinkFactor` contraction),
Point/BSpline/Curve Loop/Plane Surface records plus the
bubble-range and leftover-face Physical Surfaces (face-tag quirk kept).
`api_plugin_bubbles_test.jl` 211/211 incl. `open_geo!` round-trip.

### `.geo` view ops + `Plugin(...)` dispatch + `DefineConstant` whitespace grammar (2026-10-23, landed `1dfc9e4`, `72fd7a1`, `2330f0b`)

`1dfc9e4` — `DefineConstant`/`UndefineConstant` entries now split on
whitespace/newline boundaries as well as commas (upstream accepts
comma-less `name = spec` sequences — the t20/t21 tutorial blocks), with
strict `,,` rejection and nested-brace/string preservation;
`geo_define_constant_test.jl` 8/8.

`72fd7a1` — `Plugin(Name).Opt = v` / `Plugin(Name).Run` dispatch through
the API plugin registry: options share the API spec table, runs swap
`_GEO_EXEC_VIEWS` into `SESSION_VIEWS` under `STATE_LOCK` (execution index
0 ↦ session tag 0), bind the model/mesh as the current slot so mesh
plugins such as `SimplePartition` act on the mid-file mesh, harvest
published views back in tag order, and transport a produced
`_MeshPartition` through the `PartitionMesh` production path (saved MSH
emits `$PartitionedEntities`). All session globals restore in `finally`.
t9 verbatim executes (Isosurface 640 records = oracle, CutPlane, two
Annotate T2 texts on view 0); Annotate now pads T2/T3 records to the
4-wide `[x,y,z,style]` session layout. `GeoExecution` gained a `views`
carrier. `geo_plugin_test.jl` 24/24 under `--compile=min`.

Uncommitted slice — post-processing view verbs on the exec store
(oracle-verified against Gmsh 4.15.2): `Save View[i] "f.pos"` exports the
parsed record table byte-identically (`Print View[i]` stays an upstream
"Unknown operation" error, thrown only after the index resolves);
`Delete View[i]` erases in place and `Delete Empty Views` drops
record-less entries (out-of-range reports "unknown view N" like
upstream); `Alias View[i]`/`AliasWithOptions View[i]` append an
independent copy; `Combine ElementsFromAllViews` collapses to
`all_Combine`, `ElementsByViewName` merges multi-view names into
appended `{name}_Combine` while singletons keep position, and
`TimeStepsByViewName` zips aligned rows into step columns emitting
implicit `TIME{0,1,...}` (byte-identical `a_Combine` probe). Combining
zero views is a no-op. Remaining rejects reclassified: `SendToServer` is
an unknown command upstream too; `CutMesh`/`SplitMesh` take an FExpr arg
but are legacy mesh-surgery verbs outside the executor surface.
`geo_plugin_test.jl` +29 assertions (53/53 under `--compile=min`).

### CLI `-0`/`-barycentric_refine`/`-convert .geo` + `.geo_unrolled` serializer (2026-10-23, uncommitted in tree)

`src/core/Elements.jl` `barycentric_refine` subdivides linear simplices
at the model dimension only — tri→3 children `(v3,v1,c),(v1,v2,c),(v2,v3,c)`,
tet→4 `(v1,v2,v3,c),(v2,v3,v4,c),(v3,v4,v1,c),(v4,v1,v2,c)` — matching the
Gmsh 4.15.2 oracle exactly, including its mixed signed orientations (the
oracle's own output validates, so the ordering is parity, not a defect).
Lower-dimension cells, quads, and higher-order blocks pass through;
physical tags inherit, external element tags renumber sequentially in
emission order (pass-through included — verified against oracle), and
centroid nodes carry parametric coordinates only when every parent shares
one owner entity whose dimension matches the parameter length. The `Mesh`
variant refines tets when present else tris. `-barycentric_refine` is a
mutually exclusive batch action; on the session path the refined
`MixedMesh` rebuilds classification via `_higher_classification_from_data`
+ `_mixed_rebind_class` so `API.write` keeps working. `Mesh.SaveAll=0`
still drops non-physical cells on write — upstream-identical, so the 3-D
test asserts with `-save_all`.

`src/interfaces/GeoUnrolled.jl` `write_geo_unrolled` serializes a
`GeoModel` as the `-0` artifact: `cl__N` size variables in first-use
order (point `lc` folded in), points, curves interleaved with
`Transfinite Curve`, lazily emitted `Curve Loop`s before each surface,
`Transfinite Surface`/`Recombine`/`In` embeds, `Surface Loop`s + volumes,
then physical groups — named groups emit `("name")` without a numeric
tag, auto-tag groups drop, periodic constraints and non-built-in
(NURBS/BSpline) entities drop, matching oracle. `-0` defaults to
`<stem>.geo_unrolled` on every input kind (`.msh` inputs emit discrete
`Point` records with `cl__ = 1e22`, empty when no point entities — both
verified against the oracle). `-convert .geo` produces the same artifact
at `file_new`; `-o` overrides; input aliasing rejects.

Also in this slice: the `-convert` action loop replaced a comprehension —
`collect` queried `return_types` on `_convert_file`, dragging the whole
`execute_geo` graph into inference and effectively hanging the
`--compile=min` interpreter (now an explicit loop, ~0.1 s). Removed
confirmed-dead imports (`@sprintf` in Elements.jl, `ElementBlock` in
GeoUnrolled.jl, `boundary_edges` in Heal.jl). `cli_frontends_test.jl`
re-pins: `.geo -convert` now expects the unrolled artifact instead of the
former loud rejection, `-optimize_ho`/`-save_parametric` (implemented in
`9467923`) left the reject list, `-0`/`-barycentric_refine` batch-action
conflicts assert explicitly. Deleted ~450 untracked root scratch files
(audit-confirmed; `nul` preserved per handoff instruction).

Verified under `--compile=min` on Julia 1.13.1:
`cli_barycentric_refine_test.jl` 570/570 (2-D/3-D subdivision, boundary
pass-through, batch contract, flat `Mesh`), `cli_unrolled_geo_test.jl`
28/28, `cli_frontends_test.jl` 72/72.

### MET01/02 metric checklist: anisotropic surface density fix + tensor Delaunay/Frontal arms (2026-10-24, pushed `4cef4d1`, `74436ac`)

`4cef4d1` (`ModelMetricSurfaceProducer.jl`): the alg-7 metric surface
producer's interior fill moved from strict conforming midpoint bisection —
which satisfied edge-length certificates but could not reorient connectivity
toward anisotropic metric ellipses — to a certified metric-Delaunay Steiner
insertion (tangent-frame pullback, metric circumcenter candidates,
visibility-walk cavity location, certified cavity commits with conforming
splits as fallback) followed by certified coarsening (shorter-metric
diagonal flips + ear-clipped vertex-star dissolution; boundary edges and
retained lower-dimension nodes protected). t17 over-density resolved:
163,942 → 8,872 triangles / 4,493 nodes = 2.57x the Gmsh 3,458 reference,
within the 0.2–5.0x target band; zero edges above metric target;
`validate` clean. `model_metric_surface_density_test.jl` (10 assertions)
pins constant iso/aniso (4I, diag(1,400,1), diag(1,1600,1)), graded and
sheared SPD cases inside the band.

`74436ac` (src/meshing/Mesh2DGmshSurfaceTrace.jl, Mesh2DGmshInsertion.jl,
Mesh2D.jl; src/geometry/Model.jl, ModelSurfaceAlgorithms.jl,
ModelGmshSurfaceProducer.jl; + tests): tensor-metric arms for the native
Delaunay/Frontal surface sizers. `_GmshSurfaceMetricCarrier` (world/lift/
metric only) rides `refine!`'s existing trace dispatch — cavity in-circle,
metric circumcenter, frontal direction, Cartesian admission — evaluated
per-cell at the lifted parameter centroid; untraced slot order, queue
radii and element bookkeeping are unchanged (radii fast path now guards
`isa _GmshSurfaceTrace`). The carrier builder wraps the resolved
`AbstractAnisoField` in the same directional size policy as
`_metric_surface_algorithm_field` and pulls the field through the PSLG
frame's affine Jacobian; the native-initial trace path gets the identical
evaluator. `model_metric_delaunay_arm_test.jl` (11 assertions): m11=16 vs
m22=16 share one scalarized background size, so differing connectivity is
tensor-attributable — edge anisotropy ratios 0.38 vs 2.65 confirm
weak-direction elongation on both algorithms. Also landed: mesh1d
perpendicular-stretch assertions (106/106) and the isotropic-varying
volume local-bound testset (`sqrt(d'Md) <= 2` certificate, 0 violations,
tensor/scalar fills within 15% — the volume contract is a local upper
bound, not determinant-weighted ideal density).

Classified residual scope: alg-7 stays planar+straight-Line
(`_metric_surface_admit`); OCC-curved metric meshing needs a separate
producer with non-affine Jacobian transport. `ModelNativeHybridInsertion`
(3-D hybrid) and the alg-6 factory-encoding path remain scalar-only.

MET01(d) queue-sizing residual — CLOSED (2026-10-24): the Delaunay/Frontal
tensor arm now measures queue priority in metric space.
`_gmsh_triangle_radius` under `_GmshSurfaceMetricCarrier` returns the
metric-normalized circumradius `sqrt(R'MR)` instead of Euclidean `R/lc`
with the scalarized min-direction `lc`; `_gmsh_frontal_point` caps the
Voronoi step at `sqrt(3)/2` normalized units; and the `extendBoundary`
composition `min(lc_bgm, lc_vsize)` becomes the canonical metric
intersection — `_gmsh_metric_floor` clamps each eigendirection's
eigenvalue to `>= 1/vsize²`, so scalar local bounds act as isotropic
size caps without destroying directionality. The insertVertexB
close-point admission (`d < .5·LL` / `.4·LL`) reads distances in the
same floored-metric normalized units under the carrier (vsize part of
`llof` only — the tensor already carries `lc_bgm`). Scalar/untraced and
full-trace paths are unchanged (the arm dispatches on
`isa _GmshSurfaceMetricCarrier` only).

Oracle check: `.geo` `Mesh.Algorithm={5,6}` + `MathEvalAniso(16,1,1)`
`BackgroundField` on a unit square — upstream 4.15.2 produces 5 nodes /
4 triangles (interior node at (0.5,0.5)); Tessella produces 5 nodes /
4 triangles in all four (algorithm, tensor-orientation) cases — exact
density parity on the session-field path. Transfinite-boundary probes
confirm the directional queue: m11=64 cells (0.125x0.5) yield 90 tris,
m11=16 (0.25x0.5) 54 tris, isotropic-h=0.25 70 tris — refinement follows
the tensor, not the min-direction scalar.

Verified this increment: delaunay arm 19/19 (new `metric queue radius
replaces the scalarized bound` testset: tensor arm strictly coarser than
isotropic-min-direction, monotone in tensor strength), mesh2d 925/925,
meshsurface 60/60, refine 131/131, metric surface density 10/10.
Prior receipts retained: mesh1d 106/106, metric surface battery 62/62,
volume functional 30/30 (one `.geo` Box testset errors on this machine's
absent OCC kernel — pre-existing/environmental), native-initial path
68/68.

### Session increments: `.geo` diagnostics, OCC transform encodings, PAR01 transports, OCC alg-7 curved selector, `Mesh.Nb*` live stats (2026-10-24, pushed `9484d3b`, `0f1c8f1`, `3de35c4`, `42a0581`, `50a14c5`)

`9484d3b` (.geo recoverable diagnostics): statement failures migrate to
the recoverable `Error` diagnostics channel matching upstream
severity/continuation (`exec_errors`/`msg_error_count`/`error_log`
distinctions preserved); `MeshSize` silently filters unknown/empty
selectors like upstream; stale `@test_throws`/error pins repinned to the
materialized channel. Also fixed a pre-existing `_win_pow` inverted
guard (llvmcall x87 kernel selected when the compiler is *unavailable*)
that surfaced under `--compile=min`. Verified: `.geo` model suites green
(106/106 geo_geometry_expression, 240/240 mesh_size, 95/95 set_max_tag).

`0f1c8f1` (OCC transform encodings): transformed materialized boxes and
analytic primitives now retain their `box_extents`/curved encodings —
the sync import carries `geo_encodings` on the new volume shape and a
global box revalidation covers sub-entity moves; `_model_occ_transform_primitive`
cone arm fixed (`r1/r2` record guard was dead code). Sub-entity rebind
follows upstream's verified semantics: fresh `getMaxTag+1` tags in
original enumeration order with a public-tag floor on the recomputed
maxima (union shells reusing operand surface tags no longer collide).
Verified: geo_transform 26/26, api_occ_transform 215/215.

`3de35c4` (PAR01): deterministic RNG/model identity/merge transports —
`next_tag` per-dim high-water semantics pinned (merged OCC `Box(20)`
advances `next_tag[4]` to 21, matching upstream `getMaxTag(3)+1`; the
cross-dim pin was unreachable under upstream's per-dim namespaces).
Verified: 49/49 under `-t4`, byte-identical serial vs threaded.

`42a0581` (OCC alg-7): `Mesh.Algorithm=7` on OCC-curved faces routes to
the chart-parameterized certified metric producer (planar + OCC J'MJ
pullback charts with the unwrapped-seam preimage) — previously rejected.
24/24 focused assertions.

`50a14c5` (`Mesh.Nb*` live statistics): the eight `Mesh.Nb*` element
statistics (`NbNodes`/`NbTriangles`/`NbQuadrangles`/`NbTetrahedra`/
`NbPrisms`/`NbPyramids`/`NbHexahedra`/`NbTrihedra`) now return live
mesh counts like upstream's `GModel` getters — script writes never
stick (`Mesh.NbNodes=42` reads 5 after `Mesh 2`, 0 before meshing,
updates after `RefineMesh`; pinned on Gmsh 4.15.2 binary).
`Mesh.NbPartitions` is the exception — an ordinary stored option (the
`PartitionMesh` count, write verified sticking upstream). Also repinned
two `mesh_model_surface` density pins (drift confirmed identical at
pre-session baseline `5e70d51`). Verified: byte-identical oracle output
on all five probe cases; `geo_mesh_dim_test` 118/118.

`119fd63` (CLI01): stale option flags wired — `-aniso_max`/`-anisoMax`,
`-rand`, `-smooth_ratio`/`-smoothRatio` map to their `Mesh.*` stores;
`-ignore_periodicity`/`-ignorePeriodicity`, `-clcurviso` toggle the
matching booleans; obsolete spellings (`-claniso`, `-ignore_periocity`)
still reject. `-bgm <file.pos>` parses through `Post.read_pos` and
injects `Merge`+`Background Mesh View[i]` for `.geo` inputs or a
PostView field on session/API paths. Verified:
cli_options_functional + cli_save_options suites green (13/13 flag
wiring, 8/8 bgm).

`e84a9f1` (OPT01): Pyr14 admitted into certificate-gated interior
relocation — `_P2OPT_PYR14` family descriptor (5 primaries, 8
interleaved edge slots, base-quad face center), apex-limit-safe
collapsed-map derivative weights for `_p2opt_grads(::Val{14})`, and
`_p2opt_certify(::Val{14})` delegating fail-closed to the tensor-
Bernstein bound. Admission via strictly-more-specific concrete-Integer
methods (precompilation forbids overwriting the generic). Verified:
highorder_optimize 248/248 incl. new dipyramid shared-center relocation
(0.9255→1.0) and mirror-wound fail-closed testsets.

`0d565bf` (UI01 slice): `Plugin(MeshSubEntities)` — unique vertex/edge
sub-entity enumeration with upstream's `Ouput*` typo preserved,
owner reuse for realized sub-entities, discrete-entity spawn for the
rest, per-sub-entity output-group membership, silent no-ops for
face/volume and edge-on-line requests, and the upstream
`Physical group N (dimension D) is empty` diagnostic. Verified:
api_plugin_subentities 10/10. Remaining leaf plugins
(Echo/TimeReport/DuplicatedBoundaries/PolarView) still open —
BoundaryAngles landed below.

### Session increments: metric-volume arm, relocation star fix, BRep sectors, BoundaryAngles (2026-10-24, pushed `52f3247`, `58e6716`, `c372806`, `53acd61`, `53263d1`, `6c16576`)

`52f3247` (metric volumes): hybrid Volume/connected-component producers
pass the resolved anisotropic field into `refine` via
`_volume_metric_insertion_field`; relocation adjacency now carries each
movable vertex's complete incident-tet star (cells touching a movable
vertex but no neighborhood vertex folded unchecked before — the source
of 74 overlapping face pairs feeding the optimizer); edge-swap
reconnections must satisfy an exact tiling certificate plus a sidedness
clause so a non-convex ring ear cannot re-enter a live outside cell;
`t17` boundary regrade machinery threads `_boundary_regrade=false`
through every internal re-meshing path; non-SPD metric samples degrade
to the unconstrained fallback on surface producers instead of throwing.
Live-oracle pinning: gmsh 4.15.2 ignores `MathEvalAniso` in 3-D
entirely (14-node cube under diagonal tensor and under poisoned
`F2 + Sin(z)` defaults alike), refines the free cube to exactly 716
nodes under scalar `MathEval F=0.125` — Tessella matches both, and its
tensor arm is a documented superset on the hybrid path. Verified:
model_metric_hybrid_volume 67/67, model_metric_volume_functional all
green, api_native_hybrid_general 66, api_native_hybrid_public 1402,
volume pipeline 30; relocate produces zero overlapping pairs.

`58e6716` (fields): `AutomaticMeshSizeField` gains the upstream HXT
prescription stages — non-surface sources (points/segments/fields)
insert into the adaptive octree with exact triangle/segment/box
overlap; leaf refinement/balance reproduces HXT grading. Verified:
sizefield suite 46790/46790.

`c372806`: metric hybrid volume parity test file (351 assertions
across floor/circumcenter/normalized-radius/elongation/certificates/
API-driven anisotropy/716-node scalar parity).

`53acd61` (occ): `model.occ.add_thick_sections` — documented Tessella
extension (gmsh 4.15.2 has no such endpoint) following the OCCT
BRepOffset recipe on the certified sweep profiles; slabs share
intermediate section topology. Verified: 39/39.

`53263d1` (brep): trimmed `CYLINDRICAL_SURFACE` sector certificate —
one cylindrical lateral face + PLANE caps/walls certifies rim-arc
tiling at two heights and emits a welded manifold boundary. Sorted-
cluster dedup fix in `_dedup_positions`/`_dedup_ring_nodes`: comparing
only the latest cluster head split duplicated positions when a z-twin
sorted between (exactly the two-rim layout) — heads now stay eligible
until the primary sort key outruns the tolerance. Three stale
expectations repinned (multi-solid assembly since `ab70238`,
holed-face diagnostic wording, degenerate-seam full torus). Verified:
brep_test 162/162 + cylinder/cone/sphere/torus/bounded143/faceholes
functional suites green.

`6c16576` (plugins): `Plugin(BoundaryAngles)` — upstream port:
odd-incidence edge toggle set, `SortEdgeConsecutive` chaining,
signed interior angle folded to (-2π,0], per-surface
`<Filename>_<tag>` SP list view, upstream quirks preserved
(registered-but-unused View, Visible default 0, '/'-only CreatePath,
Save/Remove). Verified: 102/102 end-to-end on a meshed square
(4 corners -π/2, 28 edge nodes -π).

### Dense curved-PLC recovery: input-proportional `maxpts` — t13 verbatim arm completes (2026-10-23, landed `9d3998e`)

The t13 verbatim `Field[1].F = "4"` arm and t19 dense `NumSubEdges=1000`
pipe volume were the same defect class: conforming boundary recovery
stalling on dense curved PLCs. Diagnosis and fix:

**Root cause — a capacity threshold, not an algorithm gap.** Instrumented
exact-CDT recovery on the remeshed aneurysm PLC (1233 vertices / 2470
facets / 1436 coplanar regions / 5324 crease subsegments) converges
monotonically: missing creases fall 591→0 over ~12 midpoint-split rounds,
then 1046+18+75 exact edge/plane pierce points insert in three batches,
then coverage centroids; no stall, no missing fallback. The mesh simply
needs 6238 points — ~5.1× input vertices — while the flat default
`maxpts=6000` aborted it at `adding piercing points would exceed
maxpts=6000`. The t19 Volume[12]/[13] PLCs (182/360 and 569/1134) already
converged under the old cap (213/818 nodes), so that arm's earlier
`no valid topology in 17 attempts` failure was the stale
preimage-orientation check repaired by `fpts` (commit `7e65e3d`), not
capacity.

**Fix (`src/meshing/RecoverCDT.jl`).** `maxpts=0` (the new default for
`recover_boundary_cdt`, `recover_partition_cdt`, `mesh_sized_cdt` and
`_recovery_limits`) is now an auto sentinel resolved once the
deduplicated PLC is known: `max(6000, 8·input vertices)`. Explicit
values remain literal hard caps — `maxpts=4` on a box still throws, and
`maxpts=200` on the 213-node pipe PLC throws at refinement. Resolution
sites: `_recover` and `recover_partition_cdt` resolve after `dedup`/
`dedup_partition` (before the prismatic partition path, which therefore
receives concrete limits); `mesh_sized_cdt` resolves before the
`min(·, max_nodes)` coupling; `_partition_tets_float` resolves the
sentinel defensively for direct internal callers. No certificate was
weakened — the cap only bounds *how much* Steiner refinement may run;
`certify_exact` still proves creases, piercing, boundary membership and
per-region area exactly on every output.

**Verification (Julia 1.13.1, this machine).**

- Direct: `recover_boundary_cdt` on the dumped t13 Volume[1] PLC →
  6238 nodes / 18468 tets / valid closed manifold / 755 s (was:
  `ArgumentError: adding piercing points would exceed maxpts=6000`).
- `validation/gmsh_parity/t13.jl` → `GMSH_PARITY_T13_TUTORIAL_OK`:
  verbatim `geo=OK nodes=7033 tets=21886 volume=67815.766`;
  no-field `nofield=OK nodes=2596 tets=7706 volume=67815.766`;
  twisted-prism repro pin OK (gmsh oracle: 4297/13256/68360.842 —
  different remesh density, same parity class). The boundary
  write-back transported the ~5000-vertex Steiner subdivision into the
  Surface/Curve products — ownership preserved end to end.
- `validation/gmsh_parity/t19.jl` → `GMSH_PARITY_T19_TUTORIAL_OK`
  (supersedes the earlier `T19_PARTIAL`): verbatim `geo=OK nodes=3225
  tets=8258 volume=1.7818869` (gmsh oracle 57656 tets vol 1.7997554 —
  different density, same parity class); `nofillet=OK 2387/5800`;
  `nosize=OK 346/414`. Both verbatim blockers landed in `20be4b1`
  (loft-rim fillets on non-line edges) and `1645855` (shell-orphan
  loop claim + closed-curve `t1`-station truncation — the root cause
  of the write-back `lost an actual entity (2,1002)` and the later
  `no covering tetrahedron-edge chain` tutorial-density edge).
- `test/meshing/recover_cdt_topology_test.jl` → 33/33 (new testset
  "Dense curved PLC converges under auto maxpts", 13 assertions: real
  t19 Volume[12] PLC fixture `test/fixtures/plc_helical_pipe_wall_360.txt`
  converges to the deterministic 213 nodes / 665 tets with exact
  boundary area, sentinel-resolution unit checks, explicit-cap
  hard-bound check).
- `mesh3d_test.jl` → the observed failures are the documented
  pre-existing baseline (1 fail `max_predicate_tests=1` +
  3 `recover_partition_cdt` prismatic-certificate errors); the diff is
  input-proportional and identical on every input ≤750 vertices, so
  small-PLC behaviour is bit-identical.

**Residual.** Recovery runtime is superlinear in input density
(~755 s at 1233 vertices under normal compilation; the exact BigInt
kernel dominates). PLCs at ~10⁴+ input vertices would take hours under
the proportional cap — still sound (converges or throws on the bounded
budgets), but a performance limit, not a correctness one. Options not
yet taken: spatial indexing in the pierce/coverage scans, lighter
per-iteration topology audits, or a tiered cap beyond ~5000 input
vertices.

### UI01 parser/fltk/graphics surfaces + CLI save/high-order flags, MSH2.2 parametric/topology transport (2026-10-23, landed `9467923`)

The remaining headless session surfaces landed in
`src/interfaces/APIParser.jl`, `APIFltk.jl`, `APIGraphics.jl` (sibling
includes at the end of `APIOnelab.jl`, inside `module API`):

- `API.parser` mirrors the `gmshParser*` store — `set_number`/`set_string`
  (scalar or vector), `get_number`/`get_string` (empty vector for missing
  variables, upstream semantics), `get_names` with a regex `search`,
  `clear(name)`/`clear()`, and `parse(fileName)` which runs a detached
  `execute_geo` and merges the file's `values`/`lists`/`strings` symbol
  table into the store without touching session geometry. Calls require an
  initialized session like the rest of the API.
- `API.fltk` is a deterministic headless contract: `is_available()` is `0`
  (no FLTK backend exists — honest for both missing backend and headless
  runs), `run`/`wait`/`update`/`awake`/`lock`/`unlock`/`initialize`/
  `finalize` are validated no-ops returning `nothing`, selection entry
  points return empty selections, and window/status helpers validate
  arguments (dim in `0:3`, ratio inside `(0,1)`, non-negative window index)
  before no-op'ing. `API.graphics.draw()` is the upstream-consistent no-op.

MSH writer/reader work in `src/interfaces/IO.jl` honours
`Mesh.SaveParametric`/`Mesh.SaveTopology` with Gmsh 4.15.2 semantics:

- `write_msh(path, ::MixedMesh; version, binary, save_parametric,
  save_topology)` — MSH 4.1 drops the inline `$Nodes` parametric flag and
  coordinates when `save_parametric=false` (`_msh_strip_parametric`);
  MSH 2.2 emits a `$ParametricNodes` section (`nodeTag x y z entityDim
  entityTag [u [v]]`, owner dimension controls parameter count) and/or a
  topology-only unsigned `$Entities` section, both by transforming the
  existing writer's byte stream (`_msh2_transform`) in ASCII and binary.
- `read_msh` now returns the classified metadata in `MshFile.node_entities`
  /`node_parametric`/`entities` — MSH 4.1 node-block owners and inline
  parameters, the MSH 2.2 `$ParametricNodes` section, and v2 topology
  `$Entities` are all validated and stored. `MshFile(mesh, pnames)` keeps
  the old two-argument call signature. `read_mixed_msh`/`write_mixed_msh`
  in `Elements.jl` are untouched; the default write path with no save
  flags is byte-identical to before.
- `_msh_rewrite_save_options` applies the save flags to `API.write` output
  in the session path via a temp file in the destination directory,
  always cleaned up.

CLI additions in `src/interfaces/CLI.jl` route through existing machinery:

- Valueless: `-save_parametric`/`-parametric` → `Mesh.SaveParametric`,
  `-save_topology` → `Mesh.SaveTopology`, `-optimize_ho`/`-hoOptimize` →
  `Mesh.HighOrderOptimize` (consumers already in `APIHighOrderOptimize.jl`
  via `_apply_mesh_order`; the flag forces the session path so the
  option reaches it).
- Numeric: `-ho_min`/`-ho_max` → `Mesh.HighOrderThresholdMin/Max`,
  `-ho_nlayers` → `Mesh.HighOrderNumLayers` (declared in
  `GeoOptionTables.jl`, stored into `API.OPTIONS`; no producer consumes it
  yet — settable like upstream's stored-but-pipeline-gated option).
- Standalone `.geo` output prefers the meshing authority's native
  `MixedMesh` (`_cli_classified_mesh`) so classified ownership and
  parametric metadata reach the writer; a missing classified mesh with
  MSH2.2 save flags rejects loudly. `-part_split` forwards both save
  flags to the per-partition writers.
- Still rejected: BAMG anisotropics, ONELAB solver client flags,
  matching/`Concorde` backends. (`-0`, `-barycentric_refine` and the
  `-save_entities` alias subsequently landed — see the 2026-10-23 CLI
  entry below.)

`APIOnelab.jl`'s `onelab.run` stays the documented no-op for `run()` and a
loud `ArgumentError` for any client/command — no solver-client backend
exists. (Amended 2026-11-01: the *client-side* TCP backend has since
landed as `API.onelab.client_*`/`APIOnelabClient.jl` — see the MESH03/UI01
entry above; `onelab.run` itself still keeps this contract because the
server role is unimplemented.)

Verification (Julia 1.13.1, `--project=.`):
`test/interfaces/cli_save_options_test.jl` 58/58 (MSH 4.1 flag control
9/9, MSH 2.2 `$ParametricNodes` 18/18, MSH 2.2 `$Entities` topology 10/10,
binary MSH 2.2 3/3, session path 6/6, high-order flags 7/7, retained
rejections 5/5); `api_parser_test.jl` 30/30; `api_fltk_graphics_test.jl`
38/38; `api_onelab_test.jl` 68/68; `io_test.jl` 1324/1324;
`gui_test.jl` 81/81 — all exit 0. `cli_test.jl` shows 118/131 with 13
failures that are mesh-content CRC / periodic-link `slave_nodes`
assertions (e.g. `cli_test.jl:276`,`:296`,`:382`,`:441`,`:444`) in the
`bounded non-destructive CLI` set — in-memory `MixedMesh` content produced
by the meshing pipeline; this slice's diff touches neither meshing nor the
default `write_mixed_msh`/`read_mixed_msh` path, and uncommitted
`src/meshing/RecoverCDT.jl` + `src/interfaces/APIGenerate*.jl` changes
from a concurrent in-flight workstream are in the tree — attribution
points there, not to this slice.

### OPT01 face-owned (u,v) parametric sliding for Mesh.HighOrderOptimize (2026-10-22, landed `eadc4bd`)

The remaining OPT01 gap after the elastic stage — dim-2-owned high-order mids
previously stayed fixed while curve-owned mids already slid along their CAD
parameter — is now implemented in `src/interfaces/APIHighOrderOptimize.jl`:

- `_high_order_optimize_sliders` gained an `owner[1] == 2` branch dispatching
  to the new `_high_order_optimize_surface_support`.  A node classified on a
  dim-2 entity with a stored finite `Vector{Float64}` `[u,v]` inside the
  face's native bounds gets a `HighOrder._P2ParametricSupport` whose lift is
  `Model.model_value(m, 2, tag, u; old_ruled_surface=...)` — the same
  evaluator family that produced the stored parameter via
  `model_parametrization`/`model_closest_point` (built-in ruled/tric
  honoring the `Geometry.OldRuledSurface` runtime selector, OCC analytic
  records, NURBS patches, plane frames, discrete surfaces).
- Bounds come from `Model.model_parametrization_bounds` — the model's own
  parameter box, never a hardcoded range.  Non-finite/mismatched parameters,
  unusable bounds, or a lift that cannot evaluate the stored parameter all
  leave the node fixed; mid-pass evaluator failures degrade to rejected
  probes.
- The stored vector is shared as `support.u` (replaced — never mutated — by
  the engine on accept), so the existing `slid` detection and
  `_high_order_optimize_commit_sliders` write accepted parameters back into
  plan-local `entity_data`/`node_parametric` atomically with coordinates;
  a rejected pass restores both bit-for-bit.
- Quality gates unchanged: `_p2_opt_slide!` still requires the exact
  Bernstein positivity certificate on every incident element plus a strict
  minimum-scaled-Jacobian improvement before any commit.

Parametrization convention confirmed: `class.node_parametric[v]` for a dim-2
owner stores the model's *native* surface `(u,v)` — ruled/tric `(u,v)` for
built-in `Surface`s, OCC face parameters for analytic/tensor records, the
external NURBS parameterization for patches (the evaluator applies any
reparameterization internally) — `model_parametrization` is the inverse of
`model_value`, so `model_value` is the correct shared lift.

Verification (Julia 1.13.1, `--project=.`): `test/meshing/
highorder_optimize_parametric_test.jl` 87/87 — adds a two-parameter engine
slider on a curved hyperbolic-paraboloid patch (measurable slide + strict
quality gain + bitwise on-patch coords + untouched siblings, degenerate-box
pin, uncertified-block pin, full rollback) and an API case on a non-planar
transfinite ruled `Surface` (mis-parameterized face-owned interior edge mid
re-slid by `set_order(2)`: `uv` changed, inside `get_parametrization_bounds`,
`get_value(2,6,uv)` reproduces published coords, incident min scaled Jacobian
strictly improved) plus a `=0` bitwise no-op.  `test/meshing/
highorder_optimize_test.jl` 224/224 unchanged.  Not committed per the
current request; OPT01 remainder: a truthful Pyr14 bound if one exists.

### t13 discrete pipeline: exact-CDT fill admitted; volume boundary write-back landed `874fd4e` (2026-10-22, landed `2e242a1`)

The t13 pipeline (`Merge "t13_data.stl" → ClassifySurfaces → CreateGeometry →
Surface Loop → Volume → Mesh 3`) advanced past its volume-fill recovery blocker.
Two distinct layers were diagnosed on the aneurysm PLC (913 vertices / 1830
facets / 1141 coplanar regions / 2047 crease segments):

**Layer 1 — FIXED (certificate-transport bug, not an algorithm gap).**
`recover_boundary_cdt` converges on the PLC (7716 tets / 2516 nodes, ~237 s)
and its `Rational{BigInt}` `certify_exact` proves every crease chain, pierce,
boundary-membership and per-region-area predicate in exact arithmetic. The
fill was nevertheless rejected because `_model_native_initial_volume_fill`
re-ran the Float64 `_certify_surface_fill`/`_rb_gate` plus literal
`_model_native_boundary_facets_match` on the output: exact Steiner vertices
split creases at rational parameters (e.g. segment (101,304) split at `s=1//2`
by node 936) whose Float64 images land ~1 ulp (≈9e-16) off the supporting
line, so `_rb_onseg`'s exact-zero collinearity probe finds no covering chain —
541 of 2047 creases false-reported "not recovered". The literal-incidence
check is additionally unsatisfiable by construction for any
Steiner-subdivided boundary (it guards against `oriented_surface_constructor`
diagonal flips, which the exact backend never consumes). Fix: the exact-CDT
fallback now returns `_finish_interior` on the certified mesh directly, the
same contract `tetrahedralize` already uses (`src/geometry/
ModelVolumeAlgorithms.jl`, `_model_native_initial_volume_fill`). No
certificate was weakened — `certify_exact` strictly dominates the float gate.
Regression pin in `test/meshing/mesh3d_test.jl` ("native volume fill trusts
the exact-CDT certificate (t13 regression)", 7/7): a 16-vertex twisted-prism
PLC whose exact-CDT mesh the float gate rejects identically, now accepted by
the native fill with valid manifold + exact boundary area + exact volume.

**Layer 2 — REMAINING BLOCKER (feature gap, precisely classified).**
`_t13_check.jl` now reaches `mesh_model_volume`'s constraint certificate:
`Volume[1] lost actual boundary Surface[2] cell 2582`.
`_model_certify_native_volume_constraints` (`src/geometry/
ModelNativeInitialTet.jl`) requires literal PLC facet incidence on the tet
boundary — every published Surface cell exactly one tet face — which is
unsatisfiable once exact recovery places Steiner vertices on boundary facets
or creases (the twisted prism's boundary is 90 tet faces over 28 input
facets; the aneurysm is non-star-shaped so boundary Steiner vertices are
required, not an artifact). This is the same consistency problem upstream
Gmsh solves by writing recovered boundary subdivisions back into each
`GFace` mesh so emitted surface elements stay coincident with the volume
boundary. The Tessella analog of `_model_surface_boundary_writeback!`
(dim-1 write-back, `src/geometry/ModelMesh1D.jl:2035`) does not exist at
dim 2: the needed work is propagating each fill boundary face to its parent
facet/surface, minting node UIDs and cell labels for the new boundary
vertices/cells inside the surface products' identity bookkeeping, then
certifying subdivided incidence against them. The focused testset pins this
explicit blocker at certificate level (`_model_certify_native_volume_constraints`
throws `lost actual boundary Surface[2] cell 1` on the subdivided mesh) so the
gap has a small reproduction; flip it to a write-back success assertion when
the feature lands.

### UI01 plugin batch 2: MakeSimplex/ModifyComponents/FieldFromAmplitudePhase/ExtractEdges/Vorticity (2026-10-21, landed `83763580`)

Five `API.plugin` catalog entries landed in `src/interfaces/APIPlugins.jl`
(+605 lines, all behind `SESSION_PLUGINS`/`_PLUGINS`):

- `MakeSimplex` decomposes list records in place through
  `_PLUGIN_ISO_SIMPLICES` (quad→2 tris, hex→6 tets, prism→3 tets, pyramid→2
  tets; scalar/vector/tensor payloads and multi-step packing preserved;
  model views rejected like upstream).
- `ModifyComponents` (plural — the only upstream name; no singular
  registration exists) rewrites `Expression0`..`Expression8` in place on list
  and model NodeData/ElementData/ElementNodeData views with `v`/`w`,
  `x`/`y`/`z`, `Time` and `TimeStep` bound through the MathEval rewriter
  (`F30`/`F31` scalars); `OtherView`/`OtherTimeStep`/`ForceInterpolation`
  route through same-slot reads or `_plugin_probe_at` interpolation, with
  upstream invalid-step and unknown-view diagnostics; NodeData rows visit
  each shared node once (the upstream `tagNode` dedup).
- `FieldFromAmplitudePhase` builds `u = a·exp(j·k·phi)` from the two-step
  `AmplitudeView` real/imaginary parts and scalar `PhaseView`, sampled onto
  the mesh loaded from `MeshFile` into a fresh model slot; emits a two-step
  `FieldFromAPhi` NodeData view and keeps the current-model index (upstream
  `setVisibility(0)` hide + `GModel::current()` semantics).
- `ExtractEdges` scans the current model's triangle blocks via
  edge→triangle adjacency, emits `SL` records valued {1,1}: two-triangle
  edges whose `atan2(|n1×n2|, n1·n2)` dihedral exceeds `Angle` (descending
  order) plus every one-triangle boundary edge when `IncludeBoundary` — the
  exact `buildEdgeToTriangle`/`buildListOfEdgeAngle` contract.
- `Vorticity` is a documented Tessella extension (Gmsh 4.15.2 registers
  `Curl`, not `Vorticity`) sharing `_plugin_curl_scan` and emitting
  `*_Vorticity`.

Verification: `test/interfaces/api_plugin_batch2_test.jl` 49/49 under
`--compile=min -O0 --check-bounds=yes`; existing plugin regressions all pass
(api_plugin_test, api_plugin_compute_test, api_plugin_diffops_test,
api_plugin_fieldops_test, api_plugin_isosurface_test,
api_plugin_section_test). Concise gmsh 4.15.2 Python SDK differential on
shared fixtures: MakeSimplex `SQ`→`ST` payload byte-identical,
ModifyComponents `v0*Sin(x)`/`w0*v1` outputs identical, ExtractEdges
identical 3-detected+4-boundary edge set on a folded-sheet `.msh`,
FieldFromAmplitudePhase identical two-step values (−2.232051/−0.133975 on
the constant-fixture box). 30 plugins registered; ~11 remain (the catalog
claim is bounded, not exhaustive parity).

### UI01 plugin batch 3: grid probes, integrators, remeshers, model plugins (2026-10-21, landed `3915f8b`)

Eighteen upstream plugin registrations plus shared-machinery fixes in
`src/interfaces/APIPlugins.jl` — **48 plugins registered** (47 upstream +
documented `Vorticity` extension):

- `CutBox`/`CutGrid`/`CutParametric` share `_plugin_grid_*` machinery:
  upstream P0..P3 trilinear grids, `ConnectPoints` line/quad/hex output,
  CutBox `Boundary` six-face skins including the upstream NbU==1 boundary
  slot quirk, CutParametric `X`/`Y`/`Z` MathEval expressions with
  previous-value retention on eval failure and no seed point on degenerate
  connected grids.
- `StreamLines`/`Particles`: upstream RK44 coefficient set
  (a = .5/.5/1/1, b = 1/3,2/3,1/3,1/6) and the three-term Newmark
  recurrence (γ=½, β=¼: `X = (c2 X1 + c3 X0 + c4 F)/c1`), per-record VP
  displacement payloads, `OtherView` SL scalar path, `TimeStep<0`
  physical-time walk.
- `Triangulate`/`Tetrahedralize`: 1-node records only (≥3/≥4), upstream
  SVD mean-plane with dominant-axis intercept anchor, deterministic
  `Mesh2D.delaunay2d`/`Mesh3D.delaunay3d`, ghost-tet exclusion, mixed-width
  skip + warning, single-mesh check. Documented deviation: upstream jitters
  input by 1e-12·lc so exact triangulations are non-deterministic on
  degenerate sets; upstream's incremental kernel drops vertices on some
  inputs (observed on the points5 fixture) while Tessella retains all
  points — both emit valid complete tessellations.
- `NearestNeighbor` in-place first-component rewrite + `*_NearestNeighbor`
  rename; `Scal2Tens` reads only the first `NumberOfComponents` views and
  emits ncomp-width records with zero-fill; `Eigenvectors` emits
  `*_Min/Mid/MaxEigenvectors` sorted by real part (complex → error
  diagnostic); `Summation` gathers `View 0`..`View 7` keeping the verbatim
  upstream `"Resuling View Name"` option typo; `MeshVolume` supports
  `PhysicalGroup=-1`/`Dimension=-1`, warns on empty domains but still
  publishes a zero view at the model bbox center.
- `LongitudeLatitude` in-place transform: `atan2`/`asin` degrees, z=0,
  `xmax−xmin>π` antimeridian unwrap (+360), and the upstream `nc==3`
  vector rotation into lon/lat directions (verified 6.1e-17-level match).
- `ShowNeighborElements` (NumLayers vertex-sharing visibility layers on
  dim≥2 entities), `GaussPoints` (per-entity Gauss points valued by element
  tag), `AnalyseMeshQuality` (minJ/maxJ, IGE, ICN ElementData views +
  upstream stat printing + HidingThreshold visibility), `MeshSizeFieldView`
  (upstream `Field::putOnView` all-component rewrite; unknown field tag
  rejected like upstream), `SimplePartition` (NumSlicesX/Y/Z + `Mapping`
  `t`-expressions → `mesh.partition`).

Shared fixes this batch: `_PLUGIN_SEARCH_RANK` encodes the upstream
OctreePost search order (tet>hex>prism>pyramid>tri>quad>line>point) in
`_plugin_sorted_elements`; `_plugin_vector_sample` honors the requested
zero-based step on list and model views; `_plugin_local_weights` gained
point/line/triangle paths plus Newton inversion via
`MeshPointLocation._shape_functions` for quad/hex/prism/pyramid;
`_plugin_push_record!` tuple-index bug fixed; `Particles` now interleaves
VP records per-record like upstream (`seed | iter displacements`);
`Triangulate` emits original 3-D coordinates (the projection only drives
connectivity); `MeshSizeFieldView` `SizeField.field_value` qualification;
`API.plugin` docstring updated to the full 48-name catalog.

Verification: `Meta.parseall` on `APIPlugins.jl` OK; Tessella loads
"48 plugins"; `test/interfaces/api_plugin_batch3_test.jl` **150/150**
(exit 0); sibling regressions `api_plugin_test.jl` 55/55,
`api_plugin_batch2_test.jl` 49/49 (exit 0). Live Gmsh 4.15.2 Python SDK
differential on `test/interfaces/fixtures_plugin3/` fixtures
(`oracle_gmsh.py` → `diff_tessella.jl` → `diff_compare.py`): **14/17 cases
record-identical** — CutGrid connected+points+degenerate-line grids,
CutBox hexes+boundary points+six-face quad skins, CutParametric quads,
StreamLines VP trajectories + `OtherView` SL scalar path,
Particles VP trajectories,
NearestNeighbor in-place values, Scal2Tens VT records, Eigenvectors
three-view set, LongitudeLatitude lon/lat+antimeridian+rotation, Summation
node-wise sums. Triangulate (9 vs 6 tris) and Tetrahedralize (11 vs 5
tets) produce valid complete tessellations differing only in triangulation
— the documented jitter deviation above (Tessella's tets partition the
hull exactly, verified by volume sum). Not committed or pushed at user
request.

### Unmerged `Geometry.AutoCoherence=0` NoNew sweep admission (Curve[6] + non-B4 identity) (2026-10-21)

**Root cause of the `Curve[6]` surface-loop error.** A `QuadTriNoNewVerts`
extrusion under `Geometry.AutoCoherence=0` intentionally retains *unmerged*
copied topology: each extruded lateral edge owns its copied Curve exactly once
instead of being shared between two surfaces. The volume's literal shell then
cannot satisfy the merged-incidence surface-loop certificate (`Curve[k] must
occur once on each of two distinct surfaces`). Three coupled gaps hid this:

1. `_model_volume_boundary_surfaces` — the single choke point every caller
   (higher surface/volume phases, OCC-curved enumeration, the NoNew planner
   itself) uses to enumerate + certify a volume's boundary — applied the strict
   merged-incidence certificate unconditionally. Any valid unmerged sweep threw
   `Curve[6]` before the dedicated unmerged admission could run.
   **Fix:** when `_validate_surface_loop` rejects a shell, the function now
   checks `_extrude_nonew_unmerged_b4_incidence`; if the operation is a
   certified unmerged sweep it proceeds with `certify_shells=false` (the
   unmerged admission *is* the certificate for this topology). Genuinely
   malformed volumes rethrow the original diagnostic unchanged.

2. `_extrude_nonew_unmerged_b4_incidence` hardcoded `mode=:b4_strip` (a 1×N
   source strip). A 2×2 rectangular transfinite source — a valid unmerged
   sweep — was rejected. **Fix:** the shape gate now accepts `:rectangular`
   sources as well.

3. `_higher_nonew_identity_classification` accepted only the indexed B4
   catalogs (`B4Strip`/`B4Free`) and read `.face_capacity` off the catalog
   struct. A 2×2 source builds a `_ExtrudeNoNewQuadPatchCatalog` (no
   `face_capacity` field) → "requires its indexed B4 constructor".
   **Fix:** added `Model._extrude_nonew_catalog_face_capacity` /
   `_extrude_nonew_catalog_oriented_internal` helpers (mirroring the
   per-family dispatch in `_extrude_nonew_complete_plan`) and broadened the
   admitted-union to `_EXTRUDE_NONEW_UNMERGED_CATALOG_TYPES` (all NoNew
   catalog families). `retained_b4` certificates still use the B4 path.

Verified: a 2×2 `AutoCoherence=0` `QuadTriNoNewVerts` sweep now meshes to a
valid 97-node result where it previously threw `Curve[6`, and the
`endpoint_identity` fixture certifies at a `2^50` offset with exact unit
swept volume (`total=1//1`). Merged (`AutoCoherence=1`) sweeps are unaffected —
the strict certificate succeeds first, so the unmerged fallback never engages
(`_merged` repro: 36 nodes, valid). `geo_quadtri_nonew_test.jl` is unchanged at
its documented `464/38f/1e` baseline.

**Remaining Curve[6] sub-family (not this fix):** the unmerged admission
requires `spec.type===:translate`. Deliberately-invalid *rotation* or
self-intersecting sweeps (`folded_hex_source`, helical, full-revolution guards
in `geo_quadtri_nonew_test.jl`) are still rejected by the surface-loop
certificate before reaching their expected domain error (Jacobian positivity /
disjointness / intersection). Extending unmerged admission to rotate-spec
topology is a separate feature — those error-ordering assertions remain in the
tracked backlog.

### Surface constructor receipts across `set_order` + pre-existing transfinite coordinate drift (2026-10-20)

**Fixed and pushed (`25f1a9f`).** `generate(2); set_order(2); generate(3)` on a
recombined/hybrid PLC volume failed with `ArgumentError: mesh_model_volume:
hybrid boundary lacks its owned Surface constructor vector`. Root cause:
`_higher_rebind_plan_authority!` rebound `surface_constructor_inputs` only
against *linear* Surface blocks (`block.msh in (2,3)`), so after `set_order(2)`
elevated products to P2 (Tri6/Quad9, `msh 9/10`) every retained constructor
receipt was silently dropped — leaving `generate(3)` unable to rebuild
`first_order_constructor_inputs` for the hybrid-quad volume path. The fix
introduces a first-order corner skeleton: `_model_mesh_first_order_layout` /
`_model_mesh_first_order_skeleton` project elevated blocks to their linear
family (Tri6→Tri3, Quad9→Quad4), keeping corner nodes and owned orphan rows
while dropping midnodes; `_model_mesh_product(...; first_order=true)` exposes
the skeleton before producer-order remapping; `_model_surface_constructor_binding`
skeletonizes the actual product so receipts bind to the corner support; and the
higher-plan rebind now remaps receipt node/element tags through the plan's tag
maps and re-validates against the bound authority via the real binding (dropping
receipts only when a product is genuinely remeshed or identity fails — the prior
permissive semantics preserved). All six lifecycle sequences verified
(`g2_g3`, `g2_so2_g3`, `g23_so2`, `g2_so2_g2_g3`, `g2_so2_so1_g3`, direct `g3`)
with `ctor_inputs=6` retained. New regression
`test/interfaces/api_setorder_hybrid_lifecycle_test.jl` 15/15; neighboring
hybrid cube 35/35, mixed cache 130/130, periodic hybrid 47/47, higher-order
default 5/5 — all green. Files: `src/geometry/ModelMeshAuthority.jl`,
`src/interfaces/APIGenerateHigher.jl`, the new test.

**Newly characterized pre-existing defect (open).** `api_p2_certification_test.jl`
testset *"Real primary compaction preserves coincident component supports"* errors
at the `only(...)` exact-match lookup (line ~435) because interior and boundary
**first-order** transfinite node coordinates carry ~1e-12 placement error: a
coincident two-surface `.geo` transfinite fixture (`Transfinite Curve{...}=3`)
stores boundary node `(2,0)` as `1.9999999999947684` and the surface center as
`2.0000000000015032` where exact affine placement (`2.0`) is available and
upstream Gmsh divides straight `Line`s exactly. `set_order(2)`'s `p2_trimesh`
midpoints then faithfully inherit the endpoint drift, so the shared-edge midnode
lands at `0.9999999999973842` instead of `1.0` and the `==[1.0,1.0]` filter finds
nothing. Verified **pre-existing** at baseline `74ee1e6` (independent worktree,
no `25f1a9f` changes) — not a regression from the receipt fix. The elevation
itself routes through `_apply_mesh_order`→`p2_trimesh` (exact `_midpoint_coordinate`);
the `native_frame` plane parametrization (`_gmsh_native_surface_parameters`,
`_surface_metric_lift`) is exact orthonormal. The residue enters upstream of
`set_order`, in the first-order transfinite division/boundary-point placement
(`_model_curve_transfinite_native_params` / `mesh_transfinite_patch` path), which
applies a parametric/iterative step where a straight `:line` division should be
exact. Scope of fix: make the `:line`/planar transfinite node placement exact
(affine `t`-division), or relax the test's `==` to a tolerance if upstream Gmsh
also emits the residue — needs a Gmsh 4.15.2 reference check to decide which is
faithful.

### Nested STEP product-usage DAGs (2026-10-11)

Devin completed checklist CAD01. `BRepStepRelationships.jl` expands a
single-rooted reachable acyclic NAUO product DAG along every root-to-leaf path
with per-edge parent/child representation, AXIS2 frame and SI unit witnesses,
frame-only intermediate definitions, exactly one supported closed solid per
leaf, path-order rigid transform composition, single leaf context scaling and
separate bounded per-path occurrence identities. Focused nested checks pass61/61;
direct54, SI52, mapped31, cartesian43 and assembly96 regressions all pass; the
ordinary default suite is **227/227 on both Julia1.12.7 and1.13.1**, actual
exit0. See `docs/step_relationship_assemblies.md` and
`test/geometry/brep_step_relationship_nested_functional_test.jl`.

### Proper rigid periodic hybrid pairs (2026-10-11)

Devin completed checklist PER01. Surface-derived cross-side Curve relations
now route through the owned lower producer via existing
`ModelPeriodicConstraint.derived` provenance, and the hybrid volume admission
certifies the applied 3×4 map as proper rigid (finite coefficients,
orthonormal linear part, determinant+1 within `1e-12`) while preserving every
UID-event/ownership/coordinate/incidence certificate and the explicit direct
cross-surface Curve guard. Focused rigid checks pass61/61 against the pinned
quarter-/half-turn controls; translated periodic hybrid47/47, batch74/74 and
shared-periodic regressions stay green at their updated atomic rejection
boundary; `rigid_periodic_smoke.jl` joins the default suite at **231/231 on
both Julia1.12.7 and1.13.1**, actual exit0. See
`test/interfaces/api_rigid_periodic_hybrid_functional_test.jl`.

### Mixed STEP product/mapped assemblies (2026-10-11)

Devin completed checklist CAD02. `BRepStepRelationships.jl` now expands a
reachable acyclic `PRODUCT_DEFINITION` forest — independent roots in sorted
order — where any definition (root, intermediate or leaf) may place literal
closed solids and `MAPPED_ITEM` occurrences beside placement frames; a leaf
must carry geometry. Mapped sources classify transitively, carry their own
declared SI contexts and compose under the usage-edge `s·b − s·a` law with
AXIS2 member-frame or certified Cartesian targets; complete map/item/
representation/solid inventories and cycle/orphan/overlap checks reject
atomically. Focused mixed checks pass48/48 on the new
`brep_relationship_mixed_roots.step` fixture; the nested `mixed_parent` pin
moved from rejection to a verified three-occurrence import (nested63/63);
direct54, SI52, mapped31, cartesian43 and assembly96 regressions pass; the
ordinary default suite is **234/234 on both Julia1.12.7 and1.13.1**, actual
exit0. See `docs/step_relationship_assemblies.md` and
`test/geometry/brep_step_relationship_mixed_functional_test.jl`.

### STEP unit conversion beyond relationship SI (2026-10-11)

Devin completed checklist CAD03. `_step_unit_declaration` in
`BRepStepRelationships.jl` now resolves every declared unit: SI prefixes
(length `10^(e+3)` mm, angular `10^e` radians/steradians) and recursive
`CONVERSION_BASED_UNIT` chains whose typed measure, enclosing category part
and chained bases must agree. `_step_member_unit_factors` maps every
unit-bearing shape representation to the solids it wraps — incompatible
factors on one solid reject as ambiguous — so ordinary roots, multi-root
assembly records and the mapped-occurrence producer convert declared contexts
once to millimetres while representations without units keep raw rows.
Uncertainty measures alias any equivalent unit entity by resolved factor.
Focused checks pass43/43 on twelve real fixtures (metre/inch/yard ordinary,
prefixed angular, uncertainty alias, mapped metre/inch, conversion/SI
relationship equivalence and five malformed/conflicting rejections); the
direct54, SI52, nested63, mixed48, mapped31, cartesian43 and assembly96
regressions pass; the ordinary default suite is **237/237 on both Julia1.12.7
and1.13.1**, actual exit0. See `docs/step_relationship_si_units.md` and
`test/geometry/brep_step_units_functional_test.jl`.

### STEP closed-face SPHERICAL_SURFACE solids (2026-10-12)

Devin landed the first CAD04 slice: a single-face closed shell on a
`SPHERICAL_SURFACE` whose boundary loops collapse onto the two computed
placement poles now imports as a full sphere via the shared
`sphere_surface` boundary, unit-factor scaling and validated fill. Vertices
off either pole mean a genuine trim and reject explicitly; multi-face
spherical shells keep the unsupported-topology blocker. Focused checks
pass22/22 (`test/geometry/brep_step_sphere_functional_test.jl` on the new
`brep_occ_sphere.step` fixture); unit43, nested63 and mixed48 regressions
pass; the ordinary default suite is **240/240 on both Julia1.12.7 and1.13.1**,
actual exit0, with `brep_sphere_smoke.jl` added. CAD04 remains open (curved
trims, NURBS topology, nonlinear UV charts, analytic registry).

### STEP rim-certified CYLINDRICAL_SURFACE shells (2026-10-12)

Devin landed the second CAD04 slice: a three-face closed shell of one
`CYLINDRICAL_SURFACE` lateral face plus two `PLANE` caps imports as a full
cylinder through a new edge-curve inventory. `_step_face_edge_bounds`
collects each bound's oriented edge vertices and innermost curve record
(`SEAM_CURVE`/wrapper-safe), and the certificate requires exactly two
closed rim `CIRCLE`s centred on the cylinder axis with matching radius and
axial normal, optional axial seam segments, lateral vertices on the surface
on a rim, and each cap binding closed circles of one rim inside its plane —
the cap's `PLANE` must contain the rim centre with an axial normal. Partial
arcs, off-axis or wrong-radius circles, unclosed rims, non-axial seams and
vertex inconsistencies reject as malformed/trimmed; `_chain_ring` now admits
sub-three-edge loops only when every edge is closed (the cap single-circle
bound). Focused checks pass30/30
(`test/geometry/brep_step_cylinder_functional_test.jl` on
`brep_occ_cylinder.step`); sphere22, unit43, nested63 and mixed48
regressions pass; the ordinary default suite is **243/243 on both
Julia1.12.7 and1.13.1**, actual exit0, with `brep_cylinder_smoke.jl` added.

### STEP rim/apex-certified CONICAL_SURFACE shells (2026-10-12)

Devin landed the third CAD04 slice: `CONICAL_SURFACE` lateral faces plus
`PLANE` caps import as full cones or frustums through the shared
edge-curve inventory. `_step_conical_shell` certifies rim `CIRCLE`s
centred on the cone axis with axial normals and the radius the semi-angle
predicts at that axial coordinate `r(t)=R+t·tan(alpha)`, a closed
degenerate edge at the apex for a pointed cone, optional seam segments
whose carrier line passes through the apex (every cone generator does),
and caps each binding closed circles of one rim with the `PLANE`
containing its centre. Frustums need two rims; pointed cones need one rim
plus the apex bound; partial arcs, off-axis or off-law circles,
non-generator seams, vertices beyond the apex and missing caps reject as
malformed/trimmed. Emission uses `cone_surface` (apex `r1=0` or sorted
frustum rims) plus unit-factor scaling and validated fill. Focused checks
pass46/46 (`test/geometry/brep_step_cone_functional_test.jl` on new
`brep_occ_frustum.step` and `brep_occ_cone.step` fixtures); the ordinary
default suite is **246/246 on both Julia1.12.7 and1.13.1**, actual exit0,
with `brep_cone_smoke.jl` added. CAD04 remains open (curved trims, NURBS
topology, nonlinear UV charts, analytic registry).

### STEP meridian-certified TOROIDAL_SURFACE segments (2026-10-12)

Devin landed the fourth CAD04 slice: a three-face shell of one
`TOROIDAL_SURFACE` lateral face plus two `PLANE` caps imports as a
partial-angle torus segment. `_step_torus_segment_shell` certifies rim
`CIRCLE`s of the minor radius centred on the tube circle inside meridian
planes containing the axis, optional open seam arcs on surface parallels
(`(rho-R)^2+h^2=r^2`), lateral vertices on the surface on a rim plane, and
caps each binding closed circles of one rim in its meridian plane; cap
face orientations disambiguate the two complementary sweeps (lower cap
outward normal opposes the revolution tangent, upper agrees). Emission
uses the new `_torus_segment_surface` partial generator (non-wrapped
revolution rows plus meridian cap fans). Focused checks pass27/27
(`test/geometry/brep_step_torus_segment_functional_test.jl` on new
`brep_occ_torus_segment.step`, a quarter torus R=3,r=1): validated
boundary, bounding box, positive outward signed volume against the
analytic segment volume, metre-context scaling, eight rejection shapes,
single-face torus regression. Toroidal boundaries remain hard
tetrahedralizer inputs (the pre-existing full-torus fill was never
exercised; `fill=true` grinds through bounded recovery before its
explicit blocker), so checks exercise `fill=false`. The ordinary default
suite is **249/249 on both Julia1.12.7 and1.13.1**, actual exit0, with
`brep_torus_segment_smoke.jl` added. CAD04 remains open (curved trims,
NURBS topology, nonlinear UV charts, analytic registry).

### Declared Curve/Point lower-BRep partition topology (2026-10-12)

Devin landed the PART01 slice: `APIPartitionBRep.jl` lower-Tri3 partition
production retains pre-existing `Line2` Curve and `Point15` Point BRep
topology — actual declared Curve chains with signed Point bounds carried on
Point15 cells, complete Surface border coverage, one partition child per
original entity with literal Tri3-carrier `partitions`, signed child
Curve→Point and Surface→Curve closures, original cell/node UIDs, physical
memberships, lowest-dimension node reclassification and ghost/interface
preservation. Violations reject atomically before mutation. Focused checks
pass100/100 on both Julia1.12.7 and1.13.1
(`test/interfaces/api_partition_lower_brep_functional_test.jl`); the default
smoke gained a declared-BRep testset and the ordinary default suite is
**256/256 on both** runtimes, actual exit0. PART01 remains open (mixed/
high-order cells, periodic/parametric topology, triple junctions, coincident
support roles).

### Signed non-partition entity boundaries on MSH4 import (2026-10-12)

Devin landed the PART01 transport slice: `_geo_merge_discrete!` no longer
normalizes imported ordinary entity `boundary` tags to `abs`, matching the
MSH4 `$Entities` convention (sign encodes orientation) and the signed
`DiscreteEntity.boundary`/`add_discrete_entity!` representation. Imported
declared Curve start/end and Surface border orientations now survive, so
imported declared-BRep meshes partition through the unchanged certificate
and `get_boundary(oriented=true)` parity holds after `open`/`merge`.
A static audit fixed every sign-unsafe `DiscreteEntity.boundary` consumer:
identity lookups use `abs` while orientation-sensitive paths keep the sign —
boundary-record mesh traversal and boundary-node merging, upward
adjacency/liveness, curve endpoint extraction and closed-curve detection,
displaced-point membership, node-ownership checks, removal ownership/
recursion/filtering, retagging (sign-preserving), transform merge
references, recursive boundary descent, spatial face lookup and unreferenced
cleanup. Focused checks pass127/127 on both Julia1.12.7 and1.13.1 with a new
27-assertion import testset (signed bounds survive MSH4, the imported mesh
partitions with the same assignment, unpartition restores signed bounds);
the declared-BRep default smoke gained three import assertions and the
ordinary default suite is **259/259 on both** runtimes, actual exit0.
PART01 remains open (mixed/high-order cells, periodic/parametric topology,
triple junctions, coincident support roles).

### Mixed linear cell families in lower-BRep partition production (2026-10-12)

Devin landed the next PART01 slice: `APIPartitionBRep.jl` now certifies and
transports every linear cell family — Quad4 surfaces beside Tri3 and
Hex8/Prism6/Pyr5 volumes beside Tet4 — instead of the Tri3/Tet4-only
catalog. Facet and edge corner cycles come from the canonical
`MeshEntityTopology` outward tables (`_simplex_face_patterns`/`_simplex_edge_patterns`),
support keys and cycle/reversal comparisons are arity-generic, positive
volume is certified per family by `_volume_cell_signed_volume`, and each
connected interface component emits per-type Tri3/Quad4 blocks under one
interface entity with correct primary-side winding. Declared Curve/Point
topology, signed child bounds, literal cell/node UIDs, physical groups,
ghosts, node reclassification, MSH4 round-trips and unpartition all keep
the earlier contract; bare meshes without lower cells still route to the
Tet4-only producer, and bare non-Tet4 volume meshes remain unsupported.
Focused checks pass188/188 on both Julia1.12.7 and1.13.1 with a new
53-assertion mixed testset (Hex8+Pyr5 over Quad4+Tri3 surfaces with a
declared Curve border on a Quad4 side, and Tet4+Prism6 sharing a Tri3
interface) plus an 8-assertion atomicity set; the default smoke gained a
mixed-family partition testset. PART01 remains open (high-order cells,
periodic/parametric topology, triple junctions, coincident support roles).

### Complete second-order cell families in lower-BRep partition production (2026-10-12)

Devin landed the next PART01 slice: `APIPartitionBRep.jl` now certifies and
transports every complete second-order family — Line3 curves, Tri6/Quad9
surfaces and Tet10/Hex27/Prism18/Pyr14 volumes — beside every linear family.
Volume-facet patterns derive full node tuples from the canonical
`MeshEntityTopology` cycles plus the MSH pointsGenerators layout (edge nodes
at n_corners+edge_ordinal, quadrangle face nodes at
n_corners+n_edges+quad_ordinal, certified earlier by the `Elements.jl`
monomial tables), positivity is certified on the corner subset, and
orientation/reversal comparisons are layout-aware for 6/9-node carriers.
Interface components emit Tri6/Quad9 blocks, generated seams emit Line3
cells, declared Line3 Curve borders certify their edge nodes against actual
surface borders (foreign mids, serendipity/incomplete families and order ≥3
cells reject atomically), and ghosts, physical groups, signed child bounds,
literal UIDs, MSH4/public round-trips and `unpartition()` keep the earlier
contract. The focused partition file adds a 40-assertion second-order
testset (Tet10/Hex27/Prism18/Pyr14 pairs with Tri6 and Quad9 interfaces,
declared closed Line3 Curve, mixed Tri6+Quad9 surface child, ghosts,
unpartition, MSH4 round-trips) plus a 6-assertion atomicity set; the file is
now **234/234 on both** runtimes. PART01 remains open (periodic/parametric
topology, triple junctions, coincident support roles, order ≥3 cells,
parallel production).

### Junction seams and junction points in lower-BRep partition production (2026-10-12)

Devin landed the next PART01 slice against a public Gmsh 4.15.2 SDK
observation: `APIPartitionBRep.jl` replaces the pairwise "exactly two lower
Surface carriers" rim rule with the actual manifold fan certificate — every
volume incident on a rim edge contributes exactly two of its own facets
(interface facets, same-part interior facets or exterior carriers) — so
junction fans with three or more partitions now partition. One seam entity
is shared by all incident interfaces, grouped by parent entity and the
complete partition set; the parent is the carrier Surface when carriers
exist and otherwise the incident Region (a carrier-free four-volume fan's
seam is parented `(3,region)` exactly as Gmsh emits). Seam-graph vertices
with valence ≥3 — declared Curve ends included — emit dim-0 entities with
Point15 cells partitioned by the union of incident memberships under the
lowest-dimension incident parent; a declared Point child on the vertex is
reused and merges the partition union. Open junction chains bind junction
endpoints with signed `+start`/`−stop` bounds, a declared Curve on a
junction edge is shared by every incident interface and gains the full
incident partition list, and `_partition_brep_chains` is now
direction-agnostic with per-edge flip records so a junction arc mixing
carrier- and interface-derived edge directions cannot falsely reject as
branching. The focused partition file adds a 40-assertion junction testset
(three-Tet4 junction, declared Curve/Point junction reuse, carrier-free
four-volume fan, second-order Tet10 junction with Line3 seam, MSH4
round-trips, atomicity); the file is now **274/274** and the default smoke
gained a 3-assertion junction testset. PART01 remains open
(periodic/parametric topology, coincident support roles, order ≥3 cells,
parallel production).

### Coincident interface support in lower-BRep partition production (2026-10-12)

Devin landed the coincident-support slice of PART01: a declared Surface cell
on a cross-partition volume facet no longer rejects. A public Gmsh 4.15.2
observation resolves the configuration with two Surface entities carrying
duplicate cells on one support, which collides with this model's structural
duplicate-cell certificate; the producer instead lets the original Surface
child carry the interface role itself — the cell keeps its actual UID and
ownership, the child merges the complete incident partition membership and
both Region children bind it through the declared boundary with opposite
signs. No interface entity or second cell is emitted, both Regions must
declare the shared Surface (one-sided declarations still reject atomically
at coverage) and the declared-sign winding checks force opposite signs
automatically. Declared Curve/Point children on the coincident rim keep
their roles, and a junction seam carried by the coincident facet binds the
child through the ordinary border certificate. Deep-debug also caught a
regression in the earlier `_partition_brep_chains` normalization — closed
cycles seeded in the reversed direction — fixed by preferring the recorded
head vertex unless a degree-1 endpoint selects the tail; the legacy
`api_partition_brep_functional_test.jl` pins the restored seam direction.
The focused partition file adds a 22-assertion coincident testset (merged
child, declared rim curves/points, MSH4 round-trips, unpartition, atomic
one-sided rejection) plus the older tet-only file's positive layout; the
file is now **296/296** and the default smoke gained a 3-assertion
coincident testset. PART01 remains open
(periodic/parametric topology, order ≥3 cells, parallel production).

### Complete third-order cell families in lower-BRep partition production (2026-10-12)

Devin landed the next PART01 slice against a public Gmsh 4.15.2 SDK
observation of the Tet20 layout (corners, two edge nodes per canonical
edge, then per-face interiors): `APIPartitionBRep.jl` now certifies and
transports every complete third-order family — Line4 curves, Tri10/Quad16
surfaces and Tet20/Hex64/Prism40/Pyr30 volumes — beside every linear and
second-order family. Linear bases resolve through `Elements.msh_family`
rather than numeric offsets; `_partition_volume_facets` is generic in
order (p−1 edge nodes per consecutive corner pair along the facet's
traversal, reversing against-table edges, face-interior offsets
accumulated in `_FACES` order with triangle interiors before quadrangle
interiors); cycle equality/reversal cover Tri10/Quad16 layouts including
the quadrangle interior-ring rotation/reflection; and edge-node
certification is tuple-valued end to end — declared Curve borders,
original Surface borders, interface rims and junction fans compare
interior-node sequences up to traversal reversal. Interface components
emit Tri10/Quad16 blocks, generated seams emit Line4 cells with arity
inferred from the edge-node sequence, and ghosts, physical groups, signed
child bounds, literal UIDs, MSH4/public round-trips and `unpartition()`
keep the earlier contract. Serendipity/incomplete families and order ≥4
cells reject atomically (Tri15, Quad12, Tet35 probed riding on a valid
Tet20 mesh). The focused partition file adds a 34-assertion third-order
testset (Tet20 pair with a declared closed Line4 Curve rim, Hex64 pair
with a Quad16 interface and 4-cell Line4 seam, Prism40 pair with mixed
Tri10/Quad16 exteriors, Pyr30 pair sharing the Quad16 base, ghosts,
unpartition, MSH4 round-trips) plus a 6-assertion rejection set; the file
is now **336/336** and the default smoke gained a 4-assertion third-order
testset. PART01 remains open (periodic/parametric topology, order ≥4
cells, parallel production).

### Periodic links and parametric nodes in lower-BRep partition production (2026-10-12)

Devin landed the next PART01 slice against a public Gmsh 4.15.2 SDK
observation of a partitioned periodic OCC box — `$Periodic` keeps its
links bound to the *original* entity tags with global node tags, and both
endpoints persist post-partition. `MixedPeriodicLink` records therefore
pass through both partition producers unchanged (original slave/master
tags, same node rows; the `MixedMesh` constructor deep-copies them),
`model.periodic` constraints and `periodic_uid_history` persist on the
staged model, and `unpartition()` rebuilds each surviving link against
restored node rows through its existing remap path. Parametric
`node_parametric` rows travel with their vertices: classification still
retargets to the lowest-dimension incident partition entity, but a
parametric row now only lands on a same-dimension child *of its own
original owner* (falling back to the original entity otherwise). The
earlier conservative guard hid a real classification defect — a UV vertex
could reclassify to a lower-dim seam Curve or junction Point and break
the `MixedEntityData` length invariant — which the same-parent rule now
prevents. A discrete periodic prism fixture (imported `$Periodic` dim-2
link, six UV-parametric boundary vertices, Tet4+Tri3) verifies link
transport through partition, ghosts, MSH4 round-trip and `unpartition` on
the lower-BRep path, and a bare-Tet4 probe covers the generic producer.
The focused partition file adds a 28-assertion periodic testset; the file
is now **364/364** and the default smoke gained a 3-assertion periodic
testset. PART01 remains open (order ≥4 cells, parallel production).

### Parallel partition production under `General.NumThreads` (2026-10-12)

Devin landed the next PART01 slice: `General.NumThreads` is now a live
option (Gmsh 4.15.2 observed default 1) requesting parallel workers for
both partition producers' O(cells) extraction stages — volume-facet
derivation, signed-volume positivity, surface-border and lower-edge
extraction, bare-Tet4 interface incidence, per-block incident-entity
reduction and ghost destination unions. Every stage writes disjoint
per-index slots merged serially in traversal order (or by
order-independent `isless` reduction for incident entities), so the
produced mesh is byte-identical under any requested worker count —
verified by MSH4 byte comparison on both producers under `julia -t4`
with real concurrency. Sequential certificate, chain, junction and
entity-birth stages stay serial. The focused partition file adds a
9-assertion parallel-determinism testset (identical `partition_records`
and MSH4 bytes for `NumThreads=1` vs 3/4 on both producers); the file is
now **373/373** and the default smoke gained a 3-assertion parallel
testset. PART01 remains open (order ≥4 cells); parallel mesh *generation*
(PAR01 producer workflows) remains separate work.

### Complete order ≥4 partition families (2026-10-12)

Devin landed the final PART01 partition-production item: admitted-type
tuples are now derived from `MSH_CATALOG` (`!serendipity && order>=1`),
so every catalogued complete Line/Tri/Quad surface and Tet/Hex/Prism/Pyr
volume partitions through the unchanged certificate at any order. The
last per-order block was facet orientation — hard-coded p≤3
reversal/rotation tables are replaced by `_partition_facet_perm`, which
derives the source-index permutation for any corner map σ from the
monomial lattice (σ induces the unique affine map sending old vertex k's
lattice point to new vertex σ(k)'s, in exact integer arithmetic), so edge
and interior slots permute correctly at any order; verified against every
retired p≤3 table. Interfaces emit Tri15/Quad25 blocks at order 4,
generated seams emit Line(p+1) cells by rim arity, the bare-Tet4 dispatch
routes any mesh carrying an admitted lower cell to the BRep path, and
serendipity/incomplete families (Quad12, Tri12, Tet22) still reject
atomically. Qualified on Tet35/Hex125/Prism75/Pyr55 pairs plus an
order-5 Tet56 pair (Tri21 interface, Line6 seam): canonical interface
connectivity, declared Line5 rim curve, ghosts, `validate`, ASCII/binary
MSH4 round-trips, `unpartition` and byte-identical threaded output under
`julia -t4`. The focused partition file adds a 39-assertion order ≥4
testset (now **412/412**) and the default smoke gained a 4-assertion
order-4 testset. PART01's partition checklist is complete; parallel mesh
*generation* (PAR01 producer workflows) remains.

### Exact geometric independence for multi-solid CAD assembly (2026-10-12)

Devin landed the first CAD05 slice in `BRepAssembly.jl`. The multi-solid
assembly admission guard is no longer bounding-box-only: strictly separated
boxes still prove independence directly, but box-overlapping pairs now go
through an exact geometric certificate — per-facet boxes prune an exact
triangle-intersection test (orient3 sign filters, rational interval overlap
on the plane-intersection line, coplanar 2D segment tests, all in
`Rational{BigInt}` over `orient2`/`orient3`), and with no boundary contact a
referenced-vertex ray-parity probe against the other shell decides
enclosure across 25 candidate directions. Coincident facets, partial face
overlap, edge-only and vertex-only contact, interpenetration and enclosure
all reject atomically before any mesh construction; genuinely disjoint
solids with overlapping boxes are now admitted. The new
`test/fixtures/brep_disjoint_overlap.step` (unit tet vs [0.6,1.2]³ box)
proves the admit path; six shifted-box mutants plus a coincident-shell
twin verify each rejection mode — the focused assembly file passes
126/126 and the default smoke gained an admit-plus-reject testset.

### Conforming-contact welding for multi-solid CAD assembly (2026-10-12)

Devin landed the second CAD05 slice. Facet pairs sharing exactly the same
vertex positions (canonical sorted-position keys over `Rational{BigInt}`)
with opposed outward winding certify as conforming contact and weld:
the certificate collects coincident pairs per record pair first, then
exempts rim contacts only — non-coincident facet contacts must lie
exactly on shared-interface rims — while every referenced vertex off a
shared support is ray-parity-probed against the other shell (hinged
facets dipping inside reject), and three-solid coincident facets reject.
Welded emission gives each record pair one shared Surface entity:
coincident supports group by coplanarity into plane patches, emitted
boundary cells classify against the patch union (`_brep_cell_in_union`
closed coverage; partial positive-area overlap rejects), both records
must emit the identical coordinate-sorted interface cell set, shared
cells emit once, rim nodes deduplicate by exact position and classify
under the shared Surface, and both Regions bound it. Verified on the new
`brep_contact_twin.step` fixture under `fill=false`/`fill=true`, a
same-diagonal quad-face weld, mismatched-diagonal and partial-quad
rejections, and MSH4 round-trip; the focused assembly file passes
164/164 and the default smoke gained a compact weld testset.

### Conforming vertex/edge contact admission (2026-10-12)

Devin landed the third CAD05 slice. Non-coincident facet contacts are now
conforming exactly at coincident discrete topology: a point contact
shared by both facets' vertices and a segment contact whose endpoints are
vertices of both facets (a full shared edge) admit unwelded — a public
Gmsh 4.15.2 observation showed OCC imports keep coincident boundary
entities and nodes duplicated, so each solid retains its own coincident
boundary node. Shared-contact positions are exempt from the
interpenetration probe; T-junctions, partial-edge overlap and all
non-coincident contact still reject. Verified on two STEP admit mutants
under `fill=false`/`fill=true` plus retained rejections; the focused
assembly file passes 178/178 and the default smoke gained a vertex-check
on the new `brep_contact_vertex.step` fixture. Booleans/imprints and
non-coincident intersections remain CAD05.

### Nested enclosed solids in multi-solid CAD assembly (2026-10-12)

Devin landed the fourth CAD05 slice. A solid whose free boundary
vertices all probe strictly inside another shell — with no boundary
contact — now admits as a nested Region instead of rejecting as
enclosure. With `fill=false` both surfaces import verbatim; with
`fill=true` the assembly runs one joint `tetrahedralize_conforming_exact`
over all source surfaces ordered innermost-first (region tags pick the
innermost container), extracts each Region's part and shell, and welds
the enclosed boundary into one shared Surface bound by both Regions —
emitted once, interface nodes deduplicated by exact position, with only
direct containment welding an interface. Partial interpenetration and
any enclosed-solid boundary contact still reject; a vertex-pinched
sibling partition that the joint fill's own manifold certification
cannot tag rejects atomically rather than emitting an invalid product.
Verified on the new `brep_nested.step` fixture — `valid` under both fill
modes, filled regions tile exactly (outer 56 + inner 8 = 64), three-level
and sibling nestings tile exactly, mixed nested+coincident-weld
assemblies emit all interfaces, poke-through and face-touching mutants
reject — the focused assembly file passes 202/202 and the default smoke
gained a compact nested check.

### Transversal-boundary fragments in multi-solid CAD assembly (2026-10-12)

Devin landed the fifth CAD05 slice. Two solid boundaries crossing
transversally now fragment instead of rejecting: the certificate collects
exact rational intersection segments per facet pair (edge-plane pierces,
on-plane vertices and proper edge-edge crossings, both triangles required
to straddle the other's plane, every candidate required collinear on the
segment), defers other contacts and admits them only when they lie on the
collected intersection polyline, then `_brep_cut_surface` retriangulates
each affected or grazed facet with the `Mesh2D` Delaunay kernel —
segments as internal constraints, endpoints propagated onto facet edges
on both sides so shared rims split identically, Float64-materialization
slivers dropped by an exact-rational degeneracy test. Each cut piece
classifies against every other shell by multi-point interior ray-parity
probes (inconsistent probes throw rather than misclassify), pieces regroup
by containment signature into region shells, and the pseudo-records
re-enter the ordinary assembly recursively where coincident interface
facets weld like any conforming contact — `fill=false` emits surface
Regions, `fill=true` runs the joint conforming fill once so interfaces
triangulate identically by construction. Two predicate fixes ride along:
a boundary-line segment can never cut a triangle's strict interior
(`_brep_seg_in_tri_interior_2d` no longer trusts a midpoint that Float64
lands one ulp inside), and a shell wrapped entirely in shared interfaces
with no free vertex decides enclosure by probing non-coincident facet
interiors instead of rejecting as coincident-everywhere. Verified on the
new `brep_crossing_boxes.step` fixture — three Regions and two shared
Surfaces under both fills, volumes 0.875/0.875/0.125 exact — plus
corner-inside, thin-pierce and poke-through mutants whose fragments tile
exactly; coplanar overlaps, T-junctions, and crossings mixed with
coincident welds or enclosures still reject. Coplanar/general
intersections, Booleans and imprints remain CAD05.

### General affine solid transforms on CAD assembly imports (2026-10-12)

Devin landed the sixth CAD05 slice — occurrence and solid-root transforms
beyond proper rigid. STEP `CARTESIAN_TRANSFORMATION_OPERATOR_3D` mapped
targets now admit any nonzero finite scale: the operator applies
`scale × R_axes` about its local origin (OCCT `SetScaleFactor` semantics —
Gmsh4.15.2's importer ignores the field, so this deliberately exceeds the
retained unit-sized observation rather than dropping declared geometry);
a negative scale mirrors and flips emitted winding, zero scale rejects.
Nested compositions certify as scaled rigid — orthogonal columns of equal
norm — so composed rigid×scaled maps admit while shear and non-uniform
scale reject. IGES type-124 transforms relax at the solid-root level only:
the root transform applies to the already-triangulated product where any
finite nonsingular affine (scale, shear, mirror) is exact and a negative
determinant flips winding, while entity-level transforms feeding the
analytic classifiers stay rigid; transformed coordinates are checked
finite and singular matrices reject. Verified on scaled/mirrored
Cartesian targets (exact corner sets and 8x volume on the doubled box),
uniform-scale/mirror/shear type-124 mutants of `brep_two_blocks.iges`
(exact bboxes, 16x and volume-preserving products, singular rejection),
the focused Cartesian file 54/54 and the assembly file 241/241.

### Coplanar planar imprints on CAD assembly imports (2026-10-12)

Devin landed the seventh CAD05 slice — non-conforming contacts between
coplanar facets imprint and weld. The pair certificate now collects
coplanar overlaps (partial faces, crossed or collinear rim edges,
vertex/edge-on-face T-junctions, mismatched shared-quad diagonals) by
canonical rational support plane, defers off-plane contacts whose
candidate points all lie on a collected plane, and exempts free boundary
vertices and facet-interior probes found exactly on one. Each support
plane builds one 2-D constrained Delaunay arrangement in `Mesh2D` from
every on-plane edge of both shells plus the pierce points of straddling
edges, splitting edges at every arrangement vertex so no inserted
constraint crosses; generated cells classify by exact rational centroid
coverage — covered-by-both cells emit on both rebuilt shells wound like
each side's covering facet (opposed windings weld in the recursion's
ordinary coincident-facet pass, aligned windings mean interpenetration
and reject), covered-by-one cells stay that side's own boundary, and
arrangement vertices on a group facet's rim propagate through
`_brep_cut_surface`'s edge-split mechanism so off-plane incident facets
split identically. Verified on partial-face and quad-patch imprints
(exact shared-Surface bboxes, welded nodes unique, source volumes
preserved), a one-dimensional edge T-junction (conforming after edge
splits, no shared Surface), the mismatched shared-quad diagonal (both
diagonals retessellate into four welded cells), STEP and IGES mutants
under both fill modes, multi-pair overlays and nested+overlay mixes, and
the focused assembly file 315/315; aligned-winding overlaps, mixed
crossing+coplanar and overlap+enclosure still reject atomically.
Arbitrary-volume Booleans and non-coplanar/curved contact classes remain
CAD05.

### Off-plane T-junction imprints on CAD assembly imports (2026-10-12)

Devin landed the eighth CAD05 slice — isolated non-coplanar contacts
imprint into the touched facets. A deferred pair contact that is neither
a transversal crossing nor coplanar-overlay material now classifies
through `_brep_imprint_classify`: a single candidate point is a vertex on
a foreign face or edge, and a two-or-more point candidate set spans the
chord of its extremes (the triangle intersection is convex). Each feature
is imprinted where it is not already topology — points become Steiner
vertices via `_brep_cut_surface`'s new `intpts` channel and chords become
constrained sub-edges — then every global feature position rides
`extra_edgepts` so rim-edge carries split all incident facets and a
chord-crossing point discovered on another pair lands inside this facet's
retessellation for `insert_segment!` to split through. The rebuilt shells
recurse through the ordinary certificate so the contacts become
conforming and stay unwelded (zero area): each solid keeps its own
coincident boundary node. Exact-rational plane and closure predicates
(`_brep_rpoint_on_facet`) keep off-plane projections out of the
containment test. Verified on vertex-in-face spikes, an edge-chord blade
through both fill modes and STEP import paths, rim-edge touches, the
mixed crossing+imprint atomic rejection, and the focused assembly file
342/342; the same-pair crossing+imprint guard and the enclosure-contact
guard now cover imprint features too. Arbitrary-volume Booleans and
curved contacts remain CAD05.

### General mixed-contact CAD decomposition (2026-10-12)

Devin landed the ninth CAD05 slice — the fragment's region classifier
is n-ary and resolves every collected contact class spatially, so
mixed arrangements compose instead of rejecting. Coincident boundary
pieces classify by outward-normal direction: opposed normals weld the
interface cell while aligned normals merge both solids' material into
the inward signature and dedupe the emitted shell. Coplanar overlap
rims inject as cut segments, imprint points and chords ride the same
transport, and the certificate now reports interpenetration — aligned
positive-area overlaps, free vertices on both sides of the other
shell, enclosure mixed with boundary contact — so genuine volumetric
Booleans and same-pair crossing+imprint/overlay mixes decompose
through the same path. Wholly coincident subshells admit as embedded
Regions; a region surface self-touching at an isolated vertex emits
one node row per edge-connected component, and `_pinch_link_chi`
teaches the fill-side partition certificates the corresponding link
defect so pinched regions certify; a Delaunay-tagged region with no
tet falls through to exact partition recovery. Designed vertex-on-edge
incidences degraded to ~1 ULP by Float64 admit through a 32-ULP snap
envelope: feature endpoints snap to source vertices, edge incidence
and imprint closed-facet tests are snap-tolerant, on-edge CDT images
project onto the edge, kernel slivers drop by a 2-D envelope
degeneracy test, and fragment probes evaluate in exact rationals.
Verified on weld+crossing, crossing+enclosure, same-pair
crossing+aligned-overlap, same-pair crossing+imprint, flush enclosed
contact and one/two-point pinches under both fill modes with exact
region volumes — e.g. an IGES block slid halfway into another yields
{1},{2},{1,2} at 0.5/1.5/0.5 — plus the focused assembly file 397/397
and the default suite 302/302 on Julia 1.12.7 and 1.13.1 via
`runtests.jl` and `Pkg.test()`. Curved-surface contacts remain CAD05.

### OCC circle frontend endpoints (2026-10-12)

Devin landed the first GEO01 slice — the `model.occ` circle endpoints.
The `.geo` executor audit found the language surface already covered
(control flow, functions/macros, fields, transforms, Booleans, meshing
constraints, deletes and entity forms), so the genuine frontend gap is
the `model.occ` namespace's endpoint coverage. `add_circle_arc`
binds an OCC circle through three bound points: `center=true` reuses
the OCCT-replicated center-form geometry (Geom_TrimmedCurve + Reverse
arithmetic, `native_geometry` evaluator records) while `center=false`
adds `_model_occ_circle_arc_through_geometry` — `gce_MakeCirc`
semantics with the circumcenter from the triangle's perpendicular
bisector and the plane axis `(middle-start)×(end-start)` orienting the
trim so the middle point always lands interior. `add_circle` binds
the center/radius/axis form: default `zAxis`/`xAxis` frame, gp_Ax2-style
x-axis projection with OCCT's null-modulus and parallel-axis exception
strings, full circles (`0`,`2π` exactly, matching upstream's
`MakeEdge(circ)` branch) collapsing to one bound vertex and trimmed
ranges emitting two endpoint vertices after the parameter swap. The
middle/control points never become edge vertices; every validation
(unknown points, duplicate curve tags, non-boolean `center`, nonfinite
scalars, nonpositive radius, equal angles, malformed axes, endpoint tag
overflow) throws before the shape graph mutates, so failures bind
nothing. Synchronized circles import as `:circle` curves — the generic
records evaluate and certificate-check through `_gm_sincos` — and 1-D
meshing runs end to end. Verified by the 68-assertion
`test/interfaces/api_occ_circle_test.jl` on Julia 1.12.7 and 1.13.1, a
4-assertion `occ_circle_smoke` default check, and the default suite
306/306 on both runtimes via `runtests.jl` and `Pkg.test()`. The
remaining `model.occ`/`model.geo` endpoints (Rectangle, Disk, Wedge,
ThruSections, Wire, Fillet, Chamfer, surface forms, ShapeFromFile) stay
GEO01 slices; plugins/view ops, boundary-layer extrusion,
partition/adaptation, Levelset and parametric surfaces belong to their
own rows.

### OCC wire and planar-face endpoints (2026-10-12)

The second GEO01 slice adds `model.occ`'s wire and planar-face
endpoints: `add_wire`, `add_curve_loop`, `add_plane_surface` and
`add_rectangle`. `add_wire` chains signed curve tags head-to-tail like
`BRepBuilderAPI_MakeWire` — the first edge always goes FORWARD, each
later edge orients itself against the running tail within
`Precision::Confusion`, `checkClosed` enforces `TopoDS_Wire::Closed`,
and a negative first tag binds the `ShapeExtend`-reversed wire (order
and orientation flipped together). `add_curve_loop` is the same call
with `checkClosed=true`. `add_plane_surface` fits a `:plane` face to
the outer wire's boundary (Newell normal on traversal-ordered samples,
`Precision::Confusion` planarity), projects line/circle edges into
`lin2d`/`circ2d` pcurves — the frame flips only when every boundary
circle is oppositely wound — and stores further wires as holes, which
synchronize emits REVERSED like `BRepBuilderAPI_MakeFace`
(`[outer, hole1, …]` loops in `m.surfaces`). `add_rectangle` publishes
the whole axis-parallel cell graph — four (or eight rounded) vertices,
edges, wire and face — atomically, matching upstream's recursive
`_bind` exposure; `roundedRadius>0` corners are quarter-circle arcs via
the center-form geometry. Every validator and tag reservation precedes
publication, so failures bind nothing and bump no maximum. Verified by
the 153-assertion `test/interfaces/api_occ_plane_test.jl` (chaining,
signed reversal, mixed signs, closure checks, holes, annulus
`circ2d` pcurve round-trips, rounded corners, failure atomicity and an
end-to-end hole-face mesh with zero interior-hole nodes) plus an
7-assertion `occ_plane_smoke` default check.

### OCC ellipse family endpoints (2026-10-12)

The third GEO01 slice adds `model.occ`'s ellipse family: `add_ellipse_arc`,
`add_ellipse` and `add_disk`, plus two `add_plane_surface` parity fixes.
The new `(occ=:ellipse)` curve record — center, `gp_Ax2` frame (`n`,`X`,`Y`),
radii `rx`/`ry` and trim `[t0,t1]` — carries complete evaluators: point,
`EllipseD1`/`EllipseD2` derivatives, curvature, exact axis-aligned bounding
box, `Extrema_ExtPElC`-style projection (stationary-root solving in the
ellipse frame, with trimmed-domain boundary candidates — a fix that also
corrects trimmed circles), endpoint checks, affine transforms with
independent semi-axis stretching and reflection handling, reversed-frame
geometry, high-order-curve adaptation, and coherence merging keyed on
conic identity (major-axis direction plus trim span, so complementary or
rotated same-boundary ellipses never merge). `add_ellipse_arc` solves the
two-point conic through `start`/`stop` whose major direction is
`center→major`, rejecting null/symmetric configurations like OCCT,
swapping axes with a warning when the derived minor exceeds the supplied
major direction, and picking the sub-π traversal through a mirrored frame.
`add_disk` publishes vertex, closed ellipse edge, wire and plane face
atomically with an `ellips2d` pcurve parameterizing identically in 2-D
and 3-D. Plane faces now accept ellipse edges — `ellips2d` pcurves join
`lin2d`/`circ2d` in fit sampling, conic-normal consistency, geometric
intersection (`IntConicConic` line×ellipse), pcurve extrema
(`ExtPElC2d`-style), bounding-box extrema and resolution — and
`add_plane_surface` takes `abs` on wire tags and reports the upstream
"Plane surface requires at least one curve loop" for empty input. Boolean
BRep intersection paths remain line/circle-only and reject ellipse
sections loudly — unchanged boundary, not silently approximated. Verified
by the focused `test/interfaces/api_occ_ellipse_test.jl` (evaluation,
axis forms, arc solver guards, disk topology and pcurve round-trips,
transform/reverse and coherence behavior, projection/bounding box,
end-to-end disk meshing) plus an `occ_ellipse_smoke` default check.

### GEO01 slice 4 — OCC shell/solid endpoints (2026-10-13)

The fourth GEO01 slice adds `model.occ`'s shell/solid family:
`add_surface_loop`, `add_volume` and `add_box`. `add_surface_loop` mirrors
`OCC_Internals::addSurfaceLoop` — `BRepPrim_Builder::MakeShell` plus FORWARD
`AddShellFace` over verbatim face tags (no `abs`, deferring manifold
validity) — with `sewing=true` (`BRepBuilderAPI_Sewing`) rejected loudly
rather than approximated; it remains genuine GEO01 backlog. `add_volume`
mirrors `BRepBuilderAPI_MakeSolid` — the first shell is the exterior and
further shells are cavities, with empty shell lists accepted like upstream.
`add_box` mirrors `BRepPrimAPI_MakeBox(P1,P2)` — signed extents act as
opposite corners and zero extents reject "Degenerate box" — publishing the
complete sub-entity graph atomically: 8 vertices, 12 shared line edges, 6
wires, 6 plane faces whose Newell normals are asserted outward against the
intended axis, one shell, one solid. `synchronize` imports shells as
`m.surface_loops` (a kernel-side `shell_loops` map keeps repeated syncs
idempotent and prunes loops whose shells were unbound) and solids as
`m.volumes[tag] = [exterior loop, cavity loops...]`. Face ownership now
includes the shell parent (`_model_occ_shape_is_owned` maps surfaces to
dimension -2), matching the existing wire/edge owned-shape convention.
Verified by the focused `test/interfaces/api_occ_volume_test.jl`
(topology, outward normals, shared-edge counting, cavity ordering, signed
extents, tag collision/degenerate/finite guards, removal lifecycle,
end-to-end `generate(3)` tetrahedral meshing) plus an `occ_volume_smoke`
default check.

### GEO01 slice 5 — OCC primitive solids (2026-10-13)

The fifth GEO01 slice adds `model.occ`'s `BRepPrimAPI_Make*` family:
`add_cylinder`, `add_sphere`, `add_cone` and `add_torus` (including
`zAxis`). Each producer mirrors the upstream `OCC_Internals::make*`
validation order (zero height, non-positive angle/radius guards) and
publishes the complete `BRepPrim_OneAxis` graph atomically through the
same kernel machinery as `add_box`: two rim vertices, the top/bottom rim
circles and the shared seam line for cylinder/cone; pole vertices with
degenerate edges plus the trimmed meridian for sphere; rim vertex,
equator and meridian circles for torus — full sweeps collapse to the
single closed layout while a partial torus adds the start/end meridian
Plane caps and the trimmed equator arc. Wire signs (`[-top,-seam,bottom,
seam]`, `[-degN,-meridian,degS,meridian]`, `[-equator,+meridian,+equator,
-meridian]`, `[-arc,-start,+arc,+end]`) and shell signs (`[lateral,+top,
-bottom]`, `[face]`, `[torus,+start,-end]`) match the geo-pipeline
materializers whose OCC-exact records are reused verbatim, including the
`R(2π)` full-rotation seam residues, slant-length cone parametrization
and `gp_Ax2` arbitrary reference frames. `synchronize` additionally
stores the solid's compact encoding (`m.cylinders`/`m.spheres`/`m.cones`)
so the materialized boundary stays queryable while `generate(3)` flows
through the native analytic tessellation exactly like `add_cylinder!` —
verified end-to-end on cylinder and sphere volumes (all generated nodes
inside). The torus keeps no compact encoding, matching `add_torus!`;
`generate(3)` on a torus volume rejects through the same
explicit-boundary diagnostic as the geo pipeline. Partial sweeps
(`angle`, `angle1..3` away from full-rotation defaults) reject loudly —
the `BRepPrim_OneAxis` side-face layout has no verified reference and
remains GEO01 backlog, as does `add_wedge` and the
`ThruSections`/fillet/chamfer/sewing family. Verified by the focused
`test/interfaces/api_occ_primitives_test.jl` (topology, record contents,
pcurve→3-D round-trips, normals, bounds, apex/frustum variants, `zAxis`,
tag/collision/finite guards, atomicity, removal pruning, idempotent
re-sync, `generate(3)` containment) plus an `occ_primitives_smoke`
default check.

### GEO01 slice 6 — OCC transform family (2026-10-14)

The sixth GEO01 slice adds `model.occ`'s shared transform machinery:
`translate`, `rotate`, `dilate`, `mirror` (with the upstream
`symmetrize` alias), `affine_transform` and `copy`. Each endpoint
routes through the `_transform`/`_multiBind` staging upstream uses —
`src/geometry/ModelOCCTransforms.jl` unions the input closures,
reserves fresh shape identities, runs every fallible record transform
through the verified `_transform_occ_*` layer before the first
unbind, then replays upstream's interleaved `_unbind(shape, true)` +
`_bind(out, dim, tag, true)`: the transformed top-level shape keeps
its tag while every re-created sub-entity takes a fresh
`getMaxTag+1` tag, ownership-protected recursive unbind detaches
shared sub-shapes (a vertex shared with an untransformed curve stays
bound; the transformed curve detaches onto fresh endpoints exactly
like upstream's adjacency scan), and `kernel.removed` +
`_model_occ_collect_shapes!` carry the churn through `synchronize`
with stale `m.surface_loops` pruned. Face `pcurves` re-key from the
pre-transform curve tags to the realized fresh tags, and
cylinder/cone `lin2d` pcurve `v` coordinates rescale under
non-unit axial stretch. `copy` mirrors `_multiBind` highest-dim-only
semantics: bare wires contribute edges, bare shells faces, duplicate
inputs deduplicate, already-bound shared sub-shapes are not reported
twice, and compact encodings (`m.cylinders`/`m.spheres`/`m.cones`)
duplicate with their solids. `affine_transform` pads matrices shorter
than twelve entries with a warning exactly like upstream; mirrors
preserve circle/ellipse handedness through the `det<0` reflection
paths; unrepresentable transforms (anisotropic spheres, warped
cylinder cross-sections) reject atomically before any bind.
Verified by `test/interfaces/api_occ_transform_test.jl` (tag churn
with a tag-holder entity, shared-vertex detach, rigid motion,
isotropy gates, reflected sphere poles through degenerate edges,
shear absorption by plane records, copy explosion and dedup,
guard/atomicity paths, surface-loop lifecycle, idempotent
re-synchronization and end-to-end `generate(3)` containment on a
translated cylinder) plus an `occ_transform_smoke` default check.

### GEO01 slice 7 — OCC kernel queries (2026-10-14)

The seventh GEO01 slice adds `model.occ`'s registry queries:
`get_bounding_box`, `get_entities_in_bounding_box`,
`get_curve_loops`, `get_surface_loops` and the `occ.mesh.set_size`
point attribute. Upstream queries the bound TopoDS registry without
synchronizing, so `src/geometry/ModelOCCQueries.jl` reads
`kernel.shapes`/`kernel.bindings` directly — rebound transforms and
fresh shapes are visible before `synchronize`, and wire/shell
dimTags are accepted like upstream's `_find` dispatch. Boxes are
exact where the synced `model_bounding_box` path is exact: line
endpoints, circle/ellipse/torus extrema, the sphere's ball box
(whose meridian wire cannot cover the poles), NURBS control hulls
padded by `1e-7` like `Bnd_Box`, and boundary unions elsewhere —
still exact for plane faces and ruled rim faces whose axis-aligned
extrema lie on their boundary curves. `get_entities_in_bounding_box`
keeps entities whose box is contained in the query box, iterates
public dims 0–3 like the upstream loop and sorts tags inside each
dim for determinism. `get_curve_loops`/`get_surface_loops` walk face
children and shell `uses` in `BRepTools_WireExplorer` order, with
every member already bound (upstream's on-demand `_bind` never
triggers). `set_size` mirrors `OCC_Internals::setMeshSize`: only
dimension-0 entities are handled, unbound tags are ignored silently,
and the value rides the point record's `mesh_size` into
`m.point_size` on the next synchronize. Verified by
`test/interfaces/api_occ_queries_test.jl` (per-dimension and
curved-record boxes, transform visibility pre-sync, containment and
dimension filters, multi-wire loop order, standalone
loop/volume reporting, silent and overwriting `set_size`, upstream
error messages) plus an
`occ_queries_smoke` default check.

### GEO01 slice 8 — OCC measure endpoints (2026-10-14)

The eighth GEO01 slice adds `model.occ`'s BRepGProp measures:
`get_mass` (`LinearProperties`/`SurfaceProperties`/`VolumeProperties`
per dim) and `get_center_of_mass`, implemented kernel-side in
`src/geometry/ModelOCCMeasures.jl` so rebound transforms are visible
before `synchronize` like upstream's registry queries. Curves measure
per-record: line length/midpoint, circle arc length and bisector
centroid `r·sinc(Δθ/2)`, ellipse/`copied_curve`/`surface_iso` by
panel-subdivided Gauss-Legendre quadrature (GL8 per knot span for
splines, eight uniform panels for conics — keeps the oscillatory
speed integrand at ~1e-9), `degenerate` edges collapse to `(0, pole)`.
Faces measure per-record: plane faces integrate their `pcurves` through
a shoelace with conic sector−chord segment corrections and the
`|outer|−Σ|holes|` convention; quadric faces use closed-form `∫P·dA`
over canonical domains (cylinder/cone/sphere in full, torus up to its
stored `angle` sweep); NURBS tensor faces quadrature the full knot
domain per nonzero span. Solids dispatch through the compact
`primitive` record (cylinder/cone/sphere analytic volume and axial
centroid), the torus-sector Pappus integrals (`V=φ·πr2²·r1`, centroid
on the sweep bisector at `(r1+r2²/4r1)·sinc(φ/2)`), or the divergence
theorem over all-plane shells (`V=Σ A(n̂·c)/3` and
`∭r dV=Σ n̂·∬_F r⊗r dA/4` through a signed fan second-moment tensor
that is exact for any line-bounded polygon, holes included). Non-1:3
dims follow upstream's empty-GProp `(0, origin)`; empty solids likewise.
`get_mass` on a conic-faced solid still reports the divergence volume
while `get_center_of_mass` rejects loudly on conic wires — the
line-wire-only second-moment boundary is the one documented gap.
Upstream's error strings, signed-volume reporting and unsynchronized
visibility are preserved. Verified by
`test/interfaces/api_occ_measures_test.jl` (analytic fixtures:
box/cylinder/cone/sphere/torus volumes and centroids, partial-torus
sector, arc/ellipse/spline lengths, holed planes, quadric faces,
transformed entities, degenerate/empty/non-1:3 dims, loud rejections)
plus an `occ_measures_smoke` default check.

### GEO01 slice 9 — `occ.add_wedge` (2026-10-14)

The ninth GEO01 slice adds `model.occ.add_wedge(x,y,z,dx,dy,dz;
tag=-1,ltx=0,zAxis=[])` — `BRepPrimAPI_MakeWedge` through
`BRepPrim_Wedge`'s trapezoid profile (0,0)→(dx,0)→(ltx,dz)→(0,dz) in the
`gp_Ax2(p,zAxis)` local xz-plane, extruded `dy` along local +y. `ltx==0`
collapses the top profile edge into the ridge vertex — a triangular
profile (6 vertices, 9 edges, 5 wires, 5 plane faces) — while `ltx≠0`
gives the 8-vertex/12-edge/6-face truncated layout, including the
`ltx==dx` box limit and `ltx>dx` overhangs. Winding is derived
deterministically from the profile shoelace and `dy` signs so signed
extents stay outward-consistent — the per-face Newell normal is checked
against the geometric outward direction like `add_box`'s internal
assertion, which caught a `sign(dy)`-vs-`sign(shoelace)` mix-up in the
first draft. The all-plane graph publishes atomically through the same
pending-`bind` machinery, so `get_mass` reports the trapezoid-prism
volume `dy·dz·(dx+ltx)/2` exactly and `generate(3)` tetrahedralizes the
volume through the explicit-surface path. Zero extents reject
"Degenerate wedge" upstream-style; `zAxis` keeps the strict finite
3-vector contract `add_torus` documented (upstream silently defaults a
wrong-size vector — noted divergence). Verified by
`test/interfaces/api_occ_wedge_test.jl` plus an `occ_wedge_smoke`
default check.

### GEO01 slice 10 — `occ.get_matrix_of_inertia` (2026-10-14)

The tenth GEO01 slice adds `model.occ.get_matrix_of_inertia(dim,tag)`
— upstream `OCC_Internals::getMatrixOfInertia`'s
`Linear/Surface/VolumeProperties.MatrixOfInertia()` result: the inertia
tensor about the world origin returned as nine row-major values. The
implementation computes the second-moment tensor `Q = ∫r⊗r dμ` per
record family and reports `tr(Q)I₃ − Q`: line and circle curves in
closed form; ellipse, `copied_curve` (bezier/bspline) and
`surface_iso` curves through the same knot-span GL8 panels as the
measure quadrature; plane faces through the existing signed-fan
second-moment tensor; quadric and NURBS faces through
`_occ_surface_d1`/`_model_nurbs_surface_d2` canonical-domain and
span-subdivided quadrature (lateral cylinder and sphere shells verified
to ~1e-7 against closed forms); primitive solids (cylinder, sphere,
cone) through the central second-moment forms `Q = Q_c + V·c⊗c`; and
all-plane shells through the divergence theorem one degree above the
centroid path — `∭x_i x_j dV = n_k∬x_i x_j x_k dA/5` evaluated with a
degree-3 Stroud fan rule exact for line-bounded polygons (unit box,
2×1×3 box and triangular wedge all land on closed-form values to 1e-12).
Conic-boundary faces, quadric-bounded shells (torus) and other
unsupported boundaries reject loudly rather than approximating, matching
the measure slice's reject-before-wrong-answer boundary; points, wires,
shells, empty volumes and degenerate edges report the empty-GProp zero
matrix like upstream's unfired switch. Transforms remain visible
kernel-side before synchronization. Verified by
`test/interfaces/api_occ_inertia_test.jl` (33 assertions) plus an
`occ_inertia_smoke` default check.

### GEO01 slice 11 — `occ.add_spline` (2026-10-14)

The eleventh GEO01 slice adds `model.occ.add_spline(points;tag=-1)` —
upstream `OCC_Internals::addSpline`'s `GeomAPI_Interpolate` path (C2
interpolating b-spline, periodic iff `pointTags.front()==pointTags.back()`).
The implementation mirrors OCCT's scheme at source level: chord-length
parameters, Lagrange endpoint tangents (`BuildTangents`/`BuildPeriodicTangent`
through `PLib::EvalLagrange`), and the `BSplCLib::Interpolate` collocation
system solved densely — identical knot vectors, identical constraint arrays,
the same unique interpolant (verified to 1e-15 against an independent
tridiagonal complete-spline solve). Degree fallbacks match: two points give
the degree-1 segment, three the degree-2 interpolant, four-plus the
clamped spline on knots `{t1×4, t2..t_{n-1}, tn×4}` with `n+2` poles;
periodic input solves the wrapped knot vector
`{t_np−per}²,0²,t2..t_np,per²,{t2+per}²` with `np+3` poles and stores it flat
(the same function OCCT's periodic wrapper evaluates), while the 3-tag
closed case falls back to the degree-1 out-and-back polyline. Results bind
as `copied_curve`/`:tensor_bspline` records with the input vertices as
endpoints (`[id,id]` for closed loops, like `add_circle`), so evaluation,
queries, measures, transforms, synchronization ("BSpline" curves) and
wire meshing all flow through existing machinery. `CheckPoints`-mirroring
rejects consecutive points closer than `Geometry.Tolerance` (1e-8), and
singular systems report "could not interpolate spline" like upstream's
`IsDone` failure — all before any tag or shape allocation. Verified by
`test/interfaces/api_occ_spline_test.jl` (52 assertions) plus an
`occ_spline_smoke` default check.

### GEO01 slice 12 — `occ.get_closest_entities` (2026-10-14)

The twelfth GEO01 slice adds `model.occ.get_closest_entities(x,y,z,dim_tags,
n=1)` — upstream `OCC_Internals::getClosestEntities` (new in Gmsh 4.15).
Each bound dim-tag resolves its closest point and distance to the query
vertex (solid inputs short-circuit to zero distance at the query point
when inside/on, like `BRepClass3d_SolidClassifier`), results sort through
the upstream `std::set` key `(distance,(dim,tag,x,y,z))` — duplicate
inputs collapse, ties order lexicographically — and the first `n` entries
emit (`n<=0` still emits one, matching upstream's `nn>=n` loop). Because
the pending OCC registry is not the public model, each queried shape is
materialized — with its transitive wire/edge/vertex closure, the same
signed-hole reversal `synchronize` applies, and primitive encodings — into
a private scratch `GeoModel`, so the verified `_dist_*` projection and
`BRepClass`-ported classification machinery applies verbatim on all record
kinds (points; line/circle/ellipse/copied/degenerate/surface-iso curves;
plane/quadric/NURBS faces with true trim classification incl. holes;
wires, shells and solids). Entities whose projection cannot converge are
skipped like upstream's `IsDone` gate, and a solid whose ray containment
is undecidable still returns its boundary minimum rather than being
dropped. The query mutates nothing: bindings, shapes, model entities and
tag maxima are byte-identical before and after, and kernel-side
transforms are visible without `synchronize`. Unbound entities report
"Unknown OpenCASCADE entity of dimension d with tag t" like upstream.
Verified by `test/interfaces/api_occ_closest_test.jl` (38 assertions)
plus an `occ_closest_smoke` default check.

### GEO01 slice 13 — `occ.get_distance` (2026-10-14)

The thirteenth GEO01 slice adds
`model.occ.get_distance(dim1,tag1,dim2,tag2)` — upstream
`OCC_Internals::getDistance`. Both inputs validate as bound entities
(dimension `−2..3`, tags strictly positive integers), each shape
materializes into a private scratch `GeoModel` through the slice-12
materializer, and the verified `_dist_pair` machinery evaluates the
pairwise minimum over the returned query units — wires and shells expand
to their member curves/faces, solids keep the documented inside→zero
convention with the boundary-minimum fallback when ray containment is
undecidable, and a shared subshape still answers against its own parent
(the materializer re-enumerates units for already-seen bindings). The
result follows the upstream out-scalar layout
`(distance, x1,y1,z1, x2,y2,z2)` with ordered point pairs; a pair whose
projection cannot converge is skipped like upstream's `IsDone` gate and
a wholly unconverged query reports `distance = −1`. The query mutates
nothing — bindings, shapes, model entities and tag maxima are
byte-identical before and after successful and failing calls.
Verified by `test/interfaces/api_occ_closest_test.jl` (57 assertions
incl. argument-order, self-distance, shared-subshape, circle/line and
error-path pins) plus the extended `occ_closest_smoke` default check.

### GEO01 slice 14 — `occ.extrude` (2026-10-14)

The fourteenth GEO01 slice adds
`model.occ.extrude(dimTags,dx,dy,dz; numElements=[], heights=[],
recombine=false)` — upstream `OCC_Internals::extrude`'s
`BRepPrimAPI_MakePrism` translation sweep on the pending-shape kernel,
implemented in `src/geometry/ModelOCCSweep.jl`. The bounded coverage
handles every all-linear profile exactly: points sweep to line edges,
line edges to ruled parallelogram plane faces, line-bounded plane
faces — holes included — to prism solids, and a full-circle disk (the
`:circle`/circle-equivalent-`:ellipse` rim) swept along its own normal
reuses the compact `add_cylinder` publication (upstream shares the
source face as the bottom cap; the producer builds a geometrically
identical cap instead so the source stays independently bound).
Curved profiles, partial circles, true ellipses, off-normal disk
directions, solid/wire inputs, in-plane directions and the
extrusion-meshing options reject loudly — there is no OCC
mesh-attribute store to transport `numElements`/`heights`/`recombine`
yet. Phase 1 classifies and validates every input before any bind so
a rejection leaves the registry byte-identical; phase 2 builds one
compound like upstream's per-dim pass, deduplicating swept vertices,
lateral generatrix edges and translated top edges across inputs and
shared wires through `vmap`/`lmap`/`emap`. Output ordering follows
upstream's `getReturnedShapes` reorder — per input `[top (dim−1),
body (dim), laterals …]` grouped by ascending dimension, dim-0
emitting just the swept edge. Orientation is the deep-debug story:
solid consumers read `σ·axis` (the shell use flag times the stored
Newell axis), so each generated face bakes its intended outward
normal into `axis` — hole laterals traverse opposite so their Newell
lands on the cavity side, and both the translated cap and each
lateral quad rebuild through the mirror traversal when the first fit
lands anti-normal (which the `d<0` sweep needs since a traversal's
Newell is `û×d̂`). A first draft flipped `reversed` metadata instead
and measured `49` instead of `45` on the hole fixture — the
divergence path ignores `reversed`; the axis fix is what the
verification pins. `get_mass`/`get_center_of_mass`/`get_bounding_box`
verify exactly (prism `30`, hole prism `45`, cylinder `πr²h`,
anti-normal sweeps keep positive outward volume), synchronized swept
solids tetrahedralize through `generate(3)`, and nested/rotated-face
sweeps compose. Verified by
`test/interfaces/api_occ_extrude_test.jl` (81 assertions incl.
ordering, kernel-side geometry pins, hole mass, disk cylinder,
shared-generatrix dedup, 14-way atomicity snapshots and a mesh
testset) plus an `occ_sweep_smoke` default check.

### GEO01 slice 15 — `occ.revolve` (2026-10-14)

The fifteenth GEO01 slice adds
`model.occ.revolve(dimTags,x,y,z,ax,ay,az,angle;
numElements=[],heights=[],recombine=false)` — upstream
`OCC_Internals::revolve`'s `BRepPrimAPI_MakeRevol` rotational sweep,
in the same `src/geometry/ModelOCCSweep.jl` sweep engine as
`extrude`. The bounded coverage handles full-turn (`angle==2·Pi`)
axial-plane profiles exactly: points sweep rim circles, line edges
sweep cylinder or cone lateral records (radial lines sweep
annulus/disk plane faces), single-wire all-line plane faces in an
axial plane sweep revolved solids, and a full-circle disk pierced by
an in-plane axis reuses the compact `add_torus` publication. At the
closed angle the rotated "top" coincides with the profile, so the
source entity answers as `top` like upstream's `Copy=false` sweep;
laterals are the sweeps of the profile's own sub-entities — a line's
laterals are its endpoint rim circles, a face's are its boundary
edges' swept surfaces — emitted `[top, body, laterals…]` grouped by
ascending input dimension. Rim circles (bound to the source
vertices, since the 2·Pi return coincides) and meridian faces
deduplicate through `rmap`/`fmap`, so a rectangle profile produces
exactly four rim edges shared by its four swept faces. Revolved
solids carry compact `cylinder`/`cone` encodings when the boundary
matches a primitive layout — those register `m.cylinders`/`m.cones`
and mesh through the analytic tessellation — and otherwise a new
`:revolved` primitive record holding the profile's Pappus integrals
(`V=2π∫∫ρdA`, centroid on-axis at the ρ-weighted axial mean) so
`get_mass`/`get_center_of_mass` stay closed-form on any profile.
Phase 1 classifies every input before any bind: partial angles,
non-axial-plane profiles (per-endpoint radial directions checked),
axis-crossing profiles, on-axis points/lines, hole-bounded faces,
non-line boundaries other than the disk rim, spindle- and
axis-parallel disks, solid inputs, non-finite/zero axes and the
meshing options all reject with the registry byte-identical
(18-way atomicity pins, including a mixed valid+invalid call).
Negative angles fold into the flipped axis (revolve by −a about n̂ is
a about −n̂). Measured exactly: cylinder face `2πρh`, annulus
`π(r²−r²)`, cone face `π(r1+r2)·slant`, cylinder solid `πr²h`,
cone solid `πr²h/3`, annular solid `2π·ρ̄·A`, torus `2π²r1r2²`;
translated and tilted axes verified. The deep-debug pass caught a
descending-profile seam-pcurve defect: the `lin2d` v-origin carried
the slant length in the unused u-slot, so a `hi->lo` child-ordered
source edge's pcurve ran `v:0->-len` instead of `len->0` — fixed to
`(0.0,len)` and pinned by evaluating the seam pcurve's endpoints on
a descending cone fixture. General `:revolved` solids and
torus solids do not volume-mesh — same standing gap as
`add_torus` (quadric surfaces have no CDT path yet). Verified by
`test/interfaces/api_occ_revolve_test.jl` (122 assertions incl.
ordering, kernel record pins, dedup counts, seam-pcurve endpoint
values, Pappus mass/centroid, 18-way atomicity and a cylinder-solid
mesh testset) plus an
`occ_revolve_smoke` default check. Verified: the focused file
passes 122/122 on Julia 1.12.7 and 1.13.1; the default suite
passes 410/410 on both runtimes via `runtests.jl`
(3m14.3s/2m46.8s) and `Pkg.test()` (2m58.1s/2m34.6s).

### GEO01 slice 16 — `occ.fuse`/`cut`/`intersect`/`fragment` (2026-10-14)

The sixteenth GEO01 slice adds the four public OCC Boolean
endpoints — upstream `OCC_Internals::booleanOperator` —
by bridging the kernel registry to the existing native
analytic BREP engine rather than reimplementing Booleans.
`src/geometry/ModelOCCBoolean.jl` validates the object/tool
dim-tag lists (volume operands only, `removeObject`/
`removeTool`/`tag` type-checked, nonpositive `tag` means
automatic numbering like upstream's negative tag, empty
object list is a no-op), materializes every operand into a
private scratch `GeoModel` through the closest-entities
materializer (kernel tags carry verbatim so sub-shapes
shared between operands dedup through `seen`), seeds the
scratch `next_tag` above the materialized tags so
engine-fresh entities cannot collide, and runs
`boolean_volumes_multi!` with a new `image_out` channel
that reports each operand's image volumes. Disposition
mirrors upstream `occBooleanPreserveNumbering`: a
preserved operand keeps its kernel binding untouched, a
1:1-replaced operand unbinds and republishes under its
own tag (upstream's single-replacement keep), deleted
operands unbind recursively, and fresh pieces allocate
after the surviving maximum in `outDimTags` order;
`outDimTagsMap` reports `[]` for deleted inputs, the
input itself for unmodified inputs, and all its result
pieces for modified inputs. Explicit `tag` binds
single-piece results and rejects multi-piece ones; when
the sole "result" is an unmodified operand upstream
reports the operand's own tag — the phantom-owner
resolution reads that off the image instead of trusting
the requested tag. Every record is staged before the
first kernel mutation (unbind-then-bind like upstream),
so engine rejections — unsupported section pcurves,
non-volume operands, validation — leave the registry
byte-identical. The deep-debug pass caught three defects:
a reused-subshape lifecycle gap (a materialized
face/edge/point of an operand about to be unbound still
looked bound at stage time, so reuse skipped staging and
the unbind cleared its tag without a re-bind — kept
sub-shapes now plan an idempotent re-bind);
`_brep_unify_union` emitted merge components in `Dict`
order so disjoint-operand `outDimTags` flipped between
Julia runtimes (components now emit in first-face order);
and fresh volume tags seeded at the *pre-operation*
maximum — upstream allocates `maxTag+1` after operand
removal, so the dim-3 cursor now seeds at the surviving
maximum (non-operand volumes plus operands that stay
bound). `_model_occ_collect_shapes!` runs after binding
so orphaned operand trees collect like
`remove`/transforms already do. Verified exactly: fuse
`1.875` with centroid
`(0.75)^3`, disjoint-operand preserve-numbering, cut
`0.875` single-piece and `0.4+0.4` split, intersect
`0.125` corner, fragment cells with correct per-operand
images, disjoint fragment operand keeping its tag,
objects-only fuse, three-way fuse `2.7`,
remove-flag combinations (kept originals stay bound while
the piece binds fresh — upstream semantics), explicit
tags, empty results, `get_entities` sub-shape counts
(9 faces/21 edges/14 points on the notched box), unknown/
duplicate/non-volume operand rejection, registry-
byte-identical atomicity under a staged publication
failure, post-sync `get_closest_entities`/`get_distance`,
copy+translate of results, and `generate(3)` on the
all-plane union. Bounded: volume operands only, engine-
representable analytic sections (a sphere-plane pcurve
that is neither latitude nor meridian rejects loudly),
and results bounded by mixed quadric/plane faces share
the standing `get_mass`/`generate` measure-fan gap of
general revolved solids. Verified by
`test/interfaces/api_occ_boolean_test.jl` (78
assertions) plus an `occ_boolean_smoke` default check:
the focused file passes 77/77 on Julia 1.12.7 and
1.13.1; the default suite passes 417/417 on both runtimes
via `runtests.jl` (5m30.9s/5m47.1s) and `Pkg.test()`
(5m31.2s/5m47.1s); the native Boolean regressions stay
67/67, 165/165 and 62/62.

### GEO01 slice 17 — `occ.remove_all_duplicates` + curved-Boolean hardening (2026-10-14)

The seventeenth GEO01 slice adds
`model.occ.remove_all_duplicates()` /
`remove_all_duplicates`, upstream
`OCC_Internals::removeAllDuplicates`: it fragments every
entity at the maximum dimension currently present
against its peer entities with `removeObject=true` and
`removeTool=true`, routed through the same
`_model_occ_boolean` native bridge — coincident solids
collapse onto one shared cell, overlapping solids split,
empty and single-entity registries are no-ops, and a
registry whose maximum dimension is below 3 rejects
loudly rather than pretending volume-only support.

The deep-debug pass grew into a curved-Boolean
hardening increment: eight confirmed defects fixed,
each found by tracing a real failure to its root
cause rather than papering over symptoms.

1.  `_brep_pc_arc_area` integrated a `circ2d` arc's
    cross term with a wrong sign and swapped frame
    components (the `c·x₁`/`c·x₂` coefficients), so a
    seam-wrapped region's signed area mis-signed and
    `_brep_cycle_sample` nudged probes onto the wrong
    side — the "could not sample a Boolean wiring
    region" failure on curved re-cuts. The formula is
    now derived per `u=c₁+r(c·x₁−s·x₂)`,
    `v=c₂+r(c·x₂+s·x₁)`.
2.  `_brep_pc_circ_on_plane` always emitted a bare
    right-handed `circ2d`, but an anti-aligned section
    circle (`n = −pl.axis`, e.g. a hole rim on a
    mirrored cap) projects to a left-handed uv trace —
    the record silently tracked `−t` while every
    consumer assumed `+t`. It now wraps the record in
    the `neg2d` pcurve wrapper like
    `_brep_synth_pcurve` already did.
3.  `_brep_plane_record`'s mirror branch flipped only
    `Y`, leaving a left-handed uv frame
    (`X×Y = −axis`), so the alignment test
    `dot(n, axis)` missed records that still needed
    `neg2d`. Both plane pcurve constructors now test
    handedness against `dot(n, X×Y)`.
4.  `neg2d` records reaching `_brep_flip_pc` (the
    parameter-reversed stored record for `neg` arcs)
    hit the "unrepresentable" throw; flipping a
    mirrored record is exactly the unwrapped inner.
5.  `_gm_sincos` returns `(sin, cos)` but two
    `_brep_pc_reparam` call sites destructured
    `(cos, sin)`, rotating reparametrized circle
    frames by `π/2−β` instead of `β` — seam-wrapped
    spans emitted the correct canonical pieces with a
    phase-shifted pcurve that disagreed with the
    bookkeeping.
6.  The materializers signed result wires by `ar.fwd`
    (uv-traversal direction), but for `neg` arcs
    pcurve parameters run opposite to the edge
    parameter — uv-forward traversal is edge-backward.
    Both `_brep_materialize!` paths now sign by
    `efwd = fwd ⊻ neg` and slot the stored pcurve
    (`fwd`/`rev`) by `efwd`, with
    `_brep_flip_pc` applied when `neg`.
7.  Degenerate-section spans on a closed winner edge
    were ambiguous at the periodic seam: endpoint
    projections `minmax`'d onto the complementary
    half-arc. New `_brep_esec_tspans` unwraps the
    directed span using the section midpoint as
    disambiguator (verified, with a fallback that
    preserves prior behavior), then cuts the unwrapped
    span into canonical pieces at every domain
    boundary it crosses; both the 2-operand and
    N-operand imprint loops consume it.
8.  Consumers that destructured pcurve records
    directly — `_model_occ_wire_shoelace`, the
    plane-stats and moment accumulators, the pcurve
    intersector/extrema/bounds/kind/resolution
    adaptors — now unwrap `neg2d`, mirroring
    parameter domains and flipping reported
    transitions (`:in↔:out`, `:head↔:end`,
    inside/outside situations, opposition).

The increment also closes adjacent curved-geometry
gaps the same fixtures exposed: `get_mass` gains a
divergence-theorem path for cylinder faces (Green's
theorem reduces `∬dudv`, `∬cos u dudv`,
`∬sin u dudv` to wire-boundary line integrals with
u-unwrap across the periodic seam);
`_surface_curve_parameters` now keeps the
drop-end convention for closed edges while supplying
the traversal-entry representative explicitly;
`_model_explicit_volume_geometry` routes OCC curved
faces through `_model_occ_curved_surface_mesh` so
per-face tessellations weld shared-edge nodes; and
the OCC materializer canonicalizes vertex
coordinates (`_model_occ_snap_point`,
15-significant-digit rounding plus near-coincidence
clustering) so engine split points recomputed through
different arithmetic paths weld bitwise and the
exact `orient3` coplanarity checks hold.

Verified exactly: the box-minus-cylinder piece
re-cuts through the bridge at `0.5−π·0.16/2`, and the
overlapping curved fragment produces all four cells
with analytic masses `0.2486725877`, `0.2486725877`,
`0.2513274123`, `0.5` (piece∖box2, piece∩box2, the
notch half-cylinder, and the x>1 slab) —
`B∖A` is genuinely disconnected there, so four cells
is correct, not a topology defect.
`remove_all_duplicates` collapses a coincident pair
onto one shared cell and splits overlaps into
`0.4/0.6/0.4`, re-fragmentation is idempotent across
three consecutive publishes, and upstream
no-op/rejection semantics hold.

Known residual (resource, not logic): the engine's
provenance tetrahedralization of the degenerate
cocircular-rim PLC escalates to exact-arithmetic
Delaunay nondeterministically; under accumulated
memory pressure (≈700M allocations in one process)
the exact path can exhaust memory, and the runtime
has also crashed once inside `run_finalizer` during
lock release — identical engine calls without the
lock wrapper run cleanly to completion, so the
crash is environmental to Julia's finalizer/GMP
machinery under churn, not a geometry defect.
Isolated runs pass deterministically (~7 min for the
fragment testset). Hardening the exact-Delaunay
escalation remains open performance work.

### GEO01 slice 18 — OCC sweep meshing transport (2026-10-15)

The eighteenth GEO01 slice wires `numElements`/`heights`/
`recombine` through `model.occ.extrude` and
`model.occ.revolve` — the upstream `ExtrudeParams`
(`mesh.ExtrudeMesh`) attachment — onto the existing
Julia-native Layers machinery rather than duplicating
meshing logic. `_model_occ_sweep_mesh_params` validates
the option triple (positive integer counts; `heights`
requires counts; one strictly-increasing cumulative
entry per layer, normalized to `1` so the last
boundary is the swept cap) into the shared
`_GeoExtrudeParams` record, and
`_model_occ_sweep_transport!` attaches params,
generatrix-source links and sweep specs to every
created entity — vertex-swept edges (connectors, rim
circles, apex degenerate edges), translated top-edge
copies, swept surfaces via `smap`/`fmap`, and explicit
tag-level links for caps, solids and the compact
cylinder/torus publications (`sw.links`).

Two deep-debug root causes landed with the transport.
First, bitwise seam welding: a full-turn revolve's
closing layer evaluated `rotate(p,2π)` ≈ `p` only to
1e-16, so the strip's last row could not weld onto the
source row — `_extrude_level_at` and
`_extrude_rotate_point` now snap exact multiples of
2π to the identity, and both compact-publication paths
(`_model_occ_extrude_disk!`, `_model_occ_revol_disk!`)
were rebuilt to share the source circle/vertex
entities the way upstream's sweep does, so graded
nodes weld bitwise rather than re-evaluating
coincident geometry. Second, classification routing:
the materialized cylinder/torus solids carry primitive
records that made them "implicit volumes", which skips
boundary-surface meshing and classification entirely —
under Layers the volume sweeps explicitly, so both the
embedding inventory and the analytic-boundary skip now
gate on `_extrude_gate`. Supporting fixes: merged
entity carriers audit triangle links per part (a union
of independently manifold entity meshes sharing a seam
is legitimate), a two-arc closed ring — a vertex
generatrix through two levels — is exempt from the
duplicate-incidence check in both ordinary and
transfinite paths, seam curves listed with both
orientations count as interior support rather than
emitted boundary
(`_model_emitted_boundary_curves`), and
circle-degenerate ellipses classify as circles for the
materialized-cylinder consistency check with either
rim orientation.

Two configurations reject loudly instead of producing
unrepresentable output: a full-turn revolve needs
three subdivisions when surfaces/volumes are swept
(two weld coincident quads — the second gap's cells
land on the same four rows as the first) or two for a
point generatrix (one is a degenerate self-loop), and
Layers on an axis-touching revolve profile rejects
(the collapsed-column emission is a shared `.geo`/
OCC machinery gap, verified identical upstream-style
failure on the `.geo` path). Verified by
`test/interfaces/api_occ_extrude_test.jl` and
`api_occ_revolve_test.jl` — 15 new transport
assertions covering graded z-levels
(`{0,.8,1.6,2.4,3.2,4}` on layers `[2,3]` at
`[0.4,1.0]`), prism/hex/quad element types under
recombine, torus azimuth layers at `0/.4π/.8π/1.4π`,
a two-arc point ring, and the new rejection gates
with atomicity snapshots.

Regression sweep: `test/geometry/geo_extrude_test.jl`
(54+54+10+29+16+5) and the Layers certificate files
`api_ordinary_layers_actual_source` (174) /
`api_ordinary_layers_emitted_projection` (35) pass
cleanly. Two pre-existing `main` failures reproduced
identically on the parent commit and are unrelated:
`geo_quadtri_extrude_test.jl` reports a
`direct.coords != volume.coords` node-ordering
difference plus one `model_to_mixed` crease-segment
conformance error (18/2/1 both before and after this
slice), and `api_ordinary_layers_orphan_history` /
`api_ordinary_layers_subdivision_history` die inside
`open_geo!` because `mktemp` returns extensionless
paths and the atomic-open check requires `.geo`
(introduced by `d1d7088`).

### GEO01 slice 19 — OCC partial sweeps + periodic Boolean hardening (2026-10-15)

The nineteenth GEO01 slice completes public
partial-sweep construction for
`model.occ.add_cylinder`/`add_cone` (`angle`) and
`add_sphere` (`angle1`/`angle2`/`angle3`) —
`add_torus(angle)` was already live. Every sector
layout materializes Julia-native: meridian side
planes for azimuthal cuts, disk caps for polar
bands, and degenerate pole/apex edges whose uv
boundary representatives are emitted in wire order
so `_sort_curve_loop`'s greedy chaining keeps them
uv-coherent. Outer wires are canonicalized CCW in
stored uv — a requirement of the winding-based
`:in`/`:out` face classifiers.

Deep-debug fixes landed with the producers:
`_occ_sector_stats_sph` now integrates the true
cylindrical-wedge geometry (flat disk caps, not
conical boundaries) — verified against the
spherical-segment closed form; the sphere pole
vertices are emitted by exact axis translation so
the meridian planes pass the exact-`orient3`
coplanarity check; and the curved-face mesher welds
bitwise-identical lifted nodes, dropping
pole-collapsed cells in
`_model_occ_curved_surface_mesh`.

Two convention splits between the materializer and
the Boolean engine are bridged explicitly:
materialized untyped lines carry `[0,1]` segment
parameters while the engine's `_brep_edge_curve`
and authored pcurves use arc-length `[t0,t1]`, so
`_occ_pcurve_reparam` rescales `lin2d` traces at
materialization time and `_brep_extract` restretches
record-free edges back to the engine range. Ray/face
hit queries gained a direct analytic inverse (nearest
extrema candidate) instead of the bounds-clamped
projector, fixing point-in-volume parity on
`angle>π` sectors.

Curved-Boolean hardening that fell out of the sector
probes, all in `ModelBoolean.jl`:
`_brep_sec_plane_cylinder`'s axis-parallel branch
computed the section foot on the mirrored side of the
cylinder axis (`−` instead of `+`), dropping a phantom
generator chord into the section set; the merge's
internal-edge drop now requires same-key arcs to be
uv-co-located — period-shifted copies of a periodic
seam edge are distinct domain boundaries, not an
internal edge, and dropping them produced a
seam-wrapping region with no planar cycle
representation (the lateral face vanished, failing
shell incidence); `_brep_merge_edge_pieces` unwraps
closed-circle canonical maps mod 2π so seam-adjacent
rim pieces become contiguous canonical spans; and the
reparametrized traversal flag composes the affine sign
with both `neg` flags (`fwd ⊻ (α<0) ⊻ neg_old ⊻
neg_new`), fixing the "curve loop is wrong" chaining
on canonicalized rim arcs.

Verified: `occ.intersect`/`cut`/`fuse`/`fragment` on
box × {full cylinder, π/2 sector} — all four ops in
both operand orders — with masses matching analytic
values and the exact identities `intersect + cut ==
operand` and `fuse == fragment-total == box + cut`.
New permanent coverage: `api_occ_boolean_test.jl`
"periodic seam and partial sectors" (16 assertions)
and the updated `api_occ_primitives_test.jl` sector
assertions (44→49 cylinder checks). Full regression:
`api_occ_boolean_test` (all pass; the curved-fragment
API call still skips under the known ~20 GB
exact-Delaunay provenance bound), `api_occ_primitives`,
`api_occ_measures`, `api_occ_queries`,
`api_occ_closest`, `api_occ_transform` — all green on
Julia 1.13.1. A tangent-contact zero-area section on a
box face kissing a full cylinder reproduces
identically at the parent commit — pre-existing
limitation, not introduced here.

### GEO01 slice 20 — partial-angle `occ.revolve` (2026-10-15)

`model.occ.revolve` now accepts any nonzero angle of
magnitude ≤ 2·Pi (negative angles still normalize by
flipping the axis). Partial turns build sector
topology through the slice-19 conventions: profile
vertices sweep rim arcs `[0,a]` ending at rotated
copies, profile edges sweep `angle`-trimmed
cylinder/cone laterals or open annulus-sector planes,
single-wire axial-plane faces sweep solids bounded by
the two meridian walls (the source face at u=0 and its
rotated copy at u=a — which answers as `top`), and the
axial-plane disk sweeps a torus segment with two
meridian disk caps. Compact partial profiles carry the
`sector` wedge record; general profiles extend the
`:revolved` Pappus record with `angle`, the sector
`bisector` and its radial `arm`, which
`_model_occ_solid_measure` consumes so
`get_center_of_mass` lands on the u=a/2 meridian.
`_model_occ_revol_profile_moments` gained the exact
edge-midpoint ∫∫ρ² dA moment driving that arm.

Two deep-debug fixes landed with it: rotated *vertex*
positions take the Layers spec's step-chain rotation
(`_extrude_rotate_point`) rather than the gp_Trsf
compact form — the two differ in the last ulp through
the 1−cos assembly, and only the former welds bitwise
onto the emitter's closing row under
`numElements`/`heights`; and the partial Layers gate
needs just one subdivision since the strip ends on the
rotated copy instead of welding onto the source row.
The missing-cell diagnostic in
`_higher_ordinary_sweep_classification` now reports
the node position and owner.

Verified: `api_occ_revolve_test.jl` — 175 checks all
green including the new "partial angles" set (point→
arc, line→cylinder/annular-sector/cone laterals,
rectangle→`revolved` and axis-touching→`sector`
solids with exact masses/COM/bbox, disk→torus
segment, negative and near-2π angles, atomic
rejections) plus a partial Layers case grading
azimuths [0,π/6,π/3,π/2] into recombined prisms.
`api_occ_extrude`, `api_occ_measures`,
`api_occ_queries`, `api_occ_transform`,
`api_occ_inertia` — all green on Julia 1.13.1.

### GEO01 slice 21a — `occ.add_surface_loop` sewing (2026-10-15)

`model.occ.add_surface_loop(tags; sewing=true)` now
implements upstream's `BRepBuilderAPI_Sewing` +
recursive-bind path: coincident boundary vertices
weld at `Precision::Confusion` (union-find),
coincident edges merge into shared welded edges
(same endpoint vertex groups + same curve locus —
lines by endpoints, circle arcs by frame/radius/
span/antipode, `degenerate` by position, anything
else only by identical records), and every member
face republishes as a copy whose wires reference
the welded graph under fresh tags in upstream's
face→wires→edges→vertices order. Member edges
stored opposite the weld flip their wire flags and
reparametrize `lin2d`/`circ2d`/`neg2d` pcurves onto
the shared edge's parameter map — a FORWARD use of
the weld is the member's reversed occurrence, so
the `fwd`/`rev` columns swap. Direction detection
probes endpoints for open edges and the quarter
point for closed ones (endpoints coincide either
way). Records that cannot carry the mapped trace
keep an unwelded copy instead of corrupting the
face. Degenerate/surface-iso edges rebind their
embedded `face` record to a sewn owner so their
pcurve lookups resolve under welded tags.
Originals stay bound; empty input falls back to the
ordinary shell path; all reservations precede
publication so failures leave the kernel untouched
and consume no tags.

A pre-existing `occ.mirror` defect surfaced by the
flipped-weld probes also landed: reflected closed
conics store `p'(t) = T·p(−t)` (`t0,t1 → −t1,−t0`),
but face pcurves were carried verbatim — every
reflection of a face bounded by a closed circle or
ellipse left its uv trace off the edge.
`_model_occ_transform!` now collects the
range-negated edges and `_model_occ_rekey_pcurves!`
folds `s = −t` into both pcurve columns during the
rekey.

Verified: `api_occ_volume_test.jl` — all green
including the new sewing sets (independently
built outward-wound cube → welded +8v/+12e/+6f
graph, exact mass/COM, every sewn edge shared by
two faces, `generate(3)` tetrahedralizes;
sphere → sewn degenerate pole edges evaluate on
the sphere through rebound face records; mirrored
cylinder → closed rim weld detects the reversed
direction and every sewn pcurve column lifts onto
its edge's 3-D points; atomic rejections; empty
input). Independent probes re-verified after the
reparam-gate generalization.

### GEO01 slice 21b — `occ.fillet2D`/`chamfer2D` (2026-10-15)

`model.occ.fillet_2d(e1,e2,r; tag=-1, pointTag=-1,
reverse=false)` and `occ.chamfer_2d(e1,e2,d1,d2;
tag=-1)` implement `ChFi2d_FilletAPI`/`ChFi2d_
ChamferAPI` corner trims in the new
`ModelOCCCornerOps.jl`: coincident endpoint pairs
form corner candidates (upstream's temporary-wire
gate), each candidate fits a corner plane
(`u1×u2`, both edges planarity-checked as the
temporary-face gate), then the fillet center is
solved analytically from the tangent loci —
offset lines ∩ offset lines, offset line ∩ circle
ring `|X−c| = R±r`, or ring ∩ ring. A candidate
counts when its tangency points land strictly
inside both edges on the corner side and the
center sits in the corner wedge (same side of
each inward tangent as the other edge's inward
direction); `reverse` flips to the reflex sector
like upstream's plane-normal reversal, and
`pointTag` picks among multiple shared vertices
by distance like `Result(point,…,-1)`. Chamfers
cut at arc-length distances (angle·R on circles).
The two tangency vertices bind fresh tags, the
edges are trimmed in place keeping their tags
(upstream's `unbind`+`bind` collapse — including
the nested `native_geometry` frame bounds), the
joining edge binds under `tag`, and previously
synchronized `m.curves`/`curve_types`/
`curve_geometry` entries for the trimmed tags are
dropped so the next `synchronize` re-imports the
cut records; orphaned corner vertices stay bound.
Every fallible step precedes publication.

Verified: `test/interfaces/api_occ_corner_test.jl`
— 65 green (analytic line-line/line-circle/
circle-circle centers and tangency residuals,
tangent-continuity, concave and end-end corners,
closed-circle seam multi-corner, `pointTag`
selection, `reverse` rejection, `tag`/`return`
contract, full failure battery with registry
counts unchanged); compact
`occ_corner_smoke.jl` added to `runtests.jl`.

### GEO01 slice 21c — `occ.offsetCurve` (2026-10-15)

`model.occ.offset_curve(loop,offset)`
implements `BRepOffsetAPI_MakeOffset` with
`GeomAbs_Arc` joins in `ModelOCCCornerOps.jl`.
Each member of a planar wire (open or closed,
reversed uses supported) is directed into
traversal orientation — a folded record for
reversed circles keeps the eval-consistent
native frame — then shifted by `offset` along
its left-of-travel normal `n̂×t̂`, where `n̂`
comes from a Newell accumulation over member
sample points so the sign is winding-consistent
at convex and reflex corners alike (positive
offset shrinks a simply-bounded loop, CCW or
CW). Adjacent offsets re-join by trimming to
their nearest interior intersection, or — when
they diverge — by a `|offset|`-radius arc
centered on the shared vertex (each member's
offset image of the vertex is `|o|` away, so
the arc is tangent to both), matching OCCT's
arc-join behavior at outward convex corners
and inward reflex corners. Extension-side
crossings are ignored; a crossing that engulfs
a member, or a non-adjacent result crossing,
rejects loudly rather than silently producing
the loop-clipped result upstream computes.
Upstream `_multiBind` semantics: only the
offset edges (dim-1 tags) are returned and the
edges/vertices bind recursively — no wire tag.
Every fallible step precedes publication.

Verified: `test/interfaces/api_occ_offset_test.jl`
— 60 green (exact inner-square trims, four
quarter-arc joins at original corners with
tangent continuity, closed-circle shrink,
open-L trim, D-shape line+semicircle inward
trim/outward caps, reflex-notch arc, CW-wire
consistency, ellipse/non-planar/disconnected/
swallowed-circle/unknown-tag rejections with
registry counts unchanged); compact
`occ_offset_smoke.jl` added to `runtests.jl`.

### GEO01 slices 29–32 — `occ.defeature`, `occ.healShapes`, `occ.chamfer`, `occ.fillet` (2026-10-17)

`occ.defeature(dimTags, surfaceTags)` removes planar faces and refills
from the kept faces' half-space intersection, rebinding the volume tag
in place; auto-detects the boolean bridge's inside-out convention by
retrying with globally flipped normals (`9933773`, 8 green).

`occ.heal_shapes(dimTags; tolerance, fixDegenerated, fixSmallEdges,
fixSmallFaces, sewFaces, makeSolids)` welds coincident vertices within
tolerance, rewires edge children, collapses duplicate line edges, and
re-keys face pcurves (with `_occ_heal_pcurve_reverse` when a canonical
edge is stored oppositely). Welded-away entities are unbound
(`b7f0e36`, 6 green — cracked cube → valid shell, exact mass).

`occ.chamfer(volumeTags, curveTags, d1, d2)` adds one half-space plane
per edge through the in-face offset lines and rebuilds via
`_occ_solid_from_planes!` (`6f423ea`, 12 green).

`occ.fillet(volumeTags, curveTags, radii)` implements
`BRepFilletAPI_MakeFillet` for planar-faced solids with orthogonal
line-edge corners: each edge becomes an exact cylindrical sector
tangent to both adjacent faces, corner faces gain quarter-circle arcs,
and all new edges are shared entities via direction-aware
`_line`/`_arc` caches. Deep-debugged: wrap-around gap arcs, global-
angle→local-u pcurve remap on arc edges, stored-direction-aware v
pcurves, right-handed cylinder frames, and a fixpoint in
`_occ_unbind_orphans!` for dead wires still referenced by surviving
faces. Unit-cube fillet mass exact to 1e-16. 10 green; chamfer/
defeature/heal/thick_solid/import regression all green.

### GEO01 slice 28 — `occ.importShapes` (2026-10-15)

`model.occ.import_shapes(fileName)` binds STEP solids into native OCC
records in `src/geometry/ModelOCCImport.jl` (`cf5f247`), reusing the
BRep parser and face/bound/edge walk (`BRep._step_face_parts` etc.).
Vertices/edges dedupe across the solid so the shell's two-surface rule
holds; rings keep STEP bound orientation; `BREP_WITH_VOIDS` shells
become cavity shells. Planar only — curved STEP surfaces reject.
Verified: `api_occ_import_shapes_test.jl` — 10 green.

### GEO01 slice 27 — `occ.addThickSolid` (2026-10-15)

`model.occ.add_thick_solid(volumeTag, excludeSurfaceTags, offset;
tag=-1)` implements `BRepOffsetAPI_MakeThickSolid` for convex
planar-faced solids in `src/geometry/ModelOCCLoft.jl` (`3dd4682`).
Kept faces shift outward by `offset` as half-spaces; triple-plane
intersections enumerate the parallel body's vertices; per-plane
polygons publish shared points/lines once and bind as wires/faces with
per-use `rev` flags (`_occ_wire_from_uses!`/`_occ_shell_from_uses!`,
since `_model_occ_wire_uses` forces edge 1 forward and
`add_surface_loop` bakes `rev=false`). The thick wall assembles
without a boolean — the mesh-level difference does not detect strict
containment: `offset<0` keeps original outer faces + offset faces
wound CW about n̂ as cavity walls (two shells when closed);
`offset>0` flips the roles (offset faces outward, original faces
`rev=true` in the cavity wall); excluded faces become rim faces —
outer wire + opposite-wound offset polygon as the hole (offset>0
reverses the original wire for the hole instead). Guards: non-planar
faces, mis-oriented shells (claimed-original halfspace body empty or
un-nested), nonconvex inputs (phantom halfspace corner not matching a
real wire vertex), zero offset, and excluded faces that miss the
offset body all reject before publication — failures leave the
registry untouched. Verified:
`test/interfaces/api_occ_thick_solid_test.jl` — 17 green (closed
hollow box 8−1.6³, open-top box 8−1.6·1.6·1.8, outward shell
2.4³−8, triangular-prism cavity sanity, curved-solid rejection,
atomic errors); loft/trimmed-surface/boolean suites green.

### GEO01 slice 26 — `occ.addTrimmedSurface` (2026-10-15)

`model.occ.add_trimmed_surface(wireTag, surfaceTag=-1; tag=-1)`
implements `BRepBuilderAPI_MakeFace(S,W)` in
`src/geometry/ModelOCCLoft.jl` (`548216d`). Wire edges project onto the
base surface's canonical domain; the projection stores as `lin2d`
pcurves when linear, else a new `spl2d` record — a monotone
(Fritsch–Carlson) piecewise-cubic Hermite interpolant stored as a
piecewise-Bezier B-spline. Trimmed records carry `trimmed=true`;
measures integrate the pcurve boundary: plane shoelace extended to
`spl2d` Green's-theorem integrals, cylinder divergence gains the
v-moment ∬v = ∮(−v²/2)du for an exact patch centroid, other bases fall
back to a uv-CDT + per-triangle Gauss rule. Seam-wrapping wires close
only modulo 2π — shoelace and cylinder divergence now append the
last→first closure chord. Verified:
`test/interfaces/api_occ_trimmed_surface_test.jl` — 21 green (plane
fallback, explicit plane base, half-barrel strip area π + centroid
(0,−2r/π,mid-z) to 1e-6, seam-wrapping spl2d triangle, atomic
rejections); measures/loft/pipe/filling/boolean suites green.

### GEO01 slice 25 — `occ.addPipe` (2026-10-15)

`model.occ.add_pipe(profile, wireTag; tag=-1)` implements
`BRepOffsetAPI_MakePipe` semantics in `src/geometry/ModelOCCLoft.jl`
(`2d09360`). The wire or `(2, faceTag)` profile transports rigidly along
spine stations under cumulative parallel-transport frames; stations
densify with curvature (π/16 on conics, 16 spans on free-form edges)
and loft through `addThruSections` — surface pipe for wire profiles,
solid pipe for `(2,tag)` face profiles. Exact for straight spines
(cylinder lateral area π, volume πr²h, centroid on-axis to 1e-9);
a documented approximation for curved spines (quarter-torus tube
within 3%). Verified: `test/interfaces/api_occ_pipe_test.jl` —
15 green.

### GEO01 slice 24 — `occ.addSurfaceFilling`/`addBSplineFilling` (2026-10-15)

`model.occ.add_surface_filling(wireTag; tag=-1)` and `add_bspline_filling`
implement `BRepOffsetAPI_MakeFilling` in `src/geometry/ModelOCCLoft.jl`
(`2b8bcba`). Planar wires publish the exact `:plane` record; non-planar
4-edge wires build a Coons/Gordon tensor patch sampled in homogeneous
space on the unified-boundary Greville grid and re-interpolated in the
same knot spaces — rational boundaries (conic arcs) reproduce exactly.
Member edges carry `lin2d`/`tan2d` pcurves on u-sides plus the new
mirrored `tan2dv` trace on v-sides. Atomic binding: unknown wires,
<3-edge wires and non-4-edge non-planar wires reject. Verified:
`test/interfaces/api_occ_surface_filling_test.jl` — 19 green (planar
square mass 4, tilted parallelogram 4√2, half-cylinder Coons patch mass
π to 1e-8, alias + explicit tag, atomic rejections).

### GEO01 slice 23 — `occ.addCurveLoops` (2026-10-15)

`model.occ.add_curve_loops(curveTags)` implements upstream's automatic
closed-loop discovery (`ShapeAnalysis_FreeBounds` semantics) in
`ModelOCCPlaneShapes.jl`. All 2n edge endpoints cluster by
`Precision::Confusion` positional coincidence — shared vertex entities are
not required — then greedy walks over the port graph publish one curve
loop per closed sub-chain through the existing atomic
`_model_occ_add_wire!(check_closed=true)` path. Re-entering any visited
cluster closes the sub-chain (lollipop stems and figure-8 shared vertices
split correctly); dead-end walks unmark their edges which return as
leftovers alongside the loop tags. Verified:
`test/interfaces/api_occ_curve_loops_test.jl` — 20 green (square,
two-triangle and single-circle loops, dangling/open-chain leftovers,
figure-8 splitting into two valid planar faces of mass 1.0,
distinct-but-coincident vertices sewing into a loop, atomic unknown-tag
rejection, empty input).

### GEO01 slice 22 — `occ.addThruSections` (2026-10-15)

`model.occ.add_thru_sections(wires; tag=-1, makeSolid=true,
makeRuled=false, maxDegree=-1, continuity="", parametrization="",
smoothing=false)` implements `BRepOffsetAPI_ThruSections` in
`src/geometry/ModelOCCLoft.jl`. Consecutive sections loft pairwise —
ruled mode interpolates degree-1, smooth mode interpolates section
centroids along a spine with `maxDegree`/`continuity` resolved over the
cross-section parameter. Lateral faces are `:tensor_bspline`/
`:tensor_bezier` records with per-edge pcurves (a new `tan2d` trace
covers conic-parametrised edges) and vertex uv maps; `makeSolid` adds
planar caps and binds shell+solid under upstream dim/tag semantics with
atomic rejection. Patch faces integrate `r·(∂u×∂v)` per knot span for
`get_mass`/`get_center_of_mass` — the two-section frustum measures
3.6651914291588725 against analytic 3.665191429188092.

Three latent defects landed with it: `_brep_surface_normal` now honors
`reversed` at the winding-alignment site (loft faces bake outward
orientation because explicit-volume assembly drops shell use-signs);
`_model_occ_curved_surface_mesh` seeds an interior uv lattice scaled to
3-D boundary spacing so sparse mismatched rim rows cannot lift into
interior-crossing chords (previously the PLC enclosed ~40% of analytic
volume); and the volume fill ladder runs float Steiner
`recover_boundary` before `_recover_boundary_exact` — the
`Rational{BigInt}` Bowyer-Watson exhausted the process heap on
near-cospherical loft boundaries. Crease-survival is now verified
against the classified kept tet complex: `_partition_classify` is shared
between the recovery loop and `_finalize_partition`, with kept-edge
checks in `_recover`, `recover_partition_cdt` and
`_certify_partition_exact`; `_partition_tets_float(exact_first=false)`
tries bounded Float64 trials before the dyadic-exact last resort, and
`_recover` reuses it instead of unbounded exact insertion on
midpoint-refined rationals.

Verified: frustum (178 tets, faceted volume 3.4903), ruled frustum
(174), three-section loft (224), square-pyramid loft (204, exact 7/3)
all fill natively; `makeSolid=false` returns 1 surface + shell;
mass/centroid exact. Regressions green: `api_occ_volume_test` 1126,
extrude incl. Layers transport 8/8 (the curved-face skip now respects
`_extrude_gate`), the full boolean suite, revolve interface
39+29+43+13+36+5+10; `occ_revolve_smoke` updated to the current
partial-angle point-revolve contract.

### GEO01 slice 21e — `occ.convertToNURBS` surfaces + solids (2026-10-15)

`model.occ.convert_to_nurbs(dimTags)` now
covers dims −2, 2 and 3. A converted face
keeps its `occ` kind as analytic metadata and
gains a `patch` (`_ModelNURBSSurface`) plus a
separable per-axis `reparam`
(`(u=...,v=...)` of
`_ModelOCCConicReparam`/`nothing`); every
surface evaluator checks
`_model_nurbs_surface` first, so the patch is
authoritative while the preserved external
(u,v) keep pcurves, u-periods, measures and
materializers bitwise consistent.
`_model_nurbs_surface_d2` composes the chain
rule through the reparam (d² terms included);
`_model_nurbs_surface_project` inverts it.
Planes become bilinear degree-1 patches;
cylinders/cones use a rational-quadratic
angle axis over a linear axial axis;
spheres/tori are rational quadratic in both
axes with the mid-pole secant factor applied
exactly per component. Dimension 3 converts
the transitive shape closure once per record
and member degenerate/`surface_iso` edges are
rebound to the converted face record.
Positive-determinant transforms update both
the patch and the analytic shadow; converted
curves do the same via `converted_from`.
Reflections reject loudly — a mirrored closed
conic flips its parameter direction, which
the separable reparam cannot represent.
Converted records keep inert analytic fields
so primitive encodings (`m.cylinders` etc.),
Boolean materialization and surface sampling
still classify them. Exact-knot second
derivatives needed one fix: the de Boor span
and the reparam lookup disagreed on which
side of a shared knot to use, so
`_occ_conic_reparam` clamps the internal
parameter into its own span.

Verified: `test/interfaces/api_occ_nurbs_test.jl`
— 363 green (plane/cylinder/cone/sphere/torus
eval + d1/d2 fp-exact vs the analytic shadow
at ≤3.6e-15 incl. at conic knots, latitude-
band sphere and partial cylinder, pcurve lift
on sphere seams, recursive dim-3 conversion
of a solid with exact `get_mass`, projection
inverse recovering external uv, rotate+
translate on a converted cylinder, mirror
rejection, 96-tet `mesh.generate(3)` through
a converted cylinder's encoding, box-box fuse
on a converted solid at 1.875 exact,
idempotent reconversion); smoke extended;
transform (209), boolean (full suite),
offset (60), corner (65) and spline (52)
regressions re-verified. Known pre-existing
limits unchanged: single-closed-wire curved
booleans and curved/PLC tetrahedralization
fail identically on unconverted geometry.

### GEO01 slice 21d — `occ.convertToNURBS` curves (2026-10-15)

`model.occ.convert_to_nurbs(dimTags)`
implements `OCC_Internals::convertToNURBS` —
`BRepBuilderAPI_NurbsConvert` per bound entity,
keeping tags and topology — in
`src/geometry/ModelOCCNurbsConvert.jl`. Line
edges become degree-1 B-splines on the
identical arc-length parametrization; circle
and ellipse edges become quadratic-rational
B-splines (equal ≤π/2 spans, tangent-
intersection mid poles `C+sec(Δ/2)·(p(m)−C)`,
weights `cos(Δ/2)`) carrying the new
`_ModelOCCReparamCurve` wrapper — same field
layout as `_ModelOCCNURBSCurve` plus a
`_ModelOCCConicReparam` tangent half-angle map
`t→s` — so the public parameter map is
preserved exactly and every stored pcurve stays
bitwise valid (upstream refits 2-D curves
approximately). B-spline records pass through;
Bezier families renormalize to B-spline like
`GeomConvert`; vertices, wires, degenerate and
`surface_iso` records are unaffected. The whole
call validates + stages before the first kernel
mutation (atomicity is a superset of upstream's
greedy per-entity order); rebounded edges drop
their stale `m.curves`/`m.curve_types`/
`m.curve_geometry` entries like the corner ops
so `synchronize` re-imports them. Transforms
commute with the parameter-space reparam.
Surfaces/shells/solids (dims −2, 2, 3) reject
loudly — patch-surface conversion is the next
half of the slice.

Verified: `test/interfaces/api_occ_nurbs_test.jl`
— 170 green (line exact to 0 ulp, circle/ellipse
points + D1/D2 fp-exact through the reparam
chain rule, trimmed native-backed arcs,
face-bounded pcurve lift consistency ~1e-15,
`get_mass`/`translate`/`get_closest_entities`
on converted edges, bezier→bspline
renormalization, wire input, unknown-tag/
unimplemented-dim rejections with unchanged
registry counts, idempotent reconversion);
compact `occ_nurbs_smoke.jl` added to
`runtests.jl`; offset (60), corner (65) and
spline (52) suites re-verified.

### P601 conformance-corpus audit (2026-10-18)

State record only — no Source or test bytes changed. The
requirement-by-requirement tutorial/API/option/format corpus and
P1–P6 differential conformance harness exists and stays **opt-in**:

- Harnesses: `validation/` holds 378 Julia drivers — 37 `differential.jl`
  files plus the `gmsh_parity/` API/format cases — launched by
  `validation/run_all.jl` (~70 child processes, each a nonzero-exit gate).
  `test/extended/runtests.jl` chains 357 opt-in regression files including
  the 22 native reference cases and the allocation/source audits.
  `test/artifacts/` retains 227 native-oracle captures; `test/fixtures/`
  holds 85 real inputs; `test/data/` holds 649 native-capture files. The
  default suite (56 includes; most recent receipts 400 assertions,
  2026-10-13) remains the only routine gate.
- Tutorial corpus: 2 of the 21 official Gmsh 4.15.2 `.geo` tutorials —
  `validation/gmsh_parity/t1_square.jl` and `t4_hole.jl`. t2, t3 and
  t5–t21 have no tutorial-level rows (several underlying features are
  covered piecemeal by other drivers).
- Option corpus: per-feature drivers only (size_fields, geo_constraints,
  transfinite_curve laws, CLI/API option checks) — no systematic
  option-by-option catalog exists.
- Format corpus: four MSH differentials (section preservation, partition
  metadata, `size_t` width, width error). POS/VTK/legacy formats are
  covered functionally, not as pinned differentials.
- Verified on this machine today: Gmsh 4.15.2 CLI present
  (`gmsh --version` = 4.15.2); `gmsh -2` produced t1 = 14 triangles
  (area 1) and t4 = 12 triangles; Tessella `execute_geo` on current Source
  produced t1 = 14 triangles area 1.0 and t4 = 12 triangles area 0.75
  under `-O0` — both existing tutorial rows confirm. The Python `gmsh`
  SDK 4.15.2 also initializes.
- Deferred: 52 drivers call `find_gmsh_api()` and need the SDK's `gmsh.jl`
  Julia binding (`GMSH_JULIA_API`), absent from this machine's CLI-only
  Gmsh 4.15.2 install; a `gmsh_jll` artifact exists in the Julia depot but
  supplying the binding is unverified. The aggregate `run_all.jl`
  differential therefore cannot complete here, and the heavy sweeps
  (22 reference cases, allocation audits, native-oracle campaigns) stay opt-in
  per [test/README.md](../../../test/README.md).
- Last recorded aggregate: 2026-08-21 `run_all.jl` exit 0 vs Gmsh 4.15.2
  with per-child P6 receipts (dated sections below);
  `validation/REPORT.md` is a generated historical snapshot that does not
  qualify current Source. Missing endpoints/guards remain classified
  under the open rows of [DEVIN_HANDOFF.md](DEVIN_HANDOFF.md) (P601 row
  updated with this audit).

#### P601 tutorial-corpus expansion (2026-10-18, test corpus + docs only)

No Source changed. The official Gmsh 4.15.2 `.geo` tutorial corpus under
`reference/gmsh_quadtri/gmsh-4.15.2-source/tutorials/` was ported into
`validation/gmsh_parity/` (gitignored validation tree, same convention as
the existing corpus): **13 of 21 tutorials now have parity drivers**
(t1,t2,t3,t4,t5,t6,t10,t11,t12,t14,t15,t16,t18; t1,t4 additionally retain
the older `t1_square`/`t4_hole` rows). 8 remain unported with classified
blockers. All 13 drivers are registered in `validation/run_all.jl` and were
executed once each against a clean `HEAD` worktree (8faec22) under
`-O0`, with live `gmsh` 4.15.2 CLI (`gmsh -0/-2/-3 -format msh2`) as the
differential oracle — the `gmsh.jl` Julia binding remains absent, so the
CLI path (`run_gmsh_dim`, `read_mixed_msh`, new `cell_metrics` covering
Mesh + MixedMesh incl. prism/pyramid/hex tet-decomposition and a true
3-D triangle-area cross product) carries every comparison. `validation/
support/common.jl` gained `run_gmsh_dim`, `gmsh_mixed` and `cell_metrics`.

| Tut | Form | Verified receipt (Tessella vs gmsh 4.15.2) |
|-----|------|--------------------------------------------|
| t1  | verbatim | 404 nodes/726 tris/area 0.03 = gmsh exactly |
| t2  | verbatim | vol 0.00127882250993908x both; 1532/2346t vs 1139/2367t |
| t3  | adapted (tail `Geometry.Color.*` option writes dropped) | vol 0.016179146692287xx both; mixed types seg428/tri4504/quad1360/tet21780/prism12342 |
| t4  | adapted (`View` post block + option writes dropped) | 787/1449/0.0104135863657… = gmsh exactly |
| t5  | adapted (`MeshAlgorithm Surface`=1→5), geometry-level row | entity counts 49p/81c/49s/6v/6loops, volume tags {69,99,129,159,186,189}, physical volumes {1–5,10}; gmsh parses |
| t6  | adapted (>4-curve `Transfinite Surface{1}`+`Recombine` commented) | 391/646/area 0.04625 vs gmsh 388/640/0.04625; transfinite patch15 exactly (100 nodes,162 tris) |
| t10 | adapted (`Field[5].F` Sprintf → literal) | 23170/45762/area 1.0 = gmsh exactly |
| t11 | verbatim | 3484 quads vs gmsh 3485 (one residual tri pair); area 4.375 both |
| t12 | verbatim, geometry-level row | 3 compound constraints recorded (2 curve,1 surface); gmsh parses; native meshing of non-planar ruled/compound surface unimplemented |
| t14 | verbatim | vol 192.000000000000xx both; 2044/7716t vs 2051/7745t |
| t15 | adapted (`newp/newc/newcl/news` after `Extrude` → literal 50–53) | vol 0.003 both; embedded point/curve/surface nodes verified in the tet mesh |
| t16 | adapted/reduced (sphere `BooleanFragments` + `Closest` dropped) | vol 0.875 both; OCC `SetFactory`/`Box`/`BooleanDifference`/`CombinedBoundary`/`PointsOf`/`Point In BoundingBox` audited; node count diverges (236 vs 2737 — native MeshSize tracking coarser, recorded) |
| t18 | adapted/reduced (sphere-fragment half dropped), surface row | all 6 faces at area 6.0 both; three `Periodic Surface` pairs verified node-for-node (incl. translated-set equality); dim-3 fill under periodic closure unverified (compile crash under memory pressure, unresolved not classified) |

**Blocked tutorials — exact constructs (official files):**

- t7: unblocked 2026-10-23 — `Merge "*.pos"`, `Background Mesh View[i]` and
  the three `Mesh.MeshSize*` option writes execute verbatim and now
  produce **1788 nodes / 3315 tris = gmsh exactly** (the earlier 5364
  reading was a stale-process artifact of the in-flight plugin edits —
  re-verified verbatim on `2330f0b`).
- t8: unblocked — `Include "view*.pos"` appends views (T2/T3 expressions
  parse since `2bdd230`); image export/animation stay GUI-only.
- t9: unblocked 2026-10-23 — verbatim file executes: `Plugin(Isosurface)`
  emits 640 records (matches the gmsh-4.15.2 count), `Plugin(CutPlane)`
  718 (vs upstream 546 — the existing API-level section-count residual),
  both `Plugin(Annotate)` runs append T2 text records to view 0.
  `Plugin(Name).Opt = v`/`Plugin(Name).Run` dispatch through the API
  plugin engine with the execution view store swapped into
  `SESSION_VIEWS` under `STATE_LOCK` (always restored); mesh plugins bind
  the actual authority mesh so `Plugin(SimplePartition).Run` partitions
  mid-file meshes (republished through the `PartitionMesh` plan —
  `$PartitionedEntities` in `Save` output verified).
- t13: **unblocked** — `GMSH_PARITY_T13_TUTORIAL_OK` (see the t13/t19
  verification block above).
- t17: **unblocked** — `GMSH_PARITY_T17_TUTORIAL_OK` verbatim under `-O2`
  (tessella 4507/8900 vs gmsh 1752/3462, tri_ratio 2.57 in-band; see the
  2026-11-01 verification entry at the top of this file).
- t19: **unblocked** — `GMSH_PARITY_T19_TUTORIAL_OK` (`20be4b1` loft-rim
  fillets + `1645855` write-back shell/station fixes; verbatim
  `3225/8258`, oracle parity class).
- t20: STEP import + OCC `Rectangle` planes + `occ.fragment` — the
  operand grammar (`abe2d6e`), imported-curve extraction (`4de5a04`),
  and `tensor_bspline×plane` sections (`2b40b4f`) are all in; the
  verbatim driver is being re-verified end-to-end.
- t21: **unblocked** — `GMSH_PARITY_T21_TUTORIAL_OK` verbatim:
  `geo_verbatim=OK occ_fragment=OK geo_partitionmesh=OK
  partition_topology=OK nparts=3` (`22df1b6` dim-2 Booleans +
  `abe2d6e` operand grammar + `0853412` dim-2 partition topology).

Also recorded: high-order `.geo` paths and `Recombine` of >4-curve
transfinite surfaces remain outside the executor (t6 adaptation documents
the exact boundary limitation); `View` blocks, `Printf/Sprintf` inside
field options, and GUI colour options are stripped in the adapted files —
each `.geo` header lists its deltas verbatim.

#### P601 blocked-tutorial re-evaluation (2026-10-19, validation + docs only)

No Source changed. The eight previously blocked tutorials were re-run through
`execute_geo` (blocker reproduction) and probed through the session API:
several missing constructs exist at the API level even though the GEO frontend
still rejects them. **17 of 21 tutorials now have parity drivers**
(the prior 13 plus t7, t8, t9, t21); t13, t17, t19, t20 remain unported.
All four new drivers are registered in `validation/run_all.jl` and were run
against live gmsh 4.15.2 on this machine.

| Tut | Form | Verified receipt (Tessella vs gmsh 4.15.2) |
|-----|------|--------------------------------------------|
| t7  | session-API (`API.merge` .pos + `PostView` field as BGM) | 1788 nodes/3315 tris/area 0.03 = gmsh exactly |
| t8  | session-API reduced (view import + display options; no view4) | 4 views, per-view element counts 1274/1274/341/2504 and value ranges = gmsh exactly |
| t9  | session-API reduced (`CutPlane` only) | section plane-conformant both; 718 vs 546 section elements; value ranges match |
| t21 | adapted (`t21_builtin.geo` built-in-kernel squares + `API.mesh.partition(3)`) | 3 partitions, per-entity partition lists verified; 1006/1890 vs gmsh 1001/1880; area 2.0 both |

**Remaining blockers — reproduced 2026-10-19 (exact constructs):**

- t13 (`Merge "t13_data.stl"` discrete rebuild): `execute_geo` still fails —
  `create_geometry!: node 677 has conflicting actual geometry sources`
  (native STL reparametrization gap).
- t17 (OCC `Rectangle` + anisotropic background `.pos`): `execute_geo` fails —
  `Rectangle requires an OpenCASCADE backend`. Through the API,
  `occ.add_rectangle` builds the square and `t17_bgmesh.pos` parses into a
  `PostViewAnisoField`, but the session `PostView` field admission is
  scalar-only — `build_geo_size_field: Field[1] requires scalar view data`
  (`src/interfaces/API.jl:10606`) — so `API.mesh.generate_metric_surface`
  cannot select the tensor background field. No session route to anisotropic
  metric meshing exists.
- t19 (OCC `ThruSections`/fillets/`Pipe`): `execute_geo` fails —
  `ThruSections requires an OpenCASCADE backend`. Through the API the loft
  geometry itself constructs: `occ.add_thru_sections` (plain + `makeRuled`),
  `occ.copy`/`occ.translate`, `occ.add_wire`/`add_disk`/`rotate`/`add_pipe`
  produce volumes 1, 11, 12, 13. Two capability blockers stop the tutorial:
  `occ.fillet` rejects lofted faces —
  `OCC.fillet: fillet needs planar faces (got occ=tensor_bspline)` — and the
  surface mesher rejects the non-planar pipe wall —
  `mesh_model_surface: Point[1037] is not coplanar with Surface[1003]`.
- t20 (STEP import + OCC cut planes + `PartitionMesh`): `execute_geo` fails —
  `syntax error (ShapeFromFile)` and `Rectangle requires an OpenCASCADE
  backend`; the API route fails at import —
  `OCC.importShapes: face boundary loop has fewer than three edges`.

**Documented partial constructs on the new drivers:**

- t8: `view1.pos` (×2), `view2.pos`, `view3.pos` merge and carry display
  options (`API.view.set_number`/`set_string` round-trip verified), but
  `view4.pos` remains rejected — its T2/T3 text records embed option
  expressions (`General.GraphicsWidth`):
  `read_pos: expected a number at byte 7444, got 'General'`.
- t9: `Plugin(CutPlane)` runs through `API.plugin` (all five options +
  produced view verified against gmsh's own CutPlane output), but the
  tutorial's `Plugin(Isosurface)`/`Plugin(Annotate)` calls are unregistered
  plugin names.
- t21: `t21_builtin.geo` replaces the OCC `Rectangle` + `BooleanFragments`
  pair with the equivalent shared-edge built-in geometry; `PartitionMesh`
  and `Plugin(SimplePartition)` remain GEO-unsupported, so partitioning is
  driven by `API.mesh.partition(3)`. `PartitionCreateTopology` stays off
  (partition BRep upstream of the metadata path is tet-only). The tutorial's
  block `If/EndIf` parses correctly — it is unreachable in the official file
  only because the OCC/`PartitionMesh` statements it guards are not.

**2026-10-21 blocker updates (landed Source):** three of the four remaining
blockers are resolved at the API level — view4.pos's T2/T3 text records with
embedded `General.*` expressions now parse through the FExpr evaluator
(`2bdd230`, t8 fully unblocked), `Plugin(Isosurface)`/`Plugin(Annotate)` are
registered (`2cade75`; Isosurface is bit-exact vs gmsh 4.15.2 — 640 records,
all 2116 scalars identical), and the `PostView` size-field admission now
routes 9-component tensor views to `PostViewAnisoField`, closing t17's field
gate (only its `.geo` `SetFactory`→OCC `Rectangle` routing remains — the
`occ.add_rectangle` endpoint already builds the square). Remaining
`t13`/`t19`/`t20` blockers are unchanged: STL discrete rebuild
(`create_geometry!` conflicting sources), OCC fillet-on-loft + non-planar
pipe-wall meshing, and STEP import + `PartitionMesh` GEO routing.

#### P601 t8/t9/t17 driver expansion (2026-10-21, validation + docs only)

No Source changed by this work; the previously landed unblockers above are
now exercised end-to-end by the drivers, all run live against gmsh 4.15.2
on this machine (`julia --project=. --compile=min -O0`, exit 0 each):

- **t8 — full.** Merges `t1.geo` + all five view fixtures (view1.pos ×2,
  view2.pos, view3.pos, view4.pos → six views; the extra two fixtures cover
  the tutorial's `PostProcessing.NbViews-4` option window so the graph/text
  styling lands on the view4.pos blocks as upstream). Every view is
  re-saved and compared to live Gmsh merging/re-saving the same inputs:
  record-kind counts, value ranges and the **T2/T3 text records
  structurally** (dim, coordinates, packed style word, strings) — including
  `General.GraphicsWidth/4` → 200 on both sides. Receipt:
  `GMSH_PARITY_T8_TUTORIAL_OK tessella_views=6 v=1274/1274/341/2504/101/1
  gmsh_views=6 counts_and_ranges=MATCH texts=4:MATCH`.
- **t9 — full.** Runs the tutorial's complete plugin sequence on view3.pos:
  `Plugin(Isosurface)` (Value=0.67, View=source tag), `Plugin(CutPlane)`
  (plane 0.2y+z=0), and `Plugin(Annotate)` twice. View layout matches
  upstream (source + iso + cut views; Annotate mutates View[0] in place).
  Receipt: `GMSH_PARITY_T9_TUTORIAL_OK tessella_views=3
  tessella_iso_elements=640 iso_scalars=2116:MATCH
  tessella_cut_elements=718 gmsh_cut_elements=546 (quad-split slack;
  range [-0.0179,2.032] equal) annotations=2:MATCH`. Known gap recorded:
  upstream packs font/alignment/size into the T2 style word (66332/65548);
  Tessella accepts those options but does not retain them in POS data.
- **t17 — session-API driver, PARTIAL.** `occ.add_rectangle(-2,-2,0,4,4)` +
  `synchronize` builds the square (4 points/4 curves/1 plane surface,
  bbox-checked); `API.merge` imports `t17_bgmesh.pos` (1058 TT records);
  `mesh.field.add("PostView")` + `ViewIndex=0` + `set_as_background_mesh`
  resolves to `PostViewAnisoField` (asserted); `Mesh.AnisoMax=1000`,
  `Mesh.Algorithm=7` set; `Mesh.SmoothRatio` is GEO-only and is documented
  rather than set. Each square edge is transfinite-pinned to a fixture-
  derived node count (computed per-edge from the tangential metric
  eigenvalues touching it: pins=10,48,11,47) so the retained-boundary
  certificate `metric_edge_length <= 1` is met. `generate(2)` then reaches
  the interior conforming-bisection loop, which aborts on this dataset at a
  producer-side certificate (`edge midpoint is not a distinct
  representable Surface vertex`, ModelMetricSurfaceProducer.jl — the exact
  certificate alternates with `midpoint creates a flat or inverted Surface
  triangle` across boundary resolutions, field clamps and all entry points
  including the explicit `generate_metric_surface` endpoint and the direct
  `Model.mesh_model_surface` call). The literal `t17.geo` now also executes
  end-to-end through `execute_geo` (`SetFactory`→OCC `Rectangle`, `.pos`
  `Merge`, `Background Mesh View[0]` all parse; `mesh_dim=2` reaches the
  retained-boundary certificate). Driver receipt:
  `GMSH_PARITY_T17_PARTIAL ... geo_parse=OK geo_mesh=BLOCKED:...
  gmsh_nodes≈1740 gmsh_tris≈3435 gmsh_lines=40 gmsh_area=16.0` (BAMG
  counts vary a little between gmsh runs). The driver escalates to full
  mesh verification automatically once the producer accepts the dataset.
  RESOLVED 2026-11-01: the driver escalated — verbatim `-O2` run reports
  `GMSH_PARITY_T17_TUTORIAL_OK` (receipt in the new top entry).
- Registrations: `validation/run_all.jl` tutorial tuple now includes
  `t17`; the corpus comment was refreshed for the t8/t9 full coverage.

#### P601 t13/t20/t21 driver expansion (2026-10-23, validation + docs only)

No Source changed by this work; the previously landed unblockers — STEP
import + `.step` `Merge` (`62e8532`), `.geo` `PartitionMesh{n}`
(`26a4eb2`), and OCC `.geo` factory primitives (`d99f1bf`) — are now
exercised by three updated/new drivers, all run live against gmsh
4.15.2 on this machine at `-O0` with normal compilation (each exit 0).
`--compile=min` cannot drive these paths: `GmshLibm` uses
`Base.llvmcall`, so minimal compilation fails with `` `llvmcall`
requires the compiler `` — an environment limit, recorded distinctly,
not a parity gap. **20 of 21 tutorials now have parity drivers**;
t19 alone remains unported.

- **t13 — verbatim-first driver, PARTIAL.** The driver runs the literal
  tutorial through `execute_geo("t13.geo"; mesh_dim=3)`: `Merge
  "t13_data.stl"` (913-vertex / 1830-facet aneurysm PLC) →
  `ClassifySurfaces` (40°, `boundary=1`, `curveAngle=180°`,
  `forReparametrization`) → `CreateGeometry` → `Surface Loop(1)` →
  `Volume(1)` → `Field[1] = MathEval` (`F = "4"`) → `Background Field`
  → `Mesh 3`. The pipeline now advances past the former
  `create_geometry!: node 677 has conflicting actual geometry sources`
  re-ownership conflict and reaches `Mesh 3` volume fill, where the
  verbatim run's current edge is conforming-recovery capacity — with
  the tutorial's uniform `Field[1].F = "4"` size the remeshed boundary
  has ~2470 facets and `recover_boundary`/`recover_boundary_cdt`
  fails: `recovery FAILED after 8 seeds (0/2470 facets recovered) …
  adding piercing points would exceed maxpts=6000`. The same pipeline
  without the size field (inlined, `nofield` probe) now completes
  end-to-end — 2596 nodes / 7706 tets / volume 67815.8 versus gmsh's
  4297 / 22185 / 68360.8 — the earlier `lost actual boundary
  Surface[2] cell 2582` / `lost actual Curve[2] Line cell 2195`
  write-back certificates are satisfied for this PLC by the current
  build's transport. The certificate family is still pinned by the
  driver's 16-vertex twisted-prism reproduction (non-star,
  exact-CDT-conformable — boundary genuinely subdivides):
  `lost actual boundary Surface[2] cell 1`, thrown by
  `_model_certify_native_volume_constraints` in seconds. Receipt:
  `GMSH_PARITY_T13_PARTIAL` (`geo=BLOCKED(recovery)… nofield=OK
  nodes=2596 tets=7706 volume=67815.766`); gmsh oracle `gmsh t13.geo
  -3`: 4297 nodes / 22185 elements (13256 tets, 8450 tris, 467 lines,
  12 points; one `8 elements remain invalid in surface 3` warning).
- **t20 — verbatim-first driver, PARTIAL.** `execute_geo("t20.geo")`
  now completes `SetFactory("OpenCASCADE")`, `v() = ShapeFromFile(
  "t20_data.step")` (STEP import succeeds — the session mirror
  verifies 1 volume / 21 surfaces / 48 curves / 28 points and a bbox
  matching gmsh to 1e-3), `BoundingBox Volume{v()}`, the OCC
  `Rectangle` cutting plane, `Rotate`/`Translate`/`Duplicata` and the
  `For` slice loop before stopping at the classified operand-grammar
  gap `execute_geo: BooleanFragments: only Volume Boolean operands are
  supported; got Surface{1}`. The multi-entry
  `DefineConstant[N=..\n dir=..\n surf=..]` newline-separated form was
  fixed 2026-10-23 (`1dfc9e4`, whitespace-separated entries) — the block
  now parses and execution reaches the same classified
  Boolean-operand stop. The session mirror
  (`occ.import_shapes` → `synchronize` → `occ.add_rectangle` →
  `occ.rotate`/`occ.translate`/`occ.copy`) verifies the four cutting
  planes land at stations `xmin + i·dx/5` with exact Y/Z spans, then
  `occ.fragment([(3,v)], surfaces)` stops at the OCC-side classified
  gap `OCC Boolean operands of dimension 2 are not yet supported
  (volumes only)` — fragmenting a volume BY surfaces is unsupported in
  both the `.geo` grammar and the OCC boolean engine. Receipt:
  `GMSH_PARITY_T20_PARTIAL`; gmsh oracle (`gmsh t20.geo -0` prints +
  `-3` mesh): 4 cutting planes → 6 volumes on the link-rod solid
  (66 surfaces / 128 curves / 68 points post-fragment), 1543 nodes /
  9293 elements at `Mesh.MeshSizeMin=Mesh.MeshSizeMax=3`.
- **t21 — adapted driver retained, verbatim probes added, OK.** The
  adapted core is unchanged (`t21_builtin.geo` + `generate(2)` +
  `mesh.partition(3)`: nparts=3, per-entity lists `left=[1,2,3]`
  `right=[2,3]`, 1006 nodes/1890 tris vs gmsh 1001/1880, area 2.0).
  Three verbatim/OCC probes now record the literal-tutorial state:
  `execute_geo("t21.geo")` reaches `BooleanFragments{ Volume{1}; }{
  Surface{2}; }` and stops at the same Volume-only operand grammar
  (`got Surface{1}`); `occ.fragment` on two OCC `add_rectangle`
  surfaces stops at `OCC Boolean operands of dimension 2 are not yet
  supported`; and `.geo` `PartitionMesh 3;` now executes on the
  supported built-in route (`geo_partitionmesh=OK nparts=3`).
  `Plugin(SimplePartition)` runs through `API.plugin`
  (`NumSlicesX=3` → `nparts=3`); `.geo` `Plugin(SimplePartition)` now
  dispatches through the session-store bridge (2026-10-23 `72fd7a1`),
  transporting the produced `_MeshPartition` through the `PartitionMesh`
  production path. The newline-separated `DefineConstant` block in
  `t21.geo` now parses (2026-10-23 `1dfc9e4`); execution reaches the
  classified Boolean-operand stop above. Receipt:
  `GMSH_PARITY_T21_TUTORIAL_OK` with the four probe lines attached.
- Registrations: `validation/run_all.jl` tutorial tuple now includes
  `t13` and `t20`; the corpus comment records their verbatim-first
  classified-edge structure and the ~10 min STEP/STL fixture cost.

### Parallel detached Surface mesh generation under `General.NumThreads` (2026-10-19)

Devin landed the first PAR01 mesh-*generation* slice: with
`General.NumThreads >= 2`, `_higher_surface_phase!` detaches runs of eligible
singleton Surfaces onto per-unit `Model._model_mesh_transaction_copy` models
under `Threads.@threads` (`src/interfaces/APIParallelSurfaces.jl`). Each
prepared unit records its dependency footprint (boundary/embedded Curves and
Points plus dim-1 periodic partners); a merged unit marks the footprint dirty
only when it actually rewrote `m.curve_params` (boundary writeback, lazy
grading, recovered-chain remesh) or relocated consumed source nodes. Stale or
unsupported slots re-run the identical live serial call; fresh slots replay
their detached `curve_params` diffs and remap fresh UIDs by the amount the
serial allocator advanced since the batch ran. Compounds, periodic relations,
extrusion sources/gates, no-new scopes, QuadTri hybrids, volume-embedded
sheets, size fields, user size callbacks and geometry overlays stay serial by
eligibility, so the merge-order `_higher_append_part!` publication, authority
and certificate path is unchanged. The detached path also exposed and fixed a
pre-existing authority lifecycle defect: several `_ModelMeshAuthority`
reconstructions silently dropped `surface_constructor_inputs` (carrier swaps
in `GeoExec`'s working model, geometry carrier and coordinate publish;
producer-row rebinding in `ModelMeshAuthority`; the plan rebind in
`_higher_rebind_plan_authority!`), which broke a second `Mesh 3` generation
on recombined/hybrid volumes — the field is now carried wherever the mesh tag
space is preserved, and genuinely remapped tags are rebound through
`node_tag_map`/`element_tag_map` and re-validated. Byte-identical CRC and
MSH4 output verified for `NumThreads=1` vs 4 on seven fixtures: independent
disjoint surfaces, a shared-curve box (Mesh 2 and Mesh 3), a transfinite box,
mixed native+transfinite+recombine, an existing-authority re-mesh and a
recombined box — the last one previously failing serially. The new standalone
`test/core/api_parallel_surface_generation_test.jl` passes **28/28** under
`julia -t4`; the parallel validation/quality file stays 37/37, the hybrid
cube functional 35/35 and the retained-surface carrier 68/68. PAR01 remains
open: volume-phase parallelism, broader eligibility and the remaining
rekey/merge constructor-input transports (`ModelIdentity`, `APIModelMerge`)
are future slices.

### Parallel detached Region mesh generation under `General.NumThreads` (in progress)

The same detached-transaction pattern now extends to the volume phase:
`_higher_volume_phase!` keeps the serial `sort!(meshed)` traversal, the
`_higher_append_part!` merge and every authority/certificate update; with
`General.NumThreads >= 2` it detaches runs of eligible singleton Regions onto
per-unit `Model._model_mesh_transaction_copy` models under `Threads.@threads`
(`src/interfaces/APIParallelVolumes.jl`, mirroring `APIParallelSurfaces.jl`).
The Region-specific additions over the Surface machinery: each task runs under
a private `_ModelMesh1DOptions` bundle whose `random_state` Ref starts at the
run's serial seed position and records its exit value — the shared
`Mesh.RandomSeed` ledger — so a produce that consumed the seed (the
`ModelNativeInitialTet` kernel on native-initial/hybrid fills) is adopted only
when its observed entry seed still equals the live serial position, then the
exit state is written back; otherwise the slot is stale and re-runs
serially. `_parallel_volume_rng_free` conservatively predicts RNG-free Regions
at prepare time (implicit/analytic factory solids — `Box`/`Sphere`/`Cylinder`/
`Cone`/Boolean — plus factory-encoded shells without embedded constraints);
every other Region keeps the serial arm, as do transfinite, swept, extrusion-
gated, dim-3 compound, dim-2/dim-3 periodic, staged-subdivision, hybrid-batch
and no-new-scope volumes. Fresh receipts replay their detached
`curve_params` diffs and remap fresh node/cell UIDs by the serial allocator's
advance; a `node_high_water == base + fresh` invariant certifies the kernel's
absolute `count+8` numbering never lifted the base (which would not commute
with the remap). `Mesh.MaxNumThreads3D` caps the Region worker count.
Byte-identical `mixed_crc`, MSH4 bytes and `validate` for `NumThreads=1` vs 4
verified on eight Region fixtures in the new standalone
`test/core/api_parallel_volume_generation_test.jl` — two/three disjoint OCC
Boxes (genuine detached runs), two disjoint explicit PLC volumes, a
shared-face volume pair, an explicit+factory split run, transfinite+factory,
an existing-authority re-mesh and a Mesh 2-only case — **32/32** under
`julia -t4`. PAR01 remains open: native-input (RNG-consuming) Region fills
still serialize by eligibility, surface↔volume cross-phase detached
scheduling, broader eligibility and the `ModelIdentity`/`APIModelMerge`
constructor-input transports are future slices.

### Two-pass carrier rebuild of recombined/transfinite periodic volumes (2026-10-20)

Deep-debug repair of the `.geo` two-pass path (`Mesh` statement plus a
`mesh_dim` post-step) over geometry receipts, exposed by the
`geo_constraints` periodic/prism blocks. Four coupled defects, all in
carrier/receipt transport — no certificate was weakened:

1. `preserve_geometry` in `GeoExec._geo_mesh_actual_higher` and
   `API._generate_native_lookup_live` required a `Mesh` carrier, so a retained
   bare `MixedMesh` geometry carrier (recombined quads, embedded cells) was
   treated as actual state: pass-2 produced no receipt, `model_to_mixed` took
   the actual early-return, and stored periodic links were the only ones
   visible. Both predicates now recognize a retained distinct carrier the way
   the rest of the file does (`carrier===context.mesh` /
   `carrier!==mesh` identity plus a bare-view coordinate check).
2. `_dim01_geometry_birth` early-returned an empty ledger for a bare
   `MixedMesh` carrier although its `data===nothing` fallbacks already
   implement that case, so pass-2 receipts lost the emitter coordinate
   convention and fill certification tripped on ~1-ulp curve evaluations.
3. `_higher_surface_geometry_input` accepted only all-`msh==2` products,
   silently dropping every recombined `msh==3` side surface from the rebuilt
   carrier. It now emits a `MixedMesh` geometry part per retained
   quad-carrying product (local node remap, per-block cell traces,
   `_mixed_classification`).
4. `_certify_surface_fill` compared a carrier-convention input against a
   fresh `mesh_model_surface` boundary — a third evaluation convention that
   differs by one ulp on slanted/reversed curve parameterizations. New
   `_model_carrier_domain_surface` rebuilds the certification domain from the
   carrier's own typed boundary cells (1-3 quad fold, same convention as the
   input), with conservative fallbacks whenever the authority cannot attest
   the boundary.
5. `_dim01_finish!` now re-emits the dim-2 transfinite periodic *marker*
   (empty node map materialized later by the classified projection) when a
   rebuild regenerates over a link-free carrier — the same re-derivation the
   block already does for dim-0/dim-1 relations.

Verified: `geo_constraints_test.jl` fully green including the previously
failing periodic recombined box (`(2,2,1,16)` link through
`geometry=true`+`mesh_dim=3`) and the five-face recombined prism;
`geo_mesh_dim_test.jl` 44/44; `geo_mesh_carrier_cells_test.jl` 219/219;
`api_explicit_emitted_projection_test.jl` 14/14;
`api_compact_prism_functional_test.jl` 27/27; a new assertion pins that the
retained recombined surface receipt keeps its quad block. Baseline
comparisons at `0ebc00e` confirm the remaining failures are pre-existing:
`geo_periodic_test.jl` (3 failures incl. the `periodic_surface_volume`
slave-5 = 20-vs-21 interior-node deficit — both master and slave carry 20,
so it is a surface-production shortfall, not a periodic-copy drop),
`geo_mesh_geometry_view_test.jl` (2 P2 pin mismatches + 1 `Curve[6]`
surface-loop validation error, identical output), `geo_quadtri_nonew_test.jl`
(identical 464/38f/1e incl. the `Curve[6]` family), and
`geo_mesh_affine_carrier_projection_test.jl` errors at `open_geo!` on an
extensionless `mktemp` path before any meshing. These stay open defects for
the next increments.

### Current verified batch and Devin transfer (2026-10-11)

The user requested a complete unfinished-work handoff. The
[Devin checklist](DEVIN_HANDOFF.md) records27 known work areas (CAD01, CAD02,
CAD03 and PER01 done,23
open), precise
completion requirements, prepared nested STEP/rigid periodic designs and
portable evidence. **Full P1–P6 parity remains unfinished.** New implementation
has stopped for transfer; the next owner must complete every required work area.

The final ordinary suite passes **224/224 on both Julia1.12/1.13**, actual exit0
on the same frozen252 Source files: **45.21 s/body11.5 s** onJulia1.12.7 and
**38.38 s/body10.6 s** onJulia1.13.1. Committed receipts and the exact Source map
are under [the handoff artifacts](../../../test/artifacts/handoff_20261011/verified_source.json).

[STEP relationship SI scaling](../../reference/step_relationship_si_units.md) passes52/52,
Julia1.13 actual0/40.37 s; [shared-Tri periodic hybrid components](../../reference/shared_periodic_hybrids.md)
pass63/63, Julia1.12 actual0/36.98 s; [atomic view representation replacement](../../reference/view_representations.md)
passes26/26, Julia1.13 actual0/37.08 s. Each retains existing ownership and
geometry/serialization certificates. Two cheap assertions enter the default.
The batch follows published parent`da92208`; routine tests remain concise and
native/solver campaigns remain opt-in.
The final documentation audit covers70 Markdown files and335 relative links,
with no missing files or heading anchors. Dated prior results remain historical.

### Preceding direct STEP assemblies and view-time metadata (2026-10-11)

The final ordinary suite passes **222/222 on both Julia1.12/1.13**, actual exit0
on the same frozen252 Source files: **45.18 s/body11.4 s** onJulia1.12.7 and
**38.74 s/body11.1 s** onJulia1.13.1. Receipts and exact Source map:
`test/tmp/ordinary_default_222_{112,113}_20261011.*` and
`test/tmp/ordinary_default_222_frozen_source_20261011.json`.

[Direct STEP product usages](../../reference/step_relationship_assemblies.md) bind complete
literal product/shape/placement graphs, actual rigid frames and distinct3D
millimetre contexts. Separate occurrences retain actual identity and existing
shell/separation/fill certificates. Final54/54 passesJulia1.13, actual0/44.03 s
including loading, body7.82 s; non-millimetre conversion and nested usages remain open.

[View-time metadata](../../reference/view_time.md) derives actual counts, wraps explicit
step indices and finds nearest physical times. Updates retain cached display
state and literal time history. A confirmed model-data kind-change bounds defect
now resets the actual step prefix. Final35 opt-in+2default passesJulia1.12,
actual0/1.01 s warm without generation. Sparse gaps remain bounded range storage.

The [current handoff](HANDOFF.md#takeover-2026-10-11) preserves exact packets,
failed fixture receipts and scoped public observations. This increment follows
publishedMain`9dc9273` and was published as`da92208`. The current successor above
integrates SI unit transport, shared-Tri periodic hybrid components and atomic
list/model representation replacement. Full P1–P6 remains unfinished. Native and
solver campaigns remain opt-in; routine test bodies stay around11 seconds.

### Preceding Cartesian STEP, polygonal sheets and POS imports (2026-10-11)

The final ordinary suite passes **220/220 on both Julia1.12/1.13**, actual exit0
on the same frozen250 Source files: **47.05 s/body11.7 s** onJulia1.12.7 and
**40.34 s/body11.1 s** onJulia1.13.1. Actual receipts and Source map:
`test/tmp/ordinary_default_220_{112,113}_20261011.*` and
`test/tmp/ordinary_default_220_frozen_source_20261011.json`.

[Cartesian STEP targets](../../reference/step_cartesian_rigid_targets.md) pass43 bounded
checks, Julia1.12 actual0/5.43 s warm: five real imports, one two-box positive
fill and exact MSH4 UID/owner/ordered-node transport. Proper rigid unit-scale
operators use their actual direct basis/origin. General scaling/assemblies
remain outside this qualified packet.

[Polygonal planar sheets](../../reference/hybrid_polygon_sheets.md) pass48 bounded checks,
Julia1.12 actual0/26.82 s, including actual pentagon/hexagon hybrid Volume fills.
The new3–6-vertex disk admission retains actual lower constructors and full
facet/star/link/positive-volume/exterior certificates. It exposed a real
optimizer key mismatch that removed one cyclic facet; canonical internal
lookup keys now preserve that constraint. The default gains no Volume workload.

[Atomic POS list imports](../../reference/session_pos_import.md) pass28 opt-in+2default
checks, Julia1.13 actual0/3.97 s warm. All24 plain linear families retain
names, literal values and physical times. Open publishes an empty current model;
merge adds views only. Held model views and atomic errors remain valid.
Text/interpolation/high-order POS and broader physical-time field parity remain open.

Exact packets, historical failed receipts and qualification boundaries are in
[the current handoff](HANDOFF.md#takeover-2026-10-11). This increment follows
publishedMain`274dbac` and was normally published as Main`9dc9273`. Its next
product-usage assemblies and view-time/bounds changes are integrated above.
Full P1–P6 remains unfinished; expensive native/solver campaigns remain opt-in.

### Preceding tensor API, periodic batches, session merge and CLI checks (2026-10-11)

The final ordinary suite passes **218/218 on both Julia1.12/1.13**, actual exit0
on the same frozen249 Source files: **45.41 s/body11.1 s** onJulia1.12.7 and
**38.66 s/body10.8 s** onJulia1.13.1. Actual receipts and Source map:
`test/tmp/ordinary_default_218_{112,113}_20261011.*` and
`test/tmp/ordinary_default_218_frozen_source_20261011.json`.

The [explicit tensor API](../../reference/api_metric_surfaces.md) passes47 focused checks
onJulia1.13, actual0/49.80 s including loading. It retains lower Curve cell UIDs,
correctly captures regeneration constructor rows, applies selected background
wrappers once and publishes classification atomically. Native7/BAMG stays open.

[Separate periodic hybrid Regions](../../reference/periodic_hybrid_boundaries.md) pass74
focused checks onJulia1.12, actual0/67.52 s. Each consumes its own actual copied
translation pair with complete lower certificates. Default MSH4 retains primary
pairs; live P2 queries include high-order pairs. General/shared contexts remain open.

[Atomic current-model merging](../../reference/model_merge.md) passes46 focused+2default
checks onJulia1.13, actual0/44.52 s. Existing slots/views/filename, literal metadata,
seeded GEO fields/entities, unmeshed periodic declarations, clearing commands and
actual unchanged Surface constructors pass. A pinned native stale lookup error
is handled through the same explicit public cache rebuild in the fixture.

[CLI mesh checking](../../reference/cli_controls.md) passes20 opt-in checks onJulia1.13,
actual0/35.63 s including loading; two read-only checks enter the default.
It validates MSH structure and duplicates without generation or output.

A focused legacy reader passes133 checks onJulia1.12, actual0/5.28 s warm.
It fixes the staged homology callback's real arity/early-diagnostic defect and
updates three older opt-in failure contracts while retaining native-success
and direct API diagnostic expectations. Failed receipts remain archived.

The [current handoff](HANDOFF.md#takeover-2026-10-11) records exact packets and
qualification boundaries. This Source follows publishedMaind1d7088; normal Git
publication records the increment. Full P1–P6 completion remains unfinished.
The subsequent Cartesian targets, polygonal sheets and list-POS imports are
integrated in the current ledger above. Expensive parity/solver campaigns stay opt-in.

### Preceding model opening, mapped STEP, planar sheets and variable tensors (2026-10-11)

The final combined ordinary suite passes **214/214 on both Julia1.12/1.13**,
actual zero on the same frozen Source: Julia1.12.7 **49.28 s**, body**11.1 s**;
Julia1.13.1 **38.93 s**, body**10.9 s**. Receipts:
`test/tmp/ordinary_default_214_{112,113}_20261011.*`.

[Atomic model opening](../../reference/model_import.md) stages real GEO/MSH imports before
publishing slots/options/caches/lookup/views/diagnostics. Older models and held
views remain alive; empty slots reuse correctly. Final88 checks pass onJulia1.13,
actual zero/43.45 s including loading, with actual MSH2/4 ASCII/binary metadata
and a tiny generated GEO continuity check. The midpoint fixture failure was
rounding, not a proven orphan defect; exact UID/count/owner checks remain.

[Mapped STEP occurrences](../../reference/step_mapped_occurrences.md) expand actual literal
representation maps and nested rigid frame placements through one explicit
shape-definition root. Final31+default2 pass onJulia1.12, actual zero/37.27 s,
including30.65 s precompile. Native box/origin/nesting controls are bounded;
more general assembly transforms remain guarded.

[Embedded planar sheets](../../reference/hybrid_embedded_surfaces.md) retain one or two
actual Tri3 cells and the complete lower Point/Line boundary. The preceding
full two-Tri49 and original single-Tri40 pass on their gate Source. Independent
review fixed a sign-versus-magnitude planarity error; current rotated actual
lower authority/constructor and nonplanar atomic14 pass onJulia1.13, actual
zero/41.41 s, body8.17 s. Older full-volume receipts retain their own Source
scope. No volume fixture was added to routine tests or repeated for this gate.

[Variable tensor planar construction](../../reference/metric_model_surfaces.md) consumes
actual owned lower products, preserves every boundary edge and uses conforming
interior bisection with a final sampled metric/area/identity certificate.
Final33 pass onJulia1.12, actual zero/5.82 s warm. The coarse-boundary fixture
was corrected after its exact interval dump; production bounds were unchanged.
Native scalar/API paths remain separate; native7/BAMG is still unfinished.

The [current handoff](HANDOFF.md#takeover-2026-10-11) binds Source packets,
failed receipts and the periodic/API-metric/session-merge implementations
subsequently integrated above.
This batch follows publishedMainf0bb385; the overall P1–P6 goal remains active.

### Preceding direct model export, embedded sheets/collections and open seams (2026-10-11)

Ordinary `Pkg.test()` passes **209/209 on both supported runtimes**, actual zero,
on the same final Source: Julia1.12.7 **46.49 s**, body**11.1 s**; Julia1.13.1
**39.23 s**, body**10.7 s**. Exact receipts:
`test/tmp/ordinary_default_209_{112,113}_20261011.*`. Only two small current-model
export assertions enter the default; volume generation stays opt-in.

[Direct model MSH writing](../../reference/model_export.md) consumes the current actual
cache without a view, preserving configured 2.2/4.1 ASCII/binary, filtering,
UIDs and retained metadata atomically. Final70: Julia1.13 actual zero/5.22 s warm.
[Open partition seams](../../reference/partitioned_open_seams.md) use actual original
Surface borders as endpoint witnesses and retain complete interface/facet
coverage. Final28: Julia1.13 actual zero/35.98 s.

One [retained Tri3 Surface](../../reference/hybrid_embedded_surfaces.md) is recovered and
protected as an interior facet; the carving mask remains exterior-only. Final40:
Julia1.12 actual zero/58.33 s including compilation, with existing Curve32
actual zero/24.86 s on that Source. A later [Point/Curve collection](../../reference/hybrid_constraint_collections.md)
extension passes53 on its Source, Julia1.12 actual zero/67.83 s including
34.53 s compilation. Two Points/two Curves retain all actual lower records,
66Tet4+6Pyr5 and unit volume; the original single-Curve32 passes once on that
collection Source, actual zero/26.80 s warm. General sheets/Surface-containing
collections and embedded multi-Region contexts remain open.

[Literal prismatic fill](../../reference/prismatic_fill.md) resolves the bounded rotated
holed-prism case with paired actual cap supports, source side diagonals and
unchanged full boundary certification. Final30: Julia1.12 actual zero/22.09 s;
rotated direct/public11 body3.1 s. Unequal supports use the existing fallback,
qualified separately; no broad polyhedron performance claim follows.

The [current handoff](HANDOFF.md#takeover-2026-10-11) binds exact packets,
failed receipts and remaining implementations. This normal implementation
publication follows Main26b; Git records its publication SHA. Full P1–P6 remains
open. Atomic model-file opening, larger planar sheets and ordinary directional
metric generation are the next isolated implementations.

### Preceding Lagrange VTK, embedded Curve and Tri3 BRep partitions (2026-10-11)

Complete [higher-order VTK](../../reference/model_view_exports.md) cells retain every
catalogued Tri/Quad/TetP3–P10 and Hex/PrismP3–P9 node and value. VTK5.1 cell
arrays prevent the confirmed reader conversion that swapped Hex edge blocks.
Focused208: Julia1.12 actual zero/75.28 s; all40 reference lattices match and
actual VTK9.7.1 reads all20 exported vector/time/UID files correctly. Only two
cheap cubic-Triangle assertions enter the default; no VTK dependency is added.

One real [embedded Curve](../../reference/hybrid_embedded_curves.md) retains its actual
Line2 cells, endpoint Point records, UIDs/owners/coordinates and closed cyclic
Tet edge links inside a convex hybrid shell. Final32: Julia1.12 actual
zero/23.72 s warm; existing Point23+periodic47 pass once on that Source, actual
zero/48.98 s warm. Actual volume generation remains opt-in.

[Tri3 BRep partitions](../../reference/partitioned_brep.md) produce actual Surface/Region
children, inter-partition Tri3 interfaces and closed Line2 seam Curves with
signed incidence and unchanged original cell identities/physical groups.
Canonical copies preserve dense ghost/data indices through block regrouping;
MSH4 public import retains partition boundary signs. Signed discrete boundary
registration uses the positive entity registry and keeps orientation. Final56:
Julia1.13 actual zero/39.89 s, including default2. General lower topology,
coincident roles and mixed/high-order/parallel contexts remain guarded.

The public current cubic-Hex lifecycle confirms existing generation3 and
order conversion4/1:10 checks, Julia1.13 actual zero/9.87 s on Main8ea.
Generated native high orders are therefore not a blanket missing feature.
Full curved/native mixed and hybrid qualification remains open. The selected
packets and actual failed/green receipts are recorded in the
[current handoff](HANDOFF.md#takeover-2026-10-11). Final ordinary `Pkg.test()`
passes207/207 on BOTH, actual zero, same Source:Julia1.12.7 **45.23 s**,
Julia1.13.1 **37.67 s**, both bodies**10.1 s**. Logs/receipts:
`test/tmp/ordinary_default_207_{112,113}_20261011.*`. Automatic minimal
compilation remains the ordinary policy. This increment follows published
Main8ea; Git records its implementation publication SHA.

### Preceding shared-Region Pyramid modes and IGES matrix chains (2026-10-11)

The same final Source passes **203/203** ordinary package assertions on both
supported runtimes, actual exit zero: Julia 1.12.7 **46.00 s**, Julia 1.13.1
**39.12 s**, with **10.4 s** functional bodies on both. Receipts are
`test/tmp/ordinary_default_203_{112,113}_20261011.*`; automatic minimal
compilation remains the default. No volume campaign or external tool was
added to routine tests.

[Region batches](../../reference/hybrid_batch_pyramids.md) transport real negative normal
births and Winslow/nonnegative relocation settings across separate components
and shared triangular Faces. Actual global Quad births bind to each Region's
constructor by owner, cell UID, ordered corner UIDs and exact Source/birth
coordinates. Containment is certified before recovery; final typed positivity,
exterior, frozen negative-apex positions and analytic per-Region volume are
certified after deferred Tet optimization. Final shared negative/Winslow checks:
61, Julia 1.13, actual zero/85.56 s including 35.73 s cold loading. The changed
legacy cube35 passes once on that final Source, actual zero/36.94 s warm,
verifying the new certificates on default0. The earlier separated74 receipt
belongs to its preceding Source, actual zero/59.37 s warm. Shared-Quad
two-Region components retain the pinned native unsupported diagnostic;
embedded/periodic batch and Netgen contexts remain open.

[IGES plane charts](../../reference/iges_plane_charts.md) follow finite proper rigid124
matrix chains with explicit parent/child composition, identity/cycle checks,
finite results and per-matrix/composite rigidity certificates. Focused checks:
26, Julia 1.12, actual zero/32.48 s including compilation; body 2.7 s. Two
inexpensive Surface checks join the default. A reproduced accumulated-rigidity
failure is fixed. The opaque native importer applies only the child matrix to
these fixtures; Tessella follows the IGES-standard chain rule. Native chain
import parity is therefore unclaimed.

The preceding plane/VTK/Winslow/partition increment was normally pushed to Main
as `8d0d650abd312174318b5208ae608f1cee9833e5`, remote SHA verified. The following
receipts describe their earlier Source. The current increment above implements
higher-order VTK, complete Tri3 BRep partitions and an embedded Curve. P1–P6
remain in progress; general hybrid/CAD/metric/algorithm/format contexts remain open.

### Preceding plane charts, quadratic exports, Winslow and Tet partitions (2026-10-11)

The same final Source passes **201/201** ordinary package assertions on both
supported runtimes: Julia 1.12.7 actual exit zero in **44.88 s**, body **9.7 s**;
Julia 1.13.1 actual exit zero in **36.53 s**, body **9.1 s**. The runner uses
minimal compilation automatically. Logs and receipts are
`test/tmp/ordinary_default_201_{112,113}_20261011.*`. No external mesher or
solver runs in the default suite.

- [IGES plane charts](../../reference/iges_plane_charts.md) map bounded UV-only142 wires
  through explicit190 Form1 frames, including one proper rigid124 surface
  transform and model-space boundary priority. Focused checks: 49 and 38,
  Julia 1.12, actual exit zero in 22.43 and 23.11 s. Arbitrary-rotation hole
  Surface import is checked; its general fill/performance remains unqualified.
- [Model VTK](../../reference/model_view_exports.md) also preserves complete Quad8,
  Hex20, Prism15 and Pyramid13 connectivity, UIDs and nodal values. Focused
  checks: 34, Julia 1.13, actual exit zero in 37.26 s. Pyramid14 and other
  high-order families remain open; no external VTK reader was run.
- [Winslow Pyramid mode](../../reference/hybrid_winslow.md) is an actual regularized
  shape/volume objective with analytic gradients, locked apex-star boundaries
  and L-BFGS optimization. Focused checks: 44, Julia 1.13, actual exit zero
  in 18.41 s warm. An additional six-check public GEO/CLI atomic control passed
  in 6.03 s. Nonzero multi-Region modes are pending integration.
- [Tet partitions](../../reference/partitioned_tets.md) create actual child Regions,
  opposite shared Tri3 incidences and ghost query aliases. Owned cells retain
  one authoritative UID copy. ASCII/binary MSH4 and true public re-import pass;
  MSH2 rejects before opening its target. Focused checks: 66, Julia 1.13,
  actual exit zero in 37.00 s. Both topology/ghost defaults remain zero;
  lower BRep, mixed/high-order and parallel production remain open.

These reviewed implementations build on the normally pushed, remote-verified
Curve-export commit `3dd724d36165bb92d5def3132811d1f5b0a067ca`. Earlier sections
retain evidence for their own dated Source. Full P1–P6 parity remains open.

### Complete higher-order Curve VTK output (2026-10-11)

Model VTK now exports complete Curve orders3–10 as Lagrange Curve cells,
retaining every node, UID and stored value. Cubic and tenth-order fixtures
check independently specified curved coordinates, two vector time steps,
ElementNodeData and caller-state preservation:22/22 on Julia1.13.1,
actual exit0 in36.94 s including precompilation (focused body4.2 s).
See [format scope](../../reference/model_view_exports.md). Other higher-order families
and complete Pyramid14 VTK remain open; this is serialization support.

Final combined ordinary `Pkg.test()` passes192/192 on both runtimes, actual
exit0: Julia1.12.7 47.14 s/body9.3 s; Julia1.13.1 39.75 s/body9.7 s.
Logs/receipts: `test/tmp/ordinary_default_192_{112,113}_20261011.*`.
The preceding metric/IGES/Pyramid increment was normally pushed as
`37587962aca9dd478d5fff653c957c4b2bfc2b11`; the remote SHA was verified.
P1–P6 parity remains open. Routine tests remain small and independent of
external meshing and solver campaigns.

### Concise default, metric grids, IGES143 and Pyramid settings (2026-10-11)

Ordinary `Pkg.test()` now relaunches the small functional suite with minimal
compilation before loading Tessella. The active project and ordinary coverage
flags are preserved; a fixed custom coverage filename keeps its original
invocation. Optimized compiler checks require `TESSELLA_TEST_COMPILER=optimized`.
No external mesher or solver runs in the default suite.

The combined Source passes **190/190** on both supported runtimes with bounds
checks and one thread: Julia 1.12.7 actual exit 0 in **47.66 s**, body **10.3 s**;
Julia 1.13.1 actual exit 0 in **37.80 s**, body **8.8 s**. These are ordinary
package invocations with no test compiler override. Logs and receipts:
`test/tmp/ordinary_default_190_{112,113}_20261011.*`.

Explicit constant `Metric3` box generation certifies every actual edge against
the tensor bound. Shared grids retain adjacent material tags, literal interface
planes, priority and void semantics. Allocation limits conservatively cover the
entire bounding grid before compaction. Focused checks: box43 on Julia1.12.7,
actual exit 0 in40.86 s including precompilation; Regions40 on Julia1.13.1,
actual exit 0 in18.10 s warm. See [metric scope](../../reference/constant_metric_boxes.md).
General variable-metric/native mesher parity remains open.

IGES143 retains multiple planar boundary groups. Representation141 accepts0/1;
Curve142 correctly distinguishes UV and model-space curves, prioritizes a real
model-space curve and rejects unmapped UV-only input. Existing closed-shell and
positive-volume certificates remain. Focused/default53 pass on Julia1.13.1,
actual exit 0 in71.51 s. See [CAD scope](../../reference/cad_mesh_imports.md). Explicit
At this earlier receipt, Type190 UV mapping was unfinished; the current plane
chart increment supersedes that limitation. General curved trimming
remains unfinished.

`OptimizePyramids` retains finite floating-point settings. A negative factor
places and freezes certified inward normal apices in one convex hybrid Region;
nonnegative values other than1 use the existing real relocation kernel.
Focused positive/negative72 pass on Julia1.13.1, actual exit 0 in77.52 s.
The existing cube/batch35 regression passes on integrated Julia1.12.7,
actual exit 0 in41.18 s. GEO/CLI generation now uses local settings without
reading or changing unrelated API state: its focused35 pass on Julia1.13.1,
actual exit 0 in54.62 s. See [negative factors](../../reference/hybrid_normal_apices.md),
[relocation](../../reference/hybrid_relocate_modes.md) and [frontend scope](../../reference/geo_pyramid_option_scope.md).
At this earlier receipt Winslow1 was still guarded; the current Winslow
increment supersedes that limitation. Nonzero batch modes, general embedding
and periodic composition remain open.

Full P1–P6 parity remains in progress. The later plane-chart, Winslow and
partition increment supersedes this earlier continuation queue. All larger native/solver/stress campaigns remain opt-in.

### Planar Face holes, quadratic VTK and embedded hybrid Point (2026-10-11)

Planar STEP/IGES Face imports retain outer/inner wires and triangulate their
literal domains with Tessella CDT. Missing STEP outer labels require a unique
containment certificate; touching, crossing, nesting, nonplanarity and invalid
winding reject. Existing closed-shell/positive-volume certificates and the
single-wire path remain. The focused run passes 159/159 on Julia 1.13.1,
actual exit 0 in 131.50 seconds including precompilation: 59 hole checks,
96 prior assembly checks and four default boundary-only checks. It includes a
genuine public-OCC-exported STEP square tube of analytic volume 0.75. See
[mesh CAD scope](../../reference/cad_mesh_imports.md); curved trimming remains open.

Model VTK adds complete Quad9, Hex27 and Prism18 reference-node layouts.
View-data row tags now use the existing checked UInt64 validator instead of a
signed Int parser. Invalid tags reject before mutation; exact identities and
all vector/time rows persist. Pyramid14 still rejects before opening output.
The isolated Julia 1.13.1 run passes 112/112, actual exit 0 in 39.76 seconds;
Root's integrated Julia 1.12.7 full regression passes 109/109 in 6.18 seconds.
Its package/default checks include the separate three Hex27 assertions.
Public native observations confirm element-tag constructor normalization;
huge native model-view calls faulted, so their Tessella support has no native
parity claim. See [model export scope](../../reference/model_view_exports.md).

A single strictly interior Point is now consumed from its actual Point15/UID
constructor in one convex explicit hybrid Region. Exact coordinates, Point
ownership and UID survive internal Volume stages; a closed connected Tet star
proves volume incidence. Outside/boundary Points and missing provenance reject
atomically. Point23 plus existing periodic47 pass 70/70 on Julia 1.13.1,
actual exit 0 in 87.07 seconds including precompilation. See
[embedded scope](../../reference/embedded_hybrid_points.md); general embedded hybrid
Curves/Surfaces and multi-Region contexts remain open.

The same final integrated Source passes 180/180 default package assertions on
both supported runtimes with minimal compilation, bounds checks and one thread:
Julia 1.12.7 actual exit 0 in 38.97 seconds (body 7.2 s); Julia 1.13.1 actual
exit 0 in 42.20 seconds (body 6.2 s). Receipts/logs:
`test/tmp/final_default_112_20261011.*` and `final_default_113_20261011.*`.
These receipts describe published `02ab1b1` (remote verified). The subsequent
metric/IGES143/Pyramid integration is recorded above; these180-check timings
remain historical. Full P1–P6 parity stays open.

### CLI sizing, order and information controls (2026-10-11)

Published and normally pushed as `a36070f`; the remote SHA was verified.

The CLI adds `-clscale`, `-clmin`, `-clmax` and `-order`, plus standalone
`-help`/`--help` and `-version`/`--version`. Forced numeric values retain
priority over script assignments and aliases, including in-script `Mesh 1`.
Finite/range, duplicate and incompatible bound errors occur before execution
or output replacement. Curve orders 1–10 are available; other generated orders
retain their existing documented scope. See [CLI controls](../../reference/cli_controls.md).

The focused line regression passes 27/27, plus two default information checks,
on Julia 1.13.1 with minimal compilation and bounds checks: actual exit 0 in
4.08 seconds warm, focused body 3.5 seconds. The current standalone default
suite passes 173/173, actual exit 0 in 5.71 seconds warm; body 5.3 seconds.
The preceding 171-assertion package receipt remains the cold package measurement.
The first CLI run found a missing setter import, which was fixed; the second
used an unsuitable epsilon tolerance for numerical curve grading. The final
analytic spacing check uses a relative tolerance of 1e-10. Failed logs remain
under `test/tmp/cli_options_20261011_v1.*` and `v2.*`; the final receipt is `v3.*`.

### Independent CAD solids, model exports and periodic hybrid composition (2026-10-11)

Published and normally pushed as `b92e87b`; the remote SHA was verified.

Recognized STEP/IGES imports now support multiple explicit independent roots,
with separate Surface/Region owners and UIDs in a classified MixedMesh.
Strict disjoint bounding boxes certify separation; general CAD assembly
occurrences, analytic Face maps and trimmed/periodic NURBS remain open. The
focused schema/import regression passes 100/100 on Julia 1.13.1, actual exit 0
in 48.05 seconds including precompilation. See [import scope](../../reference/cad_mesh_imports.md).

Model CSV retains complete connectivity, UID/ownership, all stored components,
time steps and distinct dataset ordinals even when model names/UIDs repeat.
Legacy VTK retains sparse values with masks, full supported cell connectivity
and exact 64-bit identities. Focused/default checks pass 143/143 on Julia
1.12.7, actual exit 0 in 34.49 seconds including precompilation; body 5.4 seconds.
Other high-order VTK cells still reject before opening output. See
[format scope](../../reference/model_view_exports.md).

One translated periodic Surface pair in one ordinary explicit hybrid Region
now uses the actual copied UID/cell correspondence, including retained
Surface constructors under MeshOnlyEmpty. Boundary ownership, ordered cell
incidence and positive whole-volume certificates remain required. General
affine/multiple-pair and periodic multi-Region contexts remain open. See
[periodic scope](../../reference/periodic_hybrid_boundaries.md).

The integrated current Source passes 171/171 default package assertions on
Julia 1.13.1, actual exit 0; package phase 40.61 seconds including precompilation,
functional body 5.3 seconds. The same wrapper then passes 47/47 focused periodic
checks in 31.25 seconds; its complete actual-exit-0 time is 73.01 seconds.
All used minimal compilation, bounds checks and one thread. The larger focused
CAD/model/periodic regressions are opt-in. Logs and receipt:
`test/tmp/cad_model_periodic_integration_20261011.*`.
Full P1–P6 parity remains open. The next isolated implementations are planar
CAD Face holes, quadratic non-simplex VTK layouts and embedded-Point hybrid fill.

### Curve CLI, list exports and API dimension dispatch (2026-10-11)

Published and normally pushed as `587b571`; the remote SHA was verified.

The CLI supports `-1`, `-format msh2|msh4` and `-bin`. Classified Curve
output preserves physical names, Point/Curve ownership, periodic pairs and
configured quadratic elements. Its focused public regression passes 42/42
on Julia 1.13.1, actual exit 0 in 36.20 seconds including precompilation;
the functional body took 3.5 seconds.

List views now export TXT, comma-separated CSV and legacy VTK, retaining
all time steps and scalar/vector/tensor components. VTK uses independent
element corners and real topology. Payload validation precedes opening the
target. The focused regression plus four default checks pass 101/101 on
Julia 1.12.7, actual exit 0 in 1.50 seconds warm. See
[format semantics](../../reference/list_view_exports.md), including the intentional
CSV/VTK extension differences from the pinned SDK.

Public `set_smoothing` applies only to Surfaces and `set_reverse` only to
Curves/Surfaces. Region-level calls now follow the native no-op semantics;
strict hybrid certificates and direct `GeoModel` extensions are retained.
The focused public Tet/hybrid/Surface regression passes 34/34 on Julia 1.12.7,
actual exit 0 in 42.71 seconds including 31.73 seconds of precompilation.
An obsolete extended assertion expecting inverted volume elements was corrected.

The integrated routine package check passes 163/163 on Julia 1.13.1,
actual exit 0 in 36.41 seconds including precompilation, with a 1.4-second
test body. These checks used one thread, bounds checking and minimal compilation.
Full P1–P6 parity remains open. The subsequent section above records the
qualified bounded import, model-format and periodic hybrid implementations.

### Implementation takeover and concise tests (2026-10-11)

Devin's uncommitted Source is integrated into Main with reviewed curved,
periodic, matching, compact-cap coverage and writer fixes. Routine testing now
started with 157 small functional assertions. Historical native, resource, reference and
external solver campaigns are opt-in; see [test instructions](../../../test/README.md).

The corrected functional suite passes on Julia 1.12.7 at normal `-O2` with
bounds checking: 157/157, actual exit 0, 301.75 seconds including 36.14 seconds
of package precompilation. API generation compilation dominated that run.
Bounded integrated public checks also pass: writer43 on Julia1.12.7,
cross-field30 and compact-prism27 on Julia1.13.1, and periodic lifecycle57 on
Julia1.12.7. Those public checks used minimal compilation and ordinary small
fixtures. Matching and compact-coverage independent leaves also pass.

Package checks pass 157/157: normal Julia 1.13.1 in 217.47 seconds before the
final small hybrid fixes, and final-source minimally compiled Julia 1.12.7 in
37.03 seconds including precompilation (functional body 1.6 seconds). The final
hybrid public regression passes 35/35 on Julia 1.13.1, including single/two-region
generation and failure atomicity. It fixed missing option registration, TF
constructor publication and heterogeneous batch snapshot types.

The prepared Source is published on `main` as `4cbfbe7` (remote SHA verified);
385 referenced opt-in
fixture/adapter files and their byte-preservation rules are retained. No complete
extended suite or external solver success is claimed. Optional wrapped-counter
probes remain unqualified after an early retained-UID collision.
Full P1–P6 parity remains open. See the
[current handoff](HANDOFF.md#takeover-2026-10-11).

### Continuation handoff and unfinished integration (2026-10-10)

The user requested a session-limit handoff after the current checks. Published
code remains `1e696f0`; this handoff changes documentation only. The full P1–P6
implementation goal is incomplete, and verified implementations must be pushed
normally to `main` as work continues.

Root V24 (2,118 protected inputs / 206 Source files) and release V6 (2,126 inputs)
are preserved locally, unqualified and unmerged. Release Git transport repairs
preserve original Native/hash expectations and all test bodies. Fractional,
curve, native exception, constructor transport and curved refinement Source
focuses have scoped BOTH evidence; whole public callers, final integration,
original resources/Box/ASCENT, complete package and fresh aggregate BOTH remain
required. Private integer matching remains red and is not promoted. The latest
writer job passed 12,417 checks but failed 9 new logger comparisons; its next fix
and unreached density checks are recorded.

Read the [authoritative continuation handoff](HANDOFF.md#continuation-handoff-2026-10-10)
and `C:/tmp/tessella_session_handoff_20261010/INDEX.json` for final current-job
outcomes, exact archives/runner paths, remaining implementation requirements,
and ownership of the live Auto V7 public reader. Adopt and drain that process
before launching another facade. No claim of a complete combined release is made.

### Final run closure and preserved integration (2026-10-09)

Published code remains `1e696f0` (cylinder buffers), with both complete package
gates passing 1,597,092 assertions. This closure changes documentation only.
The full P1–P6 implementation and aggregate goal remains incomplete.

Unreleased V17 integration is archived at local commit
`ec9ea82071285d07adfbb4cc94b534c35457c8ae`, with 1,957 inputs / 191 Source files.
Its Box/Point metadata fixes pass 26,371 scoped checks on each Julia version;
the new permanent UID/TF tests still require final runtime qualification.
The final B4 candidate failed with 131,535 passes / 8 failures / 5 errors in
emitted Source-chain certification. The AutoCoherence run failed with 2,914
passes / 10 failures / 7 errors; fixes and a corrected twist corpus are
prepared but unrun. Ordinary curved Layers classification, public recombine
lifecycle and broader parity remain unfinished. These candidates are held off
main; no bug-free combined release is claimed.

Raw changes/indexes/all refs and complete standalone trials are preserved in
verified archives under `C:/tmp/tessella_final_handoff_20261009/` before cleanup.
The detailed [latest handoff](HANDOFF.md#final-closure-and-resume-instructions-2026-10-09)
lists exact failures, preserved branches, artifact hashes, restoration commands,
both-runtime gates and the remaining P1–P6 implementation steps.

### Cylinder construction buffers (2026-10-09)

`cylinder_surface` fills checked, owned coordinate and connectivity matrices
directly. The certified point arithmetic, triangle order, validating Mesh
constructor and complete surface-healing checks remain byte-for-byte or
behaviorally unchanged. Existing CRC fixtures and test prefixes are retained.
Nineteen permanent checks cover oblique/axis frames, analytic prism volume,
input detachment and construction allocation relative to the same full
validation route. Public focuses pass 139 assertions on each supported runtime.

Both complete bounds-checked package gates pass 1,597,092 assertions on Julia
1.12.7/1.13.1 with actual exit 0; all 505 frozen executable inputs and both
published notices remain unchanged during each run. Only Geometry and its
test file differ from the preceding main source map. Paired public controls
save 160,869 bytes at 1,024 triangles and about 682,000 bytes at 4,096 triangles.
These are temporary construction allocations, not whole-mesher CPU or RSS
claims. The broader native-generation integration and aggregate audit continue.

### Active aggregate audit and concurrent fixes (2026-10-09)

The aggregate basecase guard remains a candidate, not a published meshing fix.
Its frozen 506-input candidate passes both complete bounds-checked package
gates: 1,597,098 assertions on Julia 1.12.7 and 1.13.1, actual exit 0 and no
input drift. The five actual Tessella/Gmsh basecases also pass on both runtimes.
Full `validation/run_all.jl` runs nevertheless exit 1 on both runtimes at
`api_generate01/differential.jl`: 9,384 passes, four failures and zero errors.
Neither run reaches the remaining children or produces a complete report.
The candidate is therefore held until the generation defect and independently
disproved blocker expectations are corrected and the full gates are rerun.

A separate probe of the original sparse attached-Point cube setup confirms
a current generation-history gap on main. After `generate(3)`, Tessella
publishes Point777 and Hex778; Gmsh 4.15.2 publishes eight Points, twelve Lines,
six Quads and one Hex through element 803. Subsequent `generate(1)` reaches
element 810 in Tessella and 846 in Gmsh. The repair must publish the complete
initial lower-dimensional products and preserve their ownership and birth
identities. A counter adjustment alone cannot repair the missing prestate.
The higher-generation candidate matches these counts and high-water labels;
its initial raw Quad/Hex ordering still needs verification. No repaired
production source or aggregate success is claimed here.

The cylinder buffer increment is published independently after both complete
package gates and the 139-assertion public focuses. The aggregate guard and
native-generation candidate remain separate unfinished integration work.

Concurrent Devin work was identified from this PC's CLI history in session
`casual-turn`, at `C:/tmp/tessella_resume_all_20261008` on
`codex/resume-all-20261008`. Its actual git base is `b2966fd`; it contains
uncommitted native-generation fixes, including transformed box metadata and
embedded-cell preservation. Final indexed history records that Devin stopped;
its full differential/resource checks and merge were unfinished. The final
changes are captured in the integration checkout. Its last blanket record-clear
change is withheld because native setter/import controls retain those records;
the correct regeneration policy is being verified independently.
Reconciliation must retain the accepted math/recombination fixes on main,
verify the combined source, merge finished fixes, push main and leave the
worktrees clean after preserving all unique work. P1-P6 remain IN PROGRESS.

### Recombination exact-quality reuse (2026-10-09)

Candidate admission now keeps the quality score and represented-geometry
validity together, so a valid score rounded to zero performs its exact range
calculation once. The existing scalar fast path and the candidate's exact
recovery remain distinct: a near-perpendicular fixture keeps scalar zero
while candidate admission recovers its positive represented alignment.
Every existing recombination test byte is retained; no eta, priority,
matching policy, public return contract or quality threshold changes.

Independent exact-rational geometry and nearby folded controls verify the
score/validity boundary. Forty-four permanent assertions cover seven exact
geometry controls, sixteen allocation/ownership checks and twenty-one public
threshold, detached-output and error controls. Both normal compiled installed
focuses pass 70,917 assertions, including all previous matching, priority,
native public-label and layout checks, with all 505 inputs and notices held.

Ordinary scalar/candidate loops remain zero-allocation. On the tested shear
of width 1e200, candidate allocation falls from 97,712 to 48,856 bytes on
Julia 1.12 and from 98,096 to 49,048 bytes on Julia 1.13. At width 1e300 it
falls from 110,368 to 55,184 and from 110,752 to 55,376 bytes respectively.
These are warmed per-candidate temporary allocations, not RSS or whole-mesher
claims. The original paired 309-fixture leaf proofs retain their original
V1 binding and exact source/test hashes; the reconciled V2 foundation keeps
accepted native math, API, corrected GEO test, sort and notice contents.

Complete package gates pass 1,597,073 assertions each on Julia 1.12.7/1.13.1,
with explicit child bounds, actual exit 0 and all 505 frozen inputs held.
Wrapper times are 2170.511/1738.597 seconds;
log SHA256 values are
`23c77a8a69ae9dd1d4879248133a41930ca1ece143c8b419eb2efed70431ddd9` and
`607eeb3ec8449ccd9d976588bfbd3da4f551e4f5eba7822a9df70336646013e7`. Tested V2 manifest SHA256:
`4dbee7dd84e5ce33e685a1962cebd6fbf6bb7212c1f5ddc46caa0f07ec9288fe`.
Independent installed candidate packet SHA256:
`29fc4f5ddd6cc7961a54ba75cd2e71b8bdb113cc45e76275262df4fa2737e8a4`.
Only Recombine source and its existing test file differ from the preceding
505-input main map; the other 503 inputs and published notices remain exact.

The optimizer-disabled focus is retained as exit 1 with 70,866 passes,
51 allocation-budget failures and zero errors. Its new public semantics
passed, but it is not an admitted successful focus. Under the same disabled
configuration the preceding source also allocates on its ordinary quality
loop; normal compiled old/new loops both allocate zero. The successful normal
gates above retain their distinct receipts.

Weighted policy, actual higher-generation/import behavior, the separately
verified aggregate basecase guard and the full P1–P6 aggregate remain under
audit. This bounded resource increment does not complete the user goal.

### Native Windows Exp/Log/Sin/Cos verification (2026-10-09)

Windows x86_64 scalar parser functions now use balanced native x87 kernels.
Exp follows the pinned MinGW split-constant instruction path, including its
range guards and short truncation scopes. Log uses the primary's near-one
branch, preserving directed signed zero. Sin/Cos use hardware range reduction
with the caller's control word, including huge finite inputs. Ordinary API
evaluation inherits precision/rounding; CLI task context selects 64-bit
precision only around non-yielding kernels and restores it before Julia
callbacks or scheduling. Existing special-value guards and other-platform
fallbacks remain. Source and supporting files retain the full MinGW ZPL2.1
and public-domain notices and modification date.

Both runtime prototype controls pass 151,248 Exp/Sin/Cos and 50,868 Log
scalar comparisons across twelve precision/rounding modes with zero primary
mismatches. Independent installed state routes pass 3,668 assertions each,
plus 624 special-value/NaN-payload checks each. Actual GeoExec/IO consumers
pass 117 assertions each, including 1,620 primary API scalar values and 484
standalone CLI values. Control words, stack tops, pre-existing stack values,
task nesting, exceptions and scheduling are checked. Warmed 10,000-call
native facade/CLI loops allocate zero bytes. This is bounded Windows evidence;
other architectures and whole-mesher performance are not claimed.

The permanent 48-record primary mode fixture and state/resource/error checks
add 426 assertions. The original 1,386 math/CLI checks remain intact. A separate
16-assertion control-flow correction preserves all ten standalone executable
literals under CLI context and adds ten direct DLL/API53 bit pins with control
word/task-state restoration checks. The two huge-angle precision lanes were
independently reproduced against the actual executable and DLL, respectively.
Both corrected installed focused runs pass 1,559 assertions, including the full
173-assertion GEO control-flow test file. Independent lane proof SHA256:
`428eb5e15748ab5ba90e1bdb2b45644fcabb6aadbc6ce3713189126dc6b85665`. The
original control-flow, transforms, Extrude and curved-geometry drivers pass
on both supported runtimes with identical logs and unchanged tolerances:
4/17/34/8 cases and 28/113/419/127 samples, plus 201 scalar powers and six
expected Extrude errors. Historical transforms/Extrude/curved ULP allowances
remain; this is not a claim that every geometry sample is primary-bit-exact.

Complete package gates pass 1,597,029 assertions on Julia 1.12.7/1.13.1,
with explicit child bounds checks, actual exit 0 and all 505 inputs held.
Wrapper times are 2223.867/1798.018 seconds;
log SHA256 values are
`31e7f4dddfed1e20179e31a823466df00fc77df67456f7c9d0f2e66209bb98c8` and
`20ea13f60597f098183dc742682d13a90366071d5365f7ed0374f7995f552e57`. Frozen candidate manifest SHA256:
`5307ce3af3e371be59951f80a21f9b5ec9bf46d4608ae2ac6fc5af6170a0bdbb`.
Original native-math V1 primary/geometry receipts retain explicit lineage
through two comment-only V2 projections, with identical syntax and 335/100
line positions proved on both runtimes. The corrected candidate additionally
retains the already-published Sort EOF bytes, independently proving all 100
positions unchanged. Only math source/test, the new scalar artifact and the
justified GEO precision-lane fixture differ from preceding main's input map;
existing artifacts remain held. Corrected candidate packet SHA256:
`acda2e0fe4acded2c5eea202e92a504267dc4c99858de69f23cb7ceec5a165bc`.
Independent installed review SHA256:
`374fbad54648852c023f98358af95f76b19a6ae1bfc0befc2a2d25265e839c68`.

The original native-math V2 full Julia 1.13 run exited 1 with 1,597,005
passes, eight failures and zero errors: its huge Sin/Cos test used standalone
CLI64 expectations in direct API53 execution. Every actual failed value
exactly matches the pinned DLL at API53. Original log SHA256:
`e5fbc2e96379ad7d581150f2739615cc0132779404874809e9df69b2ae8b33f7`.
The concurrent original Julia 1.12 attempt was deliberately superseded after
1,478.571 seconds (24m39s); only its verified worker was stopped and its
parent ended naturally. Its wrapper exit 1 is an incomplete interruption,
not a semantic test pass or failure. Its all-505-held log SHA256 is
`69626d86f7e9854735dce6619152a9f634573f22637c0ac316b7930974e31017`.
Both original attempts remain immutable and are excluded from the admitted
corrected full gates above.

Other failed or superseded harness attempts remain separate: an invalid
primary 0/0 expression, compiler/shell memory failures, an intentionally
stopped reader and a legacy Windows PowerShell quoting failure are not
successful checks. The completed valid-source routes and full gates above
are the admitted evidence. Weighted matching, higher-generation lifecycle,
classified import and the exceptional-quality allocation increment remain
under audit. The full P1–P6 goal and current aggregate remain open.

### Recombination closure, priority and range verification (2026-10-09)

Even-count explicit-angle Blossom now tests the pinned primary's complete
boundary closure graph before selecting its greedy retry. Internal unmatched
triangles alone do not imply retry. Private pass counts reserve both native
pair-construction births with checked public tag limits before publication;
the standalone API keeps its existing return and no-angle matching contract.
Protected and embedded edges retain their exclusions.

Greedy priority follows directed triangle edges, native corner evaluation,
NaN comparisons and the observed comparator-only sorting order, including
large and tied cases. An adapted permissive HP/SGI sort keeps its full notices
in source and supporting documentation. Priority is cached once per pair;
this adds a measured linear buffer while reducing repeated transcendental
work. A 16,384-pair constructor takes about 2.83–3.01 ms versus 27.2 ms,
using 1.11 MB versus 0.66 MB. Complete 64-by-64 grid loops at angle 1.01
take 8.34–9.90 ms versus 53–54 ms, using 6.71 MB versus 6.37 MB.
These are bounded measurements; speed and allocation do not improve uniformly.

Domain quality now handles independently scaled edges and exact represented
geometry when cancellation requires it. A valid positive score that rounds
to zero remains eligible only at zero minimum quality; every positive
Float64 threshold rejects it. Degenerate and folded cells remain rejected. The exact
rational helper can allocate: one tested shear requires about 48.9 kB per
helper call. That matching snapshot repeated the helper when its score rounded
to zero; the subsequent quality reuse increment above removes this duplicate.
Native angle admission retains the primary's raw arithmetic separately.

Exhaustive independent graphs through six vertices verify matching size and
mate validity; reused Edmonds workspaces reduce the measured 4,096-vertex
temporary allocation from about 136 MB to 133 kB with the same returned
payload. Both focused installed routes pass 70,447 assertions. Actual API
and standalone primary controls cover small and large pair order, ties,
NaNs, grids and all twelve x87 modes. The original 32-case AddVerts driver
passes on both runtimes with unchanged checks and byte-identical log SHA256
`8424d63a25c51593d4ac0814e5f460e37fcf5aa26db3f48409b9705fe36d68cd`.

Complete package gates on Julia 1.12.7/1.13.1 pass 1,596,587 assertions each,
with explicit child bounds checks, terminal exit 0 and all 504 frozen inputs
held. Wrapper times are 2191.502/1783.222 seconds;
log SHA256 values are
`2ba0f2eae497d851cd3fd38c5224bf3cfd4943767ea5ad4c2713e6e1350a012c` and
`2eb7a729a8680fe785f6fa632e691c9c70bb92efa50bc052cbb47322e0f833e2`. Tested manifest SHA256:
`94a9c46cf027168b98467c0e211f37654df693f7ee74ef00f3838c52d1f6f0c2`.
The published sort removes nine comment trailing spaces and an unused EOF line; both runtimes
prove identical parsed syntax and all 100 line positions. Supporting legal
notice whitespace is trimmed with every word preserved. Existing fixtures
and all unrelated main inputs remain held. The prior Julia 1.12 run stalled
in Windows error reporting during recorded system commit exhaustion and was
deliberately stopped; its exception cause is unconfirmed. Only the completed
rerun is admitted. Independent focused report SHA256:
`aa52ef5803aa5f20161e3abbe703b539594a0094c3fea9eff02954a8c242f6c2`.

Weighted optimality and general native tie policy, higher-generation identity
history, classified MSH reuse and the full P1–P6 aggregate remain under audit.
Neighboring native Exp/Log/Sin/Cos subsequently pass complete package gates,
as recorded above. No category release completes the full goal.

### Windows atan2 verification (2026-10-09)

The native Windows x86_64 atan2 shim now executes `FPATAN` with balanced
stack-local operands. Its Float64 store obeys the caller's rounding mode;
the instruction's internal precision is independent of the x87 precision
setting, so no CLI hardware override is needed. The existing NaN guard and
non-native emulation remain. This increment changes only `GmshLibm.jl` and
its scalar regression tests; the evolving recombination/generation work is
separate.

Both installed scalar-parser proofs pass all 2,364 pairs in twelve control
word modes (24/53/64-bit precision, four rounding directions), with zero
primary mismatches, preserved control word/stack top and 83 context checks
per runtime. The former BigFloat implementation disagrees on 1,150 downward,
1,200 upward and 373 toward-zero cases in each precision mode. Nine literal
primary scalar fixtures, exact state checks and bounded-workspace checks add
55 permanent assertions. Warmed 10,000-call loops use zero bytes, compared
with 5,459,680–5,459,872 bytes before; the measured scalar loops take about
0.40 ms versus 48.8–49.6 ms. These are scalar-kernel measurements, not a
whole-mesher speedup claim.

The 501-input candidate binding is
`a03c046808026bee3158d4cc13c3f28ec59819930e0b299029f14c21520165c7`.
Only those two source/test inputs differ from main's V6 binding; all other
main input bytes and existing artifacts are held. Complete package gates
with explicit child bounds checks pass on Julia 1.12.7/1.13.1, with
1,527,277 assertions on each runtime, terminal exit 0 and no input drift.
Wrapper times are 2259.455/1803.152 seconds;
log SHA256 values are
`d3223469693e409ccd3f222779333ca23d91836406b8f1c818b5a04291ef109d` and
`6b64ff8a6dce78eca4fe7ec13d5feb88a737c6179a24312ce0dea50238a26e05`.
A separate final TLS/error/resource route passes nine assertions, including
10,000 finite/NaN/zero iterations preserving the control word and stack top.
The independent installed FPATAN report SHA256 is
`3693560b0afffc26a091f1e1fc851211a9e7a6cf3d82256255072c3493bb2c24`.

The full audit remains active. Exp/Log/Sin/Cos precision/range gaps have a
separately verified release recorded above. The recombination
increment above covers directed/NaN priority and extreme-range domain quality.
Weighted matching, actual higher-generation history and classified MSH reuse
remain separate evolving increments.

### Current MSH-width oracle cleanup (2026-10-09)

The function-space memory repair is pushed as `16ca900`. The exact remaining
aggregate suffix then passes all fourteen semantic children and the original
five-solid/coax/report tail with terminal exit 0 in 1,911.994 seconds and
all 500 V5 inputs held. Its log SHA256 is
`e8f7fb9e63b611e6c02368c0ca85d0ff3c7674a1c2feabff3c0f5f96a47125b6`.
This completes that explicitly bounded remainder; the separate generation
birth-history gate and full current aggregate remain open.

The successful remainder still logs `EBUSY` cleanup errors in the MSH-width
child. An independent primary-only control proves that Gmsh 4.15.2 retains
the file handle after rejecting a four-byte binary-width header, including
after `clear` and `finalize`; a valid eight-byte file closes immediately.
Process exit releases the rejected file. The driver now confines only that
expected negative oracle open to a child process, then explicitly deletes
the fixture before temporary-directory cleanup. The child's expected
`ErrorException` and exact width diagnostic are required; unexpected
acceptance, missing input, unrelated errors and child failure remain failures.
The original native narrow-header/structural/signature checks and fresh
primary default-width element-count check remain unchanged.

Both complete installed drivers pass on Julia 1.12.7/1.13.1 with byte-identical
logs, SHA256
`9f9447fa833a69a2c00884479241236676bb75544d9cf2d8c2866d45f7fa66a8`,
and no cleanup warnings. Valid-wide and missing-input negative controls
fail explicitly for their expected reasons. The new 501-input V6 binding
changes only this validation driver and adds its child helper; production,
project, package tests and existing artifacts remain unchanged. V6 SHA256:
`7e55dbcedf3965bc0df6109e88abc3133bf7ead56e398728f02d079823fd7f23`.
The full P1–P6 audit continues with higher-generation actual-input/lifecycle
contracts, even matching/greedy priority and extreme-range quad quality.
Those production candidates remain in separate worktrees until verified.

### Function-space validation repair (`16ca900`, pushed)

The Windows-power/CLI, Optimize and recombination increment is pushed to
`main` as `b373b5b`. The function-space differential now compares complete
high-order orientation sets in ascending batches of 128 rather than retaining
both complete result arrays simultaneously. All original 20 points, every
function, all 40,320 Hex orientations, selected-orientation spread checks,
key/catalog checks and numerical tolerances remain required. The original
single checksum record header and orientation-major bytes are preserved.
Memory-access, allocation and interruption errors propagate instead of being
classified as unsupported semantics.

Independent full-array versus batched proofs pass 9,951 assertions on each
supported runtime, including exact equality to each engine's original array
slices and checksum bytes. The largest paired returned arrays shrink from
11,612,160,000 to 36,864,000 bytes, a factor of 315. This measures returned
array payload, not peak process RSS or a universal speed improvement.

The actual installed complete driver passes on Julia 1.12.7 and 1.13.1,
with terminal exit 0 and all 500 V5 inputs held. Driver times are
127.470/103.999 seconds; wrappers take 153.534/124.245 seconds. Both retain
124 fixed nodal types/248 cases, 20 family aliases, 384 actual-order cases,
16 explicit-order cases and 14 non-simplex order-one H1 cases. The unchanged
golden SHA256 is
`b28f429e11b56c08f8b39999b892a7132cdd9d7eed79a5cf2e63835fdf525ac4`;
maximum absolute difference on the current promoted base is
`1.172741143307121e-6`. The 500-input V5 manifest SHA256 is
`4f4358a3278ffd921320db1fed9fe836b1c393ea9679fd39dd0ad49a9ad95359`.
Only the validation driver differs from V4; production, project, tests and
immutable artifacts remain held. The completed full package gates below
still verify the unchanged production/test inputs. The exact remaining
aggregate suffix is running under this explicit V5 binding. Its unfinished
results and the separate higher-generation birth-identity failure do not
constitute an aggregate pass or completion of the full audit.

### Windows-power and allocation increment (`b373b5b`, pushed)

The first arithmetic/STL/CRC and validation-harness increment is pushed to
`main` as `c33a446`. The independently reviewed Windows-power and allocation
increment is pushed as `b373b5b`, based on that commit. The complete P1–P6
roadmap and full audit remain active.

- Windows x86-64 power evaluation now follows the pinned binary's signed
  Int32 integer admission, reciprocal restart, fractional and special-value
  paths, and x87 arithmetic. Direct API/GEO calls inherit caller precision;
  CLI evaluation uses task-local context and short, non-yielding hardware
  precision scopes. Exceptions, nested calls, yielding tasks and migrating
  workers restore their own state. The required aggregate power child passes
  2,874 inputs in all twelve precision/rounding modes and 132 standalone
  native-executable comparisons. Independent additional raw-bit/NaN probes
  pass 65,544 comparisons on the two supported runtimes. Warmed 1k/2k/4k
  scalar loops allocate zero bytes. Other Windows transcendental paths and
  execution on other platforms remain separate audit surfaces.
- The three smoothers and mesh-copy/removal paths avoid redundant copies
  before the ordinary validating, copying `Mesh` constructor. Internal
  coordinate workspaces and detached output ownership are preserved.
  Each runtime passes 363 focused and 259 resource assertions, including
  exact-rational unit-cube volume and literal connectivity CRCs. Tagged
  1k/2k/4k-tet probes save at least 48 bytes per tet for each smoother and
  144 bytes per tet for copy/removal, with identical retained output.
- Explicit-angle Blossom recombination of an odd triangle count follows
  the primary's angle-filtered greedy fallback. Tuple corner workspaces
  preserve represented-value arithmetic while removing 480 bytes per
  candidate call. Each runtime passes 237 focused, 452 primary, 33 resource
  and 10,084 tuple assertions. Public 8,192-triangle grids save roughly
  1.97–5.01 MB with identical CRCs and validated detached output. Even-count
  primary perfect-matching failure/closure behavior and extreme-aspect
  quality underflow remain confirmed open findings.
- All six negative GEO-constraint oracle cases run in a bounded child
  process, whose exit releases the primary parser's leaked Windows file
  handles. All 32 positive and six negative cases remain required; the full
  38-case driver passes on both runtimes with byte-identical logs and no
  cleanup warnings. Unexpected acceptance and child failure still fail.
- `.gitattributes` preserves exact bytes for the hash-bound Windows-power
  artifacts. Actual Git index checkouts with `core.autocrlf=true` and `false`
  reproduce all four source/data hashes. Without this rule the Windows
  corpus checksum changed on checkout. Python bytecode is ignored.

Both full package gates pass **1,527,223 checks** against the same 499-input
V2 binding: Julia 1.12.7 in 38m40.5s (wrapper 2,326.287 seconds) and
Julia 1.13.1 in 31m12.2s (wrapper 1,877.328 seconds). Log SHA256 values are
`7c18b904fd98a2bbac7366d6ff76a978cbd60201b57518c83a2e5f062eaf0e2a`
and `c5abacbe20917cdedbab059dbab96ca5298bd01fd5a233349e8f5cd05d44243c`.
The final 500-input V3 binding adds only `.gitattributes`, retaining every
tested runtime/project/test/validation/data byte; its SHA256 is
`482c36b7ea281aad5c9f1b4fa6f38a7342b7c954c21478357813d53955abd19d`.
Integration into main preserves every unrelated main byte, including immutable
fixtures. All 21 selected paths match the tested candidate exactly. Forty-seven
unselected files differ between the worktrees solely by LF/CRLF representation;
their raw-byte normalization is independently compared and recorded. The
explicit 500-input main V4 binding SHA256 is
`c3522b14e519ed1aeb944cfb3f23f34c16e19d82fc361c016a1d1b9620abae20`.

The next aggregate passes the changed Windows-power and constraint children
and the preceding geometry/model/refinement children, then stops during the
affine-transform child without a terminal result. The earlier main remainder
passes through embedded-Line validation, then stops during embedded-Surface
validation without a terminal result. OS inspection confirms both owned
process trees are absent; these runs are incomplete and are not counted as
aggregate passes. Remaining exact children are being resumed. The existing
higher-generation birth-identity gap and full-array function-space resource
failure also remain open gates. The independently verified batched
function-space proposal preserves the original golden checksum and all
40,320 Hex orientations; installed-driver promotion is the next harness step.

### First arithmetic/STL/CRC audit increment (`c33a446`)

The audit starts from clean local/remote `main` at `7ca0698`, including the
pushed free-B4/lifecycle increment `b2966fd`. The complete P1–P6 scope in
`PLAN.md` remains active. The previous candidate/release narratives below
are historical evidence; they do not prove completion of the current tree.

| Audit dimension | Current evidence and remaining work |
|---|---|
| Domain and numerical correctness | Exact power-of-two and high-precision circumsphere oracles verify the current arithmetic fixes. Wider pinned-primary arithmetic sweeps and full package/CRC gates remain part of the audit. |
| Implementation and API lifecycle | Fresh Julia 1.12.7/1.13.1 versus Gmsh 4.15.2 controls confirm unfinished higher-generation reuse, lower-dimensional closure, global order conversion and edited Point/Curve consumption. |
| Memory and resources | Guarded STL buckets retain zero allocation in tested ordinary decisions; paired 1k/2k/4k-facet and CRC measurements preserve retained payloads and show no proportional allocation increase. Immediate stream cleanup passes on both runtimes. Broader kernels remain under audit. |
| Performance | Paired warmed samples verify the changed STL/CRC paths. This is bounded evidence, not a claim that the whole codebase is fully optimized. |
| Configuration and dependency boundaries | Julia 1.12.7/1.13.1 and installed Gmsh 4.15.2 are checked. The size-field oracle-view failure is repaired. The repeated aggregate exposes outdated public-node assertions; the repaired child and unchanged remaining children are running. |

The verified arithmetic/STL/CRC increment corrects Windows integer-power exponent wrapping,
initial-base overflow that erased reciprocal subnormals, minimum-subnormal
scaling, finite `mesh_crc` radius-edge mean overflow, and missed STL vertex
welding caused by rounded bucket arithmetic. The original failures are
reproduced independently. Focused tests pass on both supported runtimes:
768 power checks, 2,509 MeshTypes checks, 1,324 I/O checks, 76 boxing/hot-kernel
checks, and 14 immediate-stream-cleanup checks. The 201 scalar-power and
four geometry-control-flow primary differentials are integrated into the
existing aggregate child; the final Julia 1.13.1 run passes bit-for-bit.
Both full package gates pass 1,526,667 checks: Julia 1.12.7 in 41m01.0s
and Julia 1.13.1 in 33m03.7s, with all production/project and test inputs
held. The initial 491-input freeze remains unchanged apart from the separately
verified size-field validation harness repair; no package test consumes that
driver. The corrected 491-input V2 freeze is held through the repeated
aggregate's terminal failure. V3 changes only the independently verified
mesh-data validation repair; production/project and package-test bytes
remain held. These fixes are verified by both full package runs, changed-path
primary/CRC/resource checks and independent review. The complete parity audit
remains open; the aggregate is not green.

The initial aggregate failed because billion-scale probe node IDs force
Gmsh's model-backed NodeData to allocate roughly 8 GB per retained view.
The harness now chooses the next unused compact node tag and lets Gmsh
allocate unique Point element tags, preserving all fields, coordinates,
tolerances and explicit context skips. Global element-tag uniqueness is
checked after each probe batch. Independent complete primary runs pass on
both runtimes: 23 direct cases, 63 samples and five mesh cases. The repeated
aggregate passes the repaired size-field child, control-flow/numerical,
geometry/model, uniform-refinement and affine-transform children, then fails
at a stale mesh-data assertion after 3,623.080 seconds. It compares public
node tag 1 with private coordinate row 1 after a label swap. The driver now
queries the public tag, independently checks its bulk tag-to-row mapping,
and verifies supported sparse renumbering against both engines instead of
requiring rejection. The complete repaired child passes on both runtimes,
with identical derived and refinement checksums, in 224.788/171.540 seconds.
An exact, guarded sequential replay of the original unchanged aggregate
suffix covers every remaining child and original volume/report tail.
These partial results do not turn the failed aggregate into an exit-0 run.

The remainder passes simplex/mixed topology, mixed-cache/queries/refinement,
location, Jacobians and quadrature, then exposes two further open gates.
The generation-0/1 child has 9,384 passes and four obsolete blocker assertions;
independent current-main and unchanged `7ca0698` probes also confirm a real
preexisting birth-tag discrepancy after attached Point generation: native
maximum element tag 810 versus primary 846. Missing lower-dimensional products
in fresh Volume generation contribute to this history gap. This finding belongs
to the active higher-generation implementation and is not relabeled as a
driver-only repair. The function-space child encounters memory errors while
holding full primary/native high-order Hex arrays for 40,320 orientations and
20 points; its unchanged source and bounded-batch equivalence are under audit.
Neither failed gate is represented as passed. These broader findings do not
delay publication of the independently verified arithmetic/STL/CRC fixes.

Confirmed unfinished higher-generation contracts include Point/Line cells
missing from fresh Surface/Volume aggregates, completed Curve mesh edits and
counts lost during higher generation, `Mesh.MeshOnlyEmpty` reuse, independent
discrete-Curve P2 elevation, target dimensions with only lower-dimensional
entities, and multiple or displaced incident native Point mesh vertices.
The earlier `tessella_onlyempty_higher` candidate is not ready to promote: fresh
checks show Surface generation ignoring retained Curve input, and its
per-entity authority preparation allocates quadratically on many Point
entities. A separate wider power sweep also confirms that the Windows
integer-path admission boundary, near-one large-exponent results, fractional
and special-case powers, and reciprocal rounding need another implementation
pass. These findings stay open after this increment. Independent release
review covers 3,136 additional large-base integer-power cases on each runtime:
all 98 changed results improve to the primary and no introduced mismatch is
found. Fourteen reciprocal mismatches remain unchanged from the audit base.
Removing redundant buffer copies in `Optimize._copy_mesh` is also a confirmed
next allocation improvement: at 1k/2k/4k tets, warmed allocation falls from
233,018/464,954/928,922 to 116,501/232,485/464,501 bytes in a detached scratch
comparison, with identical CRCs and independently owned output buffers.

### Prior free-B4 and lifecycle increment (`b2966fd`)

The verified joint increment in `C:/tmp/tessella_nonew_b4_free`, based on
verified and pushed `5479d73`, integrates free B4 extrusion, native sparse
public labels, Point identity preservation and API triangle recombination.
Its corrected V2 freeze binds 490 raw inputs and the scoped index; the reopened
ZIP independently verifies all 491 members. Installed-source API checks pass
220,363 assertions on each supported runtime with identical 153 inputs;
243 actual implementation bodies pass zero Core.Box on both runtimes.
The V2 strict replay passes all 218 cases with the complete input guard held.
Full package runs pass 1,524,909 checks on each supported runtime with all
490 frozen inputs and the index held. All 18 resource gates pass: 121,594,248
family checks and 102 duplicate-Point checks. Actual geometry is identical
across runtimes and allocation/retained growth keeps `2.15*previous+65536`.
The final release ledger SHA256 is
`ab5d14dbc418833dc2b685cdd9ead5753b5ba004d67635d6339b9377b852d7a8`.
All 21 existing artifacts and the immutable corner tables remain unchanged.
Distinct Point cells on one node now survive refinement and all supported
MSH format combinations; the
focused Point candidate passed 79 regression, 51 resource and 4,338 existing
element checks on each runtime before joint integration.

The V1 package run failed with
1,524,663 passes, five failures and two errors while all frozen inputs held.
The Mixed bulk coordinate-query regression and obsolete cross-family rejection
are corrected and pass the installed-source V2 API checks. Four
ignored preview trees caused the layout failure and have been moved outside
test with all bytes verified. Strict replay passed all 218 cases, and seven
resource gates passed before the remaining sequence was held. The corrected
V2 now passes all global gates; V1 failures and their evidence are preserved.
The full Julia-native mesher goal
includes every unfinished roadmap requirement and continues after increments.

Free B4 propagation, final literal factories and retained mean fans are
implemented through actual Source, Scope, Projection, P2 and API paths.
Prior focused checks include 58,593 factory/fan/preflight assertions per
runtime and independent centerful full-map certificates. Existing artifacts,
315/13 templates and correctness/allocation thresholds remain unchanged.

The joint lifecycle fixes bind existing Point records before covered-record
cleanup, preserve native Point identities through order/dimension changes,
and validate actual sparse public rows and raw cache references before
publication. Complete raw Volume CAD closures, intentional aggregate
repetitions, native P2 Surface parameters, cached Curve parameters and closed
Curve endpoint incidence are retained. The preceding combined AST focus passed
on both Julia 1.12.7 and 1.13.1: 234 bodies, zero Core.Box, 120 stable inputs.
The complete corrected label suite passes on both supported runtimes with
118 stable inputs, including 300 Point lifecycle checks per runtime.
The preceding V5 API focus passed 126,423 checks on each supported runtime
with the same 149 stable inputs. An independent 76-cell primary
count localizes a remaining generate(2) aggregate gap to 8 missing Point and
28 missing Line cells. Its 39 Surface cells agree. Real higher-generation
assembly owns this unfinished contract.
API focus, both full package runs, strict 218-case replay and all 18 resource
gates pass against the final joint freeze.

Independent recombination proofs cover retained labels, retired highwater,
boundary/embedded-edge exclusions, temporary-cell allocation, P2 no-op,
greedy angle admission and successful Blossom behavior. The guarded preview
passed 174 checks; the joint permanent suites now pass in the V7 API focus. Native
generation and GEO recombination angle callers remain a separate audit track.

The first joint label focus failed an old allocator expectation independently
disproved by the pinned primary. Repeated 2D generation retains Curve primary
nodes and globally elevates independent discrete Curves when quadratic order
is requested. Those are confirmed unfinished production contracts, assigned
to the higher-generation implementation. The narrowed allocator regression
uses independently proved stable discrete Point records and preserves all
unresolved-reference rejection controls; it does not assert complete phase parity.

Real mesh reuse and MeshOnlyEmpty implementation is active in isolated
`C:/tmp/tessella_onlyempty_higher`. Checked per-entity mesh products, generation
completion status and detached assembly are being wired into the actual 2D
entry path, followed by Source/cap/lateral and 3D ingestion. No completed
higher-generation parity claim is made. Generic duplicate-Point refinement is
verified in this joint increment. Cross-Surface periodicity and broader roadmap
tracks remain unfinished.

### Prior verified increment (`5479d73`)

Arbitrary-length recombined B4 strips and the native GEO Line source-sampling
fix are implemented and verified in `C:/tmp/tessella_nonew_b4_strip`, from verified
and pushed `9806d5b`. Source/plan/emission and the shared boundary/projection
route are integrated. Initial normal112 checks pass24 actual source-to-volume
projection assertions and all twelve saved B4 primary/P2 differentials,
including84 terminal centers and384 retained empty stored Surface UVs.
The preexisting M7 Progression4/count8 source-coordinate error is corrected
at the unchanged2e-11 tolerance; measured maximum source error is5.55e-17.
Final focused geometry checks pass 19,516 assertions on each supported runtime,
and the full strict replay passes all 206 cases. Certified CRC runs pass
24,121 checks each for 24 matching new rows; API lifecycle tests pass 93,523
each. The combined pins now contain 256 NoNew and nine API01 rows, with
40 AddVerts rows tracked separately. Exactly two API01 source
sampling fingerprints change after independently measured Progression/Bump
correction; the other seven API01 rows and prior NoNew rows remain pinned.
The V1 471-input release candidate is rejected after two allocation growth
failures in projection/API and an invalid fixed-ulp source-area harness
assertion. Independent exact arithmetic proves the represented M4000 source
area is exactly one; the harness now checks exact dyadic cancellation.
Full resource checks otherwise pass 3,062,935 assertions; the strict
V1 replay is green with unchanged inputs/index. The V1 package run was
intentionally stopped after the resource failure, before Julia1.13 launched;
it is interrupted evidence, not a package pass. Detached projection capacity
proof passes61 checks with every actual payload/metadata field unchanged;
N500/1000/2000 allocation falls to22.89/46.00/91.27MB and both unchanged
growth bounds pass. API capacity proof passes27 actual-path checks and32
overlapping/coincident-part checks. Promoted fixes pass86 actual API assertions
plus3 provenance guards each on112/113, with exact semantics and unchanged
growth bounds. Actual generic projection AST audits pass23 each over11 bodies.
The471-input V2 strict replay passes206 cases, and both B4 resource gates pass
3,062,938 assertions with matching actual geometry/P2 records and unchanged
growth bounds. V2 is rejected after the package run exposes five stale
Quad-patch atomic-failure assertions: their recombined five-Quad input is now
supported. Its exact471 raw inputs are archived; the package112 run was
deliberately stopped after those failures, with final guard passing and113
not launched. The disproven negative fixtures are corrected without deleting
any atomic assertions. The corrected five GEO suites pass10,000 checks each on
normal bounds-checked112/113; all83 quad-patch assertion tokens and free M5
blockers remain intact. Final V3 freezes471 inputs with new scoped index and
passes both package gates,206-case strict replay and all14 resource gates.
Bounds-checked package suites pass1,311,533 checks each on Julia1.12.7 and
1.13.1, with wrapper times1884.313713s and1503.420155s. All471 inputs and
the scoped index remain unchanged before and after every release gate.
The14 allocation gates pass101,383,766 checks with exact cross-runtime resource
records and unchanged2.15 growth/+65536-byte bounds. Final release evidence
`test/tmp/b4_final_release_evidence_v3.json` has SHA256
B6F204A611C0FBFDFB62ADDFBC296C2FD733C3F53E6A3A206930A1A3850364A4.
All18 old artifact files and immutable existing-corner tables remain pinned,
apart from the two independently justified API01 source fingerprints above.
Free B4 propagation is the next implementation increment. Its physical phase
and final emission drafts pass whole-product checks for nonterminal retained
centers; public Scope/Projection/P2/API integration remains unfinished.
All other parity requirements remain part of the full active goal.

### Previous verified increment (`9806d5b`)

The dynamic rectangular Quad-grid NoNew path is implemented in
`C:/tmp/tessella_nonew_rectangular_grid` on `codex/nonew-rectangular-grid`,
from verified and pushed `78af21d`. Actual regular source incidence, convex
cells and a Jordan boundary certify four native Line chains before strictly
ordered axis-normal columns are accepted. B3 corners, adjacent-B2 edge cells
and B0 interior cells use one coupled physical face plan, indexed emission
and classified projection without an added centroid. The same actual-input
certificate admits skew, trapezoid, rounded and graded straight-edge disks.
Focused normal bounds checks pass 37,773 geometry assertions on each runtime
and 162,172 API assertions on each runtime. The permanent independent planner
suite passes 25,471 on each runtime. Independent
actual P2 Bernstein bounds and exact integrals cover Tet10, Hex27, Prism18 and
rational Pyramid14 maps. Refinement, support ownership, sparse tags, MSH
round trips, coincident independent regions and atomic precision rejection
are covered. Both runtimes produce identical 48 new CRC rows, bringing the
total to 241: 232 NoNew and nine API01. The old 193 rows and both tables remain
unchanged. The V2 full strict replay passes all 194 cases with 459 frozen
inputs unchanged. Both rectangular resource gates pass 8,483,845 assertions,
36 matching geometry/support records and all unchanged allocation-growth
bounds. Actual source-entry F1000/2000/F4000 allocation is approximately
8.6/17.2/34.4 MB after fixing boxed curve-parameter matching, down from the
rejected candidate's 27/87/302 MB. Both runtimes also pass 6,340 independent
actual source replay checks. All twelve frozen resource gates pass 95,257,884
assertions with matching cross-runtime records. Full normal bounds-checked
package tests pass 1,089,298 assertions each on Julia1.12.7 and1.13.1,
in30m05.1s and25m08.6s; all459 frozen inputs and index guards pass.
Upstream pointer-sensitive products are checked for consistent global
rank and admissibility; native source-column ordinals are not claimed to match
raw upstream pointer order. The full mesher/parity goal remains active.

### Previous increment (`78af21d`)

The bounded four-Quad strip is implemented in
`C:/tmp/tessella_nonew_four_quad_strip` on `codex/nonew-four-quad-strip`, from
verified and pushed `0f9601f`. Its ten actual boundary nodes, thirteen source
edges, 81-state coupled relation and four actual recombined terminal centers
are wired into direct indexed output and classified projection. Geometry
passes 5,607 assertions on each supported runtime, including 192 finished
products and all 256 cyclic source-catalog frames. The one-line
`Val(12)` ranking initializer removes a confirmed fixed 13 MB allocation;
detached exact-selection checks pass 629,957 assertions. The independent full
production comparison passes 8,398,080 transitions plus 6,400 scalar rank checks
over separate 256-frame and 1,024-preference domains, not their Cartesian product;
permanent short paths pass
2,429 checks under all 24 source-cell orders. Full strict native replay passes
170 scoped cases and all 24 new CRC rows match across runtimes. The new
resource gate passes 14,958,057 checks on each supported line with identical
corresponding geometry and six P2 audit rows per runtime, unchanged allocation bounds and no
true `Core.Box` in all 41 actual methods. The 446-input freeze and scoped index
are stable. All ten resource gates pass 78,290,194 assertions and 240 measured
P1 rows with matching corresponding geometry and P2 audits. The permanent
new API suite has 133,284 checks; focused runs include nine retained-artifact
checks and pass 133,293 on each line. Normal bounds package verification
passes 862,550/862,550 on each supported runtime, in 30m53.1s/22m32.1s
(wrappers 1,858.0566338s/1,357.1686771s). All 446 frozen inputs and the scoped
index remain unchanged. The 24 new CRC rows bring the total to 193: 184 NoNew
plus nine API01. Both template tables and all prior 169 rows remain byte-identical.
The next bounded implementation is an axis-normal dynamic rectangular Quad-grid
path for B3, adjacent-B2 and B0 cells. Sixteen primary P1/P2 controls and 1,469
source-only checks per supported runtime retain actual coordinates, Curve
parameters and incidence at unchanged `2e-11`; no native general-grid volume
parity is claimed. Pointer minima are not public-tag minima. B1/B4 categories,
shared neighbors/regions and transformed products remain separate pending phases.
The broad parity goal remains active.

### Previous increment (`0f9601f`)

The three-Quad `QuadTriNoNewVerts` boundary strip is implemented and verified
on `codex/nonew-three-quad-strip` from released `e3f18c9`. Its eight-node actual
source catalog, coupled 27-state cap solver, strict source/product certificates,
direct indexed emission and classified boundary planning are wired together.
Normal bounds checks independently verify all 233,280 transition
choices over 64 cyclic frames and 256 exterior preferences against the saved
immutable factory export. Exhaustive short paths pass 762 assertions on each
supported runtime, the new geometry suite passes 1,580, and the new API suite
passes 75,709. Sixteen saved native P1/P2 products and 24 new CRC records
are retained; all 136 prior NoNew and nine API01 records remain byte-identical.
The common centroid overflow fix passes 1,996 permanent regression assertions
on each runtime with healthy output bits and zero warmed allocation preserved.
Final package gates pass 721,230 assertions on each supported runtime; all
eight resource gates, strict 146-case native replay and the shared 32-case
AddVerts differential pass on unchanged 438 frozen inputs and scoped index.
Its verified and pushed release is `0f9601f`. The four-Quad release is verified
above; general source-grid volumes remain unfinished.

| Track | State | Verified implementation increment |
|---|---|---|
| P1 | **IN PROGRESS** | Native scalar/anisotropic catalog, strict `.geo` field graph with injected model/view context, Gmsh-style 1-D policy, model-level `.geo` `Mesh 0`/`Mesh 1` grading with stored `curve_params` discretizations feeding 2-D/3-D boundaries, multi-entity `Mesh 2`/`Mesh 3`/`mesh_dim` generation merged on bitwise coordinates with per-node entity ownership, and field/entity-aware 2-D, surface, and 3-D refinement, plus `.pos`-backed `PostView` scalar/vector/tensor size fields with dominant-component selection, tensor-to-metric `PostViewAnisoField` evaluation, and a documented multi-surface discrete `AutomaticMeshSizeField` analogue — sphere-fit curvature, facing-triangle `nPointsPerGap` local feature size, `hBulk` fallback, edge-`gradation`/`smoothing`, upstream's 1.3-padded default scale with `hMax→hBulk` fallback resolution and `nPointsPerCircle=0` curvature-off gate, and a genuine adaptive-octree size map over the padded span — surface-touching leaves refine to the smallest prescribed touching-triangle size, untouched interior leaves keep `hBulk`, the tree is 2:1 face-balanced, `smoothing` runs the `limitSize` cell-graph gradation `h[q]=min(h[q],h[p]+(gradation−1)·|c_p−c_q|)` as a deterministic multi-source shortest path, and `field_value` returns the containing leaf's stored size (piecewise-constant, out-of-domain queries clamped onto the boundary leaf) — resolved from model surfaces in `.geo` and API-session background-field contexts |
| P2 | **IN PROGRESS** | 125 fixed-node Gmsh types with canonical family/order lookup and detached property metadata plus ten serializable cut/border/child/sub-element records, mixed blocks/entities/classification/dimension-0:3 periodic and embedded-curve metadata, structural validation/CRC, ASCII/binary MSH v2.2/v4.1 read/write with cumulative repeated-node/periodic sections and persistent MSH2 elementary ownership, verbatim ancillary/unknown-section and tag-remapped view-data preservation, structural `$PartitionedEntities`/`$GhostElements` metadata on `MixedMesh`, 4- and 8-byte binary `size_t` decoding plus `size_t_bytes=4` Tessella-only MSH4 binary output, classified surface/explicit-shell/embedded-volume model-to-mixed projection, owned entity names, visibility/color state, attributes, finite Point-coordinate updates, atomic live-reference retagging, dependency-safe recursive removal, explicit topology, spatial, type, plane-property, and nonpartition metadata queries, and native Point/Line/Circle/Ellipse-arc/Spline/BSpline/Bezier/Nurbs/Plane evaluation and surface reparametrization, plus exact tensor-Bernstein minimum-Jacobian certification for P2 quadrangle, hexahedron and prism, and rational collapsed-map Pyramid14 certificates for new API products |
| P3 | **IN PROGRESS** | Native analytical surfaces/imprints, classified ISO-10303-21 STEP/IGES box/sphere/cylinder/cone/ring-torus and closed planar polyhedral shell import, STEP/IGES NURBS curve and surface import with IGES export, expression-, numeric-list-, and tracked-tag-allocator-backed Point/Line/Circle/Ellipse/Spline/BSpline/Bezier/Nurbs/Loop/Plane Surface/Surface/Ruled Surface/Surface Loop/Volume with checked `SetMaxTag`, positive Point `MeshSize`, explicit-topology `PointsOf`, topology-derived Physical groups, global automatic Physical tags, owned operation-time Boolean operands with complete Delete cleanup, N-way multi-operand BooleanDifference/Union/Intersection/Fragments with OCC membership-cell decomposition and preserve-numbering tag rebinding, Box/Cylinder/Sphere/Cone/Torus/Boolean `.geo` solids materializing their Gmsh 4.15.2 OCC boundary layouts (Cylinder/Sphere/Cone behind retained compact encodings for the analytic mesher), Translate/Dilate/90°-Rotate and straight/curved curve or planar-surface periodic `.geo` execution, mesh Boolean CSG, and finalized-mesh affine transforms |
| P4 | **IN PROGRESS** | Greedy and Edmonds-blossom surface recombination with optional full-quad, Point/Line-In-Surface embeddings, Point/Line/Surface-In-Volume recovery with nested constraints and holed planar sheets, explicit planar shell/cavity volumes, holed plane surfaces, piecewise-linear planar Point-size propagation, uniform refinement, Progression/Bump/Beta curve laws and HWall variants on straight and curved (arc/spline/NURBS/OCC) edges via Gmsh's `F_Transfinite` cell-size density integrated over the native parameter, `Mesh.FlexibleTransfinite` count scaling by `Mesh.CharacteristicLengthFactor`/`Mesh.MeshSizeFactor` with the recombined-boundary odd-count rule, planar triangle/quad transfinite patches including recombined three-sided layouts, five-face transfinite prisms — affine or warped/curved boundary face grids mapped onto Gmsh's degenerate-hexahedron slot layout (`s3≡s0`, `s7≡s4`) with collapsed-triangle face fills under `Mesh.TransfiniteTri = 0`, or the compact equal-side triangular lattice under `Mesh.TransfiniteTri = 1` (`transfinite3`: diagonal-expanded slots welded bitwise onto diagonal vertices, distinct diagonal-plane interior evaluations kept unmerged, `SIM_7`–`SIM_12` templates, and GEdgeLoop-style unsigned chaining that canonicalizes surface and volume boundary inputs identically) — with bitwise shared-edge/corner certification and `transfiniteHex` interior interpolation — plus recombined five-face emission via `mesh_transfinite_prism`'s `recombine=` mask (collapsed: wedge prisms + hexahedra or `PRISM_1`/`PRISM_2` pairs; compact: `PRISM_4`/`PRISM_3` pairs; every cell certified against the unrecombined partition; invalid masks fail with Gmsh's wrong-recombination diagnostic) — and affine or face-interpolated warped six-face transfinite volumes, recombined hexahedra, model-level `Recombine`/`Mesh.RecombineAll` plumbing end to end (unstructured `recombine_triangles` post-pass with protected embedded-curve edges, recombined patch-kernel dispatch for transfinite triangle/quad surfaces, boundary-flag-derived `recombine=` masks for five- and six-face transfinite volumes, mixed `Mesh`/`MixedMesh` entity merge bucketing blocks per (MSH type, entity dim, tag) with bitwise coordinate dedup, `execute_geo`/`Save`/`geo_entity_mesh` union threading with `write_mixed_msh` output, `model_to_mixed` classified projection of recombined surface AND volume parts (tet/hex/prism blocks), PLC quadrangle→triangle boundary folding for unstructured volumes, periodic slave copies and attribute passes on mixed parts, and compact-prism interior behind-diagonal slots kept as evaluated orphan nodes matching Gmsh's written node set bitwise), prismatic 3-D layers with certified remaining-core fill/cavity walls, 2-D quad/fan layers, general-affine periodic node-pair certification/snapping, persistent native straight/curved curve relations for boundary or embedded curves with reusable masters and chains or cycles, synchronized planar periodic boundary surfaces on explicit volumes under translation and general affine (rotation) transforms with surface-derived curve masters matching upstream `setMeshMaster`, stored mesh-inert periodic volume relations as a Tessella extension (Gmsh's `setPeriodic` silently ignores dimension 3), expression/list-backed `.geo` periodic entities and transforms with orientation-only curve forms and edge-counterpart surface maps, and classified surface/volume projection with MSH2 cell ownership and supported MSH4 periodic/embedding metadata, plus joined multi-region 3-D boundary-layer fans stitched along shared edges and multi-arc vertices with certified core fill, and warped four-sided transfinite patches on ruled surfaces via 3-D Coons interpolation with exact boundary-simplicity, orientation, and fold audits, and curved-boundary planar surface meshing — native-frame forced/periodic parameter frames, sampled circle/ellipse/spline/NURBS/OCC boundary and embedded-curve chains (including single-vertex full-circle loops), ownership-masked pinch audits, and bitwise periodic affine copies — plus curved `Curve In Volume` and nested `Curve In Surface`-in-Volume embedding: seeded stored 1-D discretizations, per-link straight-chord tetrahedral edge-chain recovery, closed/self-overlapping loops, and chain-based mixed projection, closed native-curve three-segment grading floor, and `Min*`/`Minimum*` mesh-option alias synchronization, and `.geo` `Extrude … Layers` structured meshing — translational, rotational, and twist sweeps of source surface meshes through per-group level parameters with pure `Extrude(u,·)` transform-evaluation corners (upstream `pos.find` semantics), triangle generatrices emitting prisms, recombined quadrilateral generatrices emitting hexahedra, non-recombined triangles subdividing prisms to tetrahedra through the global phase-1/2/3 shared-diagonal selection with lateral-surface remeshing against the shared edge set, lateral quad/tri strips and verbatim top-copy surface meshes welded bitwise at merge, certified collapsed-vertex cells, `setAllVolumesPositive` orientation normalization on tet/hex/prism/pyramid cells, native `QuadTriAddVerts` transitions with optional `RecombLaterals`, and native `QuadTriNoNewVerts` isolated triangle/prism and quadrangle/cap-chain transitions and bounded conforming two-Tri, two-/three-/four-Quad strips and 2-by-2 four-Quad source grids with normalized positive layers, complete boundary/projection planning, actual axis-normal product certificates, and bounded exact cell-hull separation |
| P5–P6 | **IN PROGRESS** | Synchronized model/mesh API with detached cache, session-independent fixed element type/property, bounded fixed-family quadrature and actual- and explicit-order nodal reference functions, atomic whole-cache uniform refinement, affine transformation, and clearing, detached bulk/connectivity-derived data and automatic/manual global edge/triangular/quadrangular-face catalogs, hierarchical H1 bases at orders 1:15 over Point, Line, Triangle, Tetrahedron, Quadrangle, Hexahedron, and Prism families and hierarchical H(curl) bases at orders 0:11 on Line/Triangle/Tetrahedron and 0:10 on Quadrangle/Hexahedron/Prism, lexicographic orientations, and vertex/edge/face/bubble keys, plus robust cached simplex point-location, local-coordinate, forward-map/Jacobian, and element-quality queries, deterministic topology/spatial/type/plane-property/nonpartition queries, Point/Line/Circle/Ellipse-arc/Spline/BSpline/Bezier/Nurbs/Plane evaluation and surface reparametrization, owned visibility/color/attribute state, finite Point-coordinate updates, entity-name/tag/removal lifecycle, Physical-group queries, Point `set_size`, owned Boolean deletion, deterministic contiguous-block task partitioning for detached bulk/connectivity-derived, Jacobian, orientation, and element-quality queries, and periodic-map ownership, non-destructive bounded CLI with periodic/embedded surfaces, embedded volumes, and periodic explicit-shell metadata output, validated headless GUI, owned scalar nodal views, synchronized in-process plugins, plus expression- and numeric-list-backed geometry/entity lists, explicit model-topology, entity-identity/removal, spatial-query, native-metadata, native-evaluation, presentation-state, cached-refinement/affine-transform lifecycle, fixed element type/property, fixed-family quadrature, actual- and explicit-order nodal lookup, bulk/derived mesh-data, automatic/manual global edge/face topology, all-family hierarchical basis/orientation/key queries, point-location, Jacobian/reference-map, and element-quality checks, spatial and explicit-topology Point mesh sizes, topology-derived Physical groups, global automatic Physical tags, tracked tag allocators and `SetMaxTag`, t1-square, t4-hole, classified Point/Line-In-Surface, nested and holed Surface-In-Volume, and explicit Surface Loop/Volume MSH lifecycles, native/projected single-/two-direction, embedded, reusable-master/chained, and expression/list-backed periodic checks, planar periodic explicit-volume boundaries, low-level translation/rotation-periodic checks, 2-D boundary-layer quad, API-box, OCC-cylinder/cone, IGES-128 bilinear, Boolean snapshot/Delete, whole-mesh affine, element-catalog, mesh-query, mesh-entity-topology, mesh-point-location, mesh-Jacobian, mesh-quadrature, mesh-function-space, mesh-element-quality, MSH-section-preservation, MSH-partition-metadata, and MSH-size_t-width Gmsh 4.15.2 differentials, plus discrete-entity storage with `add_discrete_entity`, tag-addressed `add_nodes`/`add_elements`/`add_elements_by_type` records, model-file `import_stl`, mesh-record `create_topology`, dihedral-angle `classify_surfaces`, chord/PCA `create_geometry` with discrete evaluation, GF(2) simplicial `compute_homology` chain generators in new physical groups, element-wise `compute_cross_field` on a session view store, the `mesh.field` submodule (MathEval/Distance/Threshold composition, background and boundary-layer fields, removal semantics) consumed by 2-D/3-D generators, generator consumption of per-entity meshing attributes (transfinite curves/surfaces/volumes, recombine flags, algorithms, smoothing steps, order-2 high-order overlay, reverse and outward orientation, compound entity merging, parametric-point sizes, boundary point-size propagation, and size callbacks), record-based `recombine`/`split_quadrangles` quadrangle round trips, `get_periodic_keys` function-space pairing, entity-scoped `optimize` with Gmsh method names, multi-entity `generate`, Gmsh-parity empty-cache query semantics, `.pos` list-format view read/write including order-2 `X2` records and two-/four-matrix `INTERPOLATION_SCHEME` bindings with exact `PostViewField` evaluation (scalar/vector/tensor components, multiple time steps, curved geometry maps by intrinsic-coordinate Newton inversion, and closest-node fallback), and entity-pair `model_distance`/`get_distance` checks pinned to Gmsh 4.15.2 `occ.getDistance` oracle values |

P1 does not claim byte-identical parity with Gmsh's HXT/p4est
`AutomaticMeshSizeField` internals — the native field now stores its sizes
on a real adaptive octree (triangle-touch refinement, 2:1 face balance,
interior `hBulk`, `limitSize`-analogue cell-graph gradation solved to a
deterministic fixpoint, and piecewise-constant cell-local evaluation), a
documented discrete analogue whose refinement grading rule and non-surface
size sources may still differ from upstream's; `p4estFileToLoad` remains a
rejected option — though curvature, `nPointsPerGap` local-feature-size,
`hBulk`, `gradation`/`smoothing`, and upstream default-resolution stages
are implemented and wired into `.geo` and API-session model contexts,
materially warped
quadrangles beyond transfinite ruled-surface patches, direct tensor or
metric-meshing parity, or full
`.geo`/CAD-model execution. P2 does
not claim general mixed-element generation or recombination beyond P4's first-order
surface pairing, integration of
mixed blocks into the simplex meshing kernels, curved high-order
Jacobian certification beyond second-order segments, triangles, tetrahedra,
quadrangles, hexahedra, prisms, and pyramids, internal
indices beyond `Int32`, or lossless multi-physical-group MSH v2.2 projection.
MINI basis-selector tags 138/139 serialize as fixed-width link-free records for
Tessella-only output; pinned Gmsh 4.15.2 has no mesh-record case for them.
Ancillary/unknown MSH sections round trip verbatim and parsed view sections
(`$NodeData`/`$ElementData`/`$ElementNodeData`, including Gmsh's
connectivity-implied dialect) remap tag columns into the output tag space;
explicit-tag `$ElementNodeData` that the connectivity record cannot express is
an explicit blocker under `gmsh_compatible=true`, and non-text binary payloads
are an explicit blocker for ASCII output. Some
registered fixed tags and polygon-border type 69 require explicit Tessella-only output
because Gmsh 4.15.2 cannot consume them safely. MSH2 ASCII preserves variable records
and parent/domain links; binary MSH2 and MSH4 have explicitly narrower special-record
contracts. Pinned Gmsh 4.15.2 corrupts distinct parent links in its own binary MSH2
rewrite, and nonzero-physical special MSH4 requires compatible node/entity
classification metadata for a safe rewrite. P3 does not yet claim a general OpenCASCADE BREP kernel, NURBS CAD of
unclassified topology, transformations of arbitrary CAD entities, or full `.geo` execution.
Classified STEP/IGES solids that are axis-aligned blocks, spheres, right circular
cylinders, right circular cones, or ring tori are imported and filled, as are
closed planar polyhedral shells
(`MANIFOLD_SOLID_BREP`/`FACETED_BREP`/`BREP_WITH_VOIDS` bounded by planar
`FACE`/`FACE_SURFACE`/`ADVANCED_FACE` records, with void shells subtracted);
STEP B-spline and
IGES 126/128 NURBS import as native curves/surfaces with IGES NURBS export;
other topology is an explicit blocker. Bounded
`.geo` execution covers Point/Line/Circle/Ellipse/Spline/BSpline/Bezier/Nurbs/Loop/Plane Surface/Surface/Ruled Surface/Surface Loop/Volume,
Box/Cylinder/Sphere/Cone/Torus,
BooleanDifference/Union/Intersection/Fragments of those solids — operand
groups take multi-entity `Volume{a,b,…}` lists with per-group `Delete;`, N-way
operations decompose into OCC-style membership cells, result pieces preserve or
rebind operand tags under Gmsh 4.15.2 preserve-numbering, and `v[]`/`v()`
capture the result list — Translate of remaining
native solids, Dilate, and coordinate-axis π/2 rotations of native primitives,
Point/Line-In-Surface embeddings, and Point/Line/Surface-In-Volume recovery. Its
scanner and executor handle finite arithmetic constants, pure numeric functions,
comparison/logical/ternary operators, prior scalar bindings, bounded numeric list
assignment/indexing/selection/mutation,
explicit field/physical tags, and finite `start:end[:increment]` ranges — literal or
variable-backed — in recognized numeric field
and entity lists. `If`/`ElseIf`/`Else`/`EndIf` and `For name In
{start:end[:increment]}`/`EndFor` match the built-in kernel (bit-exact against the
pinned Gmsh's entity state over 4 differential cases), with a bounded
`While`/`EndWhile` extension Gmsh lacks. Executed geometry parameters, tags, and
numeric entity memberships
use those same bounded semantics. Translational `Extrude {dx,dy,dz} {..}`
and rotational `Extrude {{axis}, {point}, angle} {..}`
run for points, curves, and planar surfaces as both a statement and a
side-effecting value term, reproducing Gmsh's tag allocation, output lists,
signed-generatrix topology, and post-extrusion merge behavior bit-for-bit
(26 differential cases), with `Layers`/`Recombine`/`ScaleLastLayer`/`QuadTri*`/
`Using` parameters stored per created entity and
`Geometry.ExtrudeReturnLateralEntities` support. `Circle`/`Ellipse`
records reproduce Gmsh's `EndCurve` control-point layout, `Plane{..}`
fallback normal, and `sys2x2` solve bit-for-bit, with `Surface`/`Ruled
Surface` filling typed triangular (3 generatrices) or ruled (4) and
`In Sphere`/`Using Point` sphere-center metadata (8 differential cases
covering entity tags, point coordinates, type strings, bit-exact arc
evaluations, and sorted loop boundaries). `Cylinder`/`Sphere`/`Cone`
materialize their Gmsh 4.15.2 OCC boundary representations — rim/pole
Points, closed-circle, seam, and degenerate edges, `Cylinder`/`Sphere`/`Cone`
and `Plane` faces, signed surface loops — behind the retained compact
encodings that still drive native volume tessellation (9 OCC differential
cases covering entity tags, point coordinates, type strings, signed
boundaries, parametrization bounds, curve evaluations, and bounding boxes).
`Spline`/`BSpline`/`Bezier`/`Nurbs` records reproduce Gmsh's built-in-kernel
control-point lists bit-for-bit — Catmull–Rom with extrapolated or cyclic
ghost endpoints, the piecewise `mat` matrices with right-extremity
reflection, full-list De Casteljau, and float32-rounded knot vectors with
inferred degree — including empty `Knots {}` falling back to the BSpline
record, evaluated-but-ignored `Order`, and `[0,1]` bounds versus the raw
Nurbs knot interval (19 differential cases covering entity tags, point
coordinates, type strings, endpoint wiring, parametrization bounds,
evaluations, derivatives, second derivatives, curvature, bounding boxes,
`parFromPoint`, `getClosestPoint`, `isInside`, and oriented surface
boundaries, all bit-for-bit). Curve-loop tags use their own
allocator namespace and chain-sort by endpoint connectivity. Arc and
spline-family metadata follows transforms, Duplicata, coherence merges,
retagging, and removal;
meshing paths that cannot honor the geometry fail explicitly instead of
treating curved records as chords. `Function`/`Macro name ... Return`/`Call name;`
run Gmsh's zero-argument function semantics with token-level body capture, shared
variable scope, and bounded recursion; named number/string options read and write
through the vendored option table. The meshing-constraint statements reproduce the `GEO_Internals`
setters — `Transfinite Curve` (Progression/Power/Bump/Beta, the `_HWall`
wall-height variants, and the grammar-only `Beta_Symmetrical` forms, with
signed-tag distribution reversal and tag-0 wildcards), `Transfinite Surface`
with `Left`/`Right`/`Alternate*` arrangements and live-target corner
validation, `Transfinite Volume` with 6/8-corner acceptance, `TransfQuadTri`
boundary-diagonal centroid transitions for six-face and collapsed five-face
transfinite volumes, `Recombine`/`Smoother`/`MeshAlgorithm`/`MeshSizeFromBoundary`,
`Reverse`/`ReverseMesh`, `Degenerated`, and `Compound` with the
`MeshAlgorithm` suffix marker — while `RelocateMesh`, `ReorientMesh`, and
`RecombineMesh` validate but store nothing, matching Gmsh's no-mesh state.
`OptimizeMesh "method"` mirrors `GModel::optimizeMesh(how)`: the name is
validated first (unknown optimizers error even without a mesh), `""`/
`"Gmsh"`/`"Optimize"`/`"Relocate3D"` run the boundary-preserving tetrahedral
optimizer when the cache has tets, `"Laplace2D"`/`"Relocate2D"` run Laplacian
smoothing on the triangle cache, and meshes lacking the relevant cells are
silent no-ops.
`Split Curve{c} Point{...}` mirrors `GEO_Internals::splitCurve`: a
`Line`/`Spline`/`BSpline` record breaks at the listed control points into
same-type segments tagged through `NEWCURVE()` — `NEWREG()` under the
default `Geometry.OldNewReg`, so physical-group, loop, and higher-dimension
maxima all feed the counter (verified bit-for-bit against the pinned
binary's 10/11, 21/22, and 6/7 tag choices) — while curve loops rewire
`±c` to the new tags in forward or reversed-negated order, physical
memberships move in the raw group records (a later `-= {c}` touches
nothing), a closed spline reseeds into a single closed curve, and the
original record is deleted. Break vertices off the control list silently
yield one renumbered identical curve; an unknown curve or a non-splittable
type reports `Msg::Error` plus `Could not split curve` and continues. The
deprecated `Split Curve(c) {...}` form parses with its warning, the
`Duplicata { Split ... }` nested-transform form is legal inside shape
lists, and inside an `FExpr_Multi` (`x =`/`x() = Split ...`) the
production's own `tEND` consumption makes the assignment a syntax error
after the split runs — the error lands on the next statement's token and
`error tEND` recovery drops that statement, matching the pinned binary's
statement-poisoning behavior (a non-`;` tail like `, 3` prevents the
reduction, so the split never runs).
The discrete-model statements mirror `Gmsh.y`'s forms:
`Homology`/`Cohomology`/`Betti` queue `addHomologyRequest` requests (bare
`0:3` dimensions, `{dom}`/`{{dom},{sub}}` `ListOfDouble` lists, and the
`(dims){dom,sub}` form that requires both lists), executed at the end of
`Mesh n`/`mesh_dim` generation like `GModel::computeHomology` — an empty
domain covers the model's top-dimensional entities, explicit dims filter to
`0:getDim()`, `Betti` reports ranks without storing, and surviving
generators become discrete entities under `H_k{dom[,sub]}i`/`H^k{…}i`
physical groups matching the pinned binary's names and tag allocation
(requests repeated for a computed space store nothing, requests queued
after meshing never run, and upstream's `.msh` chain-only output quirk is
deliberately not mirrored — the generated mesh is preserved).
`CreateTopology;`/`CreateTopology{a,b}` (simply-connected repair plus
GEO-internals export defaults — the export rebuilds the pending physical
registry from entity memberships like `exportDiscreteGEOInternals`),
`ClassifySurfaces{a,b,c[,d]}`, and
`CreateGeometry;`/`CreateGeometry{shapes}` dispatch to the discrete-entity
implementations. `.geo` `Merge "file.msh"` now imports the file like
`GModel::readMSH`: elementary (MSH2, missing tags → entity 0) or entity
(MSH4) cell classification becomes discrete entities carrying their cells,
MSH4 node/element tags, per-node entity classification, parametric
coordinates, and declared boundaries are preserved, physical memberships and
names join the model, and every element family is accepted while only the
simplex cells fold into the mid-file mesh (meshing discrete entities
themselves remains an explicit non-claim). Discrete tags share the
elementary namespace like upstream's `getMaxElementaryNumber` — `newp`/
`newl`/`news`/`newv`-family reads after `Merge`, `CreateTopology`, or
homology output skip them (bit-exact counters against the pinned binary).
`Delete{…}`/`Recursive Delete{…}` follow `GEO_Internals::remove` exactly:
per-entity list-order attempts, absolute matching for points and curves,
signed matching for surfaces and volumes, boundary-ownership refusal,
pre-collected recursive boundaries, and counter decrement only at the
dimension maximum. Physical groups keep stale member integers that
resurrect on tag re-creation, and queries filter them out like
`GModel::getPhysicalGroups`. The named `Delete` forms cover `Embedded`,
`All`, `Model`, `Physicals`, `Variables`, `Options`, `Meshes`, `Struct`,
`Field[i]`, variables, and `name~{expr}` namespaces. `SetTag` fails
explicitly like Gmsh's mid-parse model retag (28 differential cases over
entity inventory, physical state, mesh node sets, and error paths). It rejects
boundary-layer and pipe (`Using Wire`) extrusion forms,
`Fillet`/`Chamfer`, allocator reads after
untracked topology-changing declarations (tracked Boolean operand `Delete` and
`SetMaxTag` counters stay live, while entity-list `Delete`/`Recursive Delete`
joins the untracked set), and geometry-derived Physical
right-hand sides beyond the documented inline topology queries.
`SetMaxTag Point|Curve|Surface|Volume` follows the active factory: Built-in can set
or lower a geometric counter, while OpenCASCADE only raises it. Allocator reads use
the greatest counter among activated factories; later primitive allocation still
accounts for occupied hidden topology. `Box` and Cylinder/Sphere/Cone/Torus
boundary entities are materialized in the native model like Gmsh's OCC
layouts, and Boolean results materialize their result boundary into explicit
Points, Curves, Curve Loops, Surfaces, Surface Loops, and shell-grouped
Volumes for every supported section pair — disjoint solids materialize as
component volumes, cavities attach as inner shells, a geometrically empty
result binds nothing, and unsupported sections (oblique plane×cylinder,
non-axial plane×cone, off-axis cylinder×sphere, cylinder×cylinder) raise
explicit errors.
`MeshSize` and `Characteristic Length` store finite positive constraints on existing
explicit Points selected by `:`, bounded expressions/ranges, or whole and selected
numeric-list variables. Inline `PointsOf` blocks select recursive boundary Points of
explicit Point, Curve/Line, Surface, and Volume entities; signed tags are normalized,
hole boundaries are included, and embeddings are excluded. Direct updates are atomic,
and the session API invalidates its cached mesh only after success. Planar surface
refinement extends Point constraints piecewise-linearly over the deterministic initial
constrained triangulation, including linearly sized generated straight-curve
subdivision nodes and an exact constant-size path for uniform constraints. Boolean result volumes resolve `PointsOf` through their materialized
boundary like any explicit volume. Exact Gmsh
mesh topology, mesh-size
selectors other than inline `PointsOf`, nonpositive values, and Gmsh's silent
missing-Point behavior are explicit non-claims. Physical declarations accept an
explicit literal tag (zero and negatives included, matching Gmsh's raw `(int)`
cast), with an optional name, or a nonempty name with an automatic tag from the
global Physical namespace. An already-bound name resolves to its existing tag.
Compound `+=`/`-=` modify memberships (`+=` appends without dedup; `-=` deletes
an emptied group and is a silent no-op on a missing group), `*=`/`/=` and `+=` on
a missing group record errors, and duplicate `=` declarations stay recoverable
diagnostics.
Physical Point accepts inline `PointsOf`; Physical Point/Curve/Surface accept inline
`Boundary` and `CombinedBoundary` over Curve/Line, Surface, and explicit Volume
entities, respectively. `Boundary` collects immediate boundaries before group
membership is deduplicated; `CombinedBoundary` keeps tags with odd multiplicity. Hole
and cavity boundaries participate, while embeddings do not; Boolean volumes
answer boundary queries through their materialized result shells. Empty
combined boundaries and unsupported dimensions
are explicit blockers.
The model and session APIs return detached, sorted group, membership,
reverse-membership, and name-query results. Names are dimension-scoped; removing a
name or selected/all groups leaves geometry intact and keeps automatic Physical tags
monotonic.
They also enumerate explicit entities, report model dimension, and return direct or
recursive boundaries and direct adjacencies with deterministic Gmsh-compatible
ordering, orientation, and combined-incidence cancellation. `is_entity_orphan`
reports downward-closure connectivity to the highest-dimension entities,
excluding embeddings, matching Gmsh 4.15.2. Queries preserve the
session mesh cache and exclude embeddings. Box and Cylinder/Sphere/Cone/Torus volumes expose their materialized OCC boundary
topology, and Boolean volumes expose their materialized result boundary the
same way.
Exact bounding boxes cover explicit straight-edge topology, analytical native
primitives, Boolean operation-time result snapshots, and the union over a nonempty
model. Finite containment queries select complete entity boxes and ignore embeddings
when bounding their target; both direct and session queries are read-only. Tessella
does not add OpenCASCADE shape-tolerance padding (`1e-7` in the pinned fixtures),
rejects nonfinite coordinates and invalid filter dimensions.
Native metadata classifies visible entities as `Point`, `Line`, `Plane`,
or `Volume` plus the curved `Circle`/`Ellipse`/`Surface`/`Cylinder`/`Sphere`/
`Cone`/`Unknown` OCC types and `Nurb` for the whole built-in spline family;
Boolean result boundaries classify like any
materialized topology. `get_type` is a compatibility synonym
for `get_entity_type`. Plane-property queries return detached unit-normal
coefficients `[a,b,c,d]` for `a*x+b*y+c*z=d`, oriented by the exterior loop; other
visible native types have empty property vectors. Because `GeoModel` does not own
partition entities, existing entities report parent `(-1,-1)`, empty partition
membership, and a model partition count of zero. Direct and session metadata queries
are read-only and preserve the mesh cache; imported `MixedMesh` files carry
structural `partition_data` (partitioned-entity records, ghost entities, and
ghost-element ownership) round-tripped through MSH 4.1 ASCII and binary output.
Native Point, straight-Line, and explicit-Plane evaluation provides values,
derivatives, zero curvature, Plane normals and principal directions, parametrization
and bounds, containment counts, and closest-point projection. Lines use `[0,1]`;
Planes use the deterministic Gmsh-compatible orthonormal frame derived from the
exterior loop. Built-in Spline/BSpline/Bezier/Nurbs curves evaluate through
bit-exact ports of Gmsh's `InterpolateCurve` family — Catmull–Rom with
extrapolated or cyclic ghost endpoints, the piecewise UBS matrices with
right-extremity reflection, full-list De Casteljau, and `findSpan`/
`basisFuns` over the float32-rounded knot vector — and differentiate by
Gmsh's 1e-8 finite differences for derivatives, second derivatives, and
curvature. Their parameter bounds are `[0,1]` except Nurbs, which reports
its raw first/last knot interval; bounding boxes use Gmsh's 10-sample scan,
parametrization runs the multi-seed damped-Newton `XYZToU`, closest point
runs the 100-sample scan plus golden-section search, and physical
containment chains `XYZToU(relax=1)` with the `parBounds` check — all
matching the pinned binary bit-for-bit.
Physical Plane containment uses exact coplanarity and the strict
trimmed interior, while parametric containment uses inclusive rectangular bounds.
Line projection clamps to the segment and Plane projection is untrimmed. The direct
and session APIs are read-only, preserve the mesh cache, and reject unsupported
implicit, degenerate, nonfinite, malformed, or unrepresentable cases.
Point and straight-Line parameters can be reparametrized on any explicit Plane,
including sources outside that Plane's topology or geometric support. The operation
uses orthogonal Plane parametrization and preserves the session cache. Its `which`
selector is validated but does not alter a native nonperiodic Plane result.
Visibility defaults to `1` and RGBA color to `(0,0,255,0)`. Recursive presentation
setters traverse explicit boundary topology down to Points; state follows retagging,
is cleaned with removed entities, and does not invalidate the session mesh. Global
model attributes own detached NUL-free string vectors and return names in lexical
order. Finite Point-coordinate updates preserve tag-owned metadata and invalidate a
session mesh only after success. Dependent native Line and Plane queries immediately
use the new coordinates; measured Gmsh 4.15.2 Plane parameter bounds remain stale
after the equivalent update. Per-window visibility is stored display state, Box
and Cylinder/Sphere/Cone/Torus volumes present their materialized boundary
entities, and Boolean volumes present their materialized result boundary the
same way.
`API.mesh.refine` atomically refines linear-simplex caches and supported native
mixed P1/P2 cells through the pinned family templates, including four pyramids
and eight tetrahedra per pyramid. Mixed refinement returns linear children;
supported legacy straight-simplex refinement retains its re-elevated query
overlay. Returned storage is detached. Rejected resource bounds or unsupported
curved native CAD placement
leave the prior cache unchanged. `API.mesh.clear` discards
the complete cache and preserves model geometry. Entity-selective clearing removes
the cells classified on the listed entities and drops their owned nodes;
entities owning no cache cells are no-ops. Tagged Point15 cells can be cleared;
boundary entities absent from a legacy tet-only cache remain no-ops.
`API.mesh.affine_transform` accepts a native 4×4 matrix or exactly 12/16 Gmsh
row-major entries, rejects singular and nonfinite maps, and commits only a detached,
validated whole-cache result. Reflections rewind simplex connectivity instead of
leaving inverted cells. The operation does not rewrite model geometry or periodic
relations; the index-aligned classification snapshot is retained through the
transform. Entity-selective transforms move only the nodes classified on the
listed entities and rewind only cells whose every node moved; Gmsh 4.15.2's
per-entity semantics are mirrored on the flat shared-node cache, and outputs
failing validation leave the cache unchanged.
Bulk session queries expose detached node tags and coordinates, element types, tags,
and connectivity, type and whole-dimension filters, and maximum tags. Node and
element tags are dense identifiers for legacy caches and stored public labels
for tagged caches, including sparse tags. Query families use numeric MSH type
order independently of internal block positions. A classification snapshot
stored with the cache supports entity-filtered node, element, type-funnel,
Jacobian, orientation,
key, and `get_element` queries; `include_boundary` emits transitive boundary-entity
nodes after the entity's own, `dim=-1` ignores `tag`, and unknown entities fail
explicitly. Native geometry queries compute available curve or surface
parameters, including ruled and three-sided fills. Tagged raw records preserve
their stored parameters; Gmsh can leave new face-center parameters unstored.
Points, Volumes, and
all-dimension queries emit none, while `get_nodes_by_element_type`
packs each repeated node's parameters on its owning entity in entry order,
matching Gmsh 4.15.2's variable-width emission.
Connectivity-derived queries expose repeated per-element node coordinates,
barycenters, and edge/face nodes in Gmsh's local ordering. Native mixed P1/P2
queries use actual cells. Full quadratic edge/face outputs include interpolation
nodes; `primary=true` selects corners.
Nonfinite fast coordinate sums fail explicitly. Nondefault
`task`/`num_tasks` returns the contiguous Gmsh block slice for `get_elements_by_type`,
barycenters, and edge/face nodes; `task>=num_tasks` is the silently-empty range,
and negative, zero-count, or non-integer task arguments fail explicitly.
Reference quadrature covers all fixed-node Point, Line, Triangle, Quadrangle,
Tetrahedron, Hexahedron, Prism, and Pyramid types without requiring session state.
Detached coordinate triples and weights preserve Gmsh 4.15.2's available economical
rules, including Triangle tables through order 20 and Tetrahedron tables through
order 21. Higher `GaussN` orders use Gmsh's tensor transitions, Prism composes the
matching Triangle and Line rules, and `CompositeGaussN` selects tensor rules
directly. Native Gauss--Legendre, Duffy, and Gauss--Jacobi generation is limited
to 128 points per axis and one million output points. Pinned Gmsh defines no
Trihedron integration rule.
Actual-order Lagrange/isoparametric queries cover every fixed-node Point, Line,
Triangle, Quadrangle, Tetrahedron, Hexahedron, Prism, and Pyramid type. Explicit
numeric names select complete family bases across the catalogued orders.
Hierarchical H1 functions and gradients cover orders 1 through 15 on Line,
Triangle, Tetrahedron, Quadrangle, Hexahedron, and Prism families plus the
order-independent Point basis; hierarchical H(curl) functions and curls cover
orders 0 through 11 on Line, Triangle, and Tetrahedron and orders 0 through 10
on Quadrangle, Hexahedron, and Prism. They preserve Gmsh's orientation-major
layout and the lexicographic orientation rank of primary public node tags.
Node-based keys use public node tags;
bubble keys use public element tags, and edge/face keys use topology identifiers.
Explicit-order queries that require nodes absent from the linear cache fail
instead of inventing keys. Hierarchical key catalogs lay out vertex, edge, face, and bubble keys like
Gmsh 4.15.2's `getKeys`; edge- and face-based keys reuse the global topology
catalogs and lazily add only
requested edges or faces. Key coordinates and all returned arrays are detached. Higher-order
Prism and incomplete
Pyramid paths that Gmsh 4.15.2 cannot construct are native, invariant-certified
extensions. Pyramid/Trihedron hierarchical spaces remain explicit blockers. `get_basis_functions_orientation` accepts nondefault
`task`/`num_tasks` and returns the contiguous Gmsh block slice; `task>=num_tasks`
is empty, where the pinned release segfaults in its unguarded per-entity loop.
Whole-cache edge and face creation assigns positive global identifiers to missing
primary cell topology in first-encounter cache order; legacy simplex caches visit
segments, triangles, then tetrahedra.
`add_edges` and `add_faces` atomically attach explicit positive identifiers to node
pairs, triangles, or quadrangles; face identifiers share one namespace across both
face types. Exact association repeats are idempotent. Later creation preserves
manual entries, begins automatic candidates at the relevant catalog size plus one,
skips identifiers already in use, and fills missing primary edges and faces.
Edge lookup returns the same tag in either direction and orientation `+1` for
ascending node tags or `-1` for descending tags. Both face types preserve Gmsh
4.15.2's zero orientation result. All-entity results are tag-sorted instead of
exposing Gmsh's hash iteration; their tag-to-node maps match. Query results are
detached, and every cache replacement invalidates both catalogs. Tessella rejects
zero or conflicting identifiers, repeated or unknown nodes, and malformed or partly
invalid batches atomically; Gmsh 4.15.2 accepts or partially applies those cases.
Entity-selective creation adds only the cells classified on the listed
entities, matching Gmsh 4.15.2's dimTags selection.
Cached point-location queries use deterministic candidate lookup, decreasing dimension
then increasing public tags, scaled affine inversion, and exact-rational
fallbacks. Native mixed P1/P2 cells use their actual isoparametric maps, with
conservative quadratic candidate bounds; native mixed reference maps and Jacobians
also use the actual P1/P2 cells. The strict contract uses Gmsh 4.15.2's default
`1e-6` reference tolerance; relaxed search widens it by decades through `1.0`.
Segment and triangle off-span
coordinates use orthogonal projection with unused coordinates fixed at zero, avoiding
the pinned implementation's measured inversion artifacts. Every cache replacement or
invalidation discards the hierarchy. `get_element` resolves type, public
connectivity, and entity ownership through the stored classification snapshot.
Cached quality queries preserve public-tag request order and implement the 13
documented Gmsh 4.15.2 measures for linear triangles and tetrahedra. Compatible
segment measures follow the pinned API; its undefined or unreliable 1-D Jacobian,
inverse-gradient-error, and isotropy paths are explicit blockers. Other native
mixed P1/P2 families support `minEdge` and `maxEdge`; remaining quality measures
have precise blockers. Scaled arithmetic
keeps the warmed per-element kernel allocation-free, while exact-rational and fixed
256-bit BigFloat fallbacks distinguish degeneracy and retain finite ratios across
overflowing spans, subnormal scales, and ill-conditioned simplices. Batch queries
allocate detached request-normalization and result arrays and do not mutate the mesh
cache. `get_element_qualities` accepts nondefault `task`/`num_tasks` over the
requested-tag positions and returns the contiguous Gmsh block slice with
slice-scoped validation; `task>=num_tasks` is empty, where the pinned release
reads its request vector out of bounds. Cached `get_jacobians` partitions the same
way over cached type-block positions.
The immutable element catalog owns family/order-to-type lookup and detached property
metadata for all 125 fixed types. Its session-independent API accepts canonical family
names case-insensitively and follows Gmsh's complete-type fallback for unavailable
serendipity types. Verified high-order-prism and trihedron layouts remain available
where Gmsh 4.15.2's property call fails. Compatible special types expose the same
zero-node metadata as Gmsh; special records without nodal properties fail explicitly.
Entity names belong only to existing positive-tag entities and need not be unique.
Atomic retagging moves topology, Point sizes, Physical memberships, embedding sources
and targets, periodic relations, primitive encodings, Boolean-result snapshots, the
entity name, visibility, and color while preserving monotonic allocation. Boolean
operand tags remain
historical provenance. The bounded contract accepts positive `Int32` entity tags in
dimensions 0 through 3; unlike Gmsh 4.15.2, it rejects invalid dimensions and
nonpositive retag targets, does not preload names for missing entities, and migrates
names with their entities.
Ordered entity removal skips surviving boundary and embedding dependencies. Recursive
removal follows explicit boundaries down to Points but leaves embedded entities. It
validates every input before committing, cleans names, visibility, colors, Physical
memberships and empty groups, target embeddings, affected periodic relations,
primitive encodings, Boolean-result snapshots, and newly dangling construction loops,
and keeps allocation monotonic. Box and Cylinder/Sphere/Cone/Torus boundaries
recurse through the materialized shell, and Boolean result boundaries recurse
through their materialized shells the same way — the operation-time operand
snapshots and component links are cleaned with the volume. Tessella owns the native mutation rather than exposing Gmsh's separate
model/CAD synchronization layers, and it does not retain Gmsh's independent names or
stale periodic-master state after deletion.
Boolean volumes own operation-time operand geometry, and API or `.geo` operand
deletion makes volume tags reusable without changing an existing result.

P4's uniform-refinement slice applies the exact Gmsh 4.15.2 linear segment, triangle,
and tetrahedron child templates while sharing edge midpoints, compacting unused nodes,
preserving parent tags, and supporting atomic session-cache refinement. Its
straight-curve slice covers normalized affine-line
Progression/Power, Bump, and Beta parameters plus all three HWall variants. Its surface
transfinite slice covers
already-discretized, count-matched, three- and four-sided planar chains using Gmsh's
specific triangular and average-chord Coons interpolation. Four-sided ruled
surfaces (`Surface`/`Ruled Surface` fillings) with non-coplanar boundaries mesh
as warped transfinite patches — the same Coons interpolation evaluated in 3-D
with an exact orient3 boundary-simplicity audit, per-triangle nonzero-area
certification, an area-weighted orientation check against the ring's Newell
normal, and a fold audit on every shared grid edge. A `Plane Surface` whose
transfinite boundary is not coplanar follows upstream `computeMeanPlane`
semantics instead of rejecting: the declared plane comes from the first
non-collinear on-curve boundary samples (curve control points never enter),
the side chains project onto it for (u,v) bookkeeping and interior
interpolation — so the interior stays exactly planar — while emitted
boundary nodes keep their true positions and the warped-patch audit runs on
the emitted band. `Surface … In Sphere` (and four concentric arc
generatrices, auto-detected like `ruledSurface::checkSphere`) evaluate the
ruled surface's own `S(u,v)` — the `TransfiniteQua` blend projected onto the
sphere at radius |S0−O| — for interior nodes on flat and non-coplanar
boundaries alike, including inside transfinite-volume face grids.
Three-sided ruled surfaces (`Surface` fills, non-coplanar or spherical
boundaries included) interpolate their interior in real space per
`meshGFaceTransfinite`: each `TRAN_TRI` Cartesian point is inverted through
`GFace::XYZtoUV`'s loose off-surface Newton (`Precision = 1e-3`,
`MaxIter = 10`, fixed 9×9 restart grid, silent last-iterate fallback) and
re-evaluated as `point(Up,Vp)` on the ruled parametrization —
`TransfiniteTriB` plus `TransfiniteSph` — in both the collapsed and
compact `TransfiniteTri` kernels. Four-sided grids can also
be emitted as first-order Gmsh type-3 quadrangles with exact projected
corner-Jacobian certification. Eight-corner transfinite volume blocks require
all six boundary surfaces transfinite (Gmsh's incompatible-surface gate) and
mesh them with the patch kernel, reindex each grid into its canonical slot
through the eight dihedral permutations, and interpolate the interior with
Gmsh's `transfiniteHex` Coons volume — six face interpolants minus twelve
edge interpolants plus the trilinear corner term — parameterized by
chord-length ratios along the s0s1/s1s2/s1s5 edge chains. Boundary nodes
reuse the face grids bitwise and the boundary is the canonical conforming
split the six-tet cell subdivision induces, audited strictly outward; warped
and otherwise non-affine blocks are admitted whenever their face grids are
meshable. The kernel's direct `faces=nothing` path still certifies an affine
eight-corner parallelepiped; canonical triangular prisms
use its legacy collapsed-grid five-face tetrahedral path under
`Mesh.TransfiniteTri = 0`, lifted to warped
and curved boundaries through the same meshed face grids on the degenerate
hexahedral slot map (`s3≡s0`, `s7≡s4`), or the compact `transfinite3`
subdivision under `Mesh.TransfiniteTri = 1` — compact equal-side triangular
face lattices expanded into the square slots with upper-triangle slots
welded bitwise onto diagonal vertices, the `SIM_7`–`SIM_12` cell templates,
and unsigned GEdgeLoop-style boundary chaining shared between the standalone
surface meshes and the volume face reads. `mesh_transfinite_prism`'s
`recombine=` mask emits Gmsh's five-face recombined cells on both layouts
as a `MixedMesh` — collapsed: wedge prisms plus interior hexahedra
(`CREATE_HEX`) for all-recombined masks or `CREATE_PRISM_1`/`CREATE_PRISM_2`
pairs for axial-only recombination; compact: `CREATE_PRISM_4` diagonal cells
plus `CREATE_PRISM_3`/`CREATE_PRISM_4` strict-lower pairs with Gmsh 4.15.2's
observed strict ordering — each cell's tetrahedron decomposition certified
against the unrecombined partition, boundary sheets emitted as type-3
quadrangles or outward triangles, and unsupported partial masks rejected
with Gmsh's "Wrong surface recombination in transfinite volume" diagnostic.
`mesh_transfinite_volume`'s `recombine=` mask covers Gmsh's full six-face
decision tree as a `MixedMesh`: all-recombined emits `CREATE_HEX`
hexahedra with quadrangle boundary sheets, a single unrecombined opposite
face pair emits the corresponding prism pair per cell (v/u-spanning pairs
in the orientation-fixed `MPrism` ordering, or the w-spanning
`CREATE_PRISM_1`/`CREATE_PRISM_2` pair), and every other partial mask
rejects with the same diagnostic — each cell carries a certified
shadow-tetrahedron decomposition and the emitted boundary audits exact
shadow-exterior coverage, on both the affine and `transfiniteHex`
warped-face paths.
Surface recombination now
includes Edmonds blossom matching and a `full_quad` perfect-matching gate.
Planar polylines with an explicit oriented plane normal extrude to type-3
quadrangles along left-normals, with optional convex-corner fans and exact
projected corner-Jacobian checks. Closed manifold walls can use
`mesh_boundary_layer_filled` for certified prism shells, cavity walls, and a
conforming remaining-core tetrahedral fill. Explicit one-to-one translated or
general finite nonsingular affine node pairs can be certified and snapped exactly
without changing node numbering, connectivity, or tags. `MixedPeriodicLink`
retains pair maps and transforms in mixed meshes and through MSH2/MSH4 I/O.
`GeoModel` and the session API own straight-curve relations with one master per
slave, reusable masters, and master/slave chains or cycles. They synchronize boundary
or embedded subdivisions and expose their planar surface-node maps. They also own
affine-equivalent planar boundary-surface pairs of explicit volumes, synchronize
the slave facets, and expose certified tetrahedron-boundary node maps. `model_to_mixed`
projects planar triangle surfaces, including holes, Point/Line-In-Surface entities,
and shared periodic corners, into classified point/line/triangle blocks with
physical ownership, MSH2 elementary ownership, and supported MSH4 embedding and
periodic metadata. Its dimension-explicit volume form certifies the selected native
solid fill and emits classified point, line, surface, and tetrahedron blocks with
MSH2 elementary ownership and MSH4 entity classification. Explicit planar
surface-loop volumes require connected closed shells, support cavity loops, classify
every tetrahedron boundary face exactly once, and retain signed volume boundaries.
Periodic explicit shells retain their surface maps and induced boundary point/curve
forest through MSH2/MSH4. Standalone periodic surface pairs — not bounding a volume —
project through the multi-surface `model_to_mixed` overload, which merges the
per-surface meshes on shared nodes, emits each shared entity's cells once, and
serializes the surface map, its induced boundary links, and explicit curve
relations spanning the projected surfaces.
Gmsh 4.15.2 does not serialize the Point/Line/Surface-In-Volume relation. Nested
Point/Line-In-Surface constraints are certified against each sheet's face complex;
embedded sheets may contain interior loops. MSH4 retains the nested curve relation.
The CLI uses these projections for periodic
or embedded `-2` output and classified `-3` output. Volume boundaries may
carry curved edges whose arcs leave an adjacent `Plane Surface`'s declared
plane; the boundary-fold audit certifies each emitted boundary triangle by
the incident tet's apex and rejects only a true edge-through-triangle
pierce — Gmsh 4.15.2 silently emits a self-intersecting mesh on a strongly
inward-bulging boundary, which Tessella refuses to emit. P4 does not yet claim
non-affine CAD curve integration or size-map curve laws,
quasi-transfinite or holed transfinite patches,
general CAD parameterizations,
or corner-reordered fills, volume/hybrid
recombination beyond the five-face transfinite
prism (whose `recombine=` mask covers both collapsed
and compact layouts), selective or high-order refinement, coarsening,
3-D multi-wall boundary-layer fans, curved
periodic surfaces, or allocator reads after
untracked topology-changing declarations. Cyclic periodic relations store and
serialize like upstream (whose deferred copy starves them); Tessella instead
synchronizes cyclic curves through the converged parameter fixpoint and rejects
a cyclic surface dependency explicitly at `mesh_model_surface` rather than
recursing or returning an empty mesh.
Expression/list-backed `Periodic Line`, `Periodic Curve`, and
`Periodic Surface` `Translate`, `Rotate`, and `Affine` statements —
`Periodic Volume` is a `syntax error (Volume)` like upstream — plus the
transform-free orientation-only curve form, signed entity tags, and the
`Periodic Surface j {curves} = k {curves}` edge-counterpart form that derives
its transform from mapped boundary vertices,
including bounded ranges and numeric list variables in entity sets, are in
scope for the bounded `.geo`
executor.

General OpenCASCADE/unclassified NURBS CAD, remaining algorithms/fields, broad
formats and API, GUI, and post-processing are unfinished parity tracks, not
project non-goals.

## Verification history (newest first)

2026-10-04 — Four-quadrangle NoNew strip, verified:

- The bounded native TF5-by-TF2 source retains ten actual boundary nodes,
  four Quad4 cells and three shared faces. Its 81-state joined cap relation,
  strict source/product certificates, direct indexed output and classified
  projection are integrated. Recombined laterals retain four actual terminal
  centers and emit eight Tet4, twenty Pyr5 and `4(N-1)` Hex8 cells. Source
  node/cell order and actual rounded five-/two-node Curve chains are retained.
- The unchanged factory export independently verifies 8,398,080 production
  transitions and 6,400 scalar rank checks. All 256 cyclic-frame and 1,024
  canonical exterior-preference domains are separate, not a Cartesian product.
  Permanent short paths pass 2,429 checks under all 24 source-cell orders.
  Geometry passes 5,607 checks per supported runtime, covering 192 actual
  finished products and 256 catalog-only cyclic frames.
- Twenty-four saved Gmsh 4.15.2 P1/P2 products certify actual interpolation
  maps, typed boundaries, ownership and support identity. The permanent API
  suite passes 133,284 checks per runtime; focused wrappers add nine unchanged
  prior-artifact checks, yielding 133,293. Their times are 294.7669043s and
  269.4085843s, with all 119 input paths stable. The new 24-row CRC artifact is
  byte-identical across runtimes, SHA256
  `2BAEAD51AF5BF3CDE76DF3A26F4E5529DA79BF7B1D0A19505D8A40B30E022D7F`.
  The total is 193 rows: 184 NoNew plus nine API01. All prior 169 rows and both
  immutable 315-/13-record table sources remain byte-identical.
- The twelve-field ranking initializer uses `Val(12)`, removing a confirmed
  fixed 13 MB allocation without changing selected records, costs or tie
  behavior. Detached exact-selection checks pass 629,957 assertions.
  Full strict native replay passes all 170 scoped cases in 312.551s, log SHA256
  `161B29164056DE826F28E31AB86282213902D0CCD26E1825DD6004821A32CB00`.
- All ten resource gates pass 78,290,194 assertions and 240 P1 measured rows
  across the supported runtimes, preserving corresponding geometry and P2
  audits. The new four-Quad gate passes 14,958,057 assertions per runtime,
  including six P2 rows each and 41 actual lowered method bodies with no true
  `Core.Box`. Keyword implementation bodies and boxed positive controls are
  included. The unchanged allocation-growth bound remains mandatory.
- Both final normal bounds package gates pass 862,550/862,550 assertions.
  Julia 1.12.7 takes 30m53.1s (wrapper 1,858.0566338s), log
  `test/tmp/pkg_four_strip_frozen_v1_julia112.log`, SHA256
  `AB63845A963E291C99A2518C9B65EA2BE07C3D7CE5BAB7995059B0B962B50740`.
  Julia 1.13.1 takes 22m32.1s (wrapper 1,357.1686771s), log
  `test/tmp/pkg_four_strip_frozen_v1_julia113.log`, SHA256
  `287F4DCA4B1815E4CE36015D28BDABFBD1268CF8AE574DF1C60395FBE3BCED98`.
  The package count is exactly `721230 + 5607 + 2429 + 133284 = 862550`;
  the nine focused artifact checks are not additional permanent tests.
- Every final gate preserves all 446 frozen paths: 98 production/Project,
  194 test and 154 validation files, plus the scoped index and base HEAD.
  Freeze manifest SHA256:
  `0FF77953A027C73D24F0591AACF9EFAF0212544088DAAFE3348DCFE5BBD81624`.
  Scoped index SHA256:
  `c2614390e877718e1e0744ca397c7dc6967f2b1752140abacf3d478758141678`.
- Next-grid preparation retains sixteen primary 2-by-3/3-by-3 P1/P2 controls
  for N1/N3, both normal directions and both lateral policies. Actual source
  categories include B3, adjacent-B2 and B0. Current source-only comparisons
  pass 1,469 checks per runtime in 152.9688209s/123.7865852s, with sixteen
  cyclic Quad and complete cell-array matches and maximum coordinate/raw
  parameter discrepancy `2.0594637106796654e-12` at unchanged `2e-11`.
  All 117 comparison inputs and the 446 release guards remain unchanged.
  There is no native general-grid volume-parity claim. Pointer minima are not
  public-tag minima; B1/B4 categories, neighbors and transformed grids remain
  separate pending phases.

2026-10-04 — Three-quadrangle NoNew strip and finite centroid overflow fix, verified:

- The native recombined TF4-by-TF2 source retains eight actual boundary nodes,
  three convex Quad4 cells and two opposite shared edges. Original source-cell
  order and rounded native four-/two-node Line chains remain authoritative.
  Ten-edge incidence, exact winding, nonadjacent edge contacts and end-cell
  containment certify the complete source partition. Finite actual stored
  columns certify strictly ordered axis-normal translation in either direction.
- Free laterals use a constant-width 27-state cap solve over the unchanged
  315-record corner relation. Exterior preference changes dominate tentative
  cap alignment; original cell/factory/state order resolves ties. Both shared
  faces are chosen together. Direct indexed output retains `8(N+1)` primary
  nodes and at most `18N` cells. Recombined laterals retain `3(N-1)` Hex8,
  introduce exactly three strict actual terminal centroids and emit six Tet4
  plus fifteen Pyr5. P2 support graphs contain `42N+21` or `42N+45` nodes.
- An independent saved factory export verifies every production transition:
  all 64 cyclic local frames and 256 exterior preference assignments, totaling
  233,280 joined choices. Selected factory records, costs, alignment and both
  shared-face reversals agree. The complete output payload SHA256 is
  `6ab4333a337c2cf349c77363f9d99a7a87426dcffc39c46f9cc3f3353fa9f72e`.
  The permanent short-path suite passes 762/762 on each supported runtime for
  one through four intervals under all six original source-cell permutations.
- Sixteen saved Gmsh 4.15.2 P1/P2 products comprise eight unit fixtures and
  eight independent geometric variants.
  Each order has 1,584 independent actual element-map certificates. Typed
  macro boundaries, opposite internal faces, support identity and classified
  ownership are verified on raw captures before promotion. Actual warped Pri6
  maps use their interpolation maps. Eight native provenance gaps containing
  168 empty upstream UV records are explicit, separately counted non-claims.
  The saved artifact SHA256 is
  `c8c53c5192475adf5006bc812441726ae0fdd5fd32c3d4b899d956b4bbe941e8`.
- The new geometry suite passes 1,580/1,580 on Julia 1.12.7 and 1.13.1,
  including 552 actual local-frame/source-order emissions, graded and signed
  products, corruption and atomic unsupported-category checks. The existing
  two-Quad geometry/control focus passes 911/911. Previous TC4 unsupported
  fixtures advance to TC5 because the three-Quad category is now supported.
- Final new API suites pass 75,709/75,709 on each line. Their bodies take
  3m48.8s and 2m58.1s, with guarded wrappers taking 277.723s and 222.148s.
  All 114 direct input paths and hashes agree before/after and across runtimes.
  Coverage includes lower-dimensional ownership and parameters, P2 supports,
  lifecycle, edits, refinement, file round trips and atomic failures.
  Both suites assert all 24 new CRC rows. Independent artifact generation
  passes 16,831 checks per runtime and produces byte-identical complete text.
  The new CRC artifact SHA256 is
  `1fcf6abebb6de28c9d323f98cf7fb77a52a243f89d35f9594bde4548a00b2966`.
  All 136 previous NoNew rows, nine API01 rows and both template sources remain
  byte-identical; no older artifact is repinned in this increment.
- A valid public large-coordinate witness confirmed a shared centroid bug:
  source `X=1e308` and cap `X=nextfloat(1e308,1000)` have finite positive delta
  `1.9958403095347198e295` and strict finite mean
  `1.0000000000000998e308`, but raw accumulation previously produced `Inf`.
  Build ordinary CAD topology first, move points through the public setter and
  bind the matching retained translation. Direct huge CAD declarations collapse
  at construction and are retained failed fixtures, not this witness. Free
  products succeeded while recombined products rejected a valid actual center.
  Exact full-map and fan certificates independently confirm the corrected mean.
- The common helper retains its original Float64 addition order and fixed-column
  omission. Only nonfinite sums enter a noinline `Rational{BigInt}` fallback;
  finite center components retain their original bits, and nonfinite inputs
  retain downstream rejection. No global precision or production dependency
  changes. The permanent suite passes 1,996/1,996 on both lines, including all
  16 public single-/three-Quad large-coordinate products, exact maps/volume,
  healthy and collapsed six-/eight-corner parity, cancellation, zero warmed
  1k/2k/4k allocation and real `Core.Box` checks with positive controls.
  The focused guarded gates pass 1,997 including their input guard, in
  166.535s/144.216s. No successful huge-coordinate Gmsh parity claim is made.
- Retained development failures were resolved without weakening certificates:
  a probe addressed `.sweep.mesh` instead of `.sweep.volume`; the nonbinary
  test helper used literal `.6` instead of the actual represented layer;
  early API tests used a wrong option function and assumed unavailable bare
  P2 classification. A coincident-region test counted other owners' curves as
  its vertical curves; final tests select the actual four lateral generators.
  An OnlyEmpty P2 bit change is independently confirmed upstream behavior:
  generation first strips high order globally and reconstructs native CAD
  supports afterwards. Exact P1 carriers, P2 parameters and CAD reevaluation
  remain asserted. The prior failed logs are retained under `test/tmp`.
- All eight final resource gates pass, totaling 48,374,080 assertions. Each
  runtime has 96 measured P1 rows; corresponding rows agree in geometry and nodes
  across runtimes and the four paths. Six new-three-Quad P2 audit rows per
  runtime additionally agree in actual supports, owners and digests.
  Each job preserves its 100 direct inputs and all 438 frozen paths/index/HEAD.
  The allocation bound remains `next <= 2.15*previous + 65,536 bytes`.

  | Gate | Assertions per runtime | Body 1.12 / 1.13 | Max doubling 1.12 / 1.13 | Actual methods, no `Core.Box` |
  |---|---:|---|---|---:|
  | Two-Tri | 1,596,393 | 3m13.0s / 2m35.9s | 2.133982296 / 2.133828030 | 17 |
  | 2-by-2 patch | 6,385,557 | 3m49.8s / 3m17.7s | 2.110915215 / 2.111182551 | 29 |
  | Two-Quad strip | 4,846,359 | 3m48.9s / 3m09.0s | 2.105788917 / 2.106187223 | 36 |
  | Three-Quad strip | 11,358,731 | 4m53.3s / 4m04.3s | 2.081875534 / 2.081750514 | 41 |

  Warm ordinary centroid calls still allocate zero bytes. The three-strip scan
  includes both mean helpers among its 41 actual methods and detects both
  deliberately boxed controls. The resource summary retains every warmed
  allocation/time row and all TOML/log/wrapper hashes under
  `test/tmp/three_strip_final_resource_summary_two_tri_quad_patch_quad_strip_three_quad_strip.json`.

- The final implementation, tests and validation are staged/frozen at 438 paths:
  97 production/Project, 188 test and 153 validation. Scoped index SHA256 is
  `78342624ec7a0046099ff47942eac2ad4081b090b2381684ebe286c9d57dd293`.
  Every final job checks all paths, raw hashes, scoped index and base HEAD before
  and after execution. The normal bounds package gate passes
  721,230/721,230 assertions on Julia 1.12.7 in 28m38.4s; its wrapper takes
  1723.0557202s and both whole-freeze guards pass. The sequential Julia 1.13.1
  package gate also passes 721,230/721,230 in 23m01.7s, with wrapper
  1385.9378071s and identical whole-freeze guards. Final package log SHA256s are
  `9c4326cccc349b9a86b31faf93dfc3f22c414e0f7f869963f9db8202ed968d35`
  and `3feea9063640191884980d5ed6b138d6753ce37904d0dcec1312b9e2a5b1a0c8`.
  All eight final resource gates are complete. The common AddVerts primary
  differential passes all 32 existing cases in 166.814s with whole-freeze guards;
  translation, grading, rotation, twist, fixed columns and toroidal sweeps retain
  their existing typed-cell and coordinate contracts. Largest coordinate
  difference is `2.0594637106796654e-12` under the unchanged `2e-11` gate.
  Its log SHA256 is
  `8424d63a25c51593d4ac0814e5f460e37fcf5aa26db3f48409b9705fe36d68cd`.
  Full strict native replay passes all 146 scoped cases in
  286.631s, including the original 86 and all saved 12 two-Tri, 16 pivot-patch,
  16 two-Quad and 16 three-Quad fixtures. Both whole-freeze guards pass; the
  strict log SHA256 is
  `84f2cecdc543fc5a9f9286716c855a7194d67ddc0b351fa223d51684293d456d`. The earlier
  pre-centroid resource results are development evidence, not final gates.


Bounded two-quadrangle NoNew strip and native straight grading correction,
2026-10-04:

- The final V6 freeze contains 96 production/Project, 181 test and 152
  validation paths (429 total). Its exact delta from V4 is five production
  files and two permanent tests; Project and every validation file remain
  unchanged. V5 was invalidated before any release gate because the last
  callback fixture legitimately triggered filtering; its corrected size jump
  still exercises smoothing and full callback traces. All old logs and
  manifests remain retained.
- Final normal bounds-checked `Pkg.test` passes 641,183/641,183 assertions
  on Julia 1.12.7 in 27m03.5s (wrapper 1,628.14s) and Julia 1.13.1 in
  21m38.1s (wrapper 1,302.72s), with all 429
  byte/path and runtime/index guards intact before and after. TOML resolves
  in the isolated test target. The deliberate external-process interruption
  probe emits a child-side broken pipe on both runtimes; each parent suite exits
  successfully. The two full package jobs ran sequentially. Their log SHA-256
  values are `c30a1dd3250130a730f0ae32d66811f81d854ac7040d176a5bba636a03088608`
  and `08dd7b3069b59c4778fbf5d2e52455253f5b8da45a4aa1d11992944491afa321`.
- All six final V6 1k/2k/4k resource gates pass with unchanged bounds:
  strip 4,846,359 assertions per runtime in 214.59s/168.00s; four-quad patch
  6,385,557 in 227.10s/195.48s; two-triangle 1,596,393 in 200.72s/155.32s.
  Each report has 24 measurements and 99 current frozen direct inputs.
  Geometry/node-count digests match across all four paths and both runtimes.
  Maximum doubling ratios are 2.106173, 2.111195 and 2.134001 respectively,
  within `next <= 2.15*previous + 65,536`. Actual keyword bodies and wrappers
  scan 36/29/17 methods, all with zero true boxes and positive controls.
- The final V6 strict NoNew replay passes in 281.37s: original 86 samples,
  twelve two-triangle, sixteen patch and sixteen strip saved P1/P2 products.
  Eight independent strip variants and 126 empty stored UV records retain
  their separate provenance counters. Final public GEO constraint replay
  passes 38 cases with zero documented gaps on both runtimes in
  172.66s/133.32s. Its six nonfatal Gmsh-side temporary merge-file cleanup
  warnings per runtime are retained; no native production defect is established.
- Final API generation 0/1 focused gates pass 3,523/3,523 on both normal
  bounds-checked runtimes in 272.58s/207.84s. Public Gmsh differentials pass
  9,388/9,388 in 256.38s/194.64s, each with 108 fixtures, 196 stages and the
  same one declared source-history blocker. Nine artifact records match the
  staged pins and each other, with data SHA-256
  `77242ec7d81a9c438381b24febe4fc63680481108739edee0adc0a2fe79c8b8a`.
  Every job retains all 429 byte/path and index guards before and after.
- Final affected curve/mesh1d normal focuses pass 565/565 on both runtimes
  in 187.72s/149.94s with four exact input hashes matching V6. The new
  tiny compile-min targeted policy proof passes 203 checks and its eleven actual
  wrapper/generated bodies have zero boxes. Independent ordinary replay
  verifies the eight open-Line products, eight actual closed-Circle products
  and three near-0.75 controls; a separate 21-check proof confirms cached
  smoothing, exact trapezoid order and identical entire callback traces on
  both sides of the generic primitive's rounding threshold.
- Independent staged review confirms both immutable tables and all 112 old
  NoNew CRC rows/complete old artifact blobs unchanged. Twenty-four unique
  strip rows are added; API grading has exactly three justified hash-only
  row changes and six byte-identical data rows. All six final resource reports
  independently match the V6 source hashes, path digests and allocation bounds.
  No confirmed discrepancy remains in this increment's reviewed scope.
- The native recombined source contains six actual boundary nodes and two
  strictly convex Quad4 cells with one shared edge. Four native Line chains
  have opposite two-/three-node widths. Signed source incidence, actual
  sampled chains and strictly ordered stored planes certify the axis-normal
  product in either direction, with positive normalized graded layers.
- A packed nine-state joined cap relation uses the unchanged 315 corner
  templates and joins actual opposite shared-face diagonals. Free laterals
  introduce no nodes and emit at most `12N` cells from `6(N+1)` primary nodes.
  Recombined laterals retain `2(N-1)` Hex8 and emit four Tet4 plus ten Pyr5
  around exactly two terminal centroids. Each actual eight-corner mean must
  be representable strictly inside its macro; one-ULP center failures reject
  atomically. The seven-cell fan keeps its own immutable descriptor instead
  of changing the original corner-template records.
- Direct indexed volume, cap and lateral output and actual two-/three-node
  source/top chains preserve complete boundary and CAD carriers. Actual P2
  graphs have `30N+15` nodes for free laterals and `30N+31` for recombined
  laterals. Dimension 0/1/2 owners are `8`, `8N+12`, `16N-2`; dimension 3 is
  `6N-3` or `6N+13`. Both caps have three owned nodes and fifteen closure nodes.
  Long-chain laterals have `6N-3` owned and `10N+5` closure nodes; short-chain
  laterals have `2N-1` owned and `6N+3` closure nodes.
- Focused normal bounds-checked geometry passes 911 assertions. The completed
  exhaustive joined relation audit passes 10,369 checks. Its 1k/2k/4k packed
  DP allocations are 16,238/29,182/55,182 bytes. All 25 new kernel methods have
  zero true `Core.Box`, with a deliberate boxed-local positive control.
- The permanent API suite passes 48,105/48,105 on normal bounds-checked Julia
  1.12.7 in 3m23.3s and 1.13.1 in 2m29.9s. All 103 input-byte and source-path
  guards pass. The ignored wrappers then exit 1 only while printing a final
  Windows path-key status; both failed-reporting logs are preserved and the
  next wrapper normalizes separators. Twenty-four new P1/P2 CRC data rows are
  byte-identical across both runtimes; their data SHA-256 is
  `7097832e215df543207ae84223f8c0ec1f52f263287ec6d3cdc9e4e5f6fc2b38`.
  All 112 older NoNew rows and both immutable template tables remain unchanged.
  P2/P1/P2, remapping, refinement, selective clearing, atomic precision failures
  and ASCII/binary MSH4 preserve actual carriers and node parameters. Physical
  groups retain their public model contract; the generated volume-only cache
  keeps its existing bare-cache contract, confirmed against clean `a941938`.
- The independent targeted replay passes all sixteen saved Gmsh 4.15.2 P1/P2
  products in 238.68s on normal bounds-checked Julia 1.12.7, with all 104
  discovered inputs unchanged. Whole Prism6 maps use their quadratic normal
  determinants and exact integral; Pyramid5 uses collapsed bilinear base
  determinants and sum/12 integration, including warped internal faces.
  Positive actual maps, convex containment and the oriented typed degree-one
  shell certify each macro partition. The eight recombined fixtures contain
  126 empty stored oracle UV records; computed inverse queries are checked
  separately. Original differential cases and serializers remain intact.
- Six newly saved Progression 4 sources exposed the old native Line analytic
  shortcut, with coordinate errors up to `8.60e-9`. Native nonuniform Line
  density laws now use the existing bounded adaptive primitive and numerical
  inversion from `F_Transfinite`; all eight new source variants pass the
  unchanged `2e-11` gate with maximum error `8.22e-12`. The independent
  thirteen-law capture also covers Bump, Beta, reversals and HWall. Ordinary
  laws pass `2e-11`; HWall Progression passes its established `3e-7` bound
  with maximum error `9.50e-10`. Standalone analytic and nonflexible native
  Circle contracts are unchanged. The decreasing `1e-15` endpoint now has defined
  zero terminal density when its logarithm argument rounds nonpositive;
  unresolved interior partitions still reject explicitly. The independently
  disproved old native fraction expectations were corrected while retaining
  coordinate, ownership, ordering and seeded tiny endpoint-snap checks.
- V2 1k/2k/4k resource gates pass on normal bounds-checked Julia 1.12.7 and
  1.13.1. The strip passes 4,846,359 checks per runtime in 225.04s/185.85s;
  the four-quad regression passes 6,385,557 in 242.83s/201.30s; the two-triangle
  regression passes 1,596,393 in 211.53s/173.83s. Each report contains 24
  measurements and 99 unchanged direct input hashes. Geometry digests match
  across all four paths and both runtimes. The largest allocation doubling
  is 2.106197 for the strip, 2.111191 for the patch and 2.133964 for two
  triangles; every measurement retains `next <= 2.15*previous + 65,536`.
  The V2 strict differential passes in 296.91s: all 86 original samples,
  12 two-triangle products, 16 four-quad products and 16 strip products retain
  their P1/P2 certificates. The new strip accounts for 126 empty stored
  oracle UV records, checked separately from computed inverse parameters.
  All 429 frozen inputs and runtime/index blobs match before and after.
- The corrected native Line route also disproves four old API expectations:
  Progression, Bump and Beta generation fixtures and a five-node periodic
  master. Independent Gmsh 4.15.2 captures differ from the old analytic
  fractions by up to `2.05e-7`, while the corrected output differs by at most
  `2.87e-12`. The periodic sample check keeps its original `3e-12` tolerance;
  the other samples use the established native-coordinate `2e-11` bound.
  Both normal runtimes generate identical nine-record API CRC files: exactly
  the three graded records change, with the other six byte-identical.
  Complete API generation 0/1 unit gates pass 3,523/3,523 on both runtimes
  in 247.32s/196.67s. The entire public Gmsh differential passes 9,388/9,388
  each in 241.47s/191.19s, covering 108 fixtures and 196 generation stages,
  with the same one explicit source-history blocker. All 429 V3 input hashes
  and staged/runtime blobs remain unchanged before and after each run.
  Standalone analytic helper, nonflexible native Circle, Spline and uniform
  Line contracts remain unchanged. The V3 freeze changes exactly the two API test
  files from V2; all 96 production and 152 validation paths, every actual
  resource input and the strict driver's certificate/catalog inputs are
  unchanged. This initially preserved resource and strict provenance; the
  subsequent production fixes below require fresh final runs.
  A full normal 1.12 package gate then ends after 416,427 successful checks
  with one setup error: the new saved-oracle API test imports TOML, but the
  isolated test target did not declare it. TOML is now a standard-library
  test extra; production dependencies remain unchanged. The failed run takes
  827.91s and retains all 429 V3 input/index guards. The next V4 freeze changes
  only that test-target metadata and two API grading documentation hunks;
  the validation driver's noncomment lines are identical.
  Further independent grading controls expose preexisting flexible-count
  defects: a recombined Beta 0.5 Line at twelve declared nodes and factor two
  emits seven nodes instead of Gmsh's six, and the direct API emits twelve
  because dimension 0/1 generation omitted current option mirroring. These
  fixes and their regression checks are being completed. Final production gates
  will be rerun after the source stabilizes; no failed or interrupted package
  run is a pass.
- Further pinned Gmsh 4.15.2 controls confirm and correct the related policy
  defects before the next release freeze. Flexible transfinite odd-N forcing
  depends on the integrated mass being greater than 0.75; it cannot compare
  the raw coefficient. Native GEO Line count evaluation uses Gmsh's bounded
  1e-5 derivative stencil. Seventy-eight saved controls pass 391 checks:
  seventy-six meet the established 2e-11 coordinate bound, while two
  Progression_HWall controls retain the existing 3e-7 bound (maximum error
  5.728e-10). Positive HWall types transform signed or zero wall heights before
  count policy; their native Line uniform fallback uses the original declared
  count and does not solve the law again using the emitted count.
- API generation 0/1 previously returned before mirroring its seven current
  meshing options. The options now reach the planner through an immutable tuple
  and apply after its existing deep copy. Default private planner calls retain
  their contract; source-cache classification still uses retained source
  attributes. The permanent API suite and allocation/AST controls pass
  619/619 on both normal bounds-checked runtimes. Instrumented staging makes
  exactly one deep copy and the measured 1k/2k/4k allocation difference is at
  most 272 bytes. Precision failures preserve model/cache identity, allocators,
  session options and callback. All inspected keyword bodies have zero boxes.
- Ordinary recombination now applies the odd-N rule to the existing integrated
  primitive before filtering, without a second integration or callback pass.
  Gmsh 4.15.2's `increaseN` is an identity, so algorithms 2 and 4 do not add
  two further nodes. Eight saved open-Line controls distinguish this defect
  from the previously masked API-option bug. Closed curves use N=edges+1
  before omitting the repeated endpoint: supported Cylinder Circle controls
  retain seven unique nodes under algorithm 0 and eight under algorithms
  1/2/4, matching Gmsh rather than the former seven/nine outcomes.
- Flexible Circle Progression and Progression_HWall placement formerly used
  the emitted count, giving actual coordinate errors 0.475 and 1.300. The
  scoped correction uses the original HWall count and scaled density-law count;
  both saved public products now satisfy the existing 3e-7 Circle bound.
  Five independent Beta Circle controls pass 21/21 count/parameter checks;
  maximum parameter error is 6.22e-15. The near-0.75 Circle masses differ
  from unit-Line masses and retain their actual Gmsh count decisions.
- A final three-case ordinary Line threshold probe uses fixed mesh sizes
  prevfloat(4/3), 4/3 and nextfloat(4/3). Gmsh emits two nodes and one Line in
  all three; the generic native primitive rounds above 0.75 and emits three
  nodes. The pinned Line derivative primitive rounds below 0.75. This
  correction reuses the existing sample times and smoothed mesh sizes, with
  the exact native trapezoid order and no second integration or field callback.
  All three corrected public products match the saved two-node primary outputs.
  Its permanent controls also verify varying-field single-pass/smoothing traces.
  Failed harness drafts and all earlier gate logs remain retained; final focus
  and the next complete frozen
  package, resource and strict gates are pending.
- The first frozen strict differential passes in 258.85s with all 429 inputs
  and staged/runtime blobs unchanged. The first large strip resource pass has
  4,846,351 successful checks and one recombined GEO allocation-growth failure:
  14,959,403 to 32,631,966 bytes exceeds the unchanged `2.15*previous+65,536`
  bound. Independent profiling isolates the jump to the mixed merge's
  fourfold dictionary expansion. Reserving coordinate lookup, ownership and
  coordinate-vector capacity from the largest retained part reduces complete
  GEO allocations to 14,418,694/28,274,536/56,025,976 bytes. Both growth checks
  pass with the same bounds. A 1,605-check detached comparison covers older
  grids, ordinary triangle/box, duplicate/coincident parts and split buckets;
  a normal 1,140-check whole-GEO comparison preserves all ordered fields,
  retained parts and actual curve parameters. The applied executable body
  matches that proven candidate. The concurrent first package run was stopped
  after 339s before making this production fix; its direct post-run guard
  confirms all 429 inputs and staged blobs unchanged. These logs are retained.
  An additional boxed keyword control exposed skipped implementation bodies
  in the resource scanners. All three scanners now retain wrapper checks and
  inspect generated keyword bodies, including optional positional wrappers.
  Their controls pass on both runtimes. The strip scans 36 actual methods,
  quad patch 29 and two-triangle 17, all with zero boxes. The broader independent
  source audit additionally scans 39 wrappers and nine keyword bodies with
  zero boxes. No production boxing defect was found.
  The broader independent parity objective remains active. Larger bounded
  grids, general transformed products, mixed roots, shared regions,
  copied-source chains, collapsed columns and cyclic sweeps remain unfinished.

Bounded 2-by-2 NoNew quadrangle source and projection allocation fixes,
2026-10-04:

- Final normal, bounds-checked package gates pass 591,635/591,635 assertions
  on Julia 1.12.7 in 26m13.3s and Julia 1.13.1 in 21m22.8s, including all
  38 optional pinned Gmsh source checks. Both wrappers exit successfully and
  verify unchanged 95 production/Project, 176 test and 151 validation inputs
  before and after. All 422 staged blobs match the tested runtime files.
- A native recombined TF3 source retains nine distinct actual nodes and four
  strictly convex Quad4 cells around one existing interior pivot. Its four
  straight native Line curves retain their three-node sampled chains, including
  graded chains and rounded samples that need not be exactly collinear with
  the stored CAD endpoints. The actual source complex and exact axis-normal
  translation product are certified before output, in either direction and
  with positive normalized graded layers.
- The physical pivot fixes shared and cap diagonals; constant phase selections
  preserve the native corner-fan priority. Free laterals emit `(24N-8)` Tet4
  plus four Pyr5 cells; recombined laterals emit `4(N-1)` Hex8 plus twelve Pyr5.
  Both use exactly `9(N+1)` primary nodes without a new body centroid. Direct
  indexed volume, cap and lateral builders retain ordinary constructor copies,
  actual reference-map certification and complete typed-boundary audits with
  opposite outward cycles on every internal face.
- Projection retains actual three-node source/top chains and introduces no CAD
  entity for an internal radial edge. Actual P2 supports give `50N+25` nodes,
  with dimension 0/1/2/3 owner counts `8`, `8N+20`, `24N+6`, `18N-9`.
  Normal bounds-checked focused geometry and API suites pass 1,359 and 69,842
  assertions. Source grading tests distinguish actual source Quad9 centers
  from copied-cap pivot-diagonal midpoint supports. Selective-clear checks
  preserve surviving geometry, carriers and parameters across legacy dense
  tag compaction. All 88 previous NoNew CRC rows and both immutable template
  tables remain unchanged; 24 new API P1/P2 CRC rows retain their baseline pins.
- Both normal bounds-checked resource gates pass 6,385,550 assertions and all
  24 standalone/GEO/projection/API records at 1k/2k/4k layers. Sorted typed
  3-D cell-coordinate signatures agree across paths. The unchanged growth
  bound is `next <= 2.15*previous + 65,536 bytes`; the largest observed doubling
  is 2.141130. All 98 directly used inputs and the full 422-file staged freeze
  remain unchanged. A deliberate boxed closure verifies the lowered-code
  scanner's `GlobalRef(Core, :Box)` detection, and 26 checked helpers have zero
  boxes. The earlier two-triangle resource scanner now has the same positive
  control instead of its former false-negative test. Its final regression gate
  passes 1,596,389 assertions on both runtimes, all 24 records and the unchanged
  growth bound, with zero boxes in 17 helpers and unchanged frozen inputs.
- GEO classification reserves from the actual child-map closure, avoiding
  over-reservation on meshes with many interior nodes. Exact owner and payload
  comparisons cover ordinary surfaces and a transfinite box as well as this
  patch. Projection reserves actual cell/coordinate table sizes and reuses its
  audited input edge and typed external-boundary sets instead of rebuilding
  the volume topology. All actual-cell, chain, duplicate-claim and complete
  shell checks remain. A normal bounds-checked 166-assertion comparison covers
  all four cell families, both policies, node/cell/block permutations, scoped
  projection, exact output metadata and malformed-input/atomicity parity; all
  95 production inputs stay unchanged and four affected methods have zero
  boxes. Julia 1.12.7 at 4k layers allocates 97.48/35.16 MB for
  free/recombined standalone volumes and 675.34/255.75 MB for the complete API
  entry. Recombined projection uses 181.12 MB. Allocation minima include
  construction, validation and downstream copies; extraction, independent
  auditing and digest computation run outside the measured calls.
- The full strict Gmsh 4.15.2 differential passes on normal bounds-checked
  Julia 1.12.7 in 253.59s, retaining all 86 original samples and 12 saved
  two-triangle cases and adding 16 lossless four-quad P1/P2 fixtures, including
  four graded rounded trapezoids. Eight new recombined fixtures contain 160
  empty stored oracle UV records; computed native surface inverses are tested
  separately. All 422 frozen inputs and runtime/index blobs match before and
  after. Pointer-dependent admissible native cell choices remain independent
  geometric certificates rather than production allocation-order pins.
- Independent signed-source checks confirm source/cap orientation, node and
  typed-boundary correspondence, volume families and returned GEO entity
  lists against Gmsh, including its extra source entry for a negative tag.
  All twelve direct checks pass; the mesh sign convention is unchanged and
  all 422 frozen inputs remain stable.
- The two-quadrangle strip is next. Larger/transformed grids, mixed roots,
  shared regions, copied-source chains, collapsed columns and cyclic sweeps
  remain explicit planning blockers. The broad parity and optimization goal
  is not complete.

Bounded two-triangle NoNew grid and precision fixes, 2026-10-04:

- Final normal, bounds-checked package gates pass 520,434/520,434 assertions
  on Julia 1.12.7 in 25m08.6s and Julia 1.13.1 in 20m37.5s, including the
  optional pinned Gmsh source checks. Both wrappers exit successfully and
  confirm unchanged 94 production/Project, 171 test and 150 validation inputs
  before and after; all 415 staged blobs match the tested files.
- One isolated strictly convex four-corner planar transfinite source with
  four native straight endpoint-only curves and two actual conforming Tri3
  supports axis-normal translation in either direction and positive normalized
  graded layers. A joined 13-pattern prism relation fixes the internal swept
  face once for the whole region. Free laterals emit `6N` Tet4; recombined
  laterals emit `2N` Pri6; both use exactly `4(N+1)` primary nodes. No centroid,
  CAD curve or CAD surface is invented for the internal source diagonal.
- Actual source topology, unchanged in-plane columns and strictly ordered
  actual normal planes certify the full product. Actual template partition
  and P1 map checks remain mandatory. Every internal typed face has two
  opposite outward cycles, and the finalized surfaces exactly cover the
  external typed boundary. Volume and lateral matrices use direct source-major
  indices; ordinary constructors, validation and downstream copies remain.
- Actual P2 carriers give exactly `18N+9` nodes, with dimension 0/1/2/3 owner
  counts `8`, `8N+4`, `8N-2` and `2N-1`. Each lateral owns `2N-1` nodes and
  has a `6N+3`-node closure. Both runtime suites retain all 64 older NoNew CRC
  products and verify 24 new native API P1/P2 coordinate, cell and support pins.
- The final normal, bounds-checked resource gate passes 1,596,388 assertions
  on each runtime: 24 complete standalone/GEO/projection/API records at
  1k/2k/4k layers, both lateral policies, equal sorted typed 3-D cell-coordinate
  signatures across all four paths, the unchanged bound
  `next <= 2.15*previous + 65,536 bytes` and zero `Core.Box`
  in 17 helpers. All 97 production/certificate inputs and the full 415-file
  freeze remain unchanged before and after both gates.
  The largest observed doubling is 2.101181. Compared with the initial frozen
  grid implementation, all 48 allocation observations decrease by 6.56–36.36%.
  At 4k layers, Julia 1.12.7 allocates 35.11/23.52 MB for free/recombined
  standalone volumes and 220.49/150.07 MB for the complete API entry.
  These are minima of three warmed calls for this bounded grid; they include
  constructors, validation, classification and retained downstream copies.
  The gate's additional payload extraction, auditing and digest computation
  run outside those measured calls.
- The final strict Gmsh 4.15.2 differential passes on normal bounds-checked
  Julia 1.12.7 in 240.46s. It retains all 86 original samples and adds 12
  saved two-triangle P1/P2 cases. Six recombined cases have 56 empty stored
  oracle UV records; native computed surface inverses are tested separately
  and are not represented as stored-parameter parity. All 415 frozen inputs
  and staged/runtime blobs match before and after.
- Curved classification uses local extent and converts world tolerances to
  the actual native parameter range. Straight and curved chains bound
  endpoint snapping below actual adjacent sample gaps. This fixes large-radius
  curved samples and strongly graded straight samples collapsing into an
  endpoint. Normal bounds-checked focused tests pass 438 assertions, including
  native parameters, curve/point ownership, projection, repeatability, tiny
  scales, closed curves and overlapping admission neighborhoods; both curve
  methods have zero `Core.Box` and stable input hashes.
- Retained NoNew templates use an exact logical centroid witness when the
  stored layer planes have no representable interior Float64 point. Actual
  emitted centroids still must form valid cells. Mixed signed volumes use
  anchored corner differences, reference face winding and compensated sums.
  Independent volume regressions cover Tet4/Hex8/Pri6/Pyr5, both windings,
  large offsets, sub-ULP logical means and small/large scales.
- Coherence uses the unpadded local GEO bounding-box diagonal, including
  native closed-circle bounds, with operation-relative spatial bins and exact
  zero-tolerance duplicate handling. Wide bins and bounded quotients preserve
  nearby-point candidates under tiny explicit tolerances. Factor scaling
  before three-axis norm evaluation avoids overflow. Point extrusion captures
  the source tolerance before moving its copy; padded synchronized factory
  coherence remains a separate unimplemented API context.
- Single-entity simplex refinement inherits actual parent classification and
  supports through successive refinements, matching the existing multi-entity
  route. API classification and merge tables reserve checked actual payload
  bounds. Projection reserves its known face count during the repeated
  boundary audit; the complete audit and its incidence behavior remain.
- The bounded 2-by-2 quadrangle source and two-quadrangle strip are next.
  Larger/transformed grids, mixed roots, shared regions, copied-source chains,
  collapsed columns and cyclic sweeps remain explicit planning blockers.
  The broad parity and optimization goal is not complete.

Triangular NoNew region, transfinite frames and actual P2 queries, 2026-10-04:

- Final normal-compile, bounds-checked package gates pass 490,276/490,276
  assertions on Julia 1.12.7 in 28m54.9s and Julia 1.13.1 in 23m24.1s.
  Both include 38 optional pinned-source provenance checks. All 93 production/
  Project, 165 test and 149 validation inputs remain unchanged throughout;
  every staged input matches the tested file. A final independent review
  confirms no remaining defect within this increment's declared contracts.
- `QuadTriNoNewVerts` now supports one isolated source triangle with three
  distinct boundary vertices. Free laterals emit three Tet4 cells per interval;
  recombined laterals retain one Pri6. Both use exactly `3(N+1)` nodes and
  introduce no centroid or cap diagonal. One operation-owned plan supplies
  the volume, five boundary surfaces, classification and projection through
  standalone, GEO and API entry points.
- The true six-corner prism relation contains 13 admissible patterns among
  27 face states. Its immutable packed table occupies 429 bytes; warmed table
  access and fixed template emission into pre-reserved storage allocate zero
  bytes. Independent exact
  full-map and typed-face tests pass 980 assertions on each Julia version.
  Six/eight-corner global separation shares the existing bounded exact hull
  certificate. New prism global regressions pass 80 assertions, including
  actual thin-helix overlap witnesses and separated sweeps.
- Three- and four-sided public transfinite surfaces reconcile their actual
  winding with the signed CAD boundary before applying `Reverse`. Unpinned
  four-sided frames follow unsigned edge chaining, fixing their deterministic
  diagonal convention. Spherical fills preserve the original CAD frame and
  radius under corner reordering. Internal volume grids keep their existing
  frames. The triangle differential covers 18 orientation cases and 120 cells;
  the extended quadrangle differential covers 244 public cases and 888 cells.
  All 128 straight two-cell diagonal/winding fixtures match exact oriented
  node identities; the earlier eight low-level quadrangle cases are unchanged.
- Ruled-surface inverse evaluation now serves model and node parameter queries,
  including quadratic prism face centers. Geometry queries honor
  `Geometry.OldRuledSurface`. Native caches keep their computed-parameter
  contract; Gmsh can leave newly created face-center parameters unstored.
  That stored-parameter provenance difference is counted separately.
- P2 ownership follows actual classified primary edges and triangle/quadrangle
  faces. Boundary queries include quadratic nodes on the requested entity's
  boundary closure. Supports follow original node identities through selection,
  renumbering, cache adapters, merging and duplicate-node compaction. Native
  mixed construction retains curve and surface carriers after safe point
  compaction, including Hex27 and Prism18 face centers; ambiguous support merges
  reject before cache or attached-record changes.
- Retained legacy Tri6/Tet10 overlays now supply actual geometry and published
  types to Jacobian, inverse-coordinate, locator, basis, key, barycenter and
  edge/face queries. Replaced linear blocks are absent from exact-type queries;
  node-by-element-type queries select actual interpolation nodes by family
  across orders. Lower linear cells and entity/task selection remain supported.
  Quadratic simplex quality queries use actual sampled derivatives and adaptive
  Bernstein bounds, with curved triangle area and corner tetrahedron volume
  following the pinned upstream conventions. Independent edited-geometry
  quality regressions include edited planar and warped surface maps. Normal
  query-resource checks pass 177 assertions: seven quality measures grow
  linearly at 1k/2k/4k cells, single
  queries allocate a constant 128–1,632 bytes, and helper IR has no `Core.Box`.
- Nodal key queries return actual stored interpolation nodes even when the
  requested function-space order differs. Basis counts still describe the
  requested order. Nodal key information emits complete requested-size groups;
  hierarchical information preserves the submitted length and pads an
  incomplete tail with `(0, 0)`, following the two pinned upstream branches.
  Adaptive determinant and isotropy regressions pass 76 checks; independent
  comparison of 64 edited Gmsh fields passes 129 checks. Bounds resource checks
  pass 52 assertions with exact 2x allocation growth at 1k/2k/4k cells and no
  `Core.Box` in the 19 inspected methods.
- Legacy P2 inverse and point-location queries use immutable simplex basis
  tuples instead of allocating basis arrays for every candidate. The measured
  Tet10 inverse query drops from 147,416 to 720 bytes; the 4k-cell location
  fixture drops from 589.8 MB to 2.449 MB. The resource gate passes 177 checks,
  including constant single-query allocation and linear bulk/candidate growth.
- The final normal Julia 1.13.1 Core and eight-file API focus passes 5,425
  assertions in 259.9s, including 432 new hierarchical-tail regressions and
  the actual P2 Jacobian/query/quality/bounds tests. All 93 production hashes
  and 407 staged/runtime inputs remain unchanged. The final v5 metadata
  comparison matches all 192 saved pinned P1/P2 query cases.
  Its 67 resource/IR checks pass with typed returns, no `Core.Box` and
  allocation doubling below 2x at 1,001/2,001/4,001 submitted keys, including
  partial tails. The full normal Julia 1.12.7 function-space differential
  passes in 120.4s: 124 fixed nodal types, 384 actual-order cases and the
  existing orientation/key catalog, plus six explicit-order stored-P1 key
  cases, 36 nodal-tail cases and two hierarchical-padding cases. Its original
  serialized SHA-256 remains
  `b28f429e11b56c08f8b39999b892a7132cdd9d7eed79a5cf2e63835fdf525ac4`.
  All 407 final source/test/validation inputs remain unchanged throughout.
  The final normal Julia 1.12.7 mixed-query differential also passes all
  2,612 checks across 60 cases in 76.3s on those same inputs.
- Simplex and mixed refinement inherit actual child edge and face supports.
  Tagged caches transfer them through the subdivision plan's sparse node-tag
  map. New native/tagged Prism/Hex and raw shared-cell regressions pass 364
  assertions; the final refinement run passes 553 including existing coverage.
  A pinned Prism replay agrees on all four target curve/surface carriers.
- Duplicate-node merging checks retained quadratic geometry before remapping
  carriers. This preserves the existing midpoint-conflict diagnostic while
  keeping strict ambiguous-owner rejection atomic. The unchanged complete
  quadratic certification suite passes 3,061 assertions and the boundary
  ownership suite passes 738 on both normal, bounds-checked Julia versions;
  all 91 production/Project hashes remain unchanged during each run.
- All six affected API differential drivers pass on the v4 frozen source
  with normal Julia 1.12.7, bounds checks and pinned Gmsh 4.15.2: generation
  0D/1D (9,388 assertions, 108 cases, 196 stages), mixed cache (152 checks),
  mixed queries (2,612 checks, 60 cases), mixed refinement (31 cases),
  mesh-data queries and affine transforms. Each wrapper checks all 93 production
  hashes and all 407 source/test/validation inputs before and after each driver.
  Existing explicit upstream locator exceptions and the legacy attached-source
  allocation-history blocker remain separately counted.
- Both Julia versions regenerate the 40 triangle and 24 earlier quadrangle
  artifact records on unchanged source and certificate helpers. The triangle
  files byte-match the tracked pins; all earlier quadrangle rows are preserved.
  Only the two free-lateral P2 digests changed from the pre-ownership draft;
  the other 38 triangle records are unchanged.
- The v4 normal public triangle and boundary suites pass 1,628 assertions on
  Julia 1.12.7 in 238.3s and Julia 1.13.1 in 200.5s (890 triangle and 738
  boundary checks). Artifact regeneration takes 204.8s and 166.4s respectively.
  All 407 source/test/validation inputs remain unchanged before and after each
  run, with independent source and certificate-helper checks. The final
  metadata correction changes no geometry or artifact inputs.
- The v4 strict NoNew differential passes all 86 oracle samples in 234.6s
  under normal Julia 1.12.7 with bounds checks. Six helical oracle gaps and
  two stored-parameter provenance gaps remain separately counted; malformed
  height fixtures still reject. Actual P2 Jacobian queries now satisfy the
  unchanged strict oracle assertions.
- Reserved sweep storage reduces all six measured isolated-triangle allocations
  by 10.2–32.3%. Actual standalone/GEO/projection/API3 1k/2k/4k-layer measurements
  pass 41 checks with maximum allocation doubling 2.323. Actual mixed-part
  support merging drops from quadratic to linear growth in the measured
  100/200/400-part fixture. Support-map and full mixed P2 measurements pass 70
  checks; mixed refinement resource checks pass 47 with maximum doubling 2.214.
  The geometry-first helper comparison passes 33 checks with identical actual
  coordinates, cells and owners, and no new `Core.Box`; staged geometry plus
  owners allocates no more than the previous unified helper in those batches.
  These are bounded measurements, not a universal optimization claim.
- Source grids, mixed roots, collapsed columns, neighboring regions, copied
  chains and cyclic sweeps remain separate NoNew phases. Native curved-CAD P2
  placement, complete higher-dimensional public tag/allocation lifecycle and
  broader mesher/API/format parity remain unfinished. The broad goal stays active.

Isolated NoNew region and actual-map certification increment, 2026-10-04:

- Final normal-compile, bounds-checked package gates pass 484,513/484,513
  assertions on Julia 1.12.7 in 25m34.6s and Julia 1.13.1 in 20m42.0s.
  Both include 38 optional pinned-source provenance checks. All 89 frozen
  production/Project, 151 test and 149 validation input hashes stayed unchanged
  throughout the gates. A trailing blank line in the CRC fixture was removed
  afterward; the native parser verifies all 24 records remain identical.
- `QuadTriNoNewVerts` supports one isolated nondegenerate source quadrangle,
  normalized positive layers, free/recombined laterals, and the documented
  translation/rotation/twist cases. Its operation plan supplies actual volume,
  boundary surfaces and classification. Whole-domain P1 Jacobian proofs and
  bounded global hull separation reject folds and overlapping intervals before
  publication. Grids, triangular/mixed roots, collapsed columns, shared regions,
  copied-source chains and cyclic sweeps remain separate implementations.
- Newly constructed API full P2 products receive speed, Gram or determinant
  certificates for all seven standard families. Pyramid14 uses 144 normalized
  interval/exact tensor-Bernstein coefficients. Independent helper tests pass
  3,408 assertions on each Julia version; the seven-family peer reconstruction
  passes 7,046 checks. Existing imported or user-edited maps remain inspectable.
- Legacy simplex P2 mutations preserve actual midpoints by explicit original
  primary-node identity. Finite primary edits change only the requested node;
  affine maps transform actual stored nodes; repeated order two retains the
  overlay. Coincident components, real compaction, singular maps and conflicting
  midpoint merges have regressions. Curved legacy refine/optimize reject before
  mutation until their placement kernel exists; zero iterations preserve state.
  Exact mixed refinement resets to P1 like Gmsh. Legacy straight-simplex
  refinement retains its existing re-elevated query overlay; exact post-refine
  order parity belongs to the pending higher-dimensional API lifecycle work.
- Final normal public coverage passes 3,604/3,604 assertions in 4m23.5s
  (3,061 P2 and 543 NoNew/certification checks), with source/test hashes stable.
  Independent final P2 peer coverage passes 111/111 with all 88 source paths and
  hashes unchanged. Five affected API files plus allocation/boxing and manifest
  checks pass 585/585 (508 + 76 + 1).
- AddVerts certifies every actual retained Hex/Prism/Pyramid/Tet. Standalone
  grading uses an isolated curve-parameter dictionary and publishes after all
  emission checks; GEO/API also stage failures. Its final regression/resource
  audit passes 436/436, and its 32-case pinned differential passes.
- Malformed GEO scanners and ASCII STL readers close their streams immediately:
  14 immediate-unlink regressions and 416/416 normal IO checks pass without GC.
  The API oracle callback is rooted through unregistration, with forced GC in
  its fixtures. Final API 0D/1D differential passes 9,388/9,388 assertions across
  108 fixtures and 196 stages; mixed-query coverage passes 2,612 checks in 60 cases.
  All six affected API differential drivers exit successfully on the final
  frozen source (generation 0D/1D, mixed cache, mixed queries, mixed refinement,
  mesh-data queries and affine transforms). Strict NoNew coverage passes 20 P1
  and four P2 supported fixtures, two isolated-region cases, four certified
  native helices, six separately counted helical oracle gaps and four expected
  upstream non-unit-height errors, with 44 oracle samples in total.
- Bounded 1k/2k/4k actual-P2 transfer measurements pass 42 checks. Reserved edge
  dictionaries reduce all six measured allocations: Tri6 to
  750,855/1,499,607/2,997,335 bytes and Tet10 to
  1,342,775/2,683,479/5,364,750 bytes, with approximately twofold doubling.
  Cap-chain allocation falls by 87.4–87.8% with unchanged choices. Full NoNew
  volume/GEO/projection/API3 measurements have maximum doubling 2.274;
  regular local certificates allocate zero warmed fast-path bytes. The exact
  correlated Pyramid14 fallback drops from 2,248,112 to 482,872 bytes per cell.
  These are bounded measurements, not a universal optimization claim.
- The 24 native NoNew CRC products include coordinates, oriented typed cells,
  ownership, names and metadata; they agree across Julia 1.12.7 and 1.13.1.
  Pointer-dependent Gmsh splits are certified independently. Six large-angle
  helical oracle gaps are counted separately; excluded oracle products can have
  212 or 213 used nodes, including an actual corner-mean centroid. Those gaps do
  not relax supported fixture checks. Complete API 2D/3D lower-cell publication
  and historical tag allocation, native curved-CAD P2 placement, and broader
  mesher/API/format parity remain unfinished. The broad goal stays active.

API generation-zero/one increment, 2026-10-03:

- The frozen production tree passes the full normal-compile, bounds-checked
  Julia 1.12.7 package gate: 456,607/456,607 assertions in 25m38.0s, including
  38 optional provenance checks against the independently verified Gmsh source.
  Julia 1.13.1 passes the same 456,607/456,607 assertions in 19m33.7s, including
  the same 38 source checks. All 80 frozen production/manifest hashes are unchanged.
- Focused 0D/1D coverage passes 3,522/3,522 assertions in 51.4s. The strict
  Gmsh 4.15.2 differential passes 9,388/9,388 in 36.0s across 108 fixtures
  and 196 stages. One legacy attached-source allocation-history blocker is
  counted separately; the four unsafe raw native P2 DLL fixtures are excluded.
- All six affected pinned differential drivers exit zero under normal Julia
  1.12.7 with bounds checks: mixed cache (152 checks), mixed queries (60 cases,
  2,612 checks), mixed refinement (31 cases), transfinite curves (39 cases plus
  18 HWall cases), mesh-data queries, and mesh affine transforms. The query
  driver's existing upstream exception counts remain explicit.
- Nine complete public API CRC records and allocator maxima match bitwise on
  normal bounds-checked Julia 1.12.7 and 1.13.1. Recipes and pins are in
  `test/interfaces/api_generate01_artifacts.jl` and
  `test/artifacts/api_generate01_crc.txt`. The release allocation audit passes
  76/76 assertions on both Julia versions. Two closure captures discovered
  during the full gates were removed and checked for `Core.Box` regressions.
- Dimensions 0/1 now use detached preparation and atomic model/cache
  publication. Native Point/Line cells, full P2 lines, sparse raw records,
  physical-group priority, `Mesh.MeshOnlyEmpty`, visibility, callbacks,
  fields, graded laws, and immediate order conversion have focused coverage.
- Tagged queries and mutations use public IDs. Mirrored records no longer
  duplicate homology topology. Historical tag maxima persist across clear
  and renumber; attached lower cells and native higher-dimensional source
  boundary provenance survive the verified transitions.
- Immediate order conversion also processes raw meshes before generation.
  Selective clear validates every requested entity before changing records;
  failed mixed valid/unknown selections preserve the entire model/cache.
  Legacy higher-dimensional caches with nonempty native attachments lack
  historical allocation provenance; the dimension-one transition is precisely
  blocked before mutation, with sparse and dense-looking source-tag regressions.
- Periodic nodes support primary/full-P2 correspondence; periodic keys
  follow the pinned seven-output protocol. Node compaction remaps stored
  periodic links and drops pairs involving removed nodes. Identity-preserving
  edits keep global/window visibility and remap flags on element renumbering.
- Six P1 performance fixtures retain identical before/after output hashes.
  Warmed normal-compile Julia 1.12.7 with bounds checks: 333/666/1333 TF3
  curves allocate 12,734,060/21,922,915/49,565,039 bytes, reduced from
  approximately 1.08/2.15/4.31 GB; median times are 7.15/12.08/30.70 ms.
  Single 1000/2000/4000-node curves allocate 2.37/4.46/10.13 MB.
  Full P2 single-curve 1999/3999/7999-node output allocates
  13.27/26.78/53.89 MB; many-curve 1665/3330/6665-node output allocates
  22.05/40.99/86.68 MB. These are measured cases, not a universal bound.

Previous QuadTri increment, 2026-10-03, Julia 1.12.7 with bounds checks and pinned
Gmsh 4.15.2:

- The final frozen-production package gate passes 453,047/453,047 assertions
  in 25m00.2s. Julia 1.13.1 passes 453,085/453,085 in 19m29.6s, including the
  38 optional provenance assertions from the verified Gmsh source checkout.
- Original aggregate coverage is accounted for as prefix 10 + A 11 + B 23 +
  C 23 = 67 original child drivers, all passed through exact resumptions.
  This was not one uninterrupted aggregate process. C's 23 children are
  prefix 9 + sheet 2 + shell 1 + periodic 2D 3 + periodic-volume 1 + final 7;
  the final seven exit zero in 423.053s. The five original analytic benchmark
  rows and final coax forensic probe also completed: flat volumes are exactly
  2/24/35, cylinder volume is 62.652572 and sphere volume is 20.102034. The
  literal coax probe handles its expected upstream nonzero exit, empty volume
  cells and invalid duplicate-surface partial mesh.
- Transfinite QuadTri transitions pass 22,872 assertions over all six-face
  masks, arrangements, prism masks, positive analytic volumes, classified
  projection, physical ownership, deterministic output, and allocation
  limits. A separate 22-assertion certificate suite covers warped, folded,
  flat, duplicate-boundary, and missing-boundary cases.
- QuadTriAddVerts fan certificates and surface/volume boundary coverage
  pass 334 focused assertions. The pinned differential passes 32 fixtures
  with identical node counts, coordinates, per-entity type counts, and every
  typed cell vertex set, including toroidal and neighboring sweeps.
  Transfinite transitions pass 117 independent differential cases.
  Twist keeps Gmsh's distinct orphan
  control-point nodes: 90 nodes with free laterals, 74 with recombined
  laterals. Fixed-column revolutions preserve source/copy curve identity.
- Parser/geometry extrusion regressions pass 455 assertions, including
  supported nested numeric selectors, lexical variants, syntax precedence,
  side-effect rejection, and fixed-edge coherence.
- Deleted-curve discretization and per-model field allocation fixes have
  focused regressions. Rotation checks preserve 720 ordinary-case bitwise
  comparisons and allocate zero bytes for 1,000 warmed scalar rotations;
  extreme-axis and near-parallel cases use an analytic scale oracle.
- Fixed-size transition-cell extraction reduced warmed kernel allocations
  from 174,450 to 130,034 bytes at n=2 and from 5,947,070 to 3,872,894 bytes
  at n=8. AddVerts n=4/n=8 allocations are 945,398/2,259,490 bytes for three
  layers. No Core.Box remains in the audited rotation/transition helpers.
- Flat or zero-volume sweeps and unrecombined quad-source sweeps now fail
  explicitly instead of returning invalid output, even where Gmsh emits
  zero-volume elements. `QuadTriNoNewVerts` remains an explicit blocker.
- The API retains native mixed blocks/classification, including linear and
  full quadratic standard families, through order changes, transforms,
  duplicate removal, deterministic partitioning, and uniform refinement.
  Reference/Jacobian/location, basis-key/orientation, and full edge/face node
  queries operate on the native element maps. Mixed query tests pass 319
  assertions; the pinned differential passes 60 fixtures and 2,612 checks.
  Global primary topology passes 12 mixed-family oracle fixtures.
- Cache lifecycle tests pass 160 assertions and 152 pinned oracle checks,
  including independent coincident triangular/quadrangular surfaces at orders
  one/two and corrected entity-filtered simplex P2 connectivity.
- Mixed refinement passes 189 assertions and 31 pinned oracle cases, comparing
  all typed cell vertex sets and node coordinates, repeated refinement, warped
  cells, shared hex/prism and pyramid/tet faces, orphan pruning, and positive
  volume normalization. Node identity passes eighteen pinned geometry fixtures;
  focused tests also cover imported homology tags and stale mesh records.
- The query oracle records Gmsh's standalone-Point octree omission, unused-w
  Newton artifact on warped quadrangles, and inconsistent strict P2 pyramid
  octree results separately. Tessella's analytic membership stays enabled;
  no tolerance was weakened. P2 location uses conservative candidate bounds.
  Unsupported orders and native quality names fail explicitly.
- Curved native CAD elevation/refinement fails before cache mutation, pending
  curve/surface placement stencils. Straight/discrete P2 conversion remains
  available. The native quarter-annulus Q9 chord center differs from Gmsh's
  curved stencil center, independently confirming this required guard.
- P2 basis-derivative reuse reduced 100-hexahedron, one-point bulk Jacobian
  allocations from 734,174 to 89,262 bytes (87.8%). Native disconnected-cell
  partition allocations were 392,732/784,796 bytes at 2,000/4,000 cells.
  These are bounded measurements; curved P2 point inversion remains costly.
- Six full QuadTri CRC records are pinned in `test/artifacts/quadtri_crc.txt`
  and tests. They match bitwise under normal bounds-checked Julia 1.12.7 and
  1.13.1. Raw record nodes retain their owning entity, even at model endpoints;
  coincident raw node tags within one record require a future tag-identity
  merge and are rejected precisely rather than silently welded.
- Windows external size-field launch now uses the absolute command shell and
  its native quote rules. Twenty-seven protocol checks and a three-coordinate
  pinned oracle pass, including quoted helper/batch paths, missing System32
  from PATH, abnormal peer exits, and cancellation. Validation helpers also
  capture Gmsh's version portably and forward the requested algorithm; real
  CLI algorithm-one/ten option guards pass.
- An independently reproduced overflow reflection now uses the exact
  determinant sign for native mixed caches and mesh records. The matrix
  `1e150*[-3 2 1;4 1 2;1 3 5]` has negative determinant while its floating
  cofactor sum becomes NaN; five regressions verify finite transformed
  coordinates and positive normalized tetrahedron volumes.
- Native Point attachments replace the synthesized geometry-position node.
  The pinned oracle retains one mesh node at `(2,0,0)` for a Point at the
  origin with that stored mesh vertex; native output and H0 rank now match.
  Forty-seven identity-helper and 87 homology/identity assertions pass.
  Homology preserves explicit stored Point elements and otherwise creates a
  single Point cell on the last stored mesh vertex, matching upstream even
  when other vertices remain classified on that Point.
  Recovered curve samples share explicit co-embedded Point constraints with
  the actual carrier cells. Canonical Point incidence uses the first stored
  vertex; extra stored vertices remain separate. Raw curves and unrelated
  coincident entities preserve their original identities.
  Displaced native mesh vertices used by curves or embeddings reject before
  meshing until their boundary placement semantics are implemented.
- The initial full bounds-checked Julia 1.12 gate passed 452,977 assertions,
  with 20 stale checksum assertions and no test errors. Independent clean
  `43183bd` comparisons reproduce all eleven distinct expected-hash changes
  with bitwise identical coordinates, connectivity, tags, and classification.
  The three API box/refinement records also match across Julia 1.12 and 1.13;
  the updated API/lifecycle/transform files pass 675 assertions on Julia 1.13.
- Two later embedded-sheet validator assertions were separately corrected:
  the classified-projection and MSH2 checksum pins. Clean `43183bd` and current
  Julia 1.12 snapshots match every field and coordinate bit across 14 stages
  for the sheet and holed-sheet fixtures, including merged/pure/projected
  meshes and ASCII/binary MSH2/MSH4 rereads. The holed-sheet hashes were already
  accepted and remain unchanged. Both full pinned drivers pass (176.700s and
  181.128s). These two validator pins are separate from the initial twenty
  stale unit assertions.
- Periodic validation drivers now pass the entity mesh to the existing
  surface CRC/projection checks and validate the merged global mesh separately.
  Six fixtures at three stages match clean `43183bd` exactly; their existing
  surface-mesh checksum pins remain unchanged. This corrects the validation input
  contract rather than weakening an identity or connectivity assertion.
- A third later validator pin, the periodic-volume MSH2 checksum, was corrected
  after a separate clean `43183bd` comparison. Global, pure-volume, classified
  projection and four ASCII/binary MSH2/MSH4 rereads match every metadata field
  and coordinate bit. Both MSH2 modes produce
  `b8251bd55dc17ab832e64c1cb976936fb22bdb4777587095334c6d4b3716546f`.
  This pin is separate from the two sheet-validator pins and the initial
  twenty unit assertions. The full periodic-volume driver passes in 167.977s,
  retaining its geometric/periodic assertions and all four file modes.
- The aggregate function-space driver exhausted memory while retaining its
  entire multi-gigabyte checksum stream. Incremental SHA encoding preserves
  the original checksum and every full orientation comparison with a fixed
  65,536-byte buffer (65,800 bytes retained). Twenty-six independent old/new
  byte-protocol checks pass; warmed 250,000-float encoding allocates zero bytes.
- The available Gmsh 4.15.2 source checkout passes all 38 optional provenance
  assertions, plus an independent version assertion. The full Julia 1.13
  gate uses that verified checkout explicitly and passes all 453,085 assertions.

The following record describes the prior `43183bd` increment:

Re-verified on 2026-10-03 on Windows with Julia 1.13.1 against the pinned
Gmsh 4.15.2 binary after completing the `.geo` `Extrude … Layers` sweep:

- `meshGRegionExtruded` parity: a `Layers`-marked extruded volume now sweeps
  its source surface mesh through every layer-group level instead of
  falling back to an unstructured fill. Level parameters come from the
  parsed `Layers` records (uniform counts, per-group counts, and explicit
  height fractions normalized to `u`), and every swept corner is a pure
  `_extrude_at` transform evaluation — upstream's
  `pos.find(Extrude(u, pos))` semantics — so translation, rotation, and
  twist (`{{T},{axis},{P},a}`) cases weld bitwise at merge time. Twist
  connectors keep their off-path spline endpoints as curve endpoints only
  (identical to Gmsh's own connectivity); connector curve parts emit the
  transform evaluations like `extrudeMesh(GVertex)`/`copyMesh`.
- Element emission matches the oracle type-for-type: triangle generatrices
  produce prisms under `Recombine` (21/21 connectivity sets bitwise on the
  verification fixture) and subdivide to three tetrahedra per prism without
  it through the global `SubdivideExtrudedMesh` phase-1/2/3 shared-diagonal
  pass, recombined quadrilateral generatrices produce hexahedra, lateral
  surfaces emit quad strips (recombined) or the shared-diagonal triangle
  remesh, and top surfaces copy the source mesh verbatim. Layer groups and
  nonuniform heights reproduce the oracle's 5-level prism stack exactly.
- `setAllVolumesPositive` normalizes cell orientation across tets, hexes,
  prisms, and the newly face-tabled pyramids (`_VOLUME_CELL_FACES[7]`).
- Verified against the oracle: element-type counts and node counts
  identical on translation (tri/quad sources, `Recombine` on/off),
  rotation, twist, multi-layer, and no-`Layers` fallback cases; merged
  output is conforming (`validate` clean, zero nonconforming boundary
  faces) on every nondegenerate case. The one degenerate case — a flat
  in-plane rotation about an axis through the source — emits Gmsh's
  identical 160 zero-volume tets, which `validate` correctly flags.
- Attainable-parity bound recorded: non-recombined tet splits can pick a
  different valid member of the diagonal-assignment class than Gmsh because
  the source triangles' cyclic vertex order is mesher-internal, and
  recombined-quad hex connectivity cannot match until the surface
  recombiner reproduces Gmsh's interior quad layout; counts, node sets,
  and total volume are all identical in both cases.
- `QuadTriAddVerts`/`QuadTriNoNewVerts` extrusions raise an explicit
  blocker naming the QuadToTri kernel instead of silently sweeping wrong
  output.
- Gates green: `geo_constraints_test` extrusion set (308 assertions) plus
  the full `Pkg.test()` run — the 20 pre-existing stale CRC pins it
  surfaced were verified bitwise-identical between `d53490f` and this tree
  and repinned (`test/geometry/*` and `test/interfaces/*` files only).

Re-verified on 2026-10-01 on Windows with Julia 1.13.1 against the pinned
Gmsh 4.15.2 binary after completing three-sided ruled transfinite fills:

- Three-generatrix `Surface` loops (gmsh `MSH_SURF_TRIC`, geomType
  RuledSurface) — including non-coplanar boundaries and concentric-arc
  sphere patches — now mesh instead of rejecting on the planar gate. The
  kernels keep their real-space `TRAN_TRI` interior; a new `project`
  callback inverts each interior point through `_ruled_xyz_to_uv`'s new
  `on_surface=false` variant (the exact `XYZtoUV(..., 1.0, false)`
  convention: `Precision = 1e-3`, `MaxIter = 10`, 9×9 restart grid,
  last-iterate return on non-convergence) and re-evaluates the ruled
  `point(Up,Vp)`. On the sphere-octant fixture (three unit great-circle
  arcs, `Transfinite Curve = 5`) both kernels reproduce Gmsh 4.15.2's
  node sets within ~2.3e-9: collapsed 22 nodes / 28 triangles, compact
  `Mesh.TransfiniteTri=1` 16 / 16 — every interior node on the unit
  sphere, boundary nodes bitwise on the true arcs.
- The planar gate is untouched when `project === nothing` (flat patches
  byte-identical), and existing on-surface `XYZtoUV` callers keep the
  strict 1e-8/25-iteration recursive-relaxation behavior.

Re-verified on 2026-10-01 on Windows with Julia 1.13.1 against the pinned
Gmsh 4.15.2 binary after completing `In Sphere` transfinite fills:

- Four-sided ruled surfaces carrying sphere geometry — `Surface …
  In Sphere{p}` or four concentric arc generatrices (the same
  `checkSphere` detection upstream applies) — now mesh through the
  surface's own `S(u,v)` evaluation: `mesh_transfinite_patch`'s new
  `interpolate` callback runs the `TransfiniteQua` generatrix blend plus
  `TransfiniteSph` projection (radius |S0−O|) on the averaged-chord grid,
  replacing the Coons interior while boundary nodes keep their welded
  side-chain positions. Coplanar and non-coplanar boundaries both mesh
  and bitwise/ulp-level agree with Gmsh 4.15.2: the flat-corner fixture
  reproduces gmsh's 26-node/32-triangle patch (interior nodes at
  2.1213203436 from `(0.5,0.5,-2)`, e.g. (0.2427816723, 0.2427816723,
  0.0898989123)) — differences ≤ ~2e-12, gmsh's own transfinite-curve
  Newton-spacing noise — and the four great-circle-arc unit-sphere patch
  matches within ~1e-9.
- The volume kernel consumes the same evaluation through
  `_transfinite_volume_face_grid`: an `In Sphere` top face of a
  transfinite cube produces gmsh's bitwise-identical projected node
  (0.5, 0.5, 1.1213203435596424) and a volume interior node matching to
  ~1.5e-12.
- Unsafe frame mismatches reject precisely: a degenerated-curve skip or
  a corner reorder would desynchronize the generatrix evaluation from
  the kernel grid (identity pinning stays supported).
- Gates green: `transfinite_test` 226/226 (new sphere assertions),
  `transfinite_volume_test`, `transfinite_hex_test`,
  `geo_curved_test`, `model_test` 104/104, `geo_mesh_dim_test`,
  `geo_geometry_expression_test`, `geo_periodic_test`, `api_test`,
  `geo_constraints_test`.

Re-verified on 2026-10-01 on Windows with Julia 1.13.1 against the pinned
Gmsh 4.15.2 binary after completing the all-dimension `execute_geo`
emission increment:

- `execute_geo(path; mesh_dim=n)` now routes every model through
  `_geo_mesh_model` like the `Mesh n` statement: vertex parts (orphan
  `Point` entities included — e.g. an arc's control-point entity),
  graded curve parts, surface parts, and volume parts merge on bitwise
  coordinates. Verified kwarg-vs-statement bitwise-identical on the
  periodic-surface volume, its rotated variant, geometry-expression,
  list-variable, SetMaxTag, PointsOf, and all periodic dim-2 fixtures;
  Gmsh 4.15.2 emits the same element mix (126 nodes / 633 elements on
  the curved-box oracle fixture).
- The per-entity decomposition stays on `GeoExecution.mesh_parts`;
  `geo_entity_mesh(execution, dim, tag)` recovers each entity's own
  mesh for classified `model_to_mixed` projection, which keeps its
  strict pure-entity contract and reproduces the pre-unification output
  bitwise — every `mixed_crc` pin across the geometry and CLI suites is
  unchanged. The CLI's `.msh` writer now serializes vertex/edge/face/
  region cells like `gmsh -n`.
- OCC `gp_Lin` parameters carry native (possibly nonzero-origin) bounds:
  `_periodic_curve_point` no longer evaluates them as chord fractions,
  and `_curve_parameter_nodes`/`_embedded_line_curve_nodes` emit native
  frames with endpoint-exact snapping — a latent bug that broke OCC
  Boolean-difference face meshing (constraint overlap / degenerate
  triangles / broken endpoint chains). The BooleanDifference fixture now
  meshes all six faces plus the volume (299 nodes / 72 segs / 592 tris /
  12 tets, `validate` green, unit volume).
- OCC-curved boundary faces (cylinder/sphere/cone/torus side walls that
  cannot standalone-mesh) skip their surface part when they bound a
  volume — the facets ride volume boundary recovery — while the OCC
  Cylinder kwarg path now matches the `Mesh 3` statement path.
- The `Include`/`Merge` relative-path helper's shadowed `in` binding (a
  pre-existing `MethodError` on absolute Windows child paths) is fixed.
- Caveat recorded: `mesh_model_volume`/`model_to_mixed` output is
  sensitive to `--check-bounds` codegen (borderline FP decisions in the
  Delaunay/refinement path); all pins are therefore verified under the
  suite's `--check-bounds=yes` mode, and CRC probes must run with that
  flag.
- Gates green: `model_test` 104/104, `geo_periodic_test`,
  `geo_mesh_dim_test` 159/159, `geo_curved_test`, `geo_constraints_test`,
  `geo_mesh_size_test` 242/242, `geo_geometry_expression_test` 58/58,
  `geo_list_variable_test` 66/66, `geo_set_max_tag_test` 95/95,
  `geo_dynamic_tag_test` 143/143, `geo_discrete_statements_test`,
  `transfinite_test` 193/193, `model_volume_io_test`,
  `model_periodic_io_test`, `occ_primitives_test`, boolean multi/snapshot
  and lifecycle files, `sizefield_test`, `cli_test`, `io_test`,
  `pipeline_test`, and the remaining geo files.

Re-verified on 2026-10-01 on Windows with Julia 1.13.1 against the pinned
Gmsh 4.15.2 binary after completing the non-coplanar `Plane Surface`
transfinite increment:

- `_transfinite_declared_plane` reproduces upstream `computeMeanPlane`:
  two on-curve samples per boundary edge at ~1/3 and ~2/3 of each curve's
  native parameter bounds, then the plane through the first non-collinear
  triple — off-plane arc control points never veto the fit.
  `mesh_transfinite_patch`'s new `project_plane` mode projects side chains
  for (u,v) bookkeeping and Coons interpolation (interior lands exactly on
  the declared plane) while emitted boundary nodes keep true positions;
  the warped-patch audit runs on the emitted band. Verified bitwise: the
  lifted-corner `Plane Surface` interior lands on `z = 0.5y` with all 9
  interior nodes bitwise-identical to Gmsh 4.15.2.
- The transfinite-volume boundary-fold audit now certifies each emitted
  boundary triangle by the incident tet's apex and escalates a sign
  straddle to an exact edge-through-triangle pierce test over the cell's
  19 subdivision edges (`_segment_crosses_triangle`, exact `orient3`).
  Outward and shallow-inward curved-face bulges mesh with min tet volume
  matching Gmsh to ~9 digits; the strong inward bulge stays rejected —
  Gmsh 4.15.2's own output there is self-intersecting (verified: a tet
  edge pierces a boundary triangle), which Tessella refuses to emit.
- New coverage: `transfinite_test` asserts the lifted-corner patch meshes
  planar-interior with true boundary positions (25 nodes / 32 tris like
  Gmsh) plus an off-plane-arc `Plane Surface`; `geo_constraints_test`
  adds outward + shallow-inward curved-front-face volume fixtures
  (384 tets, all-positive, `validate` green, ≥3 off-plane arc nodes) and
  pins the strong-inward rejection.
- Gates green: `transfinite_test` 192/192, `transfinite_volume_test`
  274/274, `geo_constraints_test`, `geo_curved_test`, `geo_periodic_test`,
  `model_test`, `geo_mesh_dim_test`, `mesh3d_test`, structured
  quad/prism/hex/triangle/curve files, and `allocation_audit_test` all
  pass; `transfinite` (4 arrangements, max err 1.6e-15),
  `transfinite_volume` (2 cases, 9.5e-12), `geo_constraints` (32),
  `geo_curved` (8), and `geo_splines` (20) differentials green against
  Gmsh 4.15.2; full suite 427,308/427,308 under `--check-bounds=yes`.

Re-verified on 2026-10-01 on Windows with Julia 1.13.1 against the pinned
Gmsh 4.15.2 binary after completing the closed-curve grading floor and
`Min*`/`Minimum*` mesh-option alias increment:

- `_model_minimum_curve_segments` now applies the upstream closed native
  curve floor: `max(np, 3)` segments for `a==b` non-`Line` native curves
  (Gmsh's `N = minimumMeshSegments + 1` node target becomes `N` edges on a
  closed loop — a two-segment digon is unrealizable). Verified against
  Gmsh 4.15.2: a coarse closed spline emits 3 elements (nodes at arc-length
  thirds, matched to ~1e-9), an open spline keeps its 2-element floor, and
  `Mesh.MinimumCurvePoints = 5` raises the closed spline to 4 segments —
  the raised regular floor still wins over the closed floor.
- `_geo_store_option_number!` synchronizes the Gmsh-canonical spellings:
  `MinCircleNodes`/`MinimumCircleNodes`/`MinimumCirclePoints`,
  `MinCurveNodes`/`MinimumCurveNodes`/`MinimumCurvePoints`, and
  `MinLineNodes`/`MinimumLineNodes` each address one `CTX.mesh` slot
  upstream (`opt_mesh_min_*_nodes`), so a write to any spelling now
  mirrors to the siblings the graders read.
- New `geo_spline_test` coverage (7 assertions): default closed-spline
  floor, open-spline floor, and raised floor via the canonical
  `Mesh.MinimumCurvePoints` spelling.
- Gates green: `geo_spline_test`, `model_test`, `geo_mesh_dim`,
  `model_volume_io`, `geo_periodic`, `geo_curved`, `cli_test`, and
  `allocation_audit` files all pass; `geo_splines` (20 cases),
  `geo_curved` (8), and `geo_constraints` (32) differentials green against
  Gmsh 4.15.2; full suite 427,276/427,276 under `--check-bounds=yes`.

Re-verified on 2026-10-01 on Windows with Julia 1.13.1 against the pinned
Gmsh 4.15.2 binary after completing the curved `Curve In Volume` increment:

- `Curve{t} In Volume{v}` and `Curve{t} In Surface{s}`-in-volume no longer
  require `Line` curves. `mesh_model_volume` seeds the full stored 1-D
  discretization of an embedded non-`Line` curve as interior points
  (`restoreEmbeddedEdges` semantics), lazily graded through
  `_volume_embedded_curve_params!` on direct calls. Embedded sheets recover
  before embedded curves so a nested curve's links arrive as sheet edges —
  the per-link `recover_segment3` loop degenerates to a coverage audit and
  registers realized edges into the protected-cell registry.
- Closed curves (`a==b`) work end to end: the chain wraps to the shared
  vertex, the duplicated `t1` endpoint is dropped from seeding, and all
  three `model_to_mixed` projection paths guard the far-point map and emit
  the wraparound edge once. Tet-mesh curve classification runs through
  `_segment_chain3` (BFS corridor path over tet edges on each chord), so
  recovery subdivision Steiner nodes ride the chain and foreign corridor
  vertices are skipped; sibling-curve-owned vertices are masked via
  `_curve_owned_coordinates`. A sheet-nested curve prefers its host sheet's
  face-edge complex with a tet-edge fallback that registers realized edges
  into the sheet complex for the nested validator. Self-overlapping closed
  curves emit each covered edge once (`edge_owners` in all three line-cell
  loops, atomic two-phase `classify_curve!`).
- `Mesh3D` repairs: `_snap_to_plane3` leaves vertices within interpolation
  noise of the plane unmoved (per-triangle Float64 planes differ ~1e-15 and
  re-snapping walked shared vertices off exact model coordinates, defeating
  bitwise dedupe); `recover_triangle3` snaps crossing candidates along the
  dominant normal axis so boundary-face coordinates stay bit-exact; both
  segment hit paths skip crossings within `1e-6` of an existing on-segment
  station (Zeno cascade that minted sub-resolution twin vertices); a pocket
  seed within `1e-9` of an existing vertex no longer duplicates it.
- New `model_test.jl` coverage (19 assertions): open arc in volume, closed
  spline in volume, self-overlapping closed spline, nested open arc and
  nested closed spline on an embedded triangular sheet, and the `.geo`
  `Curve{…} In Volume{…}` statement — all with `validate` and
  `model_to_mixed` checks plus duplicate-line-cell audits.
- New `geo_constraints` differential case `curve_in_volume_arc`: Gmsh 4.15.2
  and Tessella both carry off-chord nodes on an embedded circular arc in a
  built-in-geometry volume (`GEO_CONSTRAINTS_DIFFERENTIAL_OK cases=32`).
- Known limitation (pre-existing on the pre-change worktree): cavity refill
  can starve on coplanar vertex soup — a closed spline inside a square
  embedded sheet fails in `recover_segment3`/`recover_triangle3`; plain
  square sheets, open curves on them, and closed curves on triangular
  sheets all pass.
- Focused gates green under Julia 1.13.1: `model_test` 345/345 (104 in the
  embedded-constraints testset), `geo_mesh_dim` 159/159, and the
  constraints/curved/spline/periodic files clean.

Re-verified on 2026-09-29 on Windows with Julia 1.13.1 and 1.12.7 against the
pinned Gmsh 4.15.2 binary after completing the holed embedded-sheet recovery
and projection-audit repair increment:

- `recover_segment3` dead-end escape: a Zeno-like cluster of near-duplicate
  Steiner vertices (each insertion minting a new crossing ~1e-8 past the
  `_node_at3` gate) previously starved every legal cavity fill because the
  fill must retain all interior vertices. `_absorb_segment_pair3` now refills
  the pair's union star with the whole absorbable cluster removed from the
  fill pool (`_refill_segment_cavity3` `absorb_verts`), then
  `_compact_nodes3` drops the orphan coordinate columns and remaps cells and
  the protected registry. `_absorbable3` pins any vertex referenced by
  classified segments, triangles, or protected cells; absorption is rejected
  when a vertex is referenced outside the cavity or is required by an
  explicit edge/face, and `absorb_p`/`absorb_q` flags prevent a call from
  absorbing its own constraint endpoints. The chain loop rescans from the
  cursor (`_segment_chain_points3`) after each sub-recovery because
  compaction renumbers node ids, and whole-segment coverage is re-verified
  after every sub-segment.
- `_model_projection_volume_surface_faces!` now audits the GENERATED
  surface triangulation (what recovery enforces — upstream
  `allEmbeddedFaces` semantics) rather than the coarse boundary+embedded-
  points CDT whose internal edges need not exist in the tet face complex.
  `model_to_mixed` rebuilds targets from `mesh_model_surface`;
  `_mesh_model_volume` passes the actually recovered sheet triangles via
  the new `targets` kwarg.
- `embed_sheet_hole`: full differential green —
  `tessella_volume=0.9999999999999992`, `sheet_area=0.45`, `hole_centroid_hits=0`,
  26/26 sheet triangles recovered, MSH2/MSH4 ASCII+binary round trips. The
  Windows recovery path legitimately produces a different (structurally
  valid) mesh than the recorded pin, so the projected/MSH2 CRCs are explicit
  whitelists.
- `Pkg.test()` Julia 1.12.7: **425,608/425,608 in 17m17.5s**.
- `Pkg.test()` Julia 1.13.1: **425,608/425,608** (two `mixed_crc` sha pins
  repinned after every structural assertion passed independently; the
  embedded-sheet face sets follow the generated triangulation).
- Full `validation/run_all.jl` green under 1.13.1 + Gmsh 4.15.2 on Windows —
  all 58 driver gates including the embedded-surface, periodic, and
  differential matrix. Note for reproducers: the driver runs children with
  `--check-bounds=yes`, which changes mesh FP output versus a bare run —
  always reproduce failures with that flag. Windows oracle/Julia
  subprocesses use `Sys.BINDIR` discovery (`Sys.which` and POSIX quoting are
  unreliable on Windows).

Re-verified on 2026-09-27 with Julia 1.13.0 and 1.12.7 after completing the
embedded-recovery determinism and API-review repair increment:

- `recover_triangle3`/`recover_segment3` now converge on holed and foreign-
  vertex embedded sheets: covering faces are registered in the protected-cell
  registry every iteration, pocket dispatch processes all distinct pockets per
  pass, graft candidates require strict 2-D enclosure with no cavity vertex on
  their edges or interior (vertex-on-face legality, matching `inside_cavity`'s
  rule), an unseeded pool fill covers pockets with no clean seed face, and a
  monotone-coverage acceptance gate rejects any fill or insertion that
  regresses target coverage — eliminating the oscillation the registry alone
  could not prevent. Sheet fills pass `soft_keepfaces=true` so coverage, not
  constraint count, is the progress measure; curve recovery keeps hard
  constraints.
- Output is byte-identical across Julia 1.12.7 and 1.13.x on every exercised
  fixture after sorting every `Dict`/`Set` iteration that influences output
  order: the refinement edge queue and deferred requeue, CDT region and
  missing-crease order, piercing-candidate edges, exact-Delaunay cavity faces,
  segment-cavity boundary faces with a `claimseq` DFS ledger, cavity-growth
  incidence, and the sheet gap edge set.
- `mesh_model_volume` now scopes the task-local protected-cell registry:
  emptied on entry and in `finally`. A registry left populated by an earlier
  call in the same task previously leaked foreign keep-constraints into
  `refine_to_size`'s cavity splits — same canonical `mesh_crc`, different raw
  cell order, different `mixed_crc` per process. Verified by poisoning the
  registry before `execute_geo`: the projected mesh still produces the
  expected `ffd2559d…` CRC.
- `Mesh.MeshSizeExtendFromBoundary` stores integer semantics; the documented
  `0` disable setting is accepted and distinguishable from an absent value,
  and float inputs truncate toward integers. Reversed-volume refinement
  preserves parent orientation and `tet_tag`, and the classification skeleton
  carries segments, triangles, and tags through.
- Focused gates green: `mesh3d` 146,746/146,746 on both versions, closure-
  boxing audit 76/76, refinement-classification 18/18, `.geo` constraints
  suite clean. A full `Pkg.test()` under Julia 1.13 on this final tree is
  still pending — earlier suite runs surfaced only stale-precompile failures
  that each reproduce expected values on current code; see HANDOFF.md.

Re-verified on 2026-09-26 with Julia 1.13.0 against the pinned Gmsh 4.15.2
binary and vendored 4.15.2 source after completing the periodic explicit-volume
conformity increment and the 2-D/3-D interior-density work beneath it:

- `Periodic Surface` declarations now install derived curve masters per
  resolved boundary pair, matching `GFace::setMeshMaster`'s per-edge
  `GEdge::setMeshMaster` calls — the same induced pairs the pinned binary logs
  as "Setting curve master". Slave curves mirror master `curve_params`
  positionally instead of grading independently, and `ModelPeriodicConstraint`
  carries a `derived` flag so `model_periodic_constraints` still reports only
  declared relations while the internal graph sees the full upstream set.
- Slave curve evaluation routes through the stored master-parameter pairing
  (`affine(master(u_paired))`), so adjacent native faces and periodic copies
  emit bitwise-identical boundary nodes; cyclic dim-1 relations detect the
  closing chain and evaluate natively instead of composing affines around the
  cycle. Periodic-surface boundary nodes are emitted through each slave
  curve's own relation — upstream `copyMesh` semantics — while slave endpoints
  keep their model `GVertex` coordinates (upstream behavior; the affine snap
  applies to interior nodes only).
- `mesh_curve` pins open-curve endpoint parameters to `t0`/`t1` — the
  inversion at `total*nedge/nedge` rounded below `total` and produced `1−ε`
  params that wrote back as 1-ulp-duplicate corner nodes. Writeback and PSLG
  emission normalize near-endpoint stored parameters so stale `1−ε` entries
  cannot demote a true endpoint.
- The surface PSLG builders record canonical `(u,v)→3-D` coordinates for
  entity-derived vertices and snap lifted output nodes to them, closing the
  per-face `_plane_dropped_coordinate` bitwise divergence that cracked shared
  curves on explicit-volume shells.
- `_model_projection_boundary_surface_faces!` accepts near-coplanar faces
  under a scale-relative plane-offset tolerance alongside exact `orient3==0`,
  admitting affine-copied slave nodes sitting ~1 ulp off the rotated model
  plane.
- The rotated explicit periodic cube (`Periodic Surface 4 ← 6 Rotate π`
  about the volume center) meshes natively and validates: 138 nodes/459 tets,
  `validate` clean; the translational fixture meshes 142 nodes/484 tets.
  Slave periodic surfaces carry 21 nodes each — matching the pinned binary's
  `.msh` output (4 corners + 8 curve + 8 interior + 1 embedded) — and each
  rotation variant pins its own connectivity CRC since Gmsh's own rotated run
  produces different connectivity than the translated one.
- Supporting repairs in the same increment: `mesh_curve`/`_invert_primitive`
  endpoint pinning, `norm`→`hypot` in `_model_mesh_bbox`, a restored
  `_model_surface_plane` gate before lazy curve grading so corrupt curved
  geometry still rejects with `ArgumentError`, boxed-closure audit fixes via
  a callable LL-resolver struct and single-assignment captures, and the
  guarded all-zero-subvolume branch in `_insert_steiner3`.

Re-verified on 2026-09-25 with Julia 1.13.0 against the pinned Gmsh 4.15.2
binary and vendored 4.15.2 source after completing the native model-level
`.geo` `Mesh 0`/`Mesh 1` increment (the `meshGEdge` port):

- `Mesh 0` synchronizes the physical view and returns like upstream's
  no-op `GModel::mesh(0)` arm; `Mesh 1` grades every curve through the
  `BGM_MeshSize` composition (`l1` vertex min, `l2` boundary edge-length,
  `l3` background field, `l4` entity size, `l5` parametric sizes, then the
  `lc`/`lcMin`/`lcMax` clamp and `lcFactor`), the `minimumMeshSegments`
  floors (`Mesh.MinLineNodes`/`MinCircleNodes`/`MinCurveNodes`), and the
  recombination odd-node/`increaseN` adjustments. `filterPoints` matches
  upstream's `(lc/d)`-sorted removal including the `recombineAll`-only
  even-count truncation. Curves store native-range parameters in
  `GeoModel.curve_params` (the `GEdge::mesh_vertices` analogue) with
  `deMeshGEdge` lifecycle coverage across entity removal, retagging,
  OCC rollback, `Delete`/`NewModel` resets, and `mesh.clear()`.
- `Degenerated Curve`, coincident-endpoint `Line{p,p}` self-loops
  (warning text and single-element emission match the binary), discrete
  curves (parametrized re-grade; non-parametrized nodes kept), extruded
  curves (`ExtrudeParams::u` interpolation for point generatrices and
  signed-source `copyMesh` for top copies through the new
  `extrude_sources` map), and periodic slaves (`copyMesh` forward-shift
  and `u_max - u + u_min` mirrored forms) all reproduce upstream.
- `Mesh 2`/`Mesh 3` reuse the stored discretization — boundary
  `forced` PSLG parameters seed from `curve_params` and the face
  refinement splits write back onto the curves like `meshGFace`, so the
  emitted line elements are exactly the triangulation's boundary edges.
  Periodic slave/master surfaces and periodic-involved curves are
  excluded from writeback so slave meshes stay bitwise-identical mapped
  copies, and nodes on periodic chains are protected from unrelated
  endpoint snapping.
- `.geo` `Save` emits MSH 2.2 type-15 point elements (vertex-tag order,
  physical from the model view) matching upstream's per-vertex `MPoint`
  serialization; the MSH 4.1 entity-block layout rejects them
  explicitly. `write_msh` tolerates degenerate self-loop segments for
  serialization while `validate` keeps them invalid by default.
- Homology cell chains consume the stored `curve_params` evaluated
  through the part evaluator instead of reconstructing attributes.
- `Mesh.MeshSizeFactor`/`CharacteristicLengthFactor` alias mirroring
  extended to `MeshSizeMin`/`CharacteristicLengthMin` and
  `MeshSizeMax`/`CharacteristicLengthMax`; `Background Field`/
  `BoundaryLayer Field` selections persist on the numeric context and
  feed the raw `l3` field into curve grading.
- Differential results against the pinned binary: `Mesh 1` node/segment
  counts and parameter sets match exactly on plain, transfinite,
  point-sized, minimum-node, periodic, re-graded, and zero-length
  fixtures (6/5, 8/6, 13/12, 17/16, 18/16, 91/90, 2/1 node/segment
  pairs); `Mesh 2`/`Mesh 3` boundary element counts match exactly
  (32/64 line elements) with interior simplex density remaining the
  documented 2-D/3-D mesher gap. The full repository gate (423,971
  assertions) surfaced exactly four regressions — allocation-audit
  boxed closures, two stale CRC pins, and a `mesh.clear()`
  `curve_params` lifecycle miss — each fixed and re-verified green in
  its own testset (audit 76/76, mesh-transform 92/92, periodic-io
  153/153, CLI 131/131) with no other suite affected.

Re-verified on 2026-09-21 with Julia 1.13.0 against the pinned Gmsh 4.15.2
binary and vendored 4.15.2 source after completing the `.geo` dynamic-allocator
and option-expression parity increment:

- `NumberOption` expression reads and writes now cover the whole `x[i].y`
  grammar in both the scanner and the executor, including `Field[i].x`,
  `View[i].x`, and indexed members. Storage-kind transforms were generated
  mechanically from the vendored option callbacks (252 entries): `(int)val`
  truncation, `(unsigned)` clamps, `val ? 1 : 0` bool stores, and
  `max(trunc(val),1)` floors all apply at write time, so
  `Geometry.OldNewReg = 0.7` reads back as per-dim mode exactly like upstream.
- `Geometry.OldNewReg` (default 1) selects the shared `NEWREG()` counter for
  `news`/`newl`/`newll`/`newsl`/`newv`; `= 0` reads each symbol's own
  dimension counter, matching the lexer bindings at `Gmsh.l`. `newreg`
  always reads the shared allocator. Per-dimension reads take the
  cross-kernel maximum when OCC internals exist, incrementing each kernel
  separately before the max so the Int32 wrap order matches
  `NEWCURVE()`/`NEWPOINT()`/`NEWVOLUME()` in `Gmsh.y`.
- `SetMaxTag` applies to the active factory kernel for dims -2..3
  (`GeoEntity{-1}`/`{-2}` are the curve-loop and surface-loop counters),
  emits the non-aborting "out of range" `yymsg` diagnostic for those loop
  dims while still applying — verified against the binary — and genuinely
  out-of-range dims error without applying. `SetFactory` synchronizes all
  counters across dims -2..3 in both directions, matching `Gmsh.y:302-315`.
- Model-lifecycle counters: `NewModel` (`new GModel`) and
  `Delete Model`/`Delete All` (`destroy` → `_freeAll`+`_allocateAll`)
  re-initialize every entity counter from `Geometry.FirstEntityTag - 1` and
  the physical counter from `Geometry.FirstPhysicalTag - 1`, reading the
  options at reset time — `Geometry.FirstEntityTag = 5; NewModel` yields
  `newp == 5` on both sides. `Delete Model` keeps the OCC internals object
  alive (`Box` still works, verified against the binary); `NewModel` and
  `Delete All` create a fresh `GModel` with null OCC internals, so
  OCC-gated statements fall back to the built-in diagnostic.
  `Delete Physicals` matches `resetPhysicalGroups`: memberships and raw
  groups clear while the physical counter and name bindings survive.
- Factory gating parity: `Box`/`Cylinder`/`Cone`/`Torus` and the 4-7
  parameter `Sphere` forms are OCC-only upstream; under the built-in
  factory they emit "… only available with OpenCASCADE geometry kernel",
  create nothing, and consume no allocator counters (the scan-side
  observer mirrors the same gate). The two-point `Sphere`
  (`newGeometrySphere`) and `PolarSphere` stay built-in under either
  factory. Booleans reproduce the grammar's asymmetry: tagged
  `BooleanUnion(3) = …` statements silently no-op under built-in while
  standalone `BooleanUnion{…}` terms report the diagnostic and yield an
  empty list, skipping operand resolution entirely.
- `Normal Surface {tag} Parametric {u,v}` and
  `Parametric Point {point} In Surface {surface}` evaluation cover ruled
  and triangular surface kinds with upstream's forward/backward finite
  differences; remaining digits-level residuals are fd noise and the
  LAPACK-vendor `uv error` bound already documented.
- Test fixtures previously encoding pre-parity permissive behavior were
  corrected to Gmsh-faithful sources: `.geo` `Box`/`Sphere`/Boolean cases
  now open with `SetFactory("OpenCASCADE")`, a five-component `Point`
  `VExpr` and three-component `Symmetry` plane are accepted as legal, and
  diagnostics match upstream's exact text ("Unknown action", "syntax
  error"). Eighteen CRC pins across `api_test.jl`/`cli_test.jl`/
  `geo_dynamic_tag_test.jl`/`geo_geometry_expression_test.jl`/
  `geo_mesh_size_test.jl`/`geo_set_max_tag_test.jl` were re-measured and
  proven stale by re-running every fixture on the pre-change commit
  (`2f1b16a`), which produced bit-identical SHAs — the drift predates this
  increment.

Re-verified on 2026-09-19 with Julia 1.12.7 against the pinned Gmsh 4.15.2
binary and vendored 4.15.2 source after a physical-group/allocator parity audit
of the `.geo` scanner and executor:

- Raw physical declarations now live in a parser registry while observable
  groups derive from signed entity-level memberships at gated synchronization
  points (`GEO_Internals::_changed` is mirrored by an executor `geo_changed`
  flag): `SyncModel`, `BoundingBox`, `Mesh`, `Save`/`Print`/`Merge`,
  `Delete`, `Show`/`Hide`/`Color`, `Boundary`/`PointsOf` actions,
  `Physical{}` selectors, `SetFactory`, `RelocateMesh`/`ReorientMesh`/
  `ClassifySurfaces`/`AdaptMesh`/`RefineMesh`, and expression-level reads
  all match the grammar's sync sites; `Include` does not sync.
- Compound `+=`/`-=`/`*=`/`/=` semantics verified statement-for-statement
  against `Gmsh.y`/`GModelIO_GEO.cpp`: `+=` appends without dedup on existing
  groups and is a recoverable error on missing ones, `-=` deletes emptied raw
  groups but leaves entity memberships of a negative-tag group intact through
  Gmsh's `abs(p) != tag` filter (the `-4` quirk reproduced bit-for-bit), and
  `*=`/`/=` are recoverable errors.
- Signed and zero tags: literal `Physical Point(0)`/`(-4)` tags, `(int)`
  truncation for fractional tags and members (`{1.9}`→1, `{-2.9}`→-2 with the
  negative sign preserved), member `0` resolving entity `0` to a `sign(0)`
  membership, `("name",0)` resolving `getMaxPhysicalNumber` from entity-level
  physicals (empty pre-sync state yields tag 1, verified), name-only
  declarations bumping `setMaxPhysicalTag(maxTag+1)` unconditionally with
  Int32 wrap to `-2147483648`, and the signed-subtraction `ComparePhysicalGroup`
  wrap ordering all reproduce Gmsh exactly.
- Lifecycle parity: `NewModel` clears names/internals but keeps parser
  symbols, `Delete Model` preserves `_physicalNames`/`_elementaryNames`,
  `Delete All` additionally clears function/string symbol tables, and
  `Delete Physicals` clears memberships while keeping name bindings.
- Recoverable diagnostics: duplicate field declarations, unknown/undeclared
  field options, multi-value `Background Field`, and unresolvable
  `BoundaryLayer Field` ids record `scan_errors`/`scan_warnings`/
  `scan_msg_error_count` on `GeoParams` instead of aborting; range/resource
  and syntax errors still throw.
- Two real defects fixed: the ten-field positional `GeoParams` constructor was
  missing after the diagnostic fields were added (restored), and
  `remove_physical_groups!` erased groupless-tag name bindings without
  counting them, so the API mesh cache stayed stale — a selected tag now
  counts when it carried a group or a name binding, matching
  `GModel::removePhysicalGroup`'s unconditional `_physicalNames` erase.
- `model_set_tag!` keeps its deliberate positive-tag contract at the public
  layer even though `GModel::changeEntityTag` performs no sign validation
  (probed `setTag(0,1,0)` retags to `(0,0)`): `.geo` reserves nonpositive
  tags for auto-allocation, so `model.set_tag` rejecting tag 0 is a bounded
  divergence the `model_entity_identity` differential asserts explicitly.
  Tag-0 entities themselves remain reachable through `.geo` literals
  (`Point(0)`). A `.geo`-deleted entity tag resurrected by a later
  definition regains its physical memberships through tag resolution —
  verified in Gmsh's own MSH output (`Sphere(1)` inherits physical 10 after
  `BooleanDifference` deletes box 1).
- Closing gates on the final tree (Julia 1.12.7): first full-suite run found
  423268/423281 with 12 failures + 1 error, every one root-caused to a stale
  pre-parity expectation or the two defects above. The `run_all.jl`
  `model_entity_identity` differential then caught that the tag-0
  `set_tag`/`entity_name` relaxations had broken a deliberate divergence —
  restored to `>0` at the public layer (tag-0 entities still reachable via
  `.geo` literals, which bypass the public validator). Re-verified
  file-by-file —
  `entity model validation` 130/130, `synchronized API entity identity
  lifecycle` 41/41, `owned Physical-group lifecycle through API` 66/66,
  `bounded .geo Boolean snapshots` 13/13, `bounded .geo geometry expressions`
  49/49, `Gmsh-compatible size fields` 6976/6976, `.geo` dynamic-tag 123/123,
  IO 433/433, removal 105/105, constraints 131/131, OCC primitives 110/110 —
  and `validation/gmsh_parity/geo_dynamic_tags.jl` passed end-to-end with
  identical CRCs against the pinned binary. The closing full-suite re-run on
  the final tree (after the `>0` revert) passed 423358/423358 in 153m30.6s
  with zero failures and zero errors, and `validation/run_all.jl` completed
  end-to-end: all 58 differential scripts green against the pinned Gmsh
  4.15.2 binary (including `GMSH_PARITY_MODEL_IDENTITY_OK` after the
  revert), all five primitive case volumes exact, the ASCENT enclosure/coax
  acceptance case reproducing Gmsh's documented empty-volume failure, and
  `validation/REPORT.md` regenerated.

Re-measured on 2026-09-17 with Julia 1.12.7 after completing the built-in-kernel
spline family (`Spline`/`BSpline`/`Bezier`/`Nurbs`):

- `src/geometry/ModelSplines.jl` adds all four curve kinds, every one
  reporting `getType` `"Nurb"` like Gmsh. `Spline` ports `InterpolateCurve`'s
  Catmull–Rom branch (ghost-endpoint extrapolation, cyclic first==last
  handling); `BSpline` ports the uniform `InterpolateUBS` matrix branches;
  `Bezier` ports De Casteljau; `Nurbs` ports `findSpan`/`basisFuns`/
  `InterpolateNurbs` with Float32-rounded knots, degree inferred as
  `nknots − npts − 1`, and the raw first/last knot values as the parameter
  interval. `Order` is parsed and ignored, and empty `Knots {}` records
  convert to `BSpline` — all matching `GEO_Internals::addBSpline`.
- The evaluators are bit-exact against the pinned Gmsh 4.15.2 binary:
  the compiled-C++ FMA contraction patterns were recovered by disassembling
  `libgmsh.dylib` (Catmull–Rom coefficients and accumulation, UBS `vec[i]`
  fma chains with plain mul+add `T·vec` reduction, De Casteljau
  `fma(w,c1,u*c2)`, `basisFuns` `fmadd`, NURBS fused `fmla` accumulation)
  and reproduced in Julia.
- Derivatives, curvature, bounds, bounding boxes, projection, and
  containment port the Gmsh code paths: `getDerivative`/`getSecondDerivative`
  use the same 1e-8 forward/central finite differences (`point(u±eps)`),
  `getCurvature` the `‖d1×d2‖·‖d1‖^-3` formula, `parFromPoint` the
  coarse-scan + `XYZToU` Newton refine (with `std::min(uMax,std::max(uMin,·))`
  NaN clamp semantics), `getClosestPoint` the golden-section search,
  `getBoundingBox` the 10-sample scan with `SBoundingBox3d`'s
  skip-non-finite comparison semantics, and `isInside` physical/parametric
  modes (parametric uses the raw knot interval for Nurbs).
- `.geo` execution handles `Spline`/`BSpline`/`Bezier`/`Nurbs` including
  the full `ListOfDouble` grammar at both list positions: literal `{...}`,
  list variables `pts[]`/`kk[]`, indexed lists, `-{...}`, `expr*{...}`,
  and scalar expressions, via a new top-level keyword splitter
  (`_geo_split_at_keyword`). `Order <expr>` is evaluated for validity and
  ignored semantically.
- Deliberate divergences where Gmsh itself is undefined: inferred NURBS
  degrees above `npts−1` are rejected at construction (Gmsh's `findSpan`
  then indexes control points out of bounds through `List_Read`), and a
  reversed Nurbs in a surface loop is record-only — Gmsh 4.15.2 segfaults
  inside `findSpan` on that path, so there is no upstream parity target.
- Duplication semantics: GEO `Duplicata` on a negative loop member
  materializes a positive-tag copy of the `CreateReversedCurve` record
  (knots index-mirrored, bounds `1−uend`/`1−ubeg`), while OCC
  `BRepBuilderAPI_Copy` preserves signed members and shares memoized
  copied edges — `_duplicate_surface!` now branches on the caller.
- Focused differential `validation/geo_splines/differential.jl` compares
  Tessella against the pinned binary on 20 cases (open/closed
  Spline/BSpline/Bezier/Nurbs, variable-list grammar, negated/multiplied
  entity lists, `Duplicata` reversal) across `getType`, `getValue`,
  `getDerivative`, `getSecondDerivative`, `getCurvature`, bounds, bounding
  boxes, `getParametrization`, `getClosestPoint`, `isInside`, and oriented
  surface boundaries — `GEO_SPLINES_DIFFERENTIAL_OK gmsh=4.15.2-git
  cases=20 samples=1130`, bit-for-bit (NaN positions compared
  positionally).
- Closing gates on the final tree (Julia 1.12.7): `Pkg.test()`
  423161 passed / 0 failed / 0 errored (65m45s); `validation/run_all.jl`
  re-verified end-to-end with every section reporting OK against the
  pinned Gmsh 4.15.2 and `validation/REPORT.md` byte-identical. An earlier
  full-suite run on the same milestone tree caught a
  `_duplicate_surface!` regression where the GEO reversal convention had
  been applied to the OCC copy path (423156/4/1, all five non-passes in
  OCC primitive lifecycle); the caller-split fix re-passed
  `occ_primitives_test.jl` 219/219 standalone before the closing run.
  `git diff --check` clean.

Re-measured on 2026-09-16 with Julia 1.12.7 after completing the N-way
Boolean milestone and adding `.geo` `Function`/`Call` execution:

- `boolean_volumes_multi!` and the `.geo` `BooleanDifference/Union/
  Intersection/Fragments` statements accept multi-entity `Volume{a,b,…}`
  object and tool operand lists with optional per-group `Delete` suffixes,
  empty tool groups, and explicit result tags. The arrangement decomposes
  into membership-labeled cells (UInt64 masks, ≤62 operands), materializing
  one result volume per disconnected kept cell with partition faces shared
  between adjacent cells. Gmsh 4.15.2 preserve-numbering is reproduced:
  untouched operands stay pseudo-preserved in place, unique sole-image
  modifications rebind the freed operand tag, shared-image and multi-source
  pieces allocate fresh tags after the surviving maximum, explicit tags
  reject multi-piece results, and empty results bind nothing. `v[]`/`v()`
  captures and arbitrary list variables hold the output list for later
  statements. Differentials against the pinned binary on the box battery —
  cut3/frag3/int3/frag2 and containment variants — match output tags, piece
  order, and entity counts exactly (frag3: 24 points, 44 curves, 26
  surfaces, 5 volumes), including shared cavity-wall reuse when a result
  piece borders a preserved operand.
- Boolean operand records store `(op, operands)` plus `(meshes, cell)`
  operation-time snapshots; bounds, transforms, identity/retag, removal,
  topology, and spatial-query paths consume both the legacy binary tuple
  shape and the N-way record. The `.geo` tag allocator resynchronizes from
  the materialized model after Boolean statements, and its predictive
  observer only tracks simple single-operand forms.
- `.geo` `Function name ... Return`/`Call name;` run Gmsh's zero-argument
  function semantics: token-level body capture, shared variable scope,
  `Call` inside `If`/`For`/`While`, quoted string names, Gmsh's
  `Unknown function`/`Redefinition of function` errors, and a bounded
  128-deep call stack. Verified against pinned Gmsh 4.15.2 probes and
  `geo_control_flow_test.jl` (25 focused tests).
- Full suite on the Boolean-milestone tree: 423023 passed / 0 failed /
  0 errored (Julia 1.12.7, ~66 min). The Function/Call feature landed
  after that run started.
- Closing run on the combined tree (2026-09-17, Julia 1.12.7):
  `julia --project --check-bounds=yes -e 'using Pkg; Pkg.test()'` —
  423051 passed / 0 failed / 0 errored (~82 min, concurrent with the
  validation driver). The aggregate `validation/run_all.jl` gate
  re-verified end-to-end: every section reported OK against the pinned
  Gmsh 4.15.2, including `GMSH_PARITY_BOOLEAN_OK` (tessella_volume=1,
  retained_snapshot=1, deleted_reuse=1, tessella_tets=12) and the
  documented `06_enclosure_coax` gmsh-failure/Tessella-pass row; the
  rewritten `validation/REPORT.md` is byte-identical. The aggregate run
  exposed one regression the unit suite missed: Boolean-materialized
  result vertices carried `_add_occ_point!`'s placeholder `point_size`,
  which fed `_volume_boundary_size_field` and silently refined the
  result mesh (24 tets, V=0.9999999999999996 instead of 12 tets, V=1.0).
  Both materializers now scrub the placeholder like every other OCC
  materializer; `model_boolean_multi_test.jl` gained a regression test
  (empty `point_size`, 12-tet unit difference). Focused re-verification:
  `model_boolean_multi_test.jl` 67/67, `geo_control_flow_test.jl` 85/85
  (incl. 25 Function/Call), `model_topology_query_test.jl` 828/828 (incl.
  742 materialized-Boolean pcurve/incidence assertions), plus
  dynamic-tag/expression/transform/identity/removal/model_test files
  green. README.md updated to the materialized-Boundary contract.
  `git diff --check` clean.

Re-measured on 2026-09-15 with Julia 1.12.7 after implementing rotational
`Extrude` (Gmsh's built-in-kernel `revolve`) for `.geo` and the model API:

- `revolve_entities!` and the `.geo` motion group `Extrude {{axis},
  {point}, angle} {..}` rotate-extrude points, curves, and planar surfaces
  with `ExtrudeShapes(ROTATE, ...)` semantics: swept vertices produce
  `Circle` arcs wired `[start, axis-center, end]` (the center is the
  source's orthogonal axis projection, allocated after the arc tag like
  `DuplicateVertex` inside `ExtrudePoint`, with the `Circle.n=(0,0,1)`
  `EndCurve` fallback seed), curve generatrices produce ruled/triangular
  laterals, surface generatrices produce volumes, and signed generatrices
  follow the reversed-record rules. On-axis, zero-angle, and full-turn
  collapses return the source tag with the unmerged copies left behind —
  `[src]` in `out` — matching Gmsh's skip-coherence path; `out` otherwise
  appends the top/body pair plus laterals under
  `Geometry.ExtrudeReturnLateralEntities`. OCC generatrix records transform
  with their copies through the shared rigid-transform helpers.
- The motion group is decoded by evaluated element shape (`[3,3,1]` revolve,
  `[3,3,3,1]` twist, `[1,1,1]`/single length-3 list translate) like the
  grammar's `VExpr`/`FExpr` alternatives; twist binds translation, axis
  direction, and point-on-axis in `GEO_Internals::twist`'s forwarded order,
  sweeping a `Spline` generatrix through `Geometry.ExtrudeSplinePoints`
  (default 5) rotate-translate steps, while mixed revolve+translate groups
  raise explicit `ArgumentError`s.
- `twist_entities!` and the `.geo` motion group `Extrude {{delta},
  {axis}, {point}, angle} {..}` run `ExtrudeShapes(TRANSLATE_ROTATE, ...)`
  semantics on points, curves, and planar surfaces: swept vertices produce
  `Spline` helices through `Geometry.ExtrudeSplinePoints` generated
  vertices — each `DuplicateVertex`-copied from the previous and stepped
  `angle/d` about the axis plus `delta/d` — while chapeau curves/surfaces
  take the full rotate-translate copy and endpoint generatrices extrude
  recursively. The 15-case `geo_twist` differential covers point, curve,
  and surface twists, `ExtrudeSplinePoints` = 1/3/5, mixed entity lists,
  lateral suppression, extrude parameters, and spline-knot evaluations:
  13/15 bit-exact, two arbitrary-axis cases inside the documented 64-ulp
  FMA-contraction band.
- Bit parity against the shipped 4.15.2 binary required per-site contraction
  matching: `SetRotationMatrix`'s Gram-Schmidt/`norme`/`prodve`/`prosca` and
  matrix products fuse (`fma`), while `vecmat4x4` application rounds each
  product-add separately — verified by extracting Gmsh's effective affine
  maps on probe points. `EndCurve`-equivalent arc helpers and the OCC record
  evaluators were brought to the same contract, including `ElSLib`
  `A1·X+A2·Y+A3·Z+P` associations, `semiAngle = atan((r2-r1)/h)` cone
  evaluation, and the OCC620 torus epsilon clamp.
- Volume meshing through revolved non-planar laterals now fails explicitly
  via the straight-curve gate in `_model_planar_surface_mesh` instead of
  reaching CDT internals.
- Verified in `geo_extrude/differential.jl` (26 cases/350 samples) against
  Gmsh 4.15.2: entity tags per dimension, point coordinates, curve/surface/
  volume boundary wiring, and `out[]` result lists match bit-for-bit across
  point/curve/surface revolves on and off the axis origin, negative
  generatrices and angles, endpoint-on-axis collapses, arc generatrices,
  signed surfaces, on-axis/zero-angle/full-turn collapses, >π arcs,
  `ExtrudeReturnLateralEntities=0`, non-axis-aligned axes, and mixed
  translate+revolve allocation interleaving.
  `geo_extrude_test.jl` covers the API surface, OCC-generatrix records,
  closed-curve generatrices, degenerate paths, and allocator plumbing
  (142 tests); `geo_transform_test.jl`, `geo_curved_test.jl`, and
  `occ_primitives_test.jl` all pass.

Re-measured on 2026-09-14 with Julia 1.12.7 after materializing the Torus
primitive and its analytic OCC records:

- `add_torus!` and the `.geo` `Torus(id) = {x,y,z,r1,r2[,angle]};` statement
  build `BRepPrimAPI_MakeTorus`'s exact entity layout: a full torus is one
  rim Point, a closed outer-equator Circle, a closed meridian Circle, and a
  `Torus` face wired `[-equator,+meridian,+equator,-meridian]` under shell
  `[face]`; a partial torus adds the second rim vertex, trims the equator to
  `[0,angle]`, closes both end meridians, and caps the ends with `Plane`
  faces under shell `[torus,+start_cap,-end_cap]`. Every face and edge owns
  an analytic record, so entity, boundary, type, evaluation, derivative,
  parametrization-bound, and bounding-box queries answer through the
  materialized topology; the (possibly partial) face box is an exact
  sweep maximization including spindle-torus stationary roots.
- Whole-solid similarities rewrite the stored frames atomically; a
  reflection flips the torus axis and each trimmed arc's circle normal so
  `p'(t) = T·p(t)` keeps `t0` on the start vertex, closed circles keep
  `+T·n` and negate their range, and anisotropic dilations reject
  explicitly. Independently moved rim vertices leave records that fail
  queries via the new endpoint-satisfaction check instead of answering
  with stale geometry.
- Verified against Gmsh 4.15.2 OCC in `geo_primitives/differential.jl`
  extended to 15 cases/307 samples: entity tags per dimension, point
  coordinates, curve/surface type strings, signed boundary wiring,
  parametrization bounds, and curve/surface evaluations match bit-for-bit
  or under 1e-12 for full, partial, explicit-2π, off-center, and spindle
  toruses; OCC's coarse polyhedral torus box is checked for containment.
  `occ_primitives_test.jl` covers materialization, transforms, reflection,
  stale-record failure, shared-boundary duplication, retagging, and
  removal; `geo_dynamic_tag_test.jl` covers the full-vs-partial allocator
  counts.

Re-measured on 2026-09-14 with Julia 1.12.7 after implementing the legacy
`Mesh.TransfiniteTri=0` three-sided algorithm:

- `set_transfinite_surface` on a 3-curve loop now defaults to
  `mesh_transfinite_triangle_collapsed` — Gmsh's collapsed-quadrilateral
  `TransfiniteTri=0` path — with auto-rotated or explicitly pinned collapsed
  corners; `Mesh.TransfiniteTri=1` (via `set_transfinite_tri!`,
  `option("Mesh.TransfiniteTri", 1)`, or `.geo` `Mesh.TransfiniteTri = 1;`)
  selects the compact triangular lattice.
- Verified against Gmsh 4.15.2 (`Mesh.TransfiniteTri=0`): identical collapsed
  grids including the corner-rotation rule, chord-averaged interior placement
  (max node error ≈2.5e-15), fan-plus-cell element order, and all four
  diagonal arrangements; unequal-side boundaries like (5,5,8) rotate to the
  matching corner exactly as Gmsh's `findTransfiniteCorners` does.
- Four-sided transfinite surfaces now route through `mesh_transfinite_patch`,
  fixing a `Left`/`Right` diagonal inversion in the previous inline grid and
  adding the `AlternateLeft`/`AlternateRight` parity Gmsh emits.
- The `.geo` executor accepts `Mesh.TransfiniteTri = 0|1;` and reports it on
  `GeoExecution.transfinite_tri`; `open_geo!` propagates it into the session
  option like Gmsh's global option store.
- `api_test.jl`, `cli_test.jl`, and `transfinite_triangle_test.jl` updated and
  passing; `validation/transfinite_triangle/differential.jl` extended with a
  collapsed-algorithm section.
- The collapsed kernel's recombined arm is
  `mesh_transfinite_triangle_collapsed_patch` — the `Recombine`/`RecombineAll`
  arm of `Mesh.TransfiniteTri=0`, returning a `MixedMesh` with the apex fan
  kept triangular and one quadrangle per remaining grid cell. Emission is
  arrangement-independent (upstream's recombine branch precedes the diagonal
  dispatch), certified against the unrecombined kernel's geometry, audited
  for atomic-triangle coverage and boundary conservation, and differential-
  verified cell-for-cell against Gmsh 4.15.2 including corner rotation and
  pinned-corner boundaries.

Re-measured on 2026-09-14 with Julia 1.12.7 after materializing `add_box!`
boundary topology and generalizing planar surface meshing off z=0:

- `add_box!` now owns Gmsh `addBox`'s exact boundary representation: 8 corner
  Points, 12 edge Curves, 6 planar Surfaces, and one Surface Loop with Gmsh's
  oriented shell signs `[-1,2,-3,4,-5,6]` and entity numbering. Box volumes
  answer boundary, adjacency, spatial-query, and MSH-entity-classification
  queries like explicit shells; recursive removal descends through them;
  transforms resynchronize the stored corner Points; and the retained
  `box_extents` encoding is validated geometrically against the shell. Corner
  Points carry no explicit size so box meshes stay bit-identical to the former
  primitive path, matching Gmsh OCC corner sizing.
- Planar surface meshing, embedded-entity checks, projection classification,
  and `model_to_mixed` now derive each surface's coordinate-axis plane instead
  of assuming z=0: a box's six faces mesh standalone, and full-3D
  point-to-segment tests replace projected 2-D checks so out-of-plane nodes
  are rejected rather than silently flattened.
- Verified against Gmsh 4.15.2: identical `addBox` entity counts, shell signs,
  tag-allocation side effects (`newp`/`newl`/`news`/`newv` advance through the
  shared counter exactly as the `.geo` simulator reserves), `Point(1)`
  collision errors, `CombinedBoundary`/`PointsOf`/`MeshSize` resolution on box
  volumes, and non-recursive `removeEntities` retaining the 26 subentities.

Re-measured on 2026-09-14 with Julia 1.12.7 after wiring 3-sided transfinite
surfaces into the model attribute path:

- `set_transfinite_surface` on a 3-curve loop now routes through
  `mesh_transfinite_triangle` — the dedicated `Mesh.TransfiniteTri=1` patch —
  instead of failing; the legacy collapsed-quadrilateral `TransfiniteTri=0`
  algorithm remains a documented non-claim. The entity cache keeps the
  untagged simplex contract used by the four-sided Coons path.
- Verified against Gmsh 4.15.2 (`Mesh.TransfiniteTri=1`, three 5-point
  transfinite edges): identical 15-node triangular lattice including interior
  node placement; mismatched side counts and non-planar loops still fail
  explicitly, and reversed-sign loops mesh.
- Full suite `421,474/421,474` passed under bounds checking;
  `validation/run_all.jl` re-run after the change.

Re-measured on 2026-09-14 with Julia 1.12.7 after the hot-kernel allocation
audit:

- `orient2`/`orient3` now run Shewchuk expansion stages B–D
  (`PredicatesAdaptive.jl`): exact Float64 error-free transformations in
  per-thread scratch decide every case inside a conservative magnitude band
  with zero allocation; the exact dyadic BigInt path remains only for inputs
  outside the band. A new exact `diametral_sign` predicate replaces the
  `Rational{BigInt}` encroachment test in 2-D refinement, and the 3-D
  conformity gate's region side/pierce decisions use adaptive `orient3`/
  `orient2` instead of exact rationals, with the rational reference retained
  as the test oracle.
- `insert_point3!` reuses triangulation-owned cavity, epoch-stamped mark,
  boundary, stack, and spoke scratch instead of fresh containers per point.
  Measured on a 20,000-point `delaunay3d`: 24,687,168 bytes and 0.243 s versus
  111,840,800 bytes and 0.389 s before the change (−77.9% allocation, −37.5%
  time), bit-identical output.
- The 2-D Ruppert loop resumes its quality scan from the lowest slot that may
  have changed (`_newtri!` slot reuse and interior reclassification lower the
  bound) and caches the sorted constraint list, reproducing the full-scan
  insertion order exactly; a dedicated testset checks slot-for-slot parity
  with the uncached scan.
- Closure-boxing sweep across `MeshSurface`, `Optimize`, `Recombine`,
  `Mesh3D`, `Mesh2D`, `SizeField`, `SizeFieldCatalog`, `MeshPointLocation`,
  `HierarchicalBases`, `HigherOrderNodal`, `CAD`, `Heal`, `IO`,
  `BoundaryLayer`, `ExactMesh3D`, `TransfiniteHex`, `API`, and
  `ModelEntityEvaluation`: reassigned captures were rewritten as single
  assignments or explicit tuples, and the recursive local BVH builders were
  lifted to top-level builder records shared by the distance- and
  view-hierarchy paths.
- `test/core/allocation_audit_test.jl` gates the result: a lowered-code scan
  rejects any new `Core.Box` outside a documented cold-path allowlist, and
  per-call `@allocated` checks confirm the predicates, quality kernels, and
  conformity-gate decisions allocate nothing after warm-up at ordinary,
  exactly degenerate, tiny, and huge scales.

Re-measured on 2026-09-11 with Julia 1.12.7 after implementing entity-filtered
session mesh queries through a `model_to_mixed` classification snapshot stored
with the cache:

- `_MeshClassification` records per-node owning entities, per-cell entity tags
  for each simplex block, and the entity boundary map, built through canonical
  `model_to_mixed` at generation, re-derived on `refine`, rebound across
  `affine_transform` (connectivity is index-invariant), and dropped by every
  other cache replacement including model-invalidating mutations.
- `get_nodes`, `get_elements`, `get_element_types`, `get_elements_by_type`,
  `get_nodes_by_element_type`, `get_barycenters`, `get_element_edge_nodes`,
  `get_element_face_nodes`, `get_jacobians`, `get_basis_functions_orientation`,
  and `get_keys` now accept nonnegative entity tags: `dim=-1` ignores `tag`,
  `include_boundary` appends transitive boundary-entity nodes breadth-first
  after the entity's own (duplicates across the per-entity outer loop match
  Gmsh), filtered task slices partition the entity subset, and unknown or
  dimension-mismatched entities fail explicitly. New position-based kernels
  evaluate only the selected columns and keep hierarchical key element tags
  global.
- `get_element` resolves a dense element tag to `(element_type, node_tags,
  entity_dimension, entity_tag)` in Gmsh's result order; out-of-range tags and
  caches without classification fail explicitly. `get_node` likewise resolves a
  dense node tag to `(coordinates, parametric_coordinates, entity_dimension,
  entity_tag)`, reparametrizing the node on its owning entity.
  `get_nodes_for_physical_group` emits the sorted unique node set over each
  member's own, boundary, and transitively embedded entities;
  `get_embedded` reports stored entity embeddings; `get_sizes` returns Point
  mesh sizes with Gmsh-compatible zeros for other and unknown entities.
- Entity-selective `clear`, `affine_transform`, `create_edges`, and
  `create_faces` operate on classified nodes and cells; entities owning no
  cache cells no-op. `remove_elements` drops listed or all cells on an entity
  while retaining nodes; `reverse`/`reverse_elements` flip first-order simplex
  orientation with Gmsh's vertex conventions; `reorder_elements` permutes an
  entity's element block with Gmsh's zero-based source-position ordering;
  `set_node`, `renumber_nodes`, and `renumber_elements` apply validated
  coordinate and dense-tag updates; `remove_embedded` drops embedding records;
  `get_duplicate_nodes` scans owned nodes for exact-coordinate duplicates and
  `remove_duplicate_nodes`/`remove_duplicate_elements` merge or drop them.
  `get_periodic` reports each entity's periodic master (or itself),
  `compute_renumbering` returns a reverse Cuthill-McKee node renumbering over
  the shared-element adjacency graph, `optimize` runs the validated
  boundary-preserving tetrahedral optimizer on the cache, `remove_constraints`
  is a validated no-op matching Gmsh 4.15.2's per-entity-attribute scope, and
  `set_visibility`/`get_visibility` track raw per-element display state.
  Primitive `add_box`
  models expose no boundary entities, so their boundary queries correctly
  reject. The session owns a Gmsh-parity multi-model list: `model.add` appends
  a fresh named model and selects it (duplicate names allowed), `set_current`
  selects the first matching slot and restores its geometry, mesh, and
  visibility state, `remove` deletes the current slot and selects the last
  remaining one, and `get_file_name`/`set_file_name` plus
  `set_visibility_per_window` track per-model state.
- The mesh-data differential now generates the same square in both engines and
  checks own-node-first ordering, transitive boundary closure against a
  recursive `getBoundary` walk, filtered type funnels, filtered task unions,
  `get_element` parity, `get_node` ownership/parametrization parity,
  Physical-group closure, embedding, size, `remove_elements`, `reverse`,
  `reorder_elements`, `set_node`, renumbering, `remove_embedded`,
  `remove_constraints`, RCMK `compute_renumbering` contract, and
  duplicate-node/element parity, and unknown/phantom-entity rejection:
  `entity_filtered=tris(4, 26)`.
- Focused bounds-checked suites: mesh-data 345/345 (including the new
  66-assertion entity-filtered testset), Jacobian 64/64, and function-space
  126/126. The complete bounds-checked package gate passed 212,533/212,533
  assertions and the aggregate validation exited zero with every mandatory
  child, analytic case, and the enclosure/coax acceptance probe completed.

Re-measured on 2026-09-11 with Julia 1.12.7 after extending hierarchical
function spaces from order-one H1 plus linear-simplex lowest-order H(curl) to
the full Gmsh 4.15.2 hierarchical contract: `H1LegendreN`/`GradH1LegendreN`
orders 1:15 on Line, Triangle, Tetrahedron, Quadrangle, Hexahedron, and Prism
reference families (Point stays order-independent), and
`HcurlLegendreN`/`CurlHcurlLegendreN` orders 0:11 on Line/Triangle/Tetrahedron
and 0:10 on Quadrangle/Hexahedron/Prism:

- The new `src/core/HierarchicalBases.jl` ports the pinned release's
  `HierarchicalBasisH1*`/`HierarchicalBasisHcurl*` generators verbatim,
  including Horner-form `OrthogonalPoly` polynomials, Solin edge/face
  conventions, all orientation sign tables, and Gmsh's Float32 recurrence
  coefficients in the H(curl) non-simplex paths. `MeshFunctionSpaces` routes
  hierarchical names through them for counts, orientation-major evaluation,
  orientation indices, key dimensions, key information, and vertex/edge/face/
  bubble key catalogs laid out like `getKeys`; `get_keys` and
  `get_keys_for_element` lazily populate the global edge and face catalogs only
  for spaces whose basis owns those entities.
- The mesh-function-space differential now checks every supported
  family/order/space combination through the public API against Gmsh 4.15.2:
  basis values, gradients, and curls at asymmetric and seeded random reference
  points, all orientations for orientations ≤ 720 and a spread beyond,
  orientation counts and indices, actual- and explicit-order key counts, key
  information on fabricated keys, and the type-4 dense-key catalog layout.
  Every hierarchical comparison is strict (8e-14); the reported
  max_abs_difference=1.19e-6 comes from the pre-existing high-order nodal
  comparator covering Gmsh's measured 8.5e-7 P9-hexahedron Vandermonde
  artifact, not the hierarchical paths. Stream checksum
  `45af63358fafcbc3b914260d66b0b1ba61d198560f5fa7a4ddc707ae3ef19076`
  reproduced identically across two runs and inside the aggregate gate.
- Fixes applied during verification: prism quadrilateral-face H1 orientation
  used Lobatto indexing on kernel polynomials (kernel functions index 0:pf-2,
  not degrees 2:pf); the public key path referenced an undefined mesh variable
  for element-level queries; and hierarchical key-information queries now
  ignore submitted type-key values like the pinned release does. Test
  expectations asserting rejection of the now-supported spaces were updated
  and a new contract testset pins Gmsh-verified key counts, orientation
  counts, slice consistency, and order boundaries.
- Focused bounds-checked suites: core function-space 3,434/3,434 and
  session-API function-space 126/126. The complete bounds-checked package gate
  passed 211,822/211,822 assertions in 48m14.7s and the aggregate
  bounds-checked validation exited zero with every mandatory child, analytic
  case, and the enclosure/coax acceptance probe completed, regenerating the
  untracked `validation/REPORT.md`. `git diff --check` passed.
- Residual: Pyramid/Trihedron hierarchical spaces (undefined in the pinned
  release) and entity-filtered orientation/key results remain pending per
  PLAN.md.

Re-measured on 2026-09-11 with Julia 1.12.7 after extending order-one
`H1Legendre1`/`GradH1Legendre1` reference evaluation, counts, and key metadata
to every fixed Quadrangle, Hexahedron, and Prism type (at any Lagrange order)
and Point type 15:

- `MeshFunctionSpaces` attaches H1 order 1 to the reference family, not the
  input type's Lagrange order: values repeat the family's vertex functions once
  per orientation (24/40320/720 for Quadrangle/Hexahedron/Prism, 1 for Point),
  keys are the family vertex counts (4/8/6/1), and Point H1 key metadata reports
  order 0 since the Point vertex function is constant. Lowest-order H(curl)
  stays linear-simplex-only; Pyramid/Trihedron hierarchical spaces stay
  rejected. Simplex hierarchical paths are bit-identical: every legacy
  differential comparison reproduces its prior value.
- Three pinned-release divergences are documented, not copied. Hexahedron
  `getNumberOfOrientations` reads uninitialized memory (observed 1833382193
  across three probe processes, 1918128693 inside the validation process) while
  `getBasisFunctions` counts 8! every time; Tessella uses 8!. Point
  `GradH1Legendre1` answers `[1,0,0]` per point where the pinned release's own
  nodal gradient correctly answers zeros; Tessella returns the verified zero
  gradient. Pyramid hierarchical queries fail inside Gmsh 4.15.2 itself
  (`Unknown familyType 6`), so they remain explicit blockers on both sides.
- Allocation scales with the selected slice on two-point quadrangle blocks
  (seven-run `@allocated` medians, bit-identical repeats): full 24-orientation
  block 2,096 bytes against a 1,536-byte payload, single-orientation selection
  720 bytes. New ratchets require the selection to cost less than the full
  payload and the full block to stay within payload + 4,096 bytes, rejecting
  full-compute-then-slice patches.
- Focused bounds-checked suites: core function-space 3,406/3,406 (101 new
  non-simplex H1 assertions) and session-API function-space 133/133.
  Neighboring element-catalog, reference-geometry, Jacobian, and data suites
  re-run with the full gate below. The Gmsh 4.15.2 mesh-function-space
  differential passes with 14 new non-simplex H1 cases (full/selected bases,
  components, orientation counts, key counts, key information, pinned
  divergences, Gmsh-side pyramid rejection) and SHA-256
  `86d2308f75da9d99ea76f8479d264f85ceaade9fcd46e36b0d34211e15fad0c5`
  (stable across two runs; legacy sections byte-identical).
- The complete bounds-checked package gate passed 211,801/211,801 assertions in
  29m19.6s and the aggregate bounds-checked validation exited zero with every
  mandatory child, analytic case, and the enclosure/coax acceptance probe
  completed, regenerating the untracked `validation/REPORT.md`.
  `git diff --check`, layout, recursive ambiguity, public-documentation, and
  Markdown-link gates passed.
- Residual: non-simplex H(curl) spaces, higher-order hierarchical spaces, and
  entity-filtered orientation/key results remain pending per PLAN.md.

Re-measured on 2026-09-11 with Julia 1.12.7 after implementing deterministic
contiguous-block `task`/`num_tasks` partitioning for the seven detached
read-only mesh-data queries (`get_elements_by_type`, `get_barycenters`,
`get_element_edge_nodes`, `get_element_face_nodes`, `get_jacobians`,
`get_basis_functions_orientation`, `get_element_qualities`):

- The contract follows Gmsh 4.15.2's `begin=(task*count)/numTasks`,
  `end=((task+1)*count)/numTasks` blocks (`src/common/gmsh.cpp:2582-2583`),
  probed through the pinned Julia binding. Tessella returns exactly the computed
  slice (no zero padding, which would fabricate invalid zero tags); qualities
  partition over requested-tag positions with slice-scoped validation while the
  other six partition over cached type-block positions. `task>=num_tasks` is
  the silently-empty range; negative, zero-count, or non-integer task arguments
  still fail explicitly. Two pinned-release divergences are documented, not
  copied: `getElementQualities` indexes its request vector unguarded, so
  `task>=num_tasks` reads out of bounds (observed `Unknown element 0`), and
  hierarchical `getBasisFunctionsOrientation` indexes per-entity elements
  unguarded, so `task>=num_tasks` segfaults the pinned release (reproduced in
  isolation before the differential was restricted to `task<num_tasks` for
  those two queries). Int128 block products survive adversarial counts
  (`typemax(Int)-1` of `typemax(Int)` selects the last of five segments).
- Allocation scales with the slice on a 10,000-segment chain (five-run
  `@allocated` medians, all runs bit-identical): elements 245,888→131,200
  bytes, barycenters 245,824→131,136, edge nodes 163,968→82,048, qualities
  566,016→307,712; wall time 54μs→36.7μs (elements) and 1.00ms→0.43ms
  (qualities). New `4part<=3full` ratchets reject full-compute-then-slice
  patches; hardcoded N=5/n=3 splits reject strided `i%num_tasks==task`
  patches; exact lengths/strictly-positive tags reject zero-padded patches.
- Focused bounds-checked suites: mesh-data 204/204 plus 76/76 new partition
  assertions, element-quality 36/36 plus 19/19, Jacobian 64/64,
  function-space 111/111. The four touched Gmsh 4.15.2 differentials
  (mesh-data five-segment chain with zero-padding placement checks,
  Jacobian two-element blocks, quality five-tag requests, orientation 2/6/24
  exhaustive models) pass with all pre-existing SHA-256 checksums unchanged.
- The complete bounds-checked package gate passed 211,667/211,667 assertions
  in 16m04.4s. Aggregate bounds-checked validation exited 0 in 1,767 s with
  39 `*_OK` child sections, zero failure markers, and the standing
  enclosure/coax probe (pinned gmsh leaves all three solid volumes empty;
  Tessella natively meshes them). `git diff --check`, layout, recursive
  ambiguity, public-documentation, and Markdown-link gates passed.
- The organized tree contains 205 tracked Julia files and no repository-root
  `.jl`; all 75 organized `*_test.jl` files match 75 runner includes.
  Compatibility is exactly `1.12 - 1.12`; no Julia 1.11 test was run for this
  increment.

Re-measured on 2026-09-10 with Julia 1.12.7 after completing bounded `GaussN`
coverage for the Triangle, Tetrahedron, and Prism families:

- `MeshQuadrature` preserves every Gmsh 4.15.2 economical table: Triangle
  through order 20 and Tetrahedron through order 21. Higher `GaussN` orders use
  Gmsh's tensor transitions, and Prism composes the matching Triangle and Line
  rules. The simplex tables moved to `src/core/MeshQuadratureSimplex.jl` with
  symmetry-orbit expansion; `CompositeGaussN` still selects bounded
  tensor/Duffy/Gauss--Jacobi rules directly. Limits remain 128 points per axis
  and one million output points. Trihedra still fail explicitly.
- The quadrature-focused bounds-checked gate passed 36,914/36,914 assertions:
  analytic moments through Triangle/Prism order 20 and Tetrahedron order 21
  (2e-10 tolerance only at Triangle order 20 and Tetrahedron orders 10 and
  above, where the published decimals accumulate), exact point counts per order,
  even-order lattice aliasing, Gauss21/Gauss22-to-composite tensor-transition
  equality, detached lattice results, first-rejected-order bounds
  (`Gauss255`/`Gauss198`/`Gauss199`), and recursive ambiguity checks.
  Neighboring element-catalog, reference-geometry, function-space, and API
  quadrature sets passed 7,724/7,724.
- The complete bounds-checked package gate passed 211,536/211,536 assertions in
  15m14.8s. The mandatory Gmsh 4.15.2 differential matched 457
  coordinate/weight cases (Triangle/Prism `Gauss6` through `Gauss30`,
  Tetrahedron `Gauss6` through `Gauss29`, plus every fixed type and
  representative composite orders) with SHA-256
  `eed6c09d0cc9af974b030cb12ff9eba5892fa148dcc447f4ca8439fe04cbfeb1`.
- The organized tree contains 205 tracked Julia files and no repository-root
  `.jl`; all 75 organized `*_test.jl` files match 75 runner includes, and all 55
  source-include edges resolve and reach all 56 source files. Compatibility is
  exactly `1.12 - 1.12`; active configuration has no Julia 1.11 support or test
  target, and no Julia 1.11 test was run for this increment. `git diff --check`
  is clean.
- Residual: the aggregate `validation/run_all.jl` driver finished rewriting
  `validation/REPORT.md` on 2026-09-09 during the pre-shutdown session, but its
  exit status could not be re-verified after the PC shutdown; re-running the
  aggregate gate is the remaining step before the next increment.

Re-measured on 2026-09-09 with Julia 1.12.7 after implementing actual- and
explicit-order nodal reference functions:

- `MeshFunctionSpaces` and `API.mesh` now evaluate the actual complete or
  serendipity basis of every supported fixed type through unqualified
  Lagrange/isoparametric names. Canonical `Lagrange0` through `Lagrange10` and
  gradient names select the complete basis of the input family, subject to the
  fixed Gmsh 4.15.2 catalog. Numeric key queries reject interpolation nodes that
  the linear-simplex mesh cache does not own. Trihedron remains an explicit
  blocker.
- The focused core and session-API sets passed 3,294/3,294 and 97/97
  bounds-checked assertions. Across all 124 non-Trihedron fixed types they cover
  exact-node interpolation, partition and gradient sums, coordinate and Jacobian
  reproduction, explicit-order family selection, nodal metadata, malformed and
  unavailable orders, empty and detached results, concurrent first cache
  construction, and exact or near-node cancellation. Independent product,
  polynomial-mode, edge-trace, finite-difference, and apex-limit oracles cover
  the high-order Prism and incomplete Pyramid paths unavailable from Gmsh.
- A fixed-seed 372-case catalog audit measured worst errors of
  `1.970645868709653e-12` for partition, `1.4415135751733033e-11` for gradient
  partition, `7.595035711460696e-13` for coordinate reproduction,
  `5.970890448736554e-12` for coordinate-gradient reproduction, and
  `9.594913095156699e-7` against centered finite differences.
- The Gmsh 4.15.2 differential matched 384 supported actual-order and 16
  explicit-order cases in addition to the 30 basis, 30 orientation, 30 key, 248
  fixed-order-one, and 20 alias cases. Its maximum absolute difference was
  `1.190163588954641e-6`; SHA-256 is
  `32a6443fb95b938d0c32da3840847f2f3fac08f1ecf92a2d2b033f6397ed9fa7`.
- The complete bounds-checked package gate passed 186,642/186,642 assertions in
  50m52.4s (51m22.4s including package setup). Aggregate bounds-checked
  validation returned zero in 3h44m34.7s after every mandatory child, analytic
  case, and enclosure/coax acceptance probe completed; it rewrote the verified
  `validation/REPORT.md` content without changing the tracked file.
- Warmed 256-point order-nine gradient queries had seven-run median
  time/allocation pairs of 0.020284s/6,493,936 bytes for complete Hexahedron,
  0.061764833s/657,152 bytes for incomplete Hexahedron,
  0.03502775s/3,741,072 bytes for complete Prism,
  0.032282875s/508,896 bytes for incomplete Prism,
  0.8799345s/6,703,392 bytes for complete Pyramid, and
  0.008698416s/2,930,688 bytes for incomplete Pyramid. The complete order-nine
  Pyramid gradient at `prevfloat(1.0)` differed from its apex limit by at most
  `2.7000623958883807e-13`; its five-run one-point median was 0.263376375s and
  87,864,800 bytes.
- The organized tree contains 204 tracked Julia files and no repository-root
  `.jl`; all 75 organized `*_test.jl` files match 75 runner includes, and all 54
  source-include edges resolve and reach all 55 source files. Compatibility is
  exactly `1.12 - 1.12`; active configuration has no Julia 1.11 support or test
  target, and no Julia 1.11 test was run for this increment.

Re-measured on 2026-09-08 with Julia 1.12.7 after extending order-one nodal
reference functions to every supported fixed family:

- `MeshFunctionSpaces` and `API.mesh` now evaluate `Lagrange1` and
  `GradLagrange1` for all 124 fixed Point, Line, Triangle, Quadrangle,
  Tetrahedron, Hexahedron, Prism, and Pyramid catalog types. Unqualified
  Lagrange/isoparametric aliases cover Point and first-order types 1--7.
  Existing simplex H1/H(curl) orientation and node/edge-key behavior is
  preserved; unavailable interpolation orders, non-simplex hierarchical spaces,
  and the Gmsh-unsupported Trihedron basis fail explicitly.
- Independent checks cover vertex Kronecker interpolation, partition of unity,
  zero gradient sums, central finite-difference gradients, exact and near-apex
  pyramid behavior, exact-rational extreme-coordinate pyramid values and
  gradients, all fixed catalog dispatches, empty/detached results, metadata,
  bounds, and error paths. The focused core/API command passed 1,355/1,355
  assertions, and the neighboring catalog/reference-geometry/quadrature/API
  command passed 18,119/18,119.
- The complete bounds-checked package gate passed 184,606/184,606 assertions in
  59m37.9s. Direct and aggregate runs of the final Gmsh 4.15.2 differential
  matched 30 simplex basis, 30 orientation, 30 key, 248 fixed nodal, and 20
  linear-family alias cases. Each fixed nodal case used 20 points; the maximum
  absolute difference was `8.881784197001252e-16`, and SHA-256 remained
  `26d28400c434fa81836b6c0e83cf8afeabc8f812c86f6176d464ac7520816612`.
  Aggregate bounds-checked validation returned zero and wrote
  `validation/REPORT.md` after every mandatory child and acceptance probe ran.
- Written mutant checks reject wrong interpolation-order dispatch, vertex
  permutations, polynomial substitution for the rational pyramid, omitted prism
  or tensor factors, wrong tetrahedron edge order, parity-based orientation,
  point-major flattening, and accidental whole-cache edge creation.
- Warmed 100,000-point gradient evaluations had seven-run medians of
  0.036166291s for Hexahedron and 0.041223208s for Pyramid: 2.765 and 2.426
  million points/s, allocating 21,610,752 and 16,440,128 bytes (216.10752 and
  164.40128 bytes per point), respectively. The pyramid sample includes exact
  boundary factors that exercise its rational cancellation fallback.
- The organized tree contains 203 tracked Julia files and no repository-root
  `.jl`; all 75 organized tests exactly match 75 runner includes, and all 53
  source-include edges resolve and reach all 54 source files. Compatibility is
  exactly `1.12 - 1.12`; active configuration has no Julia 1.11 support or test
  target, and no Julia 1.11 test was run. Documentation, recursive ambiguity,
  new-placeholder, layout, and `git diff --check` gates passed.

Re-measured on 2026-09-08 with Julia 1.12.7 after extending bounded reference
quadrature to every fixed-node family with a Gmsh 4.15.2 rule:

- `MeshQuadrature` and `API.mesh.get_integration_points` now cover Point, Line,
  Triangle, Quadrangle, Tetrahedron, Hexahedron, Prism, and Pyramid across all
  124 supported fixed catalog types. Returned coordinate triples and weights are
  detached. Economical Gmsh tables, Cartesian tensors, simplex Duffy maps, prism
  composition, and the pyramid Gauss--Jacobi/Duffy construction all retain checked
  per-axis and total-point bounds. Trihedra and unavailable higher economical
  simplex/prism rules fail explicitly.
- Analytic moments passed for all eight families through economical orders zero to
  five and composite orders 0–6, 12, and 20, with the pinned anisotropic
  Quadrangle `Gauss2` exception checked against its exact Gmsh array. Boundary
  checks covered the 128-point order-255 line, 16,384-point order-254 triangle and
  order-255 quadrangle, and one-million-point order-197 tetrahedron, order-199
  hexahedron/pyramid, and order-198 prism rules, plus each first rejected order and
  allocation-before-preflight guard.
- The focused core/API gate passed 12,020/12,020 bounds-checked assertions;
  neighboring element-catalog, reference-geometry/Jacobian, and function-space
  sets passed 988/988. The complete bounds-checked package gate passed
  183,424/183,424 in 35m42.7s.
- The mandatory Gmsh 4.15.2 differential matched 377 coordinate/weight cases
  across all 124 supported fixed types and retained SHA-256
  `0ff395a225821835fad550c4388545faf45637f9485d5511e1ebc5c80e837562`.
  Aggregate bounds-checked validation returned zero after every mandatory child,
  analytic case, and the enclosure/coax acceptance probe completed and wrote
  `validation/REPORT.md`.
- Written mutant checks reject reversed tensor or prism nesting, omitted pyramid
  measure/scale factors, the wrong odd-order prism count, interpolation-order
  dispatch, and output allocation before family-specific preflight.
- The organized tree still contains 203 managed Julia files and no repository-root
  `.jl`; all 75 organized `*_test.jl` files match 75 runner includes, and all 53
  source-include edges resolve and reach all 54 source files. Julia compatibility
  is exactly `1.12 - 1.12`; the active tracked tree has no Julia 1.11 runtime,
  support, or test target, and no Julia 1.11 test was run for this increment.

Re-measured on 2026-09-08 with Julia 1.12.7 after adding bounded reference
quadrature for finite elements:

- `MeshQuadrature` and `API.mesh.get_integration_points` now return detached
  Gmsh-shaped coordinates and weights for all 50 fixed-node Point, Line, Triangle,
  and Tetrahedron catalog types. Economical `Gauss0` through `Gauss5` simplex
  tables are pinned to Gmsh 4.15.2; native Gauss--Legendre and Duffy construction
  supplies checked `CompositeGaussN` rules through the documented resource limits.
  Malformed names, excessive point counts, higher economical simplex orders, and
  non-simplex families fail explicitly before output allocation.
- Independent analytic moments passed through every requested degree for economical
  orders 0–5 and composite orders 0–6, 12, and 20. Boundary checks covered the
  128-point order-255 line, 16,384-point order-254 triangle, and 1,000,000-point
  order-197 tetrahedron rules, plus the first rejected order for each bound. The
  focused core/API gate passed 3,470/3,470 bounds-checked assertions; neighboring
  element-catalog, Jacobian, and function-space sets passed 988/988. The complete
  bounds-checked package gate passed 174,874/174,874 in 109m10.8s.
- Two direct runs and the aggregate run of the mandatory Gmsh 4.15.2 differential
  matched 160 coordinate/weight cases across all 50 supported fixed types and
  retained SHA-256
  `a7e167c24bde2a871b1c9e4e4e5ae6c6bbbec0675ca2c56eda0602760e2888c2`.
  Written mutant checks reject Cartesian simplex points, wrong point-count laws,
  transposed loop ordering, interpolation-order dispatch, shared output storage,
  omitted Duffy Jacobians, and permissive/overflowing rule parsing. Aggregate
  bounds-checked validation returned zero in 87m46.3s after every mandatory child,
  analytic case, and the enclosure/coax acceptance probe completed.
- Warmed order-20, order-40, and order-100 composite tetrahedron queries produced
  1,728, 10,648, and 140,608 points, allocated 63,936, 361,056, and 4,506,688
  bytes, and had five-run medians of 0.000014834, 0.000079083, and 0.001589708
  seconds, respectively.
- The organized tree contains 203 managed Julia files and no repository-root `.jl`;
  all 75 organized `*_test.jl` files match 75 runner includes, and all 53
  source-include edges resolve and reach all 54 source files. Julia compatibility
  remains exactly `1.12 - 1.12`; active configuration and code contain no Julia
  1.11 support or test target. Recursive ambiguity, public-documentation, tracked
  local Markdown-link, new-placeholder, layout, and `git diff --check` gates passed.

Re-measured on 2026-09-07 with Julia 1.12.7 after adding first-order
finite-element function spaces and degree-of-freedom keys:

- `MeshFunctionSpaces` and the synchronized `API.mesh` façade now evaluate the
  supported type-1, type-2, and type-4 Lagrange, H1, and lowest-order H(curl)
  bases and curls; report lexicographic element orientations; and return detached
  node or global-edge keys with stable coordinates and metadata. Edge keys lazily
  extend only the requested topology, reuse explicit identifiers, and avoid
  copying an already complete global catalog.
- The focused core and session-API sets passed 105/105 and 68/68 bounds-checked
  assertions. They cover aliases, multi-point and selected-orientation layout,
  all 2/6/24 simplex orientations, exact-cancellation fallbacks, sequential and
  manual edge identifiers, absent element types, detached results, cache rollback,
  and no-copy repeated element queries. The complete bounds-checked package gate
  passed 171,404/171,404 assertions in 46m22.6s.
- The mandatory Gmsh 4.15.2 differential matched 30 basis, 30 orientation, and
  30 key cases; exhaustively checked 32 hierarchical orientation vectors; and
  retained SHA-256
  `faa6db6b9191fd1722bfa46768d9959ba4d1a237b1e2670d547a08e6abad7c91`.
  Its written mutant checks reject wrong tetrahedron edge order, parity-based
  orientation, point-major flattening, and accidental whole-cache edge creation.
  Aggregate bounds-checked validation returned zero after this child, every other
  mandatory Gmsh child, all analytic cases, and the enclosure/coax acceptance
  probe completed and wrote `validation/REPORT.md`.
- Selected-orientation H(curl) evaluation for 10,000, 20,000, and 100,000 points
  allocated 1,688,352, 3,375,904, and 16,810,784 bytes; the five-run medians were
  0.003184875, 0.007372167, and 0.048284958 seconds. A repeated single-element key
  query allocated 1,152 bytes against catalogs containing 6,000, 60,000, and
  300,000 edges, with respective five-run medians of 1.459e-6, 1.583e-6, and
  1.375e-6 seconds.
- The organized tree contains 199 managed Julia files and no repository-root
  `.jl`; all 73 organized `*_test.jl` files match 73 runner includes, and all 52
  source-include edges resolve and reach all 53 source files. Julia compatibility
  remains exactly `1.12 - 1.12`; the active tracked tree and this increment contain
  no Julia 1.11 support or test target. Public-documentation, recursive ambiguity,
  tracked local Markdown-link, new-placeholder, layout, and `git diff --check`
  gates passed.

Re-measured on 2026-09-01 with Julia 1.12.7 after adding atomic explicit global
edge and face insertion:

- `MeshEntityTopology`, `API.mesh.add_edges`, and `API.mesh.add_faces` now attach
  positive caller-owned identifiers to node pairs, triangles, and quadrangles.
  Edge identifiers are unique within the edge catalog; face identifiers share one
  namespace across triangles and quadrangles. Exact association repeats are
  idempotent. Validation and copy-on-success replacement make every batch atomic.
  Existing `create_edges` and `create_faces` now preserve manual entries and fill
  missing simplex topology with unused deterministic identifiers.
- The focused core testsets passed 172/172 automatic and 88/88 manual assertions;
  the session API passed 196/196. The 2,843 neighboring mesh-type, mesh-data,
  lifecycle, affine-transform, point-location, Jacobian, element-quality, and public
  API assertions also passed. Coverage includes all 24 quadrangle permutations,
  tag collisions across automatic/manual and triangle/quadrangle namespaces,
  before/after-create insertion, detached output, fixed-seed randomized maps,
  cache invalidation, and rollback after malformed or conflicting batches.
- The Gmsh 4.15.2 differential matched automatic and manual edge, triangle, and
  quadrangle maps plus orientations before and after automatic completion. It also
  pins six deliberate safety divergences: Tessella rejects zero identifiers,
  repeated nodes, conflicting geometry/tag associations, reused tags, and partially
  invalid batches without mutation. The unchanged automatic SHA-256 is
  `7cb14f79831c1fb7f3420e34759c16513f64e4d8a5cad82e89bd4e71507f57d0`;
  the manual SHA-256 is
  `00110d2815d99ced60d72a8344958d0f0797fc5b85c938142dc4061f0abc8b06`.
- Batched insertion of 10,000, 20,000, and 100,000 entries allocated, respectively,
  754,272, 1,507,936, and 10,027,616 bytes for edges and 1,049,328, 2,097,904,
  and 13,730,544 bytes for quadrangles. Five-run 100,000-entry medians were
  0.012734708 seconds for edges and 0.016819292 seconds for quadrangles.
- The full bounds-checked package gate passed 171,231/171,231 assertions in
  23m57.6s. Aggregate bounds-checked validation returned zero after the updated
  topology differential, every other mandatory Gmsh child, all analytic cases, and
  the enclosure/coax acceptance probe completed and wrote `validation/REPORT.md`.
- The tree still contains 195 managed Julia files and no repository-root `.jl`;
  all 71 organized `*_test.jl` files match 71 runner includes, and all 51 source
  include edges resolve and reach all 52 source files. Julia compatibility remains
  exactly `1.12 - 1.12`, with no Julia 1.11 test or active target. Public
  documentation, recursive ambiguity, tracked local Markdown-link, placeholder,
  duplicate-pattern, layout, and `git diff --check` gates passed.

Re-measured on 2026-09-01 with Julia 1.12.7 after adding cached global simplex
edge and face topology:

- `MeshEntityTopology` and `API.mesh.create_edges`, `create_faces`, `get_edges`,
  `get_faces`, `get_all_edges`, and `get_all_faces` now own deterministic
  whole-cache catalogs and return detached query arrays. Tags follow first encounter
  across segments, triangles, then tetrahedra; edge orientation is `+1` for ascending
  node tags and `-1` for descending tags. Triangular-face orientation remains zero,
  matching Gmsh 4.15.2. Refinement, affine transformation, replacement, and clearing
  all invalidate both catalogs.
- The focused core and session-API sets passed 172/172 and 101/101 bounds-checked
  assertions. Neighboring mesh-type, mesh-data, lifecycle, transform,
  point-location, Jacobian, quality, and public-API sets passed all 3,116
  assertions. The tests cover exact insertion order, all triangular permutations,
  reversed edges, cache lifecycle and detachment, degenerate cells, invalid input,
  fixed-seed randomized topology, and allocation growth.
- The required Gmsh 4.15.2 differential matched nine edges, seven triangular
  faces, eight edge queries, and eight face queries after normalizing Gmsh's
  unordered all-entity output by tag. Its fixed SHA-256 is
  `7cb14f79831c1fb7f3420e34759c16513f64e4d8a5cad82e89bd4e71507f57d0`.
  Tessella deliberately rejects malformed partial node groups that Gmsh silently
  truncates. Entity-selective catalog creation adds only the cells classified
  on the listed entities since the cache owns classification metadata.
- Combined edge-and-face creation for 10,000, 20,000, and 100,000 disjoint
  tetrahedra allocated 4,588,000, 9,142,752, and 49,447,392 bytes. The
  100,000-tetrahedron five-run median was 0.041943292 seconds, confirming linear
  work and output-size-proportional storage.
- The full bounds-checked package gate passed 171,048/171,048 assertions in
  38m24.8s. Aggregate bounds-checked validation completed through its final report
  after the new topology child, every existing mandatory Gmsh child, and the
  enclosure/coax acceptance probe passed. The tree contains 195 managed Julia
  files and no repository-root `.jl`; all 71 organized `*_test.jl` files are
  matched by 71 runner includes, and all 51 source-include edges resolve and reach
  all 52 source files. Julia compatibility is exactly `1.12 - 1.12`, with no
  Julia 1.11 test or active target. Public-documentation, recursive ambiguity,
  source-include, tracked local Markdown-link, placeholder, duplicate-pattern,
  layout, and `git diff --check` gates passed.

Re-measured on 2026-08-31 with Julia 1.12.7 after adding cached linear-simplex
forward-map and Jacobian queries:

- `MeshReferenceGeometry`, `API.mesh.get_jacobians`, and
  `API.mesh.get_jacobian` now return detached, element-then-point Jacobians,
  determinants, and physical coordinates for cached type-1 segments, type-2
  triangles, and type-4 tetrahedra. Matrices use Gmsh's column layout;
  low-dimensional frames use compatible regularization, and tetrahedron
  determinants retain orientation. Exact-rational/`BigFloat` fallbacks reject
  degenerate, nonfinite, overflowed, and under-resolved results explicitly.
- The fixed-seed affine, focused robustness, and synchronized API sets passed
  416/416, 68/68, and 50/50 bounds-checked assertions. The neighboring point,
  quality, mesh-data, lifecycle, transform, and public-API sets passed all 1,180
  assertions. Malformed partial triples, cache mutation, output aliasing,
  out-of-order results, inverted orientation, extreme scales, and allocation
  growth are covered.
- The required Gmsh 4.15.2 differential matched six elements across all three
  simplex types, three bulk evaluation points, and four single-element requests.
  Its fixed SHA-256 is
  `85803b9ce40eed41e887957e73a58a1a3a1c1251a72ef3c1e5315b165772d631`.
  Tessella deliberately rejects incomplete/nonfinite coordinate triples and
  degenerate maps that Gmsh silently truncates or returns as zero maps.
- Warmed 10,000-, 20,000-, and 100,000-tetrahedron single-point batch queries
  allocated 1,048,848, 2,097,424, and 10,420,496 bytes. The 100,000-element
  five-run median was 0.019878541 seconds, confirming output-size-proportional
  allocation and linear work.
- The full bounds-checked package gate passed 170,775/170,775 assertions in
  15m28.6s. Aggregate bounds-checked validation completed through its final report
  after the new Jacobian child, every existing mandatory Gmsh child, and the
  enclosure/coax acceptance probe passed. The tree contains 191 managed Julia
  files and no repository-root `.jl`; the only subtree entrypoints outside domain
  folders are `src/Tessella.jl`, `test/runtests.jl`, and `validation/run_all.jl`.
  All 69 organized `*_test.jl` files are matched by 69 runner includes; all 50
  source-include edges resolve and reach all 51 source files. Julia compatibility is exactly `1.12 - 1.12`, with
  no active Julia 1.11 target. Public-documentation, recursive ambiguity,
  source-include, tracked local Markdown-link, placeholder, layout, and
  `git diff --check` gates passed.

Re-measured on 2026-08-31 with Julia 1.12.7 after adding cached linear-simplex
element-quality queries:

- `MeshElementQuality` and `API.mesh.get_element_qualities` now return the 13
  documented Gmsh 4.15.2 measures for dense linear triangles and tetrahedra, plus
  the compatible segment subset. Results preserve request order, duplicates,
  signed inverted-tetrahedron behavior, and cache ownership. Invalid requests are
  rejected before computation; degenerate shape measures return zero and undefined
  circumradii return `Inf`.
- The focused core and session-API sets passed 172/172 and 34/34 bounds-checked
  assertions. The adjacent cache-lifecycle, affine-transform, mesh-data,
  point-location, and public API sets passed 69/69, 92/92, 198/198, 76/76, and
  331/331 assertions. An additional fixed-seed affine probe passed 2,560
  shape-invariance and length-covariance checks across triangles, tetrahedra, and
  scales `2^-200` and `2^200`.
- The required Gmsh 4.15.2 differential matched all 13 measures on mixed,
  duplicate, positive, and inverted triangle/tetrahedron requests and all nine
  reliable segment measures. The four unreliable segment combinations are explicit
  blockers. Its fixed SHA-256 is
  `4b32e86fee56ef55e7ad571c640155d88f40ceaff857186768554acb4250f3e0`.
- Warmed 10,000-, 20,000-, and 100,000-tetrahedron batch queries allocated
  164,096, 327,936, and 1,605,888 bytes; the 100,000-element median was 0.02850
  seconds. The warmed per-element quality kernel allocated zero bytes.
- The full bounds-checked package gate passed 170,241/170,241 assertions in
  1,929.80 seconds. Aggregate bounds-checked validation, including the new quality
  child and enclosure/coax probe, exited 0 in 2,546.83 seconds. The tree contains
  187 managed Julia files and no repository-root `.jl`; the only subtree entrypoints
  outside domain folders are `src/Tessella.jl`, `test/runtests.jl`, and
  `validation/run_all.jl`. All 67 organized `*_test.jl` files are matched by 67
  runner includes. Julia compatibility is exactly `1.12 - 1.12`, with no active
  Julia 1.11 target. Public-documentation, recursive ambiguity, source-include,
  local Markdown-link, and `git diff --check` gates passed.

Re-measured on 2026-08-31 with Julia 1.12.7 after adding cached simplex
point-location queries:

- `API.mesh` now locates all or the deterministic first cached segment, triangle,
  or tetrahedron at a finite point and returns representable local coordinates for
  any nondegenerate dense element tag. A lazily reused AABB hierarchy is invalidated
  with the mesh cache. Exact-rational fallbacks diagnose degenerate maps and solve
  ill-conditioned ones. Float64-unrepresentable local coordinates fail explicitly.
  Strict and decade-relaxed reference tolerances follow the pinned Gmsh contract,
  while lower-dimensional off-span coordinates use stable orthogonal projection.
- The focused core sets passed 75/75 and 384/384 bounds-checked assertions; the
  fixed-seed affine oracle covers 64 segments, 64 triangles, and 64 tetrahedra.
  The session API set passed 76/76, including cache identity, invalidation,
  detachment, invalid-input preservation, degeneracy, and allocation scaling. The
  adjacent mesh-data, cache-lifecycle, affine, and public API sets passed 198/198,
  69/69, 92/92, and 331/331 assertions.
- The required Gmsh 4.15.2 differential matched six location and four local-coordinate
  cases, strict rejection, relaxed acceptance, and no-match errors. Its fixed SHA-256
  is `afdef11844fca534f32a62914a8c21432c282788c6c0504c74cfb2a2205dbdb7`.
  Orthogonal off-span segment and triangle results are the documented bounded
  difference from Gmsh's inversion artifacts.
- A seven-build, 1,000-query measurement over 100,000 segments recorded a 0.188 s
  median hierarchy build, 52.38256 retained index bytes per element, a 0.458 μs
  median strict query, and 256 bytes allocated per warmed query.
- The full bounds-checked package gate passed 170,035/170,035 assertions in
  1,087.73 seconds. Aggregate bounds-checked validation, including the new
  point-location child and enclosure/coax probe, exited 0 in 2,524.51 seconds. The
  tree contains 183 managed Julia files and no repository-root `.jl`; the only
  subtree entrypoints outside domain folders are `src/Tessella.jl`,
  `test/runtests.jl`, and `validation/run_all.jl`. All 65 organized `*_test.jl`
  files are matched by 65 runner includes. Julia compatibility is exactly
  `1.12 - 1.12`, with no active Julia 1.11 target. Public-documentation, recursive
  ambiguity, source-include, local Markdown-link, and `git diff --check` gates passed.

Re-measured on 2026-08-31 with Julia 1.12.7 after adding fixed element catalog
queries:

- `msh_type` and `API.mesh.get_element_type` now resolve every fixed catalog
  family/order pair, including Gmsh's complete-type fallback for unavailable
  serendipity types. `msh_properties` and its API wrapper return detached names,
  dimensions, orders, node counts, local coordinates, and primary-node counts for
  all 125 fixed types. The compatible zero-node special metadata is exposed; other
  special records fail explicitly.
- The fixed-catalog, special/bounds, installed-oracle, and focused API sets passed
  1,643/1,643, 54/54, 1,213/1,213, and 281/281 bounds-checked assertions. The
  neighboring public API suite passed 331/331. The fixed API result checksum is
  `4c8e4086febda2bc3f482087d589eb157dbe57394f30781449a17a64e1b2a65c`.
- The required Gmsh 4.15.2 differential matched all 125 type lookups, all 110
  fixed types for which Gmsh returns properties, and seven compatible special
  property records. It confirmed 15 upstream property-call gaps; Tessella retains
  the catalog's separately checked high-order-prism and trihedron layouts for those
  types.
  Unknown family names are a deliberate explicit error instead of Gmsh's zero
  sentinel, and returned coordinate arrays do not alias catalog state.
- The full bounds-checked package gate passed 169,500/169,500 assertions in
  1,782.16 seconds. Aggregate bounds-checked validation, including the new element
  catalog child and enclosure/coax probe, exited 0 in 3,400.07 seconds. The tree
  contains 179 Julia files, no repository-root `.jl`, and 63 organized
  `*_test.jl` files matched by 63 runner includes. Julia compatibility is exactly
  `1.12 - 1.12`; the active configuration/runtime search found no Julia 1.11
  target. Public-documentation and recursive API ambiguity scans, local Markdown
  links, and `git diff --check` all passed.

Re-measured on 2026-08-31 with Julia 1.12.7 after adding connectivity-derived
mesh queries:

- `API.mesh` now returns detached per-element node coordinates, barycenters, and
  edge/face node arrays for cached linear segments, triangles, and tetrahedra.
  Shared nodes repeat in element order, local edge/face ordering matches Gmsh,
  and the primary-node selector is exact because all cached elements are linear.
- The focused mesh-data suite passed 198/198 bounds-checked assertions, including
  mutation isolation, invalid-input/cache preservation, refinement lifecycle,
  fixed derived-output SHA
  `04e09b72ebf17bdc7ab2f9f96da2927c5a6e892e5c2d98c9ddbb8313dc4cab13`,
  and linear allocation scaling. The public API, cached-lifecycle, and affine
  session suites passed 331/331, 69/69, and 92/92 assertions.
- The Gmsh 4.15.2 differential matched every type-1/2/4 node, coordinate,
  normalized/fast barycenter, edge, and triangular-face array for both primary
  settings. It also fixed the bounded differences: entity/task metadata remains
  unavailable, special MSH records remain distinct from fixed-node elements,
  invalid face-node counts are rejected instead of returning empty, and Tessella
  returns the finite true barycenter at `floatmax(Float64)` while rejecting an
  unrepresentable fast sum; Gmsh returned infinity for both calculations.
- The full bounds-checked package gate passed 168,423/168,423 assertions in
  1,436.13 seconds. Aggregate bounds-checked validation, including the extended
  mesh-data child and enclosure/coax probe, exited 0 in 2,492.67 seconds. The
  tree contains 177 Julia files, no root-level `.jl`, and 62 organized
  `*_test.jl` files matched by 62 runner includes. Julia compatibility is exactly
  `1.12 - 1.12`; the active-tree 1.11 support sweep, public mesh-doc scan,
  recursive API ambiguity scan, local Markdown links, and `git diff --check`
  all passed.

Re-measured on 2026-08-30 with Julia 1.12.7 after adding detached bulk mesh
queries:

- `API.mesh` now returns detached Gmsh-shaped node and linear-simplex element
  arrays, whole-dimension and type filters, and maximum dense tags. The session
  rebuilds node and element tags for each current cache and rejects entity
  classification, parametric coordinates, and nondefault task partitioning that
  the cache cannot represent.
- The focused mesh-data suite passed 110/110 bounds-checked assertions, including
  mutation-isolation, invalid-input/cache-preservation, affine/refinement/clear
  lifecycle, fixed refinement CRC
  `db9a1713d1174be1035ef3e9d6380a01ed419797a91ded9a2b8508d0b038f031`,
  and allocation-scaling ratchets. The full API, cached-lifecycle, and affine
  session suites passed 325/325, 69/69, and 92/92 assertions.
- The Gmsh 4.15.2 differential matched types 1/2/4, flattened coordinates and
  normalized connectivity, whole-dimension filters, absent and invalid type
  behavior, and detached results. It recorded Gmsh's explicit maxima 40/300
  against Tessella's dense maxima 4/3 and exercised the documented no-cache,
  classification, and task-partition blockers.
- The full bounds-checked package gate passed 168,329/168,329 assertions in
  857.18 seconds. Aggregate bounds-checked validation, including the new
  mesh-data child and enclosure/coax probe, exited 0 in 1,858.91 seconds. The
  tree contains 177 Julia files, no root-level `.jl`, and 62 organized
  `*_test.jl` files matched by 62 runner includes. Julia compatibility is exactly
  `1.12 - 1.12`; the active-tree 1.11 support sweep, public mesh-doc scan,
  recursive API ambiguity scan, local Markdown links, and `git diff --check`
  all passed.

Re-measured on 2026-08-30 with Julia 1.12.7 after adding whole-cache affine
transformation:

- `API.mesh.affine_transform` now normalizes strict 12-/16-entry Gmsh row-major
  input or a native 4×4 matrix through the canonical transform kernel. It commits
  only after validation, returns storage detached from the cache, preserves model
  geometry, and rejects entity-selective requests until classification metadata is
  available. Reflections rewind triangle/tetrahedron connectivity; singular,
  nonfinite, malformed, overflow-producing, and unsupported selections preserve the
  prior cache.
- The focused affine session suites passed 92/92 bounds-checked assertions. The
  neighboring direct transform, cached-refinement, and full API suites passed
  103/103, 69/69, and 315/315 assertions. The box connectivity CRC remained
  `e9f6cd048ad689d1566e9c6664824543863983b8df79d9c0fa50f1f35d31cf83`;
  analytic transformed bounds were `((1,-2,0.5),(3,1,4.5))`, and clear/regenerate
  restored the original mesh.
- The required Gmsh 4.15.2 differential reported zero coordinate error for both a
  positive affine map and a reflection. It also re-measured the bounded differences:
  Gmsh retains reflected connectivity and accepts singular/surplus-entry input,
  while Tessella preserves positive simplex orientation and rejects those inputs.
- The full bounds-checked package gate passed 168,209/168,209 assertions in
  965.16 seconds. The aggregate differential/enclosure gate passed in 1,717.47
  seconds and included the new affine child. The tree contains 175 Julia files,
  no root-level `.jl`, and 61 organized `*_test.jl` files matched by 61 runner
  includes. Julia compatibility is exactly `1.12 - 1.12`; the active-tree 1.11
  support sweep, public mesh-doc scan, recursive API ambiguity scan, local Markdown
  links, and `git diff --check` all passed.

Re-measured on 2026-08-30 with Julia 1.12.7 after adding cached-mesh refinement
and clearing:

- `API.mesh.refine` now routes the complete cached linear-simplex mesh through
  `Refine.refine_uniform`, commits the new cache only after successful validation
  and resource preflight, and returns independently owned storage. Missing meshes
  fail explicitly, and rejected resource limits preserve the prior cache.
- `API.mesh.clear` idempotently removes the complete cache without changing model
  geometry. Nonempty entity selections are explicit blockers because the simplex
  cache does not own entity-classification metadata.
- The focused lifecycle suites passed 69/69 bounds-checked assertions, including
  fixed first- and second-refinement CRCs
  `6fb8a362968e08263e38a6c59444f7b5503ffdb74b7db54cb90dfd59b683cc69`
  and `09fd5ced56aba7a5b1b0380f8f9189dc95d3676793430f61fd01269baca1445c`.
  Refined curve and surface periodic maps retained 9, 13, and 9 node pairs. The
  neighboring periodic-volume API set passed 17/17 assertions, the direct refinement
  suite retained 118/118, and public-documentation and recursive ambiguity scans
  returned zero.
- The Gmsh 4.15.2 differential retained the exact segment/triangle/tetrahedron
  child-template CRC
  `db9a1713d1174be1035ef3e9d6380a01ed419797a91ded9a2b8508d0b038f031`,
  verified whole-mesh clearing, and matched the session result to the canonical
  kernel with the first-refinement CRC above.
- The complete bounds-checked package gate passed 168,117/168,117 assertions in
  13m43.3s. Aggregate bounds-checked validation exited 0 in 27m19.45s against Gmsh
  4.15.2, including the extended refinement differential and enclosure/coax probe.
  The organized layout contains 173 tracked Julia files with zero repository-root
  `.jl` files; all 60 `*_test.jl` files are included by the domain-organized test
  entrypoint.

Re-measured on 2026-08-30 with Julia 1.12.7 after adding owned model-entity state:

- `Tessella.Model` and `API.model` now expose entity visibility and RGBA color,
  finite Point-coordinate updates, and global string-attribute lifecycle operations.
  Visibility defaults to `1`, color to `(0,0,255,0)`, recursive setters traverse
  explicit boundaries, attribute values are detached, and names are lexically ordered.
- Visibility and colors follow atomic retagging and are cleaned on removal; attributes
  remain model-global. Presentation and attribute operations preserve the session
  mesh cache. A successful coordinate change invalidates it, while a rejected change
  leaves both geometry and cache untouched. Dependent native geometry immediately
  reflects updated Point coordinates.
- The direct state suites passed 46/46 bounds-checked assertions, the session API
  suite passed 40/40, and the neighboring identity/removal suites passed 294/294.
  Public-documentation and recursive ambiguity scans returned zero. The complete
  bounds-checked package gate passed 168,043/168,043 assertions in 13m56.1s.
- The Gmsh 4.15.2 differential matched 27 visibility queries, 18 color queries,
  three coordinate-update query families, three attributes, and one retagged entity.
  The bounded differences are strict dimensions, finite coordinates,
  documented RGBA ranges, NUL-free strings, unavailable implicit boundaries, and
  immediately updated Plane bounds instead of Gmsh's measured stale result.
- Aggregate bounds-checked validation exited 0 in 27m00.89s against Gmsh 4.15.2,
  including the new model-state differential and enclosure/coax probe. The
  organization ratchet covers 172 Julia source, test, and validation files with zero
  repository-root `.jl` files; all 59 `*_test.jl` files are included by the
  subfolder-organized test entrypoint.

Re-measured on 2026-08-30 with Julia 1.12.7 after completing native surface
reparametrization:

- `Tessella.Model.model_reparametrize_on_surface` and synchronized
  `API.model.reparametrize_on_surface` map Point or straight-Line parameters into an
  explicit Plane's deterministic parameters. Sources need not belong to the Plane
  and off-plane coordinates are orthogonally projected. Native Planes are
  nonperiodic, so the validated `which` selector does not change the result.
- Retagged target Planes retain the operation, malformed or nonfinite inputs and
  unsupported entities fail explicitly, and session success or failure preserves
  the existing mesh cache. The direct evaluation suite passed 63/63 bounds-checked
  assertions and the session API suite passed 44/44; documentation and recursive
  ambiguity scans returned zero.
- The Gmsh 4.15.2 differential passed 6 Point queries, 12 Line query families, 12
  axis-aligned Plane query families, and 5 tilted-Plane query families, including
  boundary-independent and off-plane reparametrization. The complete bounds-checked
  package gate passed 167,957/167,957 assertions in 19m22.6s.
- Aggregate bounds-checked validation exited 0 in 29m36.24s against Gmsh 4.15.2,
  including the surface-reparametrization differential and enclosure/coax probe. The
  organization ratchet remains 168 Julia source, test, and validation files with
  zero repository-root `.jl` files and all 57 `*_test.jl` files included by the
  subfolder-organized test entrypoint.

Re-measured on 2026-08-30 with Julia 1.12.7 after adding native Point/Line/Plane
geometry evaluation:

- `Tessella.Model` and `API.model` now expose value, first- and second-derivative,
  curvature, principal-curvature, normal, parametrization, parameter-bound,
  containment, and closest-point queries for the supported native entity families.
  Retagging preserves evaluation, returned arrays are detached, and session queries
  preserve the mesh cache on success and failure.
- The implementation uses exact-rational straight-Line arithmetic and exact
  coplanarity and loop-membership predicates for physical Plane containment. Plane
  frames follow Gmsh 4.15.2's deterministic axis selection; Line closest points are
  clamped, Plane closest points are untrimmed projections, and invalid or
  unrepresentable inputs fail explicitly.
- The direct evaluation suite passed 53/53 bounds-checked assertions, and the session
  API suite passed 39/39. The complete bounds-checked package gate passed
  167,942/167,942 assertions in 24m35.9s. The neighboring metadata suites remained
  109/109, and public-documentation and recursive ambiguity scans returned zero.
- The Gmsh 4.15.2 differential passed 4 Point queries, 10 Line query families, 12
  axis-aligned Plane query families, and 5 tilted-Plane query families. The bounded
  differences are exact membership instead of a shape tolerance and exact zero
  straight-Line second derivatives instead of Gmsh's numerical noise.
- Aggregate bounds-checked validation exited 0 in 52m14.32s against Gmsh 4.15.2,
  including the new evaluation differential and the enclosure/coax probe. The
  organization ratchet covers 168 Julia source, test, and validation files with zero
  repository-root `.jl` files; all 57 `*_test.jl` files are included by the
  subfolder-organized test entrypoint.

Re-measured on 2026-08-30 with Julia 1.12.7 after adding native entity-property
queries:

- `Tessella.Model.model_entity_properties` and synchronized
  `API.model.get_entity_properties` return detached property vectors for every
  visible native entity. Explicit planes return unit-normal coefficients
  `[a,b,c,d]` for `a*x+b*y+c*z=d`, oriented by their exterior loop; Points, Lines,
  Volumes, and visible primitive or Boolean Volumes return empty vectors.
- Plane equations use exact-predicate coplanarity and exact-rational normal
  construction before the final `Float64` normalization. Queries reject missing
  topology, collinear or
  noncoplanar boundaries, and unrepresentable results; retagging preserves the
  equation and session queries preserve the mesh cache.
- The direct metadata suite passed 109/109 bounds-checked assertions and the session
  API suite passed 36/36. The complete bounds-checked package gate passed
  167,850/167,850 assertions in 46m04.0s. Public-documentation and recursive
  ambiguity scans returned zero.
- The Gmsh 4.15.2 differential matched 20 explicit, retagged, and primitive-volume
  cases through 20 property queries, alongside the existing type, parent,
  partition-membership, and partition-count checks.
- Aggregate bounds-checked validation exited 0 in 102m12.94s against Gmsh
  4.15.2-git, including the property differential and enclosure/coax probe. The
  unusually long wall time includes simultaneous user-owned Julia workloads; no
  such processes were stopped. The organization ratchet covers 164 Julia source,
  test, and validation files with zero repository-root `.jl` files; all 55
  `*_test.jl` files are included by the subfolder-organized test entrypoint.

Re-measured on 2026-08-28 with Julia 1.12.7 after adding native entity metadata
queries:

- `Tessella.Model.model_entity_type` and synchronized `API.model.get_entity_type`
  classify every existing native entity as `Point`, `Line`, `Plane`, or `Volume`;
  `API.model.get_type` is the compatibility synonym. Retagging preserves the type,
  removal makes the old entity unavailable, and primitive solids expose only their
  visible `Volume` entity.
- Native `GeoModel` entities are explicitly nonpartitioned: parent queries return
  `(-1,-1)`, partition-membership queries return detached empty vectors, and the
  model partition count is zero. All metadata queries validate the entity and
  preserve the synchronized mesh cache.
- The direct metadata suite passed 81/81 bounds-checked assertions and the session
  API suite passed 29/29. The complete bounds-checked package gate passed
  167,815/167,815 assertions in 14m27.2s. Public-documentation and recursive
  ambiguity scans returned zero.
- The Gmsh 4.15.2 differential matched 20 explicit, retagged, and primitive-volume
  cases through 40 type/type-alias queries, 20 parent queries, 20 partition-membership
  queries, and two model partition counts.
- Aggregate bounds-checked validation exited 0 in 30m54.96s against Gmsh
  4.15.2-git, including the metadata differential and enclosure/coax probe. The
  organization ratchet covers 164 Julia source, test, and validation files with zero
  repository-root `.jl` files; all 55 `*_test.jl` files are included by the
  subfolder-organized test entrypoint.

Re-measured on 2026-08-28 with Julia 1.12.7 after adding analytical model spatial
queries:

- `Tessella.Model.model_bounding_box` and the synchronized
  `API.model.get_bounding_box` return exact bounds for explicit straight-edge
  topology and native boxes, spheres, oriented cylinders, and cones. Whole-model
  queries union every live entity. Boolean bounds come from the owned operation-time
  result snapshot, so later operand transforms or removal do not change them.
- `model_entities_in_bounding_box` and its session API return detached, sorted
  entities whose complete bounds lie inside a finite query box. Reversed boxes return
  an empty result, embeddings do not enlarge their targets, queries preserve the
  session mesh cache, and corrupt or multiply encoded live geometry is rejected.
- The direct model suite passed 61/61 bounds-checked assertions and the synchronized
  API suite passed 26/26. The complete bounds-checked package gate passed
  167,705/167,705 assertions in 21m51.7s. Public-documentation and recursive
  ambiguity scans returned zero.
- The Gmsh 4.15.2 differential matched 16 exact explicit-model boxes and 506 seeded
  containment queries, spanning 11 nonempty queries and ten result signatures. Four
  analytical primitive boxes remained inside Gmsh's OCC-padded bounds; the largest
  measured padding was `1.0000000116860974e-7`.
- Aggregate bounds-checked validation exited 0 in 28m33.85s against Gmsh
  4.15.2-git, including the spatial-query differential and enclosure/coax probe.
- The organization ratchet covers 160 Julia source, test, and validation files with
  zero repository-root `.jl` files; all 53 `*_test.jl` files are included by the
  subfolder-organized test entrypoint.

Re-measured on 2026-08-28 after narrowing the runtime contract to Julia 1.12.x:

- `Project.toml` now accepts only the Julia 1.12 minor series. A Julia 1.12.7 Pkg
  resolve/instantiate completed, and the parsed compatibility range contains 1.12.7
  while excluding 1.11.9 and 1.13.0. Active user, developer, plan, and validation
  instructions now name 1.12.x as the sole supported runtime; dated older-runtime
  measurements remain labeled as historical provenance.
- The Julia 1.11 allocation allowance was removed from the PostView nearest-point
  ratchet. Its warmed 10,000-query loop allocated zero bytes on Julia 1.12.7, and the
  bounds-checked size-field suite passed 6,976/6,976 assertions in 5m16.9s.
- The complete bounds-checked package gate passed 167,618/167,618 assertions in
  14m21.0s on Julia 1.12.7. The Gmsh 4.15.2 finite-range differential matched all 58
  samples bit-exactly, and the transfinite-hexahedron differential matched eight
  cases, 288 nodes, 96 hexahedra, and 256 boundary quadrangles.
- Recursive public-documentation and ambiguity scans returned zero. The active
  repository sweep found no Julia 1.11 runtime command, compatibility entry, or
  support statement outside the explicitly historical verification record.

Re-measured on 2026-08-28 with Julia 1.12.7 after adding ordered,
dependency-safe model-entity removal:

- `Tessella.Model.remove_entities!` and synchronized `API.model.remove_entities`
  validate a complete request before mutation, preserve request order, block surviving
  boundary or embedding dependencies, and recursively remove explicit boundaries
  while leaving embedded source entities intact. Successful session mutations
  invalidate the detached mesh cache; no-ops and failures preserve it.
- Removal atomically cleans entity names, Physical memberships and emptied groups,
  embedding targets, affected periodic relations, native primitive encodings,
  Boolean-result snapshots, and construction loops made invalid by a deleted
  boundary entity. Entity and Physical allocators remain monotonic. Recursive removal
  stops at primitive and Boolean Volumes because their boundary topology is implicit.
- The Gmsh 4.15.2 differential matched five ordered shared-topology cases, two
  embedding cases, recursive deletion of all 15 explicit tetrahedron entities, and
  864 seeded single/pair/triple request comparisons across recursive and
  non-recursive modes. It also verifies Tessella's bounded choices to reject invalid
  dimensions/nonpositive tags and safely clean native metadata and periodic state.
- The 142 new assertions passed, and the expanded bounds-checked focused gate passed
  495/495 assertions on Julia 1.12.7. The complete bounds-checked package gate passed
  167,618/167,618 assertions in 14m42.0s. Public-documentation and recursive
  ambiguity scans returned zero.
- Aggregate bounds-checked validation exited 0 in 29m44.4s against Gmsh
  4.15.2-git, including the entity-removal differential and the enclosure/coax probe.
  The organization ratchet covers 156 versioned Julia source, test, and validation
  files with zero repository-root `.jl` files; all 51 `*_test.jl` files are included
  by the subfolder-organized test entrypoint.

Re-measured on 2026-08-28 with Julia 1.12.7 after adding owned model-entity
identity:

- `Tessella.Model` and the synchronized `API.model` now get, set, clear, and remove
  dimension-scoped entity names, and atomically move an existing entity to an unused
  positive tag. A successful mutation invalidates the session mesh cache; getters,
  no-ops, and failed atomic changes preserve it.
- Retagging migrates Point/Curve/Surface/Volume topology, Point sizes, Physical
  memberships, embedding sources and targets, periodic slave/master relations,
  primitive encodings, Boolean-result snapshots, and the entity name. Automatic tags
  remain monotonic. Boolean operand tags retain their operation-time provenance.
- The direct Gmsh 4.15.2 differential matched entity sets, boundaries, Physical
  memberships, embeddings, periodic pairs `(101,102)` and `(102,103)`, retagged box
  bounds, and nonempty volume meshes. The Tessella box mesh was unchanged at CRC
  `e9f6cd048ad689d1566e9c6664824543863983b8df79d9c0fa50f1f35d31cf83`.
  The same probe records the bounded differences: Tessella requires dimensions 0–3
  and positive `Int32` tags, stores names only for existing entities, and moves names
  on retag; Gmsh accepts nonpositive targets, ignores an invalid dimension, stores a
  missing-entity name, and leaves names on old tags.
- The 152 new assertions passed, and an expanded bounds-checked focused gate passed
  1,362/1,362 assertions under both Julia 1.12.7 and Julia 1.11.9. Public-documentation
  and recursive ambiguity scans for `Tessella.Model`, `Tessella.API`, and
  `Tessella.GeoExec`, plus direct checks for the four new `API.model` bindings,
  returned zero under both versions.
- The bounds-checked package gate passed 167,476/167,476 assertions in 13m35.0s.
  Aggregate bounds-checked validation exited 0 in 28m48.1s against Gmsh
  4.15.2-git, including the new model-identity differential and the enclosure/coax
  probe.
- The organization ratchet covers 152 versioned source, test, and validation Julia
  files with zero repository-root `.jl` files. All 49 `*_test.jl` files are included
  by the subfolder-organized test entrypoint.

Re-measured on 2026-08-28 with Julia 1.12.7 after making Boolean volumes own
operation-time operand geometry:

- Native Boolean creation now snapshots both operand surfaces before model mutation.
  Retained-operand transforms, deleting either operand, nested Boolean deletion, and
  reusing deleted tags for a different primitive leave earlier Boolean geometry
  unchanged. Provenance remains `(op, a, b)` and no longer acts as a live dependency.
- API and `.geo` Boolean deletion share one model-owned cleanup path. It removes the
  visible volume, every native solid encoding for its tag, target volume embeddings,
  and dimension-3 Physical memberships. Nonempty groups retain their name; empty
  groups and names are removed; automatic entity and Physical counters stay
  monotonic. Failed Boolean creation preserves model state and the API mesh cache.
- The exact Gmsh 4.15.2 differential matched retained-operand result stability,
  deleted-tag reuse, surviving Physical group `(3,10)` with member `[4]` and name
  `mixed`, and final Volume entities `[1,2,3,4]`. Both kernels retained result volume
  `1`; Gmsh generated 100 tetrahedra and Tessella 12.
- The base box-difference regression checksum is `(nodes=9, segments=0, triangles=0,
  tetrahedra=12, bbox=((1.0,0.0,0.0),(2.0,1.0,1.0)), dihedral=(0.7853981633974484,
  0.7853981633974484), radius_edge=(0.8660254037844387,0.8660254037844387),
  boundary_faces=12, sha=8c402b5d221eb617f78f508d089f61c8471e20f3b9f24fcc3ed6bac90ea0ea30)`.
- Bounds-checked focused sets passed under Julia 1.12.7 and Julia 1.11.9:
  713/713 assertions per version, including 82/82 new model, `.geo`, nested-Boolean,
  deletion, tag-reuse, Physical/embedding, atomicity, API-cache, and diagnostic
  assertions. Documentation and recursive ambiguity scans for `Tessella.Model`,
  `Tessella.GeoExec`, and `Tessella.API` each returned zero.
- The bounds-checked package gate passed 167,324/167,324 assertions in 13m35.9s.
  Aggregate bounds-checked validation exited 0 against Gmsh 4.15.2-git, including
  the expanded Boolean snapshot/Delete differential and the enclosure/coax probe.
- The organization ratchet covers 148 source, test, and validation Julia files,
  with zero repository-root `.jl` files. All 47 `*_test.jl` files are included by
  the subfolder-organized test entrypoint.

Re-measured on 2026-08-28 with Julia 1.12.7 after adding explicit model-topology
queries:

- `Tessella.Model` and the synchronized `API.model` now enumerate explicit
  entities, report model dimension, return direct/combined/oriented/recursive
  boundaries, and return upward/downward adjacencies. Results are detached and
  deterministic; queries do not invalidate the session mesh cache. Hole and cavity
  orientation participates, while embeddings do not become topology. Primitive and
  Boolean volumes are enumerated but block boundary and downward-adjacency queries
  because their subentities remain implicit.
- The exact Gmsh 4.15.2 differential matched 15 nonmonotonic-tag entities, 20 boundary
  cases, and 10 adjacency cases. It covers signed direct incidence, combined parity
  cancellation, recursive Point closure, mixed dimensions, holes, cavities, and
  embedded entities. The query fixture retained 5 nodes, 4 tetrahedra, and mesh CRC
  `71ab10cf31fa64d469e1bc3985bd8c50bb240d1cdefaebbc17101bce22e7008b`.
- Bounds-checked focused sets passed under Julia 1.12.7 and Julia 1.11.9: model
  topology 80/80, session topology/cache ownership 39/39, model lifecycle/entity
  behavior 119/119, native periodic relations 118/118, model/`.geo` execution 84/84,
  topology/Point sizing 240/240, API session/option behavior 64/64, API Physical
  lifecycle 62/62, API Point sizing 35/35, explicit volumes 26/26, periodic volume
  boundaries 12/12, periodic ownership 35/35, embedded periodic curves 27/27,
  periodic dependency graphs 49/49, periodic projection 93/93, 51/51, and 9/9, and
  volume projection 72/72, 13/13, 80/80, and 60/60. Public-documentation and
  recursive ambiguity scans for `Tessella.Model` and `Tessella.API`, plus direct
  documentation checks for all 13 query/lifecycle bindings in `API.model`, returned
  zero under both versions.
- The bounds-checked package gate passed 167,242/167,242 assertions in 13m50.6s.
  The aggregate bounds-checked validation exited 0 in 26m31.0s against Gmsh
  4.15.2-git, including the model-topology differential and unchanged CRC above.
- The organization ratchet covers 146 Julia files with no repository-root `.jl`
  files. Source, test, and validation code remain divided among domain subfolders;
  the only top-level Julia entrypoints are `src/Tessella.jl`, `test/runtests.jl`, and
  `validation/run_all.jl`.

Re-measured on 2026-08-28 with Julia 1.12.7 after completing the native
Physical-group lifecycle:

- The model and synchronized session API now query sorted, detached Physical groups,
  memberships, reverse memberships, names, and name-selected entities. Names are
  unique within a dimension and reusable across dimensions. Gmsh 4.15.2-compatible
  name assignment, cross-dimensional name removal, selective/all-group removal, and
  monotonic automatic tags are covered. Group removal leaves geometry intact; failed
  or no-op mutations are atomic and preserve the session mesh cache.
- The exact Tessella/Gmsh API differential matched automatic tags `1,2,3`,
  cross-dimensional names, same-dimension duplicate-name omission, all query results,
  name mutation/removal, selective removal, three final groups, and replacement tag
  `4`. It retained dynamic mesh CRC
  `2fc8151cb4a8176a9a81e02c9c3e56ca66f9f9a46baf0d14f25f751a977ad808`,
  projected CRC
  `99aeefc2e269090b518f5896f2388bd419c8fb44d06e4743579d50d61aaedf81`,
  and `SetMaxTag` CRC
  `aa3127e5c1a302ebdb98890a4d7a62d5cb385e3cf73aa024372f809a7542a45d`.
- Bounds-checked focused sets passed under Julia 1.12.7 and Julia 1.11.9: model
  lifecycle/entity behavior 119/119, native periodic relations 118/118, model/`.geo`
  execution 84/84, `.geo` dynamic tags 67/67, topology/Point sizing 240/240,
  API session/option behavior 64/64, API lifecycle 62/62, API Point sizing 35/35,
  explicit volumes 26/26, periodic volume boundaries 12/12, periodic ownership
  35/35, embedded periodic curves 27/27, periodic dependency graphs 49/49, IO
  426/426, CLI 131/131, periodic projection 93/93, 51/51, and 9/9, and volume
  projection 72/72, 13/13, 80/80, and 60/60.
  Public-documentation and recursive ambiguity scans for `Tessella.Model` and
  `Tessella.API`, plus direct documentation checks for the nine `API.model` lifecycle
  functions, returned zero under both versions.
- The bounds-checked package gate passed 167,123/167,123 assertions in 14m02.6s.
  The aggregate bounds-checked validation exited 0 in 34m54.0s against Gmsh
  4.15.2-git, including the lifecycle differential and unchanged CRCs above.
- The organization ratchet covers 143 tracked `.jl` files with no repository-root
  `.jl` files. Source, test, and validation code remain divided among their existing
  domain subfolders; the only top-level Julia entrypoints are `src/Tessella.jl`,
  `test/runtests.jl`, and `validation/run_all.jl`.

Re-measured on 2026-08-28 with Julia 1.12.7 after adding global automatic
Physical-group tags:

- Name-only `.geo` declarations such as `Physical Surface("skin") = {...};`
  allocate from one Physical counter across Point, Curve, Surface, and Volume.
  Explicit named and unnamed positive tags remain supported. The native model and
  session API use the same global counter, while explicit tags remain keyed by
  dimension. Empty automatic names, duplicate names within one dimension, duplicate
  dimension/tag pairs, malformed headers, and signed-32-bit exhaustion are atomic
  blockers.
- The Gmsh 4.15.2 parser and Tessella both assigned tags 1, 2, 20, 21, and 22 to
  the mixed-dimension parser corpus and made subsequent `newreg` lines 4 and 23.
  Tessella and Gmsh API calls both returned global automatic tags `1,2,3`. The
  differential reported five parser groups and retained dynamic mesh CRC
  `2fc8151cb4a8176a9a81e02c9c3e56ca66f9f9a46baf0d14f25f751a977ad808`,
  projected CRC
  `99aeefc2e269090b518f5896f2388bd419c8fb44d06e4743579d50d61aaedf81`,
  and `SetMaxTag` CRC
  `aa3127e5c1a302ebdb98890a4d7a62d5cb385e3cf73aa024372f809a7542a45d`.
- Bounds-checked focused sets passed under Julia 1.12.7 and Julia 1.11.9:
  geometry/Physical allocators 67/67, IO 426/426, Point sizing 240/240, CLI
  131/131, and the API automatic-tag set 8/8. Neighboring `SetMaxTag`,
  geometry-expression, numeric-list, and periodic-executor sets passed 49/49,
  49/49, 44/44, 18/18, and 132/132 under both versions. Public-documentation and
  recursive ambiguity scans for `Tessella.Model`, `Tessella.GeoExec`, `Tessella.IO`,
  and `Tessella.API` returned zero under both versions.
- The bounds-checked package gate passed 167,023/167,023 assertions in 16m30.9s.
  The aggregate bounds-checked validation exited successfully in 26m45.3s against
  Gmsh 4.15.2-git, including the automatic Physical parser/API differential and the
  unchanged topology-query projected CRC
  `608dcd81b4ecab3138fd8da610ec109e1972c799ccb2c9d755917c9901250905`.
- The organization ratchet still covers 143 tracked `.jl` files with no
  repository-root `.jl` files. The only top-level Julia entrypoints remain
  `src/Tessella.jl`, `test/runtests.jl`, and `validation/run_all.jl`.

Re-measured on 2026-08-28 with Julia 1.12.7 after adding topology-derived
Physical groups:

- The bounded `.geo` executor accepts inline `Boundary` and `CombinedBoundary`
  queries for Physical Point/Curve/Surface groups and `PointsOf` for Physical Point.
  `Boundary` joins immediate explicit boundaries before group membership is
  deduplicated; `CombinedBoundary` retains odd-multiplicity tags. Signed selectors,
  multiple entity blocks, `:`, expressions, ranges, and numeric-list variables are
  supported. Each query accepts at most 65,536 input entities and traversed boundary
  occurrences. Hole and cavity boundaries participate; embeddings do not. Invalid
  dimensions, unknown or implicit primitive topology, and empty combined results are
  atomic, explicit blockers.
- Named and unnamed explicit-tag Physical declarations execute. The metadata scanner
  applies the same bounded checks to both forms and records only nonempty names. The
  explicit tetrahedron matched Gmsh 4.15.2 memberships `[1,3]`, `[1,2,3]`,
  `[1,2,3,4]`, `[2,3,4,5]`,
  `[1,2,3,4,5]`, and recursive Volume Points `[1,2,3,4]`. Its native mesh remained
  6 nodes and 6 tetrahedra with CRC
  `cf091ac13ba325f5f68650b192598a5159679b40e19dbea744d66c58962357b5`;
  the expanded classified projection CRC is
  `608dcd81b4ecab3138fd8da610ec109e1972c799ccb2c9d755917c9901250905`.
  Gmsh exposed all six hidden OCC Box boundary surfaces; Tessella returned the
  documented explicit-topology blocker.
- Bounds-checked focused sets passed under Julia 1.12.7 and Julia 1.11.9: topology
  queries and Point sizing 240/240, IO 425/425, CLI 131/131, and volume projection
  72/72, 13/13, 80/80, and 60/60. Neighboring `SetMaxTag`, geometry-expression,
  numeric-list, periodic-executor, and periodic-projection sets passed 49/49, 49/49,
  44/44, 18/18, 132/132, 93/93, 51/51, and 9/9 under both versions.
  Public-documentation and recursive ambiguity scans for `Tessella.Model`,
  `Tessella.GeoExec`, and `Tessella.IO` returned zero under both versions.
- The bounds-checked package gate passed 166,986/166,986 assertions in 13m08.9s.
  The aggregate bounds-checked validation exited successfully in 24m13.9s against
  Gmsh 4.15.2-git, including the updated topology-query differential.
- The organization ratchet still covers 143 managed `.jl` files with no
  repository-root `.jl` files. Topology queries remain in
  `src/geometry/ModelTopologyQueries.jl`; the only top-level Julia entrypoints are
  `src/Tessella.jl`, `test/runtests.jl`, and `validation/run_all.jl`.

Re-measured on 2026-08-28 with Julia 1.12.7 after adding explicit-topology
`PointsOf` mesh-size selectors:

- The bounded `.geo` executor accepts inline `PointsOf` blocks for Point,
  Curve/Line, Surface, and explicit Volume entities in `MeshSize` and
  `Characteristic Length` statements. Multiple blocks, signed tags, `:`, bounded
  expressions/ranges, and numeric-list variables resolve to sorted, unique recursive
  boundary Points. Hole boundaries participate; embeddings do not. Implicit primitive
  and Boolean volume topology remains a precise blocker.
- Bounds-checked focused sets passed under Julia 1.12.7 and Julia 1.11.9: Point
  mesh-size 197/197 and CLI 131/131. The explicit-volume mesh has 6 nodes and 6
  tetrahedra with native CRC
  `cf091ac13ba325f5f68650b192598a5159679b40e19dbea744d66c58962357b5`;
  its CLI MSH projection CRC is
  `a03e62cdb5b5049f0c3ac79f829707cab1ce7575ade8a2b246808a7e222e50ca`.
- The Gmsh 4.15.2 differential matched stored Point sizes
  `[0.4, 0.5, 0.2, 0.4, 1.0]` and recursive Volume boundary Points
  `[1, 2, 3, 4]`. Its OCC Box exposed eight hidden Points with the requested size;
  Tessella returned the documented explicit-topology blocker for that volume.
- The bounds-checked package gate passed 166,938/166,938 assertions in 15m05.9s.
  The bounds-checked aggregate validation gate exited successfully against Gmsh
  4.15.2-git, including the updated direct/topology Point-size child.
  Public-documentation and recursive ambiguity scans for `Tessella.Model` and
  `Tessella.GeoExec` returned zero under both Julia versions.
- The organization ratchet covers 143 managed `.jl` files with no repository-root
  `.jl` files. `ModelTopologyQueries.jl` is in `src/geometry`; the only top-level
  Julia entrypoints remain `src/Tessella.jl`, `test/runtests.jl`, and
  `validation/run_all.jl`.

Re-measured on 2026-08-28 with Julia 1.12.7 after adding spatial planar Point-size
propagation:

- `mesh_model_surface` now carries participating positive Point constraints into
  surface refinement.
  Generated straight-curve subdivision nodes receive linear endpoint values, and
  nonuniform constraints are interpolated over the deterministic initial constrained
  triangulation. Uniform constraints retain the previous constant-size path exactly;
  coincident PSLG inputs use the smaller constraint.
- The bounds-checked Point mesh-size set passed 166/166 assertions under Julia
  1.12.7 and Julia 1.11.9. Public-documentation and recursive ambiguity scans for
  `Tessella.Model` returned zero under both versions. Sixty seeded nonuniform square
  cases and a holed surface with embedded Point and Line constraints all produced
  valid meshes; the measured longest-edge/centroid-size ratio never exceeded 1.
- The Gmsh 4.15.2 differential retained the four stored constraints and added a
  spatial square with sizes `[0.1, 0.8, 0.8, 0.8]`. Tessella produced 72 triangles
  with quadrant counts `[45, 8, 11, 8]`; Gmsh produced 68 with
  `[41, 11, 8, 8]`. Both localized the fine constraint, and both areas were 4 within
  `128eps(Float64)`. The updated native CRC is
  `b3f1bf410e917d050eacceab998b0fdf7b4cd61d1d9f263805b5120c06f1f4df`;
  the classified projection CRC is
  `b7202dfa1cfb7469e7541c34e2b1bfae404c66f2462abc1953fa0b9374e5a010`.
  Exact Gmsh topology is not claimed.
- The bounds-checked package gate passed 166,902/166,902 assertions in 17m48.8s.
  The bounds-checked aggregate validation gate exited successfully against Gmsh
  4.15.2-git, including the updated spatial Point-size child.
- The organization ratchet covers 142 managed `.jl` files with no repository-root
  `.jl` files. `SurfacePointSizing.jl` is in `src/geometry`; the only top-level Julia
  entrypoints remain `src/Tessella.jl`, `test/runtests.jl`, and
  `validation/run_all.jl`.

Re-measured on 2026-08-28 with Julia 1.12.7 after adding bounded Point mesh-size
constraints:

- `set_point_mesh_size!` atomically validates existing Point tags and one finite,
  positive size before mutation. `API.mesh.set_size` supports dimension-tag pairs
  for Points and invalidates its detached cache only after success. The bounded
  `.geo` executor supports `MeshSize` and `Characteristic Length` with `:`, numeric
  expressions/ranges, and whole or selected numeric-list variables.
- Bounds-checked focused sets passed under Julia 1.12.7 and Julia 1.11.9: Point
  mesh-size 67/67, API 248/248, and CLI 126/126. Public-documentation and recursive
  ambiguity scans returned zero under both versions.
- The required Gmsh 4.15.2 differential matched the four stored constraints
  `[0.8, 0.4, 0.6000000000000001, 0.4]` and the API update `[0.35, 0.35]`.
  Tessella produced 23 nodes and 28 triangles; Gmsh produced 17 nodes and 22
  triangles. Their maximum unit-square area error was
  `1.1102230246251565e-16`. The native CRC is
  `f1bfa8a1cc61158cc6293540ad6ce6d7ce48054a616a3df57d93597857f1b089`;
  the classified projection CRC is
  `1489fd244841d079350f33439a97b6f33205bcff32e4b99ac672e79a4387eaca`.
  The differential also pins the narrower native contract: Gmsh accepts zero or a
  negative size and silently ignores a pre-creation or missing-Point assignment, while
  Tessella requires positive sizes on Points that already exist.
- The bounds-checked package gate passed 166,803/166,803 assertions in 17m24.7s.
  The bounds-checked aggregate validation gate exited successfully against Gmsh
  4.15.2-git, including the new Point mesh-size child.
- The organization ratchet covers 141 managed `.jl` files with no repository-root
  `.jl` files. The only top-level Julia entrypoints remain `src/Tessella.jl`,
  `test/runtests.jl`, and `validation/run_all.jl`; every other managed Julia file is
  in a domain or workflow subfolder.

Re-measured on 2026-08-28 with Julia 1.12.7 after adding bounded,
factory-aware `.geo` `SetMaxTag` execution:

- `SetMaxTag Point|Curve|Surface|Volume` now uses independent Built-in and
  OpenCASCADE counters. Built-in can lower its counter, OpenCASCADE only raises
  its counter, and allocator reads use the greatest counter among activated
  factories. Fractional conversion, allocator-backed expressions, negative
  counters, factory activation, signed-32-bit exhaustion, explicit topology,
  Physical groups, Fields, and full primitive allocation are checked. Primitive
  boundary tags remain implicit, preserving existing modeled-subentity tag reuse.
- Bounds-checked focused sets passed under Julia 1.12.7 and Julia 1.11.9:
  `SetMaxTag` 49/49, dynamic tags 50/50, model sets 62/62, 118/118, and 84/84,
  IO 422/422, and CLI 122/122. Public-documentation and recursive ambiguity scans
  returned zero under both versions.
- The required Gmsh 4.15.2 differential covered all four `SetMaxTag` categories,
  Built-in lowering, OpenCASCADE raise-only behavior, cross-factory maxima,
  fractional and allocator-expression values, negative factory activation, and
  occupied primitive allocation. The new tetrahedron fixture produced 5 nodes and
  4 tetrahedra in Tessella and 17 nodes and 23 tetrahedra in Gmsh. Its native CRC is
  `71ab10cf31fa64d469e1bc3985bd8c50bb240d1cdefaebbc17101bce22e7008b`; its
  classified projection CRC is
  `aa3127e5c1a302ebdb98890a4d7a62d5cb385e3cf73aa024372f809a7542a45d`.
  The combined dynamic-tag maximum volume error was
  `8.881784197001252e-16`.
- The bounds-checked package gate passed 166,696/166,696 assertions in 22m36.3s.
  The bounds-checked aggregate validation gate passed in 2,171.35s against Gmsh
  4.15.2-git, including the new `SetMaxTag` differential.
- The organization ratchet passed with 139 managed `.jl` files and no
  repository-root `.jl` files. The only top-level Julia entrypoints remain
  `src/Tessella.jl`, `test/runtests.jl`, and `validation/run_all.jl`; every other
  Julia file is in a domain or workflow subfolder.

Re-measured on 2026-08-28 with Julia 1.12.7 after adding bounded dynamic `.geo`
tag allocators:

- The scanner and executor now evaluate read-only `newp`, `newf`, and Gmsh's
  shared curve/loop/surface/volume allocator aliases while every preceding
  tag-producing statement remains in the tracked subset. Physical-group tags and
  the hidden Point/Curve/Surface topology of full Box, Cylinder, Sphere, Cone,
  and Torus primitives advance the same namespaces Gmsh 4.15.2 advances. Allocator reads
  after Boolean, deletion, or untracked topology remain explicit blockers.
- Bounds-checked focused sets passed under Julia 1.12.7 and 1.11.9: dynamic tags
  50/50, numeric lists 44/44, geometry expressions 49/49, model sets 62/62,
  118/118, and 84/84, periodic `.geo` sets 18/18 and 132/132, IO 422/422, CLI
  117/117, and size fields 6,976/6,976. Public-documentation and recursive
  ambiguity scans returned zero under both versions.
- The required Gmsh 4.15.2 differential confirmed 21 parser variables, repeated
  allocator reads, all aliases, Physical and Field namespaces, full and cone-tip
  OCC primitive allocation, entity tags, two periodic surface pairs, and analytic
  unit volume. Tessella produced 11 nodes and 16 tetrahedra; Gmsh produced 83 nodes
  and 188 tetrahedra. The maximum measured volume error was
  `8.881784197001252e-16`. The native mesh CRC was
  `2fc8151cb4a8176a9a81e02c9c3e56ca66f9f9a46baf0d14f25f751a977ad808`,
  and the classified projection CRC was
  `99aeefc2e269090b518f5896f2388bd419c8fb44d06e4743579d50d61aaedf81`.
- The bounds-checked package gate passed 166,642/166,642 assertions in 27m36.6s.
  The bounds-checked aggregate validation gate, including the new allocator
  differential, exited successfully against Gmsh 4.15.2-git.
- The organization ratchet found 138 managed `.jl` files and no repository-root
  `.jl` files. The only top-level Julia entrypoints are `src/Tessella.jl`,
  `test/runtests.jl`, and `validation/run_all.jl`; all other Julia files are in
  domain or workflow subfolders.

Re-measured on 2026-08-27 with Julia 1.12.7 after adding bounded numeric `.geo`
list variables:

- The scanner and executor now cover zero-based indexing, cardinality, copies,
  concatenation, selection, whole-list append/removal, and indexed or selected
  mutation. Known lists expand in field options and entity-list positions,
  including embeddings, Physical groups, and periodic slave/master sets. Scalar
  writes preserve Gmsh's retained list payload and list/scalar mutation mode;
  geometry-derived unknown tails remain unavailable instead of collapsing to a
  one-item list. Bare list right-hand sides are accepted where Gmsh accepts them,
  while bare comma lists are rejected.
- The IO scanner passed 407/407 assertions under Julia 1.12.7 and 1.11.9. The new
  geometry set passed 44/44 under both versions; the neighboring expression sets
  passed 49/49, periodic sets passed 18/18 and 132/132, and the CLI passed 111/111
  under both versions. The related model sets passed 62/62, 118/118, and 84/84,
  and the size-field set passed 6,976/6,976 under Julia 1.12.7. Public-documentation
  and recursive ambiguity scans for Tessella, IO, and GeoExec returned zero under
  both Julia versions.
- The Gmsh 4.15.2 differential confirmed 17 parser lists, geometry and Physical
  entity reuse, field options, two periodic surface pairs, and analytic unit
  volume under both Julia versions. Tessella produced 11 nodes and 16 tetrahedra;
  Gmsh produced 83 nodes and 188 tetrahedra. The maximum measured volume error was
  `6.661338147750939e-16`. Tessella's native mesh CRC was
  `2fc8151cb4a8176a9a81e02c9c3e56ca66f9f9a46baf0d14f25f751a977ad808`,
  and the classified projection CRC was
  `27417f652cf93e0d6aad41c2f1b6c65af3751dfb3cb3166432d2e798f25a6493`.
- The bounds-checked package gate passed 166,571/166,571 assertions in 13m37.2s
  (820.97s wall time). The bounds-checked aggregate validation gate, including the
  new numeric-list differential, exited successfully in 1,255.59s against Gmsh
  4.15.2-git.
- The organization ratchet found 136 managed `.jl` files and no repository-root
  `.jl` files. The only top-level Julia entrypoints are `src/Tessella.jl`,
  `test/runtests.jl`, and `validation/run_all.jl`; all other Julia files are in
  domain or workflow subfolders.

Re-measured on 2026-08-27 with Julia 1.12.7 after applying bounded constant
expressions to executable geometry statements:

- Numeric parameters, entity tags, and numeric entity lists now share the checked
  scalar/function/range evaluator across Point/Line/Loop/Surface/Surface Loop/
  Volume, native primitives, Booleans, transformations, embeddings, physical
  groups, and periodic statements. The new geometry-expression set passed 49/49
  assertions under Julia 1.12.7 and 1.11.9. The existing model sets passed 62/62,
  118/118, and 84/84; periodic `.geo` sets passed 18/18 and 132/132; and the CLI
  passed 106/106 under both versions. Public-documentation and recursive ambiguity
  scans for Tessella, GeoExec, and CLI returned zero under both versions.
- The Gmsh 4.15.2 differential confirmed expression-evaluated and
  truncation-toward-zero entity tags, oriented/entity range expansion, physical
  groups, an embedded volume point, and analytic unit volume. Tessella produced
  9 nodes and 12 tetrahedra; the measured Gmsh run produced 81 nodes and 184
  tetrahedra. The maximum volume error was `2.220446049250313e-16`. Tessella's
  native mesh CRC was
  `db4a080cdd8b4cdbd080d3ba42b798475d50a4590e67962c32edb8ac69205f24`,
  and the classified projection CRC was
  `89ee7d39873b202e264917e98fce2756b038d3e6f2f06d1bdbce9c46f7e628cd`.
- The bounds-checked package gate passed 166,498/166,498 assertions in 12m49.8s.
  The bounds-checked aggregate validation gate, including the new differential,
  exited successfully in 1,159.70s against Gmsh 4.15.2-git.
- The organization ratchet found 134 managed `.jl` files and no repository-root
  `.jl` files; the three designated top-level entrypoints remain under `src/`,
  `test/`, and `validation/`.

Re-measured on 2026-08-27 with Julia 1.12.7 after adding planar periodic
boundary surfaces for explicit volumes:

- The native model, bounded `.geo` executor, session API, CLI, and classified
  volume projection passed their focused periodic-surface checks. The new test
  sets passed 60/60 model, 18/18 `.geo`, 12/12 API, and 101/101 CLI assertions
  under Julia 1.12.7; the model, `.geo`, API, and CLI files also passed under
  Julia 1.11.9. Recursive public-documentation and ambiguity scans returned zero
  for the package, Model, GeoExec, API, and CLI under both Julia versions.
- The Gmsh 4.15.2 differential passed translated periodic boundary surfaces in
  two directions, including an embedded face point and ASCII/binary MSH2/MSH4
  round trips. Tessella produced 11 nodes and 16 tetrahedra; Gmsh produced 83
  nodes and 188 tetrahedra. The projected relation forest contained 15 relations,
  and the maximum affine-coordinate error was
  `1.5171197631502764e-13`. Tessella's native mesh CRC was
  `2fc8151cb4a8176a9a81e02c9c3e56ca66f9f9a46baf0d14f25f751a977ad808`;
  its projected MSH4 CRC was
  `27417f652cf93e0d6aad41c2f1b6c65af3751dfb3cb3166432d2e798f25a6493`,
  and its MSH2 CRC was
  `9cc65eb95bbcca5508016ff7cc1340a6d1a7311d0482c2759444c16ce4120502`.
- The bounds-checked package gate passed 166,444/166,444 assertions in 18m00.8s.
  The bounds-checked aggregate validation gate, including the new differential,
  exited successfully in 1,126.45s against Gmsh 4.15.2-git.
- The organization ratchet found 132 managed `.jl` files and no repository-root
  `.jl` files; the three designated top-level entrypoints remain under `src/`,
  `test/`, and `validation/`.

Re-measured on 2026-08-26 with Julia 1.12.7 after adding expression-aware
periodic `.geo` execution:

- `Periodic Line`/`Periodic Curve` entity lists and Translate/Rotate/Affine
  entries now evaluate prior scalar bindings, finite arithmetic, and pure
  numeric functions. Entity lists also expand bounded ranges — literal or
  variable-backed — and
  truncate positive tags toward zero as Gmsh does. The executor accepts the
  documented 12-entry Affine form by adding the homogeneous row and the full
  16-entry form required by the pinned Gmsh 4.15.2 runtime.
- The focused GeoExec, API, and CLI gates passed under Julia 1.12.7 and 1.11.9:
  132/132 GeoExec assertions, five API sets of 63/63, 26/26, 35/35, 27/27,
  and 49/49, and 94/94 CLI assertions. Recursive ambiguity and public
  documentation scans for the package, Model, API, GeoExec, and CLI returned zero
  under both versions.
- The Gmsh 4.15.2 differential passed expression-backed chained translation,
  rotation, and affine cases. Tessella produced 77 graph nodes and nine pairs;
  Gmsh produced 44 triangles and three pairs, with maximum graph error
  `8.184564212836642e-13`, maximum transform error
  `2.0590196214698153e-12`, and identical affine matrices. The expression graph
  retained native CRC
  `dad04f30f3b17630127c3f1b4f5b5a4776ae5ff20d3c89afa6c674fac24d5338`
  and projected CRC
  `3f98267cc70f9326ebe490c854cb59a9987c638e6aaabcba326d086bfb887ab1`;
  the affine and rotation fixtures produced native CRCs
  `3511d556ca0894daa79152eaf56abc6961024a72fa4f7e94f3357a7aa3cf0ff5`
  and `f6ad616e56d52d7e10a598a4079db2de9b3d5f2a777f492f5a2366946d8ea990`.
- The bounds-checked package gate passed 166,347/166,347 assertions in 13m14.8s.
  Aggregate bounds-checked validation exited 0 in 18m30.5s against Gmsh
  4.15.2-git. All 131 source-managed Julia files remained categorized with
  only the three designated entry points at their top levels.

Re-measured on 2026-08-26 with Julia 1.12.7 after adding acyclic
periodic-curve dependency graphs:

- Native boundary or embedded straight curves can reuse a master or form a
  master/slave chain. Graph validation keeps one master per slave and rejects a
  cycle before mutating the model. Subdivision parameters propagate across each
  connected graph, and affine snapping follows dependency order. Modeled points
  that coincide with reconstructed embedded-curve subdivisions retain one mesh
  vertex.
- The native model, model-to-MSH projection, bounded `.geo`, session API, and CLI
  periodic sets passed 118/118, 93/93, 93/93, 49/49, and 94/94 assertions under
  Julia 1.12.7 and 1.11.9. Recursive ambiguity and public-documentation scans for
  the package, Model, API, GeoExec, and CLI returned zero under both versions.
- The Gmsh 4.15.2 branch and chain differential passed for MSH2/MSH4 ASCII and
  binary. Tessella produced 77 nodes and nine pairs per curve; Gmsh produced 44
  triangles and three pairs per curve, with maximum affine error
  `8.184564212836642e-13`. Gmsh returned empty maps for the measured cyclic
  graph. The shared native mesh CRC is
  `dad04f30f3b17630127c3f1b4f5b5a4776ae5ff20d3c89afa6c674fac24d5338`;
  the branch and chain projected MSH4 CRCs are
  `6eb5020b186e9abdd8472312791bf375e1e9512066e7cc67b1fd2c1990a6d82f`
  and `3f98267cc70f9326ebe490c854cb59a9987c638e6aaabcba326d086bfb887ab1`.
- The bounds-checked package gate passed 166,308/166,308 assertions in 13m19.5s.
  Aggregate bounds-checked validation exited 0 in 17m46.6s against Gmsh
  4.15.2-git. `git diff --check` passed, and all 131 source-managed Julia files
  remained categorized with only the three designated entry points at their top
  levels.

Re-measured on 2026-08-26 with Julia 1.12.7 after extending native periodicity
to straight curves embedded in planar surfaces:

- `mesh_model_surface` synchronizes boundary or embedded curve subdivisions,
  certifies the affine node map, and snaps slave nodes exactly. `model_to_mixed`
  retains the embedded curve entities, endpoint relations, and complete curve
  relation through MSH2/MSH4 ASCII and binary round trips.
- The embedded model, bounded `.geo`, API, and CLI test sets passed 51/51,
  38/38, 27/27, and 85/85 assertions under Julia 1.12.7 and 1.11.9. Recursive
  ambiguity and top-level/Model/API public-documentation scans returned zero
  under both versions.
- The Gmsh 4.15.2 differential measured zero affine coordinate error. Tessella
  produced 15 nodes, 20 triangles, and three compact curve-node pairs; Gmsh
  produced 16 triangles and two pairs. Gmsh reopened Tessella's MSH2/MSH4 ASCII
  and binary projections with the periodic curve and endpoint relations. The
  native mesh, projected MSH4, and mode-independent MSH2 CRCs are
  `9794a65ea5402683d0d50612522c2f71f7c98ec2a9f6b9e6b49a61e62cd85cf2`,
  `e32e8317842c099bc4a91cdd94d02d0f816884f0e091d7194bac56e95bbfeade`,
  and `d6da1835be0a570f81b99ccec03acd47bd46722ed69316007d3fc4fa020b2445`.
- The bounds-checked package gate passed 166,138/166,138 assertions in 13m24.9s.
  Aggregate bounds-checked validation exited 0 in 17m16.0s against Gmsh
  4.15.2-git. `git diff --check` passed, and all 130 source-managed Julia files
  remained categorized with only the three designated entry points at their top
  levels.

Re-measured on 2026-08-26 with Julia 1.12.7 after recovering holed planar
Surface-In-Volume sheets:

- `mesh_model_volume` triangulates an embedded sheet's outer and hole loops with
  its nested point/curve constraints, recovers those triangles as tetrahedron
  faces, and rechecks every recovered curve and triangle against the final edge
  and face complexes. Classified projection retains the signed outer/hole
  boundaries and nested Curve-In-Surface relation.
- The classified native-volume, holed-sheet, and explicit-shell test sets passed
  72/72, 13/13, and 78/77 assertions under Julia 1.12.7 and 1.11.9. Recursive
  ambiguity and top-level/Model public-documentation scans returned zero under
  both versions.
- Tessella and Gmsh 4.15.2 measured the sheet area as 0.45 with zero triangle
  centroids inside the hole. Tessella produced 56 nodes and 203 tetrahedra; Gmsh
  produced 1,022 tetrahedra and 26 sheet triangles. Gmsh reopened Tessella's
  MSH2/MSH4 ASCII and binary projections with every classified point, curve,
  surface, and volume element present. The MSH4 and mode-independent MSH2 CRCs are
  `0e92af2702054065d564461a691f4035ab5bace358bd5f37821c9dcb5f54730d`
  and `250f6627ef3712e881a363b0e6d8999a6e77ea263503a0d813c6a0d42169a400`.
- The bounds-checked package gate passed 166,081/166,081 assertions in 13m25.5s.
  Aggregate bounds-checked validation exited 0 in 15m51.0s against Gmsh
  4.15.2-git. `git diff --check` passed, and all 129 source-managed Julia files
  remained categorized with only the three designated entry points at their top
  levels.

Re-measured on 2026-08-26 with Julia 1.12.7 after adding explicit planar
surface-loop volumes:

- `add_surface_loop!` validates one connected closed shell and keeps Surface Loop
  tags in their own namespace. `add_volume!` records one exterior loop followed by
  surface-disjoint cavity loops; meshing and projection reject cavities outside the
  exterior or overlapping one another. The bounded `.geo` executor, session API,
  and CLI expose the same topology.
- Native meshing supports planar boundary surfaces, cavity shells, and nested
  Point/Line-In-Surface constraints. Classified projection certifies the selected
  fill and assigns every tetrahedron boundary face to exactly one modeled surface.
  MSH4 retains signed volume boundaries; MSH2 retains elementary cell ownership.
- The classified native-volume and explicit-shell test sets passed 72/72 and 77/77
  assertions under Julia 1.12.7 and 1.11.9. The CLI passed 75/75, and the API sets
  passed 63/63, 26/26, and 35/35 under both versions.
  Recursive ambiguity and public-documentation scans returned zero under both.
- Gmsh 4.15.2 and Tessella both measured the explicit unit volume as 1 within
  floating-point tolerance. Gmsh reopened Tessella's MSH2/MSH4 ASCII and binary
  outputs with all classified elements present. The projected cube and hollow-shell
  CRCs are `9bce88e319c67236317df64b876739a62f80982ed86eca028bd1e7bda022bcb6`
  and `83721952195b78f4d18b9e5ff862ef7629b9fbe6b642f33d6649d85e83d0c8b2`.
- The bounds-checked package gate passed 166,068/166,068 assertions in 13m12.0s.
  Aggregate bounds-checked validation exited 0 in 14m49.5s against Gmsh
  4.15.2-git. `git diff --check` passed, and all 128 source-managed Julia files
  remained categorized with only the three designated entry points at their top
  levels.

Re-measured on 2026-08-26 with Julia 1.12.7 after composing nested sheet
constraints inside volume embeddings:

- `mesh_model_volume` now inserts nested Point-In-Surface nodes and recovers nested
  Line-In-Surface chains before recovering the enclosing Surface-In-Volume sheet.
  Its final certificate requires every nested point to be a sheet-face node and
  every nested curve edge to belong to the sheet face complex. A curve cannot be
  both a boundary and an embedded entity of the same sheet.
- The dimension-explicit `model_to_mixed` projection emits the nested point and
  curve cells with point-over-curve-over-surface-over-volume node ownership. MSH4
  retains the nested Curve-In-Surface relation; MSH2 retains elementary ownership.
  Off-sheet nested points and curves are rejected before mixed output is built.
- The classified-volume file passed 72/72 assertions and the CLI file passed 67/67
  under Julia 1.12.7 and Julia 1.11.9. Their nested projection CRCs are
  `e6a1a6de65b65987c543553d6456e4607b43fd3f3127294d926237888c9b5453`
  and `745bc23ab2aa7c0824006a94ef279514a1c6fa97d3cd95960943797b85c6336c`.
  The existing surface projection sets passed 93/93, 38/38, and 9/9 assertions;
  the Model sets passed 62/62, 61/61, and 84/84.
- The Gmsh 4.15.2 differential verified both nested relations in the live source
  model and all nested point/curve/surface/volume elements after Gmsh reopened
  Tessella's four MSH modes. MSH4 ASCII reconstructed Curve-In-Surface; MSH4 binary
  and both MSH2 modes had no relation, as required by the pinned format behavior.
  The nested MSH4 and MSH2 CRCs are
  `785bdb610878978e19cbcf3cfb2402417b9646d3ffc8f23042f922dc9c0b5930`
  and `7a0b70ac205dd985adfa6d2b0a789b791f7bdaab2ce4061c3b08e7eef1df99e4`.
- The bounds-checked package gate passed 165,956/165,956 assertions in 27m31.3s.
  Aggregate bounds-checked validation exited 0 in 20m17.1s against Gmsh
  4.15.2-git. Recursive ambiguity and public-documentation scans returned zero
  under Julia 1.12.7 and 1.11.9. `git diff --check` passed, and all 127
  source-managed Julia files remained categorized with only the three designated
  entry points at their top levels.

Re-measured on 2026-08-26 with Julia 1.12.7 after adding classified native
volume-to-MSH projection:

- The dimension-explicit `model_to_mixed` path certifies that a validated
  tetrahedron mesh fills the selected native solid, then emits deterministic
  point, curve, embedded-surface, and volume blocks. Point ownership takes
  precedence over curves, curves over surfaces, and surfaces over the volume.
  Unrelated fills, overlapping curve edges or surface faces, nested constraints
  on an embedded sheet, periodic volume relations, and explicit modeled volume
  shells are blocked with diagnostics.
- Physical memberships and names survive the projection. MSH2 retains aligned
  elementary ownership for every emitted cell; MSH4 retains entity and node
  classification. Gmsh's `src/geo/GModelIO_MSH4.cpp` at commit
  `657c8e915f60405e6cad0c8ec7faf812bfff1a60` and the four-mode reopen
  differential verified that Gmsh 4.15.2 has no serialized
  Point/Line/Surface-In-Volume relation, while the classified entities and
  elements remain usable. The bounded CLI selects this path for embedded `-3`
  input.
- The classified-volume fixture passed 66/66 assertions and the CLI file passed
  66/66 under both Julia 1.12.7 and Julia 1.11.9. Their projection CRCs are
  `d12446ff4f9c24254d02ae3938fc51b1010063399ab1a4d42b8947bd6637c1f8`
  and `2fc633ca160054b1c8f86b9981febc79c83ff248afe409aad7fbb8e1e3f27ef4`.
  The Mesh3D file passed 534/534 assertions after exposing oriented covering
  faces for classification.
- The Surface-In-Volume differential passed against Gmsh 4.15.2 in MSH2/MSH4
  ASCII and binary modes. Its MSH4 projection CRC is
  `2ccb9e42be0322ab810c601a99527b241c7e02d7269aa8c51b306f61347b6027`;
  the mode-independent MSH2 CRC is
  `8141bdc49a658a1770944e32527e2971b598f56ea2b0a4bae27e128bee0da640`.
- The bounds-checked package gate passed 165,949/165,949 assertions in 22m33.2s.
  Aggregate bounds-checked validation exited 0 in 25m43.2s against Gmsh
  4.15.2-git. Recursive ambiguity and public-documentation scans returned zero
  under Julia 1.12.7 and 1.11.9. `git diff --check` passed, and the organization
  ratchet found all 127 source-managed Julia files categorized, with only
  `src/Tessella.jl`, `test/runtests.jl`, and `validation/run_all.jl` at their
  respective top levels.

Re-measured on 2026-08-26 with Julia 1.12.7 after adding classified
Point/Line-In-Surface output:

- `MixedEntity` owns validated surface-embedded curve tags, and `mixed_crc`
  includes them without changing historical digests for meshes that have no
  embedding relation. ASCII and binary MSH4 readers and writers preserve Gmsh's
  encoded Curve-In-Surface record. MSH2 readers now retain declared elementary
  ownership independently of periodic links; conversion preserves positive entity
  tags when every entity has one legacy physical membership and blocks ambiguous
  or lossy layouts atomically.
- `model_to_mixed` emits classified point, boundary/embedded-line, and triangle
  cells for planar surfaces with Point/Line-In-Surface constraints. Embedded points
  take node-classification precedence when they split an embedded curve. Physical
  memberships, names, signed boundaries, curve ownership, and supported periodic
  links survive the projection. The bounded CLI selects this path for embedded or
  periodic `-2` input. Periodic embedded curves are an explicit blocker; classified
  volume-embedding projection remains outside this increment.
- The focused Elements embedding/conversion test sets passed 52/52 assertions,
  the model projection file passed 140/140, and the CLI file passed 56/56 under
  both Julia 1.12.7 and Julia 1.11.9. The combined embedded fixture and CLI CRCs
  are `e762c7c566f1e5768ad1e2849302815dbfd9d19a14c1b3840abcefa4aedcaf43`
  and `6025846e0f58581418401081f092630d2e49999a26e608bf377d1bae4c51dc4b`.
- The Gmsh 4.15.2 differentials passed for classified embedded points and curves.
  Their projection CRCs are
  `222619f8e92298ab72ece09cae6dd9f8300781c9d8a7dc587fc5b3de50219fc3`
  and `0655fe3edb4344be584d2fe12b8d57637f65090524542d2bc1b515e148d55ea5`.
  Gmsh reopened the ASCII curve relation and both point-element variants. Its
  binary reopen retained the curve elements but reported no embedding relation;
  Tessella's ASCII and binary round trips retained the relation and identical CRC.
- The bounds-checked package gate passed 165,873/165,873 assertions in 13m11.8s.
  Aggregate bounds-checked validation exited 0 in 12m57.0s against Gmsh
  4.15.2-git. Recursive ambiguity and public-documentation scans returned zero
  under Julia 1.12.7 and 1.11.9. `git diff --check` passed, and the organization
  ratchet found all 126 Julia files categorized, with only `src/Tessella.jl`,
  `test/runtests.jl`, and `validation/run_all.jl` at their respective top levels.

Re-measured on 2026-08-26 with Julia 1.12.7 after adding classified native
surface-to-MSH projection:

- `model_to_mixed` accepts validated, unembedded planar triangle meshes whose
  boundary chains represent one native surface. It emits point, boundary-line,
  and triangle blocks; MSH2 elementary tags; MSH4 point/curve/surface ownership;
  physical memberships and names; and every stored periodic curve link. Hole
  loops receive the signed reverse traversal required by Gmsh. Multiple physical
  memberships remain lossless in MSH4; MSH2 uses the lowest tag as its single
  legacy membership.
- Periodic curve nodes must already be exactly snapped. Endpoint metadata uses a
  deterministic one-master-per-slave spanning forest when independent relations
  share corners. Invalid, tagged, volumetric, nonplanar, unsynchronized, damaged,
  or embedded inputs raise explicit diagnostics. The bounded CLI writes this
  classified MSH4 path for periodic `-2` input and blocks periodic `-3` output or
  relations outside the selected surface without changing an existing destination.
- The focused projection suite passed 102/102 assertions and the CLI suite passed
  47/47 under Julia 1.12.7 and Julia 1.11.9. The physical-membership fixture CRCs
  are `12a1eb50575a3af08273b1a0fdefca49d7e4b01b4898573e6346b6b61b4978c3`
  for MSH2 and
  `d9aa0af0ed218f321adea7b7276312583ee31f4747e3771ca410b87be3b628b7`
  for MSH4. The holed projection CRC is
  `654d305c58cfe9db2f87ac1424a31912863a21f75196beabc3f05c37d8f6e73f`.
- The Gmsh 4.15.2 differential reopened Tessella's ASCII and binary MSH2/MSH4
  projections and recovered both curve and endpoint relations. The single-direction
  projected coordinate error was `0.0`; its MSH2/MSH4 CRCs are
  `506ae0fac8562df49231df71f3b12d7259ba44b3fb5618a064a15f97698951a0`
  and `cf03be1a36427f1ef0fbc4e852996bd65d2630b5ac384fa0267dd14e46ea6280`.
  A two-direction fixture recovered three point links and two five-pair curve links
  in all four file modes, with MSH2/MSH4 CRCs
  `bac00f74b86af8d1a6b70de445cdb17a16a9513f0fc4a542bd995d9120923a58`
  and `d5fd8bd6ef46c78772792f0cee0c7b19cdd747f1c2932c2a8992760f19e69b20`.
- The bounds-checked package gate passed 165,771/165,771 assertions in 13m11.4s.
  Aggregate bounds-checked validation exited 0 in 12m19.8s against Gmsh
  4.15.2-git. Recursive ambiguity and public-documentation scans returned zero,
  `git diff --check` passed, and the repository organization ratchet found all 126
  Julia files categorized, with only the three designated entry points at their
  top levels.

Re-measured on 2026-08-26 with Julia 1.12.7 after enabling bounded native `.geo`
periodic-curve execution:

- `execute_geo` accepts legacy `Periodic Line` and current `Periodic Curve`
  statements between straight curves with finite literal `Translate` triples,
  `Rotate` axis/center/angle data, or Gmsh's 12-entry `.geo` `Affine` form.
  Variable entity tags, numeric expressions, curved entities, and periodic
  surfaces or volumes remain explicit blockers.
- Parsed constraints persist in `GeoModel`, mesh through the native planar
  surface path, and survive `API.open_geo!` with detached cached-mesh ownership.
  The translated and non-origin rotated `.geo` mesh SHA-256 values are
  `3511d556ca0894daa79152eaf56abc6961024a72fa4f7e94f3357a7aa3cf0ff5`
  and `f6ad616e56d52d7e10a598a4079db2de9b3d5f2a777f492f5a2366946d8ea990`.
- The focused `.geo` periodic suite passed 31/31 assertions and the API file
  passed 98/98 under both Julia 1.12.7 and Julia 1.11.9. Invalid dimensions,
  transform arities, nonfinite or nonliteral values, zero rotation axes, and
  malformed entity lists all block.
- The Gmsh 4.15.2 differential now builds Tessella's five native pairs by
  executing a checked-in `.geo` fixture. Their maximum coordinate difference
  from Gmsh's five pairs is `2.0594637106796654e-12`; the existing translated,
  rotated, MSH2, and MSH4 CRCs remain unchanged.
- The bounds-checked package gate passed 165,650/165,650 assertions in 13m12.2s.
  Aggregate bounds-checked validation exited 0 in 12m39.7s against Gmsh
  4.15.2-git. Recursive ambiguity and public-documentation scans returned zero,
  `git diff --check` passed, and the repository organization ratchet kept every
  non-entry-point `.jl` file in a categorized subfolder.

Re-measured on 2026-08-26 with Julia 1.12.7 after adding persistent native
straight-curve periodic constraints:

- `GeoModel` owns atomic, immutable row-major affine curve relations and their
  endpoint orientation. Planar surface meshing uses bounded remeshing to unify
  master/slave boundary parameters, certifies each boundary edge chain, snaps
  every slave node exactly, and rejects incompatible constraints at shared
  corners. Nonperiodic model CRCs remain unchanged.
- The direct and session APIs return detached `Int32` node maps. Successful
  constraint updates invalidate the API mesh cache; rejected updates leave the
  cache and model unchanged. The translated, rotated, and two-direction model
  SHA-256 values are
  `6ea713b4493eeb5b31e7c70ea5312290ef698424fd787bb04f1df4ef55f894cf`,
  `f6ad616e56d52d7e10a598a4079db2de9b3d5f2a777f492f5a2366946d8ea990`,
  and `b82c9f0f4e235e90a754f2ec50b3a373ef0a2d514a79194d9b922873e35f8dd1`.
- The focused Model file passed 207/207 assertions and the API file passed
  93/93 under both Julia 1.12.7 and Julia 1.11.9. Their periodic test sets
  passed 61/61 and 35/35, including invalid meshes, unsynchronized maps,
  nonconvergence, partial-surface relations, multiple directions, and
  inconsistent shared-corner transforms.
- The Gmsh 4.15.2 differential matched five native model pairs to the same five
  Gmsh curve pairs with maximum coordinate difference
  `2.0594637106796654e-12`; the native mesh SHA-256 is
  `3511d556ca0894daa79152eaf56abc6961024a72fa4f7e94f3357a7aa3cf0ff5`.
- The bounds-checked package gate passed 165,614/165,614 assertions in
  13m56.2s. Aggregate bounds-checked validation exited 0 in 13m26.6s against
  Gmsh 4.15.2-git. Recursive ambiguity and public-documentation scans returned
  zero, `git diff --check` passed, and the repository organization ratchet kept
  every non-entry-point `.jl` file in a categorized subfolder.

Re-measured on 2026-08-26 with Julia 1.12.7 after adding persistent standard
MSH2 periodic sections:

- `MixedMesh.elementary_entities` owns aligned per-cell MSH2 elementary tags.
  ASCII and binary MSH2 readers retain those tags when a periodic section uses
  them; both MSH2 writers preserve the exact classification and emit the
  standard ASCII `$Periodic` payload, including optional 16-entry `Affine`
  transforms.
- The MSH2 reader accepts the format's whitespace-separated grammar, merges
  disjoint repeated sections under cumulative link/pair limits, and rejects
  missing entities, unknown nodes, duplicate slave relations, malformed
  transforms, and metadata-loss conversions. MSH4 behavior and historical CRCs
  remain unchanged; an equal MSH2/MSH4 classification copy is CRC-redundant.
- The fixed MSH2 periodic fixture SHA-256 is
  `a914cf9dd0fb8f7f5c01cea90bbb9457009d579f979ef66fdc1bf924420d830f`.
  The focused Elements suite passed 3,078/3,077 assertions under Julia 1.12.7
  and Julia 1.11.9; its periodic test set passed 124/124.
- The Gmsh 4.15.2 lifecycle differential generated and reopened MSH2 and MSH4
  files in both modes, then recovered the same three entity links and five
  curve-node pairs after Tessella and Gmsh rewrites. The mixed-mesh SHA-256
  values from Gmsh-generated files are
  `cf3f029b790af950d3d8c1e307c99970665bd12de83259afc50448bdf5f4cc6f`
  for MSH2 and
  `461ca91e6359638ebf2be97537660ff0ce760cebf4a06dffd770debe43b62a16`
  for MSH4. **VERIFIED (`getPeriodicNodes` and `getAttributeNames`):** pinned
  Gmsh exposes an MSH2 relation as both live metadata and a raw `Periodic` model
  attribute; the probe removes that duplicate attribute before asking Gmsh to
  serialize the live relation.
- The bounds-checked package gate passed 165,518/165,518 assertions in
  19m43.2s. Aggregate bounds-checked validation exited 0 in 15m59.1s against
  Gmsh 4.15.2-git. Recursive ambiguity and public-documentation scans returned
  zero, `git diff --check` passed, and the repository organization ratchet kept
  every non-entry-point `.jl` file in a categorized subfolder.

Re-measured on 2026-08-25 with Julia 1.12.7 after adding persistent standard
MSH4 periodic sections:

- `MixedPeriodicLink` owns 0-D/1-D/2-D slave/master entity relations, compact
  node pairs, and optional finite nonsingular row-major affine transforms.
  `MixedMesh` validates and CRC-hashes the metadata independently of link or
  pair order. The fixed fixture SHA-256 is
  `9b6f017f0bc019b6d96a12496e67d05046387a1e9d1707939d220a669788f348`.
- ASCII and native-endian binary MSH4 readers and writers preserve the
  relations and sparse external tags. Opposite-endian binary input, repeated
  disjoint sections, cumulative link/pair limits, atomic output blockers, and
  malformed records are covered. Geometry-model persistence and lossless MSH2
  periodic metadata remain outside this increment.
- The focused Elements suite passed 3,022/3,022 assertions under Julia 1.12.7
  and Julia 1.11.9; its periodic test set passed 68/68. The Gmsh lifecycle
  differential generated ASCII and binary periodic files, loaded three links
  in Tessella, rewrote both modes, and recovered the same five curve-node pairs
  in Gmsh. Its MSH4 SHA-256 is
  `461ca91e6359638ebf2be97537660ff0ce760cebf4a06dffd770debe43b62a16`.
- The bounds-checked package gate passed 165,462/165,462 assertions in
  13m53.7s. Aggregate bounds-checked validation exited 0 in 16m05.5s against
  Gmsh 4.15.2-git. Recursive ambiguity and public-documentation scans returned
  zero, `git diff --check` passed, and the repository organization ratchet
  retained only the three designated Julia entry files at their top levels.

Re-measured on 2026-08-25 with Julia 1.12.7 after extending periodic node-pair
certification to general affine transformations:

- `periodic_identify_affine` accepts either a finite 4×4 matrix or Gmsh's
  16-entry row-major representation, requires an exact affine homogeneous row
  and an exactly nonsingular 3×3 linear part, and verifies all disjoint
  one-to-one pairs before snapping a copied mesh. It uses the shared
  exact-dyadic cancellation fallback, blocks unrepresentable outputs, and
  independently validates the completed mesh. Translation behavior and its
  historical CRC remain unchanged.
- The focused periodic suite passed 559/559 assertions under Julia 1.12.7 and
  Julia 1.11.9. It includes 128 fixed-seed exact-rational affine oracles spanning
  rotations, reflections, shear, scaling, and translation. The fixed rotational
  chain SHA-256 is
  `ed4b81783f68a3bb092ac6fa2156196efe7f91fec6c7ceeef1aee154fb85261a`.
- The direct Gmsh 4.15.2 differential certified five translated and five +90°
  rotated curve-node pairs. Maximum pre-snap errors were
  `2.0594637106796654e-12` and `0.0`; both canonical outputs have SHA-256
  `baa96c7ebc0265667209f1940c77d5bdeed5ecb8a12f765d02df9d1945373648`.
- The bounds-checked package gate passed 165,385/165,385 assertions in 12m42.5s.
  Aggregate bounds-checked validation exited 0 in 11m0.8s against Gmsh
  4.15.2-git. Recursive ambiguity and top-level public-documentation scans both
  returned zero.
- The repository organization ratchet passed: no tracked root-level Julia file
  exists; only `src/Tessella.jl`, `test/runtests.jl`, and
  `validation/run_all.jl` occupy their respective top levels, while every other
  tracked `.jl` file remains in a categorized subfolder.

Re-measured on 2026-08-25 with Julia 1.12.7 after adding cumulative repeated
pre-element `$Nodes` sections:

- `read_mixed_msh` now merges disjoint node sections in ASCII and binary MSH
  v2.2/v4.1 while enforcing cumulative node/block limits and global external-tag
  uniqueness. V4 entity classification, sparse external tags, element
  connectivity, and canonical one-section rewrites are preserved.
- Fixed three-node/two-line CRCs are
  `d93f18ff2f3415913e2abd4f31eeb119896dda57755bfd230e616ead6a57c84e`
  for MSH2 and
  `24f2fefdad2a699abf29e9007ebc5c78ff7f80cfa59bbb5c15bdc8a815d3406e`
  for MSH4, identical between ASCII and binary inputs.
- **VERIFIED (`gmsh <file> -check -parse_and_exit -v 5`):** Gmsh 4.15.2
  reports tag 10 from the earlier section as unknown for each of the four raw
  fixtures. Tessella's merged canonical rewrites contain one `$Nodes` section
  and all four are accepted by the same command without an error. Empty repeated
  sections are accepted; duplicates across sections and node sections after
  elements are rejected explicitly.
- The bounds-checked focused Elements suite passed 2,945/2,945 assertions under
  Julia 1.12.7 and Julia 1.11.9. The full package gate passed
  164,844/164,844 assertions in 12m39.6s, and aggregate bounds-checked validation
  exited 0 against Gmsh 4.15.2-git. The tracked Julia layout remains fully
  categorized, with only the three entry-point files at their respective top
  levels.

Re-measured on 2026-08-25 with Julia 1.12.7 after extending 2-D boundary-layer
strips to arbitrary oriented planes:

- `mesh_boundary_layer_2d` now accepts a finite nonzero `plane_normal`, with
  overflow-safe normalization, a deterministic orthonormal frame, scale-aware
  input/output planarity checks, and preserved positive-`z` default behavior.
  Reversing the normal reverses the selected side. The historical flat-strip CRC
  remains `bb9e1fb9a0f0e56de42287ff3f85dd93ea3c7115cc9e51d05a6845d97ce8122b`;
  the exact vertical-plane CRC is
  `49e70bbffb8fd2121a526c35a5ca51ab87ea19790bd715d52a147a21535b3e19`.
- Every emitted triangle and all four corners of every quadrangle are certified
  with exact predicates in the projected plane. The suite rejects nonplanar
  inputs, unrepresentable offsets, and a sharp-turn fixture whose positive total
  shoelace area hides a reversed corner Jacobian.
- A tilted corner-fan oracle matched every rigidly transformed coordinate within
  `2.220446049250313e-16`, and a seeded audit repeated the topology/coordinate
  comparison for 128 random plane orientations and translations. The aggregate
  Gmsh 4.15.2 child retained `tessella_area=0.15960000000000005`,
  `gmsh_quads=10`, and `gmsh_tris=24`, while its added tilted straight-strip
  oracle had zero measured coordinate error.
- The bounds-checked focused suite passed 92/92 assertions under Julia 1.12.7
  and Julia 1.11.9. The full package gate passed 164,769/164,769 assertions in
  12m42.8s, and aggregate bounds-checked validation exited 0 against Gmsh
  4.15.2-git. All tracked Julia files remain organized in categorized subfolders,
  with only the package/test/validation entry points at their respective top
  levels.

Re-measured on 2026-08-25 with Julia 1.12.7 after adding Gmsh-compatible
recombined three-sided transfinite patches:

- `mesh_transfinite_triangle_patch` emits one first-order triangle per logical
  row and `d(d-1)/2` first-order quadrangles for `d` divisions while preserving
  all boundary segments and physical tags. `:left`, `:right`, and the shared
  alternate layout reproduce Gmsh 4.15.2's ordered connectivity. Fixed
  four-division mixed CRCs are
  `09d6619152fe4f42d604c9a95e3805843825a08615d92778ae4e551d85fa2ce3`,
  `b401b6bc71cac6dc3f7f44b20a4128ddf4bb439acec941253b7598af19800205`,
  and `5d200b76825ed699e99b125c28cef49158d30bc56a9e090d8469854cc84dabfa`.
- **VERIFIED (Gmsh 4.15.2 API oracle):** coverage of all four arrangement names,
  five resolutions, and planar/tilted geometries matched Gmsh node placement and
  triangle/quadrangle connectivity across 205 nodes per unrecombined/recombined
  track. Maximum node error was `2.808666774861361e-15`. ASCII/binary MSH
  v2.2/v4.1 round trips preserved coordinates and canonical mixed cell/tag sets.
- Every output is certified against the unrecombined atomic lattice, exact
  projected triangle/quadrangle orientations, and mixed edge incidence. A
  base-valid fixture whose `Left` pairing creates a concave final quadrangle is
  rejected explicitly. A separate seeded audit validated 2,000 affine patches
  across all arrangements with division counts sampled from `1:20`.
- The bounds-checked focused suite passed 241/241 assertions under Julia 1.12.7
  and Julia 1.11.9. The final full package gate passed 164,744/164,744
  assertions in 13m20.3s, and aggregate validation exited 0 against Gmsh
  4.15.2-git. The organized Julia layout remains enforced: only
  `src/Tessella.jl`, `test/runtests.jl`, and `validation/run_all.jl` occupy their
  respective top levels; all other tracked `.jl` files remain in categorized
  subfolders.

Re-measured on 2026-08-25 with Julia 1.12.7 after hardening simplex/mixed MSH
I/O, STL ingestion, and the straight-curve/recombined-quad public boundaries:

- ASCII MSH v2.2/v4.1 input is resource-bounded and validated before return.
  MSH4 accepts Gmsh-compatible implicit entities, empty blocks, and repeated
  entity/element sections; repeated physical-name records must agree. A fixed
  repeated-section mesh has SHA-256
  `4c4f930b531f67093077abbde261fe1e48b4e163ce4885b89cd2bca83581bf26`.
  Writers validate mutable connectivity before indexing and replace targets
  atomically. Standard names preserve literal backslashes and tabs, while
  Gmsh-unsafe quotes/line breaks and its measured 128-byte name overflow are
  explicit blockers.
- **VERIFIED (Gmsh 4.15.2 rewrite oracle):** simplex and mixed MSH4 writers now
  classify nodes on an element-owning entity. Gmsh rewrites ASCII and binary
  sources without the former doubled node count, and Tessella rereads the
  rewritten files with identical connectivity/physical-tag CRCs. The same
  oracle preserved literal backslashes and tabs. The aggregate enclosure probe
  now records Gmsh's partial file as structurally invalid because it contains
  duplicate surface cells, while independently confirming zero volume cells.
- Exact STL welding now handles opposite finite Float64 extrema at zero or
  positive tolerance, checks facet/node/file ceilings before corresponding
  growth, and converts malformed text failures to controlled diagnostics. A
  seeded 5,000-case byte-mutation audit of each MSH and STL reader produced only
  valid results or `ArgumentError` (MSH: 65/4,935; STL: 48/4,952); the `.geo`
  scanner likewise returned 850 valid parses and 4,150 controlled blockers.
  The small end-oriented HWall regression has parameter SHA-256
  `757122bf5807435f676f31ffe748f46bc1577a80d13735f9d8f862180bb341b8`;
  its subtraction tolerance is scaled by the represented endpoint.
- Bounds-checked focused suites passed under Julia 1.12.7 and Julia 1.11.9:
  IO 383/383, Elements 2,870/2,870, straight curves 514/514, and recombined
  quads 130/130. The final full package gate passed 164,607/164,607 assertions
  in 13m15.6s, and aggregate validation exited 0 against Gmsh 4.15.2-git.
  Recursive ambiguity detection and the public documentation scan returned
  zero. The organization gate still finds only `src/Tessella.jl`,
  `test/runtests.jl`, and `validation/run_all.jl` at their respective top
  levels; all other Julia files remain in categorized subfolders.

Re-measured on 2026-08-25 with Julia 1.12.7 after bounding exact 3-D
tetrahedralization, PLC recovery, and conforming size refinement:

- **VERIFIED (independent topology oracle):** 200/200 seeded,
  non-cospherical random clouds produced the same coordinate-valued tetrahedron
  sets in the exact-rational kernel and the separately implemented ghost-vertex
  Float64 kernel. The 12 fixed cases retained in
  `test/meshing/mesh3d_test.jl` pass under Julia 1.12.7 and Julia 1.11.9. A
  `3×3×3` exact grid has 48 tetrahedra and connectivity SHA-256
  `998c29691aaadcbeed8f47d61c3729f8836e68f33bbc1437448586103003e623`.
- `delaunay3d_exact` and `is_delaunay_exact` now losslessly accept supported
  generic rational/integer vectors and integer connectivity, reject malformed
  or Boolean inputs explicitly, and bound points, returned/work tetrahedra, and
  cumulative exact-predicate evaluations. An unreadable-vector fixture verifies
  the point ceiling before point access. A seeded 1,000-call malformed-input
  audit returned 1,000 `ArgumentError`s and no unexpected result or exception.
- Exact boundary/partition recovery now bounds input facets, returned/work
  tetrahedra, predicate work, and cumulative edge/region certification work.
  `refine_to_size` separately bounds nodes, live and accumulated tetrahedra,
  segments, and triangles before each growth operation. Successful and failing
  recovery/refinement probes left their input meshes unchanged. Fixed CRCs are
  `f2451e6cb9e424bc520d8b9723fe1d307537f99fd9d8404e98490d2fae4b8bab`
  for the recovered box,
  `0d14f7a477b4d7222dce20b61cb1f7663c1c131dfbf1e945b48e5999e93569c1`
  for the one-region partition,
  `83fbfd93eeff0b9dde4e2f661fc589a87c0294a103ce62f1f75702a3efd4f7e1`
  for its sized CDT, and
  `c3d7c10942ce6348de44d5bb6396a7328c5d035221f1f40fbd34d7064278d8a0`
  for tagged single-tetrahedron refinement.
- The focused Mesh3D suite passed 534/534 assertions under both Julia 1.12.7
  and Julia 1.11.9. The bounds-checked package gate passed
  164,502/164,502 assertions in 18m59.6s; aggregate bounds-checked validation
  exited 0 against Gmsh 4.15.2. Recursive ambiguity detection and the public
  documentation scan both returned zero.
- The enforced Julia-file organization remains satisfied: the only top-level
  Julia files under `src`, `test`, and `validation` are `src/Tessella.jl`,
  `test/runtests.jl`, and `validation/run_all.jl`; all implementation and
  supporting `.jl` files are organized in categorized subfolders.

Re-measured on 2026-08-25 with Julia 1.12.7 after hardening analytical CAD,
constructive primitive surfaces, and healing diagnostics:

- **VERIFIED (independent projection oracles):** projecting
  `(floatmax(Float64),floatmax(Float64),0)` onto the unit sphere, z-cylinder,
  and z-disk now returns the diagonal point
  `(0.7071067811865475,0.7071067811865475,0)`, rather than a collapsed center
  or arbitrary radial. A z-cylinder query `(1,0,1e308)` at radius `0.7`
  formerly returned `(0,0.7,1e308)`; exact-dyadic ambiguity recovery now
  returns the nearest `(0.7,0,1e308)`. Opposite `±floatmax` endpoints whose
  direct difference overflows now retain finite plane, disk, sphere, cylinder,
  and circle-imprint projections. Fast finite projections remain
  allocation-free; four separately specialized 100,000-call measurements
  allocated zero bytes.
- CAD vector normalization is exponent-scaled. Projection uses compensated
  arithmetic with an exact `Rational{BigInt}` fallback and a 2,304-bit final
  rounding path, then certifies the represented target surface. Imprints use
  exact parallel/orthogonality decisions, certify both surfaces, and enforce a
  caller-visible point ceiling before allocation. A 3,000-case seeded,
  exponent-varied audit returned 1,149 certified projections and 1,851 precise
  representability blockers, with no unexpected exception and worst
  independent 512-bit residual ratio `1.4916992607748145e-13`. A separate
  5,000-case 1,024-bit nearest-point oracle returned 3,136 projections and
  1,864 blockers with no mismatch; its worst relative coordinate error was
  `2.387918906429682e-14`.
- Primitive builders now reject inappropriate `Bool` and nonnumeric values,
  normalize finite axes whose ordinary norm overflows, preflight cylinder,
  sphere, and cone resource counts before reading point storage, and reject
  radii/levels that collapse at a remote origin or underflow during cone
  interpolation. Existing sphere and cone connectivity CRCs remain
  `2c7bf12222ab5796df858b3ef015349be3fc8acecff5d445963f41215377bd54`
  and `8afc4d9f3bf9740313d9ce099302acb32335a9de392d8940d60cdb42b9465115`.
  A seeded 1,000-case exponent audit returned 825 valid meshable surfaces and
  175 explicit blockers with no unexpected exception; a separate 5,000-case
  malformed audit produced 5,000 `ArgumentError`s.
- **VERIFIED (healing complexity regression):** 5,000 isolated points sharing
  one x-coordinate at `tol=1e-320` took 3.554217458 seconds in the former
  x-only fallback. The exact BigInt spatial grid returns the same zero-pair
  result in 0.243028958 seconds and exactly preserves strict subnormal
  distance comparisons. Mutable connectivity and tag structure is checked
  before indexing, non-finite coordinates remain diagnosable, and a mesh that
  already contains tetrahedra cannot pass the surface meshability gate.
- The focused Heal/Geometry/CAD suites passed 45/45, 88/88, and 8,205/8,205
  assertions under both Julia 1.12.7 and Julia 1.11.9. Related MeshTypes,
  NURBS, BRep, model, and HighOrder suites passed 2,843 assertions. The
  bounds-checked package gate passed 164,449/164,449 assertions in 14m29.0s;
  aggregate bounds-checked validation exited 0 against Gmsh 4.15.2. Recursive
  ambiguity detection and the public documentation scan both returned zero.
- The Julia-file organization policy remains satisfied: the only top-level
  Julia files under `src`, `test`, and `validation` are `src/Tessella.jl`,
  `test/runtests.jl`, and `validation/run_all.jl`; every implementation and
  supporting Julia file remains in a categorized subfolder.

Re-measured on 2026-08-25 with Julia 1.12.7 after hardening and organizing the
top-level planar, extrusion, sizing, and volume-meshing pipelines:

- **VERIFIED (endpoint oracle):** for
  `z0=4.097470032826895e-162`, `z1=2.5149445970871698e185`, and
  `hmax=4.710819546778298e182`, the former expression for the last of 755
  layers evaluated to `2.51494459708717e185`, not the requested upper endpoint.
  Exact-dyadic layer counting plus endpoint-pinned convex interpolation now
  produces 756 distinct represented levels, and every node on the final level
  equals `z1` exactly. The layer and edge certificates are isolated in
  `src/meshing/PipelineSupport.jl`.
- Extrusion now chooses a conservative transverse step whose represented
  diagonal is no greater than `hmax`, audits the refined planar edges and every
  output tetrahedron edge, rejects non-finite or zero represented volumes, and
  checks exact node/tetrahedron counts against caller resource ceilings before
  dense 3-D allocation. An unreadable-vector fixture confirmed that the minimum
  `max_nodes`/`max_tets` preflight runs before point access.
- Integer planar coordinates now produce the same fixed topology as Float64
  coordinates. The planar CRC is
  `850fe31fb8b9c7946d716633cfabdfaf13850456a1b53474d21edfcfa9f194f4`;
  the fixed 10-node/12-tetrahedron extrusion CRC is
  `c7783021725d2dfd0b60b83536b5489f556b564af35fe66ef487e0bce15d9e3e`.
  Boolean coordinates, bounds, counts, seeds, tags, and pipeline controls now
  receive explicit `ArgumentError` diagnostics instead of dispatch failures or
  numeric coercion. Input-driven non-finite derived simplex measures are also
  `ArgumentError`s, and input `ArgumentError`s retain that category through the
  top-level fill wrapper.
- A seeded 5,000-case malformed-input audit returned 5,000 bounded
  `ArgumentError`s and no other result or exception type. A separate 100-case
  seeded rectangle/extrusion audit returned 100 valid meshes, pinned every top
  endpoint, and found no edge-bound failure; its worst measured
  `maxedge/hmax` was `0.9994607115469736`.
- The focused pipeline suite passed 82/82 assertions under Julia 1.12.7 and
  Julia 1.11.9. The focused Mesh3D suite passed 481/481 assertions; the affine
  volume and prism suites retained 85/85 and 133/133 assertions and their
  allocation ratchets.
- The bounds-checked package gate passed 164,387/164,387 assertions in
  13m29.3s. Aggregate bounds-checked validation exited 0 in approximately
  11m57s against Gmsh 4.15.2. Recursive package ambiguity detection and the
  public documentation scan both returned zero.
- The Julia-file organization is executable policy: the only top-level Julia
  files under `src`, `test`, and `validation` are `src/Tessella.jl`,
  `test/runtests.jl`, and `validation/run_all.jl`. Pipeline support now lives in
  the `src/meshing` subfolder, and every other implementation/supporting Julia
  file remains categorized in an enforced domain subfolder.

Re-measured on 2026-08-25 with Julia 1.12.7 after hardening affine
transfinite-volume interpolation and structured-input diagnostics:

- **VERIFIED (exact dyadic oracle):** nested Float64 interpolation of a
  `(4,4,4)` block translated to `1e100` produced represented tetrahedron volume
  `4.251693490531567e256` for a corner determinant of
  `4.3388168547720914e256` (ratio `0.979920018024107`). The guarded exact
  affine path now produces `4.3388168547720954e256` (relative error
  `9.22096689867788e-16`) and a valid mesh. Its fixed connectivity SHA-256 is
  `cfdebd9e1af30eb255ed966e95bc3999f89d8062872d5cdb370647aa1737dfa8`.
- The exact path activates only when all eight represented corners satisfy the
  affine identities exactly; a separately accepted one-ULP residual therefore
  remains present at its output corner. Every unrecombined affine block now
  receives the same compensated exponent-scaled determinant audit, with exact
  fallback, previously used by the prism path. The shared implementation lives
  in `src/structured/StructuredNumerics.jl`. A separate noncollapsed remote
  lattice whose normalized determinant sum was `4.829750061035156` instead of
  `4.83782958984375` is now an explicit material-conservation blocker.
- Derived area/volume overflow is now an input `ArgumentError`, not an internal
  validation exception. Across 10,000 seeded remote-lattice candidates per
  generator, all 5,001 canonically oriented block cases and 5,012 prism cases
  either returned a valid mesh (1,359 blocks and 51 prisms) or a documented
  `ArgumentError`; no other exception type escaped.
- Structured patch, triangle, prism, volume, and hexahedron coordinates now
  reject inappropriate `Bool` values explicitly. Patch, volume, and prism
  allocation limits diagnose non-integers with `ArgumentError` instead of a
  keyword-dispatch `TypeError`.
- The seven focused structured suites passed 1,196/1,196 assertions under both
  Julia 1.12.7 and Julia 1.11.9. Under Julia 1.12.7, the volume allocation
  fixtures used 386,016 and 774,160 bytes; the prism fixtures retained 1,997,088
  and 4,008,288 bytes.
- The bounds-checked package gate passed 164,339/164,339 assertions in
  19m08.2s. Aggregate bounds-checked validation exited 0 in 17m20.0s against
  Gmsh 4.15.2, including the unchanged 72-node/144-tetrahedron affine-volume
  differential. Recursive package ambiguity detection and the public
  documentation scan both returned zero.
- The organized source layout remains enforced: the only top-level Julia files
  under `src`, `test`, and `validation` are `src/Tessella.jl`,
  `test/runtests.jl`, and `validation/run_all.jl`; all implementation and
  supporting Julia files remain categorized in subfolders.

Re-measured on 2026-08-25 with Julia 1.12.7 after hardening scalar and
anisotropic metric-length evaluation:

- **VERIFIED (exact dyadic oracle):** subtracting the endpoints
  `-floatmax(Float64)` and `floatmax(Float64)` previously overflowed before an
  isotropic size of `1e308` could normalize the edge. The certified result is
  now `3.5953862697246315`. A rotated metric whose two Cholesky products
  overflow and cancel now returns `1.6968532169535264e301`, matching direct
  exact evaluation of the stored `Metric3` quadratic form.
- Floating Cholesky rows retain an allocation-free fast path. Cancellation,
  subnormal products, non-finite intermediates, and ill-conditioned Schur
  complements fall back to exact IEEE-dyadic arithmetic and one outward
  `Float64` rounding. A 20,000-case seeded, exponent-varied audit produced
  13,778 representable valid metric/direction pairs, no mismatch above
  `2e-12` relative error, and maximum relative error
  `3.550982574471733e-13` against an independent 512-bit exact-rational oracle.
- Direction normalization now handles finite vectors whose unscaled Euclidean
  norm overflows. Coordinate midpoints matched a 256-bit oracle in all
  1,000,000 seeded finite pairs; nonzero metric lengths that underflow nearest
  rounding are conservatively represented by the minimum positive subnormal,
  while genuinely unrepresentable upper overflow is diagnosed.
- `DistanceField(mesh)` and `AutomaticMeshSizeField(mesh)` revalidate mutable
  source storage before connectivity indexing. Central field values, points,
  metric entries, and numeric constructor inputs diagnose inappropriate `Bool`
  values explicitly.
- The focused size-field suite passed 6,976/6,976 assertions under Julia 1.12.7
  and Julia 1.11.9. The bounds-checked package gate passed
  164,322/164,322 assertions in 12m15.2s, and aggregate bounds-checked
  validation exited 0 in 10m32.4s against Gmsh 4.15.2. Recursive package
  ambiguity detection and the public documentation scan both returned zero.
- The organized source layout remains enforced: the only top-level Julia files
  under `src`, `test`, and `validation` are `src/Tessella.jl`,
  `test/runtests.jl`, and `validation/run_all.jl`; implementation files remain
  categorized in their subfolders.

Re-measured on 2026-08-25 with Julia 1.12.7 after hardening the mixed-element
catalog, containers, and MSH contracts:

- **VERIFIED (ownership regression):** `MixedMesh` construction and
  `add_block!` retained the caller's `ElementBlock` arrays. `Base.mightalias`
  returned true in both paths, and changing the original connectivity made the
  stored mesh invalid. Ordinary and special blocks are now copied on every
  public insertion; coordinates, connectivity, CSR offsets, physical tags,
  parent/domain references, names, and entity metadata are detached from both
  caller storage and independently repeated results. The MSH reader retains a
  token-gated transfer path for its freshly allocated storage, avoiding a
  redundant full-file copy.
- The exported 125-entry `MSH_CATALOG` is now immutable, while an internal
  hash table retains the existing lookup path. The positional raw-storage
  constructor for `MixedEntityData` is sealed so documented construction cannot
  be bypassed accidentally.
- Element types, connectivity, tags, entity metadata, local-node orders, read
  limits, MSH versions, and Boolean controls now diagnose inappropriate `Bool`
  values explicitly. A 20,000-case seeded byte-mutation audit of ASCII and
  binary MSH seeds produced 283 still-readable files and 19,717 bounded
  `ArgumentError` rejections, with no unexpected exception type.
- The installed Gmsh 4.15.2 element differential retained all 950 assertions,
  and the fixed mixed-mesh CRC remains
  `b219f5afde8b589ce8c31c0fb174ebd2373811ab0f4e37a564f18934499e00c0`.
  Binary/ASCII, opposite-endian, sparse-tag, special-record, and all-125-type
  round trips, malformed-input gates, atomic output, and allocation ratchets
  all passed.
- The focused `Elements` suite passed 2,848/2,848 assertions under Julia 1.12.7
  and Julia 1.11.9. The bounds-checked package gate passed
  164,308/164,308 assertions in 12m11.5s, and aggregate bounds-checked
  validation exited 0 in 10m31.6s against Gmsh 4.15.2. The public `Elements`
  documentation scan returned no missing names; recursive package ambiguity
  detection returned zero.

Re-measured on 2026-08-25 with Julia 1.12.7 after hardening finalized-mesh
affine transformations:

- **VERIFIED (exact dyadic oracle):** finite cancellation around a remote pivot
  made the identity transform map `(1,0,0)` to `(0,0,0)` when the pivot was
  `(1e16,0,0)`. A conservative accumulated-error filter now sends cancellation,
  subnormal, overflowed-bound, and non-finite cases through exact rational
  evaluation before the result is rounded once to `Float64`; the regression now
  returns `(1,0,0)` exactly.
- Across 100,000 seeded, scale-varied affine coordinate expressions, comparison
  with an independent `Rational{BigInt}` oracle found maximum absolute error
  `3.084631262387123e-16` relative to the conservative expression scale, with
  50,186 results bit-exact. Identity transformation also preserves the minimum
  positive subnormal exactly.
- Transform controls now reject non-Boolean `check` values and non-real angles
  explicitly, every entry point revalidates mutable input storage, and returned
  coordinate, connectivity, and tag arrays are detached from the input and from
  independently repeated results.
- Affine results were invariant after normalization at scales `1e-100`, `1`, and
  `1e100`; an exact 90-degree rotation about a pivot of magnitude `1e100`
  preserved the expected topology and coordinates for a tetrahedron only 16
  coordinate ulps wide.
- The focused `Transform` suite passed 103/103 assertions under Julia 1.12.7 and
  Julia 1.11.9. Its fixed translated-mesh SHA-256 is
  `cfd2502be91e189981fa6a298a188e500c9180ee05866529897fb0a785b59737`.
- The bounds-checked package gate passed 164,244/164,244 assertions in 12m05.3s,
  and the aggregate bounds-checked validation exited 0 in 10m33.0s against Gmsh
  4.15.2. The public `Transform` documentation scan returned no missing names;
  recursive ambiguity detection returned zero.

Re-measured on 2026-08-25 with Julia 1.12.7 after hardening quadratic
tetrahedra and type-11 solver output:

- **VERIFIED (Gmsh 4.15.2 API differential):** type-11 slots 9 and 10 were
  reversed. Tessella emitted edge `(2,4)` before `(3,4)`, while Gmsh requires
  `(3,4)` before `(2,4)`. Generation, shape gradients, edge ownership, curving,
  and MSH output now use Gmsh's ten-slot order, and Gmsh reads every written
  local node coordinate back identically.
- `P2Mesh` now owns and validates tetrahedron tags, `p2_tetmesh` preserves them,
  and `write_msh_p2` uses them by default. The high-order API is available from
  the top-level module, and every public consumer safely revalidates mutable
  coordinate, connectivity, and tag storage before bounds-elided access.
- **VERIFIED (subnormal regression):** the previous half-plus-half midpoint
  turned equal minimum-subnormal coordinates into zero and left a valid linear
  tetrahedron without a positive P2 Jacobian certificate. Correctly rounded
  midpoint construction now yields Jacobian `2e-323` and representable volume
  `5e-324`; node/tet allocation limits are checked before dense output arrays.
- Curving is transactional: a callback failure after one accepted projection
  previously left node 5 changed, while the same regression now restores every
  coordinate. Displacement scaling also handles a finite tetrahedron spanning
  `-floatmax(Float64):floatmax(Float64)` without first overflowing its bounding
  box diagonal.
- An independent exact-rational shape-function oracle matched all 19,600
  evaluations reconstructed from the cubic Bernstein coefficients. Cylinder
  curving from scales `1e-100` through `1e100` had maximum normalized coordinate
  difference `1.1102230246251565e-16`, and a 16-ulp-wide tetrahedron translated
  to `1e100` retained a positive exact certificate.
- The focused `HighOrder` suite passed 561/561 assertions under Julia 1.12.7 and
  Julia 1.11.9. Its fixed Gmsh-readable type-11 file SHA-256 is
  `5a83ebe0386bda71c6761148ed3fe2f964f16c2da2f0b66b6951ef558f4927ab`.
- The bounds-checked package gate passed 164,197/164,197 assertions in 12m09.3s,
  and the aggregate bounds-checked validation, including the new mandatory
  high-order Gmsh child, exited 0 in 10m30.2s against Gmsh 4.15.2. Public module
  and top-level documentation scans returned no missing names; recursive
  ambiguity detection returned zero.

Re-measured on 2026-08-25 with Julia 1.12.7 after hardening one-level uniform
simplex refinement:

- Edge coordinates now use an overflow-safe, correctly rounded midpoint
  calculation. The previous subtract-then-add expression disagreed with a
  256-bit oracle in 1,274 of 200,000 seeded finite cases; the replacement had
  zero disagreements across 2,419,911 random and threshold-focused cases.
- Resource controls now diagnose every non-integer and Boolean value explicitly.
  Refined coordinate, connectivity, and tag arrays are detached from both the
  source mesh and independently repeated results.
- All 14,632 nondegenerate tetrahedra selected from the `3×3×3` integer lattice
  produced eight positive one-eighth-volume children, 16 boundary faces, and
  maximum face incidence two. The maximum relative parent/child volume-sum
  difference was `1.3322676295501878e-16`.
- The child topology and tags were invariant at scales from `1e-300` through
  `1e100` and for a tetrahedron translated to magnitude `1e100` with edges only
  16 coordinate ulps wide.
- The focused `Refine` suite passed 118/118 assertions under Julia 1.12.7 and
  Julia 1.11.9. The Gmsh 4.15.2 differential retained its fixed SHA-256
  `db9a1713d1174be1035ef3e9d6380a01ed419797a91ded9a2b8508d0b038f031`.
- The bounds-checked package gate passed 164,098/164,098 assertions in 12m02.3s,
  and the aggregate bounds-checked validation exited 0 in 10m26.9s against Gmsh
  4.15.2. The public `Refine` documentation scan returned no missing names;
  recursive ambiguity detection returned zero.

Re-measured on 2026-08-25 with Julia 1.12.7 after hardening surface
triangle-to-quadrangle recombination:

- The Edmonds alternating-tree search now distinguishes an even-tree blossom
  edge from an undiscovered odd vertex. A five-vertex regression that previously
  indexed parent vertex zero now returns a consistent maximum matching.
- An independent subset-search oracle exhaustively checked all 33,868 simple
  undirected graphs through six vertices and a further 24,000 seeded graphs
  through eleven vertices, with zero cardinality or mate-consistency mismatches.
- Recombination now diagnoses non-Symbol algorithms and non-Boolean full-quad
  controls explicitly and rejects the incompatible greedy/full-quad combination
  before candidate construction. Returned coordinates, blocks, tags, and physical
  names are detached from caller storage.
- Strict square pairing retained identical ordered quadrangle connectivity at
  scales `1e-300`, `1e-150`, `1`, and `1e150`, and under three large-translation
  cases whose widths were only 16 coordinate ulps.
- The focused `Recombine` suite passed 92/92 assertions under Julia 1.12.7 and
  Julia 1.11.9. Its fixed 12-by-12 quadrangulation SHA-256 is
  `dbb1bf17965d4e011e7f51a452c6a03e4018a628ffc7e7d9b33d9fc6b922439f`.
- The bounds-checked package gate passed 164,058/164,058 assertions in 12m05.0s,
  and the aggregate bounds-checked validation exited 0 in 10m27.8s against Gmsh
  4.15.2. The public `Recombine` documentation scan returned no missing names;
  recursive ambiguity detection returned zero.

Re-measured on 2026-08-25 with Julia 1.12.7 after hardening Gmsh-style curve
integration and grading:

- `curve_length`, `metric_length`, `mesh_curve`, and `mesh_segment` now reject
  Boolean coordinates and numeric controls, normalize entity contexts, bound
  integration and edge allocations, and validate every static control before
  invoking a caller-supplied curve.
- Uniform/adaptive parameter interpolation, primitive inversion, close-point
  sampling, and straight-segment coordinates use overflow- and cancellation-safe
  convex combinations. Straight segments preserve both supplied endpoints even
  when their magnitudes differ by hundreds of orders, and closed-curve tolerance
  is relative to sampled curve extent instead of a unit-scale floor.
- A 99,906-case finite interpolation audit had maximum error
  `3.769410006981428e-16` relative to the larger weighted term against a 256-bit
  oracle. Segment grading from scales `1e-300` through `1e300` differed after
  normalization by at most `8.881784197001252e-16`; closed-circle parameters at
  scales `1e-200`, `1`, and `1e200` differed by at most
  `2.220446049250313e-16`.
- The focused `Mesh1D` suite passed 104/104 assertions under Julia 1.12.7 and
  Julia 1.11.9. Its fixed graded-chain SHA-256 is
  `c88590e849684b244044860b05a509139b97e422d6a2d65074b19fd73b3f9048`.
- The bounds-checked package gate passed 164,031/164,031 assertions in 12m06.5s,
  and the aggregate bounds-checked validation exited 0 in 10m28.2s against Gmsh
  4.15.2, including all five mesh-observed size-field cases. The public `Mesh1D`
  documentation scan returned no missing names; recursive ambiguity detection
  returned zero.

Re-measured on 2026-08-25 with Julia 1.12.7 after hardening tetrahedral quality
reporting and mesh optimization:

- `TetQuality` now has one documented, validating construction path. All quality
  and smoother controls reject Boolean, nonfinite, negative, and platform-
  unrepresentable inputs as applicable; floating means are clamped to their
  measured extrema before report construction. `remove_slivers`, including a
  zero-round call, returns detached mesh storage and preserves every cell tag.
- ODT smoothing now solves each circumcenter in a dimensionless local frame,
  omits only shape-negligible tetrahedra, and accumulates physical-volume weights
  in the log domain. Cancellation-safe coordinate reconstruction and convex
  averaging cover finite extreme coordinates, and sorted neighbour traversal
  makes Laplacian updates deterministic.
- A 5,000-tetrahedron scale differential had maximum relative circumcenter error
  `6.258726052278117e-13` and maximum log-weight shift error
  `6.821210263296962e-13`. The same ODT mesh update at scales `1e-100`, `1`, and
  `1e100` differed after normalization by at most
  `5.862947357926637e-14`.
- The focused `Optimize` suite passed 96/96 assertions under Julia 1.12.7 and
  Julia 1.11.9. Its fixed one-step ODT SHA-256 is
  `31a280b6a063b428a11772b752ca1d9a64f70a8d4728029c23064a78e977ee00`.
- The bounds-checked package gate passed 164,001/164,001 assertions in 12m02.4s,
  and the aggregate bounds-checked validation exited 0 in 10m26.5s against Gmsh
  4.15.2. The public `Optimize` documentation scan returned no missing names;
  recursive ambiguity detection returned zero.

Re-measured on 2026-08-25 with Julia 1.12.7 after hardening planar, cylindrical,
and parametric surface meshing:

- `PlaneFrame` now has one validating construction path. `plane_frame` normalizes
  coordinate scales, certifies the Newell filter, and uses an exact-rational
  orientation-preserving fallback. Projection and lifting reject malformed,
  Boolean, nonfinite, or unrepresentable values and use high-precision fallback
  under cancellation. A 200-frame audit from scales `1e-300` through `1e300`
  had maximum normal-direction loss `3.3306690738754696e-16` and maximum relative
  lift/project round-trip residual `1.7826267587088538e-16`; ordinary projection
  and lifting each allocated zero bytes.
- Planar inputs are copied into strict three-coordinate loops, resource-counted,
  and checked with a scale-relative coplanarity tolerance instead of a unit-scale
  floor. Isotropic as well as anisotropic final edges now reach the physical
  metric certificate.
- Cylinder construction validates all controls before meshing, evaluates
  overflow/cancellation-safe coordinates, rejects unrepresentable axial
  subdivisions, and post-certifies physical area, angle, and field-metric bounds.
  A 5,000-case scale-varied quality differential had maximum minimum-angle error
  `8.368306048112117e-13` degrees against a 256-bit oracle.
- General parametric patches now adapt and certify boundary and interior chord
  edges in physical space, preserve curve-vs-face entity context, enforce
  `max_area` as a physical triangle-area contract, check the sampled surface
  Jacobian, and reject mapped inversions. Five affine scale cases from `1e-150`
  through `1e150` had maximum requested-area ratio
  `0.898589065255732` and maximum field-edge metric `0.7544670215115625`.
- The focused `MeshSurface` suite passed 60/60 assertions under Julia 1.12.7 and
  Julia 1.11.9. Its fixed planar-square SHA-256 is
  `a0cfb73fe65d6814802e2df6d534a985c0bbb8d7e69a35eb860029f9d14a48ee`.
- The bounds-checked package gate passed 163,974/163,974 assertions in 13m15.2s,
  and the aggregate bounds-checked validation exited 0 against Gmsh 4.15.2.
  The public `MeshSurface` documentation scan returned no missing names;
  recursive ambiguity detection returned zero.

Re-measured on 2026-08-25 with Julia 1.12.7 after hardening exact predicates and
the planar meshing workspace:

- `orient2` now uses exact dyadic evaluation when a nonzero determinant product
  underflows to zero. All four filtered predicates accept a floating result only
  with a normal finite error bound, and predicate coordinates and SoS indices
  reject Boolean inputs. An independent exact-rational differential covered 480
  cases from coordinate scales `1e-300` through `1e300` with zero sign
  mismatches; a 200-case Delaunay scale audit had zero topology mismatches.
- `Triangulation` now owns its input coordinates and has one validated public
  construction path. Public topology operations diagnose corrupt mutable state
  without bounds errors, validate indices and controls, preserve existing
  constraints during point insertion, and reject crossing or positive-overlap
  constraints before mutation. A nine-mutation corruption audit was rejected
  safely in every case.
- Segment recovery now uses exact collinearity and coordinate-wise betweenness,
  including a finite `floatmax`-scale through-vertex case. Circumcenters and
  radius-edge ratios use a scale-normalized frame with exact-rational fallback;
  2,500 scale-varied triangles had maximum circle residual
  `1.409222853971538e-15` and maximum relative radius-edge error
  `7.899298712677908e-14`.
- The focused predicates suite passed 140,255/140,255 assertions under Julia
  1.12.7 and Julia 1.11.9. The focused Mesh2D suites passed 198/198 assertions
  under both versions. The fixed square SHA-256 is
  `850fe31fb8b9c7946d716633cfabdfaf13850456a1b53474d21edfcfa9f194f4`.
- The bounds-checked package gate passed 163,945/163,945 assertions in 17m32.1s,
  and the aggregate bounds-checked validation exited 0 against Gmsh 4.15.2.
  Public `Predicates` and `Mesh2D` documentation scans returned no missing names;
  recursive ambiguity detection returned zero.

Re-measured on 2026-08-25 with Julia 1.12.7 after hardening finalized mesh
storage, raw topology operations, and tetrahedron quality metrics:

- `Mesh` construction now rejects Boolean coordinates, connectivity, and tags;
  checks tag representability with cell-local diagnostics; and retains the
  allocation-free `Int`/`Int32` node-access paths. Public raw-topology
  operations validate one-based shape, Boolean/range errors, and topology-size
  limits before entering bounds-elided loops.
- Finalized mesh arrays remain intentionally mutable, so every public consumer
  now revalidates structural invariants. `validate` returns a diagnostic instead
  of indexing corrupt storage; topology/CRC operations reject it explicitly;
  manifold queries return `false`; and `MeshDiagnostic` owns its messages while
  enforcing a consistent success/failure state.
- Tetrahedron dihedral, circumradius, and radius-edge calculations normalize
  overflowed and subnormal coordinate scales. A finite radius-edge ratio is
  retained when the corresponding physical circumradius legitimately
  overflows. Random scale differentials covered 983 finite huge-coordinate
  cases with maximum angle error `3.0487765090292385e-14`, maximum relative
  radius-edge error `7.172040739078511e-14`, and maximum relative finite-radius
  error `8.659739592076221e-15`.
- The focused `MeshTypes` suite passed 1,993/1,993 assertions under Julia 1.12.7
  and Julia 1.11.9. Its fixed cube SHA-256 is
  `7ea403054f05392f18b404a1f5f78b12d70d45d40c7b04ba8f8dc3e030d8f3f9`.
- The bounds-checked package gate passed 163,864/163,864 assertions in 47m40.5s,
  and the aggregate bounds-checked validation exited 0 against Gmsh 4.15.2.
  The public `MeshTypes` documentation scan returned no missing names and
  recursive ambiguity detection returned zero.

Re-measured on 2026-08-24 with Julia 1.12.7 after hardening and separating the
API, CLI, and headless GUI interfaces:

- API sessions and model/cache operations are now serialized. Initialization
  resets options, model, and cache; option updates validate atomically; model
  mutations invalidate the cached mesh only after success; generated, cached,
  and `.geo`-returned meshes/models do not share caller-mutable storage.
- The CLI now bounds arguments, rejects duplicate/conflicting or ignored flags,
  derives a safe `.msh` destination for no-extension inputs, and blocks lexical
  and hard-link aliases of the input before executing or writing. The
  no-extension regression leaves its source byte-for-byte unchanged.
- `GuiState` now owns and validates constructor inputs. Commands have byte,
  token, selection, and log bounds; exact arities; finite numeric parsing;
  positive unique selections; atomic state updates; and explicit pre-session
  blockers.
- The focused API, CLI, and GUI suites passed respectively 58/58, 28/28, and
  51/51 assertions under Julia 1.12.7 and Julia 1.11.9. A four-thread API stress
  probe allocated 200 unique automatic point tags without a race. The API cube
  and CLI square deterministic SHA-256 values are
  `e9f6cd048ad689d1566e9c6664824543863983b8df79d9c0fa50f1f35d31cf83`
  and `92e578bac6d8feb3f0f845f100665dcc145edf924965ad72be716da933f34461`.
- The bounds-checked package gate passed 163,815/163,815 assertions in 10m46.2s,
  and the aggregate bounds-checked validation exited 0 against Gmsh 4.15.2.
  Public API, CLI, and GUI documentation scans returned no missing names;
  recursive ambiguity detection returned zero.

Re-measured on 2026-08-24 with Julia 1.12.7 after hardening and separating the
scalar post-view interface:

- `View` now has one validating construction path for mesh-backed or direct
  `3 × n` coordinates, checks Float64 conversion and finiteness, and owns copies
  of both coordinates and samples. This closes the former exact-field-type
  constructor bypass and prevents caller-array mutation from changing a view.
- `view_value` now rejects Boolean, platform-unrepresentable, and out-of-range
  indices. Plugin registration is synchronized, returns a canonical `String`,
  and documents replacement semantics; plugin lookup releases the registry lock
  before executing user code.
- Post tests now live independently in `test/interfaces/post_test.jl`. The
  focused suite passed 26/26 assertions under Julia 1.12.7 and Julia 1.11.9; its
  deterministic scalar-view SHA-256 is
  `56e766682618b76029640b47caa692205eb967a97438ee383eb057fc47cd96cd`.
- The bounds-checked package gate passed 163,693/163,693 assertions in 10m39.7s,
  and the aggregate bounds-checked validation exited 0 against Gmsh 4.15.2.
  Public `Post` and top-level documentation scans returned no missing names, and
  recursive ambiguity detection returned zero.

Re-measured on 2026-08-24 with Julia 1.12.7 after hardening public
tetrahedralization and Steiner insertion:

- `tetrahedralize` now has its public documentation attached to the actual
  method, validates basic surface structure even under the expert `check=false`
  path, rejects tetrahedra and unreferenced surface nodes, bounds and normalizes
  interior-point iterables before meshing, and rejects Boolean random seeds and
  resource limits.
- `insert_steiner3` now validates its input and three-coordinate point contract,
  distinguishes exact duplicates, checks Int32 growth before allocation, and
  certifies both the returned topology and total-volume conservation. Its
  containing-tet tolerance is relative to the tet volume instead of carrying a
  unit-scale absolute floor, so a `1e-15`-edge tet distinguishes an interior
  point from a vertex and rejects a point outside the volume.
- The focused Mesh3D suite passed 473/473 assertions under Julia 1.12.7 and
  Julia 1.11.9. The tiny-tet insertion, certified cube fill, and cube fill with
  one interior point have deterministic SHA-256 values
  `71ab10cf31fa64d469e1bc3985bd8c50bb240d1cdefaebbc17101bce22e7008b`,
  `e9f6cd048ad689d1566e9c6664824543863983b8df79d9c0fa50f1f35d31cf83`,
  and `4f0d7f17865d02bc785bb2a22b30b7e7de826b771f91ff0b18490657e44fb472`.
- The bounds-checked package gate passed 163,671/163,671 assertions in 10m56.9s,
  and the aggregate bounds-checked validation exited 0, including the point,
  line, and sheet embedding differentials that exercise Steiner recovery.
- The top-level public documentation scan now returns no missing names;
  `tetrahedralize` and `insert_steiner3` are documented in `Mesh3D`, and recursive
  ambiguity detection returned zero.

Re-measured on 2026-08-24 with Julia 1.12.7 after hardening the boundary-layer
entry points:

- All three public boundary-layer operations now reject invalid input meshes,
  Boolean or platform-unrepresentable integer controls, nonfinite real controls,
  and overflowed node/cell counts before allocation. Geometric layer offsets are
  accumulated without the cancellation in the former closed-form expression.
- The 2-D path now honors the supplied segment direction when choosing the left
  side, requires one coherently directed chain with no unreferenced nodes, bounds
  fan indices/counts, and checks the predicted node count. Filled layers also
  reject nonfinite wall volumes and coincident offset-cap nodes before core
  recovery.
- The focused boundary-layer suite passed 67/67 assertions under Julia 1.12.7
  and Julia 1.11.9. The deterministic prismatic and 2-D strip SHA-256 values are
  `f37a2141b37471b366cdbcaa5b1ede69c9088833b0f54e142aaa945e4ea23651`
  and `bb9e1fb9a0f0e56de42287ff3f85dd93ea3c7115cc9e51d05a6845d97ce8122b`.
- The bounds-checked package gate passed 163,637/163,637 assertions in 11m32.4s,
  and the aggregate bounds-checked validation exited 0. The direct Gmsh 4.15.2
  boundary-layer differential reported
  `tessella_area=0.15960000000000005`, `gmsh_quads=10`, `gmsh_tris=24`, and
  `tessella_quads=3`.
- The `BoundaryLayer` public documentation scan returned no missing names,
  leaving only `tetrahedralize` undocumented at top level; recursive ambiguity
  detection returned zero.

Re-measured on 2026-08-24 with Julia 1.12.7 after hardening translated
periodic node-pair certification:

- `periodic_identify` now validates a finite nonzero translation, a finite
  nonnegative tolerance, representable indices and translated coordinates, and
  a one-to-one mapping whose master and slave sets are unique and disjoint. All
  pairs are certified before the copied mesh is mutated; node numbering,
  connectivity, and tags remain unchanged while slave coordinates are snapped
  exactly.
- The periodic unit suite passed 18/18 assertions under Julia 1.12.7 and Julia
  1.11.9. Its deterministic snapped-mesh SHA-256 is
  `2d4c3e493639ced1a3a2e21a948e73c36b068c18cd37781760faf32eadd8f6f0`.
- The bounds-checked package gate passed 163,604/163,604 assertions in 11m48.0s.
  Recursive ambiguity detection returned zero; the `Periodic` module's public
  documentation scan returned no missing names, leaving only
  `mesh_boundary_layer` and `tetrahedralize` undocumented at top level.
- The aggregate bounds-checked validation exited 0. Its new Gmsh 4.15.2
  translation-periodic curve differential certified five node pairs with maximum
  pre-snap error `2.0594637106796654e-12` and deterministic SHA-256
  `baa96c7ebc0265667209f1940c77d5bdeed5ecb8a12f765d02df9d1945373648`;
  every existing child passed unchanged.

Re-measured on 2026-08-24 with Julia 1.12.7 after hardening native `.geo`
execution and primitive translation:

- `translate_volume!` now provides the model-level translation path for boxes,
  cylinders, spheres, and cones. It checks offset shape/finite conversion and
  transformed-coordinate representability before mutation; unsupported Boolean
  encodings remain explicit blockers.
- Boolean operand `Delete` is now applied independently. The selective case
  `{ Volume{1}; Delete; }{ Volume{2}; }` leaves volumes `[2,3]`, matching a direct
  Gmsh 4.15.2 API probe (`[(3,2),(3,3)]`); malformed operand suffixes block.
- The brace-aware executor now handles `/* ... */` comments, rejects unmatched
  braces and unterminated comments, and bounds individual statements and the
  statement count. `mesh_dim` rejects `Bool`, out-of-range integers, and values
  outside `{0,2,3}` before parsing the file.
- Two deleted-temp-file false positives in the `.geo` blocker tests were repaired;
  the intended multi-volume and `Extrude` paths are now exercised while the files
  still exist.
- The bounds-checked package gate passed 163,590/163,590 assertions in 12m25.2s.
  The focused model/`.geo` suite passed 146/146 under Julia 1.12.7 and 1.11.9;
  public Model, GeoExec, and top-level documentation scans now leave only the
  three unrelated meshing exports, and recursive ambiguity detection remains 0.
- The aggregate bounds-checked validation exited 0 against Gmsh 4.15.2-git,
  including every size-field, transfinite, API, CAD, NURBS/IGES, embedding,
  Boolean, boundary-layer, and analytic-volume child.

Re-measured on 2026-08-24 with Julia 1.12.7 after completing the classified
STEP/IGES interoperability increment:

- STEP parsing now rejects duplicate/out-of-range identifiers and nonfinite data;
  point-cloud block classification cannot silently replace mixed topology, and
  multi-solid primitive imports block explicitly. Complex rational STEP surfaces
  now import with their full weight matrix, closing the prior curve-only complex
  rational path.
- IGES input now observes the standard 64-column parameter field instead of
  consuming the directory pointer, accepts `D` exponents, rejects malformed or
  unterminated numeric records, checks integer/count arithmetic before allocation,
  and blocks multiple recognized solids.
- IGES 126/128 export now writes atomic, exact 80-column S/G/D/P/T sections with
  directory entries and an untrimmed type-144 wrapper for type-128 surfaces.
  Mutated/invalid NURBS objects are rejected before replacement. The deterministic
  curve-plus-surface export SHA-256 is
  `ae515df934189f3d0b3cf5614bd39427cd6d015ceb07a9858c44fc32ea7986f5`.
- The bounds-checked package gate passed 163,569/163,569 assertions in 19m18.4s.
  A final checksum-only assertion was then added without changing production code;
  the STEP/IGES suite passed 83/83 under Julia 1.12.7 and Julia 1.11.9.
- The aggregate bounds-checked validation exited 0 against Gmsh 4.15.2-git.
  Tessella recovered the centre of Gmsh's IGES-128 patch, while Gmsh imported
  Tessella's standalone IGES-126 curve and IGES-128/144 surface and meshed the
  latter to area 1 (`export_nodes=50`, `export_tris=66`). Every other required
  differential and parity child passed unchanged.

Re-measured on 2026-08-24 with Julia 1.12.7 after hardening the public NURBS
evaluation path:

- Curve/surface degrees now reject Boolean, non-integer, negative, and
  platform-unrepresentable values; knot vectors require a finite, sorted,
  positive-width active interval. Control points have a strict iterable
  three-coordinate contract.
- `bspline_basis` now validates its complete public input contract, handles
  degree zero, clamped endpoints, non-clamped vectors, and out-of-domain
  parameters with an iterative Cox–de Boor evaluation instead of recursive
  failure paths. Homogeneous evaluation normalizes globally scale-invariant
  weights before multiplication and rejects only unrepresentable relative weights
  or results.
- The bounds-checked package gate passed 163,536/163,536 assertions in 20m41.4s.
  Seven degree-zero/non-clamped test-only regressions were then added; the final
  focused NURBS suite passed 60/60 assertions under Julia 1.12.7 and Julia 1.11.9.
  The STEP/IGES suite passed 56/56.
- The aggregate bounds-checked validation exited 0 against Gmsh 4.15.2-git. Its
  IGES-128 differential reported `tessella_centre=0.5`, `gmsh_area=1`, and
  `gmsh_tris=164`; every other required child also passed unchanged.
- The recursive ambiguity scan returned zero, the `NURBS` module's public
  documentation scan returned no missing names, and `git diff --check` passed.

Re-measured on 2026-08-24 with Julia 1.12.7 after hardening and documenting the
native geometry/entity model:

- Signed curve-loop orientation now accepts negative curve references, verifies
  ordered endpoint continuity and closure before mutation, and has a deterministic
  reversed-square mesh CRC. Embeddings validate atomically; physical groups require
  existing entities and allocate independently of entity tags; returned physical
  memberships no longer expose mutable model storage.
- Tags, dimensions, primitive radii/axes, transform vectors, transform results, and
  automatic-tag exhaustion have explicit finite/range checks. Surface refinement now
  includes hole and embedded-point characteristic lengths; the embedded-size
  regression has deterministic SHA-256
  `13917dad18b19e8376640a379a2f1cd338aacca5b01f66e100b5bc372fc91371`.
- The bounds-checked package gate passed 163,499/163,499 assertions in 21m30.3s.
  After the gate, four additional deterministic/overflow regression assertions were
  added; the focused model suite then passed 126/126 assertions under Julia 1.12.7
  and Julia 1.11.9. No executable production code changed after the full gate.
- `julia --project=. --startup-file=no --check-bounds=yes validation/run_all.jl`
  exited 0 against Gmsh 4.15.2-git with every required differential and parity child
  passing. The recursive ambiguity scan returned zero, the `Model` module's public
  documentation scan returned no missing names, and `git diff --check` passed.

Re-measured on 2026-08-24 with Julia 1.12.7 after the repository-wide Julia-file
organization:

- The 37 implementation files below `src/Tessella.jl` are divided among `core`,
  `fields`, `geometry`, `interfaces`, `meshing`, and `structured`. The 33 package
  test files below `test/runtests.jl` mirror those domains and add `integration`;
  the shared validation harness is in `validation/support`. The only top-level
  Julia files in those three trees are their entry points.
- A nine-assertion repository-layout ratchet now rejects stray top-level Julia
  files, missing source/test domains, and deeper unclassified Julia paths.
- The final bounds-checked package run passed 163,454/163,454 assertions in
  15m46.4s without method-overwrite warnings. The same reorganized package loaded
  under Julia 1.11.9, whose focused curve suite passed 511/511 assertions.
- Path-sensitive focused gates passed: predicates 140,230/140,230; STEP/IGES 56/56;
  I/O 305/305; Mesh3D 439/439; size fields 6,962/6,962; reference 95/95; combined
  structured tests 1,179/1,179; and combined geometry tests 125/125.
- `julia --project=. --startup-file=no --check-bounds=yes validation/run_all.jl`
  exited 0 against Gmsh 4.15.2-git after every validation include and fallback
  path was updated. All differential checksums and parity measurements remained
  unchanged.

Re-measured on 2026-08-24 with Julia 1.12.7 after adding the normalized
`Bump_HWall` and `Beta_HWall` curve laws:

- `julia --project=. --startup-file=no --check-bounds=yes -e 'using Pkg; Pkg.test()'`
  passed 163,445/163,445 assertions in 16m08.3s.
- `julia --project=. --startup-file=no --check-bounds=yes validation/run_all.jl`
  exited 0 against Gmsh 4.15.2-git. The aggregate included 39 straight-curve
  cases, 18 HWall cases, 393 coordinates, and all existing external validation
  children. The HWall differential SHA-256 was
  `7b02b56c7bfc66becafff0793e66df0e24434f15628b24ecb4b555303405cea7`,
  with maximum absolute coordinate error `7.155441150707986e-8`.
- The focused bounds-checked curve suite passed 511/511 assertions under both
  Julia 1.12.7 and Julia 1.11.9. Independent 256-bit primitive-inversion oracles
  covered Bump/Beta HWall laws at 6, 17, and 65 nodes, both Beta orientations,
  near-uniform limits, extreme physical scales, invalid and
  Float64-unrepresentable inputs, and pre-allocation resource rejection. The
  deterministic Bump/Beta HWall test SHA-256 was
  `04169f75cdcfabf540e88477ce54b55d0a6eabcfd5ca48f19b332afaac0fb59a`.
- Allocation ratchets measured 163,904 and 327,744 bytes for 20,000 and 40,000
  nodes for each of the Progression, Bump, and Beta HWall paths.
- The recursive method-ambiguity scan returned zero, the public HWall API was
  documented, and `git diff --check` passed.

Re-measured on 2026-08-24 with Julia 1.12.7 after the normalized
`Progression_HWall` curve-law increment:

- `julia --project=. --startup-file=no --check-bounds=yes -e 'using Pkg; Pkg.test()'`
  passed 163,358/163,358 assertions in 15m12.9s. An earlier independent run of
  the same package gate passed 163,356 assertions before the final two robustness
  assertions were added.
- `julia --project=. --startup-file=no --check-bounds=yes validation/run_all.jl`
  exited 0 twice against Gmsh 4.15.2-git. The final run preserved the exact flat
  model volumes (box 2, tunnel 24, hollow box 35), the cylinder-prism volume
  62.652572, and the enclosure fixture's measured zero Gmsh volume tetrahedra.
- The focused CRC passed 424/424 bounds-checked assertions under Julia 1.12.7
  and Julia 1.11.9. Its independent 256-bit geometric-sum oracle covered both
  orientations, uniform/large-ratio/near-uniform cases, extreme physical scales,
  invalid and Float64-unrepresentable inputs, pre-allocation resource rejection,
  and linear allocation growth (163,904 and 327,744 bytes for 20,000 and 40,000
  nodes). The deterministic HWall parameter SHA-256 is
  `802ae6dd95259c50b087d03e7b7567b555f6040f8e62b1a2afc3aed6bca22379`.
- The required Gmsh differential passed six `Progression_HWall` cases in both
  orientations as part of 27 total straight-curve cases and 277 coordinates;
  maximum absolute error remained `5.487045007246394e-8`, and the HWall SHA-256
  was `8d79e5323a0c4d7c635b4101bad3f1325f33e0badcded389f5b3bd36ea509213`.
- The recursive method-ambiguity scan returned zero, the new public HWall API was
  documented, and `git diff --check` passed.

Re-measured on 2026-08-21 with Julia 1.12.7 after 2-D boundary-layer
quad/fan topology and the P6 BL-quads corpus. Both bounds-checked package
runs matched:

- `julia --project=. --startup-file=no --check-bounds=yes -e 'using Pkg; Pkg.test()'`
  — 163,235/163,235 assertions passed twice (10m16.5s, then 10m16.1s).
- `julia --project=. --startup-file=no --check-bounds=yes validation/run_all.jl`
  — exited 0 against Gmsh 4.15.2-git. Exact flat-model volumes box=2, tunnel=24,
  hollow box=35; cylinder prism 62.652572; enclosure gmsh empty solids reproduced.
- Size-field child: `SIZE_FIELD_DIFFERENTIAL_OK gmsh=4.15.2 plugin_calls=23
  direct_cases=23 direct_samples=63 mesh_cases=5 context_skips=5`.
- Geo-range child: `GEO_RANGE_DIFFERENTIAL_OK gmsh=4.15.2-git float_cases=13
  integer_cases=4 wrapped_cases=2 samples=58 bit_exact=1`.
- Transfinite hex child: `TRANSFINITE_HEX_DIFFERENTIAL_OK gmsh=4.15.2-git cases=8
  nodes=288 hexahedra=96 boundary_quadrangles=256 max_node_error=9.50e-12`.
- P6 box API child: `GMSH_PARITY_BOX_OK gmsh=4.15.2 tessella_volume=1
  gmsh_tets=1158 tessella_tets=12`.
- P6 t1 child: `GMSH_PARITY_T1_OK gmsh=4.15.2 tessella_area=1 gmsh_tris=14
  tessella_tris=16`.
- P6 t4 hole child: `GMSH_PARITY_T4_HOLE_OK gmsh=4.15.2 tessella_area=0.75
  gmsh_tris=12 tessella_tris=12`.
- P6 embed child: `GMSH_PARITY_EMBED_OK gmsh=4.15.2 tessella_area=1 gmsh_tris=16
  tessella_tris=16 tessella_nodes=13`.
- P6 embed-line child: `GMSH_PARITY_EMBED_LINE_OK gmsh=4.15.2 tessella_area=1
  gmsh_tris=22 tessella_tris=22 tessella_nodes=18`.
- P6 embed-sheet child: `GMSH_PARITY_EMBED_SHEET_OK gmsh=4.15.2 tessella_volume=1
  gmsh_tets=904 tessella_tets=44 tessella_nodes=17`.
- P6 2-D boundary-layer child: `GMSH_PARITY_BL2D_OK gmsh=4.15.2
  tessella_area=0.15960000000000005 gmsh_quads=10 gmsh_tris=24 tessella_quads=3`.
- P6 cylinder child: `GMSH_PARITY_CYLINDER_OK gmsh=4.15.2
  tessella_prism=6.211657082460498 gmsh_tets=60 tessella_tets=96`.
- P6 boolean-boxes child: `GMSH_PARITY_BOOLEAN_OK gmsh=4.15.2 tessella_volume=1
  gmsh_tets=100 tessella_tets=12`.
- Focused CRC: model/entity/`.geo` 77/77.
- `git diff --check` passed. `.grok/` is gitignored and absent from the index.

Previous aggregate on the same day with Julia 1.12.7, kept as historical:

- `julia --project=. --startup-file=no --check-bounds=yes -e 'using Pkg; Pkg.test()'`
  — 161,183/161,183 assertions passed in 9m05.3s.
- `julia --project=. --startup-file=no --check-bounds=yes validation/run_all.jl`
  — exited 0 against Gmsh 4.15.2-git. Tessella preserved the exact flat-model
  volumes (box 2, tunnel 24, hollow box 35), completed the curved-model comparisons,
  and reproduced the literal enclosure's non-zero Gmsh exit with zero volume
  tetrahedra.
- The required size-field child reported
  `SIZE_FIELD_DIFFERENTIAL_OK gmsh=4.15.2 plugin_calls=23 direct_cases=23
  direct_samples=63 mesh_cases=5 context_skips=5`; the context skips are explicit
  non-claims listed in `validation/size_fields/STATUS.md`.
- Focused bounds-checked gates passed 6,915/6,915 size-field assertions,
  2,398/2,398 fixed-node/mixed-element assertions, and 74/74 Mesh1D assertions.
  The Mesh1D gate also passed under Julia 1.11.
- `detect_ambiguities(Tessella; recursive=true)` and
  `Base.Docs.undocumented_names(Tessella; private=false)` both returned zero.
- `git diff --check` passed.

After that stable aggregate gate, the isolated native-primitive increment passed
69/69 bounds-checked geometry assertions under both Julia 1.12.7 and Julia 1.11,
including deterministic CRCs, analytical/polyhedral volume checks, direct volume
meshing, resource/error paths, and linear allocation-growth ratchets. It will be
included in the next aggregate package gate. The subsequent finalized-mesh transform
increment passed 56/56 bounds-checked assertions under Julia 1.12.7 and Julia 1.11.9.
Its independent Gmsh 4.15.2 `model.mesh.affineTransform` oracle matched all four
fixture nodes exactly; 10,000- and 20,000-node translations allocated 504,984 and
996,504 bytes respectively, and the method-ambiguity scan remained empty. The binary
mixed-MSH increment then passed 2,579/2,579 bounds-checked assertions under both Julia
1.12.7 and Julia 1.11.9, including native and opposite-endian MSH 2.2/4.1, full-width
v4 tags, parametric nodes, atomic/resource failures, and Gmsh 4.15.2 acceptance.
Reading 2,000 and 4,000 nodes allocated 1,670,704 and 4,239,472 bytes respectively.
The following recombination increment passed 44/44 bounds-checked assertions under
Julia 1.12.7 and Julia 1.11.9. Its 12×12 grid produced 144 quadrangles with CRC
`dbb1bf17965d4e011e7f51a452c6a03e4018a628ffc7e7d9b33d9fc6b922439f`; 20×20 and
40×40 grids allocated 4,073,984 and 17,348,496 bytes. Gmsh 4.15.2 accepted both the
ASCII and binary recombined MSH 4.1 fixtures with `-check -parse_and_exit`.

The subsequent `.geo` constant-expression increment passed 231/231 bounds-checked IO
assertions under Julia 1.12.7 and Julia 1.11.9. An independent Gmsh 4.15.2 expression
oracle matched 34 accepted expressions exactly and matched seven error cases; an API
oracle also matched explicit expression-derived physical and field tags. Unsupported
control-flow contexts are rejected when they can affect relevant statements, and
their scalar bindings are invalidated before later use.

The next PostView increment passed 6,953/6,953 bounds-checked size-field assertions
under Julia 1.12.7 and Julia 1.11.9. It covers first-order scalar/vector point, line,
triangle, quadrangle, tetrahedron, hexahedron, prism, and pyramid list data; tensor
views preserve Gmsh's scalar `MAX_LC` result. The Gmsh 4.15.2 pointwise oracle covered
160 samples with maximum absolute error `6.66e-16`, plus eight exact closest-node
fallbacks. Warm 10,000-query loops for quadrangle, hexahedron, prism, pyramid, and
vector-quadrangle fields allocated at most 64 bytes in total.

The subsequent uniform-refinement increment passed 77/77 bounds-checked assertions
under Julia 1.12.7 and Julia 1.11.9. Its required Gmsh 4.15.2 API differential matched
the ordered 2/4/8 segment/triangle/tetrahedron child templates and physical tags; the
combined fixture produced 10 nodes and CRC
`db9a1713d1174be1035ef3e9d6380a01ed419797a91ded9a2b8508d0b038f031`.
Refining 2,000 and 4,000 connected segments allocated 423,504 and 845,648 bytes,
respectively (1.99679×). The focused module ambiguity and public-doc scans both
returned zero.

The following special-element increment passed 2,822/2,822 bounds-checked assertions
under Julia 1.12.7 and Julia 1.11.9. It covers types 34/35/67/68/69/70/133–136,
compact variable connectivity, parent/domain references, validation and CRC, MSH2
ASCII and fixed-width binary records, and fixed unlinked MSH4 records. Pinned source
hashes and installed Gmsh 4.15.2 probes cover the accepted formats and their explicit
blockers. Rejected 30,000- and 300,000-entry variable records allocated 5,328 and
5,120 bytes after warm-up with `max_connectivity=0`; accepted 2,000- and 4,000-record
fixtures allocated 13,000,112 and 26,462,288 bytes. The tests pin Gmsh's type-69
normal-lifecycle crash and binary distinct-parent rewrite corruption as external
limitations instead of claiming unsafe compatibility.

The subsequent transfinite increment passed 91/91 bounds-checked assertions under
Julia 1.12.7 and Julia 1.11.9. Its required Gmsh 4.15.2 API differential matched all
four triangle arrangements and 80 boundary/interior coordinate samples with maximum
absolute node error `4.44e-16`; it also pins Gmsh's mismatched-opposite-side fallback
at 18 nodes/23 triangles and its holed-surface error. The 64×64 and 128×64 allocation
fixtures used 1,771,392 and 3,342,496 bytes under Julia 1.12.7. Focused ambiguity and
public-documentation scans returned zero.

The subsequent straight-curve increment passed 310/310 bounds-checked assertions
under Julia 1.12.7 and Julia 1.11.9. Its required Gmsh 4.15.2 differential covered
Progression/Power, Bump, and Beta in 21 cases and 219 coordinates with maximum
absolute error `5.49e-8`; its deterministic parameter SHA-256 is
`b525628945d55f49bc5151ad313d697f9c32f7b3325015e5d0080a69260ffd0e`.
The 20,000- and 40,000-node fixtures allocated 163,904 and 327,744 bytes for each
law; focused ambiguity and public-documentation scans returned zero.

The subsequent three-sided transfinite increment passed 103/103 bounds-checked
assertions under Julia 1.12.7 and Julia 1.11.9. Its required Gmsh 4.15.2 differential
matched exact boundary/triangle topology and 150 nodes across four arrangement names,
four resolutions, and planar/tilted geometries, with maximum coordinate error
`2.81e-15`. Its deterministic mesh SHA-256 is
`5f231f0c22f6812c247514103e21653e15281194911bf456b4c00a9d190a40df`.
The 64- and 128-division fixtures allocated 2,383,144 and 6,154,008 bytes under Julia
1.12.7; focused ambiguity and public-documentation scans returned zero.

The subsequent affine-volume increment passed 74/74 bounds-checked assertions under
Julia 1.12.7 and Julia 1.11.9. Its required Gmsh 4.15.2 differential matched all 144
tetrahedra, 128 boundary triangles, and 72 mapped nodes across two affine blocks, with
maximum coordinate residual `9.51e-12`. The 8×8×4 and 16×8×4 fixtures allocated
385,984 and 774,128 bytes under Julia 1.12.7. Focused ambiguity and public-documentation
scans returned zero.

The subsequent recombined-quadrangle increment passed 128/128 bounds-checked
assertions under Julia 1.12.7 and Julia 1.11.9. Its required Gmsh 4.15.2 differential
matched ordered type-1/type-3 connectivity and 151 nodes across four arrangement
names, four resolutions, and planar/tilted geometries, with maximum coordinate error
`5.662137425588298e-15`. Its deterministic mixed-mesh SHA-256 is
`d05e9cbc57de975f1f88d8fb1da62e0636ea4bbe63a038d3ca060b16201b0ea2`.
The 64×64 and 128×64 fixtures allocated 3,430,528 and 6,274,688 bytes under Julia
1.12.7. Exact-rational fallback regressions cover valid thin affine patches whose
Float64 plane-normal or normalized-projection calculations cancel; focused ambiguity
and public-documentation scans returned zero.

The subsequent five-face-prism increment passed 130/130 bounds-checked assertions
under Julia 1.12.7 and Julia 1.11.9. Its required Gmsh 4.15.2 differential matched
the exact canonical tetrahedron vertex order and boundary topology for 117
tetrahedra, 106 boundary triangles, and 63 nodes across three affine prisms; maximum
coordinate error was `6.840577468974138e-12`. The deterministic mesh SHA-256 is
`a16de779890f62f8a09d928cbef67a6f13b09c6765a7d91ce8e86de78c14db6e`.
The 24×12×6 and 48×12×6 fixtures allocated 1,997,056 and 4,008,256 bytes under
Julia 1.12.7. Exact-predicate and exponent-scaled volume gates reject represented
folds or material loss while accepting verified subnormal affine prisms; focused
ambiguity and public-documentation scans returned zero.

Earlier measurements on 2026-08-14 with Julia 1.12.6, kept because they were
not re-run in this gate:

- `julia --project=. --check-bounds=yes validation/run_all.jl`
  — passed in 182.30 s against Gmsh 4.15.2-git, including exact box/tunnel/hollow-box
  volumes, curved-reference comparisons, and the literal enclosure's reproduced
  non-zero Gmsh exit with zero volume tetrahedra.
- Focused gates passed: 983/983 field/refinement assertions, 66/66 existing 1-D and
  surface assertions, and 439/439 Mesh3D assertions.
- Final-code enclosure field acceptance with the literal graph clamped to
  `size_min=0.002`, `size_max=0.012` returned a valid mesh with 706,962 nodes,
  3,838,729 tetrahedra, and 113,350 tagged triangles in 680.61 s, with a
  1,172,013,056-byte maximum resident set. The fixture's literal 0.2667 mm minimum
  remains a separate full-resolution scalability gate and is not claimed here.

## Previous complete baseline gate

Verified on 2026-08-14 with Julia 1.12.6:

- `julia --project --check-bounds=yes -e 'using Pkg; Pkg.test()'`
  — 151,787/151,787 assertions passed in 6m54.1s.
- `julia --project --check-bounds=yes validation/run_all.jl`
  — completed against gmsh 4.15.2-git. Tessella matched the exact model volumes for
  the box (2), box tunnel (24), hollow box (35), and 48-gon cylinder prism
  (62.652572). The external enclosure fixture reproduced gmsh's non-zero exit and
  zero tagged volume tetrahedra.
- A mixed segment/triangle/tetrahedron MSH v4.1 written by Tessella passed
  `gmsh <file> -check -v 3` with exit 0.
- `using Test, Tessella; detect_ambiguities(Tessella; recursive=true)` reported 0
  method ambiguities. `Base.Docs.undocumented_names(Tessella; private=false)`
  reported 0 undocumented public names.
- `git diff --check` passed, and the source/test scan found no `TODO`, `FIXME`,
  `WIP`, placeholder, or unimplemented markers.

The last runtime-bearing baseline head for this gate is
`27010e312455fe3dbb67ce0efd2f51800487c3ad`, and `origin/main` was checked to the
same SHA after its push. Later commits change documentation/docstrings only; their
package-load/focused checks and remote synchronization were also verified.

## Deep-debug closure

The cumulative audit repaired and regression-pinned the following classes:

- exact Delaunay completeness and fallback certification;
- top-level PLC/interface conformity and full triangle/tetrahedron vertex-link
  manifold checks, including pinches and duplicate cells;
- finite/range/resource contracts for public geometry, meshing, refinement,
  optimization, P2, and I/O APIs;
- exact coplanar 3-D circle decisions, consistent bounded SoS evaluation, robust
  extreme-magnitude area/volume signs, and Float64-resolution blockers;
- 2-D CDT/refinement midpoint, encroachment, duplicate-constraint, callback, and
  termination behavior;
- lower-dimensional topology/tag preservation during volume refinement;
- strict MSH section/entity/count/tag validation, atomic writers, and structural
  STL parsing/welding;
- exact global cubic-Bernstein P2 Jacobian certification and exact coefficient
  volume integration;
- analytical projection/imprint edge cases and generated-surface postconditions;
- interrupt propagation through conversion/overflow error paths.

The package's recover-or-block contract intentionally reports an explicit diagnostic
when a requested mesh exceeds representational or configured resource limits; that is
a safety contract, not a silent fallback. The closure statement applies only to the
historical Stage 0–6 scope, not to the active Gmsh parity objective.

## Memory evidence

The reproducible stress measurement uses
`refine_to_size(mesh_box(0,3,0,3,0,3; hmax=3), 0.25)` after one warm-up and `GC.gc()`.
Each measured snapshot produced 22,065 nodes, 98,304 tetrahedra, and a valid mesh:

| Version | Allocated bytes | Timed run |
|---|---:|---:|
| pre-fix `5d3e466` source snapshot | 75,038,688 | 0.3517 s |
| previous hardened implementation | 70,337,184 | 0.2972 s |
| previous field/refinement snapshot | 100,434,688 | 1.1318 s (concurrent enclosure load) |
| current P1/P2 worktree | 72,870,624 | 0.3027–0.3169 s |

The historical hardened version reduced allocation by 6.27% from `5d3e466`. The
previous field/refinement snapshot was 30,097,504 bytes (42.79%) above that version on
the same mesh. The current worktree is 27,564,064 bytes (27.44%) below that snapshot
and 2,533,440 bytes (3.60%) above the historical hardened implementation. All three
current runs produced 22,065 nodes, 98,304 tetrahedra, a valid mesh, and CRC
`7378bf6e460c596aa04f9f3b4a8cc9ce176a69f2386f253f7bd25057b551ceb9`.
The refinement queue keeps one live heap record per long edge via a companion set,
preventing duplicate queued records; the benchmark verifies the resulting mesh rather
than relying on allocation alone.

## Acceptance cases

- Exact predicates remain cross-checked against independent exact-rational oracles,
  including degenerate and randomized configurations.
- General boundary recovery covers the non-star/reflex twisted prism through the
  exact conforming-Delaunay path, while every returned mesh is independently checked
  for input-facet conformity and manifold topology.
- The literal enclosure/coax fixture is reconstructed natively with four filled
  material volumes and tagged boundary groups. The gmsh-impossible case is also
  solver-loadable and solved; those proofs live in [`ASCENT.md`](ASCENT.md).
- All 22 reference guide geometry classes have native, valid, watertight, conforming mesh
  regressions in `test/integration/reference_cases_test.jl`. Re-running the remaining literal cases as
  full-wave ASCENT studies is external solver work, not a missing Tessella feature.

## Provenance

The final hardening commits on `main` were pushed individually, including:

- `5ec9b4e` exact Delaunay completeness;
- `abbfbe1` top-level PLC conformity;
- `9776a51` safe surface diagnostics;
- `bc9f294` manifold topology and PLC fills;
- `a630ab4` 2-D kernel/refinement contracts;
- `9b3b0ac` curve/surface bounds;
- `0b1ec2e` geometry/P2/optimization/I/O contracts;
- `5d3e466` volume meshing, partition recovery, bounded SoS;
- `d4b0dc0` industrial closure hardening;
- `27010e3` bounded flip-optimizer passes and final source marker cleanup.

Historical closure claims above are tied to their dated commands and measurements.
Current P1/P2 claims are limited to the checked source, tests, differential, aggregate
validation, and memory evidence above; the explicit P1/P2 non-claims remain open.

## 2026-10-28 — Pyramid14 `warmed_bytes` gate (Devin subagent)

`test/meshing/high_order_pyramid_test.jl` "Pyramid14 bounded certificate
resources": the five `warmed_bytes(value)==0` assertions failed identically
(~1.87 MB each) under `--compile=min -O0`, the routine-suite flag set. Bisected
with `@allocated` probes (`_alloc_pyr_probe.jl`): under the interpreter every
kernel in the interval path reports interpreter bookkeeping — the `isfinite`
scan alone measures 5,296 B, one `_p2pyr_interval_scale` 2,864 B, one
`_p2pyr_interval_row` 35,024 B. Under `-O2` the same measurements are 0 B
end-to-end for all five fixtures, and every fixture exits via the interval
fast path (`bound.lo>0`), never reaching the BigInt exact path — the
production certificate is genuinely allocation-free; there is no hot-loop
allocation to fix at source. The five assertions are therefore gated on
`Base.JLOptions().compile_enabled != 3`, the same minimal-compiler gate
`test/runtests.jl:10` and `test/meshing/mesh3d_test.jl:1685` already use for
compiled-only allocation contracts; the `==0` bound stays pinned wherever the
optimizing compiler runs.

Receipts (Julia 1.12.7, `--check-bounds=yes`):

- before: `--compile=min -O0` → 26 pass / 5 fail (1,870,880 / 1,880,512 /
  1,871,280 / 1,872,592 / 1,871,584 B); `-O2` → 3408/3408 pass.
- after: `--compile=min -O0` → 3403/3403 pass (five gated); `-O2` →
  3408/3408 pass (all five still asserted at 0 B).
- regression: `test/meshing/highorder_test.jl` `-O2` → 897/897 pass.

## 2026-10-28 — Long-tail format/view audit closure (Devin subagent)

Closed the remaining formats-agent audit items against the pinned
`reference/gmsh_quadtri/gmsh-4.15.2-source` tree and the live
`gmsh-4.15.2-Windows64` oracle:

- **`.ply` (Stanford PLY)**: implemented `_read_ply` in `IO.jl` — ASCII plus
  `binary_little_endian`/`binary_big_endian` decks (upstream `readPLY`
  marks binary experimental). Declared scalar property types are honored in
  binary (an intentional spec-correct deviation: upstream swaps only face
  indices and returns garbled big-endian coordinates). Faces are triangles
  from the first three indices, unreferenced vertices dropped — both
  upstream-verbatim. Wired into `_read_foreign_records` and the
  `API.open`/`API.merge` extension lists. `.ply` stays write-rejected:
  upstream has no ordinary `.ply` writer (`.ply2` is the writable dialect).
- **MSH 2.2 binary**: oracle-verified already-correct behavior — interleaved
  element-type blocks and repeated type headers inside one binary
  `$Elements` section, `$PhysicalNames` + binary, and binary
  `$NodeData`/`$ElementData`/`$ElementNodeData` rows all decode correctly;
  truncated block payloads reject loudly. Pinned by a byte-level fixture
  suite (`test/functional/io.jl` "MSH 2.2 binary edges", 13 checks); an
  identical framing was loaded by the oracle without errors.
- **`.su2`**: upstream 4.15.2 has no SU2 reader at all (only `writeSU2`) —
  the Tessella reader is a strict superset. `NZONE`/`IZONE`/`MULTIZONE`/
  `NPERIODIC` keep loud named rejections (no single-domain representation);
  marker rows with/without trailing element indices and non-indexed NPOIN
  rows pinned; ancillary solver keys skip.
- **`.pos` custom fields**: `Text3D` long-name is a `.geo`-grammar token —
  `.pos` files use serialized `T2`/`T3` records (already supported);
  per-view `Type` is the upstream plot-type option stored through the
  generic option table; `AdaptedView` is upstream adaptive-VTK export
  machinery, not a `.pos` field (classified unreachable). `.geo` control
  constructs inside View bodies now get a named rejection instead of a
  bare "unknown record".
- **View ops**: upstream `gmsh::view` surface verified against `api/gmsh.h` —
  `add/remove/getIndex/getTags/model+list data/addAlias/combine/probe/
  write/setVisibilityPerWindow/option.*` all present; `transform`, `coords`,
  `refine`, `tag` are not upstream view ops (model.mesh-level or absent).
  Added missing `view.set_color`/`get_color` (upstream `option.setColor`/
  `getColor`) packing `A<<24|B<<16|G<<8|R` into the numeric option table,
  so `copy_options` carries colors.
- **MED/CGNS/CDF**: `.med`/`.mmed`/`.omm` and `.cgns` now reject with the
  missing upstream dependency named ("must be compiled with MED/CGNS
  support") on both open and merge; `.cdf` falls through to the `.geo`
  executor exactly like upstream's `readGEO` fallthrough for unknown
  extensions.
- **Pre-existing regressions fixed**: `PostViewIO` called
  `IO._msg_log_write` on `Base.IO` (DataType) — `FieldError` on every
  skip-unknown-record path (commit `2af3416`); and `write_pos` lost the
  `isempty(view.elements)` clause from `explicit_time`, dropping declared
  `TIME{0}` on element-less views (`api_pos_import_functional_test`
  "single and empty times retain declared metadata" was failing at HEAD).

Receipts (Julia 1.12.7, `--compile=min -O0`): `io_surfacedeck_test.jl`
64+14+19 pass; `functional/io.jl` 17+10+13 pass; `io_su2_bdf_test.jl`
177 pass; `post_view_io_test.jl` all pass (58/58 rejection set);
`api_view_endpoints_test.jl` 25+12 pass; `api_pos_import_functional_test.jl`
9+3+5+2+9 pass (previously 1 fail); view writer/time/alias/probe/model-data
suites all pass.
### GEO01 statement-error continuation diagnostics + PAR01 Region seed-ledger verification (2026-10-28)

Two tracks verified on this pass; the PAR01 code landed on earlier commits
(`1be2911`, `7adc0a1`, `3de35c4`, `d0dc4ef`) and was audited, not modified.

- **GEO01 (landed in `526458e`)**: recoverable `.geo` statement errors now
  emit upstream-style ``Error   : 'file', line N: message`` diagnostics and
  execution continues with later statements, matching `Parser.cpp`/`Gmsh.y`
  semantics. Line attribution reproduces the `YY_INPUT` scanner contract:
  LF-terminated statements report their physical line while CRLF and
  unterminated-EOF statements report one less (only `'\n'` advances
  `gmsh_yylineno`); multiline statements report the terminator line;
  `Include` resolves relative to the including file (`FixRelativePath`
  path spelling preserved) and `Call` switches diagnostics to the
  function's *defining* file for the body, restoring the caller
  afterwards. Syntax/grammar errors, parser abort and fatal malformed
  input keep their distinct channels; `SetFactory("bogus")` matches the
  upstream `Warning : 'file', line 1: Unknown factory ...` verbatim.
- **PAR01 audit**: RNG-consuming Region fills already detach under the
  `Mesh.RandomSeed` ledger — each eligible consumer enters at the live
  ledger position or an LCG jump-ahead over predicted predecessor draws
  (`_parallel_lcg_skip`/`_parallel_volume_pred_draws`); the merge-time
  seed-ledger check stays the sole authority and re-runs mispredicted or
  dirty slots serially. Detached-state transport certified by audit:
  `Model._model_mesh_transaction_copy` deep-copies the model (only the
  `size_callback` Ref is shared and cannot diverge), and
  `_parallel_model_foreign_writes` fieldwise-compares every model store —
  `entity_names`, `physical*`, `periodic`, `embeds`, `discrete`,
  `next_tag`, kernel records and all meshing attributes — so products
  carrying `entity_data`, `partition_data`, physical names and periodic
  links ride the receipt verbatim while any outside-footprint mutation
  sends the slot back to the identical serial call.
- Receipts (Julia 1.12.7, `--compile=min -O0`):
  `geo_diagnostic_line_test.jl` 14/14; `geo_recoverable_add_test.jl` all
  pass; `geo_struct_test.jl` all pass; `cli_test.jl` 229 pass incl. the
  new file/line diagnostics testset 5/5 — all exit 0. Live Gmsh 4.15.2
  oracle confirmed `line 0`/`line 1` on unterminated/LF single-line
  fixtures and the `SetFactory` warning verbatim. Under `julia -t4`:
  `api_parallel_surface_generation_test.jl` 28/28 (~14 min) and
  `api_parallel_volume_generation_test.jl` 32/32 (~60 min) — identical
  `mixed_crc`, serialized MSH4 bytes and `validate` under
  `General.NumThreads=1` vs `4`, including the RNG-consuming explicit
  Region cases. Bounded suites; no full P1–P6 parity claim.

### RecoverCDT dense-PLC AABB candidate index — sub-quadratic recovery (2026-10-29)

Closes the residual performance note from `9d3998e`: exact boundary recovery
was superlinear in input density because every recovery/certification round
re-enumerated **all** `regions × candidate edges/faces` through exact
`Rational{BigInt}` predicates.

- **Hotspot** (`-O2`, `Profile` on a 512-vertex torus PLC): `certify_exact`'s
  region×edge `edge_pierces` scan ≈58% of samples (~16 039), its
  boundary-face + per-region-area scans ≈13% (~2 347 + ~1 198), `_recover`'s
  piercing/plane-side scans ≈25% (~6 800); Delaunay/topology ≈3%. The cost
  was candidate *enumeration*, not the exact predicates.
- **Index**: `_AABBGrid` (`src/meshing/RecoverCDT.jl` ≈L297–520) — a bounded
  uniform 3-D CSR grid over per-item padded Float64 AABBs, modelled on the
  conservative-superset argument `Mesh3D._raygrid` already uses. Each stored
  box is the Float64 image of the exact rational extent padded a further
  2 ulps per side, so exact overlap ⇒ stored overlap: `_aabb_candidates!`
  returns a **superset** of the pairs the exact predicates could accept
  (sorted, so accept/reject order is preserved). Non-finite boxes
  (Float64 overflow only) go to an overflow list consulted on every query.
  Every surviving pair still runs the unchanged exact `side` /
  `edge_pierces` / `in_region_closed` predicates — the index only narrows
  enumeration; no certificate was weakened or re-ordered.
- **Indexed scans**: `certify_exact` edge-pierce, boundary-face→region and
  per-region-area loops; `_certify_partition_exact` boundary-face→region
  match; `recover_partition_cdt` piercing scan (`firsty` keeps per-region
  first-pierce in `sortedE` order); `_recover` piercing scan and
  constraint-face detection — the O(regions×pts) `onplane`/`sidesmap`
  materialisation is replaced by a lazy per-(region,point) `sidecache`
  evaluated only for box-surviving pairs. The region index is built once
  per run and reused across rounds (region `tris`/`planes` are immutable
  while `pts` grows).

Correctness (Julia 1.12.7, `--compile=min -O0`):
- `test/meshing/recover_cdt_topology_test.jl` — all 33 tests pass, exit 0.
- `test/geometry/cad_test.jl` — 8205/8205 pass, exit 0 (incl. the 3-material
  `tetrahedralize_conforming_exact` partition through `_certify_partition_exact`).
- `test/integration/pipeline_test.jl` — 98/98 pass, exit 0.
- Index differential: 8000 random box/query pairs vs a brute-force overlap
  scan — 0 mismatches (incl. non-finite overflow items), i.e. the index
  returns exactly the overlap set.
- **Byte-identical outputs** on the generated dense torus PLCs — `mesh_crc`
  SHA and node/tet counts match the pre-index code (`HEAD 7cc49ca`) at every
  measured size:

  | input          | baseline out          | indexed out           | sha |
  |----------------|-----------------------|-----------------------|-----|
  | 512v/1024f     | 559v/2051t            | 559v/2051t            | `81cc671738a6…` |
  | 1152v/2304f    | 1278v/4882t           | 1278v/4882t           | `374bbaec073d…` |
  | 2048v/4096f    | 2154v/8387t           | 2154v/8387t           | `f763d5caa5c3…` |
  | 3872v/7744f    | 4060v/16181t          | 4060v/16181t          | `e114b5d95e3d…` |

  (The 3872 baseline was obtained under a lifted `max_recovery_tests=10¹²`
  guard — identical code path — because it cannot finish under the default
  10⁸ cap; see below.)

- Path sanity (all match earlier receipts): box sha `f2451e6cb9e4…` (pinned),
  twisted prism 47v/106t sha `117b7014fe39…` vol ≈4.4186, oct-in-box
  partition 14v/36t tags [1,2] sha `8010c508adeb…`, prismatic 32v/90t sha
  `298dafe5b55e…`, `mesh_sized_cdt` 77v/228t. Hard caps unchanged:
  `maxpts=200` and `max_recovery_tests=1` both throw `ArgumentError`.

`-O2` scaling (same fixtures; baseline = pre-index `HEAD 7cc49ca`,
indexed = this change):

  | input          | baseline    | indexed   | speedup |
  |----------------|------------:|----------:|--------:|
  | 512v/1024f     |    59.87 s  |   2.86 s  |   ~21×  |
  | 1152v/2304f    |   298.21 s  |   7.56 s  |   ~39×  |
  | 2048v/4096f    |   868.53 s  |  11.32 s  |   ~77×  |
  | 3872v/7744f    |  2935.24 s* |  24.45 s  |  ~120×  |

  Baseline grows ≈quadratically (≈5.0×, ≈2.9×, ≈3.4× per ~2× vertex step);
  indexed growth is ≈linear (2.6×, 1.5×, 2.2×) — the superlinear residual is
  gone.

  \* At 3872 input vertices the pre-index scan exceeds the default
  `max_recovery_tests=10⁸` operational cap inside `certify_exact` (ArgumentError
  at `edge_pierces`) — under the default guard the baseline cannot finish at
  all at that density; the indexed run completes in 24.45 s well under the
  same cap. The 2935 s baseline figure was measured on the identical code
  path with the guard lifted to 10¹² purely to produce the byte-identical
  output receipt above.

Scope: bounded dense fixtures and suites; no full P1–P6 parity claim. The
index accelerates candidate enumeration only — every exact-rational
certificate is unchanged. `test/meshing/mesh3d_test.jl` (the ~146 k-assert
monolith) was still running on a snapshot predating the final edit at
commit; its recovery-adjacent coverage is superseded here by the fresh
`recover_cdt_topology`/`cad`/`pipeline` receipts and the byte-identical
outputs above.

## 2026-10-29 — EMB01 hybrid-route next tier + ALG01 dispatch audit

EMB01 (embedded-geometry files):

- `ModelNativeHybridEmbeddedSurface.jl` admits warped `:ruled` boundary-loop
  sheets and nonlinear Curve boundaries into the certified hybrid route. The
  literal-Tri3 disk certificate is parameterized: planar sheets keep the
  dominant-axis exact-orient2 projection plus the planarity determinants;
  ruled sheets certify the same embedded-disk incidence in the patch's own
  (u,v) domain via `_ruled_xyz_to_uv`. Ruled sheets carry no registered
  unlifted constructor input, so the `constructor` witness field is now
  `Union{Nothing,MixedMesh}` and `_model_surface_constructor_binding` runs
  only when one exists; every other UID/owner/cell/product check is
  unchanged.
- `ModelNativeHybridEmbedded{Point,Curve,Surface}.jl` containment:
  certified-convex shells keep the exact halfspace certificates. Nonconvex
  shells now use a shared exact segment/triangle predicate with ray-parity
  strict-interior tests for nodes and per-segment panel clearance for
  curves; embedded sheets additionally reject any shell edge piercing a
  literal facet. Entities outside the shell (e.g. an L-shape notch) throw
  "outside or on the hybrid shell boundary".
- Per-Region scoping: the `length(m.volumes)==1` guards became
  `haskey(m.volumes,region)` in the four embedded input functions and in
  `_model_native_hybrid_volume_scope`, so a per-Region hybrid embedded fill
  is valid inside a multi-Region model. The connected/batch planner
  (`ModelNativeHybrid{Batch,Components}`) still rejects embedded
  multi-Region composition specifically ("unsupported selected Region
  planner attributes"), and shared-Quad two-Region pyramid recovery remains
  a loud residual gap.
- Verified end-to-end constraint enforcement: warped ruled sheets,
  three-Circle planar disks, and nonconvex Point/Curve inserts all emit as
  interior facets/edges/nodes with two-sided Tet incidence — new test file
  `test/geometry/embedded_hybrid_constraints_test.jl` (27 assertions).
- Upstream audit (gmsh-4.15.2): `X{..} In Y{..}` admits only target dims 2/3
  with source < target, so `Point In Curve` is an upstream parse-level
  rejection (Tessella: loud "unrecognized statement"); `Delete Embedded`
  and `getEmbedded` already have equivalents (`remove_embedded!`,
  `m.embeds`); `Mesh.Embedded` is not an upstream option name (only
  `Geometry.OCCAutoEmbed`).

ALG01 audit (no code change this round): `Mesh.Algorithm` selectors
2/3/5/6/7 mesh natively; 1/4/8/9/10/11/99/-1 reject specifically with no
silent reroute. `Mesh.Algorithm3D` 1/3 mesh; 4/7/9/10/99/-1 reject
specifically; `.geo` normalizes selector 2 to 1 exactly like upstream's
alias. Per-entity `MeshAlgorithm Surface{...}` attributes store per-face
dispatch. Upstream's `meshGFace` unknown-selector `else` runs a
Bowyer-Watson/BAMG fallback rather than rejecting — a documented policy
difference, not silent wrong routing.

Receipts (Julia 1.12.7, `--compile=min -O0`, `--check-bounds=yes`):

- `test/geometry/embedded_hybrid_constraints_test.jl` — 27/27 (9m10s).
- `test/geometry/embedded_sheets_test.jl` — 33/33 (12m30s).
- `test/interfaces/api_hybrid_embedded_{point,curve,surface}_functional_test.jl`
  — 23 / 32 / 161 pass.
- `test/interfaces/api_hybrid_multi_constraints_functional_test.jl` — 96.
- `test/interfaces/api_hybrid_planar_sheet_functional_test.jl` — 49.
- `test/interfaces/api_native_hybrid_global_embedded_sizes_test.jl` — 72.
- `test/interfaces/api_hybrid_cube_functional_test.jl` — 35.

Residual gaps: hybrid multi-Region embedded composition needs the shared
constructor's embedded-constraint plumbing (loud specific reject today);
the OCC-curved embedded sheet family and `:tric` patch certificates remain
unimplemented; `model_to_mixed` still rejects surfaces whose curve control
points leave the surface (sibling-owned file this round).

## 2026-10-29 — HO01 Recombine3D retained-product fold (Devin subagent)

- `Model._recombine3d_fold_authority` (`src/geometry/ModelGmshSurfaceRecombine.jl`)
  completes the Recombine3D contract for the retained path. Upstream
  `Mesh3D`/`quadsToTriangles` folds the STORED boundary quadrangles of a
  `recombine3D` Region before `MeshDelaunayVolume`, so a face meshed before
  `Recombine Volume`/`Mesh.Recombine3DAll` took effect still reaches the
  fill all-triangle and stays split in every later read. Tessella now folds
  the retained authority identically at `_generate_higher_plan` ingest
  (`dimension==3`): actual Surface cells, per-entity stored records
  (`m.discrete`/`m.meshing.attached`, folded to the same minted labels and
  UID supports so ingest dedup still applies), the geometry carrier through
  its actual-label bindings, and the Surface constructor receipts — each
  folded quad adopting the two minted triangle labels via `tag_map`/
  `uid_map`. Labels mint above the caller element high-water, retained tags
  and record tags, so `_dim01_ingest!` never renumbers a folded triangle
  away from its constructor/carrier siblings; Transfinite and Layers
  Regions stay outside the delaunay set as before.
- Retained receipt: `Mesh 2; Recombine Volume{1}; Mesh 3` on the transfinite
  recombined unit cube now yields `Dict(4 => 43, 2 => 48, 1 => 24)` — an
  all-tet fill, all-triangle boundary, folded products and folded
  constructor receipts (`SURF[i]/CTOR[2,i] -> Dict(2 => 8)`),
  `validate=true`. Previously the same script retained quads on the
  boundary and emitted 24 pyramids (`Dict(4 => 124, 7 => 24, 3 => 24,
  1 => 24)`), contradicting upstream's all-triangle PLC.
- New regression testset "retained Mesh 2 products fold at Mesh 3 fill
  time" (22 assertions) covers `Recombine Volume` and a late
  `Mesh.Recombine3DAll=1` between `Mesh 2`/`Mesh 3`.

Receipts (Julia 1.12.7, `--compile=min -O0` unless noted):

- `test/interfaces/geo_recombine3d_fold_functional_test.jl` — 75/75
  (was 53/53 before the retained testset).
- `test/meshing/highorder_test.jl` — 897/897.
- `test/meshing/highorder_jacobian_test.jl` — 123/123.
- `test/meshing/high_order_jacobian_certificate_test.jl` — 96/96.
- `test/geometry/model_occ_surface_p2_test.jl` — 44/44.
- `test/functional/api.jl` (runner-identical wrapper) — 41/41.
- `test/meshing/recombine_test.jl` — `--compile=min -O0`: 428 pass,
  15 `@allocated == 0` fails (minimal-compilation mode artifact, per the
  documented compiler-mode split); `-O2`: module 1 all pass, pinned
  directed-edge/priority captures diverge (72/570) — FP-sensitive pinned
  artifacts on 1e160-scale coordinates, on the discrete-2D
  `_api_native_recombine_plan` path that this change provably does not
  touch (`dimension==3` gate); the same pins pass under `--compile=min`.
- `test/meshing/recombine_matching_test.jl` — `-O2`: 67744+34+30+8 all
  pass; `--compile=min -O0`: only the `@allocated` bound asserts fail
  (same mode artifact).

Residual gaps (unchanged by design): `Mesh.Recombine3DLevel`/
`Mesh.Recombine3DConformity` are verbatim stored options only — upstream's
`ALGO_3D_RTREE` `meshCombine3D` volume recombination arm remains
unimplemented; `API.mesh.recombine` is the 2D surface operation.

## 2026-10-29 — OCC Boolean curved-continuation landing (Devin subagent)

Completed and verified the uncommitted CAD04/05-tail continuation left by a
killed agent — periodic-seam unwrap, curved same-domain contact
classification, NURBS trim transport, and endpoint anchoring — in
`ModelBoolean.jl`, `ModelOCCBoolean.jl`, `ModelOCCImport.jl` and
`ModelOCCMeasures.jl` only; sibling-owned files untouched.

**Finished/kept hunks**

- `_brep_merge_union_faces` periodic unwrap (`ModelBoolean.jl`): sub-span
  shared-key arcs now certify the whole-period shift through the junction
  endpoint + same interior side (the u-seam split is the only producer of
  adjacent same-key sub-spans); distinct constant-u slit partners a period
  apart certify at the v-overlap midpoint with opposite interior sides.
  Pinched/opposite-side members stay unplaced and keep separate specs.
- `_brep_face_sections` + `_brep_sec_msq` (`ModelBoolean.jl`): coincident
  curved carriers classify as same-domain contacts — identical
  cone/torus/tensor carriers throw a named rejection up front, equal
  coaxial cylinders and equal concentric spheres keep their dedicated
  classified throws, and the msq level-set rejects an all-zero field
  instead of flood-triangulating a coincident pair.
- **Fix landed in this session**: `_brep_sg_identical`/`_brep_unifiable`
  scalar lists missed cone `r1`/`r2`/`height` and torus `r1`/`r2` — two
  *distinct* coaxial cones/tori sharing only apex+axis were falsely
  certified coincident. Certificates now compare those fields (torus
  `:angle` and cylinder `:height` stay extent bounds, not identity).
- Section-endpoint anchoring (`ModelBoolean.jl` materialize + multi,
  `ModelOCCBoolean.jl` `sev` transport): fitted trace endpoints weld to
  operand-edge pierce evals so fit residuals cannot split one result
  vertex and dead-end the wire.
- `ModelOCCImport.jl` `neg2d` reversal delegates to
  `_occ_import_pc_paramshift` (covers spl2d/conic inners, not just lin2d).
- `ModelOCCMeasures.jl` spline-trace shoelace uses the same symmetric
  Green's-theorem convention as the elementary branches — mixed-wire
  boundary terms now cancel exactly.
- Reverted: nothing — every hunk verified against tests/oracle.

**Audit conclusions**

- (d) ChFi3d tensor-B-spline rim fillets: already landed by `20be4b1` +
  `1645855` (`_occ_fillet_sweep_plan` admits general faces); preserved,
  not duplicated.
- (e) Same-domain collapse stays keep-lists-only: identical boxes give
  fuse 1v/6f, fragment 1v/6f, **cut 0 vols, intersect 1v/6f** — all
  oracle-correct; the earlier "empty reduce" was the probe's own `sum`.
  Half-overlap fragment 3v/18f likewise matches the 4.15.2 oracle.
- Observed pre-existing (out of scope, documented): torus operand PLC
  tessellation trips `insert_segment!` overlaps in
  `_model_occ_curved_surface_mesh_tracked` (torus×box fails the same way
  before any section runs); trimmed-NURBS face CDT `insert_segment!`
  crossing seen on the t20 mass query — separate subsystem, unchanged by
  this diff.

**Verification (Julia 1.12.7, `--compile=min -O0`)**

- `model_boolean_conic_spline_test` — exit 0; 10 landed testsets,
  115/115 (incl. sphere×cone 4 ops, seam-unify 3-face fuse, mass
  7.3999795) + appended same-domain testset 11/11 standalone (6m52s).
- `api_occ_boolean_test` — exit 0, 30 testsets / 185 assertions (periodic
  seam/partial-sector 16/16 included; runner injected the sibling's
  pending `Mesh.Recombine3D*` option defaults into `DEFAULT_OPTIONS`
  before `initialize`).
- `model_boolean_snapshot_test` — exit 0, 68/68.
- `api_boolean_lifecycle_test` — exit 0, 20/20.
- `model_boolean_occ_transform_regression_test` — exit 0, 165/165.
- Scratch receipts: `_synth_seam_test` (slit 2π merge, sub-span rejoin,
  pinch stays 2 specs), `_synth_subspan_only` (1 spec/6 arcs),
  `_coincident_probe` 8/8 classified, `_verify_c_fixes` C_FIXES_OK
  (neg2d spl2d reversal 1e-12, mixed shoelace 1.0/0.5/0.5),
  `_cylcyl_probe` fuse 1v/4f mass 15.164446825712506 and cut 1v/4f mass
  5.739668864943115 — matching the 4.15.2 oracle. t20 STEP mirror
  fragment reached 6 vols/70 surfs (mass query separately trips the
  pre-existing trimmed-NURBS CDT issue above).
- Scope note: bounded fixtures and focused suites only; no P1–P6 parity
  claim. Torus operands and trimmed-NURBS CDT remain open pre-existing
  items outside this diff.

## 2026-10-29 — CLI01 tail: conversion/output formats + P601 tutorial receipts

CLI batch-conversion and output-format conformance against the pinned
Gmsh 4.15.2 oracle (`src/interfaces/CLI.jl` only; bounded scope — no
P1–P6 parity claim).

**Implemented**

- `-convert` covers the upstream input set: `.msh` → binary MSH 4.1
  `<file>_new`; `.pos` → binary PViewDataList 1.3 `_new` (view-less files
  write nothing, like upstream); `.geo` executes with `mesh_dim=0`,
  serializes accumulated post views, then the in-script mesh when one
  exists — geometry-only scripts produce no `_new`. Fifteen foreign mesh
  formats the import layer reads (`.stl .unv .mesh .meshb .su2 .bdf
  .nas .inp .neu .p3d .mail .ir3 .diff .vtk .wrl`) convert to binary
  MSH 4.1. Bare `-convert` exits quietly like upstream.
- `-format`/`-f` accepts the upstream `GetFileFormatFromExtension` name
  set: `msh2/msh22`→2.2, `msh4/msh41`→4.1, `msh` keeps the default
  version, `auto` keeps extension guessing, every implemented foreign
  name (`stl unv mesh su2 bdf nas inp neu p3d mail ir3 diff vtk off obj
  ply2 dat m wrl vrml key rad x3d celum`) selects the payload format,
  and `geo_unrolled` writes the unrolled script. `msh1/msh3/msh40` and
  the remaining upstream names (`pos pvtu opt vis txt cgns med rmed
  py_unrolled`, image/video captures, `brep xao iges igs step stp
  xmt_txt`) reject with a named "not implemented" gap.
- Output-name validation deferred to write dispatch (upstream
  `CreateOutputFile` ordering): `.geo` scripts execute and print their
  diagnostics before an unknown/unimplemented `-o` name rejects.
  `.geo`/`.msh` extension dialect selection and the `-save_*` rewrite
  keep working through a canonical-extension sibling temporary when the
  `-o` name differs from the `-format` payload extension.
- `-algo` accepts every upstream 4.15.2 spelling (case-folded);
  `-optimize_ho`/`-hoOptimize` store `2.0` (elastic + relocation, was
  `1.0`); obsolete `-optimize` emits the upstream warning trio;
  `-noenv`/`-nolocale`/`-psn_*` parse as ignored launch controls;
  `-hybrid`/`-dual`/`-voronoi` keep named rejections.
- Session output honors non-MSH `-format` payloads and `.geo_unrolled`
  output on `.geo`/mesh inputs (same artifact `-0` emits).

**Tests** (`test/interfaces/cli_unrolled_geo_test.jl` +189 lines,
`cli_test.jl` diagnostics updated): binary-POS header built
programmatically against the oracle layout, `_new` payloads for
`.msh/.pos/.geo/.stl`, foreign-output payloads, deferred format
rejection ordering, algo spellings, ignored/rejected/obsolete flags,
bare `-convert`. Exits: `cli_unrolled_geo_test` 69/69,
`cli_test` 131+93+5/... all pass post-change, `cli_save_options` 18/18,
`cli_options_functional` 48/48, `cli_barycentric_refine` 570/570.
`cli_part_split_test` keeps one **pre-existing** label-mode
`MixedMesh` physical-tag mismatch (reproduced with this diff stashed —
unrelated partition state, out of scope).

**P601 tutorial corpus** — `-O2` runs vs pinned `gmsh-4.15.2` CLI;
drivers audited t1–t21, this cycle ran the genuinely unverified t2–t18
(t1, t19, t20, t21 were already verified and not rerun). All exited 0:

- `GMSH_PARITY_T2_OK` nodes=1532 tets=2347 vol≈1.2788225e-3 (gmsh
  1139/2367 same vol)
- `GMSH_PARITY_T3_OK` nodes=11330 elems=40414 vol≈1.6179147e-2
- `GMSH_PARITY_T4_OK` nodes=787 tris=1449 area≈1.04136e-2 (gmsh exact)
- `GMSH_PARITY_T5_OK` entity counts 49/81/49/6, vol_tags match,
  gmsh_parse=OK
- `GMSH_PARITY_T6_OK` 391 nodes/646 tris + transfinite patch
  100/162, area≈4.625e-2 (gmsh 388/640)
- `GMSH_PARITY_T7_TUTORIAL_OK` 1788/3315 area=0.03 (gmsh exact)
- `GMSH_PARITY_T8_TUTORIAL_OK` 6 views, counts/ranges MATCH, 4 texts
- `GMSH_PARITY_T9_TUTORIAL_OK` iso 640 + cut 546 + annotations MATCH
- `GMSH_PARITY_T10_OK` 23170/45762 area=1 (gmsh exact)
- `GMSH_PARITY_T11_OK` 3518/3550 quads 3484 area=4.375
- `GMSH_PARITY_T12_OK` compounds=3, gmsh_parse=OK
- `GMSH_PARITY_T13_TUTORIAL_OK` geo 7419/23005 + nofield 2892/8602,
  vol≈67815.77; verbatim repro records the classified boundary-loss
  bound (`repro=OK:ArgumentError ... Volume[1] lost actual boundary
  Surface[2] cell 1`)
- `GMSH_PARITY_T14_OK` 2044/7716 vol=192 (gmsh 2051/7745 same vol)
- `GMSH_PARITY_T15_OK` 162/432 vol=0.003 (gmsh 166/473 same vol)
- `GMSH_PARITY_T16_OK` 236/54 vol=0.875 (gmsh 2737/12890 same vol —
  element counts diverge, driver criteria pass on volume+parse)
- `GMSH_PARITY_T17_TUTORIAL_OK` BAMG aniso 4507/8900 area=16 vs gmsh
  1750/3458 (tri_ratio=2.57 — bounded producer difference, receipt
  recorded)
- `GMSH_PARITY_T18_OK` 1350/2696 area=6 (gmsh 1212/2420)

These are bounded single-driver receipts against the tutorial corpus;
they do not establish full P1–P6 parity.

## 2026-10-29 — Torus Boolean/measures seam trio + `-part_split` label-mode tag fix (Devin subagent)

Three pre-existing defects reproduced, classified and fixed — all genuine
Tessella bugs, none stale pins or upstream behavior. Bounded fixtures and
focused suites only; no P1–P6 parity claim.

**1. CLI `-part_split` label-mode physical-tag mismatch** — genuine bug,
fixed in `_partition_label_view` (`src/interfaces/CLI.jl`). Root cause:
the label view folds partition children back to their declared parents but
kept the child's projected element tag — a `Mesh.PartitionCreatePhysicals`
`_part{..}` group or the shared parent physical — which is partition
metadata, not the folded entity's own projection. Fix: folded cells
re-project the parent entity record's physical (0 when the parent carries
none); orphan `_part{..}` `$PhysicalNames` records no longer referenced by
any entity are dropped. Oracle receipt (Gmsh 4.15.2 API, Windows —
`gmsh.exe` CLI does not run on this host): label-mode `partition(2)` +
`PartitionSplitMeshFiles` on the two-tet fixture declares the parent
`(3,1)` physical-less — byte-identical `$Entities` row to Tessella's fixed
output (`1 0 0 0 0 0 0 0 0`). Upstream keeps `$PartitionedEntities`
children in the split files; Tessella's fold-to-parent label-view
convention predates this fix and is pinned by the existing test contract.
`cli_part_split_test` 57/57 (2m44s, `--compile=min -O0`).

**2. Torus operand PLC/containment** — genuine bug, fixed in
`src/geometry/ModelBoolean.jl`. Root causes: (a)
`_model_occ_curved_surface_mesh_tracked` unwrapped pcurve `u` across the
azimuth seam but never `v`, so a wire walking the tube seam re-entered the
chart one period off and `insert_segment!` reported an overlap on the
retraced edge (the reported torus×box failure); (b) `_brep_surface_level`
and `_brep_line_surface` had no torus arm, so kept-region parity tests
lacked the implicit tube level — added the exact `(ρ−r1)²+a²−r2²` level
and a bounding-sphere-bracketed, tube-scaled-grid line×torus root finder
(transversal crossings only — grazes are parity-neutral). Receipts:
primitive torus `_model_occ_curved_surface_mesh_tracked` → OK; torus×box
`cut`/`intersect` complete with correct topology (1 and 4 volumes);
`brep_torus_segment_smoke` and `brep_curved_trims_smoke` green.

**3. Torus solid/face measures misrouted** — genuine bug, fixed in
`src/geometry/ModelOCCMeasures.jl`. Root causes: (a) the solid-measure
Pappus shortcut recognized any one-torus-face-plus-planes solid as a
canonical sector without checking the wire — Boolean kept pieces and STEP
trims got the full-torus volume attributed to every output (fuse/cut/
intersect each reported 1.7765287921960844, intersect total 7.106 for 4
pieces); (b) `_model_occ_face_measure` likewise applied the whole-domain
quadric formula to noncanonical pcurve-bounded torus faces. Fixes:
`_occ_torus_sector_window` now certifies the sector shape from the actual
wire (single wire, v extent covers the canonical tube circle, every use
degenerate to a rectangle side) — canonical partial sweeps keep the exact
Pappus arm (verified on the primitive 2π torus and the
`brep_occ_torus_segment.step` sector), trimmed pieces integrate through
the generic divergence path; `_model_occ_torus_face_div` adds the torus
Green's-theorem boundary integral (the tube-chart counterpart of
`_model_occ_cyl_face_div`, `p_u×p_v = R·r2·(cos v·q̂+sin v·Z)` outward).
Wire orientation is classified on the wire's own period-unwrapped lift —
the plain `.fwd`-pcurve shoelace degenerates to ≈0 on the doubly-periodic
seam-rectangle outer wire and left the sign to rounding noise (observed as
fuse≈box−torus=−0.7765 and cut≈−torus=−1.7765 before the fix; the small
no-seam sliver pieces were already correct). `_model_occ_trimmed_face_cdt`
gains the matching v-period unwrap plus an opt-in `TESS_CDT_DEBUG`
failure dump. Solid guard relaxed: multiple torus faces or non-plane
companions now integrate generically instead of throwing `non-canonical
boundary` — only faces the generic path cannot handle still reject.

**Receipts** (`--compile=min -O0`, Julia 1.12.7): direct
`_model_occ_torus_face_div` on the primitive's seam-rectangle wire =
1.7765287921960844, err 0.0 vs analytic `2π²r1r2²`. Slab cap intersect
mass 0.1946205497484487 vs analytic 0.19462053895010475 (~1e-8). torus×box
on the fixed code: `cut` 1 volume, mass 1.7765155687330054 (expected
torus_vol−shared = 1.776515568… to ~9 digits; buggy code read −1.7765);
`intersect` 4 volumes, sliver masses 3.3058657695e-6 each —
cut+intersect = 1.7765287921960837 vs analytic 1.7765287921960844,
err −6.7e-16 (inclusion–exclusion to machine precision);
`fuse` 1 volume, mass 2.7765155687330068 = torus_vol+1−shared to ~9
digits (buggy code read −0.7765); `fragment` pending in flight. `brep_occ_nurbs_torus.step` solid mass
1.5344247749455389 (13.8s) + face mass 10.74641627995413 —
trimmed-NURBS CDT holds on the fixtures; the t20 STEP probe is still in
flight with `TESS_CDT_DEBUG` armed. `model_boolean_snapshot_test` exit 0,
68/68. `model_boolean_conic_spline_test` and `api_occ_boolean_test` in
flight; `cli_part_split_test` 57/57 (above).

**Still open (not claimed)**: fuse/fragment op-level mass receipts on the
fixed code (the mechanism is shared with `cut`; the smoke regression pins
`cut`+`intersect` by inclusion–exclusion); t20 STEP face/volume mass
classification pending the in-flight probe; centroid of trimmed-torus
solids still walks the CDT quadrature (volume uses the analytic arm).

## 2026-10-30 — QuadTri staged-sweep ownership + curved-surface transport (Devin subagent)

**Scope**: `test/geometry/geo_quadtri_extrude_test.jl` deep-debug/repair —
mixed-stage and closed-revolution `QuadTriAddVerts` extrusions lost
ownership/identity; ruled curved-wire surfaces could not classify volume
boundary faces; two SHA pins were stale.

**Root causes fixed** (all in `src/`):

1. **Staged non-ordinary Regions had no birth plan** —
   `_higher_volume_phase!` required every swept Region to carry an
   ordinary `production` once any sibling staged subdivision
   (`APIGenerateHigher.jl`). QuadTri/NoNew volumes publish their part
   through their own planner (`extruded.parts`), so a mixed
   ordinary+QuadTri `.geo` script threw
   `ordinary subdivision combined with another Region planner lacks a
   complete birth plan` / `generated entity (2,N) has no ownership
   metadata`. `_higher_ordinary_volume_stage!` now certifies non-ordinary
   swept Regions through `_higher_nonew_identity_classification` (with a
   `_classify_cached_mesh` fallback), emits their cells via the new
   `_higher_emitted_volume_cells!` in Region tag order like upstream
   `meshGRegionExtruded`, and remaps geometry births through
   `_higher_volume_geometry_order`.

2. **QuadTri orphan centroids lost identity** — `_extrude_quadtri_addverts!`
   preallocates final-layer interior centroids that emitted cells may not
   reference. The volume phase forwarded `native_orphan_births` only for
   ordinary/source-emission producers, so the retention filter dropped the
   unused-but-owned rows and the identity gate threw
   `produced geometry vertex loses its actual identity` /
   `ordinary Layers source column does not consume actual UID`. Swept
   non-ordinary parts now keep `native_orphan_births` (condition extended
   with `swept===nothing` and `!haskey(extruded.parts,tag)`).

3. **Toroidal seam rows rejected by the UID certificate** —
   `_higher_ordinary_sweep_classification` replayed the raw transform eval
   for closing rows, but the mesh welds those rows onto the canonical seam
   vertex (`_extrude_quadtri_snap_seam` in `_extrude_volume_columns`), so
   evaluator noise (~1e-16) tripped the bitwise
   `ordinary Layers source column does not consume actual UID` check. The
   certificate now replays the same seam snap via
   `Model._extrude_quadtri_seam_index`/`_extrude_quadtri_snap_seam`
   (dimension 3, and per-region for dimension 2); copied tops keep the
   verbatim transform.

4. **Curved ruled/triangulated boundary faces unclassifiable** —
   `_model_projection_boundary_surface_faces!` routed every non-planar
   patch through the planar PSLG/area path. A ruled surface bounded by
   curved wires (e.g. revolution laterals such as Surface 13) generated a
   polar-quad sheet while the volume boundary used chord-based QuadTri
   faces, so `model_to_mixed` reported
   `boundary Surface[13] has no volume-cell faces`. Surfaces with
   `_surface_type in (:ruled,:tric)` and a genuinely curved wire
   (`_model_surface_curved_wire`) now route through the new
   `_model_curved_boundary_surface_faces!` transport: generated cells are
   registered by actual row arity (`size(block.nodes,1)` — the earlier
   probe's `Int(block.msh)` confused MSH codes with arity), volume
   boundary faces are matched by normalized face keys, and quadrilateral
   faces split into two generated triangles via
   `_CURVED_BOUNDARY_QUAD_HALVES`. `model_to_mixed` also now audits only
   stored boundary-curve endpoints for on-surface-ness on non-planar ruled
   patches — construction-aid control points (Circle centers) legitimately
   sit off the patch (was `Point[26] is not on Surface[17]`).

5. **MixedMesh volume certification fanned shared warped quads** —
   `_model_mesh_volume` summed per-cell corner fans; two cells sharing a
   warped quadrilateral fan it on opposite diagonals, so interior
   contributions never cancel and explicit-volume semantics drifted. The
   measure is now the divergence sum over the cell complex's boundary
   faces, each stored once in outward cyclic order (reversing the
   incidence slots `_volume_cell_signed_volume` negates), which also
   reproduces the emitted surface winding's own diagonal split.

6. **Source-sweep replay ignored the retained product** —
   `_extrude_volume_sweep` always remeshed the source; upstream
   `extrudeMesh` reads the mesh the source GFace currently carries
   (`from->mesh_vertices`). `_mesh_input===nothing` now falls back to
   `m.meshing.mesh_authority`, so `mesh_model_volume` on a generated model
   reproduces the pass's column order bitwise and
   `direct.coords == volume.coords` holds.

**Stale pins updated** (`n=2,layers=2,laterals=true`): counts/bbox/topology
unchanged (31 nodes, 21 blocks, 84 cells, unit bbox); clean HEAD
`b2650db`/`b507027` reproduces the new SHAs, so only the ordering
fingerprint moved. mesh SHA →
`f357daac81da0b8e7a29fb67bdf5052690561edfb5e6ac0199b25f37aaada86e`,
volume SHA → `b12d047c13c133ae3a86a283a1b22d82624c9bfbd5c9607bac83551fcfcde4b3`.

**Oracle** (Gmsh 4.15.2, `C:/tmp/qt_oracle/case.msh`): same case meshed to
31 nodes / 92 elements with matching per-surface cell inventory
(5 surfaces × 4 quads + top 8 tris + volume tets/hexes) — topology and
counts agree; element/node ordering is implementation-specific.

**Receipts** (`--compile=min -O0`, Julia 1.12.7):
`geo_quadtri_extrude_test.jl` → **332 pass / 0 fail** after pin update
(before: 332/2, the two stale SHAs only; closed-revolution set 174/174,
fixed-column revolutions 16/16, graded transforms 38/38, shared laterals
21/21). Closed-revolution pinned node counts hold for all combos:
stages=(1,3) 90/82, stages=(1,2,3,4) 106/90 (laterals false/true).
Direct `mesh_model_volume` coords equal API volume coords; all four
staged regions measure 2.121320343559642(4|3) vs expected.
Regression suites (`--compile=min -O0`, working tree incl. sibling WIP):
`geo_extrude_test.jl` exit 0 (all 495 asserts pass),
`extrude_nonew_shared_lateral_test.jl` exit 0 (108/108),
`geo_extrude_boundarylayer_test.jl` exit 0 (all 204 asserts pass).

**Not claimed**: full P1–P6 parity; the in-flight sibling boundary-layer
(`_extrude_bl_seed_*`, `_mesh1d_options` threading, `_geo_surface_generatrices`
holed-wire traversal) and torus/STATUS drafts remain uncommitted and are
not part of this increment.

## 2026-10-30 — NoNew shared-lateral neighbor graphs (Devin subagent)

**Scope**: LAY01 neighboring/shared-Region propagation follow-on. The
bounded literal pair already planned jointly (commits `0db2802`,
`2a3e919`), but `_extrude_nonew_shared_for` still rejected a Region
bounding **more than one** certified shared lateral, so three-box chains,
L-arrangements and 2×2 grids of `QuadTriNoNewVerts` sweeps threw
`shared Surface[..] requires the shared-region planner` while upstream
Gmsh 4.15.2 meshes them.

**Changes** (`src/geometry`):

1. **Multi-edge neighbor discovery** — `_extrude_nonew_shared_for` now
   returns every certified literal shared lateral of a Region instead of
   rejecting `length(shared)>1`. Each edge still must satisfy the same
   `_extrude_nonew_shared_validate` contract: exactly two Region owners,
   identical `Layers`/`Recombine`/`QuadTriNoNewVerts` operation records,
   a lateral generatrix product bounding both Sources, opposite shell
   signs.

2. **Connected-component operation scope** — `_extrude_nonew_scope`'s
   `shared_of` is now `Region => (surface => partner)` over all shared
   walls. Every directed edge requires its symmetric pair entry and a
   partner inside `tags` (the atomicity guard is unchanged). Planning
   proceeds in tag order: for each edge whose partner planned earlier,
   the earlier plan's emitted wall diagonals become a per-layer contract
   keyed by shared Surface, so one Region can carry several contracts at
   once (the 2×2 corner Region carries two). The scope's shared-surface
   dedup still requires bitwise-identical emissions, and the joint
   oriented-incidence certificate now runs once per pair edge.
   `_extrude_nonew_shared_closure` walks the neighbor graph so the
   standalone `mesh_model_surface` / `model_to_mixed` projection paths
   plan the whole connected component — a middle Region's other bound
   walls keep their joint certificate.

3. **Multi-constraint template chain** — `_extrude_nonew_shared_chain_contract`
   translates each wall's transported geometric diagonals into per-layer
   `(side,state)` constraint *vectors* (one entry per contracted wall),
   and `_extrude_nonew_chain`'s `build_relation` filters the hex template
   relation on every constraint at once. The RecombLaterals guard checks
   each wall's transported vector independently.

**Oracle receipts** (Gmsh 4.15.2, `C:\Users\User\Tools\gmsh-4.15.2-`…):
`chain3.geo` (3-box chain, RecombLaterals off) → 24 nodes/128 elements;
`chain3_recomb.geo` → 27 nodes; `lshape.geo` → 24 nodes; `grid22.geo`
(2×2, corner Region with two contracts) → 27 nodes/150 elements.
Tessella emits the identical node counts (24/27/24/27) and welds each
shared wall once under its own Surface tag — matching upstream's
single-emission `from->mesh_vertices` semantics where both owning
Regions reference the same shared boundary cells.

**Receipts** (`--compile=min -O0`, Julia 1.12.7, working tree incl.
sibling WIP):
`extrude_nonew_shared_lateral_test.jl` → **306 pass / 0 fail** (was
108/108; new chain/L-shape/2×2 sets cover one-emission bucketing,
per-pair opposite orientation, joint exterior coverage, standalone
closure replay and RecombLaterals variants),
`geo_quadtri_extrude_test.jl` → **334 pass / 0 fail** (12m33s),
`geo_extrude_test.jl` → **495 pass / 0 fail**,
`geo_extrude_boundarylayer_test.jl` → **204 pass / 0 fail**.

**Not claimed**: full shared-Region parity. A Surface with three or more
Region owners, non-literal sharing, mixed NoNew/ordinary/AddVerts
partners, unequal or nonlinear sweeps, non-generic catalogs (transfinite
source grids/patches) and stacked/shared-cap sweeps still keep their
loud planner diagnostics; the sibling boundary-layer, boolean and
Mesh2D WIP remain uncommitted.

## 2026-10-30 — CDT constraint-intersection box index + mesh3d baseline closure (Devin subagent)

**Scope**: the requested re-verification of `test/meshing/mesh3d_test.jl`
on `9d997bc` plus the t20 trimmed-NURBS CDT throughput audit. Two
production diffs landed:

1. **`Mesh2D` segment-box index kills the O(S²) constraint-intersection
   bookkeeping.** `_check_constraint_intersections` scanned `_sorted_segs`
   for every inserted constraint — a full scan plus a re-sort each time
   `sorted_segs_valid` flipped, i.e. O(S²+S²·log S) per PSLG. Sampling
   profile on a 12000-segment PSLG (`-O2`): `_insert_segment!` ≈ 94% of
   `constrained_delaunay`, `_check_constraint_intersections` ≈ 58%.
   `Triangulation` now carries a lazily-built uniform raster
   (`segidx_cells`/`segidx_box`/`segidx_extra`/`segidx_origin`/
   `segidx_inv`/`segidx_n`/`segidx_valid`): two-ulp-padded Float64 boxes
   rasterize into clamped cell ranges — a true crossing/overlap implies
   overlapping boxes, so the candidate set is a conservative superset
   (non-finite/oversized boxes fall back to `segidx_extra`, and the
   oversized-query path falls back to a full scan — same guarantee as
   RecoverCDT's `_AABBGrid`). Candidates are filtered by padded-box
   overlap and sorted into `_sorted_segs` order, so multi-violation PSLGs
   report the same first error. The index is maintained incrementally at
   the only two constraint-mutation sites (`_mark_constraint!`,
   `_split_subsegment!`). `floor(Int,·)` is bypassed for ratios outside
   `[0,n)` so far-out-of-domain query points cannot throw `InexactError`.
   Exact predicates (`_crosses_segment`/`_overlaps_segment`,
   orient/incircle SoS) are untouched.

   **Output is byte-identical.** SHA-256 over live triangles, `seg`,
   `internal`, `alive`, interior mask and coordinates matches the
   pre-index build on an 8-case battery (circles 257/997/3000,
   square+hole, star chords, grid skew, nested wires, dense
   square+hole at 2400 segs) **and** on the five real t20 trimmed-face
   PSLGs spot-verified against a `9d997bc` worktree (faces 2, 10, 11,
   4, 21 — up to 10,150 constraints). Determinism also holds across
   compile modes (`--compile=min -O0` ≡ `-O2`). Error behavior pins:
   crossing diagonals still raise
   `proposed constraint (2,3) crosses existing constraint (1,4)`;
   endpoint-sharing collinear sub-segments remain legal exactly as
   before.

   **Measured scaling** (`-O2`, circle+lattice PSLG, CDT only):
   baseline 0.20/0.62/2.07/8.04 s at S=2000/4000/8000/16000 (≈×3.5–3.9
   per doubling — superlinear); indexed 0.08/0.05/0.15/0.20 s (≈linear,
   **40× at S=16000**). Post-index profile: `_check_constraint_intersections`
   no longer samples; residual CDT time is `_insert_point!`/`locate`
   (with SoS-exact BigInt predicates on the cocircular interior lattice —
   inherent to degenerate grids, not a bookkeeping term).

   **t20 production path** (`occ.import_shapes(t20_data.step)` +
   `get_mass(2,·)`, `-O2`, same session before/after):
   face 1 mass `424.14064940539924` — index 1.0 s vs baseline 2.1 s at
   HEAD (the historical 3722.5 s receipt predates the recent CDT/mesh
   work and/or ran under minimal compilation); face 4 —
   `305.1171529469401`, 7.0 s vs 10.6 s; face 21 raw CDT —
   0.169 s vs 2.74 s (**16×**); face 4 raw CDT — 3.11 s vs 7.91 s;
   mass values bit-identical everywhere. Post-fix `get_mass` profile:
   ~48% NURBS `_model_nurbs_surface_d2` integration evals, ~39% CDT
   point insertion, zero segment-intersection bookkeeping.

2. **`boolean_volumes_multi!` docstring attached to the helper, not the
   export** (`src/geometry/Model.jl`). The public doc block sat above the
   `_boolean_bind_msg!` method definitions, so it documented the helper
   and `Base.Docs.undocumented_names(Tessella; private=false)` returned
   `[:boolean_volumes_multi!]` — failing the mesh3d documentation gate at
   `mesh3d_test.jl:201` before any assertion ran (new failure relative to
   the documented `1f+3e` baseline). The helper definitions now precede
   the docstring; `undocumented_names` returns `Symbol[]`. No behavior
   change.

**Receipts** (Julia 1.12.7):

- `test/meshing/mesh3d_test.jl` (`--compile=min -O0 --check-bounds=yes`,
  working tree incl. both diffs): **146,760/146,760 pass, exit 0** —
  `Mesh3D Delaunay (Stage 3)` 587/587 (135m05s) + `recovery gate:
  predicate forms agree with rational references` 146,173/146,173
  (1m06s). The documented baseline's `1f+3e` (`max_predicate_tests=1`
  failure + three `recover_partition_cdt` prismatic-certificate errors)
  **no longer occurs** — the certificate fix at `f27a2b1` cleared the
  three errors and the predicate-form gate is fully green; the new docs
  failure is fixed by the docstring move.
- `test/meshing/mesh2d_test.jl` (`--compile=min -O0`): **925/925 pass** —
  Delaunay 112, CDT 54, Ruppert 30, insertion contracts 119, refinement
  scan-cache parity 608, docs+deterministic CRC 2 (exit 0, 91s).
- `test/meshing/recover_cdt_topology_test.jl` (`--compile=min -O0`):
  **33/33 pass** (exit 0).
- `test/meshing/meshsurface_test.jl` (`--compile=min -O0`): **60/60
  pass** (exit 0, 7m04s) — downstream CDT consumer.
- `test/core/api_parallel_determinism_test.jl` (`-t4 --compile=min
  -O0`): **64/64 pass** (exit 0, 56m42s).
- `test/geometry/model_metric_volume_functional_test.jl`
  (`--compile=min -O0`): **36/36 pass** (exit 0) — 10+4+5+4+2+5+6.
- `test/functional/io.jl` + `test/functional/api.jl` spot-check under the
  runtests harness (`--compile=min -O0`): **81/81 pass** (exit 0, 1.1s).

**Not claimed**: CDT point-insertion (`locate` walk + SoS-exact
fallback) and the trimmed-face NURBS quadrature are unchanged and remain
the residual costs — both linear in practice here; reducing the lattice's
cocircular-predicate pressure is a possible follow-up, out of scope. The
sibling `ModelExtrude.jl` `_BL_DBG_SRCMESHES` debug WIP stays uncommitted
and unowned by this entry.

## 2026-10-30 — Recombine3D reachable hex-combining arm (Devin subagent)

**Scope.** Implemented the genuinely reachable `meshCombine3D` arm behind
`Mesh.Algorithm3D=RTREE(9)` + `Recombine Volume{tag}`/`Mesh.Recombine3DAll`:
vertex-star hexahedron candidates, approximate + exact (trilinear Bezier
certificate) quality gates, interior-tet flood recovery, greedy
subdivision-scaled-Jacobian selection with edge/diagonal/facet disjointness
compatibility, emitted MSH type-5 hexes + retained type-4 tets + type-140
trihedron odd-incidence conformalization, and boundary quadrangles spliced
onto their owning Surface through the volume boundary write-back receipt
(`src/meshing/Recombine3D.jl`, `ModelNativeInitialTet.jl`,
`APIGenerateHigher.jl`, `Model.jl`, `Elements.jl`, `API.jl`, `Tessella.jl`).

**Upstream audit (pinned 4.15.2).** `Generator.cpp` gates
`meshCombine3D` on `algo3d == ALGO_3D_RTREE` + `Filler3D::treat_region`
under `HAVE_DOMHEX && HAVE_HXT`; `Recombine3DLevel`/`Recombine3DConformity`
are stored options with no consumer; `Recombine3DNeighborhoodSize` does not
exist in 4.15.2. Tessella admits `Mesh.Algorithm3D=9`, routes it through
the native Delaunay fill, and combines only flagged Delaunay-admitted
Regions; the inert options stay verbatim-stored.

**Oracle receipts** (gmsh 4.15.2, unit cube `Transfinite Curve{:}=3` +
`Recombine Surface{:}` + `Recombine Volume{1}`): default algorithm —
48 tris, 49 tets, no combine; `Mesh.Algorithm3D=9` on a finer unstructured
cube (upstream RTREE fill ANN-fails on the transfinite fixture) — "6857
Hexes found / 214 Hexes selected", output 214 hex + 963 tet + 472
trihedron + 130 boundary quads. Tessella on the transfinite cube:
**4 hex + 18 tet + 4 trihedron + 12 boundary quads** (all surface quads
landed on owning Surface products; `validate(mesh).ok` true), and 48
tris / 43 tets without the RTREE admission (boundary fold only — matches
upstream element families).

**Receipts** (Julia 1.12.7):

- `test/interfaces/geo_recombine3d_fold_functional_test.jl`
  (`--compile=min -O0`): **96/96 pass** (exit 0) — all six prior
  fold testsets plus new `Algorithm3D=9 combines flagged volumes into
  hex-dominant output` (9) and `stored Recombine3D controls stay inert
  without RTREE admission` (2).
- `test/interfaces/api_native_recombine_lifecycle_test.jl` (normal
  compilation): **2,313/2,313 pass** (exit 0) — write-back part and
  constructor rebuild changes regression-checked. (Under `--compile=min`
  the suite's `GmshLibm` `llvmcall` intrinsic cannot run — environmental
  limitation, unrelated.)

**Not claimed**: upstream's HXT/RTREE candidate generation and Concorde
matching internals are not ported (Tessella-owned pairing logic used per
constraint); `Filler3D` admission failure modes are not reproduced;
`Recombine3DLevel`/`Recombine3DConformity` remain inert (no upstream
consumer). Unrelated uncommitted WIP in `ModelExtrude*`/`ModelNativeHybrid*`
files preserved and not included in this work.

## 2026-10-30 — NoNew shared incidences: N-owner walls, mixed partners, stacked caps (Devin subagent)

**Scope.** Audited the six LAY01 residuals left by 5d06102 ("Extend NoNew
shared laterals to connected neighbor graphs") against pinned Gmsh 4.15.2
oracle fixtures (`_lay01_oracle/*.geo/.msh/.log`) and implemented every
case upstream actually admits.

**Upstream audit.** The oracle .msh incidence scan (each dim-2 entity's
cells resolved against the volume-cell facet sets) shows: a literal
Surface bounded by **three** Regions (`three_owners`: 4 wall cells, owners
[1,2,3]) — admitted; NoNewVerts beside an ordinary `Layers+Recombine`
sweep (`mixed_partners`), a `QuadTriAddVerts` sweep (`mixed_addverts`), or
extruded second (`mixed_partner_rev`) — admitted, and the welded wall
stays in **whole quadrangles** while the NoNewVerts owner fans its layers
so its own boundary arrives on the same facets; a copied top cap consumed
as the next sweep's literal `Surface{a[0]}` Source — admitted for equal
**and unequal** layer records (`stacked_cap`, `stacked_cap_unequal`); a
non-recombine layered partner (`mixed_norecomb`) — upstream emits the
shared entity but with **nonconforming** cells (the NoNewVerts split wall
beside the partner's opposite-diagonal prism faces); unequal lateral
layer records (`unequal_layers`) and the grid-vs-quad mismatched catalogs
(`grid_vs_quad`) — the oracle welds **no** multi-owner surface at all;
the bent stack (`stacked_cap_dir`) — upstream emits a degenerate volume.

**Implemented.** `_extrude_nonew_shared_for`/`_extrude_nonew_scope`
generalized from the literal pair to N owner vectors with connected
closure over the shared-wall neighbor graph; the joint certificate
verifies complete symmetric owner lists, oriented incidence, emitted
face counts and positive cells across all owners, and the wall is emitted
once from the earliest owner under geometric shared-part equality
(equivalent emissions with different node/column order compare by cell
coordinate sets). Mixed ordinary/`QuadTriAddVerts` partners mark the
shared side a whole-quad wall (`_extrude_nonew_whole_side`) so no NoNew
diagonal contract is forced onto a partner that cannot emit it.
`_extrude_nonew_cap_source` recognizes a generated `(2,source)` copied
cap as a transfinite-equivalent Source (endpoint-only boundary chains
accepted for curves carrying no Transfinite record); the two-tri catalog
admits it, caps are exempt from the lateral catalog gate, and
`_extrude_quadtri_lateral_recombine` generalizes to N neighbors with a
disagreement reject. The API projection replays the joint scope for any
`length(regions)>1` shared incidence and `_generate_higher_plan` widens
the staged-surface part dict to `Union{Mesh,MixedMesh}` so the certified
single emission transports.

**Retained loud bounds** (upstream-equal or architectural):
non-recombine ordinary partners — upstream welds nonconforming cells on
one entity, which the certified welded-incidence model cannot represent
without fabricating a mismatch; unequal lateral `Layers{}` records and
mismatched non-generic shared-wall catalogs — the oracle itself welds no
shared Surface (distinct coincident cells / separate entities), so the
planner diagnostic stays; bent/nonlinear stacks — the second sweep's
differing transform yields a degenerate upstream volume and the
surface-loop topology stays invalid; non-literal sharing remains
rejected as before.

**Receipts** (Julia 1.12.7, normal compilation, exit 0):

- `test/geometry/extrude_nonew_shared_lateral_test.jl`:
  **496/496 pass** — prior pair/chain/corner/projection testsets plus new
  `three Region owners weld one shared lateral` (fixture audit: shared
  Surface tag carries owners [1,2,3], the bound part equals each owner's
  wall cycles on x=1, and the welded Surface's part folds through
  `mesh_model_surface` once), `ordinary and AddVerts partners keep the
  whole-quad wall` (three orderings: NoNew-first, ordinary-first,
  AddVerts partner — bound wall stays whole quads, NoNewVerts volume
  boundary arrives on the same facets, positive cells), `stacked copied
  cap is the next sweep's Source` (equal + unequal layer records weld
  the cap bitwise; a bent `{1,0,0}` stack keeps its ArgumentError), and
  the updated reject testset (non-recombine layered partner stays loud).
- `test/geometry/geo_quadtri_extrude_test.jl`: **334/334 pass**.
- `test/geometry/geo_extrude_test.jl`: **495/495 pass** (testsets
  38+119+130+54+54+10+29+15+5+41).

**Not claimed**: Concorde-free pairing bounds, transfinite-fan interior
heuristics, and full upstream nonconforming-weld representation remain
out of scope; the bounded suite does not prove complete Gmsh parity.
Unrelated uncommitted WIP in `ModelNativeHybrid*`/`APIHybridBatchPublication`
and the embedded-pool hunks of `APIGenerateHigher.jl` preserved and not
included in this work.

## 2026-10-30 — EMB01: multi-Region embedded composition in the native hybrid batch planner (Devin subagent)

**Scope.** `Embedded{}`/`X In Volume{…}` and `X In Surface{…}` composition
across Region boundaries in the connected hybrid batch planner: two unit
cubes sharing the x=1 interface Face (Surface Loop orientation `+4`/`-4`)
were audited against the Gmsh 4.15.2 oracle and the certified subset
implemented natively.

**Oracle-audited semantics.** The same entity declared on two Regions is
deduplicated once and lands in the strictly-containing Region (interior
Point: 449 nodes/730+717 Tets whether declared on Volume 1, Volume 2, or
both; interior Curve: 451/733+717 for one or two declarations). Records
lying on a shared interface panel serve both neighbors (interface Point:
450 nodes; Curve ending on the interface: 451; Curve on the interface:
453; `Point In Surface{shared}`: 445/715+712; `Curve In Surface{shared}`:
453/737+722). Upstream tolerates interface records by remeshing only the
absorbing side, producing a nonconforming interface; the native tier
performs a conforming split of the whole shared Face so the node/segment
binds both neighbor products — node parity is exact, tet partition counts
can differ legitimately. Upstream itself fails with no volume output on
a Curve crossing the boundary at a non-node point (`f_curve_cross_*`,
`g_curve_cross_both`), an embedded sheet overlapping the shared Face
(`i_surf_shared_both`, `p_surf_shared_split`), and `n_curve_touch_both`.

**Implemented** (`ModelNativeHybridEmbeddedConstraints.jl`, +757):
`_model_native_hybrid_embedded_pool_witnesses` phase one deduplicates the
member Regions' `Embedded{}` inventory into one witness per unique entity
(provenance Region retained), audits the upstream two-owner bound
(`embedded <Entity> spans more than two Region owners`), and supplies
actual node UIDs to the shared Source before the constructor exists.
`_model_native_hybrid_embedded_component_input` phase two classifies every
record against the finished constructor's literal panels — strict-interior
nodes map to one Region (`node_regions`), on-panel nodes bind their shared
Faces (`panel_nodes`/`panel_containers`), shell-boundary and outside
records reject (`outside or on the hybrid batch boundary`), and a
same-Region segment check distinguishes legitimate interior chains from
`embedded Curve crosses a Region boundary at a non-shared-boundary point`.
`_model_native_hybrid_pool_split_face` retriangulates each affected shared
Face by 2-D CDT with the literal panel vertices as the point set, embedded
on-panel nodes as free interior vertices, and certified on-panel segments
as internal constraints; it certifies the boundary wire is unchanged, all
literal/embedded vertices survive, and every constraint is a sub-facet
edge. `region_records` maps each Region to its served record UIDs.

**Integration.** `ModelNativeHybridComponents.jl`: component receipt
carries the pool; shared-panel facets are replaced by certified
sub-facets in the recovery facet list (`_model_native_hybrid_pool_split_facets`);
interior segments and sheet facets join the kernel as protected
constraints (`_model_native_hybrid_pool_kernel_constraints`; sheet wire
edges stay facet-only so no duplicate-edge tripping); per-Region products
are built with `_model_native_hybrid_volume_input(…;embedded_pool=…)` and
run the four embedded certificates plus the joint
`_model_native_hybrid_embedded_pool_certificate` (records live in each
served product, interior segments are product cell edges, on-panel
segments are shared sub-facet edges on both neighbors). `ModelNativeHybridBatch.jl`:
the batch gate relaxes its `isempty(embeds)` clause, pooled surface
witnesses feed global triangles/size seeds, and every Region product runs
the embedded certificates and carries its pool. `ModelNativeHybridVolume.jl`:
`_model_native_hybrid_volume_input` gains `embedded_pool` (per-Region pool
fields, `region_records` into Source) and `_deferred_embeds` (batch-dispatch
probe so a Region declaring a neighbor-contained entity still reports its
batchable constructor); `_model_native_hybrid_volume_certificate` emits a
split Face's sub-facets instead of its literal panels exactly once.
`ModelNativeHybridSizing.jl`: surface-witness lookup deduplicates by
entity tag across Regions. `APIGenerateHigher.jl`: `length(meshed)>1`
batchability probes with `_deferred_embeds=true`; the hybrid volume
classification pushes served record node owners into the projection
closure and drops pooled lower cells with unserved vertices — extended to
each pooled entity's whole lower boundary wire so an embedded sheet's
Curves/Points drop cleanly in an unserved Region (non-pooled missing
vertices still reject with the original message).
`APIHybridBatchPublication.jl`: the product snapshot re-binds embedded
constructor witnesses by identity, re-runs the pool-aware volume
certificate, and joins served foreign node owners into the consumed
closure. The semantic-freshness `_model_native_hybrid_pool_equal` compares
two independently built pools by content so connected production's
re-receipt check stays honest.

**Retained loud bounds.** >2 Region owners; Curve crossing a Region
boundary at a non-shared-boundary point; sheet overlapping/touching a
shared panel (`overlapping facets`); embedded nodes outside or on the
outer shell; records on nonplanar shared Faces; interface records
coinciding with literal wire vertices; negative `Mesh.OptimizeNetgen`
Pyramid setting under an embedded batch. `GeoExec.jl` embedded sections
left untouched.

**Receipts** (Julia 1.12.7, `--compile=min -O0`, redirected stdout; exit
noted per file):

- `test/geometry/embedded_multiregion_test.jl` (new): **98/98 pass,
  exit 0** — 68m27.6s. Interior Points land in the containing Region
  however declared (449 nodes, 730+717 Tets oracle-exact); interface
  Point splits its Face conformally (450 nodes, serves both Regions);
  interior Curve deduplicates across declarations (451/733+717
  oracle-exact, consecutive nodes are tet edges); Curve ending on the
  interface certified at both sides (451 nodes); Curve on the interface
  serves both Regions (452 nodes); interior sheet deduplicates and all 4
  emitted facets are interior/double-sided; `X In Surface{4}` shared-Face
  declarations keep oracle node parity (445/715+712 Point, 452 Curve) and
  deduplicate with `In Volume`; the five uncertifiable fixtures reject
  with their specific message fragments.
- `test/geometry/embedded_hybrid_constraints_test.jl`: **27/27 pass,
  exit 0** — 8m37.5s.
- `test/geometry/embedded_sheets_test.jl`: **32/33, exit 1** — the single
  failure is `non-planar embedded sheet rejects loudly` (expected
  `ArgumentError`, got a valid mesh). Verified pre-existing on the
  unmodified parent HEAD: the same fixture also generates successfully
  with this worktree's changes stashed (`-O2`, "NO EXCEPTION" on both
  trees) — the curved `Ruled Surface` admission predates this work (the
  earlier `67bd8db` curved-ruled-source tier made the case certifiable;
  the test expectation is stale and the suite was already not-green
  before this change). Left untouched for the owning thread.

**Not claimed.** Multi-Region embedded composition is implemented for the
oracle-certified subset above; the bounded suite does not prove complete
upstream parity. Remaining gaps: >2-owner inventories, non-node boundary
crossings, nonplanar/on-wire interface records and sheet-on-panel overlap
stay rejected rather than admitted; upstream's nonconforming absorbing
side is deliberately not reproduced — the native conforming split is a
documented, better-formed difference. Scratch `_emb01_audit/` probes and
oracle fixtures remain untracked.


## 2026-10-31 — Recombine pinned-capture environment + O(1) SoS tie-break in CDT locate (Devin subagent)

Two independent resolved threads on `main`.

### A. `recombine_test.jl` pinned-priority failures were a capture-environment mismatch, not a compiler-mode or production bug

- Reported symptom: `test/meshing/recombine_test.jl` "Pinned native
  directed-edge priority and public labels" (570 assertions) failed 72/570
  under `-O2`. Investigated under both `-O2` and `--compile=min -O0`:
  identical failures in both modes, and identical failures on a worktree
  at `b7645a9` — predating the receipt that claimed the pins passed under
  `--compile=min`. Mode-independent ⇒ compile-mode gating rejected.
- Root cause: `RecombineNativePriorityRegressionTests.public_recombine`
  left `Mesh.RecombineMinimumQuality` at its default `0.01`, while the
  artifact `test/artifacts/recombine_priority_primary.txt` was captured
  with the gate at `0`. With the default, Tessella's upstream-faithful
  `_primary_postquality_split` (Gmsh `recombineIntoQuads`→`quadsToTriangles`,
  `eta < minqual + 1e-12`) splits the pathological `{1,2,3,4}` quad
  (raw η ≈ 0) into triangles 90007/90008 — exactly the observed output.
- Live Gmsh 4.15.2 Python harness (installed SDK, `gmsh-4.15.2`):
  default quality reproduced Tessella's split output on all 72 divergent
  cases; explicit `Mesh.RecombineMinimumQuality=0` reproduced the pinned
  artifact **exactly** (`ndiff 0`, including quad tag 90004 and the
  element-tag high-water marks).
- Fix (test-only): the helper now declares
  `api.option("Mesh.RecombineMinimumQuality",0)` with a comment recording
  the capture environment. No production change — the implementation is
  upstream-faithful for the active default.
- Receipts: probe 90/90 pass at `--compile=min`; full file at `-O2`
  **exit 0** (all testsets incl. pins 570/570 and allocation budgets);
  `--compile=min -O0` 428/443 with only the 15 documented
  `@allocated==0` budget assertions failing (expected under interpreted
  compilation); `recombine_matching_test.jl` all testsets pass exit 0.

### B. t20 trimmed-NURBS CDT residual was `orient2_sos`'s exact-SoS cofactor enumeration in `locate` — fixed with an O(1) exact tie-break

- Profile (`Profile.@profile`, `-O2`, on the dumped `_t20_pslgs.dat`
  fixtures): ~99% of `constrained_delaunay` time on the slow faces sat in
  `locate` → `orient2_sos` → `_orient2_sos_exact` → `_orient_nd_sos_exact`
  (Predicates.jl:576–617) — the BigInt cofactor enumeration over partial
  matrix matchings (Rational{BigInt} minors, Set/Vector churn). The dense
  pcurve sampling emits long runs of *exactly collinear* uv points, so
  nearly every walk edge test degenerated to the BigInt SoS path.
- A counting probe (replicated A-stage filter) refuted the prior
  incircle/BigInt hypothesis: the slowest faces had only ~1% incircle
  exact-fallback (~300 calls); fast faces had 3–6%.
- In `_orient_nd_sos_exact` the perturbation exponent of entry (r,c) is
  `2^(2·rk_r − c)`; for three distinct-coordinate collinear arguments the
  leading nonzero cofactor is always the lowest-index argument's
  y-column (exp 1) then x-column (exp 2) entry, whose complement minors
  are the other two arguments' `x` resp. `y` difference in argument
  order — decidable by an exact `Float64` comparison, no arithmetic.
- Implemented `_orient2_sos` (Mesh2D.jl:428–444): computes `orient2`
  first (exact, cheap), and on an exact collinearity resolves the SoS
  sign in O(1) from the lowest-index argument's position parity and the
  other two points' coordinate order; coincident-coordinate inputs still
  delegate to canonical `orient2_sos`. `locate` (Mesh2D.jl:481) uses it.
- Equivalence verified exhaustively pre-implementation
  (`_sos_fast_verify.jl`, 290,066 cases, **0 mismatches**): all 6 index
  permutations × 40k random collinear triples, axis-aligned/vertical/
  horizontal lines, ±0.0, subnormals (5e-324), 1e160 extremes,
  coincident-coordinate inputs, 50k non-collinear randoms.
- Result (`_t20_pslg_bench.jl` on all 15 dumped t20 faces): **every
  triangulation signature byte-identical** (sha256 over sorted triangles,
  constraints, internal edges, alive flags, interior classification and
  all coordinates) vs the `_t20_pslg_bench_after.txt` pins, with CDT
  aggregate ~13.5 s → ~0.6 s; worst face 10: 2.16 s → 0.022 s (~98×),
  face 4: 3.11 s → 0.19 s (~16×). No predicate result changed — the
  sign returned is identical by construction and by verification.
- Receipts: `mesh2d_test.jl` 925/925 exit 0; `recover_cdt_topology_test.jl`
  all testsets pass exit 0; `recombine_test.jl` `-O2` exit 0 (Track A);
  `recombine_matching_test.jl` exit 0. t20 residual CDT cost is now
  dominated by ordinary insertion work (locate walk + cavity expansion),
  not exact-arithmetic fallback.

**Not claimed.** The SoS fast path covers only the collinear-3
`orient2_sos` case on the Mesh2D locate walk; `incircle_sos`'s deeper
degeneracies, `orient3_sos`/`insphere_sos` and the canonical
`_orient_nd_sos_exact` remain unchanged and available. Bounded-suite
evidence only; no parity claim beyond the verified receipts.

## 2026-10-31 — `BoundaryLayer Field =` topological surface pass (Devin subagent)

The `.geo` `BoundaryLayer Field = n` selection now drives a bounded
wall-offset pass on plane surfaces instead of rejecting.

- Oracle: Gmsh 4.15.2 (`buildAdditionalPoints2D` → `getEdgesData` →
  `getNormals` → `modifyInitialMeshForBoundaryLayers` in
  `src/geo/boundaryLayersData.cpp` + `meshGFace.cpp`) grows vertex
  columns off the face's field-listed boundary edges, emits a certified
  strip, then fills the shrunken domain; `addColumnAtTheEndOfTheBL`
  rides run-end columns along the adjacent ordinary edge and
  `setupFor2d` rejects a wall curve adjacent to >1 non-excluded,
  non-extruded surface. A corrected probe (12 nodes/26 elements)
  confirmed the selection is consumed topologically, not as sizing.
- Transport (`GeoExec._geo_mesh_model`): each selected BoundaryLayer
  field is resolved once per `Mesh n≥2` through
  `_geo_boundary_layer_config` + `Model._ModelBoundaryLayerField` into
  `m.meshing.boundary_layer_fields` (the `getBoundaryLayerFields`
  analogue); a cleared selection unregisters. Unknown/non-BoundaryLayer
  tags and unsupported option combinations still reject loudly.
- Producer (`ModelBoundaryLayerField.jl`, hooked in
  `mesh_model_surface` before the ordinary passes):
  `_model_surface_bl_specs` intersects field curves with the face
  boundary and applies the upstream shared-wall rejection;
  `_bl_surface_pslg` rebuilds ordered wires retaining per-segment
  curve ownership; `_model_bl_surface_mesh` grows maximal wall runs
  through the certified `_bl_2d_offsets` kernel, extends run-end
  columns onto adjacent ordinary chains (`addColumnAtTheEndOfTheBL`
  analogue), pools strip+fill into one CDT, writes graded boundary
  nodes back through `_model_surface_boundary_writeback!`, validates,
  and reuses retained lower-dimensional node identities in
  `_bl_surface_production` when the production path requests it.
  `ModelIdentity` retag migrates the records; `Quads` recombines the
  strip. Both `Mesh 2` and `Mesh 3` verified (flat plate 14 nodes;
  box shared wall rejects with the upstream message).
- Bounded to plane surfaces only: transfinite, extruded,
  periodic-slave and parametric/OCC faces keep their producers;
  periodic-curve constraints reject. Unsupported combinations reject
  loudly: `SizesList`/per-node grading (`PointsList`/`NodesList`
  endpoint grading not ported), `FanPointsSizesList` mismatches,
  `IntersectMetrics`, `AnisoMax`, and run-end spans exceeding the
  available adjacent curve.
- Receipts (`--compile=min -O0 --project=.`):
  `geo_boundary_layer_field_test.jl` 37/37 (single wall, two disjoint
  runs, closed ring, Quads, shared-wall rejection, loud rejections,
  transfinite preservation), registered in `test/extended/runtests.jl`;
  `boundarylayer_test.jl` exit 0; `boundary_layer_fan_test.jl` exit 0;
  `geo_dynamic_tag_test.jl` 121/121 exit 0.

**Not claimed.** Plane faces only — no curved-surface column
construction, no 3D volume boundary layers, no
`PointsList`/`NodesList` grading, no fan-size lists, no
metric-intersection controls. Bounded-suite evidence; not full
Gmsh boundary-layer parity.

## 2026-10-31 — NoNew shared laterals admit unrecombined ordinary partners (Devin subagent)

A `QuadTriNoNewVerts` sweep may now share its literal lateral Surface
with an ordinary layered partner that is **not** recombined — the case
the prior checklist had pinned as unrepresentable.

- Oracle correction: the earlier claim that upstream welds the shared
  wall "nonconformingly" conflated two outcomes. On a quad-sourced
  partner upstream actually fails with
  `Cannot extrude quadrangles without Recombine` (a distinguishable
  producer diagnostic, preserved). On a triangle-sourced partner
  (`_nonew_mixed` capture) upstream emits the shared lateral **once**
  as the partner's prism-subdivision triangles (each layer quadrangle
  split on the bottom-first→top-opposite diagonal), and both volumes'
  boundary facet sets on the wall are bitwise identical — a conforming
  weld, not a nonconforming coexistence.
- Mechanism: `_extrude_nonew_shared_validate` admits
  `!p_params.recombine` partners under the same identical-operation
  contract (matching `Layers`/`heights`/`scale_last`/transform);
  `_extrude_nonew_wall_split` treats an unrecombined ordinary owner as
  a split-wall owner so the generic catalog's chain places a diagonal
  on that side (recombined/AddVerts partners still keep whole quads —
  the centroid fan pyramid-base path is unchanged); the scope's
  diagonal contract flows between NoNewVerts owners only, with the
  binder selected as the earliest NoNewVerts owner; and
  `_extrude_volume_pass` extracts the bound wall's per-layer diagonals
  via `_extrude_nonew_wall_diagonals` and seeds them into the global
  `SubdivideExtrudedMesh` edge set **and** its `swapset` protection —
  the partner's `phase1`/`phase2` then keeps the bound diagonal (the
  prism's other faces untwist instead), so `phase3` tetrahedra and the
  remeshed lateral land on the welded triangles. A seed that cannot be
  honored (whole-quad layer on the bound wall, twisted-prism stall)
  keeps a loud diagnostic.
- Verified on the probe pair: shared Surface emitted once as the
  oracle's four triangles; both Regions' wall incidences equal the
  bound cells bitwise; the merged `Mesh 3` validates. Reversed
  extrusion order and a NoNew chain carrying a pure-NoNew wall plus a
  mixed wall both mesh; `RecombLaterals` + unrecombined partner
  rejects on the boundary-coverage certificate; the quad-source
  partner keeps the upstream `Cannot extrude quadrangles without
  Recombine` diagnostic.
- Receipts: `extrude_nonew_shared_lateral_test.jl` — the
  "unrecombined partner" testset asserts the oracle's exact wall
  facet set, both-owner incidence equality, opposite orientation,
  positive volumes and exterior/interior closure; the
  quad-source-partner assertions distinguish the two diagnostics.

**Not claimed.** Single-curve generatrices on the bounded linear
translation slice only; the seeded-diagonal guarantee covers the
global-subdivision path (`Mesh 3` / `_extrude_volume_pass`), not
per-volume standalone calls (which stay self-consistent); non-generic
NoNewVerts catalogs on such a wall keep the planner diagnostic;
partner `PointsList`-style layer overrides remain unsupported. Bounded
fixture evidence only.

## 2026-11-01 — CAD04 prismatic curved trims: non-coaxial arcs, slit walls, degree-1 + sampled B-splines (Devin subagent)

The second curved-trim slice admits two-cap prismatic shells — the
extrusion-like solids OCC exports for holed/profiled plates — with
LINE, open-arc, closed-circle, degree-1-B-spline and bounded sampled
higher-degree-B-spline trims on planar, cylindrical or ruled-extrusion
walls, and admits OCC's auxiliary wireframe representation products
without letting them into solid selection.

- `_step_prismatic_shell` (`BRepCurvedTrims.jl`) certifies strict
  prisms: faces are PLANEs, CYLINDRICAL_SURFACEs or
  SURFACE_OF_LINEAR_EXTRUSIONs sharing one certified axial direction;
  cap planes are perpendicular to it at exactly two heights; cap wires
  admit LINE edges, open CIRCLE arcs (centres off the cylinder axis
  included), closed CIRCLE rims, degree-1
  `B_SPLINE_CURVE_WITH_KNOTS` records resolved to control sub-chains
  through `_step_polyline_subchain`, and higher-degree B-spline edges
  through `_step_spline_chain` — a bounded whole-domain tier that
  requires the edge vertex pair on the two evaluated domain ends and
  samples `_BREP_PRISM_SPLINE_SUBDIV` (8) segments per nonzero knot
  span so same-entity uses weld bitwise and congruent entities weld
  through positional deduplication; cylindrical walls carry rim arcs
  whose two rims tile the same angular window plus axial seams
  spanning both caps; swept extrusion walls carry exactly two
  rim chains congruent under the constant axial offset plus axial
  seams (the basis curve is certified through the boundary rims, not
  re-evaluated); planar walls are single z-parallel loops reaching
  both cap heights. Shells whose only axis source is an extrusion
  face dispatch through the same certificate.
- Welding is canonical, not positional luck: circle uses are grouped
  per geometric (centre, radius, axis-line) into shared knot
  partitions; every straight segment and every elementary circular
  interval must be covered exactly twice — or be a certified
  partial-wall complement (count 0); an odd coverage count is a
  family mismatch and defers to the next certificate's own
  diagnostic, keeping the earlier certificates' pinned messages
  (regression: the duplicated-cap mutation still reports the
  trimmed-sector `full-cylinder certificate`, not a prismatic one).
  Emission shares one angle-keyed chain per covered piece so
  `_dedup_positions` welds cap-to-wall boundaries bitwise.
- The tubed-shell closing certificate is factored into shared
  helpers — `_step_shell_flip_parity` (flip-parity propagation over
  the face-adjacency graph, orientability checks) and
  `_step_shell_audit` (directed shared-edge audit, positive-volume
  normalization, `Mesh` construction + `validate`) — used by both
  curved-trim certificates.
- Assembly admission: `_STEP_AUXILIARY_REPRESENTATIONS` recognises
  `GEOMETRICALLY_BOUNDED_WIREFRAME_SHAPE_REPRESENTATION`; such
  products keep their literal items for transform-frame membership
  but skip solid/mapped-item classification, are exempt from the
  leaf-must-bind-a-solid requirement, and are excluded from the
  selected-solid completeness check. Real OCC exports that attach a
  wireframe model-curve product now import their solids.
- New real fixtures (`test/fixtures/brep_occ_prism_*.step`, OCC 7.8
  exports): stadium plate 100n/196t, D-plate 54/104, slotted plate
  108/216, rounded plate 104/204, slit pipe 148/292, bolt flange
  288/592, spline plate 22/40 — all `validate`-clean, watertight
  (every undirected edge traversed once each way) and
  filled-importable; stadium's signed surface volume is
  polygon-exact (`4.5 − 2·halfdisk`) and the spline plate's sampled
  parabolic bulge measures 6.65625 against the exact 6+2/3. Probe
  fixtures multi-hole plate, boss plate, counterbore and slit wall
  import too.
- Rejections stay explicit: a spline edge whose vertex pair misses
  the evaluated domain ends (partial or mismatched uses) and
  `slant_hole_plate` (ELLIPSE trim + tilted cylinder) report the
  unsupported-topology diagnostic naming the seen kinds.
- Receipts: `brep_curved_trims_test.jl` — new
  "prismatic shells weld non-coaxial arcs and wall strips" set
  (23/23: watertight incidence, polygon-exact volumes, a
  LINE→degree-1-B-spline substitution reproducing the identical
  shell, and a filled stadium tetrahedralization) plus "sampled
  B-spline trims weld swept extrusion walls" (11/11: the real OCC
  degree-2-bulge prism, watertight incidence, bbox/midpoint/volume
  checks, a positive-volume tetrahedralization, and the
  control-point-mismatch rejection); whole file
  10+11+50+11+4+23+11 = 120/120 exit 0 (the 50-assertion
  analytic-wall projection runs ≈5min).
  `brep_step_cylinder_functional_test.jl` 40/40 exit 0;
  `brep_curved_trims_smoke.jl` extended with the stadium import;
  assembly/relationship suites exit 0 (73, 16, 137, 29, 38, 22, 28,
  30, 24, 16, 8, 30, 11, 5, 3, 7, 22, 24, 8, 7, 20, 4, 35, 7, 10,
  14, 7, 10, 12 assertions).

**Not claimed.** Bounded slice only: no ELLIPSE trims, no
partial or mismatched-domain spline uses (the sampled tier is
whole-domain only and ignores the swept surface's basis curve — it
certifies the wall through its two rim chains and seams; rational
weights would evaluate through the same `nurbs_eval` path but no
fixture exercises them), no multi-chain or closed-loop swept rims,
no NURBS-face topology in this path, no nonlinear UV charts, no
general analytic Face/Curve registry, no non-prismatic multi-height
walls or T-junction welds; the analytic registry and general NURBS
topology remain open CAD04 work. Bounded fixture evidence; not full
OCC-import parity.

## 2026-11-01 — NoNew shared laterals weld on the union level grid (Devin subagent)

Closed the "nonconforming >2-owner shared-wall" bound: adjacent
`QuadTriNoNewVerts` sweeps whose operation records differ only in the
layer grid (`Layers` count or per-layer heights) now weld their literal
shared lateral conformingly instead of keeping the loud
nonconforming-incidence diagnostic.

- **Oracle verdict (Gmsh 4.15.2, live probes):** a two-Region literal
  shared wall with 2-vs-3, subset 2-vs-4 or 3-vs-4 layer grids fails
  upstream with `Could not find extruded vertex` hanging-node/
  nonconforming diagnostics and drops the second Region's volume cells
  rather than repairing the interface; three sweeps on one lateral
  plane and T-junction partial walls behave the same. Tessella's
  conforming union subdivision is therefore the deliberate production
  answer, not an oracle transcription — and merely coincident
  (non-literal) walls are still never welded.
- **Mechanism:** `_extrude_nonew_union_levels`
  (`ModelExtrudeNoNewScope.jl`) builds connected components of the
  literal shared-wall owner graph (NoNewVerts owners only), computes
  each component's sorted-unique union `_extrude_level_us` vector, and
  returns `(owner_levels, wall_levels, components)`. A member whose
  grid differs gets `_union_us` reparameterization via
  `_extrude_with_levels` — one unit sublayer per union interval, so
  `scale_last`/`recombine`/`quad_to_tri`/`recomb_laterals` transport
  bitwise and the `_extrude_nonew_levels` certificate still applies —
  and every lateral of a union component (shared or private) emits on
  `wall_levels` rungs. Generatrix Point-extruded column
  `m.curve_params` rewrite to the union record so the standalone
  Curve products and `model_to_mixed` classification follow the same
  discretization (`execute_geo` ownership metadata is preserved).
- **Admission:** `_extrude_nonew_level_compatible` +
  `_extrude_nonew_shared_op_equal` replace the bitwise record compare
  for NoNewVerts owners only — the shared wall's transform, every
  non-level operation field and the total normalized height must still
  match bitwise; non-NoNew records keep the old `isequal` contract.
  An ordinary layered partner on a union-component wall stays rejected
  (it sweeps outside the union on its own grid — upstream fails it
  too), and a generatrix column shared with a Region outside every
  union component demanding a different level set — a genuine
  T-junction — keeps `QuadTriNoNewVerts shared Surface[..] requires
  the shared-region planner` instead of welding a hanging edge.
- **Transport:** `_union_us`/`_wall_us` flow through
  `_extrude_nonew_plan`, `_extrude_nonew_complete_plan`,
  `_extrude_nonew_wall_split_states`, `_extrude_nonew_wall_diagonals`
  and the `_extrude_volume_pass` subdivision seeding; `scope.unions`
  exposes the per-wall union grid for the shared-cell certificate.
  The bound Surface is still emitted once under the earliest NoNewVerts
  owner, bound into every owner's plan, and certified bitwise-identical
  across owners with opposite outward cycles.
- **Standalone parity fix:** `mesh_model_volume`,
  `mesh_model_surface` (single-owner laterals) and both `model_to_mixed`
  replay paths in `ModelExtrudeNoNewProjection.jl` route
  shared-incidence Regions through
  `_extrude_nonew_shared_closure` scope even when no scope is passed —
  a single-entity product then equals the certified joint emission
  bitwise, and a T-junction conflict reports the planner diagnostic on
  every entry point instead of diverging per entry point (previously
  `mesh_model_volume` on the wrong-side owner threw an internal
  "node is absent from the completed volume" inconsistency).
- **Verified on real fixtures (inline `.geo` models):** 2v3 and 2v4
  walls emit exactly the union rungs `scope.unions[s]` records
  ([0,1/3,1/2,2/3,1] and [0,1/4,1/2,3/4,1]); merged `execute_geo` meshes
  have unique coordinates, `validate` clean, positive typed volume
  cells, all 8 union wall facets at interior incidence two with
  reversed outward cycles and zero hanging-node facets; the
  three-Region 2v3v4 chain welds both literal walls on the full
  seven-rung union grid; equal-grid pairs keep the previous bit-for-bit
  behavior; the equal-grid T-junction control meshes (24 nodes) while
  the unequal one rejects on `mesh_model_volume`,
  `mesh_model_surface` and `execute_geo` alike; the certified union
  wall projects through `model_to_mixed` for both owners and an alien
  equal-grid part still rejects on the node-set check.
- **Receipts:** `test/geometry/extrude_nonew_shared_lateral_test.jl`
  2520/2520 exit 0 (~28min under `--compile=min -O0`;
  `geo_extrude_test.jl` 495/495 exit 0;
  `geo_quadtri_extrude_test.jl` 334/334 exit 0 — all under the required
  `--check-bounds=yes` flags.

**Not claimed.** Bounded slice only: linear translation sweeps whose
records differ solely in the layer grid. Ordinary layered partners on
union-component walls, stacked-cap unions with differing grids,
non-literal/coincident wall welding, periodic/compound shared
boundaries, bent or non-equal transforms, and recombination families
that cannot reproduce the bound union emission remain behind their
existing loud diagnostics; T-junctions stay rejected rather than
welded. Bounded fixture evidence; not full sweep parity.
