# Curved OCC surfaces

Use `API.mesh.set_recombine(2, face)` to request quadrangles on a particular
OpenCASCADE face. `Mesh.Algorithm` chooses the triangular mesh generator.
`Mesh.RecombinationAlgorithm` controls how those triangles become quadrangles.

| Recombination | Ordinary curved faces |
| --- | --- |
| 0, simple | Pair eligible triangles greedily. |
| 1, Blossom | Use weighted matching to pair eligible triangles. |
| 2, full-quad simple | Coarsen the boundary, pair triangles, subdivide and restore the boundary. |
| 3, full-quad Blossom | Use Blossom matching in the same two-stage subdivision. |
| 4, experimental | Rejected on curved faces. |

Modes 0 and 1 can leave triangles around a pole or along an unfavorable
diagonal. Shared seam edges remain part of the mesh. Modes 2 and 3 require a
nonperiodic B-spline or Bézier patch with a boundary wire. A cylindrical
sector still has periodic support. Use mode 0 or 1 on such a face.

Modes 0 and 1 keep the boundary and embedded curves fixed. The default
optimization can move or remove interior face nodes after pairing. To keep
all nodes at their original positions, set both
`Mesh.RecombineNodeRepositioning` and `Mesh.RecombineOptimizeTopology` to
zero. The quality check can still split a quadrangle into two triangles.

The nonperiodic chart supports `Mesh.Algorithm` 1 (MeshAdapt), 2 (automatic,
which selects MeshAdapt here), 3 (initial mesh), 5 (Delaunay), 6
(Frontal-Delaunay) and 7 (metric refinement). Algorithm 7 needs an
[anisotropic background field](metric_model_surfaces.md). It evaluates edge
lengths in the world-space metric and checks that refinement preserves the
area in the face's parameter domain. The edge bound applies before
recombination.

## A saddle with an embedded line

This patch represents `z = 0.1xy`. At constant `y = 0.3` the straight line
lies on the patch. Its segments must remain edges of the final mesh, each
shared by two surface cells.

```julia
using Tessella
A = Tessella.API
A.initialize()
try
    occ = A.model.occ
    control = [occ.add_point(x, y, 0.1*x*y)
               for y in (-1.0, 1.0) for x in (-1.0, 1.0)]
    face = occ.add_bspline_surface(control, 2; degree_u=1, degree_v=1)
    p = occ.add_point(-0.5, 0.3, -0.015)
    q = occ.add_point(0.4, 0.3, 0.012)
    line = occ.add_line(p, q)
    occ.synchronize()
    A.mesh.embed(1, [line], 2, face)
    A.option("Mesh.Algorithm", 6)
    A.option("Mesh.RecombinationAlgorithm", 3)
    A.mesh.set_recombine(2, face)
    A.mesh.generate(2)
    types, tags, connectivity = A.mesh.get_elements(2, face)
    nodes, xyz, uv = A.mesh.get_nodes(2, face)
    @assert A.model.get_value(2, face, uv) ≈ xyz
finally
    A.finalize()
end
```

Embedded points and curves use the same nonperiodic charts and triangular
algorithms as modes 2 and 3. They also work with modes 0 and 1 or without
recombination. Place embedded geometry on the face and inside its trims.
The mesher checks the supplied vertices and samples each embedded curve
segment at its parameter midpoint. These samples cannot certify an arbitrary
curve between the checked positions.

Full-quad generation pairs consecutive line elements on both boundary and
embedded curves. When setting a transfinite curve count, use an odd number
of nodes to get an even number of elements. The temporary coarse mesh uses
twice the requested size. Subdivision restores the original curve node labels
and evaluates new face nodes at their surface parameters.

After relocation, the mesher checks each quadrangle in both parameter space
and 3D. It splits quadrangles with a concave parameter outline or opposing
corner normals along a diagonal that keeps both triangles oriented. If
neither diagonal works, generation reports an error. A positive `minSICN`
alone cannot establish that all corners turn the same way in parameter
space. Inspect the returned element types if your solver requires an
all-quad mesh.
