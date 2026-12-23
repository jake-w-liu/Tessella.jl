# Tensor Surface generation

`Mesh.Algorithm = 7` is BAMG, the anisotropic mesher that Gmsh uses. Tessella has
its own implementation in Julia. A tensor field gives the size in every direction;
a scalar field works too.

A Surface is first filled by Delaunay insertion. BAMG then adds, moves and removes
vertices in the parameter plane until the number of triangles settles. The field
is read in space and carried into the plane with the Surface's own tangents. The
size factor, the size limits, `Mesh.AnisoMax` and the curvature sizes all apply.
With `Mesh.MeshSizeFromCurvature` the size follows the two principal curvatures,
or only the larger one if `Mesh.MeshSizeFromCurvatureIsotropic` is set.

Curves keep the Lines they have. Holes, embedded Points and Curves, and
recombination algorithms 0–3 are supported. A Point on an embedded Curve divides
the Line it lies on. On whole spheres, cylinders, cones and tori, and other closed
Surfaces, Gmsh's own BAMG stops with an error; Tessella meshes them, but without
embedded entities or full-quad recombination.

Counts are close to Gmsh's. The meshes are not identical.

## A bound on the edges

The overload with an explicit field meshes a planar Surface so that no edge is
longer than a given length in the metric:

```julia
field = MathEvalAnisoField(m11="4+12*x", m22="1", m33="1")
mesh = mesh_model_surface(model, surface_tag, field;
    max_metric_edge=2.01, max_nodes=100, max_triangles=200)
```

Every edge of the triangles satisfies
`metric_edge_length(field, a, b) <= max_metric_edge`. This length is read at both
ends and at the middle of the edge, so a field that changes quickly between
these points can go unnoticed. The bound says nothing about angles.

The field is used as it is given: the size factor and size limits of the model
do not apply. Curves without a mesh are divided to meet the bound. Curves that
have a mesh, or are transfinite, keep it; if one of their Lines is too long, the
call throws an error. With recombination, the bound holds for the triangles before
they are combined. Transfinite and extruded Surfaces and periodic slaves are
refused.

The call works on a copy of the model. If it fails, for example because
`max_nodes` or `max_triangles` is too low, the model is unchanged. The
[session endpoint](api_metric_surfaces.md) publishes the mesh in the current model.
