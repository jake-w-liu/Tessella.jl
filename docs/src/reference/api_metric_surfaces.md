# Explicit tensor Surface endpoint

`API.mesh.generate_metric_surface(tag; max_metric_edge=1.0,
max_nodes=10_000_000, max_triangles=20_000_000)` meshes a planar Surface with the
background field chosen by `API.mesh.field.set_as_background_mesh`. No edge is
longer than `max_metric_edge` in the metric of that field. The size factor and the
size limits of the session apply once.

The method is described in [Tensor Surface generation](metric_model_surfaces.md).
It supports holes, curved boundaries, embedded Points and Curves, and
recombination algorithms 0–3.

The Lines of the Curves must already meet the bound, or the call throws an error.
Generate them fine enough first, for example with transfinite Curves and
`API.mesh.generate(1)`. Curves without a mesh are divided by the call itself.

The model must have this one Surface and no Regions, and its elements must be
linear. Transfinite and extruded Surfaces, periodic slaves, `Mesh.MeshOnlyEmpty`,
`Mesh.MeshOnlyVisible` and queued homology requests are refused. For all other
models use `API.mesh.generate(2)` with `Mesh.Algorithm = 7`.

`Mesh.Renumber = 0` keeps the existing node and element tags, and `Mesh.SaveAll`
has its usual meaning. If the call fails, the session's mesh and tags are
unchanged.
