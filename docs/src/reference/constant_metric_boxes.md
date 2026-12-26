# Boxes with a constant metric

`mesh_box` fills a box with a regular grid of tetrahedra. With a `Metric3` the grid has
different sizes along x, y and z:

```julia
using Tessella
metric = Metric3(9.0, 1.0, 1.0, 0.0, 0.0, 0.0)  # m11, m22, m33, m12, m13, m23
mesh = mesh_box(0, 1, 0, 1, 0, 1, metric; max_metric_edge=1.0)
```

The metric gives an edge `d` the length `sqrt(d' * M * d)`, and no edge of the
mesh is longer than `max_metric_edge`. Here the cells are at most a third as long
along x as along y and z. The grid stays parallel to the axes, also if `M` has
off-diagonal entries. They only make it finer. `M` must be positive definite.

`mesh_box_regions` meshes several boxes with one grid:

```julia
regions = [BoxRegion(0, 1, 0, 1, 0, 1, 3),
           BoxRegion(1, 2, 0, 1, 0, 1, 7)]
mesh = mesh_box_regions(regions, metric)
```

Every face of a box is a plane of the grid, so boxes that touch share nodes and
triangles. `mesh.tet_tag` has the tag of the box, here 3 or 7. Where boxes overlap, the last
one counts, and a box with the tag 0 leaves a hole.

`max_nodes` and `max_tets` limit the whole grid around all boxes, including the
parts outside them. Boxes far apart can exceed them although their mesh is small.

`mesh_box(...; hmax=...)` and `mesh_box_regions(regions; hmax=...)` take one
size for all directions instead of a metric.
