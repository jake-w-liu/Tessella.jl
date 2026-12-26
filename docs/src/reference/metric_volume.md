# Metric adaptation of tetrahedral volumes

Use `Mesh.Algorithm3D = 7` or [`-algo mmg3d`](cli_controls.md) for a
volume bounded by triangles. This selects a native Julia implementation
of fixed-surface metric adaptation. It starts with the conforming volume
fill and preserves its boundary triangles, embedded constraints and
material interfaces.

```julia
using Tessella

const A = Tessella.API
A.initialize()
try
    A.model.occ.add_box(0, 0, 0, 1, 1, 1)
    A.model.occ.synchronize()
    A.option("Mesh.Algorithm3D", 7)
    A.option("Mesh.MeshSizeMin", 0.2)
    A.option("Mesh.MeshSizeMax", 0.2)
    A.mesh.generate(3)
    tags = only(A.mesh.get_elements(3)[2])
    @assert sum(A.mesh.get_element_qualities(tags, "volume")) ≈ 1
finally
    A.finalize()
end
```

The algorithm measures edges in the local metric. A scalar size `h`
corresponds to the isotropic tensor `I / h²`. Tensor fields retain their
directional information through edge selection and vertex relocation.
A scalar size callback selects the scalar path. On the surface, the mean
of the longest edges of the triangles touching each vertex supplies a
local size bound. With `Mesh.MeshSizeExtendFromBoundary`, the bound
continues into the volume and grows with the distance from the surface by
at most log(1.3) per unit of length, the gradation of MMG3D.

Each pass considers splitting long interior edges, collapsing short
edges between new vertices, swapping poor tetrahedra and moving new
vertices when the worst local metric quality improves. The algorithm
stops after at most ten passes. The requested size is a target, and
short edges or thin regions can remain where the fixed surface limits
adaptation.

Tessella uses its own cavity operations and quality tests. Counts, tags,
locations and connectivity can differ from Gmsh with MMG3D. Use
[`AdaptMesh`](cli_controls.md) to adapt an existing mesh when its boundary
edges may also be split. Swept and transfinite volumes retain their own
generation rules.
