# Advancing-front tetrahedral meshing

Set `Mesh.Algorithm3D = 4` to mesh an unstructured volume with a triangular
boundary. The [command line](cli_controls.md) accepts `-algo front3d` and
`-algo netgen` for this setting.

```julia
using Tessella

const A = Tessella.API
A.initialize()
try
    A.model.occ.add_box(0, 0, 0, 1, 1, 1)
    A.model.occ.synchronize()
    A.option("Mesh.Algorithm3D", 4)
    A.option("Mesh.MeshSizeMin", 0.2)
    A.option("Mesh.MeshSizeMax", 0.2)
    A.mesh.generate(3)
    tags = only(A.mesh.get_elements(3)[2])
    volumes = A.mesh.get_element_qualities(tags, "volume")
    @assert minimum(volumes) > 0 && sum(volumes) ≈ 1
finally
    A.finalize()
end
```

Tessella first recovers the boundary and supported embedded constraints
in a conforming tetrahedral mesh. Each exposed triangle starts an inward
advance. Its centroid, inward normal and local scalar size determine a
candidate apex. An accepted apex replaces a cavity of open cells and
closes the tetrahedron over the triangle. Its other faces advance the
front. A collision can close the triangle with an existing vertex, so a
thin region may need no interior points. Tetrahedra that are then still
larger than the requested size get points at their circumcenters, as with
`Mesh.Algorithm3D = 1`.

The implementation runs in Julia. It uses an independent advancing-front
algorithm, so point locations, connectivity, counts and numbering can
differ from Gmsh's Netgen generator. The size field sets a target spacing.
Boundary constraints and collisions can prevent the requested spacing.
The usual volume optimizers run after generation according to
`Mesh.Optimize` and `Mesh.OptimizeNetgen`.

Swept and transfinite meshes retain their own generation rules. Hybrid
volumes requiring pyramids over boundary quadrangles need the ordinary
Delaunay generator.
