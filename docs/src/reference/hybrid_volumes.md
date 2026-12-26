# Volumes with quadrangles on their boundary

A volume whose surfaces are recombined to quadrangles is filled with
tetrahedra. One pyramid stands on each quadrangle and joins it to them. The
volume can have any shape. It needs `Mesh.Algorithm3D = 1` (Delaunay), the
default. The other volume algorithms refuse quadrangles.

```julia
using Tessella
const A = Tessella.API
A.initialize()
try
    occ = A.model.occ
    box = occ.add_box(0, 0, 0, 1, 1, 1)
    walls = [face for (_, face) in occ.get_entities(2)]
    probe = occ.add_point(0.25, 0.3, 0.4)
    disk = occ.add_disk(0.5, 0.5, 0.6, 0.2, 0.2)
    occ.synchronize()
    foreach(face -> A.mesh.set_recombine(2, face), walls)
    A.mesh.embed(0, [probe], 3, box)
    A.mesh.embed(2, [disk], 3, box)
    A.option("Mesh.MeshSizeMax", 0.2)
    A.mesh.generate(3)
    types, tags, _ = A.mesh.get_elements(3, box)
    println(types, " ", length.(tags))  # type 4: tetrahedra, 7: pyramids
finally
    A.finalize()
end
```

If a volume cannot be filled, the call throws an error and the mesh stays as
it was. `set_order`, `refine` and MSH files work as for other volumes.

## Points, curves and surfaces inside

`mesh.embed` puts any number of points, curves and surfaces into the volume.
Their nodes and elements become nodes, edges and faces of the tetrahedra.
Curves can be bent. Surfaces can be bent, have holes and, after
`occ.fragment`, cross each other.

- They must lie strictly inside the volume. An entity that is outside or
  touches the boundary is refused.
- The surfaces must have triangles. A recombined surface inside is refused.
- In volumes that share a face, a point or a curve can also lie on that face.
  A curve that crosses it needs a point there: use `occ.fragment` first.

## Volumes that share a face

The common face must have triangles, because one quadrangle cannot carry the
pyramids of two volumes. Gmsh refuses it too. Leave this face out when you
recombine the others.

## Where the pyramids have their tips

`Mesh.OptimizePyramids` sets this for the next generation of a volume, in the
API and in a GEO file.

| Value | Tip of each pyramid |
| --- | --- |
| 0 (default) and other values that are not negative | Moved along the normal of the quadrangle to improve the elements around it |
| 1 | Moved by an optimizer of the shapes and volumes around it (Winslow) |
| negative | Fixed on the normal of the quadrangle, at the distance `abs(value)` times its diagonal |

A negative value needs plane quadrangles whose face is oriented into the volume.
The faces of OpenCASCADE solids point out of them, so the tips would lie
outside, and the call is refused. Generate the surfaces with
`A.mesh.generate(2)` first, then the volume.

## Periodic faces

Recombined faces can be periodic. Declare them before you generate the mesh:

```julia
shift = [1,0,0,0, 0,1,0,0, 0,0,1,1, 0,0,0,1]
A.mesh.set_periodic(2, [top], [bottom], shift)
A.mesh.generate(3)
```

The map can be a translation, a rotation, a reflection or a scaling, and a
volume can have pairs in several directions. The two faces can belong to
different volumes. Each periodic face copies the mesh of the other one: a
copy that also has a transfinite mesh of its own is refused. For several
volumes with periodic faces, leave `Mesh.OptimizePyramids` at 0.
