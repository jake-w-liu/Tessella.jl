# STEP and IGES solids as a mesh

`import_step` and `import_iges` turn the solids of a CAD file into a mesh in one
call, without a session:

```julia
using Tessella
mesh = import_step("part.step")               # tetrahedra
walls = import_step("part.step"; fill=false)  # the closed surface, triangles only
```

There are no mesh sizes: plane faces get as few triangles as possible and round
faces a fixed number. To choose sizes, or to use fields, groups, Boolean
operations or sheets, [open the file as a model](model_import.md) and call
`mesh.generate`. That reads more kinds of files, too.

One solid gives a `Mesh`. Several solids give a `MixedMesh` with a surface and a
volume for each solid, in the order of their numbers in the file. The names of the
physical groups say where a solid comes from: its number and its path through the
assembly.

## What is read

| File | Solids |
| --- | --- |
| STEP | `MANIFOLD_SOLID_BREP`, `FACETED_BREP` and `BREP_WITH_VOIDS` with plane faces, also with holes. Cylinders, cones, spheres and tori, whole or cut by planes. Plates whose sides are lines, arcs, ellipses or splines. Bodies with B-spline faces |
| IGES | Block (type 150), sphere (158), cone (156), torus (160 or 198), solids of plane faces (186), and closed shells of trimmed or bounded plane faces (144 and 143) |

Curves, sheets and open shells are refused. So are files with a solid that is not in
the table: nothing is left out in silence. B-spline curves and surfaces alone are read by
`import_nurbs_step` and `import_nurbs_iges`, which return `NURBSCurve` and
`NURBSSurface` objects.

## Assemblies and units

A STEP assembly is unfolded: every use of a part becomes a solid at its place, also
through nested assemblies and mapped items. A mapped item can also be scaled or
mirrored. Placements that shear or stretch a part, and assemblies that contain
themselves, are refused. At most 4096 solids in 128 levels are read.

STEP lengths are converted to millimetres, also where the parts of an assembly have
different units. A file without a unit keeps its numbers. IGES coordinates are used as they are,
with the transformations of the file.

If the axes of a placement are turned both in the part and in the assembly, Tessella places the part as
OpenCASCADE and Gmsh do, which is not what the STEP standard says.

## Solids that touch or overlap

- Two solids with a common face share its nodes and triangles, also if the faces only
  overlap in part.
- A solid inside another one leaves a hole in the outer volume, and both share the
  surface between them.
- Solids that overlap are cut into volumes: the part of the first, the part of the second
  and the common part.
- Solids that touch in a point or an edge only keep separate nodes there.
- The same solid twice, or a face that three solids share, is refused.
