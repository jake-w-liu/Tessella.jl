# Distance fields on CAD geometry

Use `Distance` to sample a geometric target. A `Threshold` field can then
convert distance into a positive mesh size. In this example the target
size is smallest near the surface of a sphere and grows towards its centre.

```geo
SetFactory("OpenCASCADE");
Sphere(1) = {0,0,0,0.5};
faces() = Boundary{ Volume{1}; };
Field[1] = Distance;
Field[1].SurfacesList = {faces()};
Field[1].Sampling = 24;
Field[2] = Threshold;
Field[2].InField = 1;
Field[2].SizeMin = 0.15;
Field[2].SizeMax = 0.25;
Field[2].DistMin = 0;
Field[2].DistMax = 0.5;
Background Field = 2;
Mesh 2;
```

The GEO runner and session API sample a CAD curve in its own parameter
interval. Existing interior mesh nodes count towards `Sampling`. To include
the end points themselves, add their tags to `PointsList`. For a closed
circle this includes its seam point.

For `SurfacesList`, Tessella first triangulates the target. Planar faces
use their boundary loops. Supported curved OpenCASCADE faces use their
parametric charts. The surface bounding box diagonal divided by `Sampling`
sets the spacing for sampling those triangles. Increasing `Sampling`
increases the number of targets and the memory used to search them. It
does not change the underlying triangulation. Check convergence when a
small gap or highly curved interface controls the solution.

If you use `build_geo_size_field` with a dictionary of meshes, curve
targets follow the supplied polyline by arc length. Surface targets follow
the supplied triangles. In all cases the returned distance is to the
nearest sampled point.
