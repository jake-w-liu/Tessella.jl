# Booleans of two solids, one row per past defect. Entity counts are Gmsh
# 4.15.2's; volumes, areas and centres are closed forms unless noted.
module OCCBooleanSolidTests
using Test, Tessella, LinearAlgebra
const A = Tessella.API
const M = Tessella.Model
const T = Tuple{Int,Int}

function with_occ(f)
    A.initialize()
    try
        A.option("General.Terminal", 0)
        f(A.model.occ)
    finally
        A.finalize()
    end
end
counts(occ) = Tuple(length(occ.get_entities(d)) for d in 0:3)
total(occ, d) = sum(occ.get_mass(d, t) for (_, t) in occ.get_entities(d))
faces_on(kind) = (k = A.CURRENT[].occ_kernel; [(t, id) for ((d, t), id) in k.bindings
    if d == 2 && get(k.shapes[id].geometry.geometry, :occ, nothing) === kind])

const CENTRED = (-1, -1, -1, 2, 2, 2)
const HALF_RING = π^2 * 0.5 * 0.2^2
const CASES = (
    # The tool cuts no face of the object: its boundary becomes a cavity
    # (`cut` returned the object unchanged).
    (name="tool inside the object", op=:cut, a=(:add_box, 0, 0, 0, 2, 2, 2), b=(:add_box, 0.6, 0.6, 0.6, 0.8, 0.8, 0.8),
     out=[(3, 1)], images=[[(3, 1)], T[]], counts=(16, 24, 12, 1), volumes=[8 - 0.512], area=24 + 6 * 0.64),
    # The second box's side faces use edges the first box owns, which run the
    # other way (areas of 5 for 4, a volume of 25/3 for 8).
    (name="boxes sharing a face", op=:fragment, a=(:add_box, CENTRED...), b=(:add_box, 1, -1, -1, 2, 2, 2),
     out=[(3, 1), (3, 2)], images=[[(3, 1)], [(3, 2)]], counts=(12, 20, 11, 2), volumes=[8, 8], area=44, center=(2, 0, 0)),
    # Result tags continue from the surviving tags, not from the operands'.
    (name="tags of a cut corner", op=:cut, a=(:add_box, 0, 0, 0, 1, 1, 1), b=(:add_box, 0.5, 0.5, 0.5, 1, 1, 1),
     out=[(3, 1)], counts=(14, 21, 9, 1), volumes=[0.875], tags=true),
    # The disk in x=1 has no boundary vertex at its extremes, and the box of
    # the trimmed sphere is not the ball's.
    (name="sphere cap", op=:intersect, a=(:add_box, CENTRED...), b=(:add_sphere, 1, 0.05, 0.1, 0.45),
     volumes=[2π * 0.45^3 / 3], box=(0.55, -0.4, -0.35, 1.0, 0.5, 0.55)),
    # The kept wall starts at v≠0 on its cylinder: its area used the whole
    # height and its share of the volume had the wrong sign.
    (name="clipped cylinder", op=:intersect, a=(:add_box, CENTRED...), b=(:add_cylinder, 0.03, 0.02, -1.6, 0, 0, 3.2, 0.245),
     volumes=[2π * 0.245^2], center=(0.03, 0.02, 0), face=(:cylinder, 4π * 0.245)),
    # A box face through both poles: two meridian halves with the same ends
    # were taken for one edge.
    (name="hemisphere", op=:intersect, a=(:add_sphere, 0, 0, 0, 1), b=(:add_box, 0, -2, -2, 4, 4, 4),
     counts=(2, 7, 3, 1), volumes=[2π / 3], area=3π),
    # The half of a great circle that is not the sphere's seam was dropped.
    (name="sphere on a box corner", op=:cut, a=(:add_box, 0, 0, 0, 2, 1, 1), b=(:add_sphere, 2, 1, 1, 0.5),
     out=[(3, 1)], faces=7, volumes=[2 - π * 0.5^3 / 6]),
    # Equator, seam and a meridian into the pole; the octant's area was the
    # whole sphere's.
    (name="octant through a pole", op=:intersect, a=(:add_box, 0, 0, 0, 2, 2, 2), b=(:add_sphere, 0, 0, 0, 1.5),
     out=[(3, 1)], images=[[(3, 1)], [(3, 1)]], counts=(4, 7, 4, 1), volumes=[π * 1.5^3 / 6],
     face=(:sphere, π * 1.5^2 / 2), box=(0, 0, 0, 1.5, 1.5, 1.5)),
    # Sections beyond the tube's own seam were lost.
    (name="torus across both seams", op=:fragment, a=(:add_box, CENTRED...), b=(:add_torus, 1, 0, 0, 0.5, 0.2),
     counts=(11, 18, 11, 3), volumes=[HALF_RING, HALF_RING, 8 - HALF_RING]))

@testset "$(c.name)" for c in CASES
    with_occ() do occ
        make(shape) = getproperty(occ, shape[1])(shape[2:end]...)
        out, images = getproperty(occ, c.op)([(3, make(c.a))], [(3, make(c.b))])
        haskey(c, :out) && @test out == c.out
        haskey(c, :images) && @test images == c.images
        haskey(c, :counts) && @test counts(occ) == c.counts
        haskey(c, :faces) && @test length(occ.get_entities(2)) == c.faces
        @test sort([occ.get_mass(3, t) for (d, t) in out if d == 3]) ≈ c.volumes rtol=1e-10
        haskey(c, :area) && @test total(occ, 2) ≈ c.area rtol=1e-12
        haskey(c, :center) && @test collect(occ.get_center_of_mass(3, out[end][2])) ≈ collect(c.center) atol=1e-10
        haskey(c, :face) && @test occ.get_mass(2, only(faces_on(c.face[1]))[1]) ≈ c.face[2] rtol=1e-12
        haskey(c, :tags) && @test all(d -> sort(last.(occ.get_entities(d))) == 1:c.counts[d+1], 0:3)
        if haskey(c, :box)
            occ.synchronize()
            @test collect(occ.get_bounding_box(3, out[1][2])) ≈ collect(c.box) atol=1e-9
            @test collect(A.model.get_bounding_box(3, out[1][2])) ≈ collect(c.box) atol=1e-9
        end
        if c.name == "octant through a pole"
            kernel = A.CURRENT[].occ_kernel
            id = only(faces_on(:sphere))[2]
            edges = [kernel.shapes[e].geometry.geometry for e in kernel.shapes[only(kernel.shapes[id].children)].children]
            @test length(edges) == 4      # three arcs and a quarter of the pole's edge
            @test [e.t1 - e.t0 for e in edges if e.occ === :degenerate] ≈ [π / 2]
            @test collect(M._model_occ_face_measure(kernel, id)[2]) ≈ fill(0.75, 3) atol=1e-12
            @test collect(M._model_occ_shape_bbox(kernel, id)) ≈ [0, 0, 0, 1.5, 1.5, 1.5] atol=1e-9
        end
    end
end

@testset "crossed cylinders keep one pcurve per side of the seam" begin
    with_occ() do occ
        occ.add_cylinder(0, 0, 0, 0, 0, 1, 0.3; tag=1)
        occ.add_cylinder(0.2, 0, 0, 0, 1, 0, 0.3; tag=2)
        out, images = occ.fuse([(3, 1)], [(3, 2)]; tag=3)
        @test out == [(3, 3)] && images == [T[], T[]]
        @test counts(occ) == (7, 11, 6, 1)
        # Volume, centre and inertia of Gmsh 4.15.2
        @test occ.get_mass(3, 3) ≈ 0.5411659937831585 rtol=2e-7
        @test collect(occ.get_center_of_mass(3, 3)) ≈ [0.0999999868, 0.2553812701, 0.2553813159] atol=2e-7
        xy, yz = 0.01418794, 0.03569996
        @test occ.get_matrix_of_inertia(3, 3) ≈
            [0.12948927, -xy, xy, -xy, 0.08288800, yz, xy, yz, 0.08288801] atol=2e-7
        occ.synchronize()
        faces = A.model.get_boundary(out, false, true, false)
        @test length(faces) == 6 && isempty(A.model.get_boundary(faces, true, true, false))
        model = A.CURRENT[]
        for (surface, loops) in model.surfaces, loop in loops, signed in model.loops[loop]
            curve = abs(signed)
            entry = model.surface_geometry[surface].pcurves[curve]
            pcurve = signed < 0 && entry.rev !== nothing ? entry.rev : entry.fwd
            lo, hi = A.model.get_parametrization_bounds(1, curve)
            for t in range(lo[1], hi[1]; length=5)
                uv = collect(M._brep_pc_eval(pcurve, t))
                @test norm(A.model.get_value(1, curve, [t]) - A.model.get_value(2, surface, uv)) <= 1e-7
            end
        end
    end
end

# t18 picks the pieces with `Volume In BoundingBox`, which needs each piece's
# own bounds. The sphere crosses the box faces y=0 and x=2.
@testset "bounds of the pieces of a box and a sphere" begin
    mktempdir() do directory
        path = joinpath(directory, "pieces.geo")
        write(path, """
            SetFactory("OpenCASCADE");
            Box(10) = {2,0,0, 1,1,1};
            Sphere(11) = {1.7,0,0.5, 0.35};
            v() = BooleanFragments { Volume{10}; Delete; }{ Volume{11}; Delete; };
            Geometry.OCCBoundsUseStl = 1;
            eps = 1e-3;
            vin() = Volume In BoundingBox {2-eps,-eps,-eps, 3+eps,1+eps,1+eps};
            Physical Volume(1) = {vin()};
            """)
        with_occ() do occ
            A.open(path)
            @test Tuple(length(A.model.get_entities(d)) for d in 0:3) == (12, 20, 10, 3)
            @test sort(A.model.get_entities_for_physical_group(3, 1)) == [1, 2]
            r = sqrt(0.35^2 - 0.3^2)
            for (tag, box) in enumerate(((2, 0, 0, 3, 1, 1), (2, 0, 0.5 - r, 2.05, r, 0.5 + r), (1.35, -0.35, 0.15, 2.05, 0.35, 0.85)))
                @test collect(A.model.get_bounding_box(3, tag)) ≈ collect(box) atol=1e-12
            end
            @test all(c -> all(isfinite, A.model.get_value(1, c[2], [0.5])), A.model.get_entities(1))
        end
    end
end
end
