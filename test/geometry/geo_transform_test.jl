using Test
using Tessella

function _rotation_sweep_allocation_probe(n::Int)
    point=(1.0,2.0,3.0)
    for i in 1:n
        point=Tessella.Model._extrude_rotate_point(
            (0.0,1.0,0.0),(1.0,-2.0,3.0),0.0001*i,point)
    end
    return point
end

@testset "rigid sweep rotations retain analytic coordinates without allocations" begin
    origin=(1.0,-2.0,3.0)
    for (axis,point,expected) in (
            ((1.0,0.0,0.0),(1.0,-1.0,3.0),(1.0,-2.0,4.0)),
            ((0.0,1.0,0.0),(1.0,-2.0,4.0),(2.0,-2.0,3.0)),
            ((0.0,0.0,1.0),(2.0,-2.0,3.0),(1.0,-1.0,3.0)))
        actual=Tessella.Model._extrude_rotate_point(
            axis,origin,Float64(pi/2),point)
        @test all(isapprox(actual[i],expected[i];rtol=0,atol=64eps())
                  for i in 1:3)
    end
    # A third-turn around the (1,1,1) diagonal cyclically permutes x,y,z.
    diagonal=Tessella.Model._extrude_rotate_point(
        (1.0,1.0,1.0),(0.0,0.0,0.0),Float64(2pi/3),(1.0,2.0,3.0))
    @test all(isapprox(diagonal[i],(3.0,1.0,2.0)[i];rtol=0,atol=64eps())
              for i in 1:3)
    for scale in (1e-300,1e-160,1e160,1e300)
        axis=(0.0,0.0,scale)
        transform=Tessella.Model._affine_rotation(
            axis,(0.0,0.0,0.0),Float64(pi/2),"rotation scale regression")
        for actual in (Tessella.Model._affine_apply_steps(
                           transform,(1.0,0.0,0.0)),
                       Tessella.Model._occ_trsf_apply(
                           transform,(1.0,0.0,0.0)),
                       Tessella.Model._extrude_rotate_point(
                           axis,(0.0,0.0,0.0),Float64(pi/2),(1.0,0.0,0.0)))
            @test all(isapprox(actual[i],(0.0,1.0,0.0)[i];
                               rtol=0,atol=64eps()) for i in 1:3)
        end
    end
    for axis in ((1e-300,0.0,1.0),(1e-300,1e-300,1.0))
        near_parallel=Tessella.Model._extrude_rotate_point(
            axis,(0.0,0.0,0.0),Float64(pi/2),(1.0,0.0,0.0))
        @test all(isapprox(near_parallel[i],(0.0,1.0,0.0)[i];
                           rtol=0,atol=64eps()) for i in 1:3)
    end
    _rotation_sweep_allocation_probe(1000)
    # The software evaluation of FSINCOS (32-bit Windows) allocates.
    if !Sys.iswindows() || Tessella.GmshLibm._win_x87_llvm()
        @test (@allocated _rotation_sweep_allocation_probe(1000))==0
    end
end

function _execute_transform_source(source::AbstractString;mesh_dim=0)
    return mktemp() do path,io
        write(io,source)
        close(io)
        execute_geo(path;mesh_dim=mesh_dim)
    end
end

function _transform_error(source::AbstractString)
    try
        ex=_execute_transform_source(source)
        # Recoverable `Error   :` diagnostics surface through
        # `exec.errors`, not a throw — re-materialize them so the
        # assertions below keep checking the upstream text.
        !isempty(ex.errors) ?
            ArgumentError(join(ex.errors,"\n")) : nothing
    catch err
        return err
    end
end

const _SQUARE_GEO = """
    Point(1) = {0,0,0,1};
    Point(2) = {1,0,0,1};
    Point(3) = {1,1,0,1};
    Point(4) = {0,1,0,1};
    Line(1) = {1,2};
    Line(2) = {2,3};
    Line(3) = {3,4};
    Line(4) = {4,1};
    Curve Loop(1) = {1,2,3,4};
    Plane Surface(1) = {1};
    """

@testset ".geo Translate/Dilate/Rotate/Symmetry on explicit entities" begin
    # Points move in place.
    r=_execute_transform_source("""
        Point(1) = {0,0,0,1};
        Point(2) = {1,0,0,1};
        Translate {5,0,0} { Point{1}; }
        Symmetry {1,0,0,-5} { Point{2}; }
        Dilate {{2,0,0}, 3} { Point{2}; }
        """)
    @test r.model.points[1]==(5.0,0.0,0.0)
    # (1,0,0) reflects across x=5 to (9,0,0), then dilates about x=2 by 3 → 23.
    @test r.model.points[2]==(23.0,0.0,0.0)

    # Curves transform their endpoints; shared vertices move exactly once.
    r=_execute_transform_source("""
        Point(1) = {0,0,0,1};
        Point(2) = {1,0,0,1};
        Point(3) = {2,0,0,1};
        Line(1) = {1,2};
        Line(2) = {2,3};
        Translate {10,0,0} { Line{1}; Line{2}; Point{1}; }
        """)
    @test r.model.points[1]==(10.0,0.0,0.0)
    @test r.model.points[2]==(11.0,0.0,0.0)   # shared endpoint moved once, not twice
    @test r.model.points[3]==(12.0,0.0,0.0)

    # Surfaces recurse through boundary curves; points stay shared.
    r=_execute_transform_source(_SQUARE_GEO * """
        Translate {5,0,0} { Surface{1}; }
        """)
    @test [r.model.points[t] for t in 1:4]==
        [(5.0,0.0,0.0),(6.0,0.0,0.0),(6.0,1.0,0.0),(5.0,1.0,0.0)]
    @test r.model.surfaces[1]==[1]
    @test r.model.loops[1]==[1,2,3,4]

    # Rotate by an arbitrary (non-π/2) angle about an arbitrary axis.
    r=_execute_transform_source("""
        Point(1) = {1,0,0,1};
        Rotate {{0,0,1},{0,0,0}, Pi/4} { Point{1}; }
        """)
    @test collect(r.model.points[1])≈[sqrt(2)/2,sqrt(2)/2,0.0]

    # Rotate about a non-origin point and a non-axis-aligned axis.
    r=_execute_transform_source("""
        Point(1) = {2,0,0,1};
        Rotate {{0,0,1},{1,0,0}, Pi/2} { Point{1}; }
        """)
    @test collect(r.model.points[1])≈[1.0,1.0,0.0]

    # Per-axis Dilate.
    r=_execute_transform_source("""
        Point(1) = {2,3,4,1};
        Dilate {{1,1,1},{2,4,8}} { Point{1}; }
        """)
    @test r.model.points[1]==(1+2*1.0,1+4*2.0,1+8*3.0)
end

@testset ".geo transform lists: Physical, Boundary, nested transforms" begin
    # Physical groups expand to their members.
    r=_execute_transform_source(_SQUARE_GEO * """
        Physical Point(7) = {1};
        Physical Curve(8) = {1};
        Translate {5,0,0} { Physical Point{7}; Physical Curve{8}; }
        """)
    @test r.model.points[1]==(5.0,0.0,0.0)
    @test r.model.points[2]==(6.0,0.0,0.0)   # via Physical Curve{8}
    @test r.model.points[3]==(1.0,1.0,0.0)

    # Boundary of a surface selects its curves → their endpoints move.
    r=_execute_transform_source(_SQUARE_GEO * """
        Translate {0,9,0} { Boundary{Surface{1};} }
        """)
    @test r.model.points[3]==(1.0,10.0,0.0)
    @test r.model.curves[1]==(1,2)

    # CombinedBoundary cancels shared interior curves.
    r=_execute_transform_source("""
        Point(1) = {0,0,0,1}; Point(2) = {1,0,0,1}; Point(3) = {2,0,0,1};
        Point(4) = {0,1,0,1}; Point(5) = {1,1,0,1}; Point(6) = {2,1,0,1};
        Line(1) = {1,2}; Line(2) = {2,3}; Line(3) = {4,5}; Line(4) = {5,6};
        Line(5) = {1,4}; Line(6) = {2,5}; Line(7) = {3,6};
        Curve Loop(1) = {1,6,-3,-5};
        Curve Loop(2) = {2,7,-4,-6};
        Plane Surface(1) = {1}; Plane Surface(2) = {2};
        Translate {0,0,9} { CombinedBoundary{Surface{1}; Surface{2};} }
        """)
    # Shared curve 6 cancels; boundary curves move their endpoints.
    @test r.model.points[1]==(0.0,0.0,9.0)
    @test r.model.points[2]==(1.0,0.0,9.0)   # also endpoint of cancelled 6? no — 6's endpoints are 2,5 which are endpoints of surviving 1,3
    @test r.model.points[3]==(2.0,0.0,9.0)
    @test r.model.points[4]==(0.0,1.0,9.0)
    @test r.model.points[5]==(1.0,1.0,9.0)
    @test r.model.points[6]==(2.0,1.0,9.0)

    # Nested transform executes first; its entities are then transformed again.
    r=_execute_transform_source("""
        Point(1) = {0,0,0,1};
        Translate {10,0,0} { Translate {0,1,0} { Point{1}; } }
        """)
    @test r.model.points[1]==(10.0,1.0,0.0)

    # PointsOf inside a transform list.
    r=_execute_transform_source(_SQUARE_GEO * """
        Translate {0,0,7} { PointsOf{Curve{1};} }
        """)
    @test r.model.points[1]==(0.0,0.0,7.0)
    @test r.model.points[2]==(1.0,0.0,7.0)
    @test r.model.points[3]==(1.0,1.0,0.0)
end

@testset ".geo Duplicata" begin
    # Bare Duplicata copies without merging (Gmsh copy() has no coherence
    # pass). Gmsh allocates the curve tag from the shared NEWREG counter, then
    # two coincident control-point copies (stored on the copy), then the wired
    # beg/end vertex copies.
    r=_execute_transform_source("""
        Point(1) = {0,0,0,1};
        Point(2) = {1,0,0,1};
        Line(1) = {1,2};
        Duplicata { Line{1}; }
        """)
    @test sort!(collect(keys(r.model.points)))==[1,2,3,4,5,6]
    @test r.model.curves[2]==(5,6)
    @test r.model.curve_control_points[2]==[3,4]
    @test r.model.points[3]==(0.0,0.0,0.0)
    @test r.model.points[5]==(0.0,0.0,0.0)

    # Translate + Duplicata: the copy's whole vertex set (endpoints plus
    # control points) moves, then the post-transform coherence merge collapses
    # coincident pairs onto the lowest tag — exactly Gmsh's pipeline.
    r=_execute_transform_source("""
        Point(1) = {0,0,0,1};
        Point(2) = {1,0,0,1};
        Line(1) = {1,2};
        Translate {5,0,0} { Duplicata{Line{1};} }
        """)
    @test sort!(collect(keys(r.model.points)))==[1,2,3,4]
    @test r.model.curves[2]==(3,4)
    @test r.model.points[3]==(5.0,0.0,0.0)
    @test r.model.points[4]==(6.0,0.0,0.0)
    @test r.model.points[1]==(0.0,0.0,0.0)  # originals stay put

    # Surface copy: shared allocator tag, deep-copied boundary.
    r=_execute_transform_source(_SQUARE_GEO * """
        Translate {5,0,0} { Duplicata{Surface{1};} }
        """)
    @test sort!(collect(keys(r.model.surfaces)))==[1,5]
    @test r.model.loops[5]==[6,7,8,9]
    @test [r.model.curves[c] for c in 6:9]==
        [(5,6),(6,10),(10,14),(14,5)]
    @test r.model.points[5]==(5.0,0.0,0.0)
    @test r.model.points[14]==(5.0,1.0,0.0)

    # Point copy inside a transform: only the copy moves.
    r=_execute_transform_source("""
        Point(1) = {0,0,0,1};
        Point(2) = {1,0,0,1};
        Line(1) = {1,2};
        Translate {5,0,0} { Duplicata{Point{1};} }
        """)
    @test r.model.points[1]==(0.0,0.0,0.0)
    @test r.model.points[3]==(5.0,0.0,0.0)

    # Nested Duplicata: copies the inner copy's result.
    r=_execute_transform_source("""
        Point(1) = {0,0,0,1};
        Duplicata { Duplicata{Point{1};} }
        """)
    @test sort!(collect(keys(r.model.points)))==[1,2,3]
    @test r.model.points[2]==(0.0,0.0,0.0)
    @test r.model.points[3]==(0.0,0.0,0.0)

    # Gmsh grammar: a transform/action is the whole MultipleShape — it cannot
    # be mixed with other list entries, in either order.
    @test _transform_error("""
        Point(1)={0,0,0,1}; Line(1)={1,1};
        Translate {5,0,0} { Duplicata{Point{1};} Line{1}; }
        """) isa ArgumentError
    @test _transform_error("""
        Point(1)={0,0,0,1}; Line(1)={1,1};
        Translate {5,0,0} { Line{1}; Duplicata{Point{1};} }
        """) isa ArgumentError

    # Inline Shape definitions in a transform list create then transform.
    r=_execute_transform_source("""
        Point(1) = {0,0,0,1};
        Translate {5,0,0} { Point(7) = {0,0,0,1}; }
        """)
    @test r.model.points[7]==(5.0,0.0,0.0)
    @test r.model.points[1]==(0.0,0.0,0.0)
end

# A moved shape keeps its tag, its parts get the next free ones. What other shapes
# still use of it gets new tags where Gmsh synchronizes next, so a script counts on
# without them; if the model had it before, it stays. Tags are Gmsh 4.15.2's, but
# for the unused duplicates that it adds in the last case.
@testset ".geo transforms of parts of other shapes: $script" for (script,next,tags) in (
    ("Translate{0,0,3}{Surface{1};}",13,(5:17,5:20,1:7)),
    ("Translate{0,0,3}{Surface{1};} Box(2)={5,0,0,1,1,1};",21,(5:25,5:32,1:13)),
    ("Translate{0,0,3}{Surface{1};} Translate{4,0,0}{Duplicata{Volume{1};}}",21,(5:25,5:32,1:13)),
    ("Translate{0,0,3}{Surface{1};} Delete{Volume{1};}",17,(5:17,5:20,1:6)),
    ("Rotate{{0,0,1},{0,0,0},1}{Curve{3};}",11,([1:2;5:13],1:13,1:6)),
    ("Translate{0,0,3}{Point{1};}",9,(1:10,1:12,1:6)),
    ("s()=Surface{:}; Translate{0,0,3}{Curve{1};}",11,(1:11,1:13,1:6)))
    path=joinpath(mktempdir(),"parts.geo")
    write(path,"SetFactory(\"OpenCASCADE\");\nBox(1)={0,0,0,1,1,1};\n$script\na=newp;\nPoint(a)={9,9,9};\n")
    ex=execute_geo(path)
    @test isempty(ex.errors)
    @test ex.values["a"]==next
    @test Tuple(sort!(collect(keys(d))) for d in (ex.model.points,ex.model.curves,ex.model.surfaces))==
        Tuple(collect(t) for t in tags)
end

@testset ".geo Coherence statements" begin
    # Coherence merges coincident entities globally.
    r=_execute_transform_source("""
        Point(1) = {0,0,0,1};
        Point(2) = {1,0,0,1};
        Point(3) = {0,0,0,1};
        Line(1) = {1,2};
        Coherence;
        """)
    @test sort!(collect(keys(r.model.points)))==[1,2]

    # Coherence Point{...} snaps every listed point to the first tag's
    # position, then merges.
    r=_execute_transform_source("""
        Point(1) = {0,0,0,1};
        Point(2) = {1,0,0,1};
        Coherence Point{1,2};
        """)
    @test sort!(collect(keys(r.model.points)))==[1]
    @test r.model.points[1]==(0.0,0.0,0.0)

    # Coherence Geometry == Coherence; Coherence Mesh is a no-op mid-script.
    r=_execute_transform_source("""
        Point(1) = {0,0,0,1};
        Point(2) = {0,0,0,1};
        Coherence Geometry;
        Coherence Mesh;
        """)
    @test sort!(collect(keys(r.model.points)))==[1]
    @test _transform_error("Point(1)={0,0,0,1}; Coherence Foo;") isa ArgumentError
end

# The members of the groups of `dim`, and the groups of its entities.
function _transform_groups(model,dim)
    M=Tessella.Model
    return ([tag=>M.model_entities_for_physical_group(model,dim,tag)
             for (_,tag) in M.model_physical_groups(model,dim)],
            [tag=>M.model_physical_groups_for_entity(model,dim,tag)
             for (_,tag) in M.model_entities(model,dim)
             if !isempty(M.model_physical_groups_for_entity(model,dim,tag))])
end

@testset "groups of entities that merge or split" begin
    # Curve 3 is the reverse of Curve 1, and Curve 4 its copy.
    lines="Point(1)={0,0,0};Point(2)={1,0,0};Point(3)={1,0,0};Point(4)={2,0,0};" *
        "Point(5)={0,0,0};Line(1)={1,2};Line(2)={3,4};Line(3)={3,5};Line(4)={1,2};"
    square="Point(1)={0,0,0};Point(2)={1,0,0};Point(3)={0,1,0};Point(4)={1,1,0};" *
        "Line(1)={1,2};Line(20)={3,4};Line(21)={4,3};"
    # As in Gmsh 4.15.2, the entity that stays takes over the groups.
    for (dim,source,groups,entities) in (
            (0,lines*"Physical Point(5)={2,3};Physical Point(6)={3};Coherence;",
                [5=>[2],6=>[2]],[2=>[5,6]]),
            (1,lines*"Physical Curve(7)={1};Physical Curve(8)={3};Physical Curve(9)={4,2};Coherence;",
                [7=>[1],8=>[1],9=>[1,2]],[1=>[7,-8,9],2=>[9]]),
            (1,lines*"Physical Curve(7)={1,3,4};Coherence;Physical Curve(7)-={1};",
                [7=>[1]],[1=>[-7,7]]),
            (0,lines*"Physical Point(5)={4};Physical Point(6)={1};Coherence Point{1,4};",
                [5=>[1],6=>[1]],[1=>[5,6]]),
            (1,square*"Physical Curve(7)={1};Physical Curve(8)={20};Translate{0,-1,0}{Curve{20};}",
                [7=>[1],8=>[1]],[1=>[7,8]]),
            (1,square*"Physical Curve(7)={20};Physical Curve(8)={21,1};Extrude{0,1,0}{Curve{1};}",
                [7=>[20],8=>[1,20]],[1=>[8],20=>[7,-8]]))
        @test _transform_groups(_execute_transform_source(source).model,dim)==(groups,entities)
    end
    surfaces="Point(5)={0,0,1};Point(6)={1,0,1};Point(7)={0,1,1};Point(8)={1,1,1};" *
        "Line(2)={2,4};Line(3)={3,1};Line(5)={5,6};Line(6)={6,8};Line(7)={8,7};Line(8)={7,5};" *
        "Curve Loop(1)={1,2,21,3};Plane Surface(1)={1};Curve Loop(2)={5,6,7,8};Plane Surface(2)={2};"
    @test _transform_groups(_execute_transform_source(square*surfaces *
        "Physical Surface(5)={2};Physical Surface(6)={1};Translate{0,0,-1}{Surface{2};}").model,2) ==
        ([5=>[1],6=>[1]],[1=>[5,6]])
    # Gmsh loses the minus sign of a member that merges, and a reversed member
    # of a Curve that is split.
    @test _transform_groups(_execute_transform_source(lines *
        "Physical Curve(7)={-3};Physical Curve(8)={-4};Coherence;").model,1) ==
        ([7=>[1],8=>[1]],[1=>[7,-8]])
    @test _transform_groups(_execute_transform_source(
        "Point(1)={0,0,0};Point(2)={1,0,0};Point(3)={2,0,0};Spline(1)={1,2,3};" *
        "Physical Curve(7)={1};Physical Curve(8)={-1};Split Curve{1} Point{2};").model,1) ==
        ([7=>[9,10],8=>[9,10]],[9=>[7,-8],10=>[7,-8]])
    # Groups added to a model without a script.
    model=_execute_transform_source(lines).model
    Tessella.Model.add_physical_group!(model,1,[1];tag=9)
    Tessella.Model.add_physical_group!(model,1,[3];tag=8)
    @test Tessella.Model.coherence!(model)
    @test _transform_groups(model,1)==([8=>[1],9=>[1]],[1=>[-8,9]])
end

@testset ".geo transforms on volume encodings" begin
    # Materialized Box: a π/2 rotation keeps the encoding; a π/4 rotation
    # drops it while preserving the explicit shell.
    r=_execute_transform_source("""
        SetFactory("OpenCASCADE");
        Box(1) = {0,0,0, 1,2,1};
        Translate {1,1,1} { Volume{1}; }
        """)
    @test haskey(r.model.box_extents,1)
    @test r.model.box_extents[1]==(1.0,1.0,1.0,1.0,2.0,1.0)
    # Gmsh addBox corner order: point 1 is the (x0,y0,z1) corner.
    @test r.model.points[1]==(1.0,1.0,2.0)
    @test r.model.points[2]==(1.0,1.0,1.0)

    r=_execute_transform_source("""
        SetFactory("OpenCASCADE");
        Box(1) = {0,0,0, 1,2,1};
        Rotate {{0,0,1},{0,0,0}, Pi/2} { Volume{1}; }
        """)
    @test haskey(r.model.box_extents,1)
    x0,y0,z0,dx,dy,dz=r.model.box_extents[1]
    @test sort!([dx,dy,dz])≈[1.0,1.0,2.0]

    r=_execute_transform_source("""
        SetFactory("OpenCASCADE");
        Box(1) = {0,0,0, 1,2,1};
        Rotate {{0,0,1},{0,0,0}, Pi/4} { Volume{1}; }
        """)
    @test !haskey(r.model.box_extents,1)   # not axis-aligned → shell only
    @test length(r.model.volumes[1])==1
    @test collect(r.model.points[1])≈[0.0,0.0,1.0]   # (x0,y0,z1) corner
    @test collect(r.model.points[2])≈[0.0,0.0,0.0]
    @test collect(r.model.points[6])≈[sqrt(2)/2,sqrt(2)/2,0.0]  # (1,0,0) corner

    # A vertex of a box moves as a free copy that keeps the tag; the box stays
    # a box and its corner is bound again under the next tag (Gmsh 4.15.2).
    r=_execute_transform_source("""
        SetFactory("OpenCASCADE");
        Box(1) = {0,0,0, 1,1,1};
        Translate {0,0,1} { Point{1}; }
        """)
    @test r.model.points[1]==(0.0,0.0,2.0)
    @test r.model.points[9]==(0.0,0.0,1.0)
    @test haskey(r.model.box_extents,1)
    @test Tuple(r.model.curves[1])==(2,9) && Tuple(r.model.curves[2])==(9,3) &&
        Tuple(r.model.curves[10])==(9,5)

    # Implicit primitives update their encodings.
    r=_execute_transform_source("""
        SetFactory("OpenCASCADE");
        Cylinder(1) = {0,0,0, 0,0,2, 0.5};
        Sphere(2) = {1,1,1, 0.25};
        Cone(3) = {0,0,0, 1,0,0, 0.4,0.2};
        Translate {1,0,0} { Volume{1}; Volume{2}; Volume{3}; }
        Dilate {{0,0,0}, 2} { Volume{2}; }
        Rotate {{1,0,0},{0,0,0}, Pi/2} { Volume{1}; }
        """)
    @test r.model.cylinders[1].center==(1.0,0.0,0.0)
    @test collect(r.model.cylinders[1].axis)≈[0.0,-2.0,0.0]  # Rx(π/2): (0,0,2)→(0,-2,0)
    @test r.model.cylinders[1].radius≈0.5
    @test r.model.cylinders[1].height≈2.0
    @test r.model.spheres[2].center==(4.0,2.0,2.0)  # translated then ×2 dilated
    @test r.model.spheres[2].radius≈0.5
    @test r.model.cones[3].center==(1.0,0.0,0.0)
    @test r.model.cones[3].r1≈0.4

    # An unequal dilation turns a sphere into a NURBS solid of exact volume.
    r=_execute_transform_source("""
        SetFactory("OpenCASCADE");
        Sphere(1) = {0,0,0,1};
        Dilate {{0,0,0},{2,1,1}} { Volume{1}; }
        """)
    @test !haskey(r.model.spheres,1)
    @test first(Tessella.Model._model_occ_solid_measure(r.model.occ_kernel,
        r.model.occ_kernel.bindings[(3,1)])) ≈ 8π/3

    # A Boolean result and its kept operands move independently. The
    # OpenCASCADE route keeps no operand snapshots; Gmsh 4.15.2 gives
    # Volume 1 x∈[100,101], Volume 2 x∈[0.5,1.5], Volume 3 x∈[10,11.5] with
    # masses 1, 1, 1.5 and 24/36/18/3 entities.
    let API=Tessella.API,path=tempname()*".geo"
        write(path,"""
            SetFactory("OpenCASCADE");
            Box(1) = {0,0,0, 1,1,1};
            Box(2) = {0.5,0,0, 1,1,1};
            BooleanUnion(3) = { Volume{1}; }{ Volume{2}; };
            Translate {10,0,0} { Volume{3}; }
            Translate {100,0,0} { Volume{1}; }
            """)
        API.initialize()
        try
            API.option("General.Terminal",0)
            API.open(path)
            @test Tuple(length(API.model.get_entities(d)) for d in 0:3)==(24,36,18,3)
            for (t,x0,x1,m) in ((1,100.0,101.0,1.0),(2,0.5,1.5,1.0),(3,10.0,11.5,1.5))
                bb=API.model.get_bounding_box(3,t)
                @test isapprox(bb[1],x0;atol=1e-6) && isapprox(bb[4],x1;atol=1e-6)
                @test API.model.occ.get_mass(3,t)≈m
            end
        finally
            API.finalize()
            rm(path;force=true)
        end
    end
end

@testset ".geo transform error paths" begin
    @test _transform_error("Point(1)={0,0,0,1}; Translate {1,0,0} { Point{9}; }") isa ArgumentError
    @test occursin("Unknown GEO point with tag 9",_transform_error(
        "Point(1)={0,0,0,1}; Translate {1,0,0} { Point{9}; }").msg)
    @test occursin("Could not translate shapes",_transform_error(
        "Point(1)={0,0,0,1}; Translate {1,0,0} { Point{9}; }").msg)
    @test occursin("syntax error",_transform_error(
        "Point(1)={0,0,0,1}; Translate {1,0,0} { Point{1} }").msg)
    # An empty shape list is legal and transforms nothing (the global
    # coherence merge still runs).
    r=_execute_transform_source("""
        Point(1) = {0,0,0,1};
        Point(2) = {0,0,0,1};
        Translate {1,0,0} { }
        """)
    @test sort!(collect(keys(r.model.points)))==[1]
    # A degenerate zero symmetry plane takes Gmsh's p -> 1e-12 floor and acts
    # as the identity (the global merge still runs).
    r=_execute_transform_source("""
        Point(1) = {0,0,0,1};
        Point(2) = {0,0,0,1};
        Symmetry {0,0,0,5} { Point{1}; }
        """)
    @test r.model.points[1]==(0.0,0.0,0.0)
    @test sort!(collect(keys(r.model.points)))==[1]
    @test occursin("nonzero",_transform_error(
        "Point(1)={0,0,0,1}; Rotate {{0,0,0},{0,0,0},Pi/2} { Point{1}; }").msg)
    @test occursin("OpenCASCADE",_transform_error(
        "Point(1)={0,0,0,1}; Affine {1,0,0,0, 0,1,0,0, 0,0,1,0} { Point{1}; }").msg)
    @test _transform_error(
        "Point(1)={0,0,0,1}; Translate {1,0,0} { Frobnicate{1}; }") isa ArgumentError
    @test occursin("Unknown action on multiple shapes",_transform_error(
        "Point(1)={0,0,0,1}; Translate {1,0,0} { Frobnicate{Point{1};} }").msg)
    # A missing Physical group silently expands to nothing — Gmsh resolves the
    # selector through the synchronized group map, which has no entry for 99.
    r=_execute_transform_source("""
        Point(1) = {0,0,0,1};
        Translate {1,0,0} { Physical Point{99}; }
        """)
    @test r.model.points[1]==(0.0,0.0,0.0)
    # Boundary of a Point returns nothing (Gmsh behavior, no error).
    r=_execute_transform_source("""
        Point(1) = {0,0,0,1};
        Point(2) = {0,0,0,1};
        Boundary { Point{1}; }
        """)
    @test sort!(collect(keys(r.model.points)))==[1,2]
    # Malformed parameter counts.
    @test _transform_error("Point(1)={0,0,0,1}; Translate {1,0} { Point{1}; }") isa ArgumentError
    # `Symmetry {a,b,c}` is legal upstream — a three-component VExpr yields the
    # plane (a,b,c,0); the malformed case needs fewer than three components.
    @test _transform_error("Point(1)={0,0,0,1}; Symmetry {1,0} { Point{1}; }") isa ArgumentError
end

@testset ".geo Split Curve" begin
    _pts(n)=join("Point($i)={$(i-1)*0.5,0,0,0.2};" for i in 1:n)
    _spl=_pts(3)*"Spline(1)={1,2,3};"

    # A spline breaks at the listed control point into same-type segments;
    # tags come from NEWCURVE() — NEWREG() under Geometry.OldNewReg.
    r=_execute_transform_source(_spl*"Split Curve{1} Point{2};")
    @test sort!(collect(keys(r.model.curves)))==[2,3]
    @test r.model.curve_control_points[2]==[1,2]
    @test r.model.curve_control_points[3]==[2,3]
    @test get(r.model.curve_types,2,:line)==:spline
    @test r.model.curves[2]==(1,2) && r.model.curves[3]==(2,3)

    # Physical tags inflate NEWREG: with Physical Point(9) the pieces are
    # 10 and 11 upstream.
    r=_execute_transform_source(
        _spl*"Physical Point(9)={1}; Split Curve{1} Point{2};")
    @test sort!(collect(keys(r.model.curves)))==[10,11]

    # A surface tag above the curve max raises NEWREG too: upstream gives
    # 21,22 with Plane Surface(20) present.
    r=_execute_transform_source(_pts(7)*"""
        Spline(1)={1,2,3};
        Line(2)={4,5}; Line(3)={5,6}; Line(4)={6,7}; Line(5)={7,4};
        Curve Loop(8)={2,3,4,5}; Plane Surface(20)={8};
        Physical Point(3)={1};
        Split Curve{1} Point{2};
        """)
    @test sort!(collect(keys(r.model.curves)))==[2,3,4,5,21,22]

    # A straight Line split at its end point is a single renumbered copy.
    r=_execute_transform_source("""
        Point(1)={0,0,0,0.2}; Point(2)={1,0,0,0.2};
        Line(1)={1,2}; Split Curve{1} Point{2};
        """)
    @test sort!(collect(keys(r.model.curves)))==[2]
    @test r.model.curves[2]==(1,2)

    # A closed (periodic) spline reseeds at the break into one closed curve.
    r=_execute_transform_source(
        _pts(3)*"Spline(1)={1,2,3,1}; Split Curve{1} Point{2};")
    @test sort!(collect(keys(r.model.curves)))==[2]
    @test r.model.curve_control_points[2]==[2,3,1,2]

    # Forward loop rewiring: `+c` expands to the new tags in order, and the
    # physical membership lands on the new curves.
    r=_execute_transform_source(_pts(5)*"""
        Spline(1)={1,2,3}; Line(2)={3,4}; Line(3)={4,5}; Line(4)={5,1};
        Curve Loop(1)={1,2,3,4}; Plane Surface(1)={1};
        Physical Curve(9)={1};
        Split Curve{1} Point{2};
        """)
    @test r.model.loops[1]==[10,11,2,3,4]
    @test sort!(collect(keys(r.model.curves)))==[2,3,4,10,11]
    @test r.model.physical[(1,9)]==[10,11]
    # The rewrite lands in the raw group records: `Physical Curve(9) -= {1}`
    # removes nothing (the records hold the new tags, not the old curve).
    r=_execute_transform_source(_pts(5)*"""
        Spline(1)={1,2,3}; Line(2)={3,4}; Line(3)={4,5}; Line(4)={5,1};
        Curve Loop(1)={1,2,3,4}; Plane Surface(1)={1};
        Physical Curve(9)={1};
        Split Curve{1} Point{2};
        Physical Curve(9) -= {1};
        """)
    @test r.model.physical[(1,9)]==[10,11]

    # Reversed loop rewiring: `-c` expands to reversed, negated new tags.
    r=_execute_transform_source(_pts(3)*"""
        Spline(1)={1,2,3}; Line(5)={1,3};
        Curve Loop(1)={-1,5}; Plane Surface(1)={1};
        Split Curve{1} Point{2};
        """)
    @test r.model.loops[1]==[-7,-6,5]
    @test sort!(collect(keys(r.model.curves)))==[5,6,7]

    # `newl` reads after Split stay live (the allocator resyncs): the next
    # curve allocates NEWREG, tag 8 upstream.
    r=_execute_transform_source(_pts(3)*"""
        Spline(1)={1,2,3}; Line(5)={1,3};
        Split Curve{1} Point{2};
        Line(newl)={1,3};
        """)
    @test sort!(collect(keys(r.model.curves)))==[5,6,7,8]

    # Nested inside a shape list the Transform is legal: Duplicata copies
    # the two fresh segments (new endpoint copies come with them).
    r=_execute_transform_source(_spl*"Duplicata { Split Curve{1} Point{2}; }")
    @test sort!(collect(keys(r.model.curves)))==[2,3,4,5]
    @test all(p in keys(r.model.points) for p in r.model.curves[4])

    # A break vertex not on the control list silently yields one renumbered
    # identical segment upstream.
    r=_execute_transform_source(_spl*"Split Curve{1} Point{7};")
    @test sort!(collect(keys(r.model.curves)))==[2]
    @test r.model.curve_control_points[2]==[1,2,3]

    # The deprecated `Split Curve(c) {...}` form parses. Gmsh 4.15.2 reports
    # the deprecation as an Info line (`yymsg(2, ...)` in Gmsh.y), not as a
    # warning, so it is printed and not collected in `warnings`.
    info=mktemp() do capture_path,capture
        r=redirect_stdout(capture) do
            _execute_transform_source(_spl*"Split Curve(1) {2};")
        end
        flush(capture)
        read(capture_path,String)
    end
    @test sort!(collect(keys(r.model.curves)))==[2,3]
    @test !any(w->occursin("deprecated",w),r.warnings)
    @test occursin("Info    : ",info) && occursin(
        "'Split Curve(c) {...}' is deprecated: use 'Split Curve {c} " *
        "Point {...}' instead",info)

    # Unknown curve / unsplittable type are recoverable `Msg::Error`s plus
    # `Could not split curve` — execution continues upstream (the error
    # surfaces at end-of-parse; `Exit 0` leaves before that check).
    err=_transform_error("""
        Point(1)={0,0,0,0.2}; Split Curve{99} Point{1};
        Point(2)={1,0,0,0.2};
        """)
    @test err isa ArgumentError
    @test occursin("Could not split curve",err.msg)
    r=_execute_transform_source("""
        Point(1)={0,0,0,0.2}; Split Curve{99} Point{1};
        Point(2)={1,0,0,0.2}; Exit 0;
        """)
    @test sort!(collect(keys(r.model.points)))==[1,2]
    err=_transform_error("""
        Point(1)={0,0,0,0.2}; Point(2)={1,0,0,0.2}; Point(3)={0,1,0,0.2};
        Circle(1)={2,1,3}; Split Curve{1} Point{2}; Point(4)={1,1,0,0.2};
        """)
    @test err isa ArgumentError
    @test occursin("Could not split curve",err.msg)
    r=_execute_transform_source("""
        Point(1)={0,0,0,0.2}; Point(2)={1,0,0,0.2}; Point(3)={0,1,0,0.2};
        Circle(1)={2,1,3}; Split Curve{1} Point{2}; Point(4)={1,1,0,0.2};
        Exit 0;
        """)
    @test sort!(collect(keys(r.model.curves)))==[1]
    @test sort!(collect(keys(r.model.points)))==[1,2,3,4]

    # Inside an FExpr_Multi (`x() = Split ...` or `x = Split ...`) the
    # Transform's own `tEND` leaves the assignment unterminated upstream —
    # the split runs, the variable is never assigned, a syntax error is
    # reported at the next statement's token, and `error tEND` recovery
    # drops that statement (verified against the pinned binary: curves
    # 2,3 exist, `syntax error (Point)`, `Point(4)` is absent).
    err=_transform_error(_spl*"s() = Split Curve{1} Point{2};")
    @test err isa ArgumentError
    @test occursin("syntax error",err.msg)
    r=_execute_transform_source(
        _spl*"s() = Split Curve{1} Point{2}; Point(4)={1,1,0,0.2}; "*
            "Point(5)={2,2,0,0.2}; Exit 0;")
    @test sort!(collect(keys(r.model.curves)))==[2,3]
    @test !haskey(r.lists,"s")
    @test sort!(collect(keys(r.model.points)))==[1,2,3,5]
    r=_execute_transform_source(
        _spl*"x = Split Curve{1} Point{2}; Point(4)={1,1,0,0.2}; Exit 0;")
    @test sort!(collect(keys(r.model.curves)))==[2,3]
    @test !haskey(r.model.points,4)
    # Without the `;` the Transform cannot reduce upstream — `x() =
    # Split Curve{1} Point{2}, 3` errors at the `,` and the split does
    # not run; recovery then resumes at the next statement normally.
    r=_execute_transform_source(
        _spl*"x() = Split Curve{1} Point{2}, 3; Point(4)={1,1,0,0.2}; "*
            "Exit 0;")
    @test sort!(collect(keys(r.model.curves)))==[1]
    @test haskey(r.model.points,4)
end

@testset ".geo hidden vertex w channel (Symmetry row-3 quirk)" begin
    # Gmsh's `Vertex::w` is rewritten to row 3 of every applied matrix, and
    # `SetSymmetryMatrix` leaves row 3 = (B*C*F, 0, 0, 1) — so Symmetry drifts
    # w off 1 and the drifted w scales the homogeneous column of every later
    # transform on that vertex. References are bitwise gmsh-4.15.2 output.
    r=_execute_transform_source("""
        Point(1) = {0.001, -2, 0.1, 1};
        Symmetry {0.001, -0.3, 0.1, 0.7} { Point{1}; }
        Translate {-0.5, -0.3, -2} { Point{1}; }
        """)
    @test r.model.points[1]==
        (-0.52549975500245005,5.5597474025259741,-4.5211757882421182)
    @test r.model.point_w[1]≈1.0005999940000601

    # The shipped binary does not fma-contract `SetSymmetryMatrix`: plain
    # `A*A+B*B+C*C` / `1+A*A*F` rounding (1-ulp difference vs fma versions).
    r=_execute_transform_source("""
        Point(1) = {-1, -1, -1, 1};
        Symmetry {-3, -3, -2.7, 0.5} { Point{1}; }
        """)
    @test r.model.points[1]==
        (1.1826809015421118,1.1826809015421118,0.96441281138790069)

    # `Duplicata` copies reset w to 1 (`CopyVertex` does not copy w): the copy
    # translates by exactly (1,0,0) while the original's drifted w keeps
    # scaling its own later Translate.
    r=_execute_transform_source("""
        Point(1) = {0.001, -2, 0.1, 1};
        Symmetry {0.001, -0.3, 0.1, 0.7} { Point{1}; }
        Translate {1,0,0} { Duplicata{Point{1};} }
        Translate {1,0,0} { Point{1}; }
        """)
    @test r.model.points[1]==
        (0.97540023599764003,5.8599274007259918,-2.5199758002419976)
    @test r.model.points[2]==
        (0.97480024199757997,5.8599274007259918,-2.5199758002419976)
    @test r.model.point_w[1]≈1.0005999940000601
    @test !haskey(r.model.point_w,2)

    # w compounds across chained Symmetry statements, then scales the
    # Translate offset column.
    r=_execute_transform_source("""
        Point(1) = {0.3, -1.1, 0.7, 1};
        Symmetry {0.2, -0.5, 0.9, 0.1} { Point{1}; }
        Symmetry {-0.4, 1.1, -0.7, 0.3} { Point{1}; }
        """)
    @test r.model.points[1]==
        (0.51098729227761464,-1.8020332355816226,-0.27077223851417426)
    r=_execute_transform_source("""
        Point(1) = {0.3, -1.1, 0.7, 1};
        Symmetry {0.2, -0.5, 0.9, 0.1} { Point{1}; }
        Symmetry {-0.4, 1.1, -0.7, 0.3} { Point{1}; }
        Translate {0.2, -0.8, 1.5} { Point{1}; }
        """)
    @test r.model.points[1]==
        (0.72906744868035167,-2.6743538611925706,1.3648289345063536)

    # Non-Symmetry transforms write row 3 = (0,0,0,1) back to w: a translate
    # on a fresh vertex leaves the sparse map empty.
    r=_execute_transform_source("""
        Point(1) = {1, 2, 3, 1};
        Translate {0.5, 0, 0} { Point{1}; }
        """)
    @test isempty(r.model.point_w)

    # Retagging carries the hidden w to the new tag.
    r=_execute_transform_source("""
        Point(1) = {0.001, -2, 0.1, 1};
        Symmetry {0.001, -0.3, 0.1, 0.7} { Point{1}; }
        """)
    Tessella.Model.model_set_tag!(r.model,0,1,5)
    @test !haskey(r.model.point_w,1) && r.model.point_w[5]≈1.0005999940000601
end
