using Test
using Tessella

function _execute_extrude_source(source::AbstractString;mesh_dim=0)
    return mktemp() do path,io
        write(io,source)
        close(io)
        execute_geo(path;mesh_dim=mesh_dim)
    end
end

function _extrude_error(source::AbstractString)
    try
        ex=_execute_extrude_source(source)
        # Recoverable `Error   :` diagnostics surface through
        # `exec.errors`, not a throw — re-materialize them so the
        # assertions below keep checking the upstream text.
        !isempty(ex.errors) ?
            ArgumentError(join(ex.errors,"\n")) : nothing
    catch err
        return err
    end
end

const _EXTRUDE_SQUARE = """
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

@testset ".geo translational Extrude" begin
    # Point extrusion: top point then connecting curve (Gmsh-verified
    # layout and output ordering).
    r=_execute_extrude_source("""
        Point(1) = {0,0,0,1};
        out[] = Extrude {0,0,1} { Point{1}; };
        """)
    @test r.model.points[1]==(0.0,0.0,0.0)
    @test r.model.points[2]==(0.0,0.0,1.0)
    @test r.model.curves[1]==(1,2)
    @test r.lists["out"]==[2.0,1.0]

    # A standalone (non-assignment) Extrude statement executes for its
    # side effects only.
    r=_execute_extrude_source("""
        Point(1) = {0,0,0,1};
        Extrude {0,0,1} { Point{1}; }
        """)
    @test r.model.points[2]==(0.0,0.0,1.0)
    @test r.model.curves[1]==(1,2)

    # Curve extrusion: top curve, lateral surface, then the lateral
    # generatrices (all but source/top). Gmsh: out=[2,5,4,-3].
    r=_execute_extrude_source("""
        Point(1) = {0,0,0,1};
        Point(2) = {1,0,0,1};
        Line(1) = {1,2};
        out[] = Extrude {0,0,1} { Curve{1}; };
        """)
    @test r.lists["out"]==[2.0,5.0,4.0,-3.0]
    @test r.model.curves[2]==(3,4)       # chapeau copy
    @test r.model.curves[3]==(1,3)       # connecting curve at beg
    @test r.model.curves[4]==(2,4)       # connecting curve at end
    @test r.model.loops[only(r.model.surfaces[5])]==[1,4,-2,-3]

    # Negative generatrix: the reversed record extrudes; the signed input
    # tag is kept in the lateral tail (Gmsh: out=[2,5,-1,4,-3]).
    r=_execute_extrude_source("""
        Point(1) = {0,0,0,1};
        Point(2) = {1,0,0,1};
        Line(1) = {1,2};
        out[] = Extrude {0,0,1} { Curve{-1}; };
        """)
    @test r.lists["out"]==[2.0,5.0,-1.0,4.0,-3.0]
    # The chapeau copies the reversed record: point 3 is the copy of
    # point 2, so (3,4) runs (1,0,1)->(0,0,1) — reversed vs Curve{1}.
    @test r.model.curves[2]==(3,4)
    @test r.model.points[3]==(1.0,0.0,1.0)
    @test r.model.points[4]==(0.0,0.0,1.0)
    @test r.model.loops[only(r.model.surfaces[5])]==[-1,4,-2,-3]

    # Surface extrusion materializes the volume with the exact Gmsh tag
    # layout: laterals 13,17,21,25, re-tagged top 26, dedicated volume 1.
    r=_execute_extrude_source(_EXTRUDE_SQUARE * """
        out[] = Extrude {0,0,1} { Surface{1}; };
        """)
    @test r.lists["out"]==[26.0,1.0,13.0,17.0,21.0,25.0]
    @test [r.model.loops[l] for l in r.model.surfaces[13]]==[[1,12,-6,-11]]
    @test [r.model.loops[l] for l in r.model.surfaces[17]]==[[2,16,-7,-12]]
    @test [r.model.loops[l] for l in r.model.surfaces[21]]==[[3,20,-8,-16]]
    @test [r.model.loops[l] for l in r.model.surfaces[25]]==[[4,11,-9,-20]]
    @test [r.model.loops[l] for l in r.model.surfaces[26]]==[[6,7,8,9]]
    @test [r.model.surface_loops[sl] for sl in r.model.volumes[1]]==
        [[-1,26,13,17,21,25]]
    @test sort!(collect(keys(r.model.points)))==[1,2,3,4,5,6,10,14]

    # Surface{-1}: the sign is metadata-only for the built-in geometry; the
    # source tag is kept in the lateral tail (Gmsh: out=[26,1,1,13,...]).
    r=_execute_extrude_source(_EXTRUDE_SQUARE * """
        out[] = Extrude {0,0,1} { Surface{-1}; };
        """)
    @test r.lists["out"]==[26.0,1.0,1.0,13.0,17.0,21.0,25.0]
    @test [r.model.surface_loops[sl] for sl in r.model.volumes[1]]==
        [[-1,26,13,17,21,25]]

    # Multiple entities per list run sequentially: Gmsh's allocator gives
    # out=[2,5,4,-3,8,6] for {Curve{1}; Point{5}}.
    r=_execute_extrude_source("""
        Point(1) = {0,0,0,1};
        Point(2) = {1,0,0,1};
        Line(1) = {1,2};
        Point(5) = {5,0,0,1};
        out[] = Extrude {0,0,1} { Curve{1}; Point{5}; };
        """)
    @test r.lists["out"]==[2.0,5.0,4.0,-3.0,8.0,6.0]

    # `x = Extrude{..}` (scalar assignment form) stores the flat list.
    r=_execute_extrude_source("""
        Point(1) = {0,0,0,1};
        x = Extrude {0,0,1} { Point{1}; };
        """)
    @test r.lists["x"]==[2.0,1.0]

    # `GeoEntity{dim}{tags}` is the generic selector inside shape lists.
    r=_execute_extrude_source("""
        Point(1) = {0,0,0,1};
        out[] = Extrude {0,0,1} { GeoEntity{0}{1}; };
        """)
    @test r.lists["out"]==[2.0,1.0]
    @test r.model.curves[1]==(1,2)

    # Geometry.ExtrudeReturnLateralEntities = 0 keeps only the top/body
    # pair per input (Gmsh: surface -> [26,1], curve -> [2,5],
    # point -> [2,1]).
    r=_execute_extrude_source(_EXTRUDE_SQUARE * """
        Geometry.ExtrudeReturnLateralEntities = 0;
        out[] = Extrude {0,0,1} { Surface{1}; };
        """)
    @test r.lists["out"]==[26.0,1.0]
    # The geometry itself is still fully materialized.
    @test haskey(r.model.volumes,1)
    @test haskey(r.model.surfaces,26)

    r=_execute_extrude_source("""
        Geometry.ExtrudeReturnLateralEntities = 0;
        Point(1) = {0,0,0,1};
        Point(2) = {1,0,0,1};
        Line(1) = {1,2};
        out[] = Extrude {0,0,1} { Curve{1}; };
        """)
    @test r.lists["out"]==[2.0,5.0]

    # Merged lateral: a second extrusion of the reversed curve produces
    # the same lateral surface, which coherence merges — the body is then
    # dropped from the output (Gmsh: out2=[-2]).
    r=_execute_extrude_source("""
        Geometry.ExtrudeReturnLateralEntities = 0;
        Point(1) = {0,0,0,1};
        Point(2) = {1,0,0,1};
        Line(1) = {1,2};
        out[] = Extrude {0,0,1} { Curve{1}; };
        out2[] = Extrude {0,0,1} { Curve{-1}; };
        """)
    @test r.lists["out"]==[2.0,5.0]
    @test r.lists["out2"]==[-2.0]
    @test sort!(collect(keys(r.model.surfaces)))==[5]
    @test sort!(collect(keys(r.model.curves)))==[1,2,3,4]
end

@testset ".geo Extrude parameters" begin
    # Layers{counts}{heights}... documented Gmsh form is
    # Layers{{counts...},{heights...}}; Recombine, ScaleLastLayer, QuadTri and
    # Using modifiers attach to every created entity.
    r=_execute_extrude_source(_EXTRUDE_SQUARE * """
        out[] = Extrude {0,0,1} { Surface{1};
            Layers{{2,4},{0.2,0.8}};
            ScaleLastLayer;
            QuadTriAddVerts RecombLaterals;
            Using Index[2];
        };
        """)
    p=r.model.meshing.extrude
    @test haskey(p,(2,26)) && haskey(p,(3,1)) && haskey(p,(2,13))
    q=p[(2,26)]
    @test q.layers==[2,4]
    @test q.heights==[0.2,0.8]
    @test q.scale_last==true
    @test q.recombine==false
    @test q.quad_to_tri==:add_verts
    @test q.recomb_laterals==true

    # `tScaleLast` is lexed as ScaleLastLayer, including when no Layers
    # parameter precedes it (verified against Gmsh 4.15.2's lexer/binary).
    r=_execute_extrude_source("""
        Point(1) = {0,0,0,1};
        out[] = Extrude {0,0,1} { Point{1}; ScaleLastLayer; };
        """)
    @test r.lists["out"]==[2.0,1.0]
    @test r.model.meshing.extrude[(1,1)].scale_last
    @test _extrude_error("""
        Point(1) = {0,0,0,1};
        Extrude {0,0,1} { Point{1}; Layers{2}; ScaleLast; }
        """) isa ArgumentError

    # Layers{n}: one layer of n elements, height 1.0.
    r=_execute_extrude_source("""
        Point(1) = {0,0,0,1};
        Point(2) = {1,0,0,1};
        Line(1) = {1,2};
        Extrude {0,0,1} { Curve{1}; Layers{3}; Recombine; }
        """)
    q=r.model.meshing.extrude[(1,2)]
    @test q.layers==[3]
    @test q.heights==[1.0]
    @test q.recombine==true

    # Layers{counts,heights}: flat one-layer form (Gmsh splits at the
    # first comma of the unbraced lists).
    r=_execute_extrude_source("""
        Point(1) = {0,0,0,1};
        Point(2) = {1,0,0,1};
        Line(1) = {1,2};
        Extrude {0,0,1} { Curve{1}; Layers{3,5}; }
        """)
    q=r.model.meshing.extrude[(1,2)]
    @test q.layers==[3]
    @test q.heights==[5.0]

    # Using View[i] is an inert translational modifier like Using Index.
    r=_execute_extrude_source("""
        Point(1) = {0,0,0,1};
        out[] = Extrude {0,0,1} { Point{1}; Using View[3]; };
        """)
    @test r.lists["out"]==[2.0,1.0]

    # QuadTriNoNewVerts selects the other quad-to-tri mode.
    r=_execute_extrude_source("""
        Point(1) = {0,0,0,1};
        Point(2) = {1,0,0,1};
        Line(1) = {1,2};
        Extrude {0,0,1} { Curve{1}; QuadTriNoNewVerts; }
        """)
    @test r.model.meshing.extrude[(2,5)].quad_to_tri==:no_new_verts

    # The lexer admits selected case variants of the QuadTri modifiers
    # and RecombLaterals (Gmsh.l), rather than arbitrary case folding.
    variants=Tuple{String,Symbol}[]
    for t in ("T","t"), a in ("A","a"), v in ("V","v")
        push!(variants,("Quad"*t*"ri"*a*"dd"*v*"erts",:add_verts))
    end
    for t in ("T","t"), n in ("N","n"), N in ("N","n"), v in ("V","v")
        push!(variants,("Quad"*t*"ri"*n*"o"*N*"ew"*v*"erts",:no_new_verts))
    end
    for (name,kind) in variants, modifier in ("RecombLaterals","Recomblaterals")
        r=_execute_extrude_source("""
            Point(1) = {0,0,0,1};
            Extrude {0,0,1} { Point{1}; Layers{2}; $name $modifier; }
            """)
        q=r.model.meshing.extrude[(1,1)]
        @test q.quad_to_tri==kind
        @test q.recomb_laterals
    end
    for name in ("QuadTRIAddVerts","quadTriNoNewVerts","Recomblaterals")
        @test _extrude_error("""
            Point(1) = {0,0,0,1};
            Extrude {0,0,1} { Point{1}; Layers{2}; $name; }
            """) isa ArgumentError
    end

    err=_extrude_error("""
        Point(1) = {0,0,0,1};
        Extrude {0,0,1} { Point{1}; Layers{2,3,4}; }
        """)
    @test err isa ArgumentError
    err=_extrude_error("""
        Point(1) = {0,0,0,1};
        Extrude {0,0,1} { Point{1}; Layers{{2,3},{0.5}}; }
        """)
    @test err isa ArgumentError
    err=_extrude_error("""
        Point(1) = {0,0,0,1};
        Extrude {0,0,1} { Point{1}; Hole(2); }
        """)
    @test err isa ArgumentError
end

@testset ".geo nested Extrude expressions and parameter ordering" begin
    # Extrude is an FExpr_Multi, so its output tags may be consumed by a
    # shape's numeric list. A bare Extrude is not a ListOfShapes member.
    r=_execute_extrude_source("""
        Point(1) = {0,0,0,1};
        out[] = Extrude {0,1,0} {
            Point{Extrude {0,0,1} { Point{1}; }};
        };
        """)
    @test r.lists["out"]==[3.0,2.0,4.0,3.0]
    @test r.model.points==Dict(1=>(0.0,0.0,0.0),2=>(0.0,0.0,1.0),
                               3=>(0.0,1.0,1.0),4=>(0.0,1.0,0.0))
    @test r.model.curves==Dict(1=>(1,2),2=>(2,3),3=>(1,4))

    # Each level keeps its own mesh parameters. The nested extrusion
    # finishes before the outer parameter section begins.
    r=_execute_extrude_source("""
        Point(1) = {0,0,0,1};
        out[] = Extrude {0,1,0} {
            Point{Extrude {0,0,1} { Point{1}; Layers{3}; Recombine; }};
            Layers{2};
        };
        """)
    @test r.lists["out"]==[3.0,2.0,4.0,3.0]
    @test r.model.meshing.extrude[(1,1)].layers==[3]
    @test r.model.meshing.extrude[(1,1)].recombine
    for tag in (2,3)
        @test r.model.meshing.extrude[(1,tag)].layers==[2]
        @test !r.model.meshing.extrude[(1,tag)].recombine
    end

    # Every parameter, even Layers{0} or an inert Using modifier, closes
    # ListOfShapes. All selector/definition families then error at the head
    # token, before an unknown tag or a nested expression can be evaluated.
    for param in ("Layers{0}","ScaleLastLayer","Recombine 0",
                  "QuadTriAddVerts","QuadTriNoNewVerts RecombLaterals",
                  "Using View[3]")
        for (entry,token) in (("Point{99}","Point"),("Curve{99}","Curve"),
                ("Surface{99}","Surface"),("Volume{99}","Volume"),
                ("GeoEntity{0}{99}","GeoEntity"),
                ("Physical Point{99}","Physical"),
                ("Parent Point{99}","Parent"),
                ("Point(9)={9,0,0,1}","Point"),
                ("Point{Extrude {0,0,1} { Point{1}; }}","Point"))
            err=_extrude_error("""
                Point(1) = {0,0,0,1};
                out[] = Extrude {0,1,0} { Point{1}; $param; $entry; };
                """)
            @test err isa ArgumentError
            @test occursin("syntax error ($token)",sprint(showerror,err))
        end
    end

    # Exit 0 exposes the model after syntax recovery while clearing the
    # accumulated diagnostic. Neither the rejected inline definition nor
    # the rejected expression is allowed to create geometry.
    for entry in ("Point(9)={9,0,0,1}",
                  "Point{Extrude {0,0,1} { Point{1}; }}")
        r=_execute_extrude_source("""
            Point(1) = {0,0,0,1};
            out[] = Extrude {0,1,0} { Point{1}; Layers{2}; $entry; };
            Exit 0;
            """)
        @test sort!(collect(keys(r.model.points)))==[1]
        @test isempty(r.model.curves)
        @test !haskey(r.lists,"out")
    end

    for entry in ("Extrude {0,0,1} { Point{1}; }",
                  "Translate {0,0,1} { Point{1}; }",
                  "Duplicata { Point{1}; }")
        token=first(split(entry))
        err=_extrude_error("""
            Point(1) = {0,0,0,1};
            Extrude {0,1,0} { $entry; }
            """)
        @test err isa ArgumentError
        @test occursin("syntax error ($token)",sprint(showerror,err))
    end
end

@testset ".geo rotational Extrude" begin
    # Point revolve: a `Circle` arc [start, axis-center, end] plus the top
    # point (Gmsh: out=[2,1], Circle(1)={1,3,2}).
    r=_execute_extrude_source("""
        Point(1) = {1,0,0,1};
        out[] = Extrude {{0,0,1},{0,0,0},Pi/2} { Point{1}; };
        """)
    @test r.lists["out"]==[2.0,1.0]
    @test collect(r.model.points[2])≈[0.0,1.0,0.0] atol=1e-14
    @test r.model.curves[1]==(1,2)
    @test r.model.curve_types[1]==:circle
    @test r.model.curve_control_points[1]==[1,3,2]
    @test r.model.points[3]==(0.0,0.0,0.0)

    # Off-origin axis (the z-parallel line through (1,1,0)): the center is
    # the source's projection onto the axis (Gmsh: p2=(2,1,0), c=(1,1,0)).
    r=_execute_extrude_source("""
        Point(1) = {1,0,0,1};
        out[] = Extrude {{0,0,1},{1,1,0},Pi/2} { Point{1}; };
        """)
    @test r.model.points[3]==(1.0,1.0,0.0)
    @test collect(r.model.points[2])≈[2.0,1.0,0.0] atol=1e-14

    # Curve revolve: out=[top, lateral surface, lat-end, lat-beg] — the two
    # endpoint arcs share one merged axis-center point (Gmsh: out=[2,5,4,-3]).
    r=_execute_extrude_source("""
        Point(1) = {1,0,0,1};
        Point(2) = {1,1,0,1};
        Line(1) = {1,2};
        out[] = Extrude {{0,0,1},{0,0,0},Pi/2} { Curve{1}; };
        """)
    @test r.lists["out"]==[2.0,5.0,4.0,-3.0]
    @test r.model.curves[2]==(3,4)
    @test r.model.curve_types[3]==:circle
    @test r.model.curve_control_points[3]==[1,8,3]
    @test r.model.curve_control_points[4]==[2,8,4]
    @test r.model.points[8]==(0.0,0.0,0.0)
    @test r.model.loops[only(r.model.surfaces[5])]==[1,4,-2,-3]

    # A generatrix endpoint on the axis collapses its arc: the lateral is
    # the three-edge TRIC patch (Gmsh: out=[3,5,4], Loop {2,4,-3}).
    r=_execute_extrude_source("""
        Point(1) = {2,0,0,1};
        Point(2) = {1,0,0,1};
        Point(3) = {0,0,0,1};
        Circle(1) = {1,2,3};
        Line(2) = {3,1};
        Curve Loop(1) = {1,2};
        Plane Surface(1) = {1};
        out[] = Extrude {{0,0,1},{0,0,0},Pi/2} { Curve{2}; };
        """)
    @test r.lists["out"]==[3.0,5.0,4.0]
    @test r.model.curve_control_points[4]==[1,3,5]
    @test r.model.loops[only(r.model.surfaces[5])]==[2,4,-3]
    @test r.model.surface_types[5]==:tric

    # Arc generatrix: the built-in circle's control points rotate with the
    # copy (Gmsh: out=[2,4,-3], Loop {-2,-3,1}).
    r=_execute_extrude_source("""
        Point(1) = {2,0,0,1};
        Point(2) = {1,0,0,1};
        Point(3) = {0,0,0,1};
        Circle(1) = {1,2,3};
        out[] = Extrude {{0,0,1},{0,0,0},Pi/2} { Curve{1}; };
        """)
    @test r.lists["out"]==[2.0,4.0,-3.0]
    @test r.model.curve_types[2]==:circle
    @test r.model.curve_control_points[2]==[4,5,3]
    @test r.model.curve_control_points[3]==[1,3,4]
    @test r.model.loops[only(r.model.surfaces[4])]==[-2,-3,1]

    # Surface revolve materializes the volume with Gmsh's tag layout:
    # laterals 13,17,21,25, re-tagged top 26, dedicated volume 1.
    r=_execute_extrude_source("""
        Point(1) = {1,0,0,1};
        Point(2) = {1,1,0,1};
        Point(3) = {1,1,1,1};
        Point(4) = {1,0,1,1};
        Line(1) = {1,2};
        Line(2) = {2,3};
        Line(3) = {3,4};
        Line(4) = {4,1};
        Curve Loop(1) = {1,2,3,4};
        Plane Surface(1) = {1};
        out[] = Extrude {{0,0,1},{0,0,0},Pi/2} { Surface{1}; };
        """)
    @test r.lists["out"]==[26.0,1.0,13.0,17.0,21.0,25.0]
    @test [r.model.loops[l] for l in r.model.surfaces[13]]==[[1,12,-6,-11]]
    @test [r.model.loops[l] for l in r.model.surfaces[17]]==[[2,16,-7,-12]]
    @test [r.model.loops[l] for l in r.model.surfaces[21]]==[[3,20,-8,-16]]
    @test [r.model.loops[l] for l in r.model.surfaces[25]]==[[4,11,-9,-20]]
    @test [r.model.loops[l] for l in r.model.surfaces[26]]==[[6,7,8,9]]
    @test [r.model.surface_loops[sl] for sl in r.model.volumes[1]]==
        [[-1,26,13,17,21,25]]
    # The swept arcs share two axis-center points (z=0 and z=1 sections).
    @test r.model.curve_control_points[11]==[1,26,5]
    @test r.model.curve_control_points[16]==[3,36,10]
    @test r.model.points[26]==(0.0,0.0,0.0)
    @test r.model.points[36]==(0.0,0.0,1.0)

    # Collapsed revolves return the source tag: a point on the axis, a zero
    # angle and a full turn all leave the unmerged copy behind (Gmsh parity).
    for (name,src) in (
        ("axis","Point(1) = {0,0,0,1};\nout[] = Extrude {{0,0,1},{0,0,0},Pi/2} { Point{1}; };"),
        ("zero","Point(1) = {1,0,0,1};\nout[] = Extrude {{0,0,1},{0,0,0},0} { Point{1}; };"),
        ("full","Point(1) = {1,0,0,1};\nout[] = Extrude {{0,0,1},{0,0,0},2*Pi} { Point{1}; };"))
        r=_execute_extrude_source(src)
        @test r.lists["out"]==[1.0]
        @test isempty(r.model.curves)
        @test sort!(collect(keys(r.model.points)))==[1,2]
    end

    # A single Circle arc carries any span — Gmsh's >Pi EndCurve complaint
    # is advisory; the entity exists with its full t1..t2 range.
    r=_execute_extrude_source("""
        Point(1) = {1,0,0,1};
        out[] = Extrude {{0,0,1},{0,0,0},3*Pi/2} { Point{1}; };
        """)
    @test r.lists["out"]==[2.0,1.0]
    @test r.model.curve_control_points[1]==[1,3,2]

    # Negative angle and expression-valued members.
    r=_execute_extrude_source("""
        a = Pi/4;
        Point(1) = {1,0,0,1};
        out[] = Extrude {{0,0,1},{0,0,0},-a} { Point{1}; };
        """)
    @test r.lists["out"]==[2.0,1.0]
    @test collect(r.model.points[2])≈[sqrt(0.5),-sqrt(0.5),0.0] atol=1e-14

    # ExtrudeReturnLateralEntities = 0 keeps the top/body pair.
    r=_execute_extrude_source("""
        Geometry.ExtrudeReturnLateralEntities = 0;
        Point(1) = {1,0,0,1};
        Point(2) = {1,1,0,1};
        Line(1) = {1,2};
        out[] = Extrude {{0,0,1},{0,0,0},Pi/2} { Curve{1}; };
        """)
    @test r.lists["out"]==[2.0,5.0]

    # Statement (side-effect-only) and scalar-assignment forms.
    r=_execute_extrude_source("""
        Point(1) = {1,0,0,1};
        Extrude {{0,0,1},{0,0,0},Pi/2} { Point{1}; }
        x = Extrude {{0,0,1},{0,0,0},Pi/2} { Point{2}; };
        """)
    @test r.lists["x"]==[4.0,2.0]
    @test r.model.curves[2]==(2,4)

    # Extrusion mesh parameters attach to the revolved entities.
    r=_execute_extrude_source("""
        Point(1) = {1,0,0,1};
        Point(2) = {1,1,0,1};
        Line(1) = {1,2};
        Extrude {{0,0,1},{0,0,0},Pi/2} { Curve{1}; Layers{3}; Recombine; }
        """)
    q=r.model.meshing.extrude[(2,5)]
    @test q.layers==[3] && q.recombine==true

    # A zero rotation axis fails before any topology is created.
    err=_extrude_error("""
        Point(1) = {0,0,0,1};
        Extrude {{0,0,0},{0,0,0},Pi/2} { Point{1}; }
        """)
    @test err isa ArgumentError
    @test occursin("rotation axis",sprint(showerror,err))
end

@testset ".geo twist Extrude" begin
    # `Extrude {{T}, {A}, {X}, angle}` — Gmsh's `TRANSLATE_ROTATE` binds the
    # first vector to the translation, the second to the axis direction,
    # and the third to a point on the axis (verified against the 4.15.2
    # parser's `GEO_Internals::twist` call and binary output). The swept
    # generatrix is a `Spline` through `Geometry.ExtrudeSplinePoints`
    # (default 5) generated vertices, each stepped `angle/d` about the
    # axis and `T/d` along it.
    r=_execute_extrude_source("""
        Point(1) = {1,0,0,1};
        out[] = Extrude {{0,0,1},{0,0,1},{0,0,1},Pi/2} { Point{1}; };
        """)
    @test r.lists["out"]==[6.0,1.0]
    @test r.model.curves[1]==(1,6)
    @test r.model.curve_types[1]==:spline
    @test r.model.curve_control_points[1]==[1,2,3,4,5,6]
    # The translation is parallel to the axis: a clean helix,
    # (cos(i·18°), sin(i·18°), 0.2·i) for i=1..5.
    θ=pi/10
    for (i,tag) in enumerate(2:6)
        @test collect(r.model.points[tag])≈
            [cos(i*θ),sin(i*θ),0.2*i] atol=1e-14
    end

    # Screw motion: the translation is NOT parallel to the axis — each
    # step's delta rotates into the current frame (Gmsh-verified helix
    # ending at (2,2,-2)).
    r=_execute_extrude_source("""
        Point(1) = {1,0,0,1};
        out[] = Extrude {{1,0,0},{5,0,0},{0,2,0},Pi/2} { Point{1}; };
        """)
    @test r.lists["out"]==[6.0,1.0]
    @test r.model.curve_control_points[1]==[1,2,3,4,5,6]
    @test collect(r.model.points[6])≈[2.0,2.0,-2.0] atol=1e-14
    @test collect(r.model.points[2])≈[1.2,0.0979,-0.6180] atol=1e-3

    # `Geometry.ExtrudeSplinePoints` controls the generatrix subdivision:
    # d=1 gives a two-control-point spline at the full twist, d=3 gives
    # four.
    r=_execute_extrude_source("""
        Geometry.ExtrudeSplinePoints = 1;
        Point(1) = {1,0,0,1};
        out[] = Extrude {{0,0,1},{0,0,1},{0,0,1},Pi/2} { Point{1}; };
        """)
    @test r.lists["out"]==[2.0,1.0]
    @test r.model.curve_control_points[1]==[1,2]
    @test collect(r.model.points[2])≈[0.0,1.0,1.0] atol=1e-14
    r=_execute_extrude_source("""
        Geometry.ExtrudeSplinePoints = 3;
        Point(1) = {1,0,0,1};
        out[] = Extrude {{0,0,1},{0,0,1},{0,0,1},Pi/2} { Point{1}; };
        """)
    @test r.lists["out"]==[4.0,1.0]
    @test r.model.curve_control_points[1]==[1,2,3,4]

    # Curve twist: both endpoint generatrices are splines; the chapeau is
    # the full-twist copy. Gmsh-verified layout out=[2,5,4,-3].
    r=_execute_extrude_source("""
        Point(1) = {1,0,0,1};
        Point(2) = {1,1,0,1};
        Line(1) = {1,2};
        out[] = Extrude {{0,0,1},{0,0,1},{0,0,1},Pi/2} { Curve{1}; };
        """)
    @test r.lists["out"]==[2.0,5.0,4.0,-3.0]
    @test r.model.curves[2]==(3,4)
    @test r.model.curve_types[3]==:spline
    @test r.model.curve_types[4]==:spline
    @test r.model.curve_control_points[3]==[1,7,8,9,10,3]
    @test r.model.curve_control_points[4]==[2,12,13,14,15,4]
    @test r.model.loops[only(r.model.surfaces[5])]==[1,4,-2,-3]

    # Surface twist: Gmsh's tag layout — laterals 13/17/21/25, re-tagged
    # top 26, volume 1 — with spline generatrices 11/12/16/20.
    r=_execute_extrude_source(_EXTRUDE_SQUARE * """
        out[] = Extrude {{0,0,1},{0,0,1},{0,0,1},Pi/2} { Surface{1}; };
        """)
    @test r.lists["out"]==[26.0,1.0,13.0,17.0,21.0,25.0]
    @test [r.model.loops[l] for l in r.model.surfaces[13]]==[[1,12,-6,-11]]
    @test [r.model.loops[l] for l in r.model.surfaces[17]]==[[2,16,-7,-12]]
    @test [r.model.loops[l] for l in r.model.surfaces[21]]==[[3,20,-8,-16]]
    @test [r.model.loops[l] for l in r.model.surfaces[25]]==[[4,11,-9,-20]]
    @test [r.model.loops[l] for l in r.model.surfaces[26]]==[[6,7,8,9]]
    @test r.model.curve_types[11]==:spline
    @test r.model.curve_control_points[11]==[1,25,26,27,28,5]
    @test r.model.curve_control_points[20]==[4,58,59,60,61,14]
    @test [r.model.surface_loops[sl] for sl in r.model.volumes[1]]==
        [[-1,26,13,17,21,25]]

    # ExtrudeReturnLateralEntities = 0 keeps the top/body pair.
    r=_execute_extrude_source("""
        Geometry.ExtrudeReturnLateralEntities = 0;
        Point(1) = {1,0,0,1};
        Point(2) = {1,1,0,1};
        Line(1) = {1,2};
        out[] = Extrude {{0,0,1},{0,0,1},{0,0,1},Pi/2} { Curve{1}; };
        """)
    @test r.lists["out"]==[2.0,5.0]

    # Bare statement form and scalar-assignment form.
    r=_execute_extrude_source("""
        Point(1) = {1,0,0,1};
        Extrude {{0,0,1},{0,0,1},{0,0,1},Pi/2} { Point{1}; }
        x = Extrude {{0,0,1},{0,0,1},{0,0,1},Pi/2} { Point{2}; };
        """)
    @test r.lists["x"]==[11.0,2.0]
    @test r.model.curves[2]==(2,11)
    # The second helix's generated vertices land on the first one's points
    # 3..6 (same screw, shifted start) — coherence merges them into the
    # spline's control list, and only the (cos108°, sin108°, 1.2) step is
    # new.
    @test r.model.curve_control_points[2]==[2,3,4,5,6,11]

    # Expression-valued members and a negative angle.
    r=_execute_extrude_source("""
        a = Pi/4;
        Point(1) = {1,0,0,1};
        out[] = Extrude {{0,0,2*a/Pi},{0,0,1},{0,0,1},-a} { Point{1}; };
        """)
    @test r.lists["out"]==[6.0,1.0]
    @test collect(r.model.points[6])≈[sqrt(0.5),-sqrt(0.5),0.5] atol=1e-14

    # Extrusion mesh parameters attach to the twisted entities.
    r=_execute_extrude_source("""
        Point(1) = {1,0,0,1};
        Point(2) = {1,1,0,1};
        Line(1) = {1,2};
        Extrude {{0,0,1},{0,0,1},{0,0,1},Pi/2} { Curve{1}; Layers{3}; }
        """)
    q=r.model.meshing.extrude[(1,3)]
    @test q.layers==[3]

    # A zero twist axis fails before any topology is created — upstream
    # silently collapses every generated vertex to `X + T/d` there (a
    # zero Gram-Schmidt basis), so Tessella keeps the deliberate
    # validation it applies to revolve rather than emitting a degenerate
    # self-referential spline.
    err=_extrude_error("""
        Point(1) = {1,0,0,1};
        Extrude {{0,0,1},{0,0,0},{0,0,1},Pi/2} { Point{1}; }
        """)
    @test err isa ArgumentError
    @test occursin("rotation axis",sprint(showerror,err))

    # Gmsh.y gates `TRANSLATE_ROTATE` on the built-in kernel: under the
    # OpenCASCADE factory the parser logs "Twisting extrude not available
    # with OpenCASCADE geometry kernel" and emits an empty result. Under
    # Tessella's fatal-on-diagnostic contract that surfaces as a throw.
    err=_extrude_error("""
        SetFactory("OpenCASCADE");
        Point(1) = {1,0,0,1};
        Extrude {{0,0,1},{0,0,1},{0,0,1},Pi/2} { Point{1}; }
        """)
    @test err isa ArgumentError
    @test occursin("Twisting extrude not available",sprint(showerror,err))

    # Full ListOfShapes syntax, including its parameter phase boundary,
    # must be checked before the factory-specific parser action fires.
    for (entry,token) in (("Point{1}; Layers{2}; Point{99};","Point"),
            ("Extrude {0,0,1} { Point{1}; };","Extrude"))
        err=_extrude_error("""
            SetFactory("OpenCASCADE");
            Point(1) = {1,0,0,1};
            Extrude {{0,0,1},{0,0,1},{0,0,1},Pi/2} { $entry }
            """)
        @test err isa ArgumentError
        @test occursin("syntax error ($token)",sprint(showerror,err))
    end

    # The gate fires in the parser action — after `ListOfShapes` parses
    # but before entity lookup — so shape-list syntax errors win while an
    # unknown entity still reports only the twist diagnostic (verified
    # against `gmsh -0`: `syntax error (})` then `Twisting extrude …`).
    err=_extrude_error("""
        SetFactory("OpenCASCADE");
        Point(1) = {1,0,0,1};
        Extrude {{0,0,1},{0,0,1},{0,0,1},Pi/2} { Point{1} }
        """)
    @test err isa ArgumentError
    @test occursin("syntax error (})",sprint(showerror,err))
    err=_extrude_error("""
        SetFactory("OpenCASCADE");
        Point(1) = {1,0,0,1};
        Extrude {{0,0,1},{0,0,1},{0,0,1},Pi/2} { Point{99}; }
        """)
    @test err isa ArgumentError
    @test occursin("Twisting extrude not available",sprint(showerror,err))
end

@testset "rotational Extrude on OCC geometry" begin
    # Revolving a materialized OCC cap rotates its boundary records with the
    # copy — the top wire's circle must not answer at source coordinates.
    m=GeoModel()
    add_cylinder!(m,0.0,0.0,0.0,0.0,0.0,2.0,1.0;tag=1)
    out=Tessella.Model.revolve_entities!(
        m,[(2,2)],(1.0,0.0,0.0),(0.0,0.0,0.0),pi/2)
    @test out==[10,2,9]
    topwire=m.curve_geometry[5]
    @test topwire.occ==:circle
    @test collect(topwire.center)≈[0.0,-2.0,0.0] atol=1e-14
    @test collect(topwire.n)≈[0.0,-1.0,0.0] atol=1e-14
    @test collect(topwire.X)≈[1.0,0.0,0.0] atol=1e-14
    @test topwire.r==1.0
    # The swept generatrix is a built-in arc; the volume shell is signed.
    @test m.curve_types[7]==:circle
    @test m.surface_loops[2]==[-2,10,9]
    # The source cylinder shell is untouched.
    @test m.surface_loops[1]==[1,2,-3]
    # Queries against the rotated records evaluate on the rotated geometry.
    c=Tessella.Model._occ_geometry_checked(m,5,"test")
    @test collect(c.center)≈[0.0,-2.0,0.0] atol=1e-14
end

@testset ".geo extrusion coherence on a fixed rotation edge" begin
    # Both endpoints of Curve4 lie on the y-axis. Its top copy has explicit
    # endpoint controls while the source line stores them implicitly; Gmsh
    # merges the copy into Curve4 and emits only three lateral surfaces.
    for angle in ("Pi/3","-Pi/3"),params in ("","Layers{3}; Recombine;")
        source=_EXTRUDE_SQUARE*"""
            out[] = Extrude {{0,1,0},{0,0,0},$angle} {
                Surface{1}; $params
            };
            """
        r=_execute_extrude_source(source)
        @test r.lists["out"]==[21.0,1.0,12.0,16.0,19.0]
        @test sort!(collect(keys(r.model.curves)))==[1,2,3,4,6,7,8,11,15]
        @test r.model.loops[only(r.model.surfaces[21])]==[6,7,8,4]
        @test r.model.curves[4]==(4,1)
        # Keep the strict shell audit: every curve must be shared by two
        # distinct surfaces, including the unswept source/top Curve4.
        @test sort!(Tessella.Model._model_volume_boundary_surfaces(
            r.model,1,"fixed-edge test"))==[-1,12,16,19,21]
    end

    # The ordinary structured sweep uses the same geometry, independently
    # of QuadTri: three layers become three prisms with ten welded nodes.
    r=_execute_extrude_source(_EXTRUDE_SQUARE*"""
        Transfinite Curve{:}=2;
        Transfinite Surface{1};
        Recombine Surface{1};
        Extrude {{0,1,0},{0,0,0},Pi/3} {
            Surface{1}; Layers{3}; Recombine;
        }
        """;mesh_dim=3)
    @test validate(r.mesh).ok
    @test size(r.mesh.coords,2)==10
    volume=geo_entity_mesh(r,3,1)
    @test Dict(b.msh=>size(b.nodes,2) for b in volume.blocks)==Dict(6=>3)

    # Coherence must make the same comparison in either copied direction
    # and rewire stored loop references through the signed survivor. Build
    # the raw reference before coherence, as extrusion creation itself does.
    for reversed in (false,true)
        m=_execute_extrude_source("""
            Point(1)={0,0,0,1}; Point(2)={1,0,0,1};
            Line(1)={1,2};
            """).model
        copy=Tessella.Model._duplicate_curve!(
            m,1,"fixed-edge coherence test";reversed)
        m.loops[1]=[copy,reversed ? 1 : -1]
        Tessella.Model.coherence!(m)
        @test sort!(collect(keys(m.curves)))==[1]
        @test sort!(collect(keys(m.points)))==[1,2]
        @test m.loops[1]==(reversed ? [-1,1] : [1,-1])
    end
end

@testset ".geo Extrude degenerate and error paths" begin
    # Zero delta on a point: the copy coincides — Gmsh returns the source
    # tag, creates no curve, and leaves the unmerged copy behind.
    r=_execute_extrude_source("""
        Point(1) = {0,0,0,1};
        out[] = Extrude {0,0,0} { Point{1}; };
        """)
    @test r.lists["out"]==[1.0]
    @test isempty(r.model.curves)
    @test sort!(collect(keys(r.model.points)))==[1,2]

    err=_extrude_error("""
        Point(1) = {0,0,0,1};
        Extrude {Pi/2,{0,0,0},{0,0,1}} { Point{1}; }
        """)
    @test err isa ArgumentError
    @test occursin("rotational",sprint(showerror,err))

    # More layers than a mesh can hold are refused before anything is allocated.
    for recombine in ("", "Recombine; QuadTriAddVerts;")
        path=tempname()*".geo"
        write(path,"Point(1)={0,0,0};Point(2)={1,0,0};Point(3)={0,1,0};Line(1)={1,2};Line(2)={2,3};" *
            "Line(3)={3,1};Curve Loop(1)={1,2,3};Plane Surface(1)={1};" *
            "Extrude{0,0,1}{Surface{1};Layers{2000000000};$recombine}\nMesh 3;\n")
        @test_throws "layers exceed the limit" Tessella.CLI.main([path,"-3"])
    end

    # A bare shape list only prefixes the `Using Wire` pipe production —
    # at EOF its empty lookahead reports `syntax error ()` upstream (a
    # statement terminator would report `syntax error (;)` instead).
    err=_extrude_error("""
        Point(1) = {0,0,0,1};
        Extrude { Point{1}; }
        """)
    @test err isa ArgumentError
    @test occursin("syntax error ()",sprint(showerror,err))

    # The pipe form still parses its `Using Wire` suffix under the built-in
    # factory — the action's OCC gate reports before any side effect.
    err=_extrude_error(_EXTRUDE_SQUARE * """
        Extrude { Surface{1}; } Using Wire {3}
        """)
    @test err isa ArgumentError
    @test occursin("Pipe only available with OpenCASCADE geometry kernel",
                   sprint(showerror,err))

    err=_extrude_error(_EXTRUDE_SQUARE * """
        out[] = Extrude {0,0,1} { Surface{1}; };
        out2[] = Extrude {0,0,1} { Volume{1}; };
        """)
    @test err isa ArgumentError
    # `ExtrudeShapes`' `default:` arm reports volumes with `Msg::Error` —
    # upstream's exact wording.
    @test occursin("Impossible to extrude entity 1 (of type 400)",
                   sprint(showerror,err))

    # An unresolved entity in the shape list is skipped silently upstream —
    # no `Error`/`Warning` diagnostic at all (Gmsh 4.15.2 verified).
    err=_extrude_error("""
        Point(1) = {0,0,0,1};
        Extrude {0,0,1} { Point{99}; }
        """)
    @test err===nothing

    # An entity block missing its `;` leaves the group's own `}` as the
    # offending token — upstream's `ListOfShapes` reports `syntax error (})`.
    err=_extrude_error("""
        Point(1) = {0,0,0,1};
        Extrude {0,0,1} { Point{1} }
        """)
    @test err isa ArgumentError
    @test occursin("syntax error (})",sprint(showerror,err))

    err=_extrude_error("""
        Point(1) = {0,0,0,1};
        Extrude {0,0,1} { Extrude {0,0,1} { Point{1}; }; }
        """)
    @test err isa ArgumentError
end

@testset ".geo Extrude allocator and variable plumbing" begin
    # The chapeau point uses the dedicated point counter while every
    # curve/surface tag goes through the shared NEWREG maximum — matching
    # Gmsh's mixed allocation in the multi-entity probe above.
    r=_execute_extrude_source("""
        Point(1) = {0,0,0,1};
        Point(2) = {1,0,0,1};
        Line(1) = {1,2};
        Point(5) = {5,0,0,1};
        Extrude {0,0,1} { Curve{1}; }
        out[] = Extrude {0,0,1} { Point{5}; };
        """)
    @test r.lists["out"]==[8.0,6.0]
    @test r.model.points[8]==(5.0,0.0,1.0)
    @test r.model.curves[6]==(5,8)

    # Extrude output lists feed later list expressions like any other
    # variable.
    r=_execute_extrude_source("""
        Point(1) = {0,0,0,1};
        out[] = Extrude {0,0,1} { Point{1}; };
        n = #out[];
        """)
    @test r.lists["out"]==[2.0,1.0]

    # read_geo_params degrades an unexecutable Extrude term to an
    # unavailable list instead of throwing.
    gp=mktemp() do path,io
        write(io,"""
            Point(1) = {0,0,0,1};
            out[] = Extrude {0,0,1} { Point{1}; };
            Mesh.MeshSizeMin = 0.25;
            """)
        close(io)
        Tessella.IO.read_geo_params(path)
    end
    @test gp.mesh_size_min==0.25
end

@testset ".geo holed surface Extrude generatrix ordering" begin
    # `SetSurfaceGeneratrices` canonicalizes a face's wires at parse time:
    # a positive hole-loop reference enumerates its curves reversed and
    # negated, so `ExtrudeSurface`'s lateral sweep, `DuplicateSurface`'s
    # chapeau copies, and every `geo.Source` link follow the canonical
    # `{-8,-7,-6,-5}` order rather than the declared `{5,6,7,8}`. Gmsh
    # 4.15.2 `-0` on this fixture writes exactly the records asserted
    # below (its surface loops fold orientation into `SurfacesOrientations`
    # — the hole laterals carry -1 — while serializing positive tags).
    src = """
        Point(1) = {0,0,0,1};
        Point(2) = {4,0,0,1};
        Point(3) = {4,4,0,1};
        Point(4) = {0,4,0,1};
        Point(5) = {1,1,0,0.5};
        Point(6) = {3,1,0,0.5};
        Point(7) = {3,3,0,0.5};
        Point(8) = {1,3,0,0.5};
        Line(1) = {1,2}; Line(2) = {2,3}; Line(3) = {3,4}; Line(4) = {4,1};
        Line(5) = {5,6}; Line(6) = {6,7}; Line(7) = {7,8}; Line(8) = {8,5};
        Curve Loop(1) = {1,2,3,4};
        Curve Loop(2) = {5,6,7,8};
        Plane Surface(1) = {1,2};
        """
    r=_execute_extrude_source(src * """
        out[] = Extrude {0,0,1} { Surface{1}; };
        """)
    @test r.errors==String[]
    @test r.lists["out"]==[50.0,1.0,21.0,25.0,29.0,33.0,37.0,41.0,45.0,49.0]
    m=r.model
    # Lateral loops in generatrix order — outer edges forward, hole edges
    # signed-reversed — each wired `pc, CurveEnd, -chapeau, -CurveBeg`.
    @test m.loops[only(m.surfaces[21])]==[1,20,-10,-19]
    @test m.loops[only(m.surfaces[25])]==[2,24,-11,-20]
    @test m.loops[only(m.surfaces[29])]==[3,28,-12,-24]
    @test m.loops[only(m.surfaces[33])]==[4,19,-13,-28]
    @test m.loops[only(m.surfaces[37])]==[-8,36,-14,-35]
    @test m.loops[only(m.surfaces[41])]==[-7,40,-15,-36]
    @test m.loops[only(m.surfaces[45])]==[-6,44,-16,-40]
    @test m.loops[only(m.surfaces[49])]==[-5,35,-17,-44]
    # Chapeau copies: canonical duplicates 10..17 — the hole copies are the
    # reversed records' duplicates (copy of -8 runs its source's end→beg).
    @test m.curves[10]==(9,10)
    @test m.curves[13]==(18,9)
    @test m.curves[14]==(25,26)
    @test m.curves[15]==(26,30)
    @test m.curves[16]==(30,34)
    @test m.curves[17]==(34,25)
    # Signed `geo.Source` links on the laterals and the chapeau copies.
    @test m.meshing.extrude_sources[(2,37)]==(1,-8)
    @test m.meshing.extrude_sources[(2,49)]==(1,-5)
    @test m.meshing.extrude_sources[(1,14)]==(1,-8)
    @test m.meshing.extrude_sources[(1,17)]==(1,-5)
    # The shell's signed orientation list: hole laterals enter negated.
    @test m.surface_loops[only(m.volumes[1])]==
        [-1,50,21,25,29,33,-37,-41,-45,-49]
    # The chapeau's hole wire stores its declared traversal — copies
    # reversed and negated — so a second extrusion canonicalizes back to
    # upstream's flat `{10,...,17}` sequence.
    @test length(m.surfaces[50])==2
    @test m.loops[m.surfaces[50][2]]==[-17,-16,-15,-14]

    # A second-level extrude of the displaced chapeau must regenerate the
    # canonical order from the stored wire — the hole copies canonicalize
    # back to the flat positive `{14,...,17}` sequence, and the new hole
    # laterals sweep those copy records forward like upstream's generatrix
    # list for the duplicated surface.
    r2=_execute_extrude_source(src * """
        Extrude {0,0,1} { Surface{1}; }
        out2[] = Extrude {0,0,1} { Surface{50}; };
        """)
    @test r2.errors==String[]
    top2=r2.model
    gens=Tessella.Model._geo_surface_generatrices(top2,50)
    @test gens[1]==[10,11,12,13]
    @test gens[2]==[14,15,16,17]
    hole_gens=Int[]
    for (s,wires) in top2.surfaces
        length(wires)==1 || continue
        loop=top2.loops[only(wires)]
        abs(loop[1]) in (14,15,16,17) && push!(hole_gens,loop[1])
    end
    @test sort!(abs.(hole_gens))==[14,15,16,17]
    @test all(>(0),hole_gens)

    # `Duplicata{Surface}` runs the same `DuplicateSurface` generatrix
    # iteration — copy curves 10..17 land on the canonical edges and the
    # stored hole wire is again the reversed-negated traversal.
    r=_execute_extrude_source(src * """
        Translate {0,0,1} { Duplicata{ Surface{1}; } }
        """)
    @test r.errors==String[]
    m=r.model
    @test m.curves[10]==(9,10)
    @test m.curves[13]==(18,9)
    @test m.curves[14]==(25,26)
    @test m.curves[15]==(26,30)
    @test m.curves[16]==(30,34)
    @test m.curves[17]==(34,25)
    @test m.points[25]==(1.0,1.0,1.0)
    @test m.points[26]==(1.0,3.0,1.0)
    @test m.points[30]==(3.0,3.0,1.0)
    @test m.points[34]==(3.0,1.0,1.0)
    copy_loops=m.surfaces[9]
    @test m.loops[copy_loops[1]]==[10,11,12,13]
    @test m.loops[copy_loops[2]]==[-17,-16,-15,-14]
end

# The nodes on the far end of an extrusion have the parameters of that face, not those of
# its source. The middle nodes of second order cells follow them: after an oblique
# extrusion they were moved back by the shift, and the cells were folded.
@testset "Parameters on the end of an oblique extrusion" begin
    api=Tessella.API
    api.initialize()
    try
        api.option("General.Terminal",0)
        points=[api.model.geo.add_point(x,y,0) for (x,y) in ((0,0),(1,0),(1,1),(0,1))]
        lines=[api.model.geo.add_line(points[i],points[mod1(i+1,4)]) for i in 1:4]
        source=api.model.geo.add_plane_surface([api.model.geo.add_curve_loop(lines)])
        top=api.model.geo.extrude([(2,source)],0.2,0.22,1.4;numElements=[2])[1][2]
        api.model.geo.synchronize()
        api.option("Mesh.MeshSizeMax",0.4)
        api.mesh.generate(3)
        nodes,points,parameters=api.mesh.get_nodes(2,top)
        @test !isempty(nodes)
        @test parameters≈api.model.get_parametrization(2,top,points) atol=1e-12
        api.mesh.set_order(2)
        cells=reduce(vcat,api.mesh.get_elements(3)[2])
        @test minimum(api.mesh.get_element_qualities(cells,"minSJ"))>0.99
    finally
        api.finalize()
    end
end
