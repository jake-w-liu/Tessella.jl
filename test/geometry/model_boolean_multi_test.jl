using Test
using Tessella
using Tessella.MeshTypes: nnodes, ntets, node, tet_volume, validate
using Tessella.Model: model_bounding_box

# All expected tags/orderings below were verified against Gmsh 4.15.2
# (gmsh.model.occ boolean calls with removeObject=removeTool=true).

_xbounds(m,t)=begin
    b=model_bounding_box(m,3,t)
    (round(b[1];digits=9),round(b[4];digits=9))
end

function _exec_geo(src)
    return mktemp() do path,io
        write(io,src);close(io)
        execute_geo(path)
    end
end

@testset "N-way Boolean operands — OCC cell semantics" begin
    # difference: objects [0,1.5] and [0.75,2.25], tool [1.2,2.7] —
    # kept cells {1}=[0,0.75] (fresh) and {1,2}=[0.75,1.2] (rebinds tag 20,
    # operand 20's unique sole image); Gmsh: out=[(3,21),(3,20)]
    m=GeoModel()
    add_box!(m,0,0,0,1.5,1,1;tag=10)
    add_box!(m,0.75,0,0,1.5,1,1;tag=20)
    add_box!(m,1.2,0,0,1.5,1,1;tag=30)
    out=boolean_volumes_multi!(m,:difference,[10,20],[30];
                             remove_object=true,remove_tool=true)
    @test out==[21,20]
    @test sort!(collect(keys(m.volumes)))==[20,21]
    @test _xbounds(m,21)==(0.0,0.75)
    @test _xbounds(m,20)==(0.75,1.2)

    # Gmsh 4.15.2 visits each operand's fragments in shell order. Starting
    # with the middle box changes both the result and the operand images.
    spans=[(0.0,0.75),(0.75,1.2),(1.2,1.5),(1.5,2.25),(2.25,2.7)]
    for axis in 1:3, middle_first in (false,true)
        m=GeoModel()
        for (tag,x) in ((10,0.),(20,.75),(30,1.2))
            add_box!(m,ntuple(i->i==axis ? x : 0.,3)...,
                ntuple(i->i==axis ? 1.5 : 1.,3)...;tag)
        end
        images=Vector{Int}[]
        out=boolean_volumes_multi!(m,:fragments,middle_first ? [20,10] : [10,20],[30];
                                 remove_object=true,remove_tool=true,image_out=images)
        @test out==[1,2,3,4,5]
        bounds=map(out) do tag
            box=model_bounding_box(m,3,tag)
            (round(box[axis];digits=9),round(box[axis+3];digits=9))
        end
        @test bounds==(middle_first ? spans[[2,3,4,1,5]] : spans)
        @test images==(middle_first ? [[1,2,3],[4,1,2],[2,3,5]] :
                                      [[1,2,3],[2,3,4],[3,4,5]])
    end

    # intersection objects {10,20} ∩ tool {30} — kept cells {1,2,3} (rebinds
    # tag 10, operand 10's unique sole image) and {2,3} (fresh);
    # Gmsh: out=[(3,10),(3,11)]
    m=GeoModel()
    add_box!(m,0,0,0,1.5,1,1;tag=10)
    add_box!(m,0.75,0,0,1.5,1,1;tag=20)
    add_box!(m,1.2,0,0,1.5,1,1;tag=30)
    out=boolean_volumes_multi!(m,:intersection,[10,20],[30];
                             remove_object=true,remove_tool=true)
    @test out==[10,11]
    @test _xbounds(m,10)==(1.2,1.5)
    @test _xbounds(m,11)==(1.5,2.25)

    # two-box fragments — three cells; Gmsh: out=[1,2,3], spans as below
    m=GeoModel()
    add_box!(m,0,0,0,1.5,1,1;tag=10)
    add_box!(m,1,0,0,1.5,1,1;tag=20)
    out=boolean_volumes_multi!(m,:fragments,[10],[20];
                             remove_object=true,remove_tool=true)
    @test out==[1,2,3]
    @test [_xbounds(m,t) for t in out]==
          [(0.0,1.0),(1.0,1.5),(1.5,2.5)]
    # the shared wall is a single surface referenced by both shells
    @test length(m.surfaces)==16
    @test length(m.curves)==28

    # disjoint tool is untouched: under fragments it rebinds its own tag;
    # Gmsh: out=[(3,31),(3,32),(3,33),(3,30)]
    m=GeoModel()
    add_box!(m,0,0,0,1,1,1;tag=10)
    add_box!(m,0.5,0,0,1,1,1;tag=20)
    add_box!(m,2,0,0,1,1,1;tag=30)
    out=boolean_volumes_multi!(m,:fragments,[10,20],[30];
                             remove_object=true,remove_tool=true)
    @test out==[31,32,33,30]
    @test _xbounds(m,30)==(2.0,3.0)

    # a disjoint tool under difference has no image — Delete removes it and
    # the three object cells take fresh tags; Gmsh: out=[(3,1),(3,2),(3,3)]
    m=GeoModel()
    add_box!(m,0,0,0,1,1,1;tag=10)
    add_box!(m,0.5,0,0,1,1,1;tag=20)
    add_box!(m,2,0,0,1,1,1;tag=30)
    out=boolean_volumes_multi!(m,:difference,[10,20],[30];
                             remove_object=true,remove_tool=true)
    @test out==[1,2,3]
    @test sort!(collect(keys(m.volumes)))==[1,2,3]
end

@testset "N-way Boolean containment — preserved operands" begin
    # contained operand is preserved under intersection — OCC IsSame;
    # Gmsh: out=[(3,2)], the inner operand keeps its tag
    m=GeoModel()
    add_box!(m,0,0,0,2,2,2;tag=1)
    add_box!(m,0.5,0.5,0.5,1,1,1;tag=2)
    out=boolean_volumes_multi!(m,:intersection,[1],[2];
                             remove_object=true,remove_tool=true)
    @test out==[2]
    @test sort!(collect(keys(m.volumes)))==[2]
    @test _xbounds(m,2)==(0.5,1.5)

    # containment union collapses to the outer operand; Gmsh: out=[(3,1)]
    m=GeoModel()
    add_box!(m,0,0,0,2,2,2;tag=1)
    add_box!(m,0.5,0.5,0.5,1,1,1;tag=2)
    out=boolean_volumes_multi!(m,:union,[1],[2];
                             remove_object=true,remove_tool=true)
    @test out==[1]
    @test sort!(collect(keys(m.volumes)))==[1]

    # containment fragments — the cavity wall is shared between the inner
    # solid and the outer shell; Gmsh (tags 10,20): out=[(3,21),(3,20)]
    m=GeoModel()
    add_box!(m,0,0,0,2,2,2;tag=10)
    add_box!(m,0.5,0.5,0.5,1,1,1;tag=20)
    out=boolean_volumes_multi!(m,:fragments,[10],[20];
                             remove_object=true,remove_tool=true)
    @test out==[21,20]
    @test sort!(collect(keys(m.volumes)))==[20,21]
    @test length(m.points)==16
    @test length(m.curves)==24
    @test length(m.surfaces)==12   # 6 outer + 6 shared inner faces
    outer_shells=[m.surface_loops[sh] for sh in m.volumes[21]]
    inner_surfs=Set(abs.(m.surface_loops[only(m.volumes[20])]))
    outer_all=Set(s for sh in outer_shells for s in abs.(sh))
    @test length(outer_shells)==2      # outer shell + cavity shell
    @test inner_surfs ⊆ outer_all      # cavity wall shares the inner faces

    # The materialized pieces already include each face's sign. Repeating
    # the operation keeps both volumes and their opposite uses of the wall.
    images=Vector{Int}[]
    @test boolean_volumes_multi!(m,:fragments,out,Int[];image_out=images)==out
    @test images==[[21],[20]]
    signed_faces(v)=last.(Tessella.Model.model_boundary(m,[(3,v)],false,true))
    @test issubset(-signed_faces(20),signed_faces(21))

    # An explicit polyhedral shell may be listed before its exterior.
    # The filled region and its complement must keep separate images.
    for reverse_order in (false,true), builtin in (false,true)
        m=GeoModel()
        a=add_box!(m,-1,-1,-1,2,2,2;tag=1,builtin)
        b=add_box!(m,-2,-2,-2,4,4,4;tag=2,builtin)
        shells=[only(m.volumes[b]),only(m.volumes[a])]
        reverse_order && reverse!(shells)
        c=add_volume!(m,shells;tag=3)
        images=Vector{Int}[]
        out=boolean_volumes_multi!(m,:fragments,[a,c],Int[];image_out=images)
        @test out==[a,c]
        @test images==[[a],[c]]
        faces(v)=last.(Tessella.Model.model_boundary(m,[(3,v)],false,true))
        @test issubset(-faces(a),faces(c))
    end

    # a fused piece under an untouched disjoint tool — the tool is preserved
    # in place; Gmsh (tags 10,20,30): out=[(3,31),(3,30)]
    m=GeoModel()
    add_box!(m,0,0,0,1.5,1,1;tag=10)
    add_box!(m,1,0,0,1.5,1,1;tag=20)
    add_box!(m,3,0,0,1,1,1;tag=30)
    out=boolean_volumes_multi!(m,:union,[10,20],[30];
                             remove_object=true,remove_tool=true)
    @test out==[31,30]
    @test _xbounds(m,30)==(3.0,4.0)
    @test _xbounds(m,31)==(0.0,2.5)
end

@testset "N-way Boolean multi-component cells and misc" begin
    # a slicing tool splits the object into two cells with the same
    # membership mask — each piece extracts its own mesh component
    m=GeoModel()
    add_box!(m,0,0,0,1,1,1;tag=1)
    add_box!(m,0.4,-0.5,-0.5,0.2,2,2;tag=2)
    out=boolean_volumes_multi!(m,:difference,[1],[2];
                             remove_object=true,remove_tool=true)
    @test out==[1,2]
    @test _xbounds(m,1)==(0.0,0.4)
    @test _xbounds(m,2)==(0.6,1.0)
    for t in out
        mesh=mesh_model_volume(m,t)
        @test ntets(mesh)>0
        @test validate(mesh).ok
    end
    translate_volume!(m,1,(5.0,0.0,0.0))
    @test _xbounds(m,1)==(5.0,5.4)
    @test _xbounds(m,2)==(0.6,1.0)

    # an explicit tag on a multi-piece result — upstream `_multiBind` binds
    # the first piece at the tag, reports a recoverable `Msg::Error` on the
    # second and drops the unbound remainder (verified against Gmsh 4.15.2:
    # one volume at tag 9, mass 0.4, six faces)
    m=GeoModel()
    add_box!(m,0,0,0,1,1,1;tag=1)
    add_box!(m,0.4,-0.5,-0.5,0.2,2,2;tag=2)
    msgs=String[]
    out=boolean_volumes_multi!(m,:difference,[1],[2];tag=9,
        remove_object=true,remove_tool=true,msg_out=msgs)
    @test msgs==["Cannot bind multiple volumes to single tag 9"]
    @test out==[9]
    @test sort!(collect(keys(m.volumes)))==[9]

    # empty result — a fully-swallowed object under Delete removes both
    # operands and binds nothing; Gmsh 4.15.2: out=[], no volumes remain
    m=GeoModel()
    add_box!(m,0,0,0,1,1,1;tag=1)
    add_box!(m,-1,-1,-1,3,3,3;tag=2)
    out=boolean_volumes_multi!(m,:difference,[1],[2];
                             remove_object=true,remove_tool=true)
    @test isempty(out)
    @test isempty(m.volumes)

    # a disjoint tool under difference leaves the object untouched — the
    # operand is preserved with its tag; Gmsh: out=[(3,10)], vols=[10]
    m=GeoModel()
    add_box!(m,0,0,0,1,1,1;tag=10)
    add_box!(m,5,0,0,1,1,1;tag=20)
    out=boolean_volumes_multi!(m,:difference,[10],[20];
                             remove_object=true,remove_tool=true)
    @test out==[10]
    @test sort!(collect(keys(m.volumes)))==[10]

    # more operands than a machine word has bits, apart and in a row
    for (step,volumes) in ((10.0,70),(1.0,1))
        m=GeoModel()
        for i in 1:70
            add_box!(m,step*i,0,0,1,1,1;tag=i)
        end
        boolean_volumes_multi!(m,:union,collect(1:70),Int[];
                               remove_object=true,remove_tool=true)
        @test length(m.volumes)==volumes
        @test (length(m.points),length(m.curves),length(m.surfaces))==
            volumes.*(8,12,6)
    end

    # unsupported operand kind fails explicitly
    m=GeoModel()
    add_box!(m,0,0,0,1,1,1;tag=1)
    add_point!(m,0,0,0;tag=50)
    @test_throws ArgumentError boolean_volumes_multi!(
        m,:union,[1],[50];remove_object=true,remove_tool=true)

    # As in OpenCASCADE the vertices of the result carry no mesh size.
    m=GeoModel()
    add_box!(m,0,0,0,2,1,1;tag=1)
    add_box!(m,0,0,0,1,1,1;tag=2)
    boolean_volumes!(m,:difference,1,2;tag=3)
    @test isempty(m.point_size)
    mesh=mesh_model_volume(m,3)
    @test sum(tet_volume(node(mesh,mesh.tets[1,t]),
                         node(mesh,mesh.tets[2,t]),
                         node(mesh,mesh.tets[3,t]),
                         node(mesh,mesh.tets[4,t]))
              for t in 1:ntets(mesh))≈1
end

@testset ".geo N-way Boolean statements" begin
    # v() capture + multi-operand object list + disjoint tool
    parsed=_exec_geo("""
    SetFactory("OpenCASCADE");
    Box(1) = {0,0,0, 1,1,1};
    Box(2) = {0.5,0,0, 1,1,1};
    Box(3) = {2,0,0, 1,1,1};
    v() = BooleanDifference{ Volume{1,2}; Delete; }{ Volume{3}; Delete; };
    Physical Volume(50) = v[];
    """)
    @test sort!(collect(keys(parsed.model.volumes)))==[1,2,3]
    @test parsed.model.physical[(3,50)]==[1,2,3]

    # name[] capture of BooleanFragments over a two-brace form
    parsed=_exec_geo("""
    SetFactory("OpenCASCADE");
    Box(1) = {0,0,0, 1.5,1,1};
    Box(2) = {1,0,0, 1.5,1,1};
    w[] = BooleanFragments{ Volume{1}; Delete; }{ Volume{2}; Delete; };
    Physical Volume(51) = w[];
    """)
    @test sort!(collect(keys(parsed.model.volumes)))==[1,2,3]
    @test parsed.model.physical[(3,51)]==[1,2,3]

    # tagged form — single fused piece
    parsed=_exec_geo("""
    SetFactory("OpenCASCADE");
    Box(1) = {0,0,0, 1,1,1};
    Box(2) = {0.5,0,0, 1,1,1};
    BooleanUnion(7) = { Volume{1}; Delete; }{ Volume{2}; Delete; };
    """)
    @test sort!(collect(keys(parsed.model.volumes)))==[7]
    @test _xbounds(parsed.model,7)==(0.0,1.5)

    # an empty tool group is legal for fragments
    parsed=_exec_geo("""
    SetFactory("OpenCASCADE");
    Box(1) = {0,0,0, 1,1,1};
    Box(2) = {0.5,0,0, 1,1,1};
    v() = BooleanFragments{ Volume{1,2}; Delete; }{ };
    """)
    @test sort!(collect(keys(parsed.model.volumes)))==[1,2,3]

    # single-brace form is a syntax error in Gmsh too — a recoverable
    # `Error   :` diagnostic upstream, recorded on the run.
    single_brace=_exec_geo("""
    SetFactory("OpenCASCADE");
    Box(1) = {0,0,0, 1,1,1};
    Box(2) = {0.5,0,0, 1,1,1};
    v() = BooleanUnion{ Volume{1,2}; Delete; };
    """)
    @test !isempty(single_brace.errors)

    # explicit tag on a multi-piece result inside .geo — upstream binds the
    # first piece and records the recoverable `_multiBind` `Msg::Error`;
    # `booleanOperator` still returns true so `Could not apply` is absent
    # (verified live against Gmsh 4.15.2)
    err_exec=_exec_geo("""
        SetFactory("OpenCASCADE");
        Box(1) = {0,0,0, 1,1,1};
        Box(2) = {0.4,-0.5,-0.5, 0.2,2,2};
        BooleanDifference(9) = { Volume{1}; Delete; }{ Volume{2}; Delete; };
        """)
    @test err_exec.errors==["Cannot bind multiple volumes to single tag 9"]
    @test sort!(collect(keys(err_exec.model.volumes)))==[9]

    # tagged form with multi-operand groups in BOTH braces — a single fused
    # piece binds the requested tag; a later Point(newp) resolves against the
    # materialized boundary (the tracker cannot model the statement, so the
    # allocator resyncs to the model)
    parsed=_exec_geo("""
    SetFactory("OpenCASCADE");
    Box(1) = {0,0,0, 1,1,1};
    Box(2) = {0.5,0,0, 1,1,1};
    Box(3) = {0.75,0,0, 1,1,1};
    BooleanUnion(9) = { Volume{1,2}; Delete; }{ Volume{3}; Delete; };
    Point(newp) = {9,9,9,1};
    """)
    @test sort!(collect(keys(parsed.model.volumes)))==[9]
    @test _xbounds(parsed.model,9)==(0.0,1.75)
    @test parsed.model.points[maximum(keys(parsed.model.points))]==
        (9.0,9.0,9.0)

    # a disjoint tool under a multi-object difference leaves three cells —
    # v() capture then Physical Volume consumes the out list
    parsed=_exec_geo("""
    SetFactory("OpenCASCADE");
    Box(1) = {0,0,0, 1,1,1};
    Box(2) = {0.5,0,0, 1,1,1};
    Box(3) = {5,0,0, 1,1,1};
    v() = BooleanDifference{ Volume{1,2}; Delete; }{ Volume{3}; Delete; };
    Physical Volume(52) = v[];
    """)
    @test sort!(collect(keys(parsed.model.volumes)))==[1,2,3]
    @test parsed.model.physical[(3,52)]==[1,2,3]
end
