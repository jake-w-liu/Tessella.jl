module ApiSurfaceSmokeChecks
using Test, Tessella
import Sockets

# Public entry points the rest of the suite does not reach:
# model.boolean_union/boolean_intersection, model.add_bezier_surface,
# occ.add_bezier_surface, occ.set_max_tag, mesh.import_stl,
# mesh.set_transfinite_automatic, mesh.set_size_at_parametric_points,
# mesh.set_compound, mesh.add_elements, field.set_numbers/get_numbers,
# field.set_as_boundary_layer, onelab.client_warning/client_define_string
# and client_preprocess.
let api=Tessella.API
    api.initialize()
    try
        # Legacy factory boolean operators return a fresh volume tag and
        # remove both operands. (Result queries route through the operand
        # snapshot — see the cross-cutting audit note on explicit volumes.)
        occ=api.model.occ
        a=occ.add_box(0.0,0.0,0.0,1.0,1.0,1.0)
        b=occ.add_box(0.5,0.5,0.5,1.0,1.0,1.0)
        occ.synchronize()
        u=api.model.boolean_union(a,b)
        @test u>0
        @test (3,u) in api.model.get_entities(3)
        @test (3,a) ∉ api.model.get_entities(3) &&
              (3,b) ∉ api.model.get_entities(3)
        @test_throws ArgumentError api.model.boolean_union(0,a)

        api.initialize()
        occ=api.model.occ
        a=occ.add_box(0.0,0.0,0.0,1.0,1.0,1.0)
        b=occ.add_box(0.5,0.5,0.5,1.0,1.0,1.0)
        occ.synchronize()
        i=api.model.boolean_intersection(a,b)
        @test i>0
        @test (3,i) in api.model.get_entities(3)

        # Factory and OCC tensor-product Bezier surfaces over a 2×2 public
        # Point grid; occ.set_max_tag raises the allocation floor.
        api.initialize()
        geo=api.model.geo
        g1=geo.add_point(0.0,0.0,0.0);g2=geo.add_point(1.0,0.0,0.0)
        g3=geo.add_point(0.0,1.0,0.0);g4=geo.add_point(1.0,1.0,0.0)
        geo.synchronize()
        fs=api.model.add_bezier_surface([g1,g2,g3,g4],2)
        @test (2,fs) in api.model.get_entities(2)

        api.initialize()
        occ=api.model.occ
        occ.set_max_tag(0,100)
        p1=occ.add_point(0.0,0.0,0.0)
        @test p1>=101
        p2=occ.add_point(1.0,0.0,0.0)
        p3=occ.add_point(0.0,1.0,0.0)
        p4=occ.add_point(1.0,1.0,0.0)
        os=occ.add_bezier_surface([p1,p2,p3,p4],2)
        @test os>0
        occ.synchronize()
        @test (2,os) in api.model.get_entities(2)

        # mesh.import_stl meshes the shapes within the deflections of STL files. Gmsh gives
        # a cylinder 26 segments per circle for 0.01 and 0.5; at least 13 are needed.
        for (chord,relative,angle,least) in ((0.01,0,0.5,13),(1e-3,0,0.5,50),(1e-3,1,0.3,50),(1.0,0,0.1,63))
            api.initialize()
            occ=api.model.occ;occ.add_cylinder(0,0,0,0,0,3,0.5);occ.synchronize()
            api.option("Mesh.StlLinearDeflection",chord);api.option("Mesh.StlAngularDeflection",angle)
            api.option("Mesh.StlLinearDeflectionRelative",relative);api.option("Mesh.MeshSizeMax",0.7)
            api.mesh.generate(3);api.mesh.import_stl()
            segments(curve)=length(only(api.mesh.get_elements(1,curve)[2]))
            @test segments(1)==segments(3) && least<=segments(1)<=1.1least+2 && segments(2)==1
            tags,xyz,_=api.mesh.get_nodes();point=Dict(t=>xyz[3i-2:3i] for (i,t) in enumerate(tags))
            _,cells,nodes=api.mesh.get_elements(2)
            deflection=relative==1 ? chord*3 : chord
            @test length(only(api.mesh.get_elements(2,1)[2]))<=12segments(1)
            @test all(Iterators.partition(only(api.mesh.get_elements(2,1)[3]),3)) do cell
                all(((1,2),(2,3),(3,1))) do (a,b)
                    x,y,_=(point[cell[a]]+point[cell[b]])/2;0.5-hypot(x,y)<=1.05deflection
                end
            end
            # one closed surface: nodes - edges + triangles = 2
            @test length(tags)-3length(only(cells))/2+length(only(cells))==2
            @test isempty(api.mesh.get_elements(3)[1]) && api.option("Mesh.MeshSizeMax")==0.7
        end
        api.initialize();occ=api.model.occ;occ.add_box(0,0,0,1,2,3);occ.synchronize()
        api.mesh.import_stl()
        @test length(api.mesh.get_nodes()[1])==8 && length(only(api.mesh.get_elements(2)[2]))==12

        # Transfinite-automatic on a unit quad with explicit corner sizes:
        # each chord takes its target node count (5 at size 0.25) raised to
        # an even 6, as Gmsh 4.15.2 does, so recombination yields a 6x6
        # grid; parametric size points insert a pinned node; a curve compound
        # meshes two collinear curves as one.
        api.initialize()
        geo=api.model.geo
        t1=geo.add_point(0.0,0.0,0.0);t2=geo.add_point(1.0,0.0,0.0)
        t3=geo.add_point(1.0,1.0,0.0);t4=geo.add_point(0.0,1.0,0.0)
        e1=geo.add_line(t1,t2);e2=geo.add_line(t2,t3)
        e3=geo.add_line(t3,t4);e4=geo.add_line(t4,t1)
        s=geo.add_plane_surface([geo.add_curve_loop([e1,e2,e3,e4])])
        geo.synchronize()
        api.mesh.set_size([(0,t1),(0,t2),(0,t3),(0,t4)],0.25)
        api.mesh.set_transfinite_automatic()
        api.mesh.generate(2)
        ttags,_,_=api.mesh.get_nodes()
        @test length(ttags)==36
        types,elements,nodes=api.mesh.get_elements()
        @test any(==(3),types)

        api.initialize()
        occ=api.model.occ
        c1=occ.add_point(0.0,0.0,0.0);c2=occ.add_point(1.0,0.0,0.0)
        l1=occ.add_line(c1,c2);occ.synchronize()
        api.mesh.set_size_at_parametric_points(1,l1,[0.5],[0.1])
        api.mesh.generate(1)
        _,xyz,_=api.mesh.get_nodes(1,l1,true,true)
        @test any(x->isapprox(x,0.5;atol=1e-9),xyz[1:3:end])

        api.initialize()
        occ=api.model.occ
        q1=occ.add_point(0.0,0.0,0.0);q2=occ.add_point(1.0,0.0,0.0)
        q3=occ.add_point(2.0,0.0,0.0)
        m1=occ.add_line(q1,q2);m2=occ.add_line(q2,q3)
        occ.synchronize()
        api.mesh.set_compound(1,[m1,m2])
        api.mesh.generate(1)
        tags,_,_=api.mesh.get_nodes()
        @test !isempty(tags)
        @test_throws ArgumentError api.mesh.set_compound(0,[q1,q2])

        # Discrete entity + manual node/element publication.
        api.initialize()
        api.model.add_discrete_entity(2,7)
        api.mesh.add_nodes(2,7,[101,102,103],[0.0,0.0,0.0, 1.0,0.0,0.0, 0.0,1.0,0.0])
        api.mesh.add_elements(2,7,[2],[[50]],[[101,102,103]])
        ft,fe,fn=api.mesh.get_elements(2,7)
        @test ft==[2] && fe==[[50]] && fn==[[101,102,103]]

        # Field option round-trip and boundary-layer flag lifecycle.
        api.initialize()
        ft=api.mesh.field.add("BoundaryLayer")
        api.mesh.field.set_numbers(ft,"SizesList",[1.5,2,3])
        @test api.mesh.field.get_numbers(ft,"SizesList")==[1.5,2.0,3.0]
        @test api.mesh.field.get_numbers(ft,"PointsList")==Float64[]
        @test_throws ArgumentError api.mesh.field.get_numbers(ft,"Absent")
        api.mesh.field.set_as_boundary_layer(ft)
        api.mesh.field.remove(ft)
        @test_throws ArgumentError api.mesh.field.set_as_boundary_layer(ft)
    finally
        api.finalize()
    end
end

# ONELAB client entry points not exercised by the interface suite:
# client_warning (fire-and-forget WARNING frame), client_define_string and
# client_preprocess (OLPARSE round-trip) — against a small in-process
# fixture socket speaking the documented framing.
let api=Tessella.API
    function read_exact(sock,n)
        buf=Vector{UInt8}(undef,n);read!(sock,buf);return buf
    end
    function recv_frame(sock)
        hdr=read_exact(sock,8)
        type=reinterpret(Int32,hdr[1:4])[1]
        len=reinterpret(Int32,hdr[5:8])[1]
        return type,String(read_exact(sock,Int(len)))
    end
    function send_frame(sock,type,payload="")
        write(sock,Int32(type));write(sock,Int32(ncodeunits(payload)));write(sock,payload)
        flush(sock)
    end
    function fixture(sock)
        commands=String[]
        while true
            type,msg=recv_frame(sock)
            if type==1
                continue                        # START
            elseif type==2
                break                           # STOP
            elseif type==24                     # PARAMETER_QUERY
                send_frame(sock,23,msg)         # answer with the server copy
            elseif type==28                     # OLPARSE
                send_frame(sock,28,"true")
            elseif type==23 || type==32         # PARAMETER / PARAMETER_UPDATE
                continue                        # define/update publication
            elseif type in (10,11,12,13)
                push!(commands,"msg$(type):"*msg)
            end
        end
        return commands
    end
    server=Sockets.listen(Sockets.localhost,0)
    _,port=Sockets.getsockname(server)
    done=Channel{Vector{String}}(1)
    listener=Threads.@spawn begin
        sock=Sockets.accept(server)
        put!(done,fixture(sock))
    end
    try
        c=api.onelab.client_connect("127.0.0.1",port;name="coverage client")
        api.onelab.client_warning(c,"watch out")
        values=api.onelab.client_define_string(c,"s/mode";values="check")
        @test values==["check"]
        @test api.onelab.client_preprocess(c,"pre","fixture.ol")==true
        api.onelab.client_disconnect(c)
        commands=take!(done)
        @test "msg11:watch out" in commands
    finally
        close(server)
        istaskfailed(listener) || wait(listener)
    end
end

# Meshing-constraint setters against Gmsh 4.15.2: the counts and spacings
# below were read from its Python wheel.
_constraint_nodes(dim,tag)=length(Tessella.API.mesh.get_nodes(dim,tag,true)[2])÷3
_constraint_xs(tag)=sort(Tessella.API.mesh.get_nodes(1,tag,true)[2][1:3:end])
function _constraint_spacing(tag)
    xs=_constraint_xs(tag)
    return [round(b-a;digits=4) for (a,b) in zip(xs,xs[2:end])]
end
function _constraint_square(lc)
    api=Tessella.API
    api.initialize()
    geo=api.model.geo
    for (i,(x,y)) in enumerate(((0,0),(1,0),(1,1),(0,1)))
        geo.add_point(x,y,0,lc,i)
    end
    for i in 1:4;geo.add_line(i,mod1(i+1,4),i);end
    geo.add_curve_loop([1,2,3,4],1);geo.add_plane_surface([1],1)
    geo.synchronize()
end
function _constraint_occ_line(length;size=0.0)
    api=Tessella.API
    api.initialize()
    occ=api.model.occ
    a=occ.add_point(0.0,0.0,0.0;meshSize=size)
    b=occ.add_point(length,0.0,0.0;meshSize=size)
    line=occ.add_line(a,b);occ.synchronize()
    return line
end
function _constraint_geo_file(source)
    Tessella.API.initialize()
    mktempdir() do dir
        path=joinpath(dir,"constraints.geo");write(path,source);Tessella.API.open(path)
    end
end

# Mesh-type and arrangement names match exactly: any other name selects
# Progression or Left, and fewer than two nodes mesh one segment.
let api=Tessella.API
    try
        for (kind,coef,expected) in (
                ("Progression",1.5,[0.0758,0.1137,0.1706,0.2559,0.3839]),
                ("Beta_Symmetrical",1.5,[0.0758,0.1137,0.1706,0.2559,0.3839]),
                ("Foo",1.5,[0.0758,0.1137,0.1706,0.2559,0.3839]),
                ("bump",0.2,[0.8003,0.1601,0.032,0.0064,0.0013]),
                ("Bump",0.2,[0.109,0.2339,0.3141,0.2339,0.109]))
            api.initialize()
            geo=api.model.geo
            geo.add_point(0,0,0,1,1);geo.add_point(1,0,0,1,2);geo.add_line(1,2,1)
            geo.synchronize()
            api.mesh.set_transfinite_curve(1,6,kind,coef)
            api.mesh.generate(1)
            @test _constraint_spacing(1)==expected
        end
        _constraint_square(0.1)
        api.mesh.set_transfinite_curve(1,1)
        api.mesh.generate(1)
        @test _constraint_nodes(1,1)==2
        triangles=Dict(map(("Left","Right","AlternateLeft","AlternateRight",
                            "Alternate","right","alternate","Foo")) do arrangement
            _constraint_square(1.0)
            for curve in 1:4;api.mesh.set_transfinite_curve(curve,3);end
            api.mesh.set_transfinite_surface(1,arrangement)
            api.mesh.generate(2)
            arrangement=>api.mesh.get_elements(2,1)[3]
        end)
        @test triangles["Alternate"]==triangles["AlternateRight"]
        @test triangles["Right"]!=triangles["Left"]
        for name in ("right","alternate","Foo")
            @test triangles[name]==triangles["Left"]
        end
    finally
        api.finalize()
    end
end

# Sizes at parametric points take the Curve's native parameter and prescribe
# a size, not a node: Gmsh meshes Curve 1 with 51 nodes in generate(2) as in
# generate(1); on an OCC Line of length 2, u=[0,1] sizes its left half (12
# nodes, 9 left of x=1) and u=2 is its far end (u=[0,2]: 15 nodes, 12 left).
let api=Tessella.API
    try
        _constraint_square(0.2)
        api.mesh.set_size_at_parametric_points(1,1,[0.5],[0.02])
        api.mesh.generate(2)
        @test _constraint_nodes(1,1)==51
        @test !isempty(api.mesh.get_elements(2,1)[2])
        for (us,expected) in (([0.0,1.0],(12,9)),([0.0,2.0],(15,12)))
            line=_constraint_occ_line(2.0)
            api.option("Mesh.MeshSizeMax",0.5)
            api.mesh.set_size_at_parametric_points(1,line,us,[0.02,0.5])
            api.mesh.generate(1)
            xs=_constraint_xs(line)
            @test (length(xs),count(<(1.0),xs))==expected
            api.option("Mesh.MeshSizeMax",1e22)
        end
    finally
        api.option("Mesh.MeshSizeMax",1e22)
        api.finalize()
    end
end

# removeConstraints is GEntity::resetMeshAttributes on each listed entity,
# once every entity is found. It keeps the size callback, parametric sizes,
# compounds and Degenerated Curves; OpenCASCADE Points lose their size (101 ->
# 6 nodes, 3 when one end is reset); built-in GEO extrusions and GEO-declared
# transfinite Curves survive, model-level transfinite laws do not.
let api=Tessella.API
    try
        line=_constraint_occ_line(1.0)
        api.mesh.set_size_callback((dim,tag,x,y,z,lc)->0.01)
        api.mesh.remove_constraints()
        api.mesh.generate(1)
        @test _constraint_nodes(1,line)==101
        api.mesh.remove_size_callback()
        line=_constraint_occ_line(1.0)
        api.mesh.set_size_at_parametric_points(1,line,[0.0,1.0],[0.01,0.01])
        api.mesh.remove_constraints([(1,line)])
        api.mesh.generate(1)
        @test _constraint_nodes(1,line)==101
        line=_constraint_occ_line(1.0)
        api.mesh.generate(1)
        unsized=_constraint_nodes(1,line)
        line=_constraint_occ_line(1.0;size=0.01)
        api.mesh.generate(1)
        @test _constraint_nodes(1,line)==101
        api.mesh.clear()
        api.mesh.remove_constraints()
        api.mesh.generate(1)
        @test _constraint_nodes(1,line)==unsized==6
        line=_constraint_occ_line(1.0;size=0.01)
        api.mesh.remove_constraints([(0,1)])
        api.mesh.generate(1)
        @test _constraint_nodes(1,line)==3
        counts=map((false,true)) do removed
            api.initialize()
            geo=api.model.geo
            geo.add_point(0,0,0,0.3,1);geo.add_point(1,0,0,0.3,2);geo.add_point(1.05,0,0,0.3,3)
            geo.add_line(1,2,1);geo.add_line(2,3,2);geo.synchronize()
            api.mesh.set_compound(1,[1,2])
            if removed
                api.mesh.remove_constraints()
                @test api.CURRENT[].meshing.compounds==[1=>[1,2]]
            end
            api.mesh.generate(1)
            length(api.mesh.get_nodes()[1])
        end
        @test counts[1]==counts[2]
        square="Point(1)={0,0,0,0.1};Point(2)={1,0,0,0.1};Point(3)={1,1,0,0.1};"*
            "Point(4)={0,1,0,0.1};Line(1)={1,2};Line(2)={2,3};Line(3)={3,4};Line(4)={4,1};\n"
        _constraint_geo_file(square*"Degenerated Curve{1};\n")
        api.mesh.remove_constraints()
        api.mesh.generate(1)
        @test _constraint_nodes(1,1)==2 && _constraint_nodes(1,2)==11
        @test isempty(api.mesh.get_elements(1,1)[1])
        _constraint_geo_file("Point(1)={0,0,0,0.5};Point(2)={1,0,0,0.5};Point(3)={1,1,0,0.5};"*
            "Point(4)={0,1,0,0.5};Line(1)={1,2};Line(2)={2,3};Line(3)={3,4};Line(4)={4,1};\n"*
            "Curve Loop(1)={1,2,3,4};Plane Surface(1)={1};\n"*
            "Extrude {0,0,1} { Surface{1}; Layers{3}; Recombine; }\n")
        api.mesh.remove_constraints()
        api.mesh.generate(3)
        types,cells,_=api.mesh.get_elements(3)
        @test types==[6] && length(only(cells))==42
        for declared in (true,false)
            _constraint_square(0.1)
            if declared
                api.model.geo.mesh.set_transfinite_curve(1,4);api.model.geo.synchronize()
            else
                api.mesh.set_transfinite_curve(1,4)
            end
            api.mesh.remove_constraints()
            api.mesh.generate(1)
            @test _constraint_nodes(1,1)==(declared ? 4 : 11)
        end
        # An unknown entity fails before any attribute is reset.
        _constraint_square(0.1)
        api.mesh.set_transfinite_curve(1,5)
        @test_throws ArgumentError api.mesh.remove_constraints([(1,1),(1,999)])
        api.mesh.generate(1)
        @test _constraint_nodes(1,1)==5
    finally
        api.finalize()
    end
end

# addElements: a Triangle is the wrong type of element for a Curve.
let api=Tessella.API
    try
        api.initialize()
        api.model.add_discrete_entity(1,1)
        api.mesh.add_nodes(1,1,[1,2,3],[0.0,0.0,0.0,1.0,0.0,0.0,0.0,1.0,0.0])
        @test_throws ArgumentError api.mesh.add_elements(1,1,[2],[[7]],[[1,2,3]])
        @test isempty(api.mesh.get_elements(1,1)[1])
        api.mesh.add_elements(1,1,[1],[[7]],[[1,2]])
        @test api.mesh.get_elements(1,1)[1]==[1]
    finally
        api.finalize()
    end
end
end
