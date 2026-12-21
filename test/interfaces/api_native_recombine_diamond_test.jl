module APINativeRecombineDiamondTests
using Test, Tessella, Serialization, SHA
const A=Tessella.API
call(f,args...;kwargs...)=Base.invokelatest(f,args...;kwargs...)
fingerprint(value)=begin stream=IOBuffer();serialize(stream,value);sha256(take!(stream));end
const OUTER=[(-1.,0.,0.),(-.7,-.7,0.),(0.,-1.,0.),(.7,-.7,0.),
             (1.,0.,0.),(.7,.7,0.),(0.,1.,0.),(-.7,.7,0.)]
const INNER=[(-.3,0.,0.),(0.,-.3,0.),(.3,0.,0.),(0.,.3,0.)]
const CELLS=[9 9 10 10 11 12 12; 10 1 2 4 5 6 8; 11 2 3 5 6 7 1; 12 10 4 11 12 8 9]

function setup(;inner=INNER,rotation=0,parameters=false,topology=5,offset=0.)
    call(A.initialize)
    call(A.option,"General.Terminal",0)
    call(A.option,"Mesh.Renumber",0)
    call(A.option,"Mesh.Smoothing",0)
    call(A.option,"Mesh.RecombineOptimizeTopology",topology)
    points=[(point[1]+offset,point[2]+offset,point[3]) for point in vcat(OUTER,inner)]
    for i in 1:8;call(A.model.add_point,points[i]...;tag=i);end
    for i in 1:8;call(A.model.add_line,i,mod1(i+1,8);tag=i);end
    call(A.model.add_curve_loop,collect(1:8);tag=1)
    call(A.model.add_plane_surface,[1];tag=1)
    for i in 1:8;call(A.mesh.add_nodes,0,i,[i],collect(points[i]));end
    xyz=collect(Iterators.flatten(points[9:12]))
    uv=parameters ? call(A.model.get_parametrization,2,1,xyz) : Float64[]
    call(A.mesh.add_nodes,2,1,[9,10,11,12],xyz,uv)
    cells=copy(CELLS);cells[:,1]=circshift(cells[:,1],rotation)
    call(A.mesh.add_elements_by_type,1,3,collect(1:7),vec(cells))
    return cells
end

# Independently captured with the public Gmsh 4.15.2 API, Renumber=0,
# Smoothing=0, RecombineOptimizeTopology=5. No external runtime is needed.
@testset "Native Plane diamond contraction and original cell identities" begin
    for rotation in (0,2),parameters in (false,true),offset in (0.,1e9)
        setup(;rotation,parameters,offset)
        try
            keep,drop=rotation==0 ? (9,11) : (11,9)
            before=[call(A.mesh.get_node,i) for i in 1:12]
            held=(A.CURRENT[],A.LAST_MESH[]);digest=fingerprint(held)
            call(A.mesh.recombine)
            @test fingerprint(held)==digest
            types,tags,nodes=call(A.mesh.get_elements,2,1)
            expected=copy(CELLS[:,2:end]);expected[expected.==drop].=keep
            @test types==[3]
            @test only(tags)==UInt64.(2:7)
            @test only(nodes)==UInt64.(vec(expected))
            @test sort(first(call(A.mesh.get_nodes)))==UInt64[i for i in 1:12 if i!=drop]
            @test call(A.mesh.get_node,keep)[1]==[offset,offset,0.]
            @test_throws ArgumentError call(A.mesh.get_node,drop)
            @test [call(A.mesh.get_node,i) for i in 1:8]==before[1:8]
            @test call(A.mesh.get_node,10)==before[10]
            @test call(A.mesh.get_node,12)==before[12]
            uv=call(A.mesh.get_node,keep)[2]
            if parameters
                @test uv==call(A.model.get_parametrization,2,1,[offset,offset,0.])
            else
                @test isempty(uv)
            end
            @test call(A.mesh.get_max_node_tag)==12
            @test call(A.mesh.get_max_element_tag)==7
            snapshot=(call(A.mesh.get_elements,2,1),call(A.mesh.get_nodes))
            call(A.mesh.recombine)
            @test (call(A.mesh.get_elements,2,1),call(A.mesh.get_nodes))==snapshot
        finally
            call(A.finalize)
        end
    end
end

@testset "A nonconvex trial and disabled topology preserve the input" begin
    rejected=[(-.68,-.14,0.),(-.21,-.56,0.),(.57,-.12,0.),(-.26,.08,0.)]
    for (inner,topology) in ((rejected,5),(INNER,0))
        setup(;inner,topology,parameters=true)
        try
            before=(call(A.mesh.get_elements,2,1),call(A.mesh.get_nodes),
                [call(A.mesh.get_node,i) for i in 1:12])
            call(A.mesh.recombine)
            @test (call(A.mesh.get_elements,2,1),call(A.mesh.get_nodes),
                [call(A.mesh.get_node,i) for i in 1:12])==before
        finally
            call(A.finalize)
        end
    end
end

@testset "Four degree-three corners do not form a contractible diamond" begin
    call(A.initialize)
    try
        call(A.option,"General.Terminal",0);call(A.option,"Mesh.Renumber",0)
        call(A.option,"Mesh.Smoothing",0)
        points=[(-1.,0.,0.),(0.,-1.,0.),(1.,0.,0.),(0.,1.,0.),INNER...]
        for i in 1:4;call(A.model.add_point,points[i]...;tag=i);end
        for i in 1:4;call(A.model.add_line,i,mod1(i+1,4);tag=i);end
        call(A.model.add_curve_loop,[1,2,3,4];tag=1)
        call(A.model.add_plane_surface,[1];tag=1)
        for i in 1:4;call(A.mesh.add_nodes,0,i,[i],collect(points[i]));end
        call(A.mesh.add_nodes,2,1,[5,6,7,8],collect(Iterators.flatten(INNER)))
        cells=[5,6,7,8,5,1,2,6,5,8,4,1,7,6,2,3,7,3,4,8]
        call(A.mesh.add_elements_by_type,1,3,collect(1:5),cells)
        before=(call(A.mesh.get_elements,2,1),call(A.mesh.get_nodes))
        call(A.mesh.recombine)
        @test (call(A.mesh.get_elements,2,1),call(A.mesh.get_nodes))==before
    finally
        call(A.finalize)
    end
end

@testset "Newly recombined triangle pair participates in diamond contraction" begin
    setup()
    try
        call(A.mesh.remove_elements,2,1,[1])
        call(A.mesh.add_elements_by_type,1,2,[1,8],[9,10,11,9,11,12])
        call(A.mesh.recombine)
        types,tags,nodes=call(A.mesh.get_elements,2,1)
        expected=copy(CELLS[:,2:end]);expected[expected.==9].=11
        @test types==[3]
        @test only(tags)==UInt64.(2:7)
        @test only(nodes)==UInt64.(vec(expected))
        @test sort(first(call(A.mesh.get_nodes)))==UInt64[i for i in 1:12 if i!=9]
        @test call(A.mesh.get_node,11)[1]==[0.,0.,0.]
        @test call(A.mesh.get_max_element_tag)==10
    finally
        call(A.finalize)
    end
end

@testset "Topology-only diamonds retain active boundary-layer field contexts" begin
    for parameters in (false,true)
        setup(;parameters)
        try
            field=call(A.mesh.field.add,"BoundaryLayer")
            call(A.mesh.field.set_as_boundary_layer,field)
            call(A.mesh.recombine)
            types,tags,nodes=call(A.mesh.get_elements,2,1)
            expected=copy(CELLS[:,2:end]);expected[expected.==11].=9
            @test types==[3]
            @test only(tags)==UInt64.(2:7)
            @test only(nodes)==UInt64.(vec(expected))
            @test call(A.mesh.get_node,9)[1]==[0.,0.,0.]
        finally
            call(A.finalize)
        end
    end
end
# Simple and blossom recombination delete and relocate rows, but the producer
# kept the pre-recombination world rows: a periodic master's constructor was
# built from them and generate(2) threw "Surface constructor row loses its
# actual node binding". Gmsh 4.15.2 meshes both squares with 45 quadrangles
# and 34 interior nodes each, and 58 periodic node pairs.
@testset "recombined periodic master keeps its recombined rows" begin
    path=joinpath(mktempdir(),"periodic_recombine.geo")
    write(path,"""
        lc=0.2;
        Point(1)={0,0,0,lc}; Point(2)={1,0,0,lc}; Point(3)={1,1,0,lc}; Point(4)={0,1,0,lc};
        Point(5)={0,0,1,lc}; Point(6)={1,0,1,lc}; Point(7)={1,1,1,lc}; Point(8)={0,1,1,lc};
        Line(1)={1,2}; Line(2)={2,3}; Line(3)={3,4}; Line(4)={4,1};
        Line(5)={5,6}; Line(6)={6,7}; Line(7)={7,8}; Line(8)={8,5};
        Curve Loop(1)={1,2,3,4}; Plane Surface(1)={1};
        Curve Loop(2)={5,6,7,8}; Plane Surface(2)={2};
        Periodic Surface{2} = {1} Translate{0,0,1};
        Recombine Surface{1,2};
        """)
    call(A.initialize)
    try
        call(A.option,"General.Terminal",0)
        call(A.open,path)
        call(A.mesh.generate,2)
        for surface in (1,2)
            types,tags,_=call(A.mesh.get_elements,2,surface)
            @test types==[3] && length(only(tags))==45
            nodes,_,_=call(A.mesh.get_nodes,2,surface)
            @test length(nodes)==34
        end
        master,slaves,masters,_=call(A.mesh.get_periodic_nodes,2,2)
        @test master==1 && length(slaves)==length(masters)==58
    finally
        call(A.finalize)
    end
end

# A rejected diamond collapse restores both MVertex positions but leaves the
# second endpoint's v in the first one's parameter (meshGFaceOptimize.cpp).
# With no relocation after it (Mesh.Smoothing=0) Gmsh 4.15.2 keeps the node's
# xyz and only its parameter moves: OCC rectangle 3 x 1, MeshSizeMax 0.2,
# RecombineAll, nodes 74 and 77 (103 quads, 82 face nodes). Tessella lifted
# the moved parameter instead and published (1.587458,0.499349,0) for node 74.
@testset "rejected diamond collapse keeps the node where Gmsh keeps it" begin
    call(A.initialize)
    try
        call(A.option,"General.Terminal",0)
        call(A.model.occ.add_rectangle,0,0,0,3,1);call(A.model.occ.synchronize)
        call(A.option,"Mesh.MeshSizeMax",0.2);call(A.option,"Mesh.Smoothing",0)
        call(A.option,"Mesh.RecombineAll",1)
        call(A.mesh.generate,2)
        types,tags,_=call(A.mesh.get_elements,2,1)
        @test types==[3] && length(only(tags))==103
        nodes,_,_=call(A.mesh.get_nodes,2,1)
        @test length(nodes)==82
        for (uid,xyz,uv) in ((74,(1.5874579933433812,0.5003829086102161),
                              (0.08745799334338114,-0.000651185327561964)),
                             (77,(1.774924989675744,0.4976253247761414),
                              (0.2749249896757441,-0.0003064873483026413)))
            position,parameter,_,_=call(A.mesh.get_node,uid)
            @test isapprox(position[1],xyz[1];atol=1e-12) &&
                  isapprox(position[2],xyz[2];atol=1e-12) && position[3]==0
            @test isapprox(parameter[1],uv[1];atol=1e-12) &&
                  isapprox(parameter[2],uv[2];atol=1e-12)
        end
    finally
        call(A.finalize)
    end
end

# meshGenerator's recovered MTriangles wind clockwise in UV and are the cells
# `recombineIntoQuads` pairs, while the initial-only constructor stores its
# PolyMesh cells counterclockwise: pairing those formed the right quad with
# another first corner and split the rejected pairs into rotated triangles.
# Gmsh 4.15.2 on this file (exact cells):
@testset "Mesh.Algorithm=3 simple recombination pairs meshGenerator's cells" begin
    path=joinpath(mktempdir(),"alg3_square.geo")
    write(path,"""
        Point(1)={0,0,0,0.3}; Point(2)={1,0,0,0.3}; Point(3)={1,1,0,0.3}; Point(4)={0,1,0,0.3};
        Line(1)={1,2}; Line(2)={2,3}; Line(3)={3,4}; Line(4)={4,1};
        Curve Loop(1)={1,2,3,4}; Plane Surface(1)={1};
        Transfinite Curve{1,2,3,4}=4;
        Recombine Surface{1};
        Mesh.Algorithm=3; Mesh.RecombinationAlgorithm=0;
        """)
    call(A.initialize)
    try
        call(A.option,"General.Terminal",0)
        call(A.open,path)
        call(A.mesh.generate,2)
        _,triangles=call(A.mesh.get_elements_by_type,2,1)
        _,quads=call(A.mesh.get_elements_by_type,3,1)
        @test Int.(triangles)==[5,6,12, 12,1,5, 7,8,6, 6,2,7, 9,10,8, 8,3,9,
                                10,4,11, 11,12,10]
        @test Int.(quads)==[10,12,6,8]
    finally
        call(A.finalize)
    end
end
# Upstream `_tryToCollapseThatVertex` contracts a diamond only when the worst
# eta of the neighbouring quadrangles improves. Gmsh 4.15.2 on the inner
# diamond (-a,0),(0,-b),(a,0),(0,b) with parameters: these thin diamonds
# keep all seven quadrangles, which the convexity rule alone contracted.
@testset "A diamond contraction must raise the worst neighbour quality" begin
    for (a,b,collapsed) in ((.05,.3,false),(.1,.2,false),(.1,.3,false),(.2,.5,false),
                            (.1,.1,true),(.2,.4,true),(.3,.6,true))
        setup(;inner=[(-a,0.,0.),(0.,-b,0.),(a,0.,0.),(0.,b,0.)],parameters=true)
        try
            call(A.mesh.recombine)
            types,tags,_=call(A.mesh.get_elements,2,1)
            nodes,_,_=call(A.mesh.get_nodes)
            @test types==[3] && length(only(tags))==(collapsed ? 6 : 7)
            @test (UInt64(11) in nodes)==!collapsed
        finally
            call(A.finalize)
        end
    end
end

# The triangles beside existing quadrangles meet only at the face node 5.
# Gmsh 4.15.2 recombines them into four quadrangles under both algorithms;
# the vertex-link audit of the triangle subset refused the call.
@testset "recombine pairs a triangle subset pinched at a vertex" begin
    for algorithm in (0,1)
        call(A.initialize)
        try
            call(A.option,"General.Terminal",0)
            call(A.option,"Mesh.Renumber",0)
            call(A.model.add,"p")
            P=Dict(1=>(0,0),2=>(1,0),3=>(2,0),4=>(0,1),5=>(1,1),6=>(2,1),7=>(0,2),8=>(1,2),9=>(2,2))
            for (t,k) in ((1,1),(2,3),(3,9),(4,7));call(A.model.geo.add_point,P[k]...,0,1;tag=t);end
            for (t,(a,b)) in enumerate(((1,2),(2,3),(3,4),(4,1)));call(A.model.geo.add_line,a,b;tag=t);end
            call(A.model.geo.add_curve_loop,[1,2,3,4];tag=1)
            call(A.model.geo.add_plane_surface,[1];tag=1)
            call(A.model.geo.synchronize)
            for (node,point) in ((1,1),(3,2),(9,3),(7,4))
                call(A.mesh.add_nodes,0,point,[node],[P[node]...,0.0])
            end
            for (node,curve) in ((2,1),(6,2),(8,3),(4,4))
                call(A.mesh.add_nodes,1,curve,[node],[P[node]...,0.0],[0.5])
            end
            call(A.mesh.add_nodes,2,1,[5],[P[5]...,0.0])
            call(A.mesh.add_elements_by_type,1,3,[1,2],[1,2,5,4,5,6,9,8])
            call(A.mesh.add_elements_by_type,1,2,[3,4,5,6],[2,3,6,2,6,5,4,5,8,4,8,7])
            call(A.option,"Mesh.RecombinationAlgorithm",algorithm)
            call(A.mesh.recombine)
            types,tags,_=call(A.mesh.get_elements,2,1)
            @test Int.(types)==[3] && length.(tags)==[4]
        finally
            call(A.finalize)
        end
    end
end
end
