# Element queries on meshes loaded from MSH files answer what Gmsh 4.15.2 answers.
# The test/fixtures/gmsh_4152_api_*.msh files were written by Gmsh 4.15.2 and
# every expected value below is what `gmsh` returned after reloading the file.
module GmshElementQueryParityChecks
using Test, Tessella
const A=Tessella.API
const DATA=joinpath(@__DIR__,"..","fixtures")

function load(name)
    A.finalize();A.initialize();A.option("General.Terminal",0)
    A.open(joinpath(DATA,"gmsh_4152_api_"*name*".msh"))
    return nothing
end
quality(tags,name)=A.mesh.get_element_qualities(tags,name)
sorted_by_tag(tags,nodes,width)=(perm=sortperm(tags);
    (Int.(tags[perm]),Int[nodes[width*(i-1)+k] for i in perm for k in 1:width]))

@testset "element qualities of every family" begin
    try
        load("square_o1")
        # eta: one minus the deviation of the smallest angle from 60 degrees
        # on a triangle, zero on a line or a point.
        @test quality([9,10],"eta")≈[0.75,0.75] rtol=1e-14
        @test quality(5:8,"eta")==zeros(4) && quality(1:4,"eta")==zeros(4)
        # A line has no gradient-error measure: Gmsh answers DBL_MAX.
        @test quality(5:8,"minSIGE")==fill(floatmax(Float64),4)
        # The MElement defaults of a point element.
        @test quality(1:4,"minSIGE")==fill(floatmax(Float64),4)
        @test quality(1:4,"angleShape")==ones(4)
        @test quality(1:4,"gamma")==zeros(4) && quality(1:4,"innerRadius")==zeros(4)
        @test quality(1:4,"outerRadius")==zeros(4)
        @test_throws ArgumentError quality(1:4,"minSJ")
        load("tets")
        @test quality(33:38,"eta")≈[0.8399473665965821,0.6872296635790217,
            0.7559526299369239,0.7559526299369239,0.6872296635790217,0.8399473665965821] rtol=1e-14
        # Tags in any order, repeated, and across element blocks (tetrahedra,
        # a triangle, a point).
        mixed_tags=[38,33,33,21,36,1,37]
        @test quality(mixed_tags,"volume")≈[1/6,1/6,1/6,0.5,1/6,1.0,1/6] rtol=1e-14
        @test quality(mixed_tags,"gamma")≈[0.7320508075688774,0.7320508075688774,
            0.7320508075688774,0.82842712474619,0.7174389352143008,0.0,0.6229863075268959] rtol=1e-13
        @test quality(mixed_tags,"eta")≈[0.8399473665965821,0.8399473665965821,
            0.8399473665965821,0.75,0.7559526299369239,0.0,0.6872296635790217] rtol=1e-14
        load("pyramid")
        @test quality([1],"eta")==[0.0]
        load("prism")
        @test quality([21],"eta")==[0.0]
        # _computeIGE has its own prism formula.
        @test quality([21],"minSIGE")≈[0.9754431360377266] rtol=1e-13
    finally
        A.finalize()
    end
end

@testset "element qualities above order two and on curved elements" begin
    try
        load("square_o3")
        # Cubic triangles take the Jacobian-based paths and keep the radii of
        # their primary vertices.
        @test quality([9,10],"minSICN")≈[0.8660254037844383,0.8660254037844335] rtol=1e-12
        @test quality([9,10],"minSIGE")≈[0.9292312334115675,0.9292312334115649] rtol=1e-12
        @test quality([9,10],"minSJ")≈[0.9999999999999949,0.9999999999999731] rtol=1e-12
        @test quality([9,10],"volume")≈[0.5,0.5] rtol=1e-13
        @test quality([9,10],"eta")≈[0.75,0.75] rtol=1e-14
        @test quality([9,10],"angleShape")≈fill(0.0029285737614364003,2) rtol=1e-9
        @test quality([9,10],"innerRadius")≈fill(0.29289321881345237,2) rtol=1e-14
        @test quality([9,10],"outerRadius")≈fill(0.7071067811865478,2) rtol=1e-14
        # Cubic lines: the chord measures and the 1-D defaults.
        @test quality(5:8,"minSJ")≈ones(4) rtol=1e-14
        @test quality(5:8,"volume")≈ones(4) rtol=1e-15
        @test quality(5:8,"innerRadius")≈fill(0.5,4) rtol=1e-15
        @test quality(5:8,"minSICN")==zeros(4) && quality(5:8,"angleShape")==ones(4)
        @test quality(5:8,"minSIGE")==fill(floatmax(Float64),4)
        load("disk_o2")
        # A 9-node quadrangle bent onto the unit circle: the angle measure
        # samples its own Jacobian, not the square of its corners.
        @test quality([6],"angleShape")≈[0.0038839754673125285] rtol=1e-9
        @test quality([6],"eta")==[1.0]
        @test quality([6],"minSJ")≈[0.31370849898475905] rtol=1e-12
        @test quality([6],"minSICN")≈[0.18603456092608572] rtol=1e-12
        @test quality(2:5,"minSJ")≈ones(4) rtol=1e-14
        @test quality(2:5,"volume")≈fill(1.4142135623730951,4) rtol=1e-15
        @test quality(2:5,"eta")==zeros(4)
    finally
        A.finalize()
    end
end

@testset "orientation queries rank the vertices of any family" begin
    try
        load("pyramid")
        @test A.mesh.get_number_of_orientations(7,"H1Legendre1")==120
        @test A.mesh.get_basis_functions_orientation(7,"H1Legendre1")==[32]
        @test A.mesh.get_basis_functions_orientation(7,"Lagrange")==[0]
        @test A.mesh.get_basis_functions_orientation_for_element(1,"HcurlLegendre1")==32
        load("square_o1")
        @test A.mesh.get_number_of_orientations(15,"H1Legendre2")==1
        @test A.mesh.get_basis_functions_orientation(15,"HcurlLegendre1")==zeros(4)
        # HierarchicalBasisH1Point reports (1, 0, 0) as its gradient.
        components,values,orientations=A.mesh.get_basis_functions(15,[0.,0.,0.],"GradH1Legendre2")
        @test components==3 && values==[1.0,0.0,0.0] && orientations==1
        # An unknown family name answers 0; "Quadrangle" is the family.
        @test A.mesh.get_element_type("Quadrilateral",1)==0
        @test A.mesh.get_element_type("Quadrangle",1)==3
    finally
        A.finalize()
    end
end

@testset "edges and faces of every order, in Gmsh's numbering" begin
    try
        load("square_o3")
        # Hierarchical keys on cubic triangles number the edges and faces of
        # the primary vertices.
        types,keys,_=A.mesh.get_keys(21,"H1Legendre3",-1,false)
        @test types==[0,0,0,1,2,1,2,1,2,3,0,0,0,1,2,1,2,1,2,3]
        @test keys==[1,2,4,1,1,2,2,3,3,1,4,2,3,2,2,4,4,5,5,2]
        @test sorted_by_tag(A.mesh.get_all_edges()...,2)==(collect(1:5),[1,2,2,4,4,1,2,3,3,4])
        @test sorted_by_tag(A.mesh.get_all_faces(3)...,3)==([1,2],[1,2,4,4,2,3])
        A.mesh.create_edges()
        @test sorted_by_tag(A.mesh.get_all_edges()...,2)==(collect(1:5),[1,2,2,4,4,1,2,3,3,4])
        load("cube_o2")
        # A 20-node hexahedron; faces registered by the key query keep the
        # vertex order of MElement::getFaceSolin.
        types,keys,_=A.mesh.get_keys(17,"H1Legendre2",-1,false)
        @test keys==[3,1,2,4,7,5,6,8,1,2,3,4,5,6,7,8,9,10,11,12,1,2,3,4,5,6,27]
        @test sorted_by_tag(A.mesh.get_all_faces(4)...,4)==(collect(1:6),
            [3,1,4,2,3,1,7,5,3,4,7,8,1,2,5,6,4,2,8,6,7,5,8,6])
        @test sorted_by_tag(A.mesh.get_all_edges()...,2)==(collect(1:12),
            [3,1,3,4,3,7,1,2,1,5,2,4,2,6,4,8,7,5,7,8,5,6,6,8])
        load("tets")
        A.mesh.get_keys(4,"H1Legendre3",-1,false)
        faces=sorted_by_tag(A.mesh.get_all_faces(3)...,3)
        @test faces[1]==1:18 && faces[2][1:12]==[1,2,4,1,2,6,1,4,6,2,4,6]
        load("prism")
        # At order two a prism owns functions on its quadrangles only: the
        # triangles are not registered.
        types,keys,_=A.mesh.get_keys(6,"H1Legendre2",-1,false)
        @test keys==[1,2,3,4,5,6,1,2,3,4,5,6,7,8,9,1,2,3]
        @test sorted_by_tag(A.mesh.get_all_faces(4)...,4)==([1,2,3],[1,2,4,5,1,3,4,6,2,3,5,6])
        @test isempty(A.mesh.get_all_faces(3)[1])
        load("disk_o2")
        # createEdges walks the entities by dimension: the curve's lines first.
        A.mesh.create_edges()
        @test sorted_by_tag(A.mesh.get_all_edges()...,2)==([1,2,3,4],[1,2,2,3,3,4,4,1])
    finally
        A.finalize()
    end
end

# A generated mesh leaves a record on every entity that mirrors the entity's
# cached nodes and elements. getNode, getElement and the tag maxima answer a
# caller-owned record entry first and a published tag from the cache; they
# must not scan the mirrors (together the whole mesh) on every call: a 4x4
# grid has 81 such records, and the scans cost about 5 KiB per call there.
@testset "single-tag lookups beside mirrored records" begin
    try
        A.finalize();A.initialize();A.option("General.Terminal",0)
        geo=A.model.geo;n=4
        P=Dict((i,j)=>geo.add_point(i,j,0,0.5) for i in 0:n for j in 0:n)
        H=Dict((i,j)=>geo.add_line(P[(i,j)],P[(i+1,j)]) for i in 0:n-1 for j in 0:n)
        V=Dict((i,j)=>geo.add_line(P[(i,j)],P[(i,j+1)]) for i in 0:n for j in 0:n-1)
        for i in 0:n-1,j in 0:n-1
            geo.add_plane_surface([geo.add_curve_loop([H[(i,j)],V[(i+1,j)],-H[(i,j+1)],-V[(i,j)]])])
        end
        geo.synchronize()
        A.mesh.generate(2)
        tags,coordinates,_=A.mesh.get_nodes()
        types,element_tags,element_nodes=A.mesh.get_elements()
        all_elements=reduce(vcat,element_tags)
        max_node=A.mesh.get_max_node_tag();max_element=A.mesh.get_max_element_tag()
        # The element maximum is a high-water mark: generation retires
        # intermediate tags (Gmsh 4.15.2 reports 642 for these 329 elements).
        @test max_node==maximum(tags) && max_element>=maximum(all_elements)
        @test all(A.mesh.get_node(tag)[1]==coordinates[3i-2:3i] for (i,tag) in enumerate(tags))
        for (type,block,nodes) in zip(types,element_tags,element_nodes)
            width=length(nodes)÷length(block)
            @test all(A.mesh.get_element(tag)[1:2]==(type,nodes[width*(i-1)+1:width*i])
                      for (i,tag) in enumerate(block))
        end
        node=tags[end];element=all_elements[end]
        A.mesh.get_node(node);A.mesh.get_element(element)
        @test (@allocated A.mesh.get_node(node))<=2048
        @test (@allocated A.mesh.get_element(element))<=2048
        @test (@allocated A.mesh.get_max_node_tag())<=2048
        @test (@allocated A.mesh.get_max_element_tag())<=2048
        # Sparse caller tags on a discrete entity, and a caller node added to
        # a generated surface whose record mirrors the cache.
        A.model.add_discrete_entity(2,50)
        A.mesh.add_nodes(2,50,[max_node+10,max_node+20,max_node+30],[5.0,0,0,6,0,0,5,1,0])
        A.mesh.add_elements_by_type(50,2,[max_element+100],[max_node+10,max_node+20,max_node+30])
        A.mesh.add_nodes(2,1,[max_node+40],[0.5,0.5,0.0])
        @test A.mesh.get_node(max_node+20)==([6.0,0,0],Float64[],2,50)
        @test A.mesh.get_node(max_node+40)==([0.5,0.5,0.0],Float64[],2,1)
        @test A.mesh.get_element(max_element+100)==
            (Int32(2),UInt64[max_node+10,max_node+20,max_node+30],2,50)
        @test A.mesh.get_max_node_tag()==max_node+40
        @test A.mesh.get_max_element_tag()==max_element+100
        @test A.mesh.get_node(tags[1])[1]==coordinates[1:3]
    finally
        A.finalize()
    end
end

function grid_squares!(n,h)
    geo=A.model.geo
    P=Dict((i,j)=>geo.add_point(i,j,0,h) for i in 0:n for j in 0:n)
    H=Dict((i,j)=>geo.add_line(P[(i,j)],P[(i+1,j)]) for i in 0:n-1 for j in 0:n)
    V=Dict((i,j)=>geo.add_line(P[(i,j)],P[(i,j+1)]) for i in 0:n for j in 0:n-1)
    for i in 0:n-1,j in 0:n-1
        geo.add_plane_surface([geo.add_curve_loop([H[(i,j)],V[(i+1,j)],-H[(i,j+1)],-V[(i,j)]])])
    end
    geo.synchronize()
    return nothing
end

# Queries over a dimension, a boundary closure or the whole model answer what
# the per-entity queries answer, concatenated in entity order, and visit each
# entity's nodes and cells once: they read node and cell owners in one pass
# instead of scanning all of them per entity (cost: nodes times entities), and
# compute the parameters of a surface's boundary nodes in one call.
@testset "bulk node and element queries visit each entity once" begin
    try
        A.finalize();A.initialize();A.option("General.Terminal",0)
        grid_squares!(3,0.4)
        A.mesh.generate(2)
        flat(results)=(reduce(vcat,first.(results)),reduce(vcat,getindex.(results,2)),
                       reduce(vcat,last.(results)))
        for dim in 0:2,boundary in (false,true),parametric in (false,true)
            entities=A.model.get_entities(dim)
            @test A.mesh.get_nodes(dim,-1,boundary,parametric)==
                flat([A.mesh.get_nodes(dim,tag,boundary,parametric) for (_,tag) in entities])
        end
        nodes,coordinates,_=flat([A.mesh.get_nodes(dim,tag,true,false)
                                  for (dim,tag) in A.model.get_entities()])
        @test A.mesh.get_nodes(-1,-1,true,false)[1:2]==(nodes,coordinates)
        for dim in 1:2
            expected=Dict{Int32,Tuple{Vector{UInt64},Vector{UInt64}}}()
            for (_,tag) in A.model.get_entities(dim)
                for (type,cells,cell_nodes) in zip(A.mesh.get_elements(dim,tag)...)
                    bucket=get!(()->(UInt64[],UInt64[]),expected,type)
                    append!(bucket[1],cells);append!(bucket[2],cell_nodes)
                end
            end
            types=sort!(collect(keys(expected)))
            @test A.mesh.get_elements(dim,-1)==
                (types,[expected[t][1] for t in types],[expected[t][2] for t in types])
        end
        node_tags,_,parameters=A.mesh.get_nodes_by_element_type(2)
        stored=Float64[]
        for tag in node_tags
            _,values,owner,_=A.mesh.get_node(tag)
            owner in (1,2) && append!(stored,values[1:min(owner,length(values))])
        end
        @test parameters==stored
        # A point added after generation also belongs to each incident
        # curve and surface closure. The cached rows alone would omit it.
        extra=A.mesh.get_max_node_tag()+1
        A.mesh.add_nodes(0,1,[extra],A.model.get_value(0,1,Float64[]))
        expected=flat([A.mesh.get_nodes(dim,tag,true,false)
                       for (dim,tag) in A.model.get_entities()])
        @test count(==(extra),expected[1])>1
        @test A.mesh.get_nodes(-1,-1,true)==expected
        # 144 surfaces, 312 curves, ~18k nodes. Before the one-pass
        # owners these took 19x (Curves) and 220x (every closure) a
        # getNodes() call, and getNodes(2,-1,true) allocated 45x its
        # output (a parametrization setup per boundary node).
        A.finalize();A.initialize();A.option("General.Terminal",0)
        grid_squares!(12,0.1)
        A.mesh.generate(2)
        fastest(f)=(f();minimum(@elapsed(f()) for _ in 1:5))
        reference=fastest(()->A.mesh.get_nodes())
        @test fastest(()->A.mesh.get_nodes(1,-1))<=8reference
        @test fastest(()->A.mesh.get_nodes(-1,-1,true,false))<=60reference
        payload(result)=sum(sizeof,result)
        # Rebuilding the payload for every incident entity used over eight
        # times the returned bytes, including duplicate boundary nodes.
        every=A.mesh.get_nodes(-1,-1,true,false)
        @test (@allocated A.mesh.get_nodes(-1,-1,true,false))<=4payload(every)
        # Ordered owners can be copied straight into the output arrays.
        # A per-entity gather used to allocate 22 times the curve payload.
        for dim in (1,2)
            owned=A.mesh.get_nodes(dim,-1)
            @test (@allocated A.mesh.get_nodes(dim,-1))<=3payload(owned)+16384
        end
        closure=A.mesh.get_nodes(2,-1,true)
        @test (@allocated A.mesh.get_nodes(2,-1,true))<=20payload(closure)
        by_type=A.mesh.get_nodes_by_element_type(2)
        @test (@allocated A.mesh.get_nodes_by_element_type(2))<=3payload(by_type)
        # One entity's closure reads only its own rows: an index of every
        # node (12 bytes a node) per call made a loop over the 840 curves
        # of a 20x20 grid allocate 2 GiB.
        for (dim,tag) in ((1,5),(2,7))
            single=A.mesh.get_nodes(dim,tag,true)
            @test (@allocated A.mesh.get_nodes(dim,tag,true))<=16payload(single)+16384
        end
        # Single-element queries look for a caller-owned point record by
        # the tag, not by listing all 625 mirrored records (~45 KiB).
        element=Int(A.mesh.get_elements_by_type(2)[1][end])
        queries=(()->A.mesh.get_jacobian(element,[0.2,0.2,0.0]),
                 ()->A.mesh.get_local_coordinates_in_element(element,6.5,6.5,0.0),
                 ()->A.mesh.get_keys_for_element(element,"Lagrange"),
                 ()->A.mesh.get_basis_functions_orientation_for_element(element,"H1Legendre1"))
        for query in queries
            query()
            @test (@allocated query())<=16384
        end
    finally
        A.finalize()
    end
end

end # module
