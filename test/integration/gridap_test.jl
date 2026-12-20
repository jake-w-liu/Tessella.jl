module GridapIntegrationTests
using Test, Tessella, Gridap, Libdl
import Gridap.Geometry as G

@testset "Direct Gridap conversion for electromagnetic meshes" begin
    # A quadratic right tetrahedron in Gmsh local numbering. Reorder the
    # global node IDs so sorting the corner vertices moves all six edges.
    coordinates = lagrange_nodes(11)
    remap = [4,1,2,3,10,5,6,7,8,9]
    coordinates[3,5] = -0.05
    cells = ElementBlock[
        ElementBlock(11,reshape(remap,10,1),[40]),
        ElementBlock(2,reshape(remap[[1,2,3]],3,1),[30]),
        ElementBlock(1,reshape(remap[[1,2]],2,1),[20]),
        ElementBlock(15,reshape([remap[1]],1,1),[20])]
    names = Dict((0,20)=>"feed", (1,20)=>"port", (2,30)=>"wall", (3,40)=>"air")
    mesh = MixedMesh(coordinates[:,invperm(remap)],cells;physical_names=names)
    model = gridap_model(mesh)
    labels = G.get_face_labeling(model)
    for ((dim,_),name) in names
        @test count(G.get_face_mask(labels,name,dim)) == 1
    end
    @test collect(G.get_cell_node_ids(G.get_grid(model))[1][1:4]) == 1:4
    for order in (0,1)
        space = TestFESpace(model,ReferenceFE(nedelec,Float64,order);conformity=:Hcurl)
        @test num_free_dofs(space) == (order == 0 ? 6 : 20)
    end
    measure = Measure(Triangulation(model),5)
    # z = t - 0.2 * r * (1-r-s-t), det(J) = 1 + 0.2r
    @test sum(integrate(1.,measure)) ≈ 1.05/6
    mktempdir() do dir
        for binary in (false,true)
            path = joinpath(dir,"curved.msh")
            write_mixed_msh(path,mesh;version=2.2,binary)
            restored = gridap_model(path)
            @test G.get_face_labeling(restored).tag_to_name == labels.tag_to_name
            @test sum(integrate(1.,Measure(Triangulation(restored),5))) ≈ 1.05/6
        end
    end
    coords = lagrange_nodes(4)
    reversed = Mesh(coords;tets=reshape([1,3,2,4],4,1))
    @test_throws ArgumentError gridap_model(reversed)
    @test !any(path -> occursin("gmsh",lowercase(basename(path))), Libdl.dllist())
end

@testset "Multiple physical groups share a cell" begin
    tri = ElementBlock(2,Int32[1 2; 2 3; 3 1],Int32[21,22])
    mesh = MixedMesh(lagrange_nodes(2),[tri];
        physical_names=Dict((2,21)=>"ground",(2,22)=>"outer"))
    model = gridap_model(mesh)
    labels = G.get_face_labeling(model)
    @test G.num_cells(model) == 1
    @test G.get_face_mask(labels,"ground",2) == G.get_face_mask(labels,"outer",2) == [true]
end

@testset "Overlapping wall groups preserve shared PEC edges" begin
    # The two triangular contacts have a common group and distinct local
    # groups. Only the common group owns the edge between the contacts.
    x = Float64[0 1 0 0 1; 0 0 1 0 1; 0 0 0 1 0]
    tets = ElementBlock(4,[1 2; 2 5; 3 3; 4 4],[3,3])
    facets = [1 2 1 2; 2 5 2 5; 3 3 3 3]
    names = Dict((2,1)=>"wall",(2,2)=>"left",(2,3)=>"right",(3,3)=>"air")
    for n in 2:4
        faces = ElementBlock(2,facets[:,1:n],[1,1,2,3][1:n])
        model = gridap_model(MixedMesh(x,[tets,faces];physical_names=names))
        labels = G.get_face_labeling(model)
        @test [count(G.get_face_mask(labels,"wall",d)) for d in 0:2] == [4,5,2]
        space = TestFESpace(model,ReferenceFE(nedelec,Float64,0);
            conformity=:Hcurl,dirichlet_tags="wall")
        @test num_free_dofs(space) == 4
        n >= 3 && @test count(G.get_face_mask(labels,"left",1)) == 2
        n == 4 && @test count(G.get_face_mask(labels,"right",1)) == 2
    end
    # The common edge still belongs to the conducting wall when each
    # patch has its own physical number but both carry the same name.
    patches = ElementBlock(2,facets[:,1:2],[2,3])
    model = gridap_model(MixedMesh(x,[tets,patches];physical_names=
        Dict((2,2)=>"wall",(2,3)=>"wall",(3,3)=>"air")))
    labels = G.get_face_labeling(model)
    @test [count(G.get_face_mask(labels,"wall",d)) for d in 0:2] == [4,5,2]
    space = TestFESpace(model,ReferenceFE(nedelec,Float64,0);
        conformity=:Hcurl,dirichlet_tags="wall")
    @test num_free_dofs(space) == 4

    # The three edges between plate and rim belong to neither group.
    # A fourth edge incident on the rim cannot override that conflict.
    faces = ElementBlock(2,[1 2 3 4;2 3 4 1;3 4 1 2],[8,9,9,9])
    model = gridap_model(MixedMesh(lagrange_nodes(4),
        [ElementBlock(4,reshape(1:4,4,1),[10]),faces];
        physical_names=Dict((2,8)=>"plate",(2,9)=>"rim",(3,10)=>"air")))
    labels = G.get_face_labeling(model)
    @test count(G.get_face_mask(labels,"rim",1)) == 3
    @test findall(G.get_face_mask(labels,"rim",0)) == [4]
    @test !any(G.get_face_mask(labels,"plate",0))
end

@testset "Conforming curved traces" begin
    x = [0 1 0 1 .5 .5 0 1 .5 .51;
         0 0 1 1 0 .5 .5 .5 1 .51;
         zeros(1,10)]
    triangles = [1 2; 2 4; 3 3; 5 8; 6 9; 7 10]
    bad = MixedMesh(x,[ElementBlock(9,triangles)])
    @test validate(bad;certify_jacobians=true).ok
    @test_throws ArgumentError gridap_model(bad)
    triangles[end,end] = 6
    for midpoint in (6,10)
        edge = ElementBlock(8,reshape([3,2,midpoint],3,1),[1])
        mesh = MixedMesh(x,[ElementBlock(9,triangles),edge])
        if midpoint == 6
            @test G.num_cells(gridap_model(mesh)) == 2
        else
            @test_throws ArgumentError gridap_model(mesh)
        end
    end
    # Two positively oriented cubic tetrahedra sharing a face in reverse
    # order. Keep the edges identical and split only its interior node.
    a = lagrange_nodes(29)
    b = a[[2,1,3],:]
    b[3,:] .= 0 .- b[3,:]
    points = unique(Tuple.(eachcol(hcat(a,b))))
    ids = Dict(p=>i for (i,p) in enumerate(points))
    tets = [ids[Tuple(c)] for c in eachcol(hcat(a,b))]
    coords = reduce(hcat,collect.(points))
    @test G.num_cells(gridap_model(MixedMesh(coords,
        [ElementBlock(29,reshape(tets,20,2))]))) == 2
    face = ids[(1/3,1/3,0.)]
    tets[findlast(==(face),tets)] = length(points)+1
    split = MixedMesh(hcat(coords,coords[:,face]),[ElementBlock(29,reshape(tets,20,2))])
    @test_throws ArgumentError gridap_model(split)
end

@testset "PEC cavity assembly" begin
    # The unit octahedron has one interior edge joining the poles. In the
    # positive x,y quadrant its lowest-order Nédélec field is
    # (z, z, 1-x-y)/2. The mean squared curl is 2 and mean square is 1/8.
    coords = [0 0 1 0 -1 0; 0 0 0 1 0 -1; -1 1 0 0 0 0]
    tets = [1 1 1 1; 2 2 2 2; 3 4 5 6; 4 5 6 3]
    faces = hcat(tets[[1,3,4],:],tets[[2,4,3],:])
    function cavity(material)
        gridap_model(MixedMesh(coords,[
            ElementBlock(4,tets,fill(material,4)),ElementBlock(2,faces,fill(8,8))];
            physical_names=Dict((2,8)=>"wall",(3,9)=>"air")))
    end
    for material in (0,9)
        labels = G.get_face_labeling(cavity(material))
        @test count(G.get_face_mask(labels,"wall",1)) == 12
        @test count(G.get_face_mask(labels,"wall",0)) == 6
    end
    model = cavity(9)
    space = TestFESpace(model,ReferenceFE(nedelec,Float64,0);
        conformity=:Hcurl,dirichlet_tags="wall")
    @test num_free_dofs(space) == 1
    trial = TrialFESpace(space)
    dΩ = Measure(Triangulation(model),2)
    k = assemble_matrix((u,v) -> ∫((∇ × u) ⋅ (∇ × v))dΩ,trial,space)
    m = assemble_matrix((u,v) -> ∫(u ⋅ v)dΩ,trial,space)
    @test m[1,1] > 0
    @test k[1,1]/m[1,1] ≈ 16

    # The three radial faces share edge (1,2). Any pair of their tag
    # sets intersects, but none of those intersections survives the third.
    radial = [1 1 1 1 1 1; 2 2 2 2 2 2; 3 3 4 4 5 5]
    model = gridap_model(MixedMesh(coords,[
        ElementBlock(4,tets,fill(4,4)),ElementBlock(2,radial,[1,2,1,3,2,3])];
        physical_names=Dict((2,1)=>"a",(2,2)=>"b",(2,3)=>"c",(3,4)=>"bulk")))
    labels = G.get_face_labeling(model)
    active = Set(vcat(labels.d_to_dface_to_entity...))
    @test all(ids -> issubset(ids,active), labels.tag_to_entities)
end

function strip(n)
    coords = zeros(3,2,n+1)
    tris = Matrix{Int32}(undef,3,2n)
    for i in 0:n
        coords[:,1,i+1] .= (i,0,0)
        coords[:,2,i+1] .= (i,1,0)
        iszero(i) && continue
        tris[:,2i-1] .= (2i-1,2i+1,2i+2)
        tris[:,2i] .= (2i-1,2i+2,2i)
    end
    link = MixedPeriodicLink(1,2,1,[2n+1,2n+2],[1,2])
    return MixedMesh(reshape(coords,3,:),[ElementBlock(2,tris)];periodic_links=[link])
end

@testset "Periodic edge identity for H(curl)" begin
    @test_throws ArgumentError gridap_model(strip(1))
    @test_throws ArgumentError gridap_model(strip(2))
    model = gridap_model(strip(3))
    @test G.num_vertices(G.get_grid_topology(model)) == 6
    @test G.num_cells(model) == 6
    @test sum(integrate(1.,Measure(Triangulation(model),2))) ≈ 3
    space = TestFESpace(model,ReferenceFE(nedelec,Float64,0);conformity=:Hcurl)
    @test num_free_dofs(space) == 12
end

@testset "Independent periodic sides for Floquet constraints" begin
    base = strip(3)
    boundary = ElementBlock(1,[1 7; 2 8],[1,2])
    entities = Dict(
        (1,1)=>MixedEntity(1,1,(0,0,0,0,1,0);physical_tags=[1]),
        (1,2)=>MixedEntity(1,2,(3,0,0,3,1,0);physical_tags=[2]),
        (2,1)=>MixedEntity(2,1,(0,0,0,3,1,0);boundaries=[-1,2]))
    data = MixedEntityData(entities;
        node_entities=[(1,1),(1,1),(2,1),(2,1),(2,1),(2,1),(1,2),(1,2)],
        node_parametric=fill(nothing,8), external_node_tags=collect(1:8),
        block_entities=[fill(1,6),[1,2]], external_element_tags=[collect(1:6),[7,8]])
    mesh = MixedMesh(base.coords,[base.blocks[1],boundary];
        physical_names=Dict((1,1)=>"master",(1,2)=>"slave"),
        entity_data=data,
        periodic_links=base.periodic_links)
    masks(m) = map(tag -> G.get_face_mask(G.get_face_labeling(m),tag,1),("master","slave"))
    master,slave = masks(gridap_model(mesh))
    @test count(master) == 1 && master == slave
    function check_sides(input)
        model = gridap_model(input; identify_periodic=false)
        @test G.num_vertices(G.get_grid_topology(model)) == 8
        master,slave = masks(model)
        @test count(master) == count(slave) == 1
        @test !any(master .& slave)
        space = TestFESpace(model,ReferenceFE(nedelec,Float64,0);conformity=:Hcurl)
        @test num_free_dofs(space) == 13
    end
    check_sides(mesh)
    mktempdir() do dir
        path = joinpath(dir,"strip.msh")
        for version in (2.2,4.1)
            write_mixed_msh(path,mesh;version,binary=false)
            @test length(read_mixed_msh(path).periodic_links) == 1
            check_sides(path)
        end
    end
    @test G.num_cells(gridap_model(strip(1); identify_periodic=false)) == 2
end

@testset "A boundary name cannot reorder materials" begin
    x = Float64[0 1 0 0 1; 0 0 1 0 1; 0 0 0 1 0]
    tets = ElementBlock(4,[1 2; 2 5; 3 3; 4 4],[4,20])
    surface = ElementBlock(2,reshape([2,5,3],3,1),[4])
    names = Dict((2,4)=>"air",(3,4)=>"water",(3,20)=>"air")
    labels = G.get_face_labeling(gridap_model(MixedMesh(x,[surface,tets];physical_names=names)))
    @test labels.tag_to_name == ["water","air"]
    @test G.get_face_mask(labels,"air",3) == [false,true]
    @test G.get_face_mask(labels,"water",3) == [true,false]
    @test count(G.get_face_mask(labels,"air",2)) > 0
end

include("gridap_geometry_checks.jl")
end
