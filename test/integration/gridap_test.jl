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
end
