@testset "Periodic quadratic edge geometry" begin
    # Three unit squares, each split along its ascending diagonal. The
    # periodic map reflects y and translates x. Only corners are declared.
    function periodic_strip(offset; scale=1.0, explicit=false)
        x = zeros(3,21)
        for i in 0:6, j in 0:2
            x[:,3i+j+1] .= (i/2,j/2,0.)
        end
        x[1,2] += 0.04
        x[1,20] += 0.04 + offset
        tris = zeros(Int32,6,6)
        for i in 1:3
            k = 6i-5
            tris[:,2i-1] .= (k,k+6,k+8,k+3,k+7,k+4)
            tris[:,2i] .= (k,k+8,k+2,k+4,k+5,k+1)
        end
        transform = [1 0 0 3scale; 0 -1 0 scale; 0 0 1 0; 0 0 0 1]
        link = explicit ? MixedPeriodicLink(1,2,1,[19,21,20],[3,1,5]) :
            MixedPeriodicLink(1,2,1,[19,21],[3,1];affine=transform)
        MixedMesh(scale*x,[ElementBlock(9,tris)];periodic_links=[link])
    end
    for scale in (1.0,1e-9)
        good = gridap_model(periodic_strip(0.;scale))
        @test G.num_vertices(G.get_grid_topology(good)) == 6
        bad = periodic_strip(0.08;scale)
        @test validate(bad;certify_jacobians=true).ok
        @test_throws ArgumentError gridap_model(bad)
        @test_throws ArgumentError gridap_model(bad; identify_periodic=false)
    end
    # An explicitly paired interpolation node must occupy the same slot
    # on the master edge, including in MSH links without an affine map.
    @test_throws ArgumentError gridap_model(periodic_strip(0.;explicit=true))
end

@testset "Three periodic edges do not identify a tetrahedral face" begin
    # Each base edge has a partner, but the two base interiors are distinct.
    # Merging the bases would also tie two extra order-2 H(curl) face DOFs.
    x = Float64[0 1 0 0 3 4 3 3; 0 0 1 0 0 0 1 0; 0 0 0 1 0 0 0 1]
    tets = ElementBlock(4,[1 5; 2 6; 3 7; 4 8],[10,10])
    bases = ElementBlock(2,[1 5; 2 6; 3 7],[21,22])
    edges = ElementBlock(1,[1 2 1 5 6 5; 2 3 3 6 7 7])
    names = Dict((2,21)=>"master",(2,22)=>"slave",(3,10)=>"bulk")
    links = [MixedPeriodicLink(1,i+3,i,[a+4,b+4],[a,b])
             for (i,(a,b)) in enumerate(((1,2),(2,3),(1,3)))]
    pair(maps) = MixedMesh(x,[tets,bases,edges]; periodic_links=maps,
        elementary_entities=[[1,2],[1,2],collect(1:6)],physical_names=names)
    @test_throws "merge distinct faces" gridap_model(pair(links))
    @test_throws "merge distinct faces" gridap_model(pair([
        MixedPeriodicLink(1,4,1,[5,6,7],[1,2,3])]))
    separated = gridap_model(pair(links); identify_periodic=false)
    surface = MixedPeriodicLink(2,2,1,[5,6,7],[1,2,3])
    identified = gridap_model(pair([links; surface]))
    for (model,nfaces,ndofs) in ((separated,8,40),(identified,7,32))
        @test G.num_faces(G.get_grid_topology(model),2) == nfaces
        labels = G.get_face_labeling(model)
        master = G.get_face_mask(labels,"master",2)
        slave = G.get_face_mask(labels,"slave",2)
        @test count(master) == count(slave) == 1
        @test (master == slave) == (model === identified)
        space = TestFESpace(model,ReferenceFE(nedelec,Float64,1);conformity=:Hcurl)
        @test num_free_dofs(space) == ndofs
    end
end

@testset "Periodic cubic face interior" begin
    a = lagrange_nodes(29)
    b = a[[2,1,3],:]
    b[1,:] .+= 3
    b[3,:] .*= -1
    link = MixedPeriodicLink(2,2,1,[21,22,23],[1,3,2];
        affine=[1 0 0 3; 0 1 0 0; 0 0 1 0; 0 0 0 1])
    pair() = MixedMesh(hcat(a,b),[ElementBlock(29,reshape(1:40,20,2))];
        periodic_links=[link])
    @test G.num_cells(gridap_model(pair())) == 2
    midpoint = only(j for j in axes(a,2) if Tuple(a[:,j]) == (1/3,1/3,0.))
    b[1,midpoint] += 0.02
    @test validate(pair();certify_jacobians=true).ok
    @test_throws ArgumentError gridap_model(pair())
end

@testset "Standalone high-order lines need a regular tangent" begin
    function segment(xs, ys=zeros(length(xs)))
        n = length(xs)
        x = zeros(3,n)
        x[1,:] .= xs
        x[2,:] .= ys
        MixedMesh(x,[ElementBlock(msh_type(:lin,n-1),reshape(1:n,n,1))])
    end
    @test G.num_cells(gridap_model(segment([0.,1.,0.5]))) == 1
    @test G.num_cells(gridap_model(segment([0.,1.,0.9],[0.,0.,0.12]))) == 1
    @test G.num_cells(gridap_model(segment([1.,0.,2/3,1/3]))) == 1
    @test_throws ArgumentError gridap_model(segment([0.,1.,0.9]))
    @test_throws ArgumentError gridap_model(segment([0.,1.,0.25]))
    # All four nodes increase in parameter order but x'(1/2) is negative.
    @test_throws ArgumentError gridap_model(segment([0.,1.,0.49,0.51]))
end
