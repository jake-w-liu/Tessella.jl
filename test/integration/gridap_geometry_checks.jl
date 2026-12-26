@testset "Finite periodic tolerance on very wide meshes" begin
    # The first span or the diagonal overflows, but the matching
    # tolerance is finite. The endpoints correspond by reflection.
    edges = ElementBlock(1,[1 2 3; 2 3 4])
    for (a,b) in ((1e308,0.), (7e307,7e307))
        x = [-a -0.5a 0.5a a; -b -0.5b 0.5b b; zeros(1,4)]
        function line(sign)
            link = MixedPeriodicLink(0,2,1,[4],[1];
                affine=[sign 0 0 0; 0 sign 0 0; 0 0 1 0; 0 0 0 1])
            MixedMesh(x,[edges]; periodic_links=[link])
        end
        @test G.num_cells(gridap_model(line(-1))) == 3
        @test_throws "disagree with their affine map" gridap_model(line(1))
    end
end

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

@testset "Periodic Kuhn boxes in one, two and three directions" begin
    # Kuhn cubes (or squares) of unit size. Every slave side lists its
    # closure, so edge and corner nodes belong to several links, as Gmsh
    # writes them. Shuffled node IDs move the sorted corner order.
    function kuhn_box(D, n, periodic; shuffle=false)
        grid = CartesianIndices(ntuple(_ -> 0:n, D))
        order = shuffle ? [mod(7i, length(grid)) + 1 for i in 0:length(grid)-1] :
            collect(1:length(grid))
        id(c) = Int32(order[LinearIndices(grid)[(c .+ 1)...]])
        x = zeros(3, length(grid))
        for c in grid
            x[1:D, id(Tuple(c))] .= Tuple(c)
        end
        unit(a) = ntuple(i -> Int(i == a), D)
        cells = Int32[]
        for c in CartesianIndices(ntuple(_ -> 0:n-1, D))
            for p in (D == 3 ? ((1,2,3),(1,3,2),(2,1,3),(2,3,1),(3,1,2),(3,2,1)) : ((1,2),(2,1)))
                corners = [Tuple(c)]
                for a in p
                    push!(corners, corners[end] .+ unit(a))
                end
                ids = id.(corners)
                # Odd axis permutations are inverted; swap two corners.
                isodd(count(i -> p[i] > p[i+1], 1:D-1) + (D == 3 && p[1] > p[3])) &&
                    ((ids[2], ids[3]) = (ids[3], ids[2]))
                append!(cells, ids)
            end
        end
        links = MixedPeriodicLink[]
        for a in 1:D
            periodic[a] || continue
            slaves = [c for c in Tuple.(grid) if c[a] == n]
            masters = [Base.setindex(c, 0, a) for c in slaves]
            shift = Float64[i == j for i in 1:4, j in 1:4]
            shift[a, 4] = n
            push!(links, MixedPeriodicLink(D-1, 2a, 2a-1, id.(slaves), id.(masters); affine=shift))
        end
        # Boundary facets carry the entities that the links name.
        cells = reshape(cells, D+1, :)
        seen = Dict{Vector{Int32},Int}()
        for cell in eachcol(cells), skip in 1:D+1
            facet = sort!(cell[setdiff(1:D+1, skip)])
            seen[facet] = get(seen, facet, 0) + 1
        end
        facets = sort!([f for (f,k) in seen if k == 1])
        sides = map(facets) do f
            a = findfirst(axis -> allequal(x[axis, f]), 1:D)
            Int32(2a - (x[a, f[1]] == 0))
        end
        blocks = [ElementBlock(D == 3 ? 4 : 2, cells), ElementBlock(D == 3 ? 2 : 1, reduce(hcat, facets))]
        # MSH 4.1 stores nodes per entity. Classify each boundary node on
        # one side containing it and the rest on the volume.
        box(a, side) = Tuple(i == a || i == a + 3 ? side : (i > 3 ? n : 0) for i in 1:6)
        entities = Dict((D, 1) => MixedEntity(D, 1, box(0, 0)))
        for a in 1:D, side in (0, n)
            tag = 2a - (side == 0)
            entities[(D-1, tag)] = MixedEntity(D-1, tag, box(a, side))
        end
        owner = fill((D, 1), size(x, 2))
        for (f, side) in zip(facets, sides), v in f
            owner[v] = (D-1, Int(side))
        end
        nc, nf = size(cells, 2), length(facets)
        data = MixedEntityData(entities; node_entities=owner,
            node_parametric=fill(nothing, size(x, 2)), external_node_tags=collect(1:size(x, 2)),
            block_entities=[ones(Int32, nc), sides], external_element_tags=[collect(1:nc), collect(nc+1:nc+nf)])
        return MixedMesh(x, blocks; periodic_links=links, entity_data=data)
    end
    # Kuhn edges point along the nonzero 0/1 vectors. A periodic axis has
    # n base positions, an open axis n+1-d.
    function counts(D, n, periodic)
        extent(d) = prod(periodic[a] ? n : n + 1 - d[a] for a in 1:D)
        directions = filter(any, collect(Iterators.product(ntuple(_ -> (false,true), D)...)))
        return extent(ntuple(_ -> 0, D)), sum(d -> extent(Int.(d)), directions)
    end
    function topology(model)
        topo = G.get_grid_topology(model)
        return [G.num_faces(topo, d) for d in 0:G.num_cell_dims(model)]
    end
    mktempdir() do dir
        for D in (2, 3), k in 1:D, shuffle in (false, true)
            periodic = ntuple(a -> a <= k, D)
            mesh = kuhn_box(D, 3, periodic; shuffle)
            vertices, edges = counts(D, 3, periodic)
            for version in (2.2, 4.1), binary in (false, true)
                path = joinpath(dir, "kuhn.msh")
                write_mixed_msh(path, mesh; version, binary)
                @test length(read_mixed_msh(path).periodic_links) == k
                for identify in (true, false)
                    model = gridap_model(path; identify_periodic=identify)
                    faces = topology(model)
                    # Identified boxes are tori or solid tori: Euler characteristic 0.
                    @test sum((-1)^d * faces[d+1] for d in 0:D) == (identify ? 0 : 1)
                    @test faces[end] == (D == 3 ? 6 : 2) * 3^D
                    if identify
                        @test faces[1:2] == [vertices, edges]
                    else
                        @test faces[1] == 4^D
                    end
                end
            end
        end
        # Order-one Nédélec spaces carry face moments whose orientation must
        # agree across the identified sides. A periodic constant field is
        # then reproduced exactly.
        model = gridap_model(kuhn_box(3, 3, (true,true,true); shuffle=true))
        @test topology(model) == [27, 189, 324, 162]
        space = TestFESpace(model, ReferenceFE(nedelec, Float64, 1); conformity=:Hcurl)
        @test num_free_dofs(space) == 2*189 + 2*324
        field = VectorValue(1.0, -2.0, 0.5)
        u = interpolate(x -> field, TrialFESpace(space))
        dΩ = Measure(Triangulation(model), 4)
        @test sum(∫((u - field) ⋅ (u - field))dΩ) < 1e-20
        # Two cells per period make distinct edges share both endpoint
        # classes; Gridap cannot represent them.
        @test_throws "merge distinct edges" gridap_model(kuhn_box(3, 2, (true,false,false)))
        @test_throws "merge distinct edges" gridap_model(kuhn_box(2, 2, (false,true)))
    end
end
