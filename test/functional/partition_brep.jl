@testset "Closed lower BRep partition" begin
    A=Tessella.API
    try
        A.finalize();A.initialize();A.model.add("closed partition")
        A.option("General.Terminal",0);A.option("Mesh.Renumber",0)
        A.model.add_discrete_entity(2,30);A.model.add_discrete_entity(3,11,[30])
        coordinates=[0. 1. 0. 0. 0.;0. 0. 1. 0. 0.;0. 0. 0. 1. -1.]
        A.mesh.add_nodes(3,11,11:15,vec(coordinates))
        A.mesh.add_elements_by_type(30,2,601:606,
            [11,12,14,12,13,14,13,11,14,11,13,15,13,12,15,12,11,15])
        A.mesh.add_elements_by_type(11,4,[501,502],[11,12,13,14,11,13,12,15])
        A.mesh.generate(3);A.option("Mesh.PartitionCreateTopology",1)
        A.mesh.partition(2,[601,602,603,604,605,606,501,502],[1,1,1,2,2,2,1,2])
        @test Set(A.model.get_boundary([(3,12)],false,true,false))==Set([(2,31),(2,33)]) &&
              Set(A.model.get_boundary([(3,13)],false,true,false))==Set([(2,32),(2,-33)])
        types,ids,_=A.mesh.get_elements(1,1)
        @test types==[1] && length(only(ids))==3 &&
              isempty(A.model.get_boundary([(1,1)],false,true,false)) &&
              A.model.get_parent(1,1)==(2,30) && A.model.get_partitions(1,1)==[1,2]
    finally
        A.finalize()
    end
end

@testset "Declared lower BRep partition" begin
    A=Tessella.API
    try
        A.finalize();A.initialize();A.model.add("declared partition")
        A.option("General.Terminal",0);A.option("Mesh.Renumber",0)
        A.model.add_discrete_entity(0,1);A.model.add_discrete_entity(0,3)
        A.model.add_discrete_entity(1,41,[1,3]);A.model.add_discrete_entity(1,42,[3,1])
        A.model.add_discrete_entity(2,30,[41,42]);A.model.add_discrete_entity(2,31,[-41,-42])
        A.model.add_discrete_entity(3,11,[30,31])
        coordinates=[0. 1. 0. 0. 0.;0. 0. 1. 0. 0.;0. 0. 0. 1. -1.]
        A.mesh.add_nodes(0,1,[11],coordinates[:,1])
        A.mesh.add_nodes(0,3,[13],coordinates[:,3])
        A.mesh.add_nodes(1,41,[12],coordinates[:,2])
        A.mesh.add_nodes(3,11,14:15,vec(coordinates[:,4:5]))
        A.mesh.add_elements_by_type(30,2,601:603,[11,12,14,12,13,14,13,11,14])
        A.mesh.add_elements_by_type(31,2,604:606,[11,13,15,13,12,15,12,11,15])
        A.mesh.add_elements_by_type(41,1,[701,702],[11,12,12,13])
        A.mesh.add_elements_by_type(42,1,[703],[13,11])
        A.mesh.add_elements_by_type(1,15,[801],[11])
        A.mesh.add_elements_by_type(3,15,[802],[13])
        A.mesh.add_elements_by_type(11,4,[501,502],[11,12,13,14,11,13,12,15])
        A.mesh.generate(3);A.option("Mesh.PartitionCreateTopology",1)
        A.mesh.partition(2,[601:606...,701:703...,801,802,501,502],
            [1,1,1,2,2,2,1,1,1,1,1,1,2])
        # Gmsh 4.15.2's createNewEntities/createPartitionTopology on this
        # model, entity by entity: (dim, tag, nodes, elements, parent,
        # partitions, oriented boundary).
        gmsh=[(0,1,Int[],Int[],(-1,-1),Int[],Int[]),(0,3,Int[],Int[],(-1,-1),Int[],Int[]),
            (0,4,[11],[801],(0,1),[1],Int[]),(0,5,[13],[802],(0,3),[1],Int[]),
            (0,7,Int[],[807],(1,41),[1,2],Int[]),(0,8,[12],[808],(1,41),[1,2],Int[]),
            (0,9,Int[],[809],(1,41),[1,2],Int[]),
            (1,41,Int[],Int[],(-1,-1),Int[],[1,3]),(1,42,Int[],Int[],(-1,-1),Int[],[3,1]),
            (1,43,Int[],[701,702],(1,41),[1],[4,7]),(1,44,Int[],[703],(1,42),[1],[7,4]),
            (1,45,Int[],[804,805,806],(2,30),[1,2],[7]),
            (2,30,Int[],Int[],(-1,-1),Int[],[41,42]),(2,31,Int[],Int[],(-1,-1),Int[],[-41,-42]),
            (2,32,[14],[601,602,603],(2,30),[1],[43,44,45]),
            (2,33,[15],[604,605,606],(2,31),[2],[-43,-44,-45]),
            (2,34,Int[],[803],(3,11),[1,2],[-45]),
            (3,11,Int[],Int[],(-1,-1),Int[],[30,31]),
            (3,12,Int[],[501],(3,11),[1],[32,34]),(3,13,Int[],[502],(3,11),[2],[33,-34])]
        rows=[(d,t,Int.(A.mesh.get_nodes(d,t)[1]),[Int(x) for b in A.mesh.get_elements(d,t)[2] for x in b],
               A.model.get_parent(d,t),Int.(A.model.get_partitions(d,t)),
               d>0 ? [x[2] for x in A.model.get_boundary([(d,t)],false,true,false)] : Int[])
              for (d,t) in A.model.get_entities()]
        @test rows==gmsh
        A.mesh.unpartition()
        @test A.model.get_entities()==[(0,1),(0,3),(1,41),(1,42),(2,30),(2,31),(3,11)]
        # MSH4 transport keeps the begin and end Points; like Gmsh 4.15.2,
        # get_boundary never signs Point tags. The imported declared topology
        # partitions through the unchanged certificate.
        A.option("Mesh.MshFileVersion",4.1);A.option("Mesh.SaveAll",1)
        path=tempname()*".msh";A.write(path)
        A.model.add("imported declared partition");A.open(path);rm(path)
        @test A.model.get_boundary([(1,41)],false,true,false)==[(0,1),(0,3)] &&
            A.model.get_boundary([(2,30)],false,true,false)==[(1,41),(1,42)]
        A.option("Mesh.PartitionCreateTopology",1)
        A.mesh.partition(2,[601:606...,701:703...,801,802,501,502],
            [1,1,1,2,2,2,1,1,1,1,1,1,2])
        child41=only(tag for (_,tag) in A.model.get_entities(1)
            if A.model.get_parent(1,tag)==(1,41))
        @test A.model.get_number_of_partitions()==2 &&
            A.model.get_partitions(1,child41)==[1]
        A.mesh.unpartition()
        @test A.model.get_boundary([(1,41)],false,true,false)==[(0,1),(0,3)]
    finally
        A.finalize()
    end
end

@testset "Parallel lower BRep partition" begin
    A=Tessella.API
    try
        # `General.NumThreads` requests parallel workers for the extraction
        # stages; the partitioned result is identical under any count.
        A.finalize();A.initialize();A.model.add("parallel partition")
        A.option("General.Terminal",0);A.option("Mesh.Renumber",0)
        A.model.add_discrete_entity(0,1);A.model.add_discrete_entity(0,3)
        A.model.add_discrete_entity(1,41,[1,3]);A.model.add_discrete_entity(1,42,[3,1])
        A.model.add_discrete_entity(2,30,[41,42]);A.model.add_discrete_entity(2,31,[-41,-42])
        A.model.add_discrete_entity(3,11,[30,31])
        coordinates=[0. 1. 0. 0. 0.;0. 0. 1. 0. 0.;0. 0. 0. 1. -1.]
        A.mesh.add_nodes(0,1,[11],coordinates[:,1])
        A.mesh.add_nodes(0,3,[13],coordinates[:,3])
        A.mesh.add_nodes(1,41,[12],coordinates[:,2])
        A.mesh.add_nodes(3,11,14:15,vec(coordinates[:,4:5]))
        A.mesh.add_elements_by_type(30,2,601:603,[11,12,14,12,13,14,13,11,14])
        A.mesh.add_elements_by_type(31,2,604:606,[11,13,15,13,12,15,12,11,15])
        A.mesh.add_elements_by_type(41,1,[701,702],[11,12,12,13])
        A.mesh.add_elements_by_type(42,1,[703],[13,11])
        A.mesh.add_elements_by_type(1,15,[801],[11])
        A.mesh.add_elements_by_type(3,15,[802],[13])
        A.mesh.add_elements_by_type(11,4,[501,502],[11,12,13,14,11,13,12,15])
        A.mesh.generate(3);A.option("Mesh.PartitionCreateTopology",1)
        A.option("General.NumThreads",3)
        A.mesh.partition(2,[601:606...,701:703...,801,802,501,502],
            [1,1,1,2,2,2,1,1,1,1,1,1,2])
        # Gmsh's interface entities repeat the curve and face elements
        # they run along, so the published mesh holds duplicate cells.
        @test A.model.get_number_of_partitions()==2
        interface=only(tag for (_,tag) in A.model.get_entities(2)
            if A.model.get_parent(2,tag)==(3,11))
        @test A.model.get_partitions(2,interface)==[1,2]
        A.mesh.unpartition()
        @test A.model.get_entities()==[(0,1),(0,3),(1,41),(1,42),(2,30),(2,31),(3,11)]
    finally
        A.option("General.NumThreads",1)
        A.finalize()
    end
end

@testset "Mixed linear family BRep partition" begin
    A=Tessella.API
    try
        # Tet4 + Prism6 share a Tri3 face inside one declared Region; the
        # partition interface is a Tri3 cell between Quad4 lateral surfaces.
        A.finalize();A.initialize();A.model.add("mixed partition")
        A.option("General.Terminal",0);A.option("Mesh.Renumber",0)
        for tag in 31:37;A.model.add_discrete_entity(2,tag);end
        A.model.add_discrete_entity(3,11,[31,32,33,34,35,36,37])
        coordinates=[0. 1. 0. 0. 2. 1. 1.;0. 0. 1. 0. 0. 0. 1.;0. 0. 0. 1. 0. 1. 0.]
        A.mesh.add_nodes(3,11,1:7,vec(coordinates))
        A.mesh.add_elements_by_type(31,2,[601],[1,3,2])
        A.mesh.add_elements_by_type(32,2,[602],[1,2,4])
        A.mesh.add_elements_by_type(33,2,[603],[1,4,3])
        A.mesh.add_elements_by_type(34,2,[604],[5,7,6])
        A.mesh.add_elements_by_type(35,3,[605],[5,6,4,2])
        A.mesh.add_elements_by_type(36,3,[606],[5,2,3,7])
        A.mesh.add_elements_by_type(37,3,[607],[6,7,3,4])
        A.mesh.add_elements_by_type(11,4,[501],[1,2,3,4])
        A.mesh.add_elements_by_type(11,6,[502],[5,6,7,2,4,3])
        A.mesh.generate(3);A.option("Mesh.PartitionCreateTopology",1)
        A.mesh.partition(2,[601:607...,501,502],[1,1,1,2,2,2,2,1,2])
        interface=only(tag for (dim,tag) in A.model.get_entities()
            if dim==2 && A.model.get_parent(2,tag)==(3,11))
        types,ids,nodes=A.mesh.get_elements(2,interface)
        @test A.model.get_number_of_partitions()==2 &&
            A.model.get_partitions(2,interface)==[1,2]
        @test types==Int32[2] && only(ids)==[608] && vec(only(nodes))==[4,2,3]
        @test length(A.model.get_entities(1))==3 &&
            all(A.model.get_partitions(1,seam)==[1,2] for seam in 1:3)
        A.mesh.unpartition()
        @test A.model.get_entities()==[(2,31),(2,32),(2,33),(2,34),(2,35),(2,36),(2,37),(3,11)]
    finally
        A.finalize()
    end
end

@testset "Second-order lower BRep partition" begin
    A=Tessella.API
    try
        # Two Tet10 share the {1,2,3} Tri6; edge-node rows are shared between
        # volume cells and their surface carriers. Tags 6:14 are edge nodes.
        A.finalize();A.initialize();A.model.add("p2 partition")
        A.option("General.Terminal",0);A.option("Mesh.Renumber",0)
        A.model.add_discrete_entity(2,30);A.model.add_discrete_entity(3,11,[30])
        coordinates=[0. 1. 0. 0. 0. .5 .5 0. 0. 0. .5 .5 0. 0.;
                     0. 0. 1. 0. 0. 0. .5 .5 0. .5 0. 0. .5 0.;
                     0. 0. 0. 1. -1. 0. 0. 0. .5 .5 .5 -.5 -.5 -.5]
        A.mesh.add_nodes(3,11,1:14,vec(coordinates))
        A.mesh.add_elements_by_type(30,9,601:606,
            [1,2,4,6,11,9, 2,3,4,7,10,11, 3,1,4,8,9,10,
             1,3,5,8,13,14, 3,2,5,7,12,13, 2,1,5,6,14,12])
        A.mesh.add_elements_by_type(11,11,[501,502],
            [1,2,3,4,6,7,8,9,10,11, 1,3,2,5,8,7,6,14,12,13])
        A.mesh.generate(3);A.option("Mesh.PartitionCreateTopology",1)
        A.mesh.partition(2,[601:606...,501,502],[1,1,1,2,2,2,1,2])
        interface=only(tag for (dim,tag) in A.model.get_entities()
            if dim==2 && A.model.get_parent(2,tag)==(3,11))
        types,ids,nodes=A.mesh.get_elements(2,interface)
        @test types==[9] && length(only(ids))==1 &&
            sort(vec(only(nodes)))==[1,2,3,6,7,8]
        seam=only(tag for (dim,tag) in A.model.get_entities()
            if dim==1 && A.model.get_parent(1,tag)==(2,30))
        types,ids,nodes=A.mesh.get_elements(1,seam)
        @test types==[8] && length(only(ids))==3 &&
            A.model.get_partitions(1,seam)==[1,2]
        A.mesh.unpartition()
        @test A.model.get_entities()==[(2,30),(3,11)]
    finally
        A.finalize()
    end
end

@testset "Junction BRep partition" begin
    A=Tessella.API
    try
        # Three volumes meet at rim edge {1,2}: two pairwise interfaces plus
        # exterior carriers close the junction fan; the shared seam and the
        # dim-0 junction entities carry all three partitions.
        A.finalize();A.initialize();A.model.add("junction partition")
        A.option("General.Terminal",0);A.option("Mesh.Renumber",0)
        A.model.add_discrete_entity(2,30);A.model.add_discrete_entity(3,11,[30])
        coordinates=[0. 0. 1. 0. -1. -0.5;0. 0. 0. 1. -1. -1.;0. 1. 0. 0. 0.2 0.2]
        A.mesh.add_nodes(3,11,1:6,vec(coordinates))
        A.mesh.add_elements_by_type(30,2,601:608,
            [1,4,3, 4,2,3, 1,5,2, 1,3,5, 5,3,2, 1,6,4, 1,2,6, 6,2,4])
        A.mesh.add_elements_by_type(11,4,[501,502,503],
            [1,2,3,4, 1,3,2,5, 1,2,4,6])
        A.mesh.generate(3);A.option("Mesh.PartitionCreateTopology",1)
        A.mesh.partition(3,[601:608...,501,502,503],[1,1,2,2,2,3,3,3,1,2,3])
        jpoints=[tag for (_,tag) in A.model.get_entities(0)]
        jseam=only(tag for (_,tag) in A.model.get_entities(1)
            if A.model.get_partitions(1,tag)==[1,2,3])
        @test length(jpoints)==2 && A.model.get_parent(1,jseam)==(2,30) &&
            all(A.model.get_partitions(0,tag)==[1,2,3] for tag in jpoints)
        @test Tessella.validate(A.mesh.get()).ok
        A.mesh.unpartition()
        @test A.model.get_entities()==[(2,30),(3,11)]
    finally
        A.finalize()
    end
end

@testset "Third-order lower BRep partition" begin
    A=Tessella.API
    try
        # Two Tet20 share the {1,2,3} Tri10; edge nodes sit at i/3 fractions
        # and face nodes at centroids, so volume cells and surface carriers
        # share literal node rows. Tags 6:17 are t1 edge nodes, 18:21 its face
        # nodes; 22:27 are t2-only edge nodes and 28:30 its face nodes.
        A.finalize();A.initialize();A.model.add("p3 partition")
        A.option("General.Terminal",0);A.option("Mesh.Renumber",0)
        A.model.add_discrete_entity(2,30);A.model.add_discrete_entity(3,11,[30])
        t=1/3
        coordinates=[0. 1 0 0 0  t 2t 2t t 0 0  0 0 0 0 t 2t  t t 0 t  0 0 t 2t 0 0  t 0 t;
                     0. 0 1 0 0  0 0 t 2t 2t t  0 0 t 2t 0 0  t 0 t t  0 0 0 0 t 2t  0 t t;
                     0. 0 0 1 -1 0 0 0 0 0 0  2t t 2t t 2t t  0 t t t  -2t -t -2t -t -2t -t  -t -t -t]
        A.mesh.add_nodes(3,11,1:30,vec(coordinates))
        A.mesh.add_elements_by_type(30,21,601:606,
            [1,2,4,6,7,17,16,12,13,19, 1,4,3,13,12,14,15,10,11,20,
             4,2,3,16,17,8,9,15,14,21, 1,3,5,11,10,27,26,22,23,29,
             1,5,2,23,22,24,25,7,6,28, 5,3,2,26,27,9,8,25,24,30])
        A.mesh.add_elements_by_type(11,29,[501,502],
            [1,2,3,4,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,
             1,3,2,5,11,10,9,8,7,6,22,23,24,25,26,27,18,29,28,30])
        A.mesh.generate(3);A.option("Mesh.PartitionCreateTopology",1)
        A.mesh.partition(2,[601:606...,501,502],[1,1,1,2,2,2,1,2])
        interface=only(tag for (dim,tag) in A.model.get_entities()
            if dim==2 && A.model.get_parent(2,tag)==(3,11))
        types,ids,nodes=A.mesh.get_elements(2,interface)
        @test types==[21] && length(only(ids))==1 &&
            sort(vec(only(nodes)))==[1,2,3,6,7,8,9,10,11,18]
        seam=only(tag for (dim,tag) in A.model.get_entities()
            if dim==1 && A.model.get_parent(1,tag)==(2,30))
        types,ids,nodes=A.mesh.get_elements(1,seam)
        @test types==[26] && length(only(ids))==3 &&
            A.model.get_partitions(1,seam)==[1,2]
        @test Tessella.validate(A.mesh.get()).ok
        A.mesh.unpartition()
        @test A.model.get_entities()==[(2,30),(3,11)]
    finally
        A.finalize()
    end
end

@testset "Order-4 lower BRep partition" begin
    A=Tessella.API
    try
        # Two Tet35 share {2,3,4}: node positions come from the Tet35/Tri15
        # monomial lattice, so volume facets and Tri15 surface carriers share
        # literal node rows.
        A.finalize();A.initialize();A.model.add("p4 partition")
        A.option("General.Terminal",0);A.option("Mesh.Renumber",0)
        A.model.add_discrete_entity(2,30);A.model.add_discrete_entity(3,11,[30])
        E=Tessella.Elements
        corner=((0.,0.,0.),(1.,0.,0.),(0.,1.,0.),(0.,0.,1.),(1.,1.,1.))
        pos=Dict{NTuple{3,Float64},Int}()
        take! = c->get!(()->(length(pos)+1),pos,c)
        tetpos=(c,m)->ntuple(d->sum(w*corner[c[k]][d]
            for (k,w) in enumerate((4-sum(m),m[1],m[2],m[3])./4)),3)
        tripos=(c,m)->ntuple(d->sum(w*corner[c[k]][d]
            for (k,w) in enumerate((4-sum(m),m[1],m[2])./4)),3)
        t1=Int32[take!(tetpos((1,2,3,4),m)) for m in E._tet_monomials(4)]
        t2=Int32[take!(tetpos((2,3,4,5),m)) for m in E._tet_monomials(4)]
        faces=Tessella.MeshEntityTopology._simplex_face_patterns(4,3)
        s30=hcat([Int32[take!(tripos(ntuple(i->c[f[i]],3),m))
                        for m in E._tri_monomials(4)]
                 for (c,range) in (((1,2,3,4),1:3),((2,3,4,5),2:4))
                 for f in faces[range]]...)
        ordered=sort!(collect(pos);by=last)
        tags=Int32[t.second for t in ordered]
        xyz=reduce(vcat,(collect(t.first) for t in ordered))
        A.mesh.add_nodes(3,11,tags,xyz)
        A.mesh.add_elements_by_type(30,23,601:606,vec(s30))
        A.mesh.add_elements_by_type(11,30,[501,502],vcat(t1,t2))
        A.mesh.generate(3);A.option("Mesh.PartitionCreateTopology",1)
        A.mesh.partition(2,[601:606...,501,502],[1,1,1,2,2,2,1,2])
        interface=only(tag for (dim,tag) in A.model.get_entities()
            if dim==2 && A.model.get_parent(2,tag)==(3,11))
        types,ids,nodes=A.mesh.get_elements(2,interface)
        @test types==[23] && length(only(ids))==1 &&
            length(unique(vec(only(nodes))))==15
        seam=only(tag for (dim,tag) in A.model.get_entities()
            if dim==1 && A.model.get_parent(1,tag)==(2,30))
        types,ids,nodes=A.mesh.get_elements(1,seam)
        @test types==[27] && length(only(ids))==3 &&
            A.model.get_partitions(1,seam)==[1,2]
        @test Tessella.validate(A.mesh.get()).ok
        A.mesh.unpartition()
        @test A.model.get_entities()==[(2,30),(3,11)]
    finally
        A.finalize()
    end
end

@testset "Coincident Surface partition" begin
    A=Tessella.API
    try
        # Two Regions share facet {1,2,4} carried by declared Surface 30: the
        # partition child keeps the single cell, merges [1,2] membership and
        # binds both Region children — no duplicate interface entity or cell.
        A.finalize();A.initialize();A.model.add("coincident partition")
        A.option("General.Terminal",0);A.option("Mesh.Renumber",0)
        for tag in 30:36;A.model.add_discrete_entity(2,tag);end
        A.model.add_discrete_entity(3,11,[30,31,32,33])
        A.model.add_discrete_entity(3,12,[-30,34,35,36])
        coordinates=[0. 1. 0. 0. .5;0. 0. 1. 0. -.5;0. 0. 0. 1. .2]
        A.mesh.add_nodes(3,11,1:5,vec(coordinates))
        A.mesh.add_elements_by_type(30,2,[601],[1,2,4])
        A.mesh.add_elements_by_type(31,2,[602],[1,3,2])
        A.mesh.add_elements_by_type(32,2,[603],[1,4,3])
        A.mesh.add_elements_by_type(33,2,[604],[4,2,3])
        A.mesh.add_elements_by_type(34,2,[605],[1,2,5])
        A.mesh.add_elements_by_type(35,2,[606],[1,5,4])
        A.mesh.add_elements_by_type(36,2,[607],[5,2,4])
        A.mesh.add_elements_by_type(11,4,[501],[1,2,3,4])
        A.mesh.add_elements_by_type(12,4,[502],[1,2,4,5])
        A.mesh.generate(3);A.option("Mesh.PartitionCreateTopology",1)
        A.mesh.partition(2,[601:607...,501,502],[1,1,1,1,2,2,2,1,2])
        # Gmsh 4.15.2: the shared facet stays in Surface 30's child and the
        # interface between the two Regions is a new Surface carrying its own
        # copy of that triangle (element 608), bounded by a partition Curve.
        gmsh=[(1,1,[4,1,2],[609,610,611],(2,30),[1,2],Int[]),
            [(2,t,Int[],Int[],(-1,-1),Int[],Int[]) for t in 30:36]...,
            (2,37,Int[],[601],(2,30),[1],[1]),(2,38,[3],[602],(2,31),[1],Int[]),
            (2,39,Int[],[603],(2,32),[1],[-1]),(2,40,Int[],[604],(2,33),[1],Int[]),
            (2,41,[5],[605],(2,34),[2],Int[]),(2,42,Int[],[606],(2,35),[2],[1]),
            (2,43,Int[],[607],(2,36),[2],Int[]),(2,44,Int[],[608],(3,11),[1,2],[1]),
            (3,11,Int[],Int[],(-1,-1),Int[],[30,31,32,33]),
            (3,12,Int[],Int[],(-1,-1),Int[],[-30,34,35,36]),
            (3,13,Int[],[501],(3,11),[1],[37,38,39,40,44]),
            (3,14,Int[],[502],(3,12),[2],[-37,41,42,43,-44])]
        rows=[(d,t,Int.(A.mesh.get_nodes(d,t)[1]),[Int(x) for b in A.mesh.get_elements(d,t)[2] for x in b],
               A.model.get_parent(d,t),Int.(A.model.get_partitions(d,t)),
               d>0 ? [x[2] for x in A.model.get_boundary([(d,t)],false,true,false)] : Int[])
              for (d,t) in A.model.get_entities()]
        @test rows==gmsh
        A.mesh.unpartition()
        @test A.model.get_entities()==[(2,s) for s in 30:36] ∪ [(3,11),(3,12)]
    finally
        A.finalize()
    end
end

@testset "Periodic and parametric partition transport" begin
    A=Tessella.API
    try
        # Slave Surface 32 is the translated master Surface 31; every boundary
        # vertex carries a Surface UV parameter. Partition children keep the
        # link bound to the original entities (Gmsh convention) and parametric
        # rows reclassify to same-parent children.
        A.finalize();A.initialize();A.model.add("periodic prism")
        A.option("General.Terminal",0);A.option("Mesh.Renumber",0)
        for tag in 31:35;A.model.add_discrete_entity(2,tag);end
        A.model.add_discrete_entity(3,11,[31,32,33,34,35])
        A.mesh.add_nodes(2,31,[11,12,13],[0.,0.,0., 1.,0.,0., 0.,1.,0.],
            [0.,0., 1.,0., 0.,1.])
        A.mesh.add_nodes(2,32,[14,15,16],[0.,0.,1., 1.,0.,1., 0.,1.,1.],
            [0.,0., 1.,0., 0.,1.])
        A.mesh.add_elements_by_type(31,2,[631],[11,13,12])
        A.mesh.add_elements_by_type(32,2,[632],[14,15,16])
        A.mesh.add_elements_by_type(33,2,[633,634],[11,12,15, 11,15,14])
        A.mesh.add_elements_by_type(34,2,[635,636],[13,11,16, 11,14,16])
        A.mesh.add_elements_by_type(35,2,[637,638],[12,13,16, 12,16,15])
        A.mesh.add_elements_by_type(11,4,[501,502,503],
            [11,12,13,16, 11,12,16,15, 11,14,15,16])
        A.mesh.generate(3);A.option("Mesh.PartitionCreateTopology",1)
        # The file keeps the surface parameters only with Mesh.SaveParametric.
        A.OPTIONS["Mesh.SaveParametric"]=1.0
        path=joinpath(mktempdir(),"prism.msh");A.write(path)
        lines=readlines(path)
        append!(lines,["\$Periodic","1","2 32 31","16",
            "1.0 0.0 0.0 0.0 0.0 1.0 0.0 0.0 0.0 0.0 1.0 -1.0 0.0 0.0 0.0 1.0",
            "3","14 11","15 12","16 13","\$EndPeriodic"])
        append!(lines, ["\$NodeData", "1", "\"temperature\"", "1", "0.0", "3", "0", "1", "3",
                        "11 0.01", "13 0.03", "16 0.06", "\$EndNodeData",
                        "\$ElementData", "1", "\"field\"", "1", "0.0", "3", "0", "1", "2",
                        "501 9", "631 17", "\$EndElementData"])
        write(path,join(lines,"\n")*"\n")
        A.model.add("imported periodic prism");A.open(path);rm(path)
        function check_transport()
            pairs = A.mesh.get_periodic_nodes(2, 32)
            @test sort(collect(zip(pairs.slave_nodes, pairs.master_nodes))) ==
                  [(14, 11), (15, 12), (16, 13)]
            mesh = A._cached_mesh_locked("test")
            node_data, cell_data = mesh.data_sections
            nodes = mesh.entity_data.external_node_tags
            cells = vcat(mesh.entity_data.external_element_tags...)
            @test Dict(zip(nodes[node_data.nodes], node_data.values)) ==
                  Dict(11 => 0.01, 13 => 0.03, 16 => 0.06)
            @test Dict(zip(cells[cell_data.elements], cell_data.values)) ==
                  Dict(501 => 9.0, 631 => 17.0)
        end
        check_transport()
        A.mesh.partition(2,[631:638...,501,502,503],
            Int32[1,1,2,1,1,1,1,2,1,2,1])
        check_transport()
        link=only(A._cached_mesh_locked("test").periodic_links)
        @test (link.dim,link.slave_entity,link.master_entity)==(2,32,31) &&
            length(link.slave_nodes)==3
        @test Tessella.validate(A.mesh.get()).ok
        # Gmsh 4.15.2 moves four surface vertices onto interface curves.
        # getNodes on those curves exposes u, while getNode keeps (u, v).
        uv = [[0.0, 0.0], [1.0, 0.0], [0.0, 1.0]]
        @test [A.mesh.get_node(t)[2] for t in 11:16] == vcat(uv, uv)
        @test [A.mesh.get_nodes(1, t)[3] for t in 1:2] == [[0.0, 1.0], [0.0, 1.0]]
        A.mesh.unpartition()
        check_transport()
        @test length(A._cached_mesh_locked("test").periodic_links)==1
        @test count(!isnothing, A._cached_mesh_locked("test").entity_data.node_parametric) == 6
        @test [A.mesh.get_node(t)[2] for t in 11:16] == vcat(uv, uv)
        @test A.mesh.get_nodes(2, 31)[3] == [0.0, 0.0, 0.0, 1.0, 1.0, 0.0]
        @test A.mesh.get_nodes(2, 32)[3] == [0.0, 0.0, 1.0, 0.0, 0.0, 1.0]
    finally
        A.finalize()
    end
end
