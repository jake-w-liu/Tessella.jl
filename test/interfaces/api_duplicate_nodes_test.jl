module APIDuplicateNodeTest
using Test, Tessella
const A=Tessella.API
@testset "Duplicate nodes use the model scale and preserve connectivity" begin
    for (shift,scale,delta,renumber) in ((0.,1.,2.5e-8,false),(0.,1.,3e-8,true),
            (1e6,1.,1e-8,true),(0.,1e-6,1e-8,true),(0.,1e-6,3e-8,false))
        A.initialize()
        try
            A.option("Mesh.Renumber",Int(renumber))
            A.model.add_discrete_entity(2,1)
            x=shift+scale
            A.mesh.add_nodes(2,1,[10,20,30,40,50,60],
                [shift,0,0, x,0,0, shift,scale,0, x+delta*scale,0,0,
                 x,scale,0, shift,scale*(1+delta),0])
            A.mesh.add_elements_by_type(1,2,[100,200],[10,20,30,40,50,60])
            merge=delta<2sqrt(2)*1e-8
            @test A.mesh.get_duplicate_nodes()==(merge ? [20,30,40,60] : Int[])
            A.mesh.remove_duplicate_nodes()
            @test isempty(A.mesh.get_duplicate_nodes())
            @test A.mesh.get_nodes()[1]==(!merge ? [10,20,30,40,50,60] :
                  renumber ? [1,2,3,4] : [10,20,30,50])
            @test A.mesh.get_elements_by_type(2)==([100,200],!merge ? [10,20,30,40,50,60] :
                  renumber ? [1,2,3,2,4,3] : [10,20,30,20,50,30])
        finally
            A.finalize()
        end
    end
    A.initialize()
    try
        A.option("Mesh.Renumber",0)
        A.model.add_discrete_entity(1,1)
        A.mesh.add_nodes(1,1,[30,20,10,40],[0.,0,0,-0.,0,0,0.,0,0,1.,0,0])
        A.mesh.add_elements_by_type(1,1,[1,2,3],[30,40,20,40,10,40])
        @test A.mesh.get_duplicate_nodes()==[10,20,30]
        A.mesh.remove_duplicate_nodes()
        @test A.mesh.get_nodes()[1]==[30,40]
        @test A.mesh.get_elements_by_type(1)[2]==[30,40,30,40,30,40]
    finally
        A.finalize()
    end
end

@testset "Coincidence uses all entities for the scale and only selected nodes for merging" begin
    A.initialize()
    try
        A.option("Mesh.Renumber",0)
        A.option("Geometry.Tolerance",1e-6)
        base=UInt64(1)<<35
        for (entity,x) in ((1,0.),(2,1e-5),(3,10.))
            A.model.add_discrete_entity(1,entity)
            A.mesh.add_nodes(1,entity,base .+ [2entity-1,2entity],[x,0.,0.,x,1.,0.])
            A.mesh.add_elements_by_type(entity,1,[entity],base .+ [2entity-1,2entity])
        end
        for generated in (false,true)
            generated && A.mesh.generate(1)
            @test isempty(A.mesh.get_duplicate_nodes([(1,1)]))
            @test A.mesh.get_duplicate_nodes()==base .+ (1:4)
            A.mesh.remove_duplicate_nodes([(1,1)])
            @test length(A.mesh.get_nodes()[1])==6
        end
        A.mesh.remove_duplicate_nodes([(1,1),(1,2)])
        @test sort(A.mesh.get_nodes()[1])==base .+ [1,2,5,6]
        @test A.mesh.get_element(2)[2]==base .+ [1,2]
        @test isempty(A.mesh.get_duplicate_nodes())
    finally
        A.finalize()
    end
end

@testset "Explicit entity order chooses representatives of overlapping boxes" begin
    for generated in (false,true), order in ((2,3,1),(3,2,1))
        A.initialize()
        try
            A.option("Mesh.Renumber",0)
            for i in 3:-1:1
                x=(i-1)*1.5e-8
                A.model.add_discrete_entity(1,i)
                A.mesh.add_nodes(1,i,[10i,10i+1],[x,0.,0.,x,1.,0.])
                A.mesh.add_elements_by_type(i,1,[i],[10i,10i+1])
            end
            generated && A.mesh.generate(1)
            selection=[(1,i) for i in order]
            # Only the middle pair overlaps both end pairs. If it is seen
            # first, both ends merge with it and all six tags are reported.
            middle=first(order)==2
            @test A.mesh.get_duplicate_nodes(selection)==
                (middle ? [10,11,20,21,30,31] : [20,21,30,31])
            A.mesh.remove_duplicate_nodes(selection)
            @test sort(A.mesh.get_nodes()[1])==(middle ? [20,21] : [10,11,30,31])
            @test A.mesh.get_element(2)[2]==(middle ? [20,21] : [30,31])
        finally
            A.finalize()
        end
    end
end

@testset "Element cleanup renumbers even when connectivity is unique" begin
    for duplicate in (false,true),renumber in (false,true)
        A.initialize()
        try
            A.option("Mesh.Renumber",Int(renumber))
            A.model.add_discrete_entity(1,1)
            A.mesh.add_nodes(1,1,[30,10,20],[0.,0.,0.,1.,0.,0.,2.,0.,0.])
            A.mesh.add_elements_by_type(1,1,duplicate ? [10,2,30] : [10,30],
                duplicate ? [30,10,10,30,10,20] : [30,10,10,20])
            A.mesh.remove_duplicate_elements()
            tags,nodes=A.mesh.get_elements_by_type(1)
            @test sort(tags)==(renumber ? [1,2] : [10,30])
            @test sort(collect.(eachcol(reshape(nodes,2,:))))==[[10,20],[30,10]]
            @test A.mesh.get_nodes()[1]==[30,10,20]
        finally
            A.finalize()
        end
    end
end

@testset "Duplicate elements preserve 64-bit node references" begin
    A.initialize()
    try
        A.option("Mesh.Renumber",0)
        A.model.add_discrete_entity(1,1)
        nodes=(UInt64(1)<<35) .+ [1,2]
        A.mesh.add_nodes(1,1,nodes,[0.,0,0,1,0,0])
        A.mesh.add_elements_by_type(1,1,[11,12],vcat(nodes,reverse(nodes)))
        @test A.mesh.get_element(12)[2]==reverse(nodes)
        A.mesh.remove_duplicate_elements()
        @test A.mesh.get_elements_by_type(1)==([11],nodes)
        @test_throws ErrorException A.mesh.get_element(12)
    finally
        A.finalize()
    end
end

end
