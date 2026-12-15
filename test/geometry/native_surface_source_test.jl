module NativeSurfaceSourceChecks
using Test, Tessella
const M=Tessella.Model

# The plane producer rewrites its boundary segments into chains when a
# source vertex lies on a segment (`_gmsh_native_surface_split_constraints!`)
# or a periodic relation forces a parameter into one. Both rewrites used to
# run on every face and reproduce the segment lists they were given, at about
# twenty heap objects per boundary segment. They are now entered only when
# there is something to insert; these checks pin the decision and that the
# rewrite itself is unchanged.
@testset "segment rewrites run only when a vertex must be inserted" begin
    function square()
        source=M._ModelSurfaceSource()
        for (row,(x,y)) in enumerate(((0.0,0.0),(1.0,0.0),(1.0,1.0),(0.0,1.0)))
            push!(source.x,x);push!(source.y,y);push!(source.tags,UInt64(row))
            push!(source.owners,(0,Int32(row)));push!(source.parameters,nothing)
            push!(source.world,(x,y,0.0));source.positions[UInt64(row)]=row
        end
        for (a,b) in ((1,2),(2,3),(3,4),(4,1))
            push!(source.segments,(a,b,a));push!(source.boundaries,(a,b))
        end
        return source
    end
    scratch=Tessella.Mesh2D._GmshOrientScratch()

    plain=square()
    @test !M._gmsh_native_surface_split_needed(plain,scratch)
    @test M._gmsh_native_surface_split_constraints!(plain)===nothing
    @test plain.segments==[(1,2,1),(2,3,2),(3,4,3),(4,1,4)]
    @test plain.boundaries==[(1,2),(2,3),(3,4),(4,1)]

    # A fifth vertex in the middle of the first segment splits it; one inside
    # the square, on no segment, does not.
    inside=square()
    push!(inside.x,0.5);push!(inside.y,0.5)
    @test !M._gmsh_native_surface_split_needed(inside,scratch)
    onsegment=square()
    push!(onsegment.x,0.25);push!(onsegment.y,0.0)
    @test M._gmsh_native_surface_split_needed(onsegment,scratch)
    M._gmsh_native_surface_split_constraints!(onsegment)
    @test onsegment.segments==[(1,5,1),(5,2,1),(2,3,2),(3,4,3),(4,1,4)]
    @test onsegment.boundaries==[(1,5),(5,2),(2,3),(3,4),(4,1)]

    # Compiled, the look-ahead allocates nothing (the suite runs interpreted,
    # where every call allocates).
    if Base.JLOptions().compile_enabled==1
        M._gmsh_native_surface_split_needed(plain,scratch)
        @test (@allocated M._gmsh_native_surface_split_needed(plain,scratch))==0
    end
end

@testset "embedded Line coverage uses exact sheet edges and Point rows" begin
    # Rows 2 and 3 are distinct embedded Points on the diagonal. Row 5
    # shares row 2's coordinates but has no incidence on this sheet.
    mesh=Mesh([0.0 0.25 0.75 1.0 0.25;
               1.0 0.75 0.25 0.0 0.75;
               0.5 0.5 0.5 0.5 0.5])
    edges=Set{Tuple{Int32,Int32}}(((1,2),(2,3),(3,4)))
    chain=M._model_sheet_line_chain
    @test chain(mesh,(1,4),[3,2],edges)==[1,2,3,4]
    @test chain(mesh,(4,1),[2,3],edges)==[4,3,2,1]
    @test chain(mesh,(1,4),[2],edges)===nothing
    @test chain(mesh,(1,4),[5,3],edges)===nothing
    @test chain(mesh,(1,4),[2,3,5],edges)===nothing
    @test chain(mesh,(1,4),[2,3],setdiff(edges,[(2,3)]))===nothing
    mesh.coords[3,2]=nextfloat(0.5)
    @test chain(mesh,(1,4),[2,3],edges)===nothing
end

@testset "a boundary face can carry an independently meshed Line" begin
    mktempdir() do dir
        input=joinpath(dir,"boundary.geo")
        output=joinpath(dir,"boundary.msh")
        write(input,"""
            Point(1)={0,0,0,1}; Point(2)={1,0,0,1};
            Point(3)={0,1,0,1}; Point(4)={0,0,1,1};
            Line(1)={1,2}; Line(2)={2,3}; Line(3)={3,1};
            Line(4)={1,4}; Line(5)={2,4}; Line(6)={3,4};
            Curve Loop(1)={1,2,3}; Curve Loop(2)={1,5,-4};
            Curve Loop(3)={2,6,-5}; Curve Loop(4)={3,4,-6};
            Plane Surface(1)={1}; Plane Surface(2)={2};
            Plane Surface(3)={3}; Plane Surface(4)={4};
            Surface Loop(1)={1,2,3,4}; Volume(1)={1};
            Point(5)={0.125,0.125,0,1}; Point(6)={0.375,0.125,0,1};
            Point(7)={0.25,0.125,0,1}; Line(7)={5,6};
            Point{7} In Surface{1}; Line{7} In Surface{1};
            Physical Point(73)={5,6,7}; Physical Curve(74)={7};
            Physical Surface(71)={1,2,3,4}; Physical Volume(72)={1};
            """)
        @test Tessella.CLI.main([input,"-3","-o",output])==output
        mesh=read_mixed_msh(output)
        @test validate(mesh).ok
        data=mesh.entity_data
        a,b,mid=(only(findall(==((0,Int32(tag))),data.node_entities)) for tag in (5,6,7))
        @test only(block.nodes for block in mesh.blocks if block.msh==1)==reshape([a,b],2,1)
        faces=only(block.nodes for block in mesh.blocks if block.msh==2)
        tets=only(block.nodes for block in mesh.blocks if block.msh==4)
        for endpoint in (a,b)
            @test count(face->endpoint in face && mid in face,eachcol(faces))==2
            @test any(cell->endpoint in cell && mid in cell,eachcol(tets))
        end
        @test sum(Tessella.MeshTypes.tet_volume(
            (Tuple(mesh.coords[:,i]) for i in cell)...) for cell in eachcol(tets))≈1/6 atol=1e-14
    end
end
end
