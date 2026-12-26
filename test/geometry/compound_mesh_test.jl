# Compound Curves and Surfaces: the members are meshed finely and become the
# geometry of one discrete entity (first tag + 100000), which is meshed as a
# whole. All numbers are those of Gmsh 4.15.2.
module CompoundMeshTest
using LinearAlgebra, Test, Tessella

const FOLD = """
    Point(1)={0,0,0,0.3}; Point(2)={1,0,0,0.3}; Point(3)={1,1,0,0.3}; Point(4)={0,1,0,0.3};
    Point(5)={2,0,0.6,0.3}; Point(6)={2,1,0.6,0.3}; Point(7)={0.4,0.5,0,0.05};
    Point(8)={1.3,0.3,0.18,0.1}; Point(9)={1.7,0.7,0.42,0.1};
    Line(1)={1,2}; Line(2)={2,3}; Line(3)={3,4}; Line(4)={4,1};
    Line(5)={2,5}; Line(6)={5,6}; Line(7)={6,3}; Line(8)={8,9};
    Curve Loop(1)={1,2,3,4}; Plane Surface(1)={1};
    Curve Loop(2)={5,6,7,-2}; Plane Surface(2)={2};
    Point{7} In Surface{1};
    Curve{8} In Surface{2};
    Compound Curve{1,5};
    Compound Surface{1,2};
    Physical Curve(10)={1,5};
    Physical Surface(11)={1,2};
    """
const DISK = """
    Point(1)={0,0,0,0.2}; Point(2)={1,0,0,0.2}; Point(3)={0,1,0,0.2};
    Point(4)={-1,0,0,0.2}; Point(5)={0,-1,0,0.2};
    Circle(1)={2,1,3}; Circle(2)={3,1,4}; Circle(3)={4,1,5}; Circle(4)={5,1,2};
    Curve Loop(1)={1,2,3,4}; Plane Surface(1)={1};
    Compound Curve{1,2,3,4};
    Compound Surface{1};
    """
const HALF_CYLINDER = """
    SetFactory("OpenCASCADE");
    Cylinder(1)={0,0,0,0,0,1,0.4,Pi};
    Mesh.MeshSizeMax=0.2;
    Compound Surface{1,4};
    """

function meshed(f, source, dim; options...)
    G = Tessella.gmsh
    path = tempname() * ".geo"
    write(path, source * "\n")
    G.initialize()
    try
        G.option.setNumber("General.Terminal", 0)
        G.open(path)
        for (name, value) in options
            G.option.setNumber("Mesh.$name", value)
        end
        G.model.mesh.generate(dim)
        f(G)
    finally
        G.finalize()
        rm(path; force = true)
    end
end
nodes(G) = length(G.model.mesh.getNodes()[1])
cells(G, dim, tag) = sum(length, G.model.mesh.getElements(dim, tag)[2]; init = 0)

@testset "compounds" begin
    # source, options, nodes, cells of the Surfaces 1 and 2 together, of 100001
    for (source, options, count, members, whole) in (
            (FOLD, (;), 134, 208, 0),
            (FOLD, (; Algorithm = 5), 147, 234, 0),
            (FOLD, (; Algorithm = 1), 120, 180, 0),
            (FOLD, (; CompoundClassify = 0), 174, 115, 208),
            (FOLD, (; CompoundMeshSizeFactor = 0.3), 151, 222, 0),
            (FOLD, (; RecombineAll = 1), 151, 122, 0),
            (FOLD, (; ElementOrder = 2), 477, 208, 0),
            (DISK, (;), 187, 212, 0))
        meshed(source, 2; options...) do G
            @test nodes(G) == count
            @test sum(cells(G, 2, t) for t in 1:2 if (2, t) in G.model.getEntities(2)) == members
            @test cells(G, 2, 100001) == whole
        end
    end

    meshed(FOLD, 2) do G
        # The Curves keep their fine lines, their group goes to the compound.
        @test [cells(G, 1, t) for t in (1, 5, 100001)] == [7, 8, 8]
        @test G.model.getEntitiesForPhysicalGroup(1, 10) == [100001]
        @test sort(G.model.getEntitiesForPhysicalGroup(2, 11)) == [1, 2]
        @test sort(abs.(last.(G.model.getBoundary([(2, 100001)], false, false)))) == [3, 4, 6, 7, 100001]
        # No line of the Curve between the members is left in the mesh.
        between = Set(G.model.mesh.getNodes(1, 2)[1])
        used = Set(G.model.mesh.getElements(2)[3][1])
        @test !isempty(between) && isdisjoint(between, used)
        # Each member keeps its orientation.
        tags, xyz, _ = G.model.mesh.getNodes()
        point = Dict(tag => xyz[3i-2:3i] for (i, tag) in enumerate(tags))
        for (surface, normal) in ((1, [0, 0, 1]), (2, [-0.6, 0, 1]))
            for c in Iterators.partition(only(G.model.mesh.getElements(2, surface)[3]), 3)
                @test cross(point[c[2]] - point[c[1]], point[c[3]] - point[c[1]])' * normal > 0
            end
        end
        G.model.mesh.generate(2)
        @test nodes(G) == 134
    end

    # Gmsh meshes the Volumes of a compound one by one.
    boxes = "SetFactory(\"OpenCASCADE\"); Box(1)={0,0,0,1,1,1}; Box(2)={1,0,0,1,1,1}; Coherence; Mesh.MeshSizeMax=0.5;"
    counts = [meshed(nodes, boxes * text, 3) for text in ("", " General.NumThreads=2; Compound Volume{1,2};")]
    @test counts[1] == counts[2]

    # The volume sees the cells of the compound, not the Curve inside it. The last bit of
    # the radius moves the counts by 4 percent (241 to 250, 390 to 403).
    for (classify, count) in ((1, 249), (0, 399))
        meshed(HALF_CYLINDER, 3; CompoundClassify = classify) do G
            @test isapprox(nodes(G), count; rtol = 0.05)
            volume = sum(G.model.mesh.getElementQualities(G.model.mesh.getElements(3, 1)[2][1], "volume"))
            @test isapprox(volume, 0.08pi; rtol = 0.03)
        end
    end
end
end
