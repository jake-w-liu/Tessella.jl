module GeoDiscreteSTLVolumeTest

using Test, Tessella

const API = Tessella.API

# examples/simple_geo/sphere-discrete.geo: a Volume bounded by a merged,
# closed STL surface, which has no boundary curves. Gmsh 4.15.2 keeps the STL
# triangles through generate(1) and generate(2) and fills the volume in
# generate(3); the counts below are Gmsh's for this cube (each face split into
# four triangles about its centre).
function cube_stl(path)
    corners = [(x, y, z) for x in (0, 1) for y in (0, 1) for z in (0, 1)]
    faces = ((1, 2, 4, 3), (5, 7, 8, 6), (1, 5, 6, 2), (3, 4, 8, 7), (1, 3, 7, 5), (2, 6, 8, 4))
    open(path, "w") do io
        println(io, "solid cube")
        for f in faces
            q = [corners[i] for i in f]
            c = ntuple(k -> sum(v[k] for v in q) / 4, 3)
            for i in 1:4
                println(io, " facet normal 0 0 0\n  outer loop")
                for p in (q[i], q[mod1(i + 1, 4)], c)
                    println(io, "   vertex ", p[1], " ", p[2], " ", p[3])
                end
                println(io, "  endloop\n endfacet")
            end
        end
        println(io, "endsolid cube")
    end
end

count_cells(dim) = (b = API.mesh.get_elements(dim)[2]; isempty(b) ? 0 : sum(length, b))

@testset "Volume bounded by a merged closed STL surface" begin
    mktempdir() do dir
        cube_stl(joinpath(dir, "cube.stl"))
        write(joinpath(dir, "cube.geo"),
              "Merge \"cube.stl\";\nSurface Loop(1) = {1};\nVolume(1) = {1};\n")
        API.initialize()
        try
            API.option("General.Terminal", 0)
            API.open(joinpath(dir, "cube.geo"))
            @test API.model.get_entities() == [(2, 1), (3, 1)]
            @test collect(API.model.get_bounding_box(3, 1)) ≈ [0, 0, 0, 1, 1, 1]
            for dim in 1:2
                API.mesh.generate(dim)
                @test length(API.mesh.get_nodes()[1]) == 14
                @test (count_cells(2), count_cells(3)) == (24, 0)
            end
            API.mesh.generate(3)
            @test length(API.mesh.get_nodes()[1]) == 14
            @test (count_cells(2), count_cells(3)) == (24, 24)
        finally
            API.finalize()
        end
    end
end


# Gmsh's readSTL parses with sscanf("%lf"); its Windows build rounds through
# the 80-bit long double, so "-0.529113" (sphere-surf.stl, node 16) reads as
# -0.5291129999999999 there and as -0.529113 elsewhere.
@testset "STL coordinates parse like Gmsh's sscanf" begin
    mktempdir() do dir
        path = joinpath(dir, "one.stl")
        write(path, """solid one
 facet normal 0 0 1
  outer loop
   vertex -0.529113 0.222735 0.818799
   vertex 1 0 0
   vertex 0 1 0
  endloop
 endfacet
endsolid one
""")
        API.initialize()
        try
            API.option("General.Terminal", 0)
            API.open(path)
            x = API.mesh.get_nodes()[2][1]
            @test x == (Sys.iswindows() ? -0.5291129999999999 : -0.529113)
        finally
            API.finalize()
        end
    end
end

# Gmsh's readSTL makes a node per facet corner, numbered in file order, and
# keeps the first one at each position: two facets sharing an edge give
# nodes 1, 2, 3 and 6 (Gmsh 4.15.2).
@testset "STL nodes are numbered by their first facet corner" begin
    mktempdir() do dir
        path = joinpath(dir, "two.stl")
        facet(a, b, c) = " facet normal 0 0 1\n  outer loop\n" *
            join(("   vertex $(p[1]) $(p[2]) 0\n" for p in (a, b, c))) * "  endloop\n endfacet\n"
        write(path, "solid two\n" * facet((0, 0), (1, 0), (1, 1)) * facet((0, 0), (1, 1), (0, 1)) * "endsolid two\n")
        API.initialize()
        try
            API.option("General.Terminal", 0)
            API.open(path)
            @test Int.(API.mesh.get_nodes()[1]) == [1, 2, 3, 6]
            @test Int.(API.mesh.get_elements(2)[3][1]) == [1, 2, 3, 1, 3, 6]
        finally
            API.finalize()
        end
    end
end

# Mesh node tags are UInt64 (Gmsh's std::size_t): orienting a discrete Volume
# whose nodes are numbered beyond typemax(Int32) keeps their labels. With a
# tetrahedron in the Volume, Gmsh 4.15.2 reverses the four inward triangles
# (1,2,3) -> (1,3,2) and so on, which makes them outward.
@testset "outward orientation keeps node labels beyond Int32" begin
    M = Tessella.Model
    model = M.GeoModel()
    M.add_discrete_entity!(model, 2, 1)
    M.add_discrete_entity!(model, 3, 1, [(2, 1)])
    labels = UInt64(3_000_000_000) .+ UInt64[1, 2, 3, 4]
    points = Dict(zip(labels, ((0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0))))
    M.add_discrete_nodes!(model, 2, 1, labels, [0.0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1])
    inward = ((1, 2, 3), (1, 4, 2), (2, 4, 3), (1, 3, 4))
    M.add_discrete_elements!(model, 2, 1, [2], [UInt64[11, 12, 13, 14]],
                             [UInt64[labels[i] for face in inward for i in face]])
    M.add_discrete_elements!(model, 3, 1, [4], [UInt64[21]], [labels])
    M.set_outward_orientation!(model, 1)
    record = model.discrete[(2, 1)]
    @test record.element_tags == UInt64[11, 12, 13, 14]
    for (nodes, (i, j, k)) in zip(record.element_nodes, inward)
        @test collect(nodes) == labels[[i, k, j]]
        a, b, c = (points[node] for node in nodes)
        u = b .- a; v = c .- a
        normal = (u[2] * v[3] - u[3] * v[2], u[3] * v[1] - u[1] * v[3], u[1] * v[2] - u[2] * v[1])
        outward = (a .+ b .+ c) ./ 3 .- 0.25
        @test sum(normal .* outward) > 0
    end
end

# `GModel::readSTL` numbers a merged surface `getMaxElementaryNumber(2) + 1`
# (Gmsh 4.15.2: after Plane Surface(5) the STL becomes Surface 6).
@testset "GEO Merge of an STL takes the next Surface tag" begin
    mktempdir() do dir
        write(joinpath(dir, "tri.stl"), """
            solid t
            facet normal 0 0 1
            outer loop
            vertex 5 0 0
            vertex 6 0 0
            vertex 5 1 0
            endloop
            endfacet
            endsolid t
            """)
        geo = joinpath(dir, "merge.geo")
        write(geo, """
            Point(1)={0,0,0,0.5}; Point(2)={1,0,0,0.5}; Point(3)={1,1,0,0.5};
            Line(1)={1,2}; Line(2)={2,3}; Line(3)={3,1};
            Curve Loop(1)={1,2,3}; Plane Surface(5)={1};
            Merge "tri.stl";
            """)
        API.initialize()
        try
            API.option("General.Terminal", 0)
            API.open(geo)
            @test API.model.get_entities(2) == [(2, 5), (2, 6)]
        finally
            API.finalize()
        end
    end
end
end
