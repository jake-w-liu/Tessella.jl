module DiscreteSurfaceGeometryTest

using Test
using Tessella

const G = Tessella.gmsh

node_count() = length(G.model.mesh.getNodes()[1])

function remesh(per_turn)
    G.option.setNumber("Mesh.MeshSizeFromCurvature", per_turn)
    G.model.mesh.generate(2)
    return node_count()
end

# A quarter cylinder of radius 0.5 as an STL, divided at its sharp edges.
@testset "A classified STL keeps the shape it was measured from" begin
    mktempdir() do directory
        G.initialize()
        try
            G.option.setNumber("General.Terminal", 0)
            G.option.setNumber("Mesh.MeshSizeMax", 0.08)
            G.model.occ.addCylinder(0, 0, 0, 0, 0, 1, 0.5, 1, pi / 2)
            G.model.occ.synchronize()
            G.model.mesh.generate(2)
            stl = joinpath(directory, "quarter.stl")
            G.write(stl)
            G.clear()
            G.option.setNumber("Mesh.MeshSizeMax", 0.5)
            G.merge(stl)
            G.model.mesh.classifySurfaces(pi / 6, true, false)
            G.model.mesh.createGeometry()
            faces = last.(G.model.getEntities(2))
            @test length(faces) == 5

            # One face is curved, with 1/r around the axis and 0 along it.
            middles = [sum(G.model.getParametrizationBounds(2, f)) / 2 for f in faces]
            curved = only(f for (f, uv) in zip(faces, middles)
                          if only(G.model.getCurvature(2, f, uv)) > 1)
            largest, smallest, around, along =
                G.model.getPrincipalCurvatures(curved, middles[findfirst(==(curved), faces)])
            @test only(largest) ≈ 2 rtol=0.02
            @test only(smallest) ≈ 0 atol=0.02
            @test abs(along[3]) ≈ 1 atol=0.02
            @test abs(around[3]) ≈ 0 atol=0.02

            # So the curvature sizes the mesh, also on the straight edges of that
            # face, and the shape goes with the file.
            # Gmsh 4.15.2 gives 238 and 620 nodes on its own STL of this shape.
            coarse = remesh(0)
            fine = remesh(8)
            @test 200 < coarse < 280
            @test 520 < fine < 720
            uprights = [e for (_, e) in G.model.getEntities(1)
                        if curved in G.model.getAdjacencies(1, e)[1] &&
                           (box = G.model.getBoundingBox(1, e); box[6] - box[3] > 0.9)]
            @test length(uprights) == 2
            @test all(e -> length(G.model.mesh.getNodes(1, e)[1]) > 9, uprights)
            for binary in (0, 1)
                file = joinpath(directory, "made$binary.msh")
                G.option.setNumber("Mesh.Binary", binary)
                G.write(file)
                G.clear()
                G.open(file)
                @test remesh(8) ≈ fine rtol=0.05
                @test remesh(0) ≈ coarse rtol=0.05
            end
            text = read(joinpath(directory, "made0.msh"), String)
            @test occursin("\$Parametrizations\n9 5\n", text)
            G.option.setNumber("Mesh.IgnoreParametrization", 1)
            G.clear()
            G.open(joinpath(directory, "made0.msh"))
            @test G.model.getCurvature(2, curved, [0.0, 0.0]) == [0.0]      # as Gmsh

            # A damaged section is an error, not a guess.
            G.option.setNumber("Mesh.IgnoreParametrization", 0)
            for damaged in (replace(text, "\$Parametrizations\n9 5\n" => "\$Parametrizations\n9 6\n"),
                            replace(text, "\$Parametrizations\n9 5\n" => "\$Parametrizations\n9 x\n"))
                file = joinpath(directory, "damaged.msh")
                write(file, damaged)
                G.clear()
                @test_throws ArgumentError G.open(file)
            end
        finally
            G.finalize()
        end
    end
end

# 200 rings of 12 nodes, of which one ring is fixed, with uneven weights. The iteration
# that solved for the parameters of patches with more than 2000 nodes did not converge
# here. So the vessel of Gmsh's example aneurysm.py was not divided into patches.
@testset "the parameters of a long tube with uneven triangles" begin
    around, along = 12, 200; n = around * along; id(i, j) = (j - 1) * around + mod1(i, around)
    rows = Int[]; columns = Int[]; weights = Float64[]; right = zeros(n)
    for i in 1:around
        push!(rows, i); push!(columns, i); push!(weights, 1.0); right[i] = sinpi(2i / around)
    end
    for j in 2:along, i in 1:around, (di, dj) in ((1, 0), (-1, 0), (0, 1), (0, -1))
        1 <= j + dj <= along || continue
        weight = exp(sin(1.7id(i, j) + 2.9di + 4.1dj))
        append!(rows, (id(i, j), id(i, j))); append!(columns, (id(i + di, j + dj), id(i, j))); append!(weights, (-weight, weight))
    end
    u, v = Tessella.Model._discrete_face_linear_solve(n, rows, columns, weights, right, 2right)
    residual = -right
    foreach(k -> residual[rows[k]] += weights[k] * u[columns[k]], eachindex(rows))
    @test maximum(abs, residual) < 1e-12 && v ≈ 2u
    @test maximum(abs, u) <= 1          # each node lies between its neighbours
end

end # module
