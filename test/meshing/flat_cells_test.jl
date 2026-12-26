module FlatCellsTest
using Test
using Tessella
using Tessella: Mesh, validate
const M3 = Tessella.Mesh3D
const gmsh = Tessella.gmsh

quality(mesh) = minimum(t -> M3._gopt_gamma((Tuple(mesh.coords[:, n]) for n in t)...)[1], eachcol(mesh.tets))
volume(mesh) = sum(eachcol(mesh.tets)) do t
    a, b, c, d = (mesh.coords[:, n] for n in t)
    abs(sum((b - a) .* [(c-a)[2] * (d-a)[3] - (c-a)[3] * (d-a)[2], (c-a)[3] * (d-a)[1] - (c-a)[1] * (d-a)[3], (c-a)[1] * (d-a)[2] - (c-a)[2] * (d-a)[1]])) / 6
end

# A flat cell between the diagonals of a square, with two cells above and two below.
const SQUARE = Mesh([1.0 -1 0 0 0 0; 0 0 1 -1 0 0; 0 0 1e-6 1e-6 1 -1];
    tets=Int32[1 1 1 3 3; 2 2 2 4 4; 3 3 4 1 2; 4 6 6 5 5])

@testset "a flat cell gives way to a star around a new node" begin
    @test quality(SQUARE) < 1e-4
    result = M3._replace_flat_tetrahedra(SQUARE)
    @test result.rows == [1:6; 0]                    # one new node behind the others
    @test validate(result.mesh).ok
    @test quality(result.mesh) > 0.3
    @test volume(result.mesh) ≈ volume(SQUARE) rtol = 1e-5
    @test allunique(result.element_numbers) && maximum(result.element_numbers) == result.element_high_water
    # an embedded edge or face of the flat cell stays, so here nothing can be done
    @test M3._replace_flat_tetrahedra(SQUARE; embedded_edges=Set([(Int32(1), Int32(2)), (Int32(3), Int32(4))])).rows == 1:6
    @test M3._replace_flat_tetrahedra(SQUARE; limit=1e-9).rows == 1:6
end

# Gmsh's cells between the two sides of this plate go down to 0.0002 for some sizes.
@testset "no flat cells in a plate, size $size" for size in (0.2, 0.21)
    gmsh.initialize()
    try
        gmsh.option.setNumber("General.Terminal", 0); gmsh.option.setNumber("Mesh.MeshSizeMax", size)
        plate = gmsh.model.occ.addBox(-2, -2, -0.192, 4, 4, 0.255)
        gmsh.model.occ.rotate([(3, plate)], 0, 0, 0, 0.375, 0.677, -0.952, 2.365)
        gmsh.model.occ.synchronize()
        gmsh.model.mesh.generate(3)
        tags = gmsh.model.mesh.getElements(3, plate)[2][1]
        @test minimum(gmsh.model.mesh.getElementQualities(tags, "gamma")) > 0.1
        @test sum(gmsh.model.mesh.getElementQualities(tags, "volume")) ≈ 4 * 4 * 0.255 rtol = 1e-9
        nodes = gmsh.model.mesh.getNodes()[1]
        @test sort(nodes) == 1:length(nodes)
        @test sort(unique(gmsh.model.mesh.getElements(3, plate)[3][1])) ⊆ nodes
    finally
        gmsh.finalize()
    end
end
end
