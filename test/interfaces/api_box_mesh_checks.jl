module ApiBoxMeshChecks
using Test, Tessella
using Tessella.MeshTypes: mesh_crc, node, tet_signed_volume, validate

# Gmsh 4.15.2, using the built-in construction in api_add_box_geo_construction_test.
# For the volume-only Mesh, compact the rows used by tetrahedra in public node
# order. The full model also retains disconnected points or the first shell.
const CASES = (
    unit=(1, 343, 343, 540, 1138, 540,
        "3ad4658933749d8cb27afc3779363284d5de4ff8fec668bea65670b0fbc2a60f"),
    extra_points=(1, 345, 343, 540, 1138, 540,
        "28c67a9ac9d014d8d26abacbf9d45f02099d2c9988ca7e5ade38321ecfd571ae"),
    retained_shell=(2, 278, 144, 528, 384, 264,
        "4ce781189639b8f3260095268eae9fa0f3cbaec16c6911ce8492e785114b1a4d"))

function check(mesh, scenario, crc=mesh_crc(mesh))
    volume, total_nodes, active_nodes, triangles, tetrahedra, boundary, digest = CASES[scenario]
    api = Tessella.API
    tags, xyz, _ = api.mesh.get_nodes()
    types, _, nodes = api.mesh.get_elements(3, volume)
    @test types == [4]
    @test length(tags) == total_nodes
    @test sum(length, api.mesh.get_elements(2)[2]) == triangles
    @test api.model.get_entities(3) == [(3, volume)]
    @test isempty(api.model.get_physical_groups())
    @test all(iszero, mesh.tet_tag)
    @test (crc.n_nodes, crc.n_tets, crc.n_boundary_faces) == (active_nodes, tetrahedra, boundary)
    x = scenario == :retained_shell ? 2.0 : 0.0
    @test crc.bbox == ((x, 0.0, 0.0), (x+1, 1.0, 1.0))
    @test validate(mesh).ok
    used = Set(only(nodes))
    rows = findall(in(used), tags)
    @test mesh.coords == reshape(xyz, 3, :)[:, rows]
    @test tags[rows][vec(mesh.tets)] == only(nodes)
    volumes = [tet_signed_volume(ntuple(i -> node(mesh, cell[i]), 4)...) for cell in eachcol(mesh.tets)]
    @test minimum(volumes) > 0
    @test sum(volumes) ≈ 1.0 atol=1e-12
    cached = api.mesh.get()
    @test cached.coords == mesh.coords
    @test cached.tets == mesh.tets
    if Sys.iswindows() && Sys.ARCH === :x86_64
        @test crc.sha == digest
    end
end
end
