module GeoVolumeOptimizeTest
using Test, Tessella
using Tessella.MeshTypes: nnodes, ntets
const A = Tessella.API
const BOX = raw"""
    SetFactory("OpenCASCADE");
    Box(1) = {0,0,0,1,1,1};
    Mesh.MeshSizeMin = 0.45;
    Mesh.MeshSizeMax = 0.45;
    Mesh 3;
    """

@testset ".geo volume optimization publishes actual and geometry products" begin
    session = A.CURRENT[]
    cache = A.LAST_MESH[]
    mktempdir() do dir
        path = joinpath(dir, "box.geo")
        write(path, BOX * raw"""
            OptimizeMesh "Netgen";
            Save "optimized.msh";
            """)
        execution = execute_geo(path)
        @test isempty(execution.errors)
        mesh = execution.mesh
        @test mesh isa Mesh
        @test validate(Mesh(mesh.coords; tets=mesh.tets)).ok
        if Sys.ARCH === :x86_64
            @test (nnodes(mesh), ntets(mesh)) == (99, 294)
        else
            @test abs(nnodes(mesh)-99) <= 4 && abs(ntets(mesh)-294) <= 12
        end
        authority = execution.model.meshing.mesh_authority
        @test authority.carrier === mesh
        @test authority.mesh.coords[:,authority.carrier_rows] == mesh.coords
        @test length(authority.carrier_cells[3]) == ntets(mesh)
        volume = geo_entity_mesh(execution, 3, 1)
        @test sum(size(b.nodes,2) for b in volume.blocks if b.msh == 4) == ntets(mesh)
        @test ntets(geo_entity_mesh(execution, 3, 1; geometry=true)) == ntets(mesh)
        saved = Tessella.IO.read_msh(joinpath(dir, "optimized.msh")).mesh
        @test (nnodes(saved), ntets(saved)) == (nnodes(mesh), ntets(mesh))

        # Reuse the optimized product with renumbering disabled. The next
        # command must see the new vertex labels, including their owners.
        write(path, BOX * raw"""
            Mesh.Renumber = 0;
            OptimizeMesh "Netgen";
            Mesh.OptimizeThreshold = 0;
            OptimizeMesh "Gmsh";
            OptimizeMesh "Relocate3D";
            """)
        continued = execute_geo(path)
        @test isempty(continued.errors)
        @test ntets(continued.mesh) == ntets(mesh)
        @test nnodes(continued.mesh) == nnodes(mesh)
        @test validate(Mesh(continued.mesh.coords; tets=continued.mesh.tets)).ok
        authority = continued.model.meshing.mesh_authority
        @test authority.carrier === continued.mesh
        @test authority.mesh.coords[:,authority.carrier_rows] == continued.mesh.coords
        @test maximum(authority.mesh.entity_data.external_node_tags) > nnodes(mesh)
        @test all(>(0), authority.carrier_cells[3])
    end
    @test A.CURRENT[] === session && A.LAST_MESH[] === cache
end
end
