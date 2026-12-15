module PluginBoundaryLayerVolumeOrderChecks

using Test, Tessella
const A = Tessella.API
include("api_plugin_boundarylayer_volume_cases.jl")

@testset "Quadratic volume layers restore the order on every new support" begin
    for (text, expected, total) in ((TET, [8, 9, 10, 11, 13], 1 / 6), (HEX, [10, 12], 1.0))
        with_mesh(text) do
            A.option("Mesh.SecondOrderLinear", 1)
            A.mesh.set_order(2)
            layers("31")
            @test sort(A.mesh.get_elements()[1]) == expected
            volumes = measures()
            @test length(volumes) == 3
            @test sum(values(volumes)) ≈ total atol=1e-12
            @test A.model.get_entities_for_physical_group(3, 9) == [71]
        end
    end
end

end
