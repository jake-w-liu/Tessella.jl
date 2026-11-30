module GmshMeshAdaptCurveGradingTest

using Test, Tessella

const API = Tessella.API

# meshGEdge integrates a Curve with the directional `F_Lc_aniso` only when the
# global Mesh.Algorithm is 7 (BAMG); a per-Surface MeshAdapt keeps the scalar
# `F_Lc`. tutorials/t5.geo's `MeshAlgorithm Surface {31, 35} = 1` had moved
# Line 5 onto the directional primitive (first node 0.1 instead of
# 0.10000000000041645; Plane Surface 27: 188 triangles, Gmsh 190). Expected
# values from the Gmsh 4.15.2 Python wheel; built-in Lines take no
# transcendental functions, so the parameters are pinned exactly.
const GEO = """
Point(1) = {1, 1, 0, 0.1}; Point(2) = {1, 0, 0, 0.1};
Point(3) = {2, 0, 0, 0.1}; Point(4) = {2, 1, 0, 0.1};
Line(1) = {1, 2}; Line(2) = {2, 3}; Line(3) = {3, 4}; Line(4) = {4, 1};
Curve Loop(1) = {1, 2, 3, 4}; Plane Surface(1) = {1};
MeshAlgorithm Surface {1} = 1;
"""

@testset "a per-Surface MeshAdapt keeps meshGEdge's scalar grading" begin
    path = tempname() * ".geo"
    write(path, GEO)
    API.initialize()
    try
        API.option("General.Terminal", 0)
        API.open(path)
        API.mesh.generate(2)
        _, _, par = API.mesh.get_nodes(1, 1, false, true)
        @test par == [0.10000000000041645, 0.2000000000000002, 0.29999999999930665,
                      0.39999999999861313, 0.4999999999979413, 0.5999999999983356,
                      0.6999999999987517, 0.7999999999991678, 0.899999999999584]
        ntri = sum(length, API.mesh.get_elements(2, 1)[2]; init=0)
        if Sys.ARCH === :x86_64
            @test ntri == 284
            @test length(API.mesh.get_nodes()[1]) == 163
        else
            @test abs(ntri - 284) <= 6
        end
    finally
        API.finalize()
        rm(path; force=true)
    end
end

end # module
