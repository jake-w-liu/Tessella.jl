module TransfiniteSpherePatchUVTest

using Test
import Tessella

# A transfinite ruled `Surface` bounded by four circle arcs (a sphere patch,
# as in Gmsh's examples/simple_geo/transfinite.geo). Gmsh's
# `meshGFaceTransfinite` interpolates the boundary nodes' (u,v) with
# `TRAN_QUA` on the averaged-chord grid and evaluates the surface there; the
# node keeps that (u,v). Values from the Gmsh 4.15.2 Python wheel,
# `getNodes(2,34,false,true)` after `generate(2)`.
const GEO = """
Point(1) = {0,0,0,1};
Point(102) = {0.5,0.5,-0.5,1};
Point(103) = {-0.5,0.5,-0.5,1};
Point(104) = {-0.5,-0.5,-0.5,1};
Point(105) = {0.5,-0.5,-0.5,1};
Circle(29) = {103,1,102};
Circle(30) = {102,1,105};
Circle(31) = {105,1,104};
Circle(32) = {104,1,103};
Curve Loop(33) = {29,30,31,32};
Surface(34) = {33};
Transfinite Curve {29,30,31,32} = 6;
Transfinite Surface {34};
"""

const GMSH = Dict(
    22 => ((-0.3773264217633827, 0.3773264225296891, -0.6820920335997103),
           (0.2000000004286539, 0.19999999987351236)),
    27 => ((-0.15007141952232753, 0.15007142015711514, -0.8396172567870316),
           (0.40000000026680405, 0.3999999998481142)),
    32 => ((0.15007141952232775, -0.15007142015711514, -0.8396172567870316),
           (0.5999999997331961, 0.6000000001518858)),
    37 => ((0.37732642176338266, -0.3773264225296891, -0.6820920335997103),
           (0.799999999571346, 0.8000000001264875)))

@testset "Transfinite sphere patch keeps its interpolated (u,v)" begin
    A = Tessella.API
    path = tempname() * ".geo"
    write(path, GEO)
    A.initialize()
    try
        A.option("General.Terminal", 0)
        A.open(path)
        A.mesh.generate(2)
        tags, xyz, uv = A.mesh.get_nodes(2, 34, false, true)
        @test length(tags) == 16
        # The boundary parameters come from the circles' transfinite node
        # law (a quadrature through sin/cos): Gmsh's bits on Windows x86-64.
        # Elsewhere Tessella follows the platform's libm, which moves these
        # values by up to about 1e-10 (glibc, measured 2026-11-30).
        exact = Sys.iswindows() && Sys.ARCH === :x86_64
        uv_tol, xyz_tol = exact ? (0.0, 1e-14) : (1e-9, 1e-9)
        for (tag, (point, param)) in GMSH
            k = findfirst(==(UInt64(tag)), tags)
            @test k !== nothing
            got_uv = (uv[2k-1], uv[2k])
            exact ? (@test got_uv == param) :
                (@test all(abs.(got_uv .- param) .<= uv_tol))
            # The surface evaluated at that (u,v), not a point whose (u,v)
            # is recovered afterwards (that point was 1e-9 away from Gmsh's).
            @test all(abs.((xyz[3k-2], xyz[3k-1], xyz[3k]) .- point) .<= xyz_tol)
        end
    finally
        A.finalize()
        rm(path; force=true)
    end
end

end
