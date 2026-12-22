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


# Opposite arcs divided differently: blending their points in space puts the
# inside of the grid up to 1.4 % of the radius off the cylinder, so it is the
# parameters of the sides that are blended, for every curved patch.
@testset "transfinite patches with curved sides lie on their Surface" begin
    source="""
        Point(1)={1,0,0,1}; Point(2)={0,1,0,1}; Point(3)={0,1,2,1}; Point(4)={1,0,2,1};
        Point(5)={0,0,0,1}; Point(6)={0,0,2,1};
        Circle(1)={1,5,2}; Line(2)={2,3}; Circle(3)={3,6,4}; Line(4)={4,1};
        Curve Loop(1)={1,2,3,4}; Surface(1)={1};
        Transfinite Curve{1,3}=6 Using Progression 1.2;
        Transfinite Curve{2,4}=5 Using Bump 0.4;
        Transfinite Surface{1};
        """
    for (extra,area) in (("",3.128083675),("Mesh.Smoothing=10;",3.128340452),
                         ("Transfinite Surface{1}={3,4,1,2} Alternate;",3.128347129))
        path=tempname()*".geo"
        write(path,source*extra)
        mesh=Tessella.execute_geo(path;mesh_dim=2).mesh
        radius=hypot.(mesh.coords[1,:],mesh.coords[2,:])
        @test size(mesh.tris,2)==40
        @test all(r->isapprox(r,1;atol=1e-12) || r==0,radius)
        corner(k)=Tuple(mesh.coords[:,k])
        side(a,b)=corner(b).-corner(a)
        # Areas of Gmsh 4.15.2.
        @test sum(eachcol(mesh.tris)) do (a,b,c)
            u=side(a,b);v=side(a,c)
            hypot(u[2]*v[3]-u[3]*v[2],u[3]*v[1]-u[1]*v[3],u[1]*v[2]-u[2]*v[1])/2
        end ≈ area rtol=1e-9
    end
end

end
