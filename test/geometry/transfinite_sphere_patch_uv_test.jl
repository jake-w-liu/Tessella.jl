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

# A structured grid on the faces of OpenCASCADE shapes starts at the corner
# where the wire of the face starts: it decides the fan of a three-sided face,
# the diagonals and the order of smoothing. Per Surface: cells and own nodes,
# the sum of the nodes, the area vector and the sum of x*y+y*z+z*x over the
# middles of the cells, which sees the diagonals. Values of Gmsh 4.15.2, which
# meshes the sphere octant freely: its pole is a collapsed side.
@testset "structured grids on OpenCASCADE faces: $name" for (name,geo,surfaces) in (
        ("cylinder","Cylinder(1)={0,0,0,0,0,2,1,Pi/2};Transfinite Curve{:}=6;",
            [1=>(50,16,10.6275,10.6275,16,2,2,0,78.8779),2=>(45,16,9.31375,5.31375,32,0,0,0.77254,85.2257),
             4=>(50,16,8,0,16,0,-2,0,25.1111)]),
        ("graded cylinder","Cylinder(1)={0,0,0,0,0,2,1,Pi/2};Transfinite Curve{:}=6 Using Progression 1.4;",
            [1=>(50,16,13.06137,7.67271,10.86391,2,2,0,60.1968),2=>(45,16,8.02212,2.60486,32,0,0,0.76383,63.8394)]),
        ("recombined cylinder","Cylinder(1)={0,0,0,0,0,2,1,Pi/2};Transfinite Curve{:}=6;Recombine Surface{:};",
            [1=>(25,16,10.6275,10.6275,16,2,2,0,39.4609),2=>(25,16,9.31375,5.31375,32,0,0,0.77254,47.8261)]),
        ("smoothed cone","Cone(1)={0,0,0,0,0,2,1,0.4,Pi/2};Transfinite Curve{:}=6;Smoother Surface{:}=5;",
            [1=>(50,16,7.43925,7.43925,16,1.4,1.4,0.64894,46.2231),4=>(50,16,5.52864,0,16,0,-1.4,0,15.1089),
             5=>(50,16,0,5.52675,16,-1.4,0,0,14.7496)]),
        ("sphere zone","Sphere(1)={0,0,0,1,-Pi/6,Pi/4,Pi/2};Transfinite Curve{:}=6;",
            [1=>(50,16,10.09049,10.09049,2,1.11355,1.11355,0.19314,19.3009)]),
        ("sphere octant","Sphere(1)={0,0,0,1,0,Pi/2,Pi/2};Transfinite Curve{:}=6;",
            [1=>(45,16,8.75759,8.14069,8.15396,0.77254,0.77254,0.77254,27.8127)]),
        ("cut cylinder","Cylinder(1)={0,0,0,0,0,2,1};Box(2)={0.2,-2,-1,3,4,4};" *
            "BooleanIntersection(3)={Volume{1};Delete;}{Volume{2};Delete;};Transfinite Curve{:}=6;",
            [1=>(50,16,11.81989,-9.6509,16,1.95959,-1.6,0,-11.0532),3=>(45,16,8.61989,-3.91918,0,0,0,-1.15642,-3.4522)]),
        ("tube","Cylinder(1)={0,0,0,0,0,2,1,Pi/2};Cylinder(2)={0,0,0,0,0,2,0.5,Pi/2};" *
            "BooleanDifference(3)={Volume{1};Delete;}{Volume{2};Delete;};Transfinite Curve{:}=6;",
            [1=>(50,16,10.6275,10.6275,16,2,2,0,78.8779),6=>(50,16,5.31375,5.31375,16,-1,-1,0,35.5039)]),
        ("extruded spline","Point(1)={0,0,0};Point(2)={0.4,0.3,0};Point(3)={0.7,-0.1,0};Point(4)={1,0,0};" *
            "Point(5)={1,1,0};Point(6)={0,1,0};Spline(1)={1,2,3,4};Line(2)={4,5};Line(3)={5,6};Line(4)={6,1};" *
            "Curve Loop(1)={1:4};Plane Surface(1)={1};Extrude{0.2,0,1}{Surface{1};}Transfinite Curve{:}=6;",
            [2=>(50,16,8.92171,2.07783,8,0,-1,0,19.2112),6=>(50,16,10.86086,9.03891,16,0,0,0.90206,80.0813)]),
        ("ruled loft with the tag of a Surface","Rectangle(1)={0,0,0,1,1};Rectangle(2)={0.2,0.1,1,0.7,0.6};" *
            "Curve Loop(11)={1:4};Curve Loop(12)={5:8};Ruled ThruSections(1)={11,12};Delete{Surface{1,2};}Transfinite Curve{:}=5;",
            [3=>(32,9,4.725,0.45,4.5,0,-0.85,0.085,10.5156),6=>(32,9,0.9,4.05,4.5,-0.8,0,0.16,10.3511)]))
    API=Tessella.API
    path=tempname()*".geo"
    write(path,"SetFactory(\"OpenCASCADE\");"*geo*"Transfinite Surface{:};\n")
    API.initialize()
    try
        API.option("General.Terminal",0)
        API.open(path)
        API.mesh.generate(2)
        tags,xyz,_=API.mesh.get_nodes()
        at=Dict(tag=>Tuple(xyz[3k-2:3k]) for (k,tag) in enumerate(tags))
        cross(u,v)=(u[2]*v[3]-u[3]*v[2],u[3]*v[1]-u[1]*v[3],u[1]*v[2]-u[2]*v[1])
        for (tag,expected) in surfaces
            types,_,nodes=API.mesh.get_elements(2,tag)
            cells=[cell for (type,list) in zip(types,nodes) for cell in Iterators.partition(list,type==2 ? 3 : 4)]
            own=API.mesh.get_nodes(2,tag)[2]
            area=(0.0,0.0,0.0);diagonals=0.0
            for cell in cells
                p=[at[n] for n in cell]
                for k in 3:length(p);area=area.+cross(p[k-1].-p[1],p[k].-p[1])./2;end
                x,y,z=reduce(.+,p)./length(p)
                diagonals+=x*y+y*z+z*x
            end
            if name=="sphere octant" && Sys.ARCH!==:x86_64      # not a grid: other digits, other cells
                @test abs(length(cells)-expected[1])<=5
                continue
            end
            @test (length(cells),length(own)÷3)==expected[1:2]
            @test all(isapprox.((sum(own[1:3:end]),sum(own[2:3:end]),sum(own[3:3:end]),area...),
                expected[3:8];atol=1e-5))
            @test diagonals≈expected[9] atol=1e-4
        end
    finally
        API.finalize()
    end
end

end
