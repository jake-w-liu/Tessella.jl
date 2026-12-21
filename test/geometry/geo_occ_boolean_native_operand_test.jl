module GeoOCCBooleanNativeOperandChecks
using Test,Tessella
const A=Tessella.API

function opened(f,text)
    path=tempname()*".geo"
    write(path,text)
    A.initialize()
    try
        A.option("General.Terminal",0)
        A.open(path)
        f()
    finally
        A.finalize()
        rm(path;force=true)
    end
end

volumes()=[t for (_,t) in A.model.get_entities(3)]

# `getMass` of a `.geo` volume: Tessella binds `.geo` entities into the OCC
# kernel lazily, so bind it first.
function mass(t)
    Tessella.API._with_model(m->Tessella.GeoExec._geo_occ_bind_entities!(m,
        [(3,t)],Tessella.GeoExec._geo_occ_prepare_kernel!(m),"test"))
    return A.model.occ.get_mass(3,t)
end

# Gmsh's examples/boolean/transform.geo, cut down: the translated box passes
# through the OCC kernel, the fragment then rebuilds it natively, and
# `Duplicata` must copy the fragment piece, not the kernel's earlier box.
# Gmsh 4.15.2: 36/57/27/4 entities, masses 6.5, 1.5, 6.5, 6.5.
@testset "Duplicata of a fragment piece of a transformed box" begin
    opened("""
        SetFactory("OpenCASCADE");
        Box(1) = {0,0,0, 2,2,2};
        Box(2) = {1,1,1, 2,2,2};
        Translate{0.5,0,0}{ Volume{1}; }
        f() = BooleanFragments { Volume{1,2}; Delete; }{};
        Translate{4,0,0}{ Duplicata{ Volume{1}; } }
        """) do
        @test volumes()==[1,2,3,4]
        @test Tuple(length(A.model.get_entities(d)) for d in 0:3)==(36,57,27,4)
        @test [mass(t) for t in 1:4]≈[6.5,1.5,6.5,6.5] rtol=1e-12
    end
end

# Gmsh's examples/boolean/simple4.geo with a square rod for the cylinder: a
# pyramid of Plane Surfaces whose Curve Loops wind both ways, all listed
# positive in its Surface Loop, fragmented with a rod through its apex.
# OpenCASCADE sews the shell into a solid of volume 1/3. Gmsh 4.15.2:
# 21/40/24/4 entities, masses 0.29866667, 0.03466667, 0.02533333, 0.02.
@testset "Fragment of an unoriented Plane Surface shell" begin
    script = """
        SetFactory("OpenCASCADE");
        Point(1) = {0,0,0}; Point(2) = {1,0,0}; Point(3) = {1,1,0};
        Point(4) = {0,1,0}; Point(5) = {0.5,0.5,1};
        Line(1) = {1,2}; Line(2) = {3,2}; Line(3) = {4,3}; Line(4) = {1,4};
        Line(5) = {5,1}; Line(6) = {5,2}; Line(7) = {5,3}; Line(8) = {5,4};
        Curve Loop(1) = {1,2,3,4}; Curve Loop(2) = {1,5,6};
        Curve Loop(3) = {2,6,7}; Curve Loop(4) = {3,7,8};
        Curve Loop(5) = {4,5,8};
        Plane Surface(1) = {1}; Plane Surface(2) = {2}; Plane Surface(3) = {3};
        Plane Surface(4) = {4}; Plane Surface(5) = {5};
        Surface Loop(1) = {1,2,3,4,5};
        Volume(1) = {1};
        Box(2) = {0.4,0.4,-0.5, 0.2,0.2,2};
        BooleanFragments{ Volume{1,2}; Delete; }{}
        """
    opened(script) do
        @test volumes()==[1,2,3,4]
        @test Tuple(length(A.model.get_entities(d)) for d in 0:3)==(21,40,24,4)
        @test [mass(t) for t in 1:4] ≈ [1/3 - 0.104/3, 0.104/3, 0.076/3, 0.02] rtol=1e-12
    end
    # The rod's first edge meets a pyramid ridge and the base. With the
    # rod first, the wire walk visits the shared part, the tip, then the foot.
    opened(replace(script, "Volume{1,2}" => "Volume{2,1}")) do
        @test [mass(t) for t in 1:4] ≈ [0.104/3, 0.076/3, 0.02, 1/3 - 0.104/3] rtol=1e-12
    end
    # Moving off the ridge leaves two face intersections. The lower
    # outside piece now precedes the upper one, as in Gmsh 4.15.2.
    opened(replace(script, "0.4,0.4,-0.5" => "0.41,0.4,-0.5")) do
        @test mass(3) ≈ 0.02 rtol=1e-12
        @test mass(4) ≈ 0.0253726666666667 rtol=1e-12
    end
end

# An inline `Box(10) = {..};` in a tool group runs under the statement's
# OpenCASCADE factory. It used to execute without the allocator state and
# reported "Box only available with OpenCASCADE geometry kernel", so the
# intersection had no tool and Volume 20 was never created. Gmsh 4.15.2:
# volumes [20], 6 surfaces, 8 points, Mass Volume{20} = 0.421875.
@testset "Inline Box definition in a Boolean tool group" begin
    opened("""
        SetFactory("OpenCASCADE");
        Box(1) = {0,0,0, 1,1,1};
        BooleanIntersection(20) = { Volume{1}; Delete; }{ Box(10) = {0,0,0, 0.75,0.75,0.75}; Delete; };
        m[] = Mass Volume{20};
        """) do
        @test volumes()==[20]
        @test length(A.model.get_entities(2))==6
        @test length(A.model.get_entities(0))==8
        @test A.parser.get_number("m") ≈ [0.421875] rtol=1e-12
    end
end
end
