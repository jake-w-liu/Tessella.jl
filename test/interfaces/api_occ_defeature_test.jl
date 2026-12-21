# `model.occ.defeature` — `BRepAlgoAPI_Defeature`: listed faces are
# removed and the kept faces' planes refill the gap (exact when the
# healed body is the convex half-space intersection).
using Test
using Tessella
const A=Tessella.API

function _errtext(f)
    try
        f()
    catch err
        return sprint(showerror,err)
    end
    return ""
end

@testset "occ.defeature" begin
    A.initialize(); occ=A.model.occ
    try
        # boss-on-box: unit box + 0.4³ boss fused on top
        b=occ.add_box(0.,0.,0.,1.,1.,1.)
        boss=occ.add_box(0.3,0.3,1.0,0.4,0.4,0.4)
        fused,_=occ.fuse([(3,b)],[(3,boss)])
        v=only(t for (d,t) in fused if d==3)
        @test occ.get_mass(3,v)≈1.0+0.4^3 atol=1e-6
        # boss faces: centroid z > 1
        boss_faces=Int[]
        # faces of the fused solid — enumerate via kernel-independent
        # route: every (2,f) whose mass lies on z>1 planes
        for (_,f) in occ.get_entities(2)
            _,_,z=occ.get_center_of_mass(2,f)
            z>1.0001 && push!(boss_faces,f)
        end
        @test !isempty(boss_faces)
        nvol=length(occ.get_entities(3))
        occ.defeature([(3,v)],boss_faces)
        @test length(occ.get_entities(3))==nvol       # in-place
        @test occ.get_mass(3,v)≈1.0 atol=1e-6       # boss healed → box

        # errors stay atomic
        m1=occ.get_mass(3,v)
        @test occursin("unknown",_errtext(()->occ.defeature([(3,99999)],[1])))
        @test occursin("not a face",_errtext(()->occ.defeature([(3,v)],[99999])))
        @test occursin("no faces",_errtext(()->occ.defeature([(3,v)],Int[])))
        @test occ.get_mass(3,v)≈m1
    finally
        A.finalize()
    end
end

@testset "A refused defeature leaves the kernel unchanged" begin
    # Removing a box's top face leaves planes that close no solid: the
    # rebuilt faces bound before that check must be released again.
    A.initialize()
    try
        A.option("General.Terminal",0)
        occ=A.model.occ
        b=occ.add_box(0,0,0,1,1,1); occ.synchronize()
        m=A.CURRENT[]; k0=deepcopy(m.occ_kernel); e0=occ.get_entities()
        ok=try
            occ.defeature([(3,b)],[6]); true
        catch err
            err isa ArgumentError || rethrow(); false
        end
        if ok   # Gmsh 4.15.2 returns the box unchanged
            occ.synchronize()
            @test occ.get_mass(3,b)≈1.0
        else
            @test m.occ_kernel==k0
            @test occ.get_entities()==e0
        end
    finally
        A.finalize()
    end
end

@testset "defeature releases the volume before binding the healed solid" begin
    # OCC_Internals::defeature unbinds the volume with its sub-shapes, then
    # _multiBind binds the result above the remaining maxima. Gmsh 4.15.2:
    # the healed box has max tags [1,6,8,12,6,1] (shells, wires, points,
    # curves, faces, volumes) where Tessella numbered it [2,18,24,36,17,1]
    # around the still-bound originals; next to a second box it becomes
    # Volume 3 ([3,24,32,48,23,3]), Tessella kept Volume 1.
    A.initialize()
    try
        A.option("General.Terminal",0)
        occ=A.model.occ
        for (extra,maxima,counts,vol) in (
                (false,[1,6,8,12,6,1],[8,12,6,1],1),
                (true,[3,24,32,48,23,3],[16,24,12,2],3))
            A.model.add("defeature$extra")
            b=occ.add_box(0,0,0,1,1,1); boss=occ.add_box(.3,.3,1,.4,.4,.4)
            fused,_=occ.fuse([(3,b)],[(3,boss)])
            v=only(t for (d,t) in fused if d==3)
            extra && occ.add_box(5,0,0,1,1,1)
            occ.synchronize()
            bf=[t for (d,t) in A.model.get_entities(2)
                if occ.get_center_of_mass(2,t)[3]>1.0001]
            @test occ._defeature_volumes([v],bf)==[(3,vol)]
            occ.synchronize()
            @test [occ.get_max_tag(d) for d in -2:3]==maxima
            @test [length(A.model.get_entities(d)) for d in 0:3]==counts
            @test occ.get_mass(3,vol)≈1.0 rtol=1e-12
        end
    finally
        A.finalize()
    end
end
