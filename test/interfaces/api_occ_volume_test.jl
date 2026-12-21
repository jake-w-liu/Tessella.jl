# `model.occ` shell/solid endpoints: `add_surface_loop` (`BRepPrim_Builder::
# MakeShell` + FORWARD `AddShellFace`, `sewing` gated), `add_volume`
# (`BRepBuilderAPI_MakeSolid`: first shell exterior, rest cavities), and
# `add_box` (`BRepPrimAPI_MakeBox` between opposite corners — signed extents
# allowed, zero extent rejects "Degenerate box"). The box publishes its whole
# sub-entity graph atomically — 8 vertices, 12 edges, 6 wires, 6 plane faces
# sharing the shell's edges, 1 shell, 1 solid — and `synchronize` imports
# shells as `m.surface_loops` (stable across repeated syncs) and solids as
# `m.volumes[tag] = [exterior loop, cavity loops...]`, matching
# `OCC_Internals::addSurfaceLoop`/`addVolume`/`addBox` semantics observed on
# Gmsh 4.15.2.

using Test
using Tessella
const A=Tessella.API
const M=Tessella.Model

function _occ_setup()
    A.initialize()
    return A.model.occ
end

_current_model()=A._with_model(identity)

function _errtext(f)
    try
        f()
    catch err
        return sprint(showerror,err)
    end
    return ""
end

@testset "occ.add_box" begin
    occ=_occ_setup()
    v=occ.add_box(0.0,0.0,0.0,1.0,2.0,3.0)
    @test v==1
    occ.synchronize()
    m=_current_model()
    # Complete sub-entity graph, all synchronized.
    @test length(m.points)==8
    @test length(m.curves)==12
    @test length(m.surfaces)==6
    @test length(m.surface_loops)==1
    @test m.volumes==Dict(1=>[1])
    # OpenCASCADE's box: every face's natural normal is the positive axis,
    # so the shell uses the three minimum faces reversed (Gmsh 4.15.2 lists
    # the boundary of the volume as [-1, 2, -3, 4, -5, 6]).
    @test m.surface_loops[1]==[-1,2,-3,4,-5,6]
    # Every surface is a single outer wire of four edges.
    for tag in keys(m.surfaces)
        loops=m.surfaces[tag]
        @test length(loops)==1
        @test length(m.loops[only(loops)])==4
    end
    # Bounding box is the analytic corner pair.
    xmin,ymin,zmin,xmax,ymax,zmax=A.model.get_bounding_box(3,v)
    @test collect((xmin,ymin,zmin))≈collect((0.0,0.0,0.0))
    @test collect((xmax,ymax,zmax))≈collect((1.0,2.0,3.0))
    # The records hold the natural normals, xmin, xmax, ymin, ymax, zmin,
    # zmax in that order; with the shell's signs they point outward.
    @test [m.surface_geometry[tag].axis for tag in 1:6]==[
        (1.0,0.0,0.0),(1.0,0.0,0.0),(0.0,1.0,0.0),
        (0.0,1.0,0.0),(0.0,0.0,1.0),(0.0,0.0,1.0)]
    # Edges are shared between adjacent faces: each of the 12 edges appears
    # in exactly two distinct face wires.
    edge_faces=Dict{Int,Vector{Int}}()
    for (ftag,loops) in m.surfaces
        for ctag in m.loops[only(loops)]
            e=abs(ctag)
            push!(get!(edge_faces,e,Int[]),ftag)
        end
    end
    @test sort!(collect(keys(edge_faces)))==collect(1:12)
    @test all(length(unique(fs))==2 for fs in values(edge_faces))
    # get_entities reports the bound graph (wires/shells stay internal).
    ents=occ.get_entities()
    @test count(e->first(e)==0,ents)==8
    @test count(e->first(e)==1,ents)==12
    @test count(e->first(e)==2,ents)==6
    @test count(e->first(e)==3,ents)==1
end

@testset "occ.add_box variants" begin
    occ=_occ_setup()
    # Negative extents are opposite corners, matching BRepPrimAPI_MakeBox(P1,P2).
    v=occ.add_box(3.0,3.0,3.0,-1.0,-2.0,-3.0)
    occ.synchronize()
    xmin,ymin,zmin,xmax,ymax,zmax=A.model.get_bounding_box(3,v)
    @test collect((xmin,ymin,zmin))≈collect((2.0,1.0,0.0))
    @test collect((xmax,ymax,zmax))≈collect((3.0,3.0,3.0))
    # Explicit tag honored and collision rejected without mutation.
    tagged=occ.add_box(0.0,0.0,0.0,1.0,1.0,1.0;tag=9)
    @test tagged==9
    before=length(occ.get_entities())
    @test occursin("OCC Volume[9] already exists",
        _errtext(()->occ.add_box(0.0,0.0,0.0,1.0,1.0,1.0;tag=9)))
    @test length(occ.get_entities())==before
    # Degenerate extents reject before any sub-entity allocation.
    for ext in ((0.0,1.0,1.0),(1.0,0.0,1.0),(1.0,1.0,0.0))
        @test occursin("Degenerate box",
            _errtext(()->occ.add_box(0.0,0.0,0.0,ext...)))
    end
    @test length(occ.get_entities())==before
    # Non-finite inputs reject on each corner/extent slot.
    @test occursin("must be finite",
        _errtext(()->occ.add_box(NaN,0.0,0.0,1.0,1.0,1.0)))
    @test occursin("must be finite",
        _errtext(()->occ.add_box(0.0,0.0,0.0,1.0,Inf,1.0)))
    @test length(occ.get_entities())==before
end

@testset "occ.add_surface_loop" begin
    occ=_occ_setup()
    # Two disjoint plane faces compose an open shell — the endpoint defers
    # manifold validity like upstream's FORWARD AddShellFace path.
    f1=occ.add_rectangle(0.0,0.0,0.0,1.0,1.0)
    f2=occ.add_rectangle(0.0,0.0,1.0,1.0,1.0)
    l=occ.add_surface_loop([f1,f2])
    @test l==1
    occ.synchronize()
    m=_current_model()
    @test m.surface_loops[l]==[f1,f2]
    # Re-synchronize is idempotent: no duplicate loops are materialized.
    occ.synchronize()
    @test length(m.surface_loops)==1
    # Face tags are used verbatim (no abs): negatives do not bind.
    A.initialize(); occ=_occ_setup()
    fa=occ.add_rectangle(0.0,0.0,0.0,1.0,1.0)
    @test occursin("unknown OCC Surface[-1]",
        _errtext(()->occ.add_surface_loop([-fa])))
    # Empty shells are accepted like upstream's deferred shell builder.
    le=occ.add_surface_loop(Int[])
    occ.synchronize()
    m=_current_model()
    @test m.surface_loops[le]==Int[]
    # `sewing` must be a Bool; the welding semantics live in their own
    # testset below.
    @test occursin("sewing must be Bool",
        _errtext(()->occ.add_surface_loop([fa];sewing=1)))
    # Unknown surfaces reject without consuming a loop tag.
    @test occursin("unknown OCC Surface[77]",
        _errtext(()->occ.add_surface_loop([fa,77])))
    @test occ.add_surface_loop([fa])==2
    # Explicit tag honored; collision rejected.
    @test occ.add_surface_loop([fa];tag=5)==5
    @test occursin("OCC Surface Loop[5] already exists",
        _errtext(()->occ.add_surface_loop([fa];tag=5)))
end

@testset "occ.add_surface_loop sewing" begin
    occ=_occ_setup()
    quad(pts)=begin
        ps=[occ.add_point(p...) for p in pts]
        es=[occ.add_line(ps[i],ps[mod1(i+1,4)]) for i in 1:4]
        occ.add_plane_surface([occ.add_wire(es)])
    end
    # A unit cube assembled from six fully-independent quad faces — the
    # canonical sewing case: geometrically coincident but topologically
    # distinct boundary edges weld into a shared graph, wound outward.
    faces=[quad([(0,0,0),(0,1,0),(1,1,0),(1,0,0)]),      # -z
           quad([(0,0,1),(1,0,1),(1,1,1),(0,1,1)]),      # +z
           quad([(0,0,0),(1,0,0),(1,0,1),(0,0,1)]),      # -y
           quad([(0,1,0),(0,1,1),(1,1,1),(1,1,0)]),      # +y
           quad([(0,0,0),(0,0,1),(0,1,1),(0,1,0)]),      # -x
           quad([(1,0,0),(1,1,0),(1,1,1),(1,0,1)])]      # +x
    before=Dict(d=>length(occ.get_entities(d)) for d in (0,1,2))
    shell=occ.add_surface_loop(faces;sewing=true)
    after=Dict(d=>length(occ.get_entities(d)) for d in (0,1,2))
    # Welded box graph: 8 vertices, 12 edges, 6 fresh face copies.
    @test after[0]-before[0]==8
    @test after[1]-before[1]==12
    @test after[2]-before[2]==6
    vol=occ.add_volume([shell])
    occ.synchronize()
    m=_current_model()
    @test length(m.surface_loops[shell])==6
    @test m.volumes[vol]==[shell]
    @test occ.get_mass(3,vol)≈1.0 atol=1e-12
    @test collect(occ.get_center_of_mass(3,vol))≈[0.5,0.5,0.5] atol=1e-12
    # Every boundary curve of the sewn graph is shared by exactly two faces.
    counts=Dict{Int,Int}()
    for ft in m.surface_loops[shell], loop in m.surfaces[ft],
            signed in m.loops[loop]
        counts[abs(signed)]=get(counts,abs(signed),0)+1
    end
    @test length(counts)==12
    @test all(==(2),values(counts))
    # Re-synchronize is idempotent.
    occ.synchronize()
    @test length(m.surface_loops)==1
    # A failed sew is atomic — no partial welded graph leaks.
    b=Dict(d=>length(occ.get_entities(d)) for d in (0,1,2))
    @test occursin("unknown OCC Surface[999]",
        _errtext(()->occ.add_surface_loop([faces[1],999];sewing=true)))
    a=Dict(d=>length(occ.get_entities(d)) for d in (0,1,2))
    @test a==b
    # Empty lists sew to an ordinary empty shell.
    le=occ.add_surface_loop(Int[];sewing=true)
    occ.synchronize()
    @test m.surface_loops[le]==Int[]
    # The welded volume tetrahedralizes through the native pipeline.
    A.mesh.generate(3)
    element_types,element_tags,_=A.mesh.get_elements(3,vol)
    @test element_types==Int32[4]
    @test length(element_tags[1])>0
end

@testset "occ.add_surface_loop sewing — curved/closed edges" begin
    occ=_occ_setup()
    # A single sphere face already shares its seam. Gmsh 4.15.2 wraps it
    # in a new shell while reusing both poles, all three edges and the face.
    occ.add_sphere(0.0,0.0,0.0,1.0)
    original=occ.get_entities()
    sphere_face=only(t for (_,t) in occ.get_entities(2))
    shell=occ.add_surface_loop([sphere_face];sewing=true)
    occ.synchronize()
    m=_current_model()
    kernel=m.occ_kernel
    @test occ.get_entities()==original
    @test Tuple(length(occ.get_entities(d)) for d in 0:3)==(2,3,1,1)
    @test m.surface_loops[shell]==[sphere_face]
    poles=0
    for (_,ct) in occ.get_entities(1)
        id=kernel.bindings[(1,ct)]
        g=kernel.shapes[id].geometry.geometry
        hasproperty(g,:face) || continue
        poles+=1
        @test haskey(g.face.pcurves,ct) && g.face.pcurves[ct].fwd!==nothing
        # the embedded-face eval still lands on the (unit) sphere surface
        @test abs(M._occ_modulus(M._occ_degenerate_point(g,ct,1.0))-1)<1e-9
    end
    @test poles==2
    # A mirrored cylinder's lateral sews to its source: the z=0 rim circle
    # is a *closed* coincident edge stored direction-reversed — the weld
    # must flip the member's pcurve column onto the shared param map.
    A.initialize(); occ=_occ_setup()
    occ.add_cylinder(0.0,0.0,0.0, 0.0,0.0,1.0, 0.5)
    m=_current_model(); kernel=m.occ_kernel
    lat=only(t for (_,t) in occ.get_entities(2)
        if kernel.shapes[kernel.bindings[(2,t)]].geometry.geometry.occ===
           :cylinder)
    cp=occ.copy([(2,lat)]); occ.mirror(cp,0,0,1,0)
    shell=occ.add_surface_loop([lat,cp[1][2]];sewing=true)
    occ.synchronize()
    m=_current_model()
    # Lift invariant: every wire use's pcurve column maps edge params onto
    # the edge's own 3-D points. The mirrored member face is included — its
    # closed rim circles range-negate under reflection, so their pcurve
    # columns fold `s = -t` to stay consistent.
    for ft in vcat(m.surface_loops[shell],cp[1][2])
        fg=m.surface_geometry[ft]
        hasproperty(fg,:pcurves) || continue
        for loop in m.surfaces[ft], signed in m.loops[loop]
            ct=abs(signed); rec=m.curve_geometry[ct]
            pc=M._occ_edge_pcurve_on_face(fg,ct,signed<0 ? 0 : 1)
            for τ in (0.0,0.37,1.0)
                t=rec.t0+τ*(rec.t1-rec.t0)
                uv=M._occ_pcurve_d0(pc,t)
                ps=M._occ_surface_point(fg,uv[1],uv[2])
                pe=M._model_curve_point(m,ct,t,"occ.add_surface_loop")
                @test M._occ_modulus(M._arc_sub(ps,pe))<1e-6
            end
        end
    end
end

@testset "occ.add_volume" begin
    occ=_occ_setup()
    # First shell is the exterior; subsequent shells are cavities.
    outer=occ.add_box(0.0,0.0,0.0,4.0,4.0,4.0)
    inner=occ.add_box(1.0,1.0,1.0,2.0,2.0,2.0)
    occ.synchronize()
    m=_current_model()
    loops=sort!(collect(keys(m.surface_loops)))
    @test length(loops)==2
    v=occ.add_volume(loops)
    occ.synchronize()
    m=_current_model()
    @test m.volumes[v]==loops
    # Swapped order yields a different boundary list (order is preserved).
    v2=occ.add_volume(reverse(loops))
    occ.synchronize()
    @test m.volumes[v2]==reverse(loops)
    # Empty volumes are accepted like upstream's deferred solid builder.
    ve=occ.add_volume(Int[])
    occ.synchronize()
    @test m.volumes[ve]==Int[]
    # Unknown shells reject.
    @test occursin("unknown OCC Surface Loop[42]",
        _errtext(()->occ.add_volume([loops[1],42])))
    # Explicit tag honored; collision rejected.
    @test occ.add_volume([loops[1]];tag=8)==8
    @test occursin("OCC Volume[8] already exists",
        _errtext(()->occ.add_volume([loops[1]];tag=8)))
end

@testset "occ.add_box removal" begin
    occ=_occ_setup()
    v=occ.add_box(0.0,0.0,0.0,1.0,1.0,1.0)
    occ.synchronize()
    m=_current_model()
    @test haskey(m.volumes,v)
    # A face inside the bound solid is owned: direct removal is a no-op and
    # the face stays bound (matching the existing owned-shape convention).
    occ.remove([(2,1)])
    @test (2,1) in occ.get_entities()
    occ.remove([(3,v)],true)
    occ.synchronize()
    m=_current_model()
    @test !haskey(m.volumes,v)
    # The recursive removal carries the shell's GModel loop away too.
    @test isempty(m.surface_loops)
end

@testset "occ.add_volume restores a detached shell in explorer order" begin
    # Gmsh 4.15.2 assigns the same fresh face, edge and vertex tags whether
    # or not the intermediate deletion has been synchronized.
    for sync in (false,true)
        occ=_occ_setup()
        try
            occ.add_box(0,0,0,1,1,1)
            occ.synchronize()
            occ.remove([(3,1)])
            occ.remove([(2,1),(2,3),(2,5)],true)
            sync && occ.synchronize()
            occ.add_volume([1])
            occ.synchronize()
            @test last.(A.model.get_boundary([(3,1)],false,true))==[-7,2,-8,4,-9,6]
            @test A.model.get_value(0,9,Float64[])==[0.,0.,0.]
            for (tag,endpoint) in zip(13:15,(1,4,6))
                @test last.(A.model.get_boundary([(1,tag)],false,true))==[9,endpoint]
            end
            @test occ.get_mass(3,1)≈1.0
            @test isempty(_current_model().occ_kernel.former_tags)
        finally
            A.finalize()
        end
    end
    occ=_occ_setup()
    try
        occ.add_cylinder(0,0,0,0,0,2,1)
        occ.synchronize()
        occ.remove([(3,1)])
        occ.remove([(2,1),(2,2)],true)
        occ.add_volume([1])
        occ.synchronize()
        @test last.(A.model.get_boundary([(3,1)],false,true))==[4,5,-3]
        @test occ.get_mass(3,1)≈2π
        @test Set(keys(_current_model().surface_geometry[4].pcurves))==Set(3:5)
        # Exhausting the second edge allocation must leave the other
        # dimensions and the detached shell intact.
        occ.remove([(3,1)])
        occ.remove([(2,4),(2,5)],true)
        before=occ.get_entities()
        occ.set_max_tag(1,typemax(Int32)-1)
        @test_throws ArgumentError occ.add_volume([1])
        @test occ.get_entities()==before
    finally
        A.finalize()
    end
end

@testset "occ.add_box volume meshing" begin
    occ=_occ_setup()
    v=occ.add_box(0.0,0.0,0.0,1.0,1.0,1.0)
    occ.synchronize()
    A.mesh.generate(3)
    node_tags,coords=A.mesh.get_nodes(3,v,true)
    @test length(node_tags)>0
    for i in 1:3:3length(node_tags)
        x,y,z=coords[i],coords[i+1],coords[i+2]
        @test -1e-9<=x<=1.0+1e-9
        @test -1e-9<=y<=1.0+1e-9
        @test -1e-9<=z<=1.0+1e-9
    end
    element_types,element_tags,_=A.mesh.get_elements(3,v)
    @test element_types==Int32[4]
    @test length(element_tags[1])>0
end

@testset "occ.add_surface_loop/add_volume orient the shell (Geometry.OCCAutoFix)" begin
    # Gmsh 4.15.2 runs ShapeFix_Shell on a surface loop and ShapeFix_Solid on
    # a volume: faces join in shell order (the first listed face sharing an
    # edge with those placed), oriented consistently, the outer shell
    # outward and cavities inward. The faces stayed FORWARD here: the box
    # rebuilt from [6..1] measured -2, the box with a spherical cavity 4.19
    # (inertia -18064) and failed to mesh, the cylinder's inertia was
    # (2.094, 2.094, 2.513). Gmsh's boundaries, volumes and inertias:
    cases=(
        (o->o.add_box(0,0,0,1,2,3),[[1,2,3,4,5,6]],[-1,-3,2,4,-5,6],6.0,[6.5,5.0,2.5]),
        (o->o.add_box(0,0,0,1,2,3),[[6,5,4,3,2,1]],[6,4,-5,-3,2,-1],6.0,[6.5,5.0,2.5]),
        (o->o.add_box(0,0,0,1,2,3),[[3,5,1,6,2,4]],[-3,-5,-1,6,2,4],6.0,[6.5,5.0,2.5]),
        (o->o.add_cylinder(0,0,0,0,0,2,1.0),[[3,2,1]],[-3,1,2],2π,[3.66519143,3.66519143,π]),
        (o->o.add_cylinder(0,0,5,0,0,2,1.0),[[1,2,3]],[1,2,-3],2π,[3.66519143,3.66519143,π]),
        (o->(o.add_box(0,0,0,4,4,4); o.add_sphere(2,2,2,1)),[[1,2,3,4,5,6],[7]],
         [-1,-3,2,4,-5,6,-7],64-4π/3,[168.99115058,168.99115058,168.99115058]),
        (o->(o.add_box(0,0,0,4,4,4); o.add_sphere(2,2,2,1)),[[6,5,4,3,2,1],[7]],
         [6,4,-5,-3,2,-1,-7],64-4π/3,[168.99115058,168.99115058,168.99115058]))
    for (build,loops,boundary,V,I) in cases
        occ=_occ_setup()
        try
            build(occ); occ.synchronize()
            v=occ.add_volume([occ.add_surface_loop(l) for l in loops]); occ.synchronize()
            @test [t for (_,t) in A.model.get_boundary([(3,v)],false,true)]==boundary
            @test occ.get_mass(3,v)≈V rtol=1e-12
            @test occ.get_matrix_of_inertia(3,v)[[1,5,9]]≈I rtol=1e-8
        finally
            A.finalize()
        end
    end
    # a loop synchronized before its volume turns it keeps its GModel loop,
    # with the turned signs
    occ=_occ_setup()
    try
        occ.add_box(0,0,0,4,4,4); occ.add_sphere(2,2,2,1); occ.synchronize()
        l1=occ.add_surface_loop([1,2,3,4,5,6]); l2=occ.add_surface_loop([7])
        occ.synchronize()
        v=occ.add_volume([l1,l2]); occ.synchronize()
        @test [t for (_,t) in A.model.get_boundary([(3,v)],false,true)]==[-1,-3,2,4,-5,6,-7]
        loops=A._with_model(m->[m.surface_loops[l] for l in m.volumes[v]])
        @test loops==[[-1,-3,2,4,-5,6],[-7]]
    finally
        A.finalize()
    end
    # the cut box with a hole: Gmsh 4.15.2 27.9787614034, [-1,-2,+,4,-,6,-7]
    # (its ShapeFix_Shell re-binds faces 3 and 5 as 8 and 9); then meshes
    occ=_occ_setup()
    try
        b=occ.add_box(0,0,0,4,4,2); c=occ.add_cylinder(2,2,-1,0,0,4,0.8)
        occ.cut([(3,b)],[(3,c)]); occ.synchronize()
        v=occ.add_volume([occ.add_surface_loop([7,6,5,4,3,2,1])]); occ.synchronize()
        @test [t for (_,t) in A.model.get_boundary([(3,v)],false,true)]==[-7,-5,6,4,3,-2,-1]
        @test occ.get_mass(3,v)≈27.9787614034 rtol=1e-10
        @test collect(occ.get_center_of_mass(3,v))≈[2,2,1] atol=1e-10
        A.model.remove_entities([(3,1)])
        A.option("Mesh.MeshSizeMax",0.6); A.mesh.generate(3)
        @test !isempty(A.mesh.get_elements(3,v)[2][1])
    finally
        A.finalize()
    end
end
