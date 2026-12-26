# IGES (.igs/.iges) → native OCC kernel import: GEO `Merge`, the
# `occ.importShapes`/`ShapeFromFile` channel, MSBO solids, bounded
# faces (143/144/114/510), bare surfaces (120/122/128/198), standalone
# curves (110/100/126/102), points (116), and CSG primitives
# (150/156/158/160). Fixtures under test/fixtures cover both
# OCC-style exports (144+102+110) and the MSBO 502/504/508/510/514/186
# graph.
using Test
using Tessella
using Tessella.Model: GeoModel, _model_occ_import_shapes,
    _model_occ_synchronize!, model_entities, model_bounding_box

const FIXTURES=joinpath(@__DIR__,"..","fixtures")

function _iges_import(name;kwargs...)
    m=GeoModel()
    roots=_model_occ_import_shapes(m,joinpath(FIXTURES,name);kwargs...)
    _model_occ_synchronize!(m)
    return m,roots
end

function _iges_merge_geo(name)
    return mktempdir() do dir
        src=joinpath(FIXTURES,name)
        dst=joinpath(dir,name)
        cp(src,dst)
        geo=joinpath(dir,"merge.geo")
        write(geo,"Merge \"$name\";\n")
        execute_geo(geo).model
    end
end

@testset "IGES OCC box faces (144+102+110)" begin
    m,roots=_iges_import("brep_occ_box.igs")
    @test roots==[(2,1),(2,2),(2,3),(2,4),(2,5),(2,6)]
    ents=model_entities(m)
    @test count(e->e[1]==0,ents)==24
    @test count(e->e[1]==1,ents)==24
    @test count(e->e[1]==2,ents)==6
end

@testset "IGES MSBO solids" begin
    m,roots=_iges_import("brep_iges_msbo_tet.igs")
    @test roots==[(3,1)]
    ents=model_entities(m)
    @test count(e->e[1]==0,ents)==4
    @test count(e->e[1]==1,ents)==6
    @test count(e->e[1]==2,ents)==4
    @test count(e->e[1]==3,ents)==1
    # No units flag: the IGES default inch, as OpenCASCADE reads it.
    @test collect(model_bounding_box(m,3,1))≈[0.0,0.0,0.0,25.4,25.4,25.4]
    m,roots=_iges_import("brep_two_msbo_tets.igs")
    @test roots==[(3,1),(3,2)]
    @test count(e->e[1]==3,model_entities(m))==2
    m,roots=_iges_import("brep_planar_through_hole_msbo.igs")
    @test roots==[(3,1)]
end

@testset "IGES torus imports" begin
    m,roots=_iges_import("brep_occ_torus.igs")
    @test roots==[(2,1)]
    bb=model_bounding_box(m,2,1)
    @test bb[1]≈-2.5 atol=1e-9
    @test bb[4]≈2.5 atol=1e-9
    @test bb[3]≈-0.5 atol=1e-9
    @test bb[6]≈0.5 atol=1e-9
    m,roots=_iges_import("brep_iges_160_torus.igs")
    @test roots==[(3,1)]
    m,roots=_iges_import("brep_iges_198_torus.igs")
    @test roots==[(2,1)]
end

@testset "IGES bounded faces (143/142/190)" begin
    for (name,nfaces) in (("brep_bounded143_single_wire_box.igs",6),
                          ("brep_bounded143_through_hole.igs",10),
                          ("brep_curve142_dual_space_box.igs",6),
                          ("brep_curve142_model_space_box.igs",6),
                          ("brep_planar_through_hole_trimmed.igs",10),
                          ("brep_plane190_chain_box.igs",6),
                          ("brep_plane190_transform_exact_hole.igs",10),
                          ("brep_plane190_uv_through_hole.igs",10))
        m,roots=_iges_import(name)
        @test length(roots)==nfaces
        @test all(d==2 for (d,_) in roots)
    end
    m,roots=_iges_import("brep_plane190_uv_assembly.igs")
    @test roots==[(3,1)]   # 150 block wins highest_dim_only
end

@testset "IGES tensor/revolve/tabulated surface roots" begin
    m,roots=_iges_import("iges_occ_bspline_surface.igs")
    @test roots==[(2,1)]
    @test m.surface_types[1]==:tensor_bspline
    # Units flag 6 (metres): lengths in millimetres (Gmsh 4.15.2 0..1000,
    # 0..2000).
    @test collect(model_bounding_box(m,2,1))≈[0.0,0.0,0.0,1000.0,1000.0,2000.0] atol=1e-6
    m,roots=_iges_import("iges_occ_trimmed_bspline.igs")
    @test roots==[(2,1)]
    @test m.surface_types[1]==:tensor_bspline
    m,roots=_iges_import("iges_occ_revolve_tabulated.igs")
    @test roots==[(2,1),(2,2),(2,3)]
    # 120 full-circle generatrix about the x axis: ring torus R=2,r=.5.
    @test m.surface_types[1]==:torus
    bb=model_bounding_box(m,2,1)
    @test bb[1]≈-500.0 atol=1e-9
    @test bb[4]≈500.0 atol=1e-9
    @test bb[2]≈-2500.0 atol=1e-9
    @test bb[5]≈2500.0 atol=1e-9
    # 122 quarter-arc directrix swept from its start (1,3,0) to L=(0,0,2):
    # Gmsh 4.15.2 box [-1000,0,0,1000,4000,2000], area 5133272.390934
    # (the integral of sqrt(4+(3sin t+cos t)^2) over [0,pi/2], in mm^2).
    bb=model_bounding_box(m,2,2)
    @test collect(bb)≈[-1000.0,0.0,0.0,1000.0,4000.0,2000.0] atol=1e-6
    @test Tessella.Model._model_occ_get_mass(m,2,2)≈5133272.390933933 rtol=1e-9
    # 122 line directrix (3,3,0)-(5,3,0) swept to L=(0,0,1.5): a planar
    # strip |(2,0,0)x(-3,-3,1.5)| = sqrt(45) m^2 (Gmsh 6708203.932499).
    bb=model_bounding_box(m,2,3)
    @test collect(bb)≈[0.0,0.0,0.0,5000.0,3000.0,1500.0] atol=1e-6
    @test Tessella.Model._model_occ_get_mass(m,2,3)≈sqrt(45)*1e6 rtol=1e-12
end

@testset "IGES standalone curves and points" begin
    m,roots=_iges_import("iges_occ_curves.igs")
    # The 110 line and 100 arc are members of the 102 composite, so the
    # roots are the 126 spline and the composite's two edges (Gmsh 4.15.2:
    # three curves of 3624.00168, 2000 and 3141.593 mm; the spline's length
    # is 3624.0017021473 by an 800-point Gauss rule).
    @test roots==[(1,1),(1,2),(1,3)]
    @test [Tessella.Model._model_occ_get_mass(m,dt...) for dt in roots]≈
        [3624.001702147257,2000.0,1000pi] rtol=1e-9
    m,roots=_iges_import("iges_occ_curves.igs";highest_dim_only=false)
    @test count(d->d[1]==1,roots)==3
    # Every curve contributes both endpoint occurrences, plus the file's
    # independent type-116 point (Gmsh: 7 point occurrences).
    @test count(d->d[1]==0,roots)==7
    # Asked for the top tier only, the importer binds the curves and
    # leaves the free point out of the model, as Gmsh's _multiBind does.
    m=GeoModel()
    roots=Tessella.Model._model_occ_import_iges(m,
        joinpath(FIXTURES,"iges_occ_curves.igs");highest_dim_only=true)
    _model_occ_synchronize!(m)
    @test roots==[(1,1),(1,2),(1,3)]
    @test count(e->e[1]==0,model_entities(m))==6
    @test model_bounding_box(m,-1,-1)[6]<2000
end

@testset "IGES Merge through GEO" begin
    m=_iges_merge_geo("brep_iges_msbo_tet.igs")
    ents=model_entities(m)
    @test count(e->e[1]==3,ents)==1
    @test count(e->e[1]==2,ents)==4
    m=_iges_merge_geo("brep_occ_box.igs")
    @test count(e->e[1]==2,model_entities(m))==6
end

@testset "IGES .iges extension alias" begin
    mktempdir() do dir
        dst=joinpath(dir,"tet.iges")
        cp(joinpath(FIXTURES,"brep_iges_msbo_tet.igs"),dst)
        m=GeoModel()
        roots=_model_occ_import_shapes(m,dst)
        @test roots==[(3,1)]
    end
end

# Minimal 80-column IGES writer for one entity (S/G/D/P/T sections).
# Every record is exactly 80 columns: content in 1:72, section letter at
# 73, right-justified sequence number in 74:80.
function _mini_iges(t::Int,params::Vector)
    rec(letter,seq)=s->rpad(s,72)*letter*lpad(seq,7)
    pad8(s)=lpad(s,8)
    body=join((p isa Integer ? string(p) : string(Float64(p)) for p in params),",")*";"
    chunks=[body[i:min(i+63,end)] for i in 1:64:length(body)]
    d1=pad8(t)*pad8(1)*pad8(0)*pad8(0)*pad8(0)*pad8(0)*pad8(0)*pad8(0)*
        "00000000"
    d2=pad8(t)*pad8(0)*pad8(0)*pad8(length(chunks))*pad8(0)*pad8("")*
        pad8("")*pad8(0)
    lines=[rec("S",1)("fixture"),
           rec("G",1)("1H,,1H;"),
           rec("D",1)(d1),rec("D",2)(d2)]
    for (i,c) in enumerate(chunks)
        push!(lines,rpad(c,64)*pad8(1)*"P"*lpad(i,7))
    end
    push!(lines,rec("T",1)("S"*lpad(1,7)*"G"*lpad(1,7)*"D"*lpad(2,7)*
        "P"*lpad(length(chunks),7)))
    return join(lines,"\n")*"\n"
end

@testset "IGES lengths convert from the Global section unit to millimetres" begin
    # OpenCASCADE's reader (Gmsh 4.15.2 bounding boxes): a units flag other
    # than 3 decides alone, otherwise the units name does; an unknown name
    # reads as millimetres and a missing one as the IGES default inch.
    source=read(joinpath(FIXTURES,"brep_occ_box.igs"),String)
    lines=split(source,'\n')
    k=findfirst(l->occursin(",1.,2,2HMM,",l),lines)
    for (field,size) in ((",1.,1,2HIN,",25.4),(",1.,6,1HM,",1000.0),
                         (",1.,3,2HFT,",304.8),(",1.,3,2HXX,",1.0),
                         (",1.,1,2HMM,",25.4),(",1.,,2HMM,",1.0),
                         (",1.,,,",25.4),(",1.,9,2HUM,",0.001),
                         (",1.,10,2HCM,",10.0),(",1.,2,2HMM,",1.0))
        edited=copy(lines)
        body=replace(rpad(edited[k],80)[1:72],",1.,2,2HMM,"=>field)
        edited[k]=rpad(body,72)[1:72]*rpad(edited[k],80)[73:80]
        path=tempname()*".igs"
        write(path,join(edited,'\n'))
        try
            m,roots=_iges_import(path)
            @test length(roots)==6
            @test collect(model_bounding_box(m,-1,-1))≈[0,0,0,size,size,size] rtol=1e-12 atol=1e-12
        finally
            rm(path;force=true)
        end
    end
end

@testset "IGES cyclic boundaries and huge indices fail cleanly" begin
    # A 141 listing itself or a 142 whose model-space curve is itself
    # recursed until the stack overflowed; a vertex or edge index near
    # 2^62 wrapped the record offset negative and threw a BoundsError.
    for name in ("occ_iges_cyclic_141.igs","occ_iges_cyclic_142.igs",
                 "occ_iges_edge_index_overflow.igs",
                 "occ_iges_vertex_index_overflow.igs")
        m=GeoModel(); k0=deepcopy(m.occ_kernel)
        err=try
            _model_occ_import_shapes(m,joinpath(FIXTURES,name)); nothing
        catch e
            e
        end
        @test err isa ArgumentError
        @test m.occ_kernel==k0
        @test_throws ArgumentError Tessella.import_iges(joinpath(FIXTURES,name))
    end
end

@testset "IGES 120/122 apply their own transform; 122 L ends the generatrix" begin
    mass(m,dt)=Tessella.Model._model_occ_get_mass(m,dt...)
    # Gmsh 4.15.2 writes occ.addCone(0,0,0, 0,0,3, 1,0.25) with a 120
    # lateral surface under diag(1,-1,-1): the stored axis and generatrix
    # map onto z in [0,3]. Ignoring the matrix measured 22.816 instead of
    # pi*(1+0.25)*sqrt(9+0.75^2) (Gmsh 12.1435484).
    m,roots=_iges_import("iges_gmsh_cone.igs")
    @test first.(roots)==[2,2,2]
    @test mass(m,roots[1])≈pi*1.25*sqrt(9.5625) rtol=1e-9
    @test mass(m,roots[2])≈pi*0.25^2 rtol=1e-9
    @test mass(m,roots[3])≈pi rtol=1e-9
    bb=model_bounding_box(m,roots[1]...)
    @test bb[3]≈0.0 atol=1e-9
    @test bb[6]≈3.0 atol=1e-9
    # IGES 5.3 section 4.19: the generatrix runs from the directrix start
    # to L=(LX,LY,LZ). Reading L as a displacement gave 4.472, 5.607,
    # 6.675 and 0.0 (Gmsh 4.0, 4.712389, 6.5496079, 6.5365765). The spline
    # strips are twice their directrix length (1024-point Gauss rule).
    for (name,area,box) in (
            ("iges_tabulated_line.igs",4.0,[1.,1.,0.,3.,1.,2.]),
            ("iges_tabulated_arc.igs",1.5pi,[1.,1.,0.,2.,2.,3.]),
            ("iges_tabulated_spline.igs",6.549607918863766,nothing),
            ("iges_gmsh_extruded_spline.igs",6.53657647934894,nothing),
            # 122 and 120 under their own DE-7 translation: z+5 and x+10.
            ("iges_tabulated_transform.igs",4.0,[0.,0.,5.,2.,0.,7.]),
            ("iges_revolution_transform.igs",1.5pi*sqrt(2),[8.,0.,0.,12.,2.,1.]),
            # A 270-degree arc generatrix (bare tensor roots): its sweep was
            # wrapped to 180 degrees (6.659 and 14.804; Gmsh 9.424778 and
            # 20.6358136, Pappus (9pi/2-1)*pi/2).
            ("iges_tabulated_arc270.igs",3pi,[-1.,-1.,0.,1.,1.,2.]),
            ("iges_revolution_arc270.igs",(9pi/2-1)*pi/2,[0.,-1.,-4.,4.,1.,0.]))
        m,roots=_iges_import(name)
        face=only(dt for dt in roots if first(dt)==2)
        @test mass(m,face)≈area rtol=1e-9
        bb=model_bounding_box(m,face...)
        box===nothing || @test collect(bb)≈box atol=1e-6
        # every strip spans the generatrix in z
        name in ("iges_tabulated_spline.igs","iges_gmsh_extruded_spline.igs") &&
            @test [bb[3],bb[6]]≈[0.0,2.0] atol=1e-6
    end
    # A directrix B-spline restricted to V0=0.25, V1=0.75 sweeps only that
    # part (Gmsh 3.2197099; twice the arc length over [0.25,0.75]).
    m,roots=_iges_import("iges_tabulated_spline_range.igs")
    @test mass(m,roots[1])≈3.219709880967226 rtol=1e-9
    bb=model_bounding_box(m,roots[1]...)
    @test [bb[1],bb[3],bb[4],bb[6]]≈[1.75,0.0,3.25,2.0] atol=1e-6
end

@testset "IGES seam copies weld by geometry and direction" begin
    mass(m,dt)=Tessella.Model._model_occ_get_mass(m,dt...)
    # Gmsh 4.15.2 writes a closed face's seam as two coincident curves
    # running opposite ways, each under its own matrix, so their
    # coordinates differ in the last bits. Bitwise keys kept a sphere's
    # two meridians apart (get_mass threw in insert_segment!), lines keyed
    # by their unordered ends reused a hole's seam in the same direction
    # ("do not form an ordered closed chain"), and two semicircles with
    # the same ends collided into one edge.
    m,roots=_iges_import("iges_gmsh_sphere.igs")
    @test mass(m,only(roots))≈4pi rtol=1e-9
    # a sphere of radius 0.75 at (1,2,3): its 120 lies under a translation
    m,roots=_iges_import("iges_gmsh_sphere_offset.igs")
    @test mass(m,only(roots))≈4pi*0.75^2 rtol=1e-9
    @test collect(Tessella.Model._model_occ_get_center_of_mass(m,only(roots)...))≈
        [1.0,2.0,3.0] atol=1e-9
    m,roots=_iges_import("iges_disk_semicircles.igs")
    @test mass(m,only(roots))≈pi rtol=1e-9
    m,roots=_iges_import("iges_gmsh_box_hole.igs")
    @test first.(roots)==fill(2,7)
    masses=sort([mass(m,dt) for dt in roots])
    @test masses[1:5]≈[2.,2.,2.,2.,2pi*0.4] rtol=1e-9
    # The hole circles run against their plane's normal; their exact
    # pcurve is the reversed circle (a fitted one measured 3.4979419).
    hole=4-pi*0.4^2
    @test masses[6:7]≈[hole,hole] rtol=1e-9
    # The welded seam meshes conformally: the IGES sphere's surface mesh is
    # closed (Gmsh 4.15.2 leaves 22 open mesh edges and 10 doubled nodes
    # along its two seam copies).
    A=Tessella.API
    A.initialize()
    try
        A.option("General.Terminal",0)
        A.model.occ.import_shapes(joinpath(FIXTURES,"iges_gmsh_sphere.igs"))
        A.model.occ.synchronize()
        A.option("Mesh.MeshSizeMax",0.3)
        A.mesh.generate(2)
        _,_,cells=A.mesh.get_elements(2)
        incidence=Dict{Tuple{UInt64,UInt64},Int}()
        for group in cells,i in 1:3:length(group),(a,b) in ((0,1),(1,2),(2,0))
            edge=minmax(group[i+a],group[i+b])
            incidence[edge]=get(incidence,edge,0)+1
        end
        @test !isempty(incidence) && all(==(2),values(incidence))
    finally
        A.finalize()
    end
end

@testset "IGES roots are the entities no other record references" begin
    # OpenCASCADE transfers only unshared entities; binding whatever a
    # binder did not visit bound a 142's parameter-space curves, a
    # revolve's generatrix and a composite's members as free geometry.
    # Gmsh 4.15.2 counts (points, curves, surfaces) are given beside each
    # case; a welded seam pair is one curve here where Gmsh keeps two.
    counts(m)=Tuple(count(e->e[1]==d,model_entities(m)) for d in 0:2)
    for (name,expected) in (
            ("brep_curve142_dual_space_box.igs",(24,24,6)),  # Gmsh 24,24,6
            ("iges_occ_revolve_tabulated.igs",(9,10,3)),     # Gmsh 9,10,3
            ("iges_gmsh_cylinder.igs",(4,5,3)),              # Gmsh 4,6,3
            ("iges_gmsh_cone.igs",(4,5,3)),                  # Gmsh 4,6,3
            ("iges_gmsh_torus.igs",(1,2,1)),                 # Gmsh 1,4,1
            ("iges_gmsh_sphere.igs",(2,3,1)),                # Gmsh 2,4,1
            ("iges_gmsh_box_hole.igs",(28,29,7)))            # Gmsh 28,30,7
        m,roots=_iges_import(name)
        @test counts(m)==expected
        @test first.(roots)==fill(2,expected[3])
    end
    # The 402 group of a Gmsh-written file is the root: its members bind
    # in the group's order.
    m,roots=_iges_import("iges_gmsh_cylinder.igs")
    @test [Tessella.Model._model_occ_get_mass(m,dt...) for dt in roots]≈
        [2pi,pi/4,pi/4] rtol=1e-9
    # A pointer cycle is rejected before anything binds.
    mktempdir() do dir
        curves=read(joinpath(FIXTURES,"iges_occ_curves.igs"),String)
        path=joinpath(dir,"cycle.igs")
        write(path,replace(curves,"102,2,1,3;"=>"102,2,1,7;"))
        m=GeoModel();k0=deepcopy(m.occ_kernel)
        @test_throws "cyclic IGES reference" _model_occ_import_shapes(m,path)
        @test m.occ_kernel==k0
    end
end

@testset "IGES 124 matrices apply as OpenCASCADE applies them" begin
    # OpenCASCADE applies only the matrix an entity references, not that
    # matrix's own DE-7 pointer: Gmsh 4.15.2 places the line under
    # rotate(90 deg z) then translate(10,0,0) at (0,0,0)-(0,1,0), where
    # IGES 5.3 composes the chain to (10,0,0)-(10,1,0), and the chained
    # 190 box where its first matrix alone puts it.
    m,roots=_iges_import("iges_transform_chain.igs")
    @test collect(model_bounding_box(m,only(roots)...))≈
        [0.0,0.0,0.0,0.0,1.0,0.0] atol=1e-6
    # The chained 190 boxes sit where their first matrix alone puts them,
    # also when the 142 prefers its parameter curve over the model curve
    # written at the chain's position; a single composed matrix moves the
    # box there (Gmsh 4.15.2 boxes).
    for (name,box) in (
            ("brep_plane190_chain_box.igs",[-0.5,-0.25,1.0,0.5,0.75,2.0]),
            ("brep_plane190_chain_three_box.igs",[-0.5,-0.25,1.0,0.5,0.75,2.0]),
            ("brep_plane190_chain_model_box.igs",[-0.5,-0.25,1.0,0.5,0.75,2.0]),
            ("brep_plane190_chain_collapsed_box.igs",[1.81,-2.95,3.4,3.45,-1.23,4.8]))
        m,roots=_iges_import(name)
        @test collect(model_bounding_box(m,-1,-1))≈box atol=1e-6
        @test [Tessella.Model._model_occ_get_mass(m,dt...) for dt in roots]≈
            ones(6) rtol=1e-12
    end
end

@testset "IGES 150 blocks follow their local axes" begin
    # IGES 5.3 section 4.29: the block spans L, W, H along its local X axis
    # (I1,J1,K1), Z x X and its Z axis (I2,J2,K2); the axes were ignored.
    mass(m,dt)=Tessella.Model._model_occ_get_mass(m,dt...)
    m,roots=_iges_import("iges_block_axes.igs")    # X=(0,1,0): 2 along +y
    @test roots==[(3,1)]
    @test mass(m,(3,1))≈2.0 rtol=1e-12
    @test collect(model_bounding_box(m,3,1))≈[-1.,0.,0.,0.,2.,1.] atol=1e-6
    m,roots=_iges_import("iges_block_rotated.igs") # X=(1,1,0)/sqrt2 at (1,2,3)
    @test roots==[(3,1)]
    @test mass(m,(3,1))≈2.0 rtol=1e-12
    @test collect(model_bounding_box(m,3,1))≈
        [1-sqrt(0.5),2.0,3.0,1+sqrt(2),2+1.5sqrt(2),4.0] atol=1e-6
end

@testset "IGES 128 iso-curves weld only on a certified seam" begin
    # The patch's u=0 and u=1 curves agree at the nine samples v=j/8 but
    # are 30.93 apart at v=1/16; welding them broke the face (get_mass
    # threw in constrained_delaunay). Gmsh 4.15.2 keeps 2 points, 4 curves.
    m,roots=_iges_import("iges_seam_gap_bspline.igs")
    @test roots==[(2,1)]
    @test Tuple(count(e->e[1]==d,model_entities(m)) for d in 0:2)==(2,4,1)
end

@testset "IGES 120/122 faces turn their normals as OpenCASCADE does" begin
    # OpenCASCADE orients a 120 face by dS/dt x dS/dtheta (t along the
    # generatrix, theta about the axis) and a 122 face by the directrix
    # tangent x the generatrix. The tensor revolve turned the other way
    # and the analytic records always outward. Gmsh 4.15.2 normals:
    A=Tessella.API
    for (name,face,point,normal) in (
            ("iges_gmsh_sphere.igs",1,[1.,0.,0.],[1.,0.,0.]),
            ("iges_gmsh_hemisphere.igs",1,[sqrt(.5),0.,sqrt(.5)],
             [sqrt(.5),0.,sqrt(.5)]),
            # the wall of the box's hole faces the hole's axis
            ("iges_gmsh_box_hole.igs",7,[1.4,1.,.5],[-1.,0.,0.]),
            ("iges_gmsh_cone.igs",1,[.625,0.,1.5],[4.,0.,1.]/sqrt(17)),
            ("iges_gmsh_torus.igs",1,[2.5,0.,0.],[1.,0.,0.]),
            ("iges_revolution_transform.igs",1,[10.,1.5,.5],
             [0.,-sqrt(.5),sqrt(.5)]),
            ("iges_tabulated_arc.igs",1,[1+sqrt(.5),1+sqrt(.5),1.5],
             [sqrt(.5),sqrt(.5),0.]))
        A.initialize()
        try
            A.option("General.Terminal",0)
            A.model.occ.import_shapes(joinpath(FIXTURES,name))
            A.model.occ.synchronize()
            uv=A.model.get_parametrization(2,face,point)
            @test A.model.get_value(2,face,uv)≈point atol=1e-9
            @test A.model.get_normal(face,uv)≈normal atol=1e-9
        finally
            A.finalize()
        end
    end
end

@testset "IGES unsupported-entity blockers" begin
    mktempdir() do dir
        # 104 conic arc — no supported geometry root at all.
        path=joinpath(dir,"conic.igs")
        write(path,_mini_iges(104,[104,0.,0.,0.,0.,1.,0.,0.,0.,0.,1.,0.,0.]))
        m=GeoModel()
        err=try
            _model_occ_import_shapes(m,path);nothing
        catch e
            e
        end
        @test err isa ArgumentError
        @test occursin("no supported IGES geometry",sprint(showerror,err))
        # A lone 118 ruled surface is likewise outside the bound set.
        path2=joinpath(dir,"ruled.igs")
        write(path2,_mini_iges(118,[118,0,0,1,2,0,0]))
        err2=try
            _model_occ_import_shapes(m,path2);nothing
        catch e
            e
        end
        @test err2 isa ArgumentError
        @test occursin("no supported IGES geometry",sprint(showerror,err2))
        # A malformed .igs (not ASCII) rejects at the record layer.
        path3=joinpath(dir,"binary.igs")
        write(path3,"Tessella-ümlaut")
        err3=try
            _model_occ_import_shapes(m,path3);nothing
        catch e
            e
        end
        @test err3 isa ArgumentError
        @test occursin("ASCII",sprint(showerror,err3))
    end
end
