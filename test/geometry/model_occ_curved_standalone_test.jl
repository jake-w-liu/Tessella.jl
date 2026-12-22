# Standalone `mesh_model_surface` on parametric OCC faces.
#
# `_model_occ_curved_surface_mesh` tessellates a curved face's (u,v) domain —
# but previously ran only inside a volume PLC, so `mesh_model_surface` (and
# `generate(2)`) rejected every curved OCC face at the planar gate, while
# upstream `meshGFace` takes the parametric path on OCC faces regardless of
# whether the face bounds a volume. `mesh_model_surface` now routes
# `_model_occ_curved_surface` faces — analytic Cylinder/Sphere/Cone/Torus
# records and tensor patches carrying edge pcurves (trimmed NURBS, lofts,
# materialized shells) — through the same kernel, honoring the shared
# Mesh.Algorithm admission. Boundary nodes keep their canonical
# `_periodic_curve_point` coordinates so neighbouring faces still weld
# bitwise; no boundary writeback is needed (or possible — a seam-welded
# patch has no conventional edge chain). Ordinary smoothing acts in UV
# before lifting the surface. A background size field drives the sized fill (see
# `api_occ_meshing_test.jl`). Faces bounded by degenerate pole/apex
# edges mesh through a collapsed-row pole fan — see
# `model_occ_pole_fan_test.jl`.

using Test
using Tessella
const M=Tessella.Model
const MT=Tessella.MeshTypes

# Every mesh node satisfies the analytic cylinder band |ρ|=r, z0≤z≤z1.
function _on_cylinder(mesh,r,z0,z1;atol=1e-9)
    for j in axes(mesh.coords,2)
        abs(hypot(mesh.coords[1,j],mesh.coords[2,j])-r)<=atol || return false
        z0-atol<=mesh.coords[3,j]<=z1+atol || return false
    end
    return true
end

_coord_bits(mesh,j)=ntuple(i->reinterpret(UInt64,mesh.coords[i,j]),3)
_coord_set(mesh)=Set(_coord_bits(mesh,j) for j in axes(mesh.coords,2))

_error(f)=try;f();nothing catch err;err end

@testset "standalone curved OCC faces mesh in their (u,v) domain" begin
    # Materialized cylinder: the lateral is a `:cylinder` face with rim/seam
    # pcurves; the caps stay planar. Standalone meshing used to reject the
    # lateral with "Surface[1] is a Cylinder".
    m=GeoModel()
    M._model_occ_add_cylinder!(m,0.0,0.0,0.0,0.0,0.0,2.0,1.0;tag=1)
    M._model_occ_synchronize!(m)
    barrel=findfirst(==(:cylinder),m.surface_types)
    mesh=M.mesh_model_surface(m,barrel)
    @test MT.validate(mesh).ok
    @test MT.ntris(mesh)>0
    @test _on_cylinder(mesh,1.0,0.0,2.0)
    # The caps still take the planar path and weld the shared rim nodes
    # bitwise — `_periodic_curve_point` canonical coordinates on both sides.
    cap=findfirst(==(:plane),m.surface_types)
    cmesh=M.mesh_model_surface(m,cap)
    @test MT.validate(cmesh).ok
    shared=intersect(_coord_set(mesh),_coord_set(cmesh))
    @test length(shared)>=4          # rim circle births on both faces

    # A half-sector lateral (`angle=π`) carries a trimmed uv window with
    # certified seam edges — the same kernel the volume PLC uses.
    ms=GeoModel()
    M._model_occ_add_cylinder!(ms,0.0,0.0,0.0,0.0,0.0,2.0,1.0;
                               tag=1,angle=pi)
    M._model_occ_synchronize!(ms)
    sector=findfirst(==(:cylinder),ms.surface_types)
    smesh=M.mesh_model_surface(ms,sector)
    @test MT.validate(smesh).ok
    @test MT.ntris(smesh)>0
    @test _on_cylinder(smesh,1.0,0.0,2.0)
    # The θ∈[0,π] sector spans x∈[-r,r] but stays on the y≥0 half.
    for j in axes(smesh.coords,2)
        @test smesh.coords[2,j]>=-1e-9
    end

    # NURBS-converted lateral: `convertToNURBS` rebinds the face to a
    # quadratic-rational patch and transports every boundary pcurve into
    # its rational chart. The kernel's `_occ_surface_point` lift evaluates
    # the patch through `_model_nurbs_surface_d2`.
    mn=GeoModel()
    M._model_occ_add_cylinder!(mn,0.0,0.0,0.0,0.0,0.0,2.0,1.0;tag=1)
    M._model_occ_convert_to_nurbs!(mn,[(3,1)],"test")
    M._model_occ_synchronize!(mn)
    nlat=findfirst(==(:cylinder),mn.surface_types)
    ng=mn.surface_geometry[nlat]
    @test hasproperty(ng,:patch) && hasproperty(ng,:analytic_chart)
    nmesh=M.mesh_model_surface(mn,nlat)
    @test MT.validate(nmesh).ok
    @test MT.ntris(nmesh)>0
    @test _on_cylinder(nmesh,1.0,0.0,2.0)

    # A materialized sphere face is bounded by degenerate pole edges whose
    # pcurves span an entire collapsed uv row — the kernel fans the pole
    # through the ordinary boundary chain + bitwise weld; the dedicated
    # coverage lives in `model_occ_pole_fan_test.jl`. A quick reachability
    # check stays here since this path used to reject outright.
    mp=GeoModel()
    M._model_occ_add_sphere!(mp,0.0,0.0,0.0,1.5;tag=1)
    M._model_occ_synchronize!(mp)
    sface=findfirst(==(:sphere),mp.surface_types)
    pmesh=M.mesh_model_surface(mp,sface)
    @test MT.validate(pmesh).ok
    @test MT.ntris(pmesh)>0
end

@testset "trimmed cylinder band meshes standalone" begin
    # `addTrimmedSurface` on a curved base: a quad wire on the barrel's
    # front patch (θ∈[0,½], z∈[2,2.5]) is projected edge-wise — the two
    # chords become spl2d pcurves and the two axial lines lin2d — and the
    # record is marked `trimmed` with `vertex_uv`. Constructed at the
    # kernel/Model level so the check also runs under minimal compilation
    # (the public arc entry points route through an llvmcall intrinsic).
    m=GeoModel()
    M._model_occ_add_cylinder!(m,0.0,0.0,0.0,0.0,0.0,4.0,1.0;tag=1)
    M._model_occ_synchronize!(m)
    barrel=findfirst(==(:cylinder),m.surface_types)
    h=0.5
    a=M._model_occ_add_point!(m,1.0,0.0,2.0)
    b=M._model_occ_add_point!(m,cos(h),sin(h),2.0)
    c=M._model_occ_add_point!(m,1.0,0.0,2.5)
    d=M._model_occ_add_point!(m,cos(h),sin(h),2.5)
    l1=M._model_occ_add_line!(m,a,b)
    l2=M._model_occ_add_line!(m,b,d)
    l3=M._model_occ_add_line!(m,d,c)
    l4=M._model_occ_add_line!(m,c,a)
    w=M._model_occ_add_wire!(m,[l1,l2,l3,l4];check_closed=true)
    ft=M._model_occ_trimmed_surface(m,-1,w,barrel)
    M._model_occ_synchronize!(m)
    sg=m.surface_geometry[ft]
    @test get(sg,:trimmed,false) && hasproperty(sg,:pcurves)
    mesh=M.mesh_model_surface(m,ft)
    @test MT.validate(mesh).ok
    @test MT.ntris(mesh)>0
    # Every emitted node lies on the barrel inside the trimmed band.
    @test _on_cylinder(mesh,1.0,2.0,2.5;atol=1e-8)
    # The source chords stay available to other shapes. The trim has its
    # own lifted edges whose 3-D evaluator agrees with the face chart.
    @test m.curve_types[l1]==m.curve_types[l3]==:line
    @test !haskey(sg.pcurves,l1) && !haskey(sg.pcurves,l3)
    @test haskey(sg.pcurves,l2) && haskey(sg.pcurves,l4)
    for (edge,entry) in sg.pcurves
        g=m.curve_geometry[edge]
        for f in (0.0,0.31,0.5,0.77,1.0)
            t=g.t0+f*(g.t1-g.t0)
            uv=M._occ_pcurve_d0(entry.fwd,t)
            exact=M._occ_surface_point(sg,uv...)
            @test maximum(abs,M._model_curve_point(m,edge,t,"trim").-exact)<1e-8
        end
    end
end

@testset "OCC smoothing preserves lower entities and the face chart" begin
    for kind in (:cylinder,:sphere)
        m=GeoModel()
        if kind===:cylinder
            M._model_occ_add_cylinder!(m,0.0,0.0,0.0,0.0,0.0,2.0,1.0;tag=1)
        else
            M._model_occ_add_sphere!(m,0.0,0.0,0.0,1.0;tag=1)
        end
        M._model_occ_synchronize!(m)
        t=findfirst(==(kind),m.surface_types)
        m.meshing.native_smoothing=0
        direct=M.mesh_model_surface(m,t)
        production=M.mesh_model_surface(m,t;_return_surface_production=true)
        # Gmsh 4.15.2 uses per-face Smoother only in transfinite generation.
        M.set_smoothing!(m,2,t,3)
        @test isequal(M.mesh_model_surface(m,t).coords,direct.coords)
        @test isequal(M.mesh_model_surface(m,t;_return_surface_production=true).mesh.coords,
                      production.mesh.coords)
        m.meshing.native_smoothing=3
        moved=M.mesh_model_surface(m,t)
        smoothed=M.mesh_model_surface(m,t;_return_surface_production=true)
        @test MT.validate(moved).ok && MT.validate(smoothed.mesh).ok
        @test direct.tris==moved.tris && production.mesh.tris==smoothed.mesh.tris
        @test moved.coords!=direct.coords && smoothed.mesh.coords!=production.mesh.coords
        @test smoothed.node_tags==production.node_tags
        @test smoothed.node_owners==production.node_owners
        @test smoothed.retained_nodes==production.retained_nodes
        boundary=findall(owner->owner[1]<2,production.node_owners)
        @test all(smoothed.retained_nodes[boundary])
        @test all(i->isequal(smoothed.node_parameters[i],production.node_parameters[i]) &&
                     _coord_bits(smoothed.mesh,i)==_coord_bits(production.mesh,i),boundary)
        @test all(i->isequal(M._occ_surface_point(m.surface_geometry[t],
                            smoothed.node_parameters[i]...),Tuple(smoothed.mesh.coords[:,i])),
                  findall(owner->owner[1]==2,production.node_owners))
        rim=Set(_coord_bits(direct,i) for i in axes(direct.coords,2)
                if abs(direct.coords[2,i])<1e-12 && direct.coords[1,i]>=0 ||
                   kind===:cylinder && direct.coords[3,i] in (0.0,2.0))
        @test !isempty(rim) && rim ⊆ _coord_set(moved)
        @test kind===:cylinder ? _on_cylinder(moved,1.0,0.0,2.0) :
              all(p->abs(hypot(p...)-1)<1e-12,eachcol(moved.coords))
    end
end

@testset "OCC recombination on unparametrized imported nodes" begin
    m=GeoModel()
    M._model_occ_add_cylinder!(m,0.,0.,0.,0.,0.,2.,1.;tag=1)
    M._model_occ_synchronize!(m)
    t=findfirst(==(:cylinder),m.surface_types)
    product=M.mesh_model_surface(m,t;_return_surface_production=true)
    curve=findfirst(owner->owner[1]==1,product.node_owners)
    face=findfirst(owner->owner[1]==2,product.node_owners)
    product.node_parameters[curve]=nothing
    product.node_parameters[face]=nothing
    geometry=m.surface_geometry[t]
    protected=M._occ_recombine_protected(m,t,product,geometry,1.0,"test")
    @test !isempty(protected)
    @test product.node_parameters[curve]===nothing && product.node_parameters[face]===nothing
    product.mesh.coords[:,face].=(2.0,0.0,1.0)
    err=_error(()->M._occ_recombine_protected(m,t,product,geometry,1.0,"test"))
    @test err isa ArgumentError
    @test occursin("cannot be projected onto OCC Surface[$t]",sprint(showerror,err))
end

function _occ_cell_edges(mesh)
    edges=Dict{NTuple{2,Int32},Int}()
    for block in mesh.blocks,cell in eachcol(block.nodes),i in eachindex(cell)
        edge=minmax(cell[i],cell[mod1(i+1,length(cell))])
        edges[edge]=get(edges,edge,0)+1
    end
    return edges
end

@testset "OCC recombination preserves the welded surface" begin
    for kind in (:cylinder,:sphere),algo in (0,1)
        m=GeoModel()
        if kind===:cylinder
            M._model_occ_add_cylinder!(m,0.,0.,0.,0.,0.,2.,1.;tag=1)
        else
            M._model_occ_add_sphere!(m,0.,0.,0.,1.;tag=1)
        end
        M._model_occ_synchronize!(m)
        t=findfirst(==(kind),m.surface_types)
        m.meshing.recombine_algo=algo
        M.set_recombine!(m,2,t)
        algo==1 && M.set_reverse!(m,2,t,true)
        for generated in (false,true)
            result=M.mesh_model_surface(m,t;_return_surface_production=generated)
            mesh=generated ? result.mesh : result
            @test validate(mesh).ok
            @test any(block->block.msh==3 && size(block.nodes,2)>0,mesh.blocks)
            @test all(block->block.msh in (2,3),mesh.blocks)
            edges=_occ_cell_edges(mesh)
            cells=sum(size(block.nodes,2) for block in mesh.blocks)
            @test size(mesh.coords,2)-length(edges)+cells==(kind===:sphere ? 2 : 0)
            @test maximum(values(edges))==2
            if kind===:sphere
                @test all(==(2),values(edges))
                @test all(p->abs(hypot(p...)-1)<1e-12,eachcol(mesh.coords))
                for pole in values(m.points)
                    row=only(i for i in axes(mesh.coords,2) if Tuple(mesh.coords[:,i])==pole)
                    @test all(block->block.msh==2 || !(row in block.nodes),mesh.blocks)
                end
            else
                @test _on_cylinder(mesh,1.,0.,2.)
                @test all(pair->last(pair)==2 || begin
                    a,b=first(pair)
                    mesh.coords[3,a]==mesh.coords[3,b] && mesh.coords[3,a] in (0.,2.)
                end,edges)
            end
            # Both diagonal splits of every quad must point toward the
            # requested side. The cylinder axis and sphere centre are inside.
            center=kind===:sphere ? (0.,0.,0.) : (0.,0.,1.)
            sign=algo==1 ? -1 : 1
            @test all(sign*MT.tet_signed_volume(center,
                      (Tuple(mesh.coords[:,cell[mod1(i+k,length(cell))]]) for k in 0:2)...)>0
                      for block in mesh.blocks for cell in eachcol(block.nodes)
                      for i in eachindex(cell))
            if generated
                @test allunique(result.node_tags)
                @test length(result.element_tags)==cells && allunique(result.element_tags)
                @test all(i->isequal(M._occ_surface_point(m.surface_geometry[t],
                           result.node_parameters[i]...),Tuple(mesh.coords[:,i])),
                          findall(owner->owner[1]==2,result.node_owners))
                # The meridian is a real Curve even after both sides weld.
                seam=only(c for (c,v) in m.curves if v[1]!=v[2])
                rows=findall(==((1,Int32(seam))),result.node_owners)
                sort!(rows;by=i->result.node_parameters[i][1])
                @test length(rows)>=2
                @test all(i->get(edges,minmax(rows[i],rows[i+1]),0)==2,1:length(rows)-1)
            end
        end
    end
end

# recombineIntoQuads runs RelocateVertices, the two-quad and diamond passes and
# quadsToTriangles after the pairing; on curved OCC faces only the pairing ran,
# so the OCC cylinder (r=1, height 2, MeshSizeMax 0.25) kept Gmsh's
# RecombineOptimizeTopology=0 counts: 230/56/225 (quads/triangles/face nodes)
# simple and 258/0/225 Blossom, where Gmsh 4.15.2 gives 228/56/223 and 256/0/223.
@testset "OCC recombination runs the topological and relocation passes" begin
    function cylinder(algo;topology=5,repositioning=1)
        A=Tessella.API
        A.initialize()
        try
            A.option("General.Terminal",0)
            A.model.occ.add_cylinder(0.,0.,0.,0.,0.,2.,1.;tag=1)
            A.model.occ.synchronize()
            A.option("Mesh.MeshSizeMax",0.25)
            A.option("Mesh.RecombinationAlgorithm",algo)
            A.option("Mesh.RecombineOptimizeTopology",topology)
            A.option("Mesh.RecombineNodeRepositioning",repositioning)
            A.mesh.set_recombine(2,1)
            @test validate(A.mesh.generate(2)).ok
            ids,xyz,uv=A.mesh.get_nodes(2,1)
            @test A.model.get_value(2,1,uv) ≈ xyz atol=1e-12
            @test all(p->abs(hypot(p[1],p[2])-1)<1e-12 && 0<=p[3]<=2,
                      eachcol(reshape(xyz,3,:)))
            types,tags,flat=A.mesh.get_elements(2,1)
            counts=Dict(t=>length(v) for (t,v) in zip(types,tags))
            seam=Set(first(A.mesh.get_nodes(1,2)))
            fixed=Set{UInt64}()
            for (t,v) in zip(types,flat),cell in eachcol(reshape(v,t+1,:))
                isdisjoint(seam,cell) || union!(fixed,cell)
            end
            return (positions=Dict(i=>Tuple(x) for (i,x) in zip(ids,eachcol(reshape(xyz,3,:)))),
                    fixed=fixed,counts=(counts[3],get(counts,2,0),length(ids)))
        finally
            A.finalize()
        end
    end
    for algo in (0,1)
        plain=cylinder(algo;topology=0,repositioning=0)
        relocated=cylinder(algo;topology=0)
        final=cylinder(algo)
        # The topological passes remove face nodes (or none, where the last digits of
        # sin and cos differ: ARM); the relocations move them on the cylinder, but
        # none next to a seam Curve node.
        @test length(final.positions)<length(plain.positions)+(Sys.ARCH!==:x86_64)
        @test keys(plain.positions)==keys(relocated.positions)
        moved=[i for i in keys(plain.positions) if plain.positions[i]!=relocated.positions[i]]
        @test !isempty(moved) && !isempty(relocated.fixed)
        @test isdisjoint(moved,relocated.fixed)
        if Sys.iswindows() && Sys.ARCH===:x86_64
            @test final.counts==(algo==0 ? (228,56,223) : (256,0,223))
            @test plain.counts==(algo==0 ? (230,56,225) : (258,0,225))
        end
    end
end

@testset "generated OCC quadrangles retain curve nodes and face UVs" begin
    A=Tessella.API
    try
        A.initialize()
        A.model.occ.add_cylinder(0,0,0,0,0,2,1;tag=1)
        A.model.occ.synchronize()
        A.mesh.set_recombine(2,1)
        A.mesh.set_smoothing(2,1,3)
        A.option("Mesh.Smoothing",3)
        mesh=A.mesh.generate(2)
        @test validate(mesh).ok
        types,tags,connectivity=A.mesh.get_elements(2,1)
        @test 3 in types && allunique(vcat(tags...))
        nodes,world,uv=A.mesh.get_nodes(2,1)
        @test length(uv)==2*length(nodes)>0
        @test A.model.get_value(2,1,uv)≈world atol=1e-12
        @test Set(A.mesh.get_nodes(1,2,true)[1]) ⊆ Set(vcat(connectivity...))
    finally
        A.finalize()
    end
end

@testset "curved surface algorithm and attribute admission" begin
    function _sector()
        m=GeoModel()
        M._model_occ_add_cylinder!(m,0.0,0.0,0.0,0.0,0.0,2.0,1.0;
                                   tag=1,angle=pi)
        M._model_occ_synchronize!(m)
        return m,findfirst(==(:cylinder),m.surface_types)
    end
    # Mesh.Algorithm admission is shared with the volume path: 7 (BAMG) is
    # implemented on curved faces through the metric producer — without an
    # anisotropic background size field it rejects loudly with the field
    # requirement rather than a not-implemented claim.
    m,lat=_sector()
    M.set_algorithm!(m,2,lat,7)
    err=_error(()->M.mesh_model_surface(m,lat))
    @test err isa ArgumentError
    @test occursin("anisotropic",sprint(showerror,err))
    m,lat=_sector()
    m.meshing.algorithm_2d=2   # AUTO resolves to Frontal-Delaunay off-plane
    amesh=M.mesh_model_surface(m,lat)
    @test MT.validate(amesh).ok
    @test MT.ntris(amesh)>0
    @test _on_cylinder(amesh,1.0,0.0,2.0)
    # Full-quad subdivision requires new boundary nodes. It is distinct
    # from the simple and Blossom pairing operations on the existing mesh.
    m,lat=_sector()
    m.meshing.recombine_all=true
    combined=M.mesh_model_surface(m,lat)
    @test validate(combined).ok
    @test any(block->block.msh==3,combined.blocks)
    @test _on_cylinder(combined,1.,0.,2.)
    # Mesh.Algorithm=3 supplies boundary nodes only. Interior diagonals
    # between two boundary nodes still pair on a trimmed sector.
    M.set_algorithm!(m,2,lat,3)
    initial=M.mesh_model_surface(m,lat)
    @test validate(initial).ok
    @test any(block->block.msh==3,initial.blocks)
    @test _on_cylinder(initial,1.,0.,2.)
    for mode in (2,3,4)
        m.meshing.recombine_algo=mode
        err=_error(()->M.mesh_model_surface(m,lat))
        @test err isa ArgumentError
        @test occursin("Mesh.RecombinationAlgorithm",sprint(showerror,err))
    end
    # The sector has periodic support even when the trim spans half a turn.
    m,lat=_sector()
    m.embeds[(2,lat)]=NTuple{2,Int}[(0,1)]
    err=_error(()->M.mesh_model_surface(m,lat))
    @test err isa ArgumentError
    @test occursin("embedded",sprint(showerror,err))
end

@testset "Nonperiodic OCC charts preserve real lower chains through recombination" begin
    A=Tessella.API
    # Gmsh 4.15.2, degree-one saddle. Counts include both the coarse
    # recombination and the subdivision of its remaining triangles.
    for (algorithm,mode,embedded,count) in (
            (3,2,:none,32),(5,3,:none,64),(6,2,:none,98),(6,3,:none,92),
            (6,2,:curve,100),(6,3,:curve,96),(5,1,:curve,0),(6,0,:point,0),
            (3,-1,:curve,0),(6,3,:bezier,0),(5,2,:bezier,0),
            (1,2,:curve,0),(2,3,:point,0),(1,1,:curve,0),
            (7,-1,:curve,0),(7,2,:curve,0),(7,3,:point,0),(7,3,:bezier,0))
        A.initialize()
        try
            A.option("General.Terminal",0)
            A.option("Mesh.Algorithm",algorithm)
            occ=A.model.occ
            f=if embedded===:bezier
                control=[occ.add_point(x,y,.2*(x^2+y^2))
                         for y in (-1.,0.,1.) for x in (-1.,0.,1.)]
                occ.add_bezier_surface(control,3)
            else
                control=[occ.add_point(x,y,.1*x*y) for y in (-1.,1.) for x in (-1.,1.)]
                occ.add_bspline_surface(control,2;degree_u=1,degree_v=1)
            end
            point=embedded in (:curve,:point) ? occ.add_point(-.5,.3,-.015) : 0
            curve=embedded===:curve ? occ.add_line(point,occ.add_point(.4,.3,.012)) : 0
            occ.synchronize()
            curve!=0 && A.mesh.embed(1,[curve],2,f)
            embedded===:point && A.mesh.embed(0,[point],2,f)
            if mode>=0
                A.option("Mesh.RecombinationAlgorithm",mode)
                A.mesh.set_recombine(2,f)
            end
            if algorithm==7
                field=A.mesh.field.add("MathEvalAniso")
                for (name,value) in zip(("M11","M22","M33","M12","M13","M23"),
                                        ("16","4","1","0","0","0"))
                    A.mesh.field.set_string(field,name,value)
                end
                A.mesh.field.set_as_background_mesh(field)
            end
            reverse=embedded===:bezier
            reverse && A.mesh.set_reverse(2,f,true)
            reverse && mode==2 && A.option("Mesh.RecombineNodeRepositioning",0)
            A.mesh.generate(1)
            curves=A.model.get_entities(1)
            lower=[A.mesh.get_nodes(d,t,true) for (d,t) in curves]
            @test validate(A.mesh.generate(2)).ok
            @test lower==[A.mesh.get_nodes(d,t,true) for (d,t) in curves]
            types,tags,connectivity=A.mesh.get_elements(2,f)
            @test !isempty(types) && allunique(vcat(tags...))
            @test all(>(0),A.mesh.get_element_qualities(vcat(tags...),"minSICN"))
            if mode in (2,3)
                @test types==[3]
                if count>0 && Sys.iswindows() && Sys.ARCH===:x86_64
                    @test length(only(tags))==count
                end
            end
            nodes,xyz,uv=A.mesh.get_nodes(2,f)
            @test length(uv)==2length(nodes)
            isempty(nodes) || @test A.model.get_value(2,f,uv)≈xyz atol=2e-12
            alltags,allxyz,_=A.mesh.get_nodes()
            @test allunique(alltags)
            positions=Dict(tag=>Tuple(p) for (tag,p) in zip(alltags,eachcol(reshape(allxyz,3,:))))
            edges=Dict{Tuple{UInt64,UInt64},Int}()
            for (kind,flat) in zip(types,connectivity),cell in eachcol(reshape(flat,kind+1,:))
                for i in eachindex(cell)
                    a,b,c=ntuple(k->cell[mod1(i+k-1,length(cell))],3)
                    edge=minmax(a,b)
                    edges[edge]=get(edges,edge,0)+1
                    p,q,r=positions[a],positions[b],positions[c]
                    determinant=(q[1]-p[1])*(r[2]-p[2])-(q[2]-p[2])*(r[1]-p[1])
                    @test reverse ? determinant<0 : determinant>0
                end
            end
            @test maximum(values(edges))==2
            @test length(unique(vcat(connectivity...)))-length(edges)+sum(length,tags)==1
            if algorithm==7 && mode<0
                @test types==[2] && !isempty(nodes)
                # The directional size certificate is evaluated on the
                # lifted triangles, before optional recombination.
                @test all(keys(edges)) do (a,b)
                    dx,dy,dz=positions[a].-positions[b]
                    16dx^2+4dy^2+dz^2<=1+1e-12
                end
            end
            if point!=0
                @test only(A.mesh.get_nodes(0,point)[1]) in vcat(connectivity...)
            end
            for (d,t) in curves
                lines=reshape(only(A.mesh.get_elements(d,t)[3]),2,:)
                @test all(get(edges,minmax(line...),0)==(t==curve ? 2 : 1)
                          for line in eachcol(lines))
            end
        finally
            A.finalize()
        end
    end
end

@testset "Lifted OCC quadrangles keep positive corner Jacobians after relocation" begin
    A=Tessella.API
    # Heights 5 and 3 expose different failures. The steeper graphs can
    # have negative minSICN or minSJ. The shallower bowl has a concave
    # UV quadrangle even with positive 3D quality. MeshAdapt on the
    # steeper bowl also exercises a one-ULP-wide strip during refinement.
    cases=((1,5.,6,2),(2,5.,3,3),(2,3.,1,2),(2,5.,1,3))
    for (degree,height,algorithm,mode) in cases,reverse in (false,true)
        A.initialize()
        try
            A.option("General.Terminal",0)
            occ=A.model.occ
            coords=range(-1.,1.;length=degree+1)
            points=[occ.add_point(x,y,height*(degree==1 ? x*y : x^2+y^2))
                    for y in coords for x in coords]
            face=occ.add_bspline_surface(points,degree+1;degree_u=degree,degree_v=degree)
            occ.synchronize()
            A.option("Mesh.Algorithm",algorithm)
            A.option("Mesh.RecombinationAlgorithm",mode)
            A.mesh.set_recombine(2,face)
            A.mesh.set_reverse(2,face,reverse)
            @test validate(A.mesh.generate(2)).ok
            types,tags,connectivity=A.mesh.get_elements(2,face)
            @test 3 in types
            labels=vcat(tags...)
            @test allunique(labels)
            for name in ("minSICN","minSJ","eta")
                @test all(>(0),A.mesh.get_element_qualities(labels,name))
            end
            nodes,xyz,_=A.mesh.get_nodes(2,face,true)
            @test Set(nodes)==Set(vcat(connectivity...))
            # Both graphs project affinely to XY with positive determinant.
            xy=Dict(node=>(p[1],p[2]) for (node,p) in zip(nodes,eachcol(reshape(xyz,3,:))))
            for (kind,flat) in zip(types,connectivity)
                @test all(eachcol(reshape(flat,kind+1,:))) do cell
                    all(eachindex(cell)) do i
                        p,q,r=ntuple(k->xy[cell[mod1(i+k-1,length(cell))]],3)
                        turn=(q[1]-p[1])*(r[2]-p[2])-(q[2]-p[2])*(r[1]-p[1])
                        reverse ? turn<0 : turn>0
                    end
                end
            end
        finally
            A.finalize()
        end
    end
end

@testset "Invalid OCC patch embedding leaves the previous lower mesh intact" begin
    A=Tessella.API
    for dim in 0:1
        A.initialize()
        try
            A.option("General.Terminal",0)
            occ=A.model.occ
            control=[occ.add_point(x,y,.1*x*y) for y in (-1.,1.) for x in (-1.,1.)]
            f=occ.add_bspline_surface(control,2;degree_u=1,degree_v=1)
            # The line's endpoints both lie on the saddle. Its midpoint
            # does not, even when the 1D mesh consists of a single cell.
            entity=dim==0 ? occ.add_point(0.,0.,1.) :
                occ.add_line(occ.add_point(-.5,.3,-.015),occ.add_point(.4,-.3,-.012))
            occ.synchronize()
            A.mesh.embed(dim,[entity],2,f)
            dim==1 && A.mesh.set_transfinite_curve(entity,2)
            A.mesh.generate(1)
            before=A.mesh.get_nodes()
            err=_error(()->A.mesh.generate(2))
            @test err isa ArgumentError && occursin("embedded",sprint(showerror,err))
            @test before==A.mesh.get_nodes()
            @test isempty(first(A.mesh.get_elements(2,f)))
        finally
            A.finalize()
        end
    end
end
