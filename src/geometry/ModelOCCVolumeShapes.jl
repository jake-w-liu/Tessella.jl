# `gmsh.model.occ.addSurfaceLoop(surfaceTags, tag=-1, sewing=false)` — the
# `BRepPrim_Builder::MakeShell` + `AddShellFace` path: a shell over the
# bound faces, all FORWARD, with no closure check — upstream defers
# manifold validity to ShapeFix/meshing, and the emitted `m.surface_loops`
# entry follows the same deferred rule. With `sewing=true` upstream runs
# `BRepBuilderAPI_Sewing` and recursively rebinds the result: the sewed
# shell's faces are new TopoDS objects on a welded graph, so every member
# re-publishes under fresh tags. `_model_occ_sew_surface_loop!` mirrors
# that — coincident boundary vertices weld at `Precision::Confusion`,
# coincident edges (same endpoint pair + same curve locus) merge into one
# shared edge, and each member face re-publishes as a copy whose wires
# reference the welded graph. Member edges stored against the weld
# direction flip their wire flags and reparametrize their `lin2d`/`circ2d`
# pcurves onto the shared edge's parameter map; records that cannot carry
# the reversed trace refuse the weld instead of corrupting the face.
#
# `gmsh.model.occ.addVolume(shellTags, tag=-1)` —
# `BRepBuilderAPI_MakeSolid`: the first shell is the exterior, further
# shells are cavities.
#
# `gmsh.model.occ.addBox(x,y,z,dx,dy,dz,tag=-1)` — `BRepPrimAPI_MakeBox`
# between the two corner points; a zero extent rejects as "Degenerate
# box". The composed shell shares edges across faces like the sewn
# primitive, and the whole graph — 8 vertices, 12 edges, 6 wires, 6
# plane faces with `lin2d` pcurves, shell, solid — publishes atomically
# like `makeRectangle`/`makeDisk`.
#
# `gmsh.model.occ.addWedge(x,y,z,dx,dy,dz,tag=-1,ltx=0,zAxis)` —
# `BRepPrimAPI_MakeWedge`: the xz trapezoid (0,0)→(dx,0)→(ltx,dz)→(0,dz)
# in the `gp_Ax2(p,zAxis)` frame, extruded `dy` along +y. `ltx==0`
# collapses the top edge into the ridge vertex — a triangular profile,
# 5 faces rather than 6 — and `ltx==dx` reproduces the box layout. A
# zero extent rejects as "Degenerate wedge"; `zAxis` follows the same
# strict 3-vector contract as `add_torus`.

function _model_occ_add_surface_loop!(m::GeoModel,face_tags;tag=-1,
                                      sewing=false,autofix=true)
    caller="OCC.add_surface_loop"
    kernel=m.occ_kernel
    sewing=_flag(sewing,caller,"sewing")
    allocated=_model_occ_next_tag(kernel,-2,
        _model_occ_requested_tag(tag,caller),caller)
    haskey(kernel.bindings,(-2,allocated)) && throw(ArgumentError(
        "$caller: OCC Surface Loop[$allocated] already exists"))
    face_ids=UInt64[]
    for raw in face_tags
        current=_model_occ_requested_tag(raw,caller)
        id=get(kernel.bindings,(2,current),nothing)
        id===nothing && throw(ArgumentError(
            "$caller: unknown OCC Surface[$current]"))
        push!(face_ids,id)
    end
    sewing && !isempty(face_ids) &&
        return _model_occ_sew_surface_loop!(m,face_ids,allocated,caller)
    id=only(_model_occ_reserve_shapes(kernel,1,caller))
    uses=Tuple{UInt64,Bool}[(fid,false) for fid in face_ids]
    autofix && (uses=_model_occ_fix_shell_orientation(kernel,uses))
    _model_occ_bind_shape!(kernel,-2,allocated,id,
        _ModelOCCShape(-2,(uses=uses,),UInt64[f for (f,_) in uses]))
    kernel.next_shape=id+UInt64(1)
    return allocated
end

# ── ShapeFix_Shell / ShapeFix_Solid (`Geometry.OCCAutoFix`) ─────────────────
#
# Gmsh 4.15.2 runs ShapeFix_Shell on every surface loop it builds and
# ShapeFix_Solid on every volume while `Geometry.OCCAutoFix` is set (the
# default), so a shell assembled from faces whose natural normals point
# every way still bounds its solid. Without it the faces stayed FORWARD: a
# box rebuilt from its six faces measured -2 for 6, a box with a spherical
# cavity 4.19 for 59.81 (inertia -18064) and failed to mesh, and a cylinder
# had the inertia (2.094, 2.094, 2.513) for (3.665, 3.665, π).

# Signed uv area of a wire's stored traversal (shoelace over its sampled
# pcurves, each continued across the chart's periods from the previous
# end), or `nothing` for a wire without pcurves or one that closes only
# through the chart's identification (a band's rim, which bounds no area).
function _model_occ_wire_uv_area(kernel,rec,uses)
    pcurves=get(rec,:pcurves,nothing)
    (pcurves===nothing || isempty(uses)) && return nothing
    up=_brep_uperiod(rec); vp=_brep_vperiod(rec)
    area=0.0; origin=(0.0,0.0); last=nothing; previous=nothing
    for (eid,rev) in uses
        tag=get(kernel.shape_tags,eid,nothing)
        tag===nothing && return nothing
        entry=get(pcurves,tag[2],nothing)
        entry===nothing && return nothing
        pc=(rev && entry.rev!==nothing) ? entry.rev : entry.fwd
        pc===nothing && return nothing
        eg=kernel.shapes[eid].geometry.geometry
        t0,t1=rev ? (eg.t1,eg.t0) : (eg.t0,eg.t1)
        a=_occ_pcurve_d0(pc,t0)
        su=(previous===nothing || up==0.0) ? 0.0 : up*round((previous[1]-a[1])/up)
        sv=(previous===nothing || vp==0.0) ? 0.0 : vp*round((previous[2]-a[2])/vp)
        for k in 0:16
            p=_occ_pcurve_d0(pc,t0+(t1-t0)*k/16)
            q=(p[1]+su,p[2]+sv)
            if last===nothing
                origin=q; last=(0.0,0.0)
                continue
            end
            q=(q[1]-origin[1],q[2]-origin[2])
            area+=(last[1]*q[2]-last[2]*q[1])/2
            last=q
        end
        b=_occ_pcurve_d0(pc,t1)
        previous=(b[1]+su,b[2]+sv)
    end
    gap=max(abs(previous[1]-origin[1]),abs(previous[2]-origin[2]))
    gap<=1e-7*max(1.0,abs(origin[1]),abs(origin[2])) || return nothing
    return area
end

# Whether hole wire `wid` of face `fid` is stored wound like the face's
# outer wire (`true`: the hole runs the other way round on the face) or
# already in hole direction (`false`), by their uv windings; producers store
# holes either way (add_plane_surface as given, the Booleans in hole
# direction). Without a decidable winding, wound like the outer wire.
function _model_occ_hole_stored_outer_like(kernel,fid,wid)
    shape=kernel.shapes[fid]; rec=shape.geometry.geometry
    outer=_model_occ_wire_uv_area(kernel,rec,kernel.shapes[first(shape.children)].geometry.uses)
    area=_model_occ_wire_uv_area(kernel,rec,kernel.shapes[wid].geometry.uses)
    (outer===nothing || area===nothing) && return true
    return (area>=0.0)==(outer>=0.0)
end

# Which wires of a face run against their stored order on it: BRepBuilderAPI_
# MakeFace holds the holes of add_plane_surface REVERSED (`holes_reversed`);
# elsewhere a hole does when it is stored wound like the outer wire.
function _model_occ_reversed_holes(kernel,shape)
    backwards=falses(length(shape.children))
    length(backwards)>1 || return backwards
    if get(shape.geometry,:holes_reversed,false)
        backwards[2:end].=true
        return backwards
    end
    rec=shape.geometry.geometry
    outer=_model_occ_wire_uv_area(kernel,rec,
        kernel.shapes[first(shape.children)].geometry.uses)
    for k in 2:length(backwards)
        area=outer===nothing ? nothing : _model_occ_wire_uv_area(
            kernel,rec,kernel.shapes[shape.children[k]].geometry.uses)
        backwards[k]=area===nothing || (area>=0.0)==(outer>=0.0)
    end
    return backwards
end

# The edges a face's boundary runs, each with its sense (`true`: against
# the edge) in the face's natural orientation: OpenCASCADE holds the outer
# wire counterclockwise about the face normal and every hole clockwise, and
# producers store them either way, so the uv winding of the wire decides. An
# outer wire without pcurves counts as counterclockwise, a hole without them
# as stored like the outer wire.
# Seam edges (twice in the face) and degenerate edges bound no neighbour.
function _model_occ_face_edge_senses(kernel,fid)
    shape=kernel.shapes[fid]; rec=shape.geometry.geometry
    senses=Pair{UInt64,Bool}[]; count=Dict{UInt64,Int}()
    clockwise=false
    for (k,wid) in enumerate(shape.children)
        uses=kernel.shapes[wid].geometry.uses
        area=_model_occ_wire_uv_area(kernel,rec,uses)
        flip=if k==1
            clockwise=area!==nothing && area<0.0
        else
            area===nothing ? !clockwise : area>=0.0
        end
        for (eid,rev) in uses
            get(kernel.shapes[eid].geometry,:kind,nothing)===:degenerate && continue
            count[eid]=get(count,eid,0)+1
            push!(senses,eid=>xor(rev,flip))
        end
    end
    return Pair{UInt64,Bool}[e=>s for (e,s) in senses if count[e]==1]
end

# A binary min-heap of face indices in a vector.
function _occ_heap_push!(h::Vector{Int},x::Int)
    push!(h,x); i=length(h)
    while i>1
        p=i>>1
        h[p]<=h[i] && break
        h[p],h[i]=h[i],h[p]; i=p
    end
    return h
end
function _occ_heap_pop!(h::Vector{Int})
    top=h[1]; last=pop!(h)
    isempty(h) && return top
    h[1]=last; i=1; n=length(h)
    while true
        l=2i; r=l+1; k=i
        l<=n && h[l]<h[k] && (k=l)
        r<=n && h[r]<h[k] && (k=r)
        k==i && break
        h[k],h[i]=h[i],h[k]; i=k
    end
    return top
end

# `ShapeFix_Shell::FixFaceOrientation`: the faces in the order they join
# the shell — always the first listed face sharing an edge with those
# already placed (a disconnected face starts a new run) — each used so that
# every edge it shares with a placed face runs the other way there; the
# first face keeps its orientation. An edge of more than two faces, along which
# a shell touches itself, tells nothing. Gmsh 4.15.2 lists a box's faces
# [1..6] as 1, 3, 2, 4, 5, 6 and its [6..1] as 6, 4, 5, 3, 2, 1.
# `faces` are pairs of a face and whether it is used reversed.
function _model_occ_fix_shell_orientation(kernel,faces)
    n=length(faces)
    senses=[Pair{UInt64,Bool}[e=>xor(s,reversed) for (e,s) in _model_occ_face_edge_senses(kernel,f)]
            for (f,reversed) in faces]
    edge_faces=Dict{UInt64,Vector{Int}}()
    for i in 1:n, (e,_) in senses[i]
        push!(get!(()->Int[],edge_faces,e),i)
    end
    foreach(s->filter!(((e,_),)->length(edge_faces[e])<=2,s),senses)
    placed=falses(n); owner=Dict{UInt64,Bool}()   # edge => sense in the shell
    candidates=Int[]                                # min-heap of face indices
    uses=Tuple{UInt64,Bool}[]
    next_start=1
    while length(uses)<n
        i=0
        while !isempty(candidates)
            j=_occ_heap_pop!(candidates)
            placed[j] || (i=j; break)
        end
        if i==0
            while placed[next_start]; next_start+=1; end
            i=next_start
        end
        flag=false
        for (e,s) in senses[i]
            hit=get(owner,e,nothing)
            hit===nothing && continue
            flag=s==hit
            break
        end
        placed[i]=true
        push!(uses,(faces[i][1],xor(faces[i][2],flag)))
        for (e,s) in senses[i]
            haskey(owner,e) || (owner[e]=xor(s,flag))
            for j in edge_faces[e]
                placed[j] || _occ_heap_push!(candidates,j)
            end
        end
    end
    return uses
end

# Whether every edge between two faces of a shell runs once each way.
function _model_occ_shell_oriented(kernel,uses)
    runs=Dict{UInt64,NTuple{2,Int}}()   # edge => uses along it and against it
    for (face,reversed) in uses,(edge,sense) in _model_occ_face_edge_senses(kernel,face)
        along,against=get(runs,edge,(0,0))
        runs[edge]=xor(sense,reversed) ? (along,against+1) : (along+1,against)
    end
    return all(run->sum(run)!=2 || run==(1,1),values(runs))
end

# Point on a stored edge record — used to probe the traversal direction of
# closed-edge candidates whose endpoints coincide. `nothing` for records
# with no parametric evaluator (they weld only by identical records).
function _model_occ_sew_edge_point(g,t)
    g.occ===:line && return _occ_line_point(g,t)
    g.occ===:circle && return _occ_circle_point(g,t)
    g.occ===:ellipse && return _occ_ellipse_point(g,t)
    return nothing
end

# `BRepBuilderAPI_Sewing` — weld the member faces' boundary graph:
# vertices coincide within `Precision::Confusion`; edges weld when their
# endpoint vertex groups match (either order) and their stored curves are
# the same locus — lines by endpoints, circle arcs by frame/radius/span/
# midpoint, and anything else only by identical records (so a welded
# member never needs a parameter flip the record kinds cannot express).
function _model_occ_sew_edge_coincident(g1,g2,tol)
    g1.occ===g2.occ || return false
    if g1.occ===:line
        return true
    elseif g1.occ===:circle
        _model_occ_vertices_coincide(g1.center,g2.center) || return false
        abs(g1.r-g2.r)<=tol*g1.r || return false
        abs(_dot3(g1.n,g2.n))>1.0-1e-12 || return false
        abs((g1.t1-g1.t0)-(g2.t1-g2.t0))<=tol*max(1.0,g1.t1-g1.t0) ||
            return false
        m1=_occ_circle_point(g1,0.5(g1.t0+g1.t1))
        m2=_occ_circle_point(g2,0.5(g2.t0+g2.t1))
        return _model_occ_vertices_coincide(m1,m2)
    elseif g1.occ===:degenerate
        return true                     # single-point locus
    end
    # Identical records parametrize the same locus with the same
    # parameters — they never need a direction flip.
    return _model_occ_geometry_equal(g1,g2)
end

# A stored pcurve record can be reparametrized onto a welded edge's
# parameter map only through `_brep_pc_reparam`, which supports `lin2d`,
# `circ2d`, and `neg2d` wrappers of those. Anything else refuses the weld.
_occ_sew_pc_reparamable(pc)=
    pc===nothing ? true : hasproperty(pc,:neg2d) ?
        _occ_sew_pc_reparamable(pc.neg2d[1]) :
        (hasproperty(pc,:lin2d) || hasproperty(pc,:circ2d))

# Reparametrize a stored pcurve by the member→weld map `s = α·t + β`
# (`α=-1` for direction-flipped members); `_brep_pc_reparam` returns the
# inner record plus the handedness flag the `neg2d` wrapper restores.
function _model_occ_sew_shift_pc(pc,α,β,tol,caller)
    pc===nothing && return nothing
    pc2,neg=_brep_pc_reparam(pc,α,β,tol,caller)
    return neg ? (neg2d=(pc2,),) : pc2
end

# `BRepBuilderAPI_Sewing` + recursive `bind`: emit a fresh, welded
# boundary graph — one vertex per coincidence group, one edge per
# coincident-edge group, a new wire and a new face copy per member —
# bound under fresh tags in upstream's face→wires→edges→vertices
# exploration order, then the shell itself under `allocated`.
function _model_occ_sew_surface_loop!(m::GeoModel,face_ids,allocated,caller)
    kernel=m.occ_kernel; shapes=kernel.shapes; tol=_OCC_CONFUSION
    # Per-member wire use lists, in member order.
    member_wires=[Vector{Tuple{UInt64,Bool}}[
        collect(shapes[wid].geometry.uses) for wid in shapes[fid].children]
        for fid in face_ids]
    # Vertex weld groups over every boundary endpoint.
    vparent=Dict{UInt64,UInt64}()
    function vfind(v)
        r=get(vparent,v,v)
        while haskey(vparent,r); r=vparent[r]; end
        while r!=v; nxt=get(vparent,v,v); vparent[v]=r; v=nxt; end
        return r
    end
    vertices=UInt64[]
    for wires in member_wires, uses in wires, (eid,_) in uses
        a,b=shapes[eid].children
        for v in (a,b)
            vfind(v); v in vertices || push!(vertices,v)
        end
    end
    for i in eachindex(vertices), j in 1:i-1
        a,b=vertices[i],vertices[j]
        vfind(a)==vfind(b) && continue
        _model_occ_vertices_coincide(shapes[a].geometry.point,
            shapes[b].geometry.point) || continue
        vparent[vfind(a)]=vfind(b)
    end
    # Faces that reference each boundary edge (for the flip support gate).
    edge_faces=Dict{UInt64,Vector{Int}}()
    for (fi,wires) in enumerate(member_wires), uses in wires, (eid,_) in uses
        push!(get!(edge_faces,eid,Int[]),fi)
    end
    # Edge weld: greedy groups in first-use (upstream exploration) order.
    # `erep[eid]` is the group's canonical member; `eflip[eid]` records
    # whether the member is stored opposite the canonical direction.
    erep=Dict{UInt64,UInt64}(); eflip=Dict{UInt64,Bool}()
    reps=UInt64[]; emembers=Dict{UInt64,Vector{UInt64}}()
    for wires in member_wires, uses in wires, (eid,_) in uses
        haskey(erep,eid) && continue
        a,b=shapes[eid].children
        ga,gb=vfind(a),vfind(b)
        ga>gb && ((ga,gb)=(gb,ga))
        g=shapes[eid].geometry.geometry
        match=UInt64(0); flip=false
        for r in reps
            ra,rb=shapes[r].children
            rga,rgb=vfind(ra),vfind(rb)
            rga>rgb && ((rga,rgb)=(rgb,rga))
            (rga,rgb)==(ga,gb) || continue
            rg=shapes[r].geometry.geometry
            _model_occ_sew_edge_coincident(g,rg,tol) || continue
            flipped=false
            if ga==gb && g.occ!==:degenerate &&
                    hasproperty(g,:t0) && hasproperty(rg,:t0)
                # Closed edge — both ends weld to one vertex group, so the
                # traversal direction is invisible to endpoints: probe the
                # quarter point against the rep's forward/reversed quarter.
                # Neither coincidence means the curves only share a chord.
                qm=_model_occ_sew_edge_point(g,g.t0+0.25(g.t1-g.t0))
                if qm!==nothing
                    qs=rg.t1-rg.t0
                    qf=_model_occ_sew_edge_point(rg,rg.t0+0.25qs)
                    qr=_model_occ_sew_edge_point(rg,rg.t1-0.25qs)
                    if _model_occ_vertices_coincide(qm,qf)
                        flipped=false
                    elseif qf!==nothing && qr!==nothing &&
                            _model_occ_vertices_coincide(qm,qr)
                        flipped=true
                    else
                        continue
                    end
                end
            else
                flipped=_model_occ_vertices_coincide(shapes[a].geometry.point,
                    shapes[rb].geometry.point) &&
                    !_model_occ_vertices_coincide(shapes[a].geometry.point,
                        shapes[ra].geometry.point)
            end
            if flipped
                g.occ in (:line,:circle,:ellipse) || continue
            end
            # A member joins the weld only when every owner face's stored
            # pcurve entry survives the member→rep parameter map (α=-1 for
            # flipped members, a nonzero shift for off-phase aligned ones —
            # both run through `_brep_pc_reparam`, which supports only
            # `lin2d`/`circ2d`/`neg2d`). Otherwise the member keeps its own
            # copy rather than corrupting a trace it cannot express.
            needs_map=flipped ||
                (hasproperty(g,:t0) && hasproperty(rg,:t0) &&
                 g.t0!=rg.t0)
            if needs_map
                all(edge_faces[eid]) do fi
                    geo=shapes[face_ids[fi]].geometry.geometry
                    hasproperty(geo,:pcurves) || return true
                    ent=get(geo.pcurves,
                        _model_occ_shape_tag(kernel,eid,caller),nothing)
                    ent===nothing && return true
                    _occ_sew_pc_reparamable(get(ent,:fwd,nothing)) &&
                        _occ_sew_pc_reparamable(get(ent,:rev,nothing))
                end || continue
            end
            match=r; flip=flipped; break
        end
        erep[eid]=match==0 ? eid : match
        eflip[eid]=match==0 ? false : flip
        r=erep[eid]
        members=get!(emembers,r,UInt64[])
        eid in members || push!(members,eid)
        match==0 && push!(reps,eid)
    end
    # What the sewing changes (Gmsh 4.15.2 keeps the tags of the rest): a
    # vertex group with several members or on a welded edge becomes a new
    # vertex; a welded edge, or one ending at a new vertex, a new edge; a
    # face with a new edge a new face (two rectangles sewn along a common
    # side: new points 9-10, curves 9-13, faces 3-4, the far sides keep
    # theirs; faces that already share their edges come back unchanged).
    vmembers=Dict{UInt64,Vector{UInt64}}()
    for v in vertices
        push!(get!(vmembers,vfind(v),UInt64[]),v)
    end
    welded(r)=length(emembers[r])>1
    vchanged=Dict{UInt64,Bool}(g=>length(ms)>1 for (g,ms) in vmembers)
    for r in reps
        welded(r) || continue
        for c in shapes[r].children
            vchanged[vfind(c)]=true
        end
    end
    echanged=Dict{UInt64,Bool}(r=>welded(r) ||
        any(c->vchanged[vfind(c)],shapes[r].children) for r in reps)
    fchanged=[any(echanged[erep[e]] for uses in member_wires[fi] for (e,_) in uses)
              for fi in eachindex(face_ids)]
    nfaces=length(face_ids)
    nwires=sum(length,member_wires)
    count=nfaces+nwires+length(reps)+length(vmembers)+1
    kernel.maxima[5]<=typemax(Int32)-nfaces || throw(ArgumentError(
        "$caller: OCC surface tag allocation exceeds Int32"))
    kernel.maxima[2]<=typemax(Int32)-nwires || throw(ArgumentError(
        "$caller: OCC wire tag allocation exceeds Int32"))
    kernel.maxima[4]<=typemax(Int32)-length(reps) || throw(ArgumentError(
        "$caller: OCC curve tag allocation exceeds Int32"))
    kernel.maxima[3]<=typemax(Int32)-length(vmembers) || throw(ArgumentError(
        "$caller: OCC vertex tag allocation exceeds Int32"))
    ids=_model_occ_reserve_shapes(kernel,count,caller)
    cursor=Ref(0)
    take!()=(cursor[]+=1; ids[cursor[]])
    # group → (id, tag): new shapes, or the kept member and its own tag
    vnew=Dict{UInt64,Tuple{UInt64,Int}}()
    enew=Dict{UInt64,Tuple{UInt64,Int}}()
    for (g,ms) in vmembers
        vchanged[g] || (vnew[g]=(only(ms),_model_occ_shape_tag(kernel,only(ms),caller)))
    end
    for r in reps
        echanged[r] || (enew[r]=(r,_model_occ_shape_tag(kernel,r,caller)))
    end
    epos=Dict{UInt64,Int}()                 # new edge group rep → pending index
    pending=Tuple{Int,Int,UInt64,_ModelOCCShape}[]
    # Per-face plan entries: (member index, face tag, new face id,
    # [(wire tag, new wire id) per wire]) for the faces the sewing rebuilds.
    plans=Tuple{Int,Int,UInt64,Vector{Tuple{Int,UInt64}}}[]
    new_face_ids=UInt64[]
    c0=kernel.maxima[3]; c1=kernel.maxima[4]
    cw=kernel.maxima[2]; cf=kernel.maxima[5]
    for (fi,fid) in enumerate(face_ids)
        if !fchanged[fi]
            push!(new_face_ids,fid)
            continue
        end
        cf+=1
        fid_new=take!(); push!(new_face_ids,fid_new)
        wplan=Tuple{Int,UInt64}[]
        for _ in member_wires[fi]
            cw+=1; push!(wplan,(cw,take!()))
        end
        # New edges in the face's explorer order, each binding its new
        # endpoint vertices in the edge's own order (upstream `bind(edge)`).
        for eid in _occ_xp_edges(kernel,fid)
            haskey(erep,eid) || continue
            r=erep[eid]
            haskey(enew,r) && continue
            c1+=1
            enew[r]=(take!(),c1)
            cids=UInt64[]
            for cv in _occ_xp_vertices(kernel,r)
                g=vfind(cv)
                if !haskey(vnew,g)
                    c0+=1
                    vg=shapes[g].geometry
                    vnew[g]=(take!(),c0)
                    push!(pending,(0,c0,vnew[g][1],_ModelOCCShape(0,
                        (point=vg.point,mesh_size=0.0),UInt64[])))
                end
            end
            for cv in shapes[r].children
                push!(cids,vnew[vfind(cv)][1])
            end
            push!(pending,(1,c1,enew[r][1],_ModelOCCShape(1,
                (kind=shapes[r].geometry.kind,
                 geometry=shapes[r].geometry.geometry),cids)))
            epos[r]=length(pending)
        end
        push!(plans,(fi,cf,fid_new,wplan))
    end
    # Wire copies with welded uses, then face copies whose pcurve dicts
    # re-key onto the welded edge tags under the member's parameter map
    # (shift for aligned members, reversal for flipped ones).
    new_geos=Dict{Int,Any}()
    new_uses=Dict{Int,Vector{Tuple{UInt64,Bool}}}()
    for (fi,ftag,fid_new,wplan) in plans
        new_wire_ids=UInt64[]
        for (wi,(wtag,wid)) in enumerate(wplan)
            uses=member_wires[fi][wi]
            nuses=Tuple{UInt64,Bool}[(enew[erep[e]][1],xor(rev,eflip[e]))
                                     for (e,rev) in uses]
            append!(get!(new_uses,fi,Tuple{UInt64,Bool}[]),nuses)
            push!(pending,(-1,wtag,wid,_ModelOCCShape(-1,(uses=nuses,),
                UInt64[first(u) for u in nuses])))
            push!(new_wire_ids,wid)
        end
        fg=shapes[face_ids[fi]].geometry
        geo=fg.geometry
        if hasproperty(geo,:pcurves)
            pcnew=Dict{Int,NamedTuple}()
            for uses in member_wires[fi], (eid,_) in uses
                r=erep[eid]
                key=enew[r][2]
                haskey(pcnew,key) && continue
                old_tag=_model_occ_shape_tag(kernel,eid,caller)
                ent=get(geo.pcurves,old_tag,nothing)
                ent===nothing && continue
                fwd=get(ent,:fwd,nothing); rev=get(ent,:rev,nothing)
                mg=shapes[eid].geometry.geometry
                rg=shapes[r].geometry.geometry
                if eflip[eid]
                    β=mg.t0+rg.t1
                    # The welded edge walks opposite the member: a FORWARD
                    # use of the weld is the member's reversed occurrence,
                    # so the stored fwd/rev trace columns swap (a member
                    # with only `fwd` keeps `rev=nothing` on the weld —
                    # the lookup falls back to the shared column either
                    # way).
                    fsrc=rev===nothing ? fwd : rev
                    ent=(fwd=_model_occ_sew_shift_pc(fsrc,-1.0,β,tol,caller),
                         rev=rev===nothing ? nothing :
                             _model_occ_sew_shift_pc(fwd,-1.0,β,tol,caller))
                elseif hasproperty(mg,:t0) && hasproperty(rg,:t0)
                    δ=mg.t0-rg.t0
                    δ==0.0 || (ent=(fwd=_model_occ_sew_shift_pc(
                                         fwd,1.0,δ,tol,caller),
                                    rev=_model_occ_sew_shift_pc(
                                         rev,1.0,δ,tol,caller)))
                end
                pcnew[key]=ent
            end
            geo=merge(geo,(pcurves=pcnew,))
        end
        new_geos[fi]=geo
        push!(pending,(2,ftag,fid_new,
            _ModelOCCShape(2,(kind=fg.kind,geometry=geo),new_wire_ids)))
    end
    # Edges whose records embed a face (degenerate apex/pole edges, surface
    # isos) rebind `face` to a sewn owner geometry so their pcurve lookups
    # resolve under the welded tags — owners with a pcurve entry for the
    # member are preferred so the degenerate trace stays available.
    for (r,idx) in epos
        d,t,i,s=pending[idx]
        g=s.geometry.geometry
        hasproperty(g,:face) || continue
        owner=typemax(Int)
        for e in emembers[r], fi in edge_faces[e]
            haskey(new_geos,fi) || continue
            fg=shapes[face_ids[fi]].geometry.geometry
            hasproperty(fg,:pcurves) || continue
            haskey(fg.pcurves,_model_occ_shape_tag(kernel,e,caller)) ||
                continue
            fi<owner && (owner=fi)
        end
        owner==typemax(Int) && (owner=minimum(
            (fi for e in emembers[r] for fi in edge_faces[e]
             if haskey(new_geos,fi));init=typemax(Int)))
        owner==typemax(Int) && continue
        pending[idx]=(d,t,i,_ModelOCCShape(1,
            (kind=s.geometry.kind,geometry=merge(g,(face=new_geos[owner],))),
            s.children))
    end
    # `BRepBuilderAPI_Sewing` orients the shell's faces consistently from
    # the first one: a face is used reversed when it walks a welded edge the
    # same way as its neighbour (shell_sewing.geo: [3, -4], an inside-out
    # shell of volume -5.236 in Gmsh 4.15.2).
    face_uses(fi)=haskey(new_uses,fi) ? new_uses[fi] :
        Tuple{UInt64,Bool}[(enew[erep[e]][1],xor(rev,eflip[e]))
                           for uses in member_wires[fi] for (e,rev) in uses]
    flag=Dict{Int,Bool}(1=>false)
    queue=[1]
    while !isempty(queue)
        fa=popfirst!(queue)
        ua=Dict{UInt64,Bool}()
        for (e,r) in face_uses(fa); ua[e]=r; end
        for fb in eachindex(face_ids)
            haskey(flag,fb) && continue
            for (e,r) in face_uses(fb)
                haskey(ua,e) || continue
                da=xor(ua[e],flag[fa])
                flag[fb]=xor(!da,r)
                push!(queue,fb)
                break
            end
        end
    end
    sid=take!()
    suse=Tuple{UInt64,Bool}[(f,get(flag,fi,false))
                            for (fi,f) in enumerate(new_face_ids)]
    push!(pending,(-2,allocated,sid,
        _ModelOCCShape(-2,(uses=suse,),new_face_ids)))
    for (d,t,i,s) in pending
        _model_occ_bind_shape!(kernel,d,t,i,s)
    end
    kernel.next_shape=ids[end]+UInt64(1)
    return allocated
end

# Reuse of a detached shell after removing some of its faces. The OCC
# geometry graph still has the original subshapes. Restore only missing
# public bindings, keeping all surviving neighbours at their current tags.
function _model_occ_restore_shells!(kernel,shells,caller)
    all(haskey(kernel.shape_tags,id) for s in shells for id in kernel.shapes[s].children) && return
    # Check every allocation before restoring the first face. A second shell
    # or a shared boundary can otherwise leave a partially rebound graph.
    maxima=copy(kernel.maxima)
    for id in _model_occ_closure(kernel,shells)
        haskey(kernel.shape_tags,id) && continue
        slot=kernel.shapes[id].dimension+3
        (maxima[slot]+=1)<=typemax(Int32) || throw(ArgumentError(
            "$caller: OCC entity tag allocation exceeds Int32"))
    end
    for shell in shells
        rank=_model_occ_walk_rank(kernel,shell)
        affected=Dict{UInt64,_ModelOCCShape}()
        edge_tags=Dict{Int,Int}()
        point_tags=Dict{Int,Int}()
        for id in sort!(_model_occ_closure(kernel,[shell]);by=id->get(rank,id,typemax(Int)))
            shape=kernel.shapes[id]
            d=shape.dimension
            if !haskey(kernel.shape_tags,id)
                tag=_model_occ_next_tag(kernel,d,-1,caller)
                _model_occ_bind_shape!(kernel,d,tag,id,shape)
                affected[id]=shape
            end
            if haskey(kernel.former_tags,id)
                (d==0 ? point_tags : edge_tags)[kernel.former_tags[id]]=
                    _model_occ_shape_tag(kernel,id,caller)
            end
        end
        isempty(edge_tags) && isempty(point_tags) && continue
        _model_occ_rekey_pcurves!(kernel,affected,edge_tags;tagmap0=point_tags)
    end
    filter!(pair->!haskey(kernel.shape_tags,first(pair)),kernel.former_tags)
    return nothing
end

function _model_occ_add_volume!(m::GeoModel,shell_tags;tag=-1,autofix=true)
    caller="OCC.add_volume"
    kernel=m.occ_kernel
    allocated=_model_occ_next_tag(kernel,3,
        _model_occ_requested_tag(tag,caller),caller)
    haskey(kernel.bindings,(3,allocated)) && throw(ArgumentError(
        "$caller: OCC Volume[$allocated] already exists"))
    shell_ids=UInt64[]
    for raw in shell_tags
        current=_model_occ_requested_tag(raw,caller)
        id=get(kernel.bindings,(-2,current),nothing)
        id===nothing && throw(ArgumentError(
            "$caller: unknown OCC Surface Loop[$current]"))
        push!(shell_ids,id)
    end
    id=only(_model_occ_reserve_shapes(kernel,1,caller))
    _model_occ_restore_shells!(kernel,shell_ids,caller)
    if autofix
        for sid in _model_occ_fix_solid_orientation!(kernel,shell_ids)
            # a surface loop published before keeps its GModel loop's tag
            # with the turned signs
            loop=get(kernel.shell_loops,sid,nothing)
            (loop===nothing || !haskey(m.surface_loops,loop)) && continue
            m.surface_loops[loop]=Int[(r ? -1 : 1)*_model_occ_shape_tag(kernel,f,caller)
                                      for (f,r) in kernel.shapes[sid].geometry.uses]
        end
    end
    _model_occ_bind_shape!(kernel,3,allocated,id,
        _ModelOCCShape(3,(kind=:solid,),shell_ids))
    kernel.next_shape=id+UInt64(1)
    return allocated
end

# `ShapeFix_Solid` ("make sure the volume is finite"): the first shell
# bounds the solid from outside, the others are cavities — a shell whose
# signed volume says otherwise is used the other way round. Returns the turned
# shells.
function _model_occ_fix_solid_orientation!(kernel,shell_ids)
    turned=UInt64[]
    for (k,sid) in enumerate(shell_ids)
        shell=kernel.shapes[sid]
        V=first(_model_occ_shell_uses_measure(kernel,shell.geometry.uses;
                                              want_centroid=false))
        (k==1 ? V<-_OCC_EPS_DIM : V>_OCC_EPS_DIM) || continue
        kernel.shapes[sid]=_ModelOCCShape(-2,merge(shell.geometry,
            (uses=Tuple{UInt64,Bool}[(f,!r) for (f,r) in shell.geometry.uses],)),
            shell.children)
        push!(turned,sid)
    end
    return turned
end

function _model_occ_add_box!(m::GeoModel,x,y,z,dx,dy,dz;tag=-1)
    caller="OCC.add_box"
    kernel=m.occ_kernel
    allocated=_model_occ_next_tag(kernel,3,
        _model_occ_requested_tag(tag,caller),caller)
    haskey(kernel.bindings,(3,allocated)) && throw(ArgumentError(
        "$caller: OCC Volume[$allocated] already exists"))
    corner=(_finite_scalar(x,caller,"x"),_finite_scalar(y,caller,"y"),
            _finite_scalar(z,caller,"z"))
    ext=(_finite_scalar(dx,caller,"dx"),_finite_scalar(dy,caller,"dy"),
         _finite_scalar(dz,caller,"dz"))
    any(==(0.0),ext) && throw(ArgumentError("$caller: Degenerate box"))
    # BRepPrimAPI_MakeBox(P1,P2): the box between opposite corners —
    # negative extents simply place P2 below P1 on that axis.
    lo=ntuple(i->min(corner[i],corner[i]+ext[i]),3)
    hi=ntuple(i->max(corner[i],corner[i]+ext[i]),3)
    # OpenCASCADE's wedge builder refuses spans up to `Precision::Confusion`
    # (Gmsh 4.15.2: a box with 1e-7 edges is an error, 1.5e-7 is a box), as
    # `add_box!` does for the GEO Box
    all(i->hi[i]-lo[i]>_OCC_CONFUSION,1:3) ||
        throw(ArgumentError("$caller: Degenerate box"))
    # The entity layout is OpenCASCADE's `BRepPrimAPI_MakeBox`, as Gmsh
    # 4.15.2 numbers it — scripts address a box's faces and edges by tag:
    # points run x outermost, z innermost with zmax first; curves 1–4 lie on
    # x=xmin, 5–8 on x=xmax, 9–12 run along x; surfaces are xmin, xmax, ymin,
    # ymax, zmin, zmax. Every face's natural normal is the positive axis, so
    # the three minimum faces are used reversed in the shell, and each wire
    # lists its edges in OCC's order. The records are the ones `add_box!`
    # stores for the GEO `Box`, so both boxes mesh alike.
    v=((lo[1],lo[2],hi[3]),(lo[1],lo[2],lo[3]),(lo[1],hi[2],hi[3]),
       (lo[1],hi[2],lo[3]),(hi[1],lo[2],hi[3]),(hi[1],lo[2],lo[3]),
       (hi[1],hi[2],hi[3]),(hi[1],hi[2],lo[3]))
    ep=((2,1),(1,3),(4,3),(2,4),(6,5),(5,7),(8,7),(6,8),
        (2,6),(1,5),(4,8),(3,7))
    # -k walks edge k against its stored direction. Each wire is
    # OpenCASCADE's (Gmsh 4.15.2 `getBoundary(combined=false)`: -1,4,3,-2
    # for the first face), the same records `add_box!` stores for the GEO
    # Box, so both boxes mesh alike and as Gmsh does.
    face_loops=((-1,4,3,-2),(-5,8,7,-6),(-9,1,10,-5),
                (-11,3,12,-7),(-4,9,8,-11),(-2,10,6,-12))
    span=ntuple(i->hi[i]-lo[i],3)
    count=8+12+6+6+1+1
    kernel.maxima[3]<=typemax(Int32)-8 || throw(ArgumentError(
        "$caller: OCC vertex tag allocation exceeds Int32"))
    kernel.maxima[4]<=typemax(Int32)-12 || throw(ArgumentError(
        "$caller: OCC curve tag allocation exceeds Int32"))
    kernel.maxima[2]<=typemax(Int32)-6 || throw(ArgumentError(
        "$caller: OCC wire tag allocation exceeds Int32"))
    kernel.maxima[5]<=typemax(Int32)-6 || throw(ArgumentError(
        "$caller: OCC surface tag allocation exceeds Int32"))
    kernel.maxima[1]<=typemax(Int32)-1 || throw(ArgumentError(
        "$caller: OCC surface loop tag allocation exceeds Int32"))
    ids=_model_occ_reserve_shapes(kernel,count,caller)
    pending=Tuple{Int,Int,UInt64,_ModelOCCShape}[]
    vertex_ids=ids[1:8]
    for i in 1:8
        push!(pending,(0,kernel.maxima[3]+i,vertex_ids[i],
            _ModelOCCShape(0,(point=v[i],mesh_size=0.0),UInt64[])))
    end
    edge_ids=ids[9:20]
    edge_records=NamedTuple[]
    for i in 1:12
        a,b=ep[i]
        pa,pb=v[a],v[b]
        diff=_arc_sub(pb,pa)
        geometry=(occ=:line,origin=pa,dir=_occ_dir(diff),
                  t0=0.0,t1=_occ_modulus(diff),primitive=:box)
        push!(edge_records,geometry)
        push!(pending,(1,kernel.maxima[4]+i,edge_ids[i],
            _ModelOCCShape(1,(kind=:line,geometry=geometry),
                           UInt64[vertex_ids[a],vertex_ids[b]])))
    end
    wire_ids=ids[21:26]
    face_ids=ids[27:32]
    for (index,loop) in enumerate(face_loops)
        uses=Tuple{UInt64,Bool}[(edge_ids[abs(k)],k<0) for k in loop]
        push!(pending,(-1,kernel.maxima[2]+index,wire_ids[index],
            _ModelOCCShape(-1,(uses=uses,),UInt64[u[1] for u in uses])))
    end
    for (index,loop) in enumerate(face_loops)
        # `_model_box_plane_geometry`'s frames: OCC's own for a box face
        axis=(index+1)÷2
        reversed=isodd(index)
        location=ntuple(i->lo[i]+(i==axis && !reversed ? span[i] : 0.0),3)
        normal=ntuple(i->i==axis ? 1.0 : 0.0,3)
        X=axis==3 ? (1.0,0.0,0.0) : (0.0,0.0,1.0)
        Y=axis==1 ? (0.0,-1.0,0.0) : axis==2 ? (1.0,0.0,0.0) : (0.0,1.0,0.0)
        lower=axis==1 ? [0.0,-span[2]] : [0.0,0.0]
        upper=axis==1 ? [span[3],0.0] : axis==2 ?
            [span[3],span[1]] : [span[1],span[2]]
        pcurves=Dict{Int,NamedTuple}()
        for k in loop
            pcurves[kernel.maxima[4]+abs(k)]=(fwd=_model_occ_plane_pcurve(
                edge_records[abs(k)],location,X,Y),rev=nothing)
        end
        geometry=(occ=:plane,center=location,axis=normal,X=X,Y=Y,
                  reversed=reversed,pcurves=pcurves,uvb=(lower,upper),
                  primitive=:box)
        push!(pending,(2,kernel.maxima[5]+index,face_ids[index],
            _ModelOCCShape(2,(kind=:plane,geometry=geometry),
                           UInt64[wire_ids[index]])))
    end
    shell_id=ids[33]
    uses=Tuple{UInt64,Bool}[(face_ids[i],isodd(i)) for i in 1:6]
    push!(pending,(-2,kernel.maxima[1]+1,shell_id,
        _ModelOCCShape(-2,(uses=uses,),face_ids)))
    solid_id=ids[34]
    push!(pending,(3,allocated,solid_id,
        _ModelOCCShape(3,(kind=:solid,),UInt64[shell_id])))
    for (dimension,tag,id,shape) in pending
        _model_occ_bind_shape!(kernel,dimension,tag,id,shape)
    end
    foreach(id->_occ_explorer_wedge!(kernel,id),edge_ids)
    foreach(id->_occ_explorer_wedge!(kernel,id),face_ids)
    kernel.next_shape=solid_id+UInt64(1)
    return allocated
end

# `BRepPrimAPI_MakeWedge`'s entity layout as Gmsh 4.15.2 numbers it: a box's
# (see `_model_occ_add_box!`) whose xmax edge at ymax sits at `ltx`. With
# `ltx == 0` that edge collapses onto the xmin one: points 7 and 8 fall on 3
# and 4, the ymax face disappears and the later curve and surface tags close
# up (9 curves, 5 surfaces; the shell is [-1, 2, -3, -4, 5]).
function _model_occ_add_wedge_layout!(kernel,allocated,world,ex,ey,ez,lt,
                                      caller)
    corners=((0.0,0.0,ez),(0.0,0.0,0.0),(0.0,ey,ez),(0.0,ey,0.0),
             (ex,0.0,ez),(ex,0.0,0.0),(lt,ey,ez),(lt,ey,0.0))
    box_edges=((2,1),(1,3),(4,3),(2,4),(6,5),(5,7),(8,7),(6,8),
               (2,6),(1,5),(4,8),(3,7))
    box_loops=((-1,4,3,-2),(-5,8,7,-6),(-9,1,10,-5),
               (-11,3,12,-7),(-4,9,8,-11),(-2,10,6,-12))
    vmap=collect(1:8)
    lt==0.0 && (vmap[7]=3;vmap[8]=4)
    nverts=lt==0.0 ? 6 : 8
    edges=NTuple{2,Int}[];emap=zeros(Int,12)
    for (i,(a,b)) in enumerate(box_edges)
        ends=(vmap[a],vmap[b])
        ends[1]==ends[2] && continue
        j=findfirst(==(ends),edges)
        j===nothing && (push!(edges,ends);j=length(edges))
        emap[i]=j
    end
    loops=Vector{Int}[];revs=Bool[];forig=Int[]
    for (f,loop) in enumerate(box_loops)
        mapped=Int[sign(k)*emap[abs(k)] for k in loop if emap[abs(k)]!=0]
        length(mapped)>=3 || continue
        push!(loops,mapped);push!(revs,isodd(f));push!(forig,f)
    end
    nedges=length(edges);nfaces=length(loops)
    for (index,count) in ((3,nverts),(4,nedges),(2,nfaces),(5,nfaces),(1,1))
        kernel.maxima[index]<=typemax(Int32)-count || throw(ArgumentError(
            "$caller: OCC entity tag allocation exceeds Int32"))
    end
    ids=_model_occ_reserve_shapes(kernel,nverts+nedges+2nfaces+2,caller)
    vertex_ids=ids[1:nverts]
    edge_ids=ids[nverts+1:nverts+nedges]
    wire_ids=ids[nverts+nedges+1:nverts+nedges+nfaces]
    face_ids=ids[nverts+nedges+nfaces+1:nverts+nedges+2nfaces]
    shell_id=ids[end-1];solid_id=ids[end]
    pending=Tuple{Int,Int,UInt64,_ModelOCCShape}[]
    points=NTuple{3,Float64}[world(corners[i]...) for i in 1:nverts]
    for i in 1:nverts
        push!(pending,(0,kernel.maxima[3]+i,vertex_ids[i],
            _ModelOCCShape(0,(point=points[i],mesh_size=0.0),UInt64[])))
    end
    for (i,(a,b)) in enumerate(edges)
        diff=_arc_sub(points[b],points[a])
        dir=_occ_dir(diff)
        # `BRepPrim_GWedge` puts each vertex on its line at
        # `ElCLib::Parameter` — (P − Loc)·Dir, not the distance: the slanted
        # edge of a unit wedge ends at 1.414213562373095, one ulp short of
        # sqrt(2), and its nodes follow (Gmsh 4.15.2).
        push!(pending,(1,kernel.maxima[4]+i,edge_ids[i],
            _ModelOCCShape(1,(kind=:line,geometry=
                (occ=:line,origin=points[a],dir=dir,
                 t0=0.0,t1=diff[1]*dir[1]+diff[2]*dir[2]+diff[3]*dir[3])),
                UInt64[vertex_ids[a],vertex_ids[b]])))
    end
    shape_index=Dict{UInt64,_ModelOCCShape}()
    for (_,_,id,shape) in pending
        shape_index[id]=shape
    end
    edge_tag_of=Dict{UInt64,Int}(edge_ids[i]=>kernel.maxima[4]+i
                                 for i in 1:nedges)
    shape_of=id->shape_index[id]
    tag_of=id->edge_tag_of[id]
    for (index,loop) in enumerate(loops)
        uses=Tuple{UInt64,Bool}[(edge_ids[abs(e)],e<0) for e in loop]
        push!(pending,(-1,kernel.maxima[2]+index,wire_ids[index],
            _ModelOCCShape(-1,(uses=uses,),UInt64[u[1] for u in uses])))
        # the wire's winding normal is the face's natural normal; the
        # minimum faces are the ones the shell uses reversed
        geometry=_model_occ_plane_face_geometry(shape_of,tag_of,[uses],caller)
        # The faces the wedge shares with its box keep the box's frames
        # (Gmsh 4.15.2: the ymax face of primitives.geo's second wedge has
        # its origin at the (0, dy, 0) corner, u along z, v along x); the
        # slanted face keeps the fitted directions with its origin at the
        # (dx, 0, 0) corner (Gmsh 4.15.2 getValue(2, s, [0, 0])).
        f=forig[index]; axis=(f+1)÷2
        if f==2 && lt!=ex
            geometry=_occ_plane_reframe(geometry,shape_of,tag_of,[uses],
                world(ex,0.0,0.0),geometry.X,geometry.Y)
        else
            o=world(0.0,0.0,0.0)
            loc_local=ntuple(i->i==axis && iseven(f) ? (ex,ey,ez)[i] : 0.0,3)
            Xl=axis==3 ? (1.0,0.0,0.0) : (0.0,0.0,1.0)
            Yl=axis==1 ? (0.0,-1.0,0.0) : axis==2 ? (1.0,0.0,0.0) :
                (0.0,1.0,0.0)
            geometry=_occ_plane_reframe(geometry,shape_of,tag_of,[uses],
                world(loc_local...),_arc_sub(world(Xl...),o),
                _arc_sub(world(Yl...),o))
        end
        # like the box's, the faces the shell uses reversed look outward
        geometry=merge(geometry,(reversed=revs[index],))
        push!(pending,(2,kernel.maxima[5]+index,face_ids[index],
            _ModelOCCShape(2,(kind=:plane,geometry=geometry),
                           UInt64[wire_ids[index]])))
    end
    uses=Tuple{UInt64,Bool}[(face_ids[i],revs[i]) for i in 1:nfaces]
    push!(pending,(-2,kernel.maxima[1]+1,shell_id,
        _ModelOCCShape(-2,(uses=uses,),face_ids)))
    push!(pending,(3,allocated,solid_id,
        _ModelOCCShape(3,(kind=:solid,),UInt64[shell_id])))
    for (dimension,tag,id,shape) in pending
        _model_occ_bind_shape!(kernel,dimension,tag,id,shape)
    end
    foreach(id->_occ_explorer_wedge!(kernel,id),edge_ids)
    foreach(id->_occ_explorer_wedge!(kernel,id),face_ids)
    kernel.next_shape=solid_id+UInt64(1)
    return allocated
end

function _model_occ_add_wedge!(m::GeoModel,x,y,z,dx,dy,dz;
                               tag=-1,ltx=0.0,zAxis=Float64[])
    caller="OCC.add_wedge"
    kernel=m.occ_kernel
    allocated=_model_occ_next_tag(kernel,3,
        _model_occ_requested_tag(tag,caller),caller)
    haskey(kernel.bindings,(3,allocated)) && throw(ArgumentError(
        "$caller: OCC Volume[$allocated] already exists"))
    corner=_finite3(x,y,z,caller)
    ex=_finite_scalar(dx,caller,"dx")
    ey=_finite_scalar(dy,caller,"dy")
    ez=_finite_scalar(dz,caller,"dz")
    lt=_finite_scalar(ltx,caller,"ltx")
    # BRepPrim_GWedge raises Standard_DomainError for a span up to
    # Precision::Confusion (Gmsh 4.15.2: 1e-7 fails, 1.5e-7 is a wedge), as
    # `add_box` does.
    (abs(ex)<=_OCC_CONFUSION || abs(ey)<=_OCC_CONFUSION ||
     abs(ez)<=_OCC_CONFUSION) && throw(ArgumentError(
        "$caller: Degenerate wedge"))
    # It also refuses a top extent below the ridge (ltx<0). The mirrored
    # extents this kernel accepts keep that rule: a top extent across the
    # x=0 edge from dx would cross the profile into a bow-tie.
    lt*ex<0.0 && throw(ArgumentError(
        "$caller: OpenCASCADE exception Standard_DomainError: ltx lies " *
        "across the x=0 edge from dx"))
    axis_dir=if isempty(zAxis)
        (0.0,0.0,1.0)
    else
        length(zAxis)==3 || throw(ArgumentError(
            "$caller: zAxis must be a 3-vector"))
        dir=_finite3(zAxis[1],zAxis[2],zAxis[3],caller)
        _occ_modulus(dir)>0 || throw(ArgumentError(
            "$caller: zAxis must have positive length"))
        _occ_dir(dir)
    end
    Xf,Yf=_occ_ax2_frame(axis_dir)
    world(lx,ly,lz)=_occ3_add(corner,_occ3_add(
        _occ3_scale(Xf,lx),_occ3_add(_occ3_scale(Yf,ly),
                                     _occ3_scale(axis_dir,lz))))
    # positive extents — the only ones `BRepPrimAPI_MakeWedge` accepts —
    # take OpenCASCADE's own entity layout
    if ex>0.0 && ey>0.0 && ez>0.0 && lt>=0.0
        return _model_occ_add_wedge_layout!(kernel,allocated,world,
                                            ex,ey,ez,lt,caller)
    end
    # Gmsh/OpenCASCADE `BRepPrimAPI_MakeWedge` profile in the local xy
    # plane, extruded along +z. `ltx==0` collapses the top edge into the
    # opposite vertex — a triangular prism.
    profile=lt==0.0 ? ((0.0,0.0),(ex,0.0),(0.0,ey)) :
                      ((0.0,0.0),(ex,0.0),(lt,ey),(0.0,ey))
    k=length(profile)
    shoelace=sum(profile[i][1]*profile[mod1(i+1,k)][2]-
                 profile[mod1(i+1,k)][1]*profile[i][2] for i in 1:k)
    # Side quads (a0→b0→b1→a1) and cap windings for the xy profile extruded
    # along +z: a CCW profile with positive dz reads outward on the forward
    # side loop, and cap0 must face -sign(dz)·Z.
    side_forward=sign(ez*shoelace)>0
    cap0_forward=sign(shoelace)!=sign(ez)
    nverts,nedges,nfaces=2k,3k,k+2
    kernel.maxima[3]<=typemax(Int32)-nverts || throw(ArgumentError(
        "$caller: OCC vertex tag allocation exceeds Int32"))
    kernel.maxima[4]<=typemax(Int32)-nedges || throw(ArgumentError(
        "$caller: OCC curve tag allocation exceeds Int32"))
    kernel.maxima[2]<=typemax(Int32)-nfaces || throw(ArgumentError(
        "$caller: OCC wire tag allocation exceeds Int32"))
    kernel.maxima[5]<=typemax(Int32)-nfaces || throw(ArgumentError(
        "$caller: OCC surface tag allocation exceeds Int32"))
    kernel.maxima[1]<=typemax(Int32)-1 || throw(ArgumentError(
        "$caller: OCC surface loop tag allocation exceeds Int32"))
    ids=_model_occ_reserve_shapes(kernel,nverts+nedges+2nfaces+2,caller)
    vertex_ids=ids[1:nverts]
    edge_ids=ids[nverts+1:nverts+nedges]
    wire_ids=ids[nverts+nedges+1:nverts+nedges+nfaces]
    face_ids=ids[nverts+nedges+nfaces+1:nverts+nedges+2nfaces]
    shell_id=ids[end-1]
    solid_id=ids[end]
    pending=Tuple{Int,Int,UInt64,_ModelOCCShape}[]
    for i in 1:k
        for (ring,lz) in ((0,0.0),(k,ez))
            px,py=profile[i]
            push!(pending,(0,kernel.maxima[3]+ring+i,vertex_ids[ring+i],
                _ModelOCCShape(0,(point=world(px,py,lz),mesh_size=0.0),
                               UInt64[])))
        end
    end
    for j in 1:k
        a,b=j,mod1(j+1,k)
        pa,pb=profile[a],profile[b]
        for (ring,lz) in ((0,0.0),(k,ez))
            w0=world(pa[1],pa[2],lz); w1=world(pb[1],pb[2],lz)
            diff=_arc_sub(w1,w0)
            push!(pending,(1,kernel.maxima[4]+ring+j,edge_ids[ring+j],
                _ModelOCCShape(1,(kind=:line,geometry=
                    (occ=:line,origin=w0,dir=_occ_dir(diff),
                     t0=0.0,t1=_occ_modulus(diff))),
                    UInt64[vertex_ids[ring+a],vertex_ids[ring+b]])))
        end
        w0=world(pa[1],pa[2],0.0); w1=world(pa[1],pa[2],ez)
        diff=_arc_sub(w1,w0)
        push!(pending,(1,kernel.maxima[4]+2k+j,edge_ids[2k+j],
            _ModelOCCShape(1,(kind=:line,geometry=
                (occ=:line,origin=w0,dir=_occ_dir(diff),
                 t0=0.0,t1=_occ_modulus(diff))),
                UInt64[vertex_ids[a],vertex_ids[k+a]])))
    end
    # Wire order lists, signed edge ids: k profile edges per ring, then k
    # extrusion edges; -k walks edge k against its stored direction.
    wires=Vector{Int}[]
    for j in 1:k
        a,b=j,mod1(j+1,k)
        push!(wires,side_forward ?
            [j,2k+b,-(k+j),-(2k+a)] : [2k+a,k+j,-(2k+b),-j])
    end
    order=collect(1:k)
    cap0=cap0_forward ? order : [-e for e in Iterators.reverse(order)]
    push!(wires,cap0)
    ring=order.+k
    cap1=!cap0_forward ? ring : [-e for e in Iterators.reverse(ring)]
    push!(wires,cap1)
    shape_index=Dict{UInt64,_ModelOCCShape}()
    for (_,_,id,shape) in pending
        shape_index[id]=shape
    end
    edge_tag_of=Dict{UInt64,Int}(edge_ids[i]=>kernel.maxima[4]+i
                                 for i in 1:nedges)
    for (index,loop) in enumerate(wires)
        uses=Tuple{UInt64,Bool}[(edge_ids[abs(e)],e<0) for e in loop]
        push!(pending,(-1,kernel.maxima[2]+index,wire_ids[index],
            _ModelOCCShape(-1,(uses=uses,),UInt64[u[1] for u in uses])))
    end
    shape_of=id->get(shape_index,id) do
        kernel.shapes[id]
    end
    tag_of=id->get(()->_model_occ_shape_tag(kernel,id,caller),
                   edge_tag_of,id)
    for (index,loop) in enumerate(wires)
        uses=Tuple{UInt64,Bool}[(edge_ids[abs(e)],e<0) for e in loop]
        geometry=_model_occ_plane_face_geometry(
            shape_of,tag_of,[uses],caller)
        # Outward check like add_box: side faces read the profile-edge
        # right normal with the traversal sign; caps follow ∓sign(dz)·Z.
        if index<=k
            a,b=index,mod1(index+1,k)
            p=profile[b][1]-profile[a][1]; q=profile[b][2]-profile[a][2]
            s=sign(shoelace)
            s==0.0 && continue
            nlocal=(q*s,-p*s,0.0)
            m=_occ_modulus(nlocal)
            m==0.0 && continue
            intended=_occ3_add(_occ3_scale(Xf,nlocal[1]/m),
                _occ3_scale(Yf,nlocal[2]/m))
        else
            intended=_occ3_scale(axis_dir,index==k+1 ? -sign(ez) : sign(ez))
        end
        _dot3(geometry.axis,intended)>0.999 || throw(ArgumentError(
            "$caller: internal wedge face winding is inconsistent"))
        push!(pending,(2,kernel.maxima[5]+index,face_ids[index],
            _ModelOCCShape(2,(kind=:plane,geometry=geometry),
                           UInt64[wire_ids[index]])))
    end
    uses=Tuple{UInt64,Bool}[(fid,false) for fid in face_ids]
    push!(pending,(-2,kernel.maxima[1]+1,shell_id,
        _ModelOCCShape(-2,(uses=uses,),face_ids)))
    push!(pending,(3,allocated,solid_id,
        _ModelOCCShape(3,(kind=:solid,),UInt64[shell_id])))
    for (dimension,tag,id,shape) in pending
        _model_occ_bind_shape!(kernel,dimension,tag,id,shape)
    end
    kernel.next_shape=solid_id+UInt64(1)
    return allocated
end
