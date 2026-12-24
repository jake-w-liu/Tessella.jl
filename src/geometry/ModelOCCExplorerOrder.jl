# ── `TopExp_Explorer` order of a fillet or chamfer result ────────────────────
#
# Gmsh's `_multiBind` numbers a filleted or chamfered solid's faces, edges and
# vertices in the order `TopExp_Explorer` meets them, and that order is the one
# OpenCASCADE's builder (`ChFi3d_Builder` through `TopOpeBRepBuild`) leaves:
#
# - faces: a breadth-first walk of the shell's faces, starting at the first
#   modified face of the old solid and taking each face's neighbours across
#   its edges in explorer order;
# - a rebuilt face's edges: a breadth-first walk through shared vertices,
#   starting at the first edge of the old face that the blend cut short (in
#   the old face's explorer order; an uncut edge when none was cut); a face
#   the blend did not touch keeps its old order;
# - a cut edge lists its new vertex first (two new vertices: in the old
#   edge's direction); an edge along a blend lists its vertices in the
#   direction of the blended edge, a blend face's end edge from the vertex on
#   the first face of the blended edge;
# - a blend face starts at its end edge at the blended edge's start, then its
#   edges on the two faces of the blended edge.
#
# Checked against Gmsh 4.15.2 on every single and pairwise chamfer and fillet
# of a box's edges (78 cases each) plus the three- and four-edge chains of
# its faces: face, curve and point tags all equal.

_occ_xp_close(a,b,tol)=_occ_modulus(_occ3_sub(a,b))<=tol

function _occ_xp_faces(kernel,vid)
    out=UInt64[]
    for sh in kernel.shapes[vid].children
        g=kernel.shapes[sh].geometry
        hasproperty(g,:uses) || continue
        for (f,_) in g.uses
            f in out || push!(out,f)
        end
    end
    return out
end

function _occ_xp_edges(kernel,fid)
    e=get(kernel.explorer,fid,nothing)
    e===nothing || return e
    out=UInt64[]
    for w in kernel.shapes[fid].children
        g=kernel.shapes[w].geometry
        hasproperty(g,:uses) || continue
        for (u,_) in g.uses
            u in out || push!(out,u)
        end
    end
    return out
end

_occ_xp_vertices(kernel,eid)=
    unique(get(kernel.explorer,eid,kernel.shapes[eid].children))

function _occ_xp_plane(kernel,fid)
    g=kernel.shapes[fid].geometry
    hasproperty(g,:geometry) || return nothing
    get(g.geometry,:occ,nothing)===:plane || return nothing
    n=_occ3_scale(g.geometry.axis,1.0/_occ_modulus(g.geometry.axis))
    return (n,_dot3(n,g.geometry.center))
end

_occ_xp_same_plane(p,q,tol)=p!==nothing && q!==nothing &&
    ((_dot3(p[1],q[1])>1-1e-9 && abs(p[2]-q[2])<=tol) ||
     (_dot3(p[1],q[1])< -1+1e-9 && abs(p[2]+q[2])<=tol))

# What the rebuild needs of the solid before the blend: its explorer orders,
# its planes and its vertex positions (the old shapes may be released).
struct _OCCExplorerSnapshot
    faces::Vector{UInt64}
    fedges::Dict{UInt64,Vector{UInt64}}
    everts::Dict{UInt64,Vector{UInt64}}
    efaces::Dict{UInt64,Vector{UInt64}}
    estart::Dict{UInt64,UInt64}
    vpos::Dict{UInt64,NTuple{3,Float64}}
    plane::Dict{UInt64,Any}
    pgeom::Dict{UInt64,Any}
    frev::Dict{UInt64,Bool}
end

# A blend face: the old edge it blends and its edges along the edge's first
# and second face.
struct _OCCBlendSource
    src::UInt64
    S1::Vector{UInt64}
    S2::Vector{UInt64}
end

function _occ_explorer_snapshot(kernel,vid)
    faces=_occ_xp_faces(kernel,vid)
    fedges=Dict{UInt64,Vector{UInt64}}()
    everts=Dict{UInt64,Vector{UInt64}}()
    efaces=Dict{UInt64,Vector{UInt64}}()
    estart=Dict{UInt64,UInt64}()
    vpos=Dict{UInt64,NTuple{3,Float64}}()
    plane=Dict{UInt64,Any}()
    pgeom=Dict{UInt64,Any}()
    frev=Dict{UInt64,Bool}()
    for sh in kernel.shapes[vid].children
        g=kernel.shapes[sh].geometry
        hasproperty(g,:uses) || continue
        for (f,r) in g.uses
            frev[f]=r
        end
    end
    for f in faces
        plane[f]=_occ_xp_plane(kernel,f)
        plane[f]===nothing || (pgeom[f]=kernel.shapes[f].geometry.geometry)
        # A second blend walks a previously rebuilt wire in connected
        # order. A copy still uses the face's original explorer order.
        wires = kernel.shapes[f].children
        if length(wires) == 1 && get(kernel.shapes[first(wires)].geometry, :blend_rebuilt, false)
            fedges[f] = _occ_xp_use_ids(kernel.shapes[first(wires)].geometry.uses)
        else
            fedges[f] = copy(_occ_xp_edges(kernel, f))
        end
        for e in fedges[f]
            push!(get!(efaces,e,UInt64[]),f)
            haskey(everts,e) && continue
            everts[e]=copy(_occ_xp_vertices(kernel,e))
            estart[e]=first(kernel.shapes[e].children)
            for v in kernel.shapes[e].children
                vpos[v]=kernel.shapes[v].geometry.point
            end
        end
    end
    return _OCCExplorerSnapshot(faces,fedges,everts,efaces,estart,vpos,plane,
                                pgeom,frev)
end

# Order the blended solid `vid` as OpenCASCADE's builder does, from the solid
# `old` was taken of and the blended edges `blended` (old edge ids). Records
# the new explorer orders, puts the shell's faces in that order, starts each
# rebuilt wire at its face's first edge, and returns the shapes in the order
# `_multiBind` numbers them (for `_occ_retag_result!`).
function _occ_explorer_rebuild!(kernel,old::_OCCExplorerSnapshot,vid,blended)
    # coincidence on the solid's own scale (Confusion relative to its size)
    c0=_occ3_scale(reduce(_occ3_add,values(old.vpos)),1.0/length(old.vpos))
    L=maximum(p->_occ_modulus(_occ3_sub(p,c0)),values(old.vpos))
    tol=1e-7*L
    # rounding unit for coordinate ties: a power of two, 1 for L in [0.5,1)
    Lr=ldexp(1.0,exponent(L)+1)
    faces=_occ_xp_faces(kernel,vid)
    oldset=Set(old.faces)
    fmatch=Dict{UInt64,Union{Nothing,UInt64}}()
    for f in faces
        if f in oldset
            fmatch[f]=f
        else
            p=_occ_xp_plane(kernel,f)
            fmatch[f]=p===nothing ? nothing :
                _occ_xp_find(g->_occ_xp_same_plane(p,old.plane[g],tol),
                                     old.faces)
        end
    end
    wedges=Dict{UInt64,Vector{UInt64}}()
    for f in faces
        wedges[f]=_occ_xp_edges(kernel,f)
    end
    efaces=Dict{UInt64,Vector{UInt64}}()
    for f in faces, e in wedges[f]
        push!(get!(efaces,e,UInt64[]),f)
    end
    pos(v)=kernel.shapes[v].geometry.point
    verts(e)=unique(kernel.shapes[e].children)
    # new edge => old edge it is (a part of)
    ematch=Dict{UInt64,Union{Nothing,UInt64}}()
    for (e,fs) in efaces
        if haskey(old.everts,e)
            ematch[e]=e; continue
        end
        gs=Union{Nothing,UInt64}[]
        for f in fs
            push!(gs,fmatch[f])
        end
        ematch[e]=nothing
        (length(gs)==2 && gs[1]!==nothing && gs[2]!==nothing) || continue
        for oe in keys(old.efaces)
            Set(old.efaces[oe])==Set(gs) || continue
            length(old.everts[oe])==2 || continue
            a=old.vpos[old.everts[oe][1]]; b=old.vpos[old.everts[oe][2]]
            d=_occ3_sub(b,a); L2=_dot3(d,d)
            ok=true
            for v in verts(e)
                q=_occ3_sub(pos(v),a); t=_dot3(q,d)/L2
                (-1e-9<=t<=1+1e-9 &&
                    _occ_modulus(_occ3_sub(q,_occ3_scale(d,t)))<=tol) ||
                    (ok=false; break)
            end
            ok && (ematch[e]=oe; break)
        end
    end
    isold(e,v)=(oe=ematch[e]; oe!==nothing &&
        any(w->_occ_xp_close(pos(v),old.vpos[w],tol),old.everts[oe]))
    unsplit(e)=(oe=ematch[e]; oe!==nothing &&
        length(verts(e))==length(old.everts[oe]) && all(v->isold(e,v),verts(e)))
    vorder=Dict{UInt64,Vector{UInt64}}()
    for e in keys(efaces)
        oe=ematch[e]; oe===nothing && continue
        vs=verts(e)
        if unsplit(e)
            vo=UInt64[]
            for w in old.everts[oe]
                hit=UInt64[]
                for v in vs
                    _occ_xp_close(pos(v),old.vpos[w],tol) && push!(hit,v)
                end
                push!(vo,only(hit))
            end
            vorder[e]=vo
        else
            olds=UInt64[]; news=UInt64[]
            for v in vs
                push!(isold(e,v) ? olds : news,v)
            end
            s=old.vpos[old.estart[oe]]
            sort!(news,by=v->_occ_modulus(_occ3_sub(pos(v),s)))
            vorder[e]=vcat(news,olds)
        end
    end
    # blend faces: their blended edge, end edges and edges along the blend
    forder=Dict{UInt64,Vector{UInt64}}()
    bsrc=Dict{UInt64,_OCCBlendSource}()
    for f in faces
        fmatch[f]===nothing || continue
        nb=Dict{UInt64,Vector{Union{Nothing,UInt64}}}()
        near=Set{UInt64}()
        for e in wedges[f]
            gs=Union{Nothing,UInt64}[]
            for h in efaces[e]
                h==f && continue
                push!(gs,fmatch[h])
                fmatch[h]===nothing || push!(near,fmatch[h])
            end
            nb[e]=gs
        end
        src=_occ_xp_find(oe->_occ_xp_blend_of(kernel,old,oe,wedges[f],nb,near),
                         blended)
        if src===nothing
            forder[f]=wedges[f]; continue
        end
        # The snapshot visits faces in shell order. A chamfer can name
        # the other incident face as the first side of the blend.
        g1, g2 = old.efaces[src]
        s=old.vpos[old.estart[src]]
        along(e,g)=g in nb[e]
        S1=UInt64[]; S2=UInt64[]; ends=UInt64[]
        for e in wedges[f]
            along(e,g1) && (push!(S1,e); continue)
        end
        for e in wedges[f]
            along(e,g2) && !(e in S1) && push!(S2,e)
        end
        for e in wedges[f]
            !(e in S1) && !(e in S2) && push!(ends,e)
        end
        bsrc[f]=_OCCBlendSource(src,S1,S2)
        # which end of the blended edge an end edge sits at, and whether it
        # meets another blend there (a corner) or a face of the solid
        se=old.vpos[_occ_xp_other(old.everts[src],old.estart[src])]
        dvec=_occ3_sub(se,s)
        atmax(e)=_occ_xp_atmax(kernel,e,s,dvec)
        blend_end(e)=any(isnothing,nb[e])
        cmax=any(e->blend_end(e) && atmax(e),ends)
        cmin=any(e->blend_end(e) && !atmax(e),ends)
        function erank(e)
            b=blend_end(e); mx=atmax(e)
            !b && mx && cmax && return 0     # face cap at a corner, far end
            !b && !mx && !cmin && return 1   # face cap at the free start
            b && !mx && return 2
            !b && !mx && return 3
            b && mx && return 4
            return 5
        end
        sort!(ends,by=erank)
        # a blend that starts at a corner of three blends where it is the
        # pivot (the first of the three in the request; a fillet's sphere
        # has its equator there) starts on its first face
        sphere_start=!isempty(ends) && !isempty(S1) &&
            blend_end(ends[1]) && !atmax(ends[1]) &&
            _occ_xp_pivot(old,blended,src,old.estart[src])
        forder[f]=isempty(ends) ? vcat(S1,S2) :
            sphere_start ? vcat(S1,ends,S2) :
            vcat(ends[1:1],S1,S2,ends[2:end])
        for e in vcat(S1,S2)
            haskey(vorder,e) && continue
            vorder[e]=sort(verts(e),by=v->_occ_modulus(_occ3_sub(pos(v),s)))
        end
        s1v=Set{UInt64}()
        for e in S1, v in verts(e)
            push!(s1v,v)
        end
        # `ChFi3d` trims the end curves of a blend: Gmsh types them
        # `TrimmedCurve` (a line, or an arc of a fillet), not Line or Circle
        for e in ends
            g=kernel.shapes[e].geometry
            hasproperty(g.geometry,:native_type) && continue
            # an end arc shared with a corner sphere stays a Circle
            _occ_xp_on_sphere(kernel,efaces[e]) && continue
            kernel.shapes[e]=_ModelOCCShape(1,merge(g,(geometry=merge(
                g.geometry,(native_type="TrimmedCurve",)),)),
                kernel.shapes[e].children)
        end
        for e in ends
            haskey(vorder,e) && continue
            # between two blends: the lower point first (fits every
            # two-blend corner of the box checked)
            blend_end(e) && (vorder[e]=sort(verts(e),
                by=v->map(x->round(x/Lr;digits=6)+0.0,pos(v))); continue)
            vorder[e]=sort(verts(e),by=v->v in s1v ? 0 : 1)
        end
    end
    for e in keys(efaces)
        haskey(vorder,e) || (vorder[e]=verts(e))
    end
    deferred=Set{UInt64}()
    line_src=Dict{UInt64,UInt64}()
    for b in values(bsrc), e in vcat(b.S1,b.S2)
        line_src[e]=b.src
    end
    modified=Dict{UInt64,Bool}()
    for f in faces
        g=fmatch[f]
        if g===nothing
            modified[f]=true
        else
            es=wedges[f]
            modified[f]=!(length(es)==length(old.fedges[g]) &&
                all(e->unsplit(e) && ematch[e] in old.fedges[g],es))
        end
    end
    for f in faces
        g=fmatch[f]; g===nothing && continue
        es=wedges[f]
        if !modified[f]
            fo=UInt64[]
            for oe in old.fedges[g]
                hit=UInt64[]
                for e in es
                    ematch[e]==oe && push!(hit,e)
                end
                push!(fo,only(hit))
            end
            forder[f]=fo
            continue
        end
        kept=UInt64[]
        for oe in old.fedges[g], e in es
            ematch[e]==oe && !unsplit(e) && !(e in kept) && push!(kept,e)
        end
        for oe in old.fedges[g], e in es
            ematch[e]==oe && unsplit(e) && !(e in kept) && push!(kept,e)
        end
        if isempty(kept)
            # every edge of the old face blended: the blends' tangent lines
            # in the old face's order of the edges they replace; the walk
            # starts where the face walk first reaches the face (below)
            for oe in old.fedges[g], e in es
                get(line_src,e,nothing)==oe && !(e in kept) && push!(kept,e)
            end
            push!(deferred,f)
        end
        elems=copy(kept)
        for e in es
            e in kept || push!(elems,e)
        end
        forder[f]=_occ_xp_bfs(elems,e->vorder[e],e->verts(e))
    end
    for f in faces
        fmatch[f]===nothing || continue
        forder[f]=_occ_xp_bfs(forder[f],e->vorder[e],e->verts(e))
    end
    # faces: breadth first from the first modified old face
    rank(f)=(g=fmatch[f]; g===nothing ? typemax(Int) :
             findfirst(==(g),old.faces))
    start=first(faces); best=typemax(Int)
    for f in faces
        (modified[f] && fmatch[f]!==nothing) || continue
        rf=rank(f)
        rf<best && (best=rf; start=f)
    end
    fq=UInt64[start]; i=1
    while i<=length(fq)
        for e in forder[fq[i]], h in efaces[e]
            h in fq && continue
            push!(fq,h)
            if h in deferred
                es=forder[h]
                k=findfirst(==(e),es)
                if !(k===nothing || k==1)
                    el=UInt64[e]
                    for x in es
                        x!=e && push!(el,x)
                    end
                    forder[h]=_occ_xp_bfs(el,x->vorder[x],x->verts(x))
                end
            end
        end
        i+=1
    end
    for f in faces
        f in fq || push!(fq,f)
    end
    order=UInt64[]
    seen=Set{UInt64}()
    add!(x)=(x in seen || (push!(seen,x); push!(order,x)))
    for f in fq
        add!(f)
    end
    for f in fq, e in forder[f]
        add!(e)
    end
    for f in fq, e in forder[f], v in vorder[e]
        add!(v)
    end
    for f in faces
        kernel.explorer[f]=forder[f]
    end
    for e in keys(efaces)
        kernel.explorer[e]=vorder[e]
    end
    frev_new=_occ_xp_orient!(kernel,old,faces,oldset,fmatch,ematch,efaces,
                             vorder,bsrc)
    # the shell in explorer order; each rebuilt wire from its first edge
    for sh in kernel.shapes[vid].children
        g=kernel.shapes[sh].geometry
        hasproperty(g,:uses) || continue
        uses=Tuple{UInt64,Bool}[]
        for (f,r) in g.uses
            push!(uses,(f,get(frev_new,f,r)))
        end
        sort!(uses,by=u->findfirst(==(u[1]),fq))
        kernel.shapes[sh]=_ModelOCCShape(-2,(uses=uses,),_occ_xp_use_ids(uses))
    end
    for f in faces
        f in oldset && continue
        ws=kernel.shapes[f].children
        isempty(ws) && continue
        w=first(ws); wg=kernel.shapes[w].geometry
        hasproperty(wg,:uses) || continue
        k=findfirst(u->u[1]==first(forder[f]),wg.uses)
        k === nothing && continue
        k == 1 && !modified[f] && continue
        uses = k == 1 ? wg.uses : vcat(wg.uses[k:end], wg.uses[1:k-1])
        kernel.shapes[w] = _ModelOCCShape(-1,
            (uses=uses, blend_rebuilt=modified[f]), _occ_xp_use_ids(uses))
    end
    return order
end

# Edge directions, plane frames and face orientations as OpenCASCADE's
# builder leaves them, where every face of an edge is a plane (a fillet's
# cylinder keeps the pcurves its construction gave it):
# - an edge on an edge of the old solid runs the old edge's way; an edge
#   along a blend or across its end runs from its first explorer vertex;
# - a cut plane keeps the old face's frame and orientation;
# - a chamfer plane has its origin between the chamfer's two lines at the
#   blended edge's start, X along that edge, Y from the line on the first
#   face to the line on the second, and is used reversed when its normal
#   points into the solid;
# - every wire turns counterclockwise about its plane's normal.
# Returns the new shell orientation of each reoriented face.
function _occ_xp_orient!(kernel,old::_OCCExplorerSnapshot,faces,oldset,fmatch,
                         ematch,efaces,vorder,bsrc)
    caller="OCC.fillet"
    pos(v)=kernel.shapes[v].geometry.point
    verts(e)=unique(kernel.shapes[e].children)
    isplane(h)=_occ_xp_plane(kernel,h)!==nothing
    for e in keys(efaces)
        sh=kernel.shapes[e]; g=sh.geometry.geometry
        get(g,:occ,nothing)===:line || continue
        all(isplane,efaces[e]) || continue
        length(unique(sh.children))==2 || continue
        oe=ematch[e]
        want=if oe===nothing
            first(vorder[e])
        else
            s=old.vpos[old.estart[oe]]
            vs=verts(e)
            _occ_xp_nearest(kernel,vs,s)
        end
        first(sh.children)==want && continue
        a,b=sh.children
        g2=merge(g,(origin=_occ3_add(g.origin,_occ3_scale(g.dir,g.t0+g.t1)),
                    dir=_occ3_scale(g.dir,-1.0)))
        kernel.shapes[e]=_ModelOCCShape(1,merge(sh.geometry,(geometry=g2,)),
                                        UInt64[b,a])
        for h in efaces[e], w in kernel.shapes[h].children
            wg=kernel.shapes[w].geometry
            hasproperty(wg,:uses) || continue
            any(u->u[1]==e,wg.uses) || continue
            kernel.shapes[w]=_ModelOCCShape(-1,
                (uses=_occ_xp_flip_use(wg.uses,e),),
                kernel.shapes[w].children)
        end
    end
    _occ_xp_line_params!(kernel,old,ematch,efaces,bsrc)
    frev_new=Dict{UInt64,Bool}()
    for f in faces
        f in oldset && continue
        sh=kernel.shapes[f]; fg=sh.geometry
        get(fg.geometry,:occ,nothing)===:plane || continue
        g=fmatch[f]
        if g!==nothing
            haskey(old.pgeom,g) || continue
            og=old.pgeom[g]
            center,axis,X,Y=og.center,og.axis,og.X,og.Y
            rv=get(og,:reversed,false); r=old.frev[g]
        elseif haskey(bsrc,f) && !isempty(bsrc[f].S1) && !isempty(bsrc[f].S2)
            b=bsrc[f]
            s=old.vpos[old.estart[b.src]]
            se=old.vpos[_occ_xp_other(old.everts[b.src],old.estart[b.src])]
            U=_occ_dir(_occ3_sub(se,s))
            foot(e)=(p=pos(first(verts(e)));
                     _occ3_sub(p,_occ3_scale(U,_dot3(_occ3_sub(p,s),U))))
            A0=foot(first(b.S1)); B0=foot(first(b.S2))
            center=_occ3_scale(_occ3_add(A0,B0),0.5)
            X=U; Y=_occ_dir(_occ3_sub(B0,A0))
            axis=_occ_cross(X,Y)
            # the frame must carry the face's own boundary (a blend source
            # taken from the wrong edge gave a chamfer face another one's
            # plane, and a wrong volume)
            _occ_xp_carries(kernel,sh,center,axis) || throw(ArgumentError(
                "OCC.chamfer/fillet: the plane of a blend face misses its " *
                "own boundary (internal error)"))
            r=_dot3(axis,_occ3_sub(s,center))<0; rv=r
        else
            # any other added plane (a chamfer's corner triangle or
            # quadrilateral) keeps its frame; its traces follow the edges
            # turned above (a corner quadrilateral against an old face kept
            # the traces of edges turned since, and the wrong area)
            og=fg.geometry
            center,axis,X,Y=og.center,og.axis,og.X,og.Y
            rv=get(og,:reversed,false); r=nothing
        end
        pcurves=Dict{Int,NamedTuple}()
        umin=vmin=Inf; umax=vmax=-Inf
        for w in sh.children, (u,_) in kernel.shapes[w].geometry.uses
            eg=kernel.shapes[u].geometry.geometry
            pc=_model_occ_plane_pcurve(eg,center,X,Y)
            eg.occ in (:circle,:ellipse) && _dot3(eg.n,axis)<0 &&
                (pc=(neg2d=(pc,),))
            pcurves[kernel.shape_tags[u][2]]=(fwd=pc,rev=nothing)
            lo,hi=_occ_pcurve_fillbndbox(pc,eg.t0,eg.t1)
            umin=min(umin,lo[1]); vmin=min(vmin,lo[2])
            umax=max(umax,hi[1]); vmax=max(vmax,hi[2])
        end
        newg=merge(fg.geometry,(center=center,axis=axis,X=X,Y=Y,reversed=rv,
                                pcurves=pcurves,uvb=([umin,vmin],[umax,vmax])))
        kernel.shapes[f]=_ModelOCCShape(2,merge(fg,(geometry=newg,)),sh.children)
        r===nothing || (frev_new[f]=r)
        for w in sh.children
            wg=kernel.shapes[w].geometry
            pts=_model_occ_wire_samples(id->kernel.shapes[id],wg.uses,caller)
            area=0.0
            for i in eachindex(pts)
                p=_occ3_sub(pts[i],center); q=_occ3_sub(pts[mod1(i+1,length(pts))],center)
                area+=_dot3(p,X)*_dot3(q,Y)-_dot3(q,X)*_dot3(p,Y)
            end
            area<0 || continue
            uses=Tuple{UInt64,Bool}[]
            for k in length(wg.uses):-1:1
                u,r2=wg.uses[k]
                push!(uses,(u,!r2))
            end
            kernel.shapes[w]=_ModelOCCShape(-1,(uses=uses,),_occ_xp_use_ids(uses))
        end
    end
    return frev_new
end

# The explorer order of `BRepPrim_GWedge`, which makes boxes and wedges: an
# edge lists its end vertex first; a face lists the first edge of its wire, then
# the others against the wire.
function _occ_explorer_wedge!(kernel,id)
    shape=kernel.shapes[id]
    if shape.dimension==1
        kernel.explorer[id]=reverse(shape.children)
    else
        edges=kernel.shapes[only(shape.children)].children
        kernel.explorer[id]=UInt64[edges[1];reverse(edges[2:end])]
    end
    return nothing
end

# A face that a solid of revolution uses reversed, a bottom cap or the cut at its
# turned end, stores its wire backwards.
function _occ_store_backwards!(kernel,shell)
    for (face,reversed) in kernel.shapes[shell].geometry.uses
        reversed && length(kernel.shapes[face].children)==1 || continue
        wire=only(kernel.shapes[face].children);shape=kernel.shapes[wire]
        kernel.shapes[wire]=_ModelOCCShape(-1,merge(shape.geometry,(backwards=true,)),shape.children)
    end
    return nothing
end

# The explorer order of `BRepPrim_OneAxis`, which makes cylinders, cones,
# spheres and tori, for the shapes in `pending`. An edge lists its end vertex
# first, but the lines from the axis of a sector to its top rim and to the turned
# end of its bottom rim. A face lists its edges as they are numbered, but the two
# plane cuts of a sector, its last faces. `caps` tells whether a sector has a top
# and a bottom cap.
function _occ_explorer_revolved!(kernel,pending,caps=nothing)
    forward=Int[];cuts=Vector{Int}[]
    if caps!==nothing
        top,bottom=caps
        # 1 top rim, 2 turned meridian, 3 bottom rim, 4 meridian, the radii of
        # the top cap and of the bottom cap, the axis
        top_start,top_end=top ? (5,6) : (0,0)
        bottom_end,bottom_start=!bottom ? (0,0) : top ? (7,8) : (5,6)
        axis=5+2*(top+bottom)
        forward=[top_start,top_end,bottom_end]
        cuts=[[bottom_start,axis,top_start,4],[top_end,axis,bottom_end,2]]
    end
    before=minimum(tag for (dimension,tag,_,_) in pending if dimension==1)-1
    number(edge)=kernel.shape_tags[edge][2]-before
    faces=UInt64[id for (dimension,_,id,_) in pending if dimension==2]
    for (dimension,_,id,shape) in pending
        if dimension==1
            allunique(shape.children) && !(number(id) in forward) &&
                (kernel.explorer[id]=reverse(shape.children))
        elseif dimension==2
            edges=sort!(unique(kernel.shapes[only(shape.children)].children);by=number)
            cut=findfirst(==(id),faces)-length(faces)+length(cuts)
            cut>0 && sort!(edges;by=edge->findfirst(==(number(edge)),cuts[cut]))
            kernel.explorer[id]=edges
        elseif dimension==-2
            _occ_store_backwards!(kernel,id)
        end
    end
    return nothing
end

function _occ_xp_on_sphere(kernel,fs)
    for h in fs
        get(kernel.shapes[h].geometry.geometry,:occ,nothing)===:sphere &&
            return true
    end
    return false
end

# Line parametrizations as `ChFi3d` leaves them, on edges between planes: a
# line on an edge of the old solid keeps that edge's parameter (origin at
# its start vertex, so a cut-back edge runs over [d, L]); a line along a blend
# takes the blended edge's parameter (origin at the foot of its start vertex).
# (A blend's end lines follow other rules — the foot of the end vertex fits
# some of chamfer.geo's, not all — and keep their own [0, L].)
function _occ_xp_line_params!(kernel,old::_OCCExplorerSnapshot,ematch,efaces,
                              bsrc)
    alongsrc=Dict{UInt64,UInt64}()
    for (h,b) in bsrc
        for e in b.S1
            alongsrc[e]=b.src
        end
        for e in b.S2
            alongsrc[e]=b.src
        end
    end
    for e in keys(efaces)
        sh=kernel.shapes[e]; g=sh.geometry.geometry
        get(g,:occ,nothing)===:line || continue
        haskey(old.everts,e) && continue
        allplane=true
        for f in efaces[e]
            _occ_xp_plane(kernel,f)===nothing && (allplane=false)
        end
        allplane || continue
        length(unique(sh.children))==2 || continue
        a=kernel.shapes[sh.children[1]].geometry.point
        b=kernel.shapes[sh.children[2]].geometry.point
        d=_occ_dir(g.dir)
        oe=ematch[e]
        O=if oe!==nothing
            old.vpos[old.estart[oe]]
        elseif haskey(alongsrc,e) && _occ_xp_parallel(old,alongsrc[e],d)
            q=old.vpos[old.estart[alongsrc[e]]]
            _occ3_add(a,_occ3_scale(d,_dot3(_occ3_sub(q,a),d)))
        else
            continue
        end
        t0=_dot3(_occ3_sub(a,O),d); t1=_dot3(_occ3_sub(b,O),d)
        t0<t1 || continue
        kernel.shapes[e]=_ModelOCCShape(1,merge(sh.geometry,(geometry=merge(g,
            (origin=O,dir=d,t0=t0,t1=t1)),)),sh.children)
    end
    return nothing
end

# Whether the unit direction `d` runs along the old edge `oe`.
function _occ_xp_parallel(old::_OCCExplorerSnapshot,oe,d)
    vs=old.everts[oe]
    length(vs)==2 || return false
    sd=_occ_dir(_occ3_sub(old.vpos[vs[2]],old.vpos[vs[1]]))
    return abs(_dot3(sd,d))>1-1e-9
end

# Whether the new face with edges `es` (`nb`: the old faces each edge
# borders; `near`: all of them) is the blend of the old edge `oe`: both
# faces of `oe` border it and, for a straight edge, it runs along each of
# them on a line parallel to `oe` (the chamfer or tangent lines). At a
# corner that is not a right angle the blend of another edge can border
# both faces of `oe` as well.
function _occ_xp_blend_of(kernel,old::_OCCExplorerSnapshot,oe,es,nb,near)
    haskey(old.efaces,oe) || return false
    all(g->g in near,old.efaces[oe]) || return false
    length(old.everts[oe])==2 || return true
    for g in old.efaces[oe]
        hit=false
        for e in es
            g in nb[e] || continue
            ge=kernel.shapes[e].geometry.geometry
            get(ge,:occ,nothing)===:line || continue
            _occ_xp_parallel(old,oe,_occ_dir(ge.dir)) && (hit=true; break)
        end
        hit || return false
    end
    return true
end

# Whether the plane through `c` with normal `n` holds every vertex of the
# face shape `sh`, within 1e-9 of the face's size.
function _occ_xp_carries(kernel,sh,c,n)
    nn=_occ_dir(n)
    ext=0.0
    for w in sh.children, (u,_) in kernel.shapes[w].geometry.uses,
            v in kernel.shapes[u].children
        ext=max(ext,_occ_modulus(_occ3_sub(kernel.shapes[v].geometry.point,c)))
    end
    for w in sh.children, (u,_) in kernel.shapes[w].geometry.uses,
            v in kernel.shapes[u].children
        abs(_dot3(_occ3_sub(kernel.shapes[v].geometry.point,c),nn))<=1e-9*ext ||
            return false
    end
    return true
end

# Whether `src` is the first of the blended edges (in request order) at the
# old vertex `w` and three blended edges meet there.
function _occ_xp_pivot(old::_OCCExplorerSnapshot,blended,src,w)
    first=nothing; n=0
    for e in blended
        haskey(old.everts,e) || continue
        w in old.everts[e] || continue
        n+=1
        first===nothing && (first=e)
    end
    return n==3 && first==src
end

# The shape ids of a wire's or shell's uses.
function _occ_xp_use_ids(uses)
    out=UInt64[]
    for (u,_) in uses
        push!(out,u)
    end
    return out
end

# The vertex of a two-vertex list that is not `v`.
function _occ_xp_other(vs,v)
    hit=UInt64[]
    for w in vs
        w!=v && push!(hit,w)
    end
    return only(hit)
end

# Whether the centroid of edge `e`'s vertices lies past the middle of the
# blended edge from `s` along `dvec`.
function _occ_xp_atmax(kernel,e,s,dvec)
    vs=unique(kernel.shapes[e].children)
    c=kernel.shapes[vs[1]].geometry.point
    for k in 2:length(vs)
        c=_occ3_add(c,kernel.shapes[vs[k]].geometry.point)
    end
    return _dot3(_occ3_sub(_occ3_scale(c,1/length(vs)),s),dvec)>
        0.5*_dot3(dvec,dvec)
end

# The vertex of `vs` nearest `s` (the first on a tie).
function _occ_xp_nearest(kernel,vs,s)
    best=vs[1]; bd=Inf
    for v in vs
        d=_occ_modulus(_occ3_sub(kernel.shapes[v].geometry.point,s))
        d<bd && (best=v; bd=d)
    end
    return best
end

# `uses` with the orientation of edge `e` flipped.
function _occ_xp_flip_use(uses,e)
    out=Tuple{UInt64,Bool}[]
    for (u,r) in uses
        push!(out,(u,u==e ? !r : r))
    end
    return out
end

_occ_xp_find(p,xs)=(i=findfirst(p,xs); i===nothing ? nothing : xs[i])

# Breadth-first walk of a face's edges through their vertices (the order of
# `TopOpeBRepBuild_BlockBuilder`), from the first of `elems`.
function _occ_xp_bfs(elems,vord,vall)
    isempty(elems) && return elems
    q=UInt64[first(elems)]; i=1
    while i<=length(q)
        for v in vord(q[i]), e in elems
            e in q && continue
            v in vall(e) && push!(q,e)
        end
        i+=1
    end
    for e in elems
        e in q || push!(q,e)
    end
    return q
end
