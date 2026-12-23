# `gmsh.model.occ.fuse` / `cut` / `intersect` / `fragment` —
# `OCC_Internals::booleanOperator`. The bounded implementation takes
# volume (dim-3) operands only: object/tool dim-tag lists materialize into
# a private scratch `GeoModel` through the closest-entities materializer
# (kernel tags carry verbatim, so sub-shapes shared between operands dedup
# through `seen`), the native analytic BREP engine runs there, and the
# resulting volumes publish back into the pending-shape registry.
# Disposition mirrors upstream `occBooleanPreserveNumbering`: a preserved
# operand keeps its kernel binding, a 1:1-replaced operand unbinds and
# republishes under its tag, deleted operands unbind recursively, and
# fresh pieces allocate tags after the surviving maximum in `outDimTags`
# order. Every record is staged before the first kernel mutation, so a
# publication failure cannot leave a half-applied registry. Engine
# limitation propagates loudly: operands must be materializable analytic
# solids (plane/cylinder/sphere/cone faces, line/circle sections), and
# `tag` <= 0 requests automatic numbering like upstream's negative tag
# (an explicit `tag` only binds single-piece results).

mutable struct _ModelOCCBooleanPub
    caller::String
    kernel::_ModelNativeOCCKernel
    sm::GeoModel
    matmap::Dict{Tuple{Int,Int},UInt64}
    cursor::Vector{Int}
    next_id::UInt64
    staged::Dict{UInt64,_ModelOCCShape}
    planned::Vector{Tuple{Int,Int,UInt64}}
    ids::Dict{Tuple{Int,Int},UInt64}
    ktags::Dict{Tuple{Int,Int},Int}
    # (dim, sm tag) -> operand tag the staged binding must rebind
    # (upstream's "replaced by a single shape" preserve-numbering claim)
    desired::Dict{Tuple{Int,Int},Int}
    # operand carriers, built on first use (`_model_occ_boolean_carriers`)
    carriers::Any
end

# The operand lines and planes a result's straight edges and fresh vertices
# are read back onto, and the parameter shift each re-carried scratch edge
# took (its face pcurves follow).
struct _ModelOCCBooleanCarriers
    # Origin, direction, trimmed interval and any inherited section gap.
    lines::Vector{Tuple{NTuple{3,Float64},NTuple{3,Float64},Float64,Float64,Float64}}
    planes::Vector{NTuple{2,NTuple{3,Float64}}}
    # each plane's face box: a section lies in the faces it cuts, not in
    # every coplanar one
    boxes::Vector{NTuple{2,NTuple{3,Float64}}}
    shift::Dict{Int,Float64}
end

# The engine works on a scratch copy whose vertices are rounded to fifteen
# digits and whose straight edges and planes are refitted from them, so a
# result line carries the rounded coordinates (a rectangle corner at
# -0.2 + 0.3 = 0.09999999999999998 comes back at 0.1). OpenCASCADE keeps an
# operand's Geom_Line on every piece of a split edge and builds a plane/plane
# section from the two planes; these are the carriers, in operand order
# (BOPDS's shape order), each plane as gp_Pln::Coefficients reads it:
# location and the parametrization normal X×Y.
function _model_occ_boolean_carriers(pub::_ModelOCCBooleanPub)
    pub.carriers isa _ModelOCCBooleanCarriers && return pub.carriers
    lines=Tuple{NTuple{3,Float64},NTuple{3,Float64},Float64,Float64,Float64}[]
    planes=NTuple{2,NTuple{3,Float64}}[]
    boxes=NTuple{2,NTuple{3,Float64}}[]
    # scratch tags are the operands' kernel tags, materialized in operand
    # order: their order stands for the data structure's
    lids=Tuple{Int,UInt64}[];fids=Tuple{Int,UInt64}[]
    for ((d,t),kid) in pub.matmap
        d==1 && push!(lids,(t,kid))
        d==2 && push!(fids,(t,kid))
    end
    for (_,kid) in sort!(lids)
        g=pub.kernel.shapes[kid].geometry.geometry
        get(g,:occ,nothing)===:line && push!(lines,
            (g.origin,g.dir,g.t0,g.t1,get(g,:section_gap,0.0)))
    end
    for (_,kid) in sort!(fids)
        g=pub.kernel.shapes[kid].geometry.geometry
        (get(g,:occ,nothing)===:plane && hasproperty(g,:X)) || continue
        n=g.axis
        _dot3(_b3cross(g.X,g.Y),n)<0 && (n=(-n[1],-n[2],-n[3]))
        push!(planes,(g.center,n))
        push!(boxes,_model_occ_shape_box(pub.kernel,kid))
    end
    pub.carriers=_ModelOCCBooleanCarriers(lines,planes,boxes,Dict{Int,Float64}())
    return pub.carriers
end

# Include each line's actual end values. These can differ by an ulp from
# the topological vertices at the corners of a plane face.
function _model_occ_shape_box(kernel,id::UInt64)
    lo=[Inf,Inf,Inf];hi=[-Inf,-Inf,-Inf]
    stack=UInt64[id];seen=Set{UInt64}()
    while !isempty(stack)
        k=pop!(stack)
        k in seen && continue
        push!(seen,k)
        sh=kernel.shapes[k]
        if sh.dimension==0
            q=sh.geometry.point
            for i in 1:3
                lo[i]=min(lo[i],q[i]);hi[i]=max(hi[i],q[i])
            end
        else
            if sh.dimension==1
                g=sh.geometry.geometry
                if get(g,:occ,nothing)===:line
                    for t in (g.t0,g.t1)
                        q=_occ_line_point(g,t)
                        for i in 1:3
                            lo[i]=min(lo[i],q[i]);hi[i]=max(hi[i],q[i])
                        end
                    end
                end
            end
            append!(stack,sh.children)
        end
    end
    return (lo[1],lo[2],lo[3]),(hi[1],hi[2],hi[3])
end

function _model_occ_on_line(p,o,d,tol)
    w=_arc_sub(p,o);t=_dot3(w,d)
    q=(w[1]-t*d[1],w[2]-t*d[2],w[3]-t*d[3])
    return _dot3(q,q)<=tol*tol
end

# IntAna_QuadQuadGeo::Perform(gp_Pln, gp_Pln): the section line of two
# planes, its origin halfway between the planes' locations each moved onto
# the other plane, its direction N1×N2 (no fused products, as Gmsh's Windows
# build).
function _model_occ_plane_plane_line(p1,p2)
    (l1,n1),(l2,n2)=p1,p2
    A1,B1,C1=n1;A2,B2,C2=n2
    D1=-(A1*l1[1]+B1*l1[2]+C1*l1[3]);D2=-(A2*l2[1]+B2*l2[2]+C2*l2[3])
    vd=_b3cross(n1,n2)
    dist1=A2*l1[1]+B2*l1[2]+C2*l1[3]+D2
    dist2=A1*l2[1]+B1*l2[2]+C1*l2[3]+D1
    denom=A1*A2+B1*B2+C1*C2
    ddenom=1.0-denom*denom
    denom=abs(ddenom)<=1e-16 ? 1e-16 : ddenom
    par1=dist1/denom;par2=-dist2/denom
    i1=_b3cross(n1,vd);i2=_b3cross(n2,vd)
    o=(((l1[1]+par1*i1[1])+(l2[1]+par2*i2[1]))*0.5,
       ((l1[2]+par1*i1[2])+(l2[2]+par2*i2[2]))*0.5,
       ((l1[3]+par1*i1[3])+(l2[3]+par2*i2[3]))*0.5)
    m=sqrt(vd[1]*vd[1]+vd[2]*vd[2]+vd[3]*vd[3])
    return o,(vd[1]/m,vd[2]/m,vd[3]/m)
end

# A fresh vertex read back onto the operands: a coordinate an operand line
# through it holds constant (its direction has no component there), or the
# location of an operand plane through it normal to that axis.
function _model_occ_boolean_exact_point(pub::_ModelOCCBooleanPub,p::NTuple{3,Float64})
    c=_model_occ_boolean_carriers(pub)
    tol=1e-9*max(1.0,abs(p[1]),abs(p[2]),abs(p[3]))
    x1,x2,x3=p;s1=s2=s3=false
    for (o,d,a,b,_) in c.lines
        _model_occ_on_line(p,o,d,tol) || continue
        a-tol<=_dot3(_arc_sub(p,o),d)<=b+tol || continue
        (d[1]==0.0 && !s1) && (x1=o[1];s1=true)
        (d[2]==0.0 && !s2) && (x2=o[2];s2=true)
        (d[3]==0.0 && !s3) && (x3=o[3];s3=true)
    end
    for (l,n) in c.planes
        abs(_dot3(_arc_sub(p,l),n))<=tol || continue
        (n[2]==0.0 && n[3]==0.0 && !s1) && (x1=l[1];s1=true)
        (n[1]==0.0 && n[3]==0.0 && !s2) && (x2=l[2];s2=true)
        (n[1]==0.0 && n[2]==0.0 && !s3) && (x3=l[3];s3=true)
    end
    return (x1,x2,x3)
end

# A result line on its OpenCASCADE carrier: the operand line it lies on, or
# the section of the first two non-parallel operand planes through it;
# `nothing` when neither is found or the carrier runs the other way.
function _model_occ_boolean_line_carrier(pub::_ModelOCCBooleanPub,g,pa,pb)
    c=_model_occ_boolean_carriers(pub)
    o=g.origin;d=g.dir
    tol=1e-9*max(1.0,abs(o[1]),abs(o[2]),abs(o[3]))
    mid=((pa[1]+pb[1])/2,(pa[2]+pb[2])/2,(pa[3]+pb[3])/2)
    for (lo,ld,a,b,gap) in c.lines
        x=_b3cross(d,ld)
        (_dot3(x,x)<=1e-24 && _dot3(d,ld)>0 && _model_occ_on_line(o,lo,ld,tol)) ||
            continue
        # Collinear edges of adjacent solids can have different origins.
        a-tol<=_dot3(_arc_sub(mid,lo),ld)<=b+tol || continue
        return lo,ld,_dot3(_arc_sub(pa,lo),ld),_dot3(_arc_sub(pb,lo),ld),gap
    end
    first=second=0
    nfirst=nsecond=0
    for (i,(l,n)) in enumerate(c.planes)
        (abs(_dot3(n,d))<=1e-12 && abs(_dot3(_arc_sub(o,l),n))<=tol) || continue
        lo,hi=c.boxes[i]
        (lo[1]-tol<=mid[1]<=hi[1]+tol && lo[2]-tol<=mid[2]<=hi[2]+tol &&
         lo[3]-tol<=mid[3]<=hi[3]+tol) || continue
        if first==0
            first=i;nfirst=1
        else
            x=_b3cross(c.planes[first][2],n)
            if _dot3(x,x)<=1e-24
                nfirst+=1
            elseif second==0
                second=i;nsecond=1
            elseif abs(_dot3(c.planes[second][2],n))>=1-1e-12
                nsecond+=1
            end
        end
    end
    second==0 && return nothing
    lo,ld=_model_occ_plane_plane_line(c.planes[first],c.planes[second])
    _dot3(ld,d)>0 || return nothing
    t0=_dot3(_arc_sub(pa,lo),ld);t1=_dot3(_arc_sub(pb,lo),ld)
    # An axis-parallel section is clipped in each face's own coordinates.
    # Projecting its rounded vertices directly loses the terminal ulp,
    # which can move every mesh node on the cut.
    axis=findfirst(x->abs(x)==1.0,ld)
    if axis!==nothing
        for i in (first,second)
            center=c.planes[i][1][axis]
            left,right=c.boxes[i]
            a,b=minmax(ld[axis]*(left[axis]-center),ld[axis]*(right[axis]-center))
            offset=ld[axis]*(lo[axis]-center)
            abs(a-offset-t0)<=tol && (t0=a-offset)
            abs(b-offset-t1)<=tol && (t1=b-offset)
        end
    end
    # A perpendicular section carries 1.5 times the 1e-7 shape tolerance.
    # Shared walls contribute coincident sections whose tolerances combine
    # in quadrature in the common edge.
    gap=abs(_dot3(c.planes[first][2],c.planes[second][2]))<=1e-12 ?
        sqrt(nfirst*nsecond*(1.5*_occ_confusion())^2) : 0.0
    return lo,ld,t0,t1,gap
end

# A face pcurve of a re-carried edge, on the edge's new parameter
# (t' = t + shift).
# A face's trace on scratch curve `ct`, whose edge is published, over that edge's
# own range: a scratch line without a record is traced over [0,1], and a line
# read back onto its operand's carrier starts elsewhere.
function _model_occ_boolean_shift_pc(pub::_ModelOCCBooleanPub,ct::Int,entry)
    rec=get(pub.sm.curve_geometry,ct,nothing)
    if rec===nothing || !hasproperty(rec,:occ)
        eid=pub.ids[(1,ct)]
        edge=haskey(pub.staged,eid) ? pub.staged[eid] : pub.kernel.shapes[eid]
        g=edge.geometry.geometry
        f=entry.fwd===nothing ? nothing :
            _occ_pcurve_record_range(entry.fwd,Float64(g.t0),Float64(g.t1))
        r=entry.rev===nothing ? nothing :
            _occ_pcurve_record_range(entry.rev,Float64(g.t0),Float64(g.t1))
        return (fwd=f,rev=r)
    end
    pub.carriers isa _ModelOCCBooleanCarriers || return entry
    shift=get(pub.carriers.shift,ct,0.0)
    shift==0.0 && return entry
    f=entry.fwd===nothing ? nothing : _occ_pcurve_reparam(entry.fwd,-shift,1.0)
    r=entry.rev===nothing ? nothing : _occ_pcurve_reparam(entry.rev,-shift,1.0)
    return (fwd=f,rev=r)
end

function _model_occ_boolean_id!(pub::_ModelOCCBooleanPub)
    pub.next_id=max(pub.next_id,pub.kernel.next_shape)
    pub.next_id<=typemax(UInt64)-1 || throw(ArgumentError(
        "$(pub.caller): OCC shape identity allocation overflow"))
    id=pub.next_id
    pub.next_id+=1
    return id
end

# Fresh-tag allocation draws on `cursor` alone: staging runs before any
# kernel mutation, so live `kernel.maxima` still holds pre-operation
# values — mixing it in would defeat the surviving-maximum seed the
# caller installs for volumes (index 6).
function _model_occ_boolean_tag!(pub::_ModelOCCBooleanPub,dim::Int)
    index=dim+3
    tag=pub.cursor[index]=pub.cursor[index]+1
    tag<=typemax(Int32) || throw(ArgumentError(
        "$(pub.caller): OCC entity tag allocation exceeds Int32"))
    return tag
end

# Per-dimension tag maxima once the removed operands `ids` are unbound.
# Upstream unbinds the removed inputs recursively — an entity a bound parent
# still uses stays — and recomputes every dimension's `maxTag` before it
# binds the result, so fresh tags continue from what is left: a difference
# that deletes both boxes numbers its faces, curves and points from 1 again,
# and t16's fragments are Surfaces 15–23, not 27–35. `kept` are the existing
# shapes the staged result re-binds; the simulation runs on a copy of the
# binding table. Live GModel entities the kernel has not bound (lazily bound
# `.geo` records) count as well.
function _model_occ_boolean_free_maxima(m::GeoModel,kernel,ids,
                                        kept::Set{UInt64})
    bindings=copy(kernel.bindings)
    gone=Set{Tuple{Int,Int}}()
    function drop(id)
        entry=get(kernel.shape_tags,id,nothing)
        (entry===nothing || entry in gone || id in kept) && return nothing
        _model_occ_shape_is_owned(kernel,id,bindings) && return nothing
        push!(gone,entry);delete!(bindings,entry)
        foreach(drop,kernel.shapes[id].children)
        return nothing
    end
    foreach(drop,ids)
    maxima=zeros(Int,6)
    for (d,t) in keys(bindings)
        maxima[d+3]=max(maxima[d+3],t)
    end
    for (d,store) in ((0,m.points),(1,m.curves),(2,m.surfaces),
                      (3,m.volumes),(-1,m.loops),(-2,m.surface_loops))
        for t in keys(store)
            ((d,t) in gone || (d,t) in kernel.removed) && continue
            maxima[d+3]=max(maxima[d+3],t)
        end
    end
    return maxima
end

# Existing kernel shapes a staged publication re-binds.
_model_occ_boolean_kept(pub)=Set{UInt64}(id for (_,_,id) in pub.planned
                                         if haskey(pub.kernel.shapes,id))

# Reuse rule mirroring upstream: an sm entity materialized from a kernel
# sub-shape that is still bound reuses the binding outright; anything else
# (modified source, engine-created) gets a fresh tag — modified operands'
# sub-shapes do not keep their tags under preserve-numbering.
function _model_occ_boolean_reuse(pub::_ModelOCCBooleanPub,dim::Int,s::Int)
    t=_model_occ_boolean_alias(pub,dim,s)
    kid=get(pub.matmap,(dim,t),UInt64(0))
    kid==0 && return UInt64(0)
    get(pub.kernel.shape_tags,kid,nothing)==(dim,t) || return UInt64(0)
    return kid
end

# A scratch curve's shape for matching an engine copy against the operand
# curve it reproduces: kind, end points and midpoint, rounded.
struct _OCCCurveSig
    kind::Symbol
    a::NTuple{3,Float64}
    b::NTuple{3,Float64}
    m::NTuple{3,Float64}
end

# A scratch face's curves (aligned with their signatures) and the sorted
# signatures that identify it.
struct _OCCFaceSig
    tag::Int
    kind::Symbol
    curves::Vector{Int}
    sigs::Vector{_OCCCurveSig}
    key::Vector{_OCCCurveSig}
    points::Vector{Int}
    coords::Vector{NTuple{3,Float64}}
end

_occ_r9(p)=(round(p[1];digits=9)+0.0,round(p[2];digits=9)+0.0,
            round(p[3];digits=9)+0.0)

function _occ_curve_sig(sm::GeoModel,c::Int)
    a,b=sm.curves[c]
    pa=_occ_r9(sm.points[a]);pb=_occ_r9(sm.points[b])
    kind=get(sm.curve_types,c,:line)
    crv,t0,t1=_brep_edge_curve(sm,c)
    pm=crv.kind===:degenerate ? pa : _occ_r9(_brep_curve_eval(crv,(t0+t1)/2))
    pa>pb && ((pa,pb)=(pb,pa))
    return _OCCCurveSig(kind,pa,pb,pm)
end

_occ_sig_less(x::_OCCCurveSig,y::_OCCCurveSig)=
    (x.kind,x.a,x.b,x.m)<(y.kind,y.a,y.b,y.m)

function _occ_face_sig(sm::GeoModel,s::Int)
    curves=Int[]
    for l in sm.surfaces[s], c in sm.loops[l]
        abs(c) in curves || push!(curves,abs(c))
    end
    sigs=_OCCCurveSig[_occ_curve_sig(sm,c) for c in curves]
    points=Int[]
    for c in curves, p in sm.curves[c]
        p in points || push!(points,p)
    end
    coords=NTuple{3,Float64}[_occ_r9(sm.points[p]) for p in points]
    return _OCCFaceSig(s,get(sm.surface_types,s,:plane),curves,sigs,
                       sort(sigs;lt=_occ_sig_less),points,coords)
end

function _occ_volume_face_sigs(sm::GeoModel,v::Int)
    out=_OCCFaceSig[]
    haskey(sm.volumes,v) || return out
    for sl in sm.volumes[v], f in sm.surface_loops[sl]
        any(x->x.tag==abs(f),out) || push!(out,_occ_face_sig(sm,abs(f)))
    end
    return out
end

# Whether a vertex of operand j's face coincides with another operand's own: the
# two become a new vertex, and the face around it a new face.
_occ_face_shares_vertices(o,j,osigs)=any(enumerate(osigs)) do (i,faces)
    i!=j && any(faces) do other
        any(enumerate(other.coords)) do (q,p)
            r=findfirst(==(p),o.coords)
            r!==nothing && o.points[r]!=other.points[q]
        end
    end
end

# Operand faces OpenCASCADE hands to the result unchanged and Gmsh never
# unbinds. booleanOperator walks the operands in order: one replaced by a
# single solid is unbound and that solid bound at its tag at once, so a
# later operand's face the solid holds survives that operand's unbinding,
# its edges and points with it (a box cut by a sphere inside it keeps the
# sphere's Surface 7, Curves 13-15 and Points 9-10, while the box's own
# faces, unbound first, number 8-13). An operand that is not removed keeps
# its shapes too. Returns `pub.desired` aliases (dim, scratch tag) => -tag.
function _occ_kept_operand_faces(sm::GeoModel,op::Symbol,in_tags::Vector{Int},
                                 osigs::Vector{Vector{_OCCFaceSig}},
                                 nobj::Int,removeObject::Bool,
                                 removeTool::Bool)
    alias=Dict{Tuple{Int,Int},Int}()
    union_kept=op===:union && !(removeObject && removeTool)
    (op===:difference || op===:fragments || union_kept) || return alias
    # A union can be published above both inputs. Only retained operands
    # contribute existing shapes, regardless of the result's volume tag.
    for (i,ti) in enumerate(union_kept ? keys(sm.booleans) : in_tags)
        (haskey(sm.volumes,ti) && haskey(sm.booleans,ti)) || continue
        for sl in sm.volumes[ti], f in sm.surface_loops[sl]
            s=abs(f)
            haskey(alias,(2,s)) && continue
            fs=_occ_face_sig(sm,s)
            for (j,_) in enumerate(in_tags)
                removed=j<=nobj ? removeObject : removeTool
                if union_kept
                    removed && continue
                else
                    j==i && continue
                    j>i || !removed || continue
                end
                k=findfirst(o->o.kind===fs.kind && o.key==fs.key,osigs[j])
                k===nothing && continue
                o=osigs[j][k]
                op===:fragments && _occ_face_shares_vertices(o,j,osigs) && continue
                if union_kept
                    # Rounded signatures alone can merge distinct nearby
                    # walls. Require a planar polygon with the same actual
                    # vertices and consistent bindings along shared edges.
                    fs.kind===:plane && all(c->c.kind===:line,fs.sigs) || continue
                    all(eachindex(fs.points)) do q
                        r=findfirst(==(fs.coords[q]),o.coords)
                        r===nothing && return false
                        p=fs.points[q];v=o.points[r]
                        sm.points[p]==sm.points[v] && get(alias,(0,p),-v)==-v
                    end || continue
                    all(eachindex(fs.curves)) do q
                        v=o.curves[findfirst(==(fs.sigs[q]),o.sigs)]
                        get(alias,(1,fs.curves[q]),-v)==-v
                    end || continue
                end
                alias[(2,s)]=-o.tag
                for (q,c) in enumerate(fs.curves)
                    r=findfirst(==(fs.sigs[q]),o.sigs)
                    r===nothing && continue
                    alias[(1,c)]=-o.curves[r]
                end
                for (q,p) in enumerate(fs.points)
                    r=findfirst(==(fs.coords[q]),o.coords)
                    r===nothing || (alias[(0,p)]=-o.points[r])
                end
                break
            end
        end
    end
    return alias
end

# The operand entity a fresh scratch entity stands for when OpenCASCADE
# keeps the operand's shape itself (`pub.desired[(dim,s)] == -t`, set by
# `_occ_kept_operand_faces`), else `s`.
function _model_occ_boolean_alias(pub::_ModelOCCBooleanPub,dim::Int,s::Int)
    d=get(pub.desired,(dim,s),0)
    return d<0 ? -d : s
end

# A reused shape keeps its existing kernel binding — but staging runs
# before the unbind phase, so a reused sub-shape of an operand that is
# about to be unbound still looks bound here. Plan an idempotent re-bind
# of its existing record so the bind phase restores whatever the operand
# unbind cleared (a no-op when the binding survived).
function _model_occ_boolean_keep!(pub::_ModelOCCBooleanPub,dim::Int,s::Int,
                                  kid::UInt64)
    haskey(pub.staged,kid) && return nothing
    pub.staged[kid]=pub.kernel.shapes[kid]
    # Recursive operand removal can unbind a reused face's entire subtree.
    # Restore every existing descendant binding before restoring its parent.
    for child in pub.kernel.shapes[kid].children
        dimension,tag=pub.kernel.shape_tags[child]
        _model_occ_boolean_keep!(pub,dimension,tag,child)
    end
    push!(pub.planned,(dim,s,kid))
    return nothing
end

# The engine can emit a split corner a few ulps off the position its
# siblings store exactly (typed-input section arithmetic differs from
# the untyped path). A face holding both readings is a few-ulps
# non-planar and the exact `orient3` checks then refuse it on the next
# materialization. Snap a fresh vertex's stored coordinates to a
# deterministic canonical — the lexicographically smallest coincident
# bound vertex, else the smallest coincident staged one — so every
# member of a dust cluster lands on the same bitwise value. Bound
# vertices are canonical candidates too, which keeps dirty engine
# output from ever entering the registry: no dusty bound vertex means
# all later snaps agree.
function _model_occ_boolean_snap_vertex(pub::_ModelOCCBooleanPub,
                                        p::NTuple{3,Float64})
    atol=1e-11*max(1.0,abs(p[1]),abs(p[2]),abs(p[3]))
    # bound vertices are already committed registry geometry — a dusty
    # staged candidate must never win over them, or both coordinates end
    # up referenced by one face and exact coplanarity checks fail
    best=nothing
    for ((d,_),bid) in pub.kernel.bindings
        d==0 || continue
        c=pub.kernel.shapes[bid].geometry.point
        (abs(p[1]-c[1])<=atol && abs(p[2]-c[2])<=atol &&
         abs(p[3]-c[3])<=atol) || continue
        (best===nothing || c<best) && (best=c)
    end
    best===nothing || return best
    for sh in values(pub.staged)
        sh.dimension==0 || continue
        c=sh.geometry.point
        (abs(p[1]-c[1])<=atol && abs(p[2]-c[2])<=atol &&
         abs(p[3]-c[3])<=atol) || continue
        (best===nothing || c<best) && (best=c)
    end
    return best===nothing ? p : best
end

# The mesh size of bound OpenCASCADE vertices (`MeshSize` of a `.geo` file):
# a Boolean keeps an operand's vertex, and with it the size, where the vertex
# survives.
function _model_occ_set_vertex_sizes!(m::GeoModel,points::Vector{Int},
                                      size::Float64)
    kernel=m.occ_kernel
    for t in points
        id=get(kernel.bindings,(0,t),nothing)
        id===nothing && continue
        shape=kernel.shapes[id]
        kernel.shapes[id]=_ModelOCCShape(0,merge(shape.geometry,
            (mesh_size=size,)),shape.children)
    end
    return nothing
end

# The bound operand vertex at `p` that a curve outside the operands holds
# (it survives their removal), or 0.
function _model_occ_boolean_kept_vertex(pub::_ModelOCCBooleanPub,
                                        p::NTuple{3,Float64})
    tol3=1e-12*max(1.0,abs(p[1]),abs(p[2]),abs(p[3]))
    kernel=pub.kernel
    for ((d,_),okid) in pub.matmap
        d==0 || continue
        q=kernel.shapes[okid].geometry.point
        max(abs(q[1]-p[1]),abs(q[2]-p[2]),abs(q[3]-p[3]))<=tol3 || continue
        haskey(kernel.shape_tags,okid) || continue
        for ((cd,ct),cid) in kernel.bindings
            cd==1 || continue
            get(pub.matmap,(1,ct),UInt64(0))==cid && continue
            okid in kernel.shapes[cid].children && return okid
        end
    end
    return UInt64(0)
end

# A rebound curve reserves the endpoints before their tags are assigned.
# Project them onto the same carriers used by the later vertex sweep.
_model_occ_boolean_fresh_point(pub,s)=_model_occ_boolean_snap_vertex(pub,
    _model_occ_boolean_exact_point(pub,pub.sm.points[s]))
function _model_occ_boolean_point_of(pub::_ModelOCCBooleanPub,id::UInt64,s::Int)
    haskey(pub.staged,id) && return pub.staged[id].geometry.point
    haskey(pub.kernel.shapes,id) && return pub.kernel.shapes[id].geometry.point
    return _model_occ_boolean_fresh_point(pub,s)
end

function _model_occ_boolean_vertex!(pub::_ModelOCCBooleanPub,s::Int,caller)
    skey=(0,s)
    haskey(pub.ids,skey) && return pub.ids[skey]
    kid=_model_occ_boolean_reuse(pub,0,s)
    if kid!=0
        _model_occ_boolean_keep!(pub,0,_model_occ_boolean_alias(pub,0,s),kid)
        pub.ids[skey]=kid
        return kid
    end
    kept=_model_occ_boolean_kept_vertex(pub,pub.sm.points[s])
    if kept!=0
        # an operand vertex that another shape still holds stays that
        # vertex (OpenCASCADE keeps the TShape): a loft's corners shared
        # with its section wires keep their tags through a fragment
        _model_occ_boolean_keep!(pub,0,pub.kernel.shape_tags[kept][2],kept)
        pub.ids[skey]=kept
        return kept
    end
    id=_model_occ_boolean_id!(pub)
    _model_occ_boolean_vertex_stage!(pub,s,id)
    return id
end

# A vertex whose shape id is handed out before its tag: Gmsh binds the
# vertices of an edge rebound 1:1 (`_bind(..., recursive=false)`) and the
# isolated internal vertices of a face or solid only in `_multiBind`'s last
# (vertex) sweep, after every fresh edge. Such an id sits in `pub.ids` with
# no staged record; an edge staged recursively stages it on the spot.
_model_occ_boolean_vertex_reserved(pub::_ModelOCCBooleanPub,id::UInt64)=
    !haskey(pub.staged,id) && !haskey(pub.kernel.shapes,id)

function _model_occ_boolean_vertex_reserve!(pub::_ModelOCCBooleanPub,s::Int)
    skey=(0,s)
    haskey(pub.ids,skey) && return pub.ids[skey]
    kid=_model_occ_boolean_reuse(pub,0,s)
    if kid!=0
        _model_occ_boolean_keep!(pub,0,s,kid)
        pub.ids[skey]=kid
        return kid
    end
    id=_model_occ_boolean_id!(pub)
    pub.ids[skey]=id
    return id
end

function _model_occ_boolean_vertex_stage!(pub::_ModelOCCBooleanPub,s::Int,
                                          id::UInt64)
    skey=(0,s)
    tag=_model_occ_boolean_tag!(pub,0)
    kid=get(pub.matmap,skey,UInt64(0))
    mesh_size=kid==0 ? get(pub.sm.point_size,s,0.0) :
        pub.kernel.shapes[kid].geometry.mesh_size
    if mesh_size<=0.0 && kid==0
        # a fresh vertex at an operand vertex is that vertex in OpenCASCADE
        # (the same shape), and keeps its mesh size: baffles.geo's box
        # corners stay at 0.2 through the fragment
        p=pub.sm.points[s]
        tol3=1e-12*max(1.0,abs(p[1]),abs(p[2]),abs(p[3]))
        for ((d,_),okid) in pub.matmap
            d==0 || continue
            g=pub.kernel.shapes[okid].geometry
            g.mesh_size>0.0 || continue
            q=g.point
            max(abs(q[1]-p[1]),abs(q[2]-p[2]),abs(q[3]-p[3]))<=tol3 &&
                (mesh_size=g.mesh_size;break)
        end
    end
    pub.staged[id]=_ModelOCCShape(0,
        (point=_model_occ_boolean_fresh_point(pub,s),
        mesh_size=mesh_size),UInt64[])
    push!(pub.planned,(0,tag,id))
    pub.ids[skey]=id
    return id
end

# Stage a reserved vertex now (no-op for a staged or kept one).
function _model_occ_boolean_vertex_finalize!(pub::_ModelOCCBooleanPub,s::Int)
    id=get(pub.ids,(0,s),UInt64(0))
    id==0 && return _model_occ_boolean_vertex!(pub,s,pub.caller)
    _model_occ_boolean_vertex_reserved(pub,id) &&
        _model_occ_boolean_vertex_stage!(pub,s,id)
    return id
end

# Remap a face record's `pcurves` keys from scratch curve tags to kernel
# edge tags (degenerate edges embed the record in their `face` field).
function _model_occ_boolean_remap_face(pub::_ModelOCCBooleanPub,face,caller)
    haskey(face,:pcurves) || return face
    pcs=Dict{Int,NamedTuple}()
    for (ct,pc) in face.pcurves
        _model_occ_boolean_edge!(pub,ct,caller)
        pcs[pub.ktags[(1,ct)]]=_model_occ_boolean_shift_pc(pub,ct,
            _brep_pc_slot(pc))
    end
    return merge(face,(pcurves=pcs,))
end

# Whether the edge from scratch Point `a` to `b` is an operand box's edge kept
# whole — a `primitive=:box` kernel line with the same two end points — and
# traversed in the box's own direction; the engine rebuilds every result edge,
# so the match is by the end points. An end point that two operands' vertices
# share is a new vertex, and the edge a new one (Gmsh 4.15.2: the points of the
# wall between two touching boxes are numbered 5 at its bottom, 6 at its top).
function _model_occ_boolean_box_edge(pub::_ModelOCCBooleanPub,a::Int,b::Int)
    pa=pub.sm.points[a];pb=pub.sm.points[b]
    for ((d,_),kid) in pub.matmap
        d==1 || continue
        shape=pub.kernel.shapes[kid]
        hasproperty(shape.geometry,:geometry) && length(shape.children)==2 ||
            continue
        g=shape.geometry.geometry
        # a sphere's seam (a half meridian from pole to pole) is a
        # BRepPrim edge as well: compsolid2.geo numbers the north pole of
        # the sphere's piece before its south pole
        seam=get(g,:occ,nothing)===:circle && hasproperty(g,:t0) &&
            hasproperty(g,:t1) && abs(abs(g.t1-g.t0)-pi)<=1e-12
        (get(g,:primitive,nothing)===:box || seam) || continue
        p1=pub.kernel.shapes[shape.children[1]].geometry.point
        p2=pub.kernel.shapes[shape.children[2]].geometry.point
        p1==pa && p2==pb || continue
        return !any(pub.matmap) do ((d0,_),vertex)
            d0==0 && !(vertex in shape.children) &&
                any(q->_b3dist(pub.kernel.shapes[vertex].geometry.point,q)<=_occ_confusion(),(pa,pb))
        end
    end
    return false
end

# `rebind` > 0 stages the edge at that tag without binding its vertices
# (upstream's 1:1 `_bind(shape, dim, tag, false)`): they are reserved for the
# vertex sweep.
function _model_occ_boolean_edge!(pub::_ModelOCCBooleanPub,s::Int,caller;
                                  rebind::Int=0,rev::Bool=false)
    skey=(1,s)
    haskey(pub.ids,skey) && return pub.ids[skey]
    kid=rebind==0 ? _model_occ_boolean_reuse(pub,1,s) : UInt64(0)
    if kid!=0
        t=_model_occ_boolean_alias(pub,1,s)
        _model_occ_boolean_keep!(pub,1,t,kid)
        pub.ids[skey]=kid
        pub.ktags[skey]=t
        return kid
    end
    a,b=pub.sm.curves[s]
    # Untyped-default materialization leaves :line records empty; the
    # kernel edge they came from carries the verbatim record to publish.
    g=get(pub.sm.curve_geometry,s,nothing)
    # Gmsh binds an edge's vertices in the order its TShape lists them. A
    # Boolean keeps an untouched edge of a box, and `BRepPrim_GWedge` lists
    # the end vertex first (the box's own Point 1 is its zmax corner):
    # box_cut_cyl numbers (0,0,2) Point 1. A split edge lists its start, and
    # so does one the operation rebuilt because a vertex of it is shared with
    # another operand; the mixed-operand materializer decides that (`vrev`),
    # otherwise the edge is matched to a box edge by its end points.
    vrev=if g!==nothing && haskey(g,:vrev)
        v=g.vrev
        g=Base.structdiff(g,(vrev=true,))
        v
    else
        _model_occ_boolean_box_edge(pub,a,b)
    end
    # the low-dimensional fragment republishes kernel faces: an edge bound
    # from a wire that uses it reversed numbers its end vertex first (the
    # use's start); an edge rebound 1:1 leaves its vertices to the vertex
    # sweep
    haskey(pub.desired,_LD_USE_ORDER) && (vrev=rev)
    if rebind!=0
        aid=_model_occ_boolean_vertex_reserve!(pub,a)
        bid=_model_occ_boolean_vertex_reserve!(pub,b)
    elseif vrev
        bid=_model_occ_boolean_vertex_finalize!(pub,b)
        aid=_model_occ_boolean_vertex_finalize!(pub,a)
    else
        aid=_model_occ_boolean_vertex_finalize!(pub,a)
        bid=_model_occ_boolean_vertex_finalize!(pub,b)
    end
    if g===nothing
        kid=get(pub.matmap,(1,s),UInt64(0))
        if kid==0
            pa=pub.sm.points[a];pb=pub.sm.points[b]
            dl=sqrt((pb[1]-pa[1])^2+(pb[2]-pa[2])^2+(pb[3]-pa[3])^2)
            g=(occ=:line,origin=pa,
               dir=((pb[1]-pa[1])/dl,(pb[2]-pa[2])/dl,
                    (pb[3]-pa[3])/dl),t0=0.0,t1=dl)
        else
            g=pub.kernel.shapes[kid].geometry.geometry
        end
    end
    if get(g,:occ,nothing)===:line && hasproperty(g,:origin)
        pa=_model_occ_boolean_point_of(pub,aid,a)
        pb=_model_occ_boolean_point_of(pub,bid,b)
        carrier=_model_occ_boolean_line_carrier(pub,g,pa,pb)
        if carrier!==nothing
            lo,ld,t0,t1,gap=carrier
            if t0<t1
                _model_occ_boolean_carriers(pub).shift[s]=t0-g.t0
                g=merge(g,(origin=lo,dir=ld,t0=t0,t1=t1))
                gap>0 && (g=merge(g,(section_gap=gap,)))
            end
        end
    end
    id=_model_occ_boolean_id!(pub)
    tag=rebind==0 ? _model_occ_boolean_tag!(pub,1) : rebind
    # publish the id BEFORE the face remap descends: a degenerate edge's
    # `face` record carries the adopting face's pcurve table keyed by that
    # face's edges — the degenerate edge itself included — so the remap's
    # per-key `edge!` calls re-enter this function for `s`. With the id
    # already registered the re-entry returns it verbatim and the pcurve
    # key resolves through `ktags` below; without it the recursion never
    # terminates.
    pub.ids[skey]=id;pub.ktags[skey]=tag
    haskey(g,:face) && (g=merge(g,(face=_model_occ_boolean_remap_face(
        pub,g.face,caller),)))
    pub.staged[id]=_ModelOCCShape(1,(kind=get(pub.sm.curve_types,s,:line),
        geometry=g),UInt64[aid,bid])
    push!(pub.planned,(1,tag,id))
    return id
end

# A wire's signed loop stores the kernel traversal for outer wires and its
# negated reversal for hole wires (the materializer's hole convention — the
# transform is an involution). Wires and shells are internal (-1/-2) shapes
# and always bind fresh, matching upstream's `maxTag` allocation.
function _model_occ_boolean_wire!(pub::_ModelOCCBooleanPub,loop_tag::Int,
                                  hole::Bool,caller;stored_rev::Bool=false,
                                  store::Union{Nothing,Vector{Int}}=nothing)
    signed=pub.sm.loops[loop_tag]
    seq=hole ? Int[-s for s in Iterators.reverse(signed)] : signed
    # a wire the face builder collected anew binds in its stored order
    # (`_brep_regular_store`)
    if store!==nothing
        for c in store
            _model_occ_boolean_edge!(pub,c,caller)
        end
    end
    # OpenCASCADE stores the wire of a solid's face (a box's, or one its
    # Boolean builds) as the chain's first edge, then the rest backwards;
    # Gmsh lists the chain (ShapeFix_Wire reorders it) but numbers fresh
    # edges in stored order: a box face reads -1,4,3,-2 over edges bound
    # 1,2,3,4. A sheet's wire is stored as its chain.
    # (the low-dimensional fragment republishes kernel faces, whose edges
    # number their vertices from the use's start: `_LD_USE_ORDER`)
    userev=haskey(pub.desired,_LD_USE_ORDER)
    if stored_rev && length(seq)>2
        _model_occ_boolean_edge!(pub,abs(seq[1]),caller;
                                 rev=userev && seq[1]<0)
        for k in length(seq):-1:2
            _model_occ_boolean_edge!(pub,abs(seq[k]),caller;
                                     rev=userev && seq[k]<0)
        end
    end
    uses=Tuple{UInt64,Bool}[]
    for sc in seq
        eid=_model_occ_boolean_edge!(pub,abs(sc),caller;rev=userev && sc<0)
        rev=sc<0
        kept=_model_occ_boolean_alias(pub,1,abs(sc))
        if kept!=abs(sc) && haskey(pub.sm.curves,kept)
            a,b=pub.sm.curves[kept]
            start=first(pub.sm.curves[abs(sc)])
            a!=b && _model_occ_boolean_alias(pub,0,start)==b && (rev=!rev)
        end
        push!(uses,(eid,rev))
    end
    id=_model_occ_boolean_id!(pub)
    tag=_model_occ_boolean_tag!(pub,-1)
    pub.staged[id]=_ModelOCCShape(-1,(uses=uses,),
        UInt64[u[1] for u in uses])
    push!(pub.planned,(-1,tag,id))
    return id
end

# Newell normal (unnormalized) + sample centroid of a scratch wire's 3D
# traversal. The face's natural normal is the wire's winding normal —
# `_brep_wire_pts` and the BRep area vector follow the same traversal. The
# engine's fitted `axis` can disagree with it.
function _model_occ_boolean_wire_normal(sm::GeoModel,loop_tag::Int)
    pts=_brep_wire_pts(sm,loop_tag)
    c=(0.0,0.0,0.0)
    for p in pts
        c=c.+p
    end
    return BRep._newell_normal(pts),c./length(pts)
end

# 3-D sample points of a scratch wire's traversal, dense along curved edges:
# the interior probes below are polygon tests, and a closed circle sampled
# at four points put a "point inside the outer wire" of an annulus inside
# its hole (boolean.geo: the box face around a cylinder).
function _model_occ_boolean_wire_pts(sm::GeoModel,loop_tag::Int)
    pts=NTuple{3,Float64}[]
    for ce in sm.loops[loop_tag]
        a,b=sm.curves[abs(ce)]
        curve,t0,t1=_brep_edge_curve(sm,abs(ce))
        push!(pts,sm.points[ce>0 ? a : b])
        curve.kind in (:line,:degenerate) && continue
        k=a==b ? 32 : 16
        for i in 1:k-1
            s=i/k
            t=ce>0 ? t0+(t1-t0)*s : t1-(t1-t0)*s
            push!(pts,_brep_curve_eval(curve,t))
        end
    end
    return pts
end

# 3-D points strictly inside a scratch face's outer wire (and outside
# its hole wires) plus the face's unit winding normal. Concave faces put
# the polygon centroid outside the polygon, so candidates are edge
# midpoints nudged along the in-plane perpendicular until the projected
# point-in-polygon test accepts one.
# Every accepted interior probe candidate of a scratch face (edge-midpoint
# nudges first, wire centroid last) — `face_rev` walks the list because one
# candidate can sit where the face is not a true boundary (e.g. a result
# face region covered by another kept piece of the same solid), giving
# inside-inside on both offset sides.
function _model_occ_boolean_face_probe_cands(sm::GeoModel,stag::Int,caller)
    loops=sm.surfaces[stag]
    nw,cw=_model_occ_boolean_wire_normal(sm,loops[1])
    L=sqrt(_dot3(nw,nw))
    L==0.0 && throw(ErrorException(
        "$caller: degenerate wire on Surface[$stag] " *
        "(loop $(loops[1]): $(sm.loops[loops[1]]))"))
    n=(nw[1]/L,nw[2]/L,nw[3]/L)
    k=argmax(abs.(collect(n)))
    pr=k==3 ? (1,2) : k==2 ? (1,3) : (2,3)
    outer=_model_occ_boolean_wire_pts(sm,loops[1])
    ox=[p[pr[1]] for p in outer];oy=[p[pr[2]] for p in outer]
    oidx=collect(1:length(outer))
    wpts=copy(outer)
    holes=map(loops[2:end]) do lp
        h=_model_occ_boolean_wire_pts(sm,lp)
        append!(wpts,h)
        ([p[pr[1]] for p in h],[p[pr[2]] for p in h],collect(1:length(h)))
    end
    function inside(q)
        _point_in_polygon(q[pr[1]],q[pr[2]],ox,oy,oidx) || return false
        for (hx,hy,indices) in holes
            _point_in_polygon(q[pr[1]],q[pr[2]],hx,hy,indices) && return false
        end
        return true
    end
    cands=NTuple{3,Float64}[]
    for (i,p) in enumerate(outer)
        q=outer[mod1(i+1,length(outer))]
        e=(q[1]-p[1],q[2]-p[2],q[3]-p[3])
        el=sqrt(_dot3(e,e));el==0.0 && continue
        perp=_b3cross(n,(e[1]/el,e[2]/el,e[3]/el))
        mid=((p[1]+q[1])/2,(p[2]+q[2])/2,(p[3]+q[3])/2)
        for sgn in (1.0,-1.0),sc in (1e-3,1e-4,1e-5)
            cand=mid.+sgn*sc*el.*perp
            inside(cand) && push!(cands,cand)
        end
    end
    inside(cw) && push!(cands,cw)
    # chord midpoints across the outer wire reach the middle of the face
    no=length(outer)
    for i in 1:no
        q=outer[mod1(i+div(no,2),no)]
        mid=((outer[i][1]+q[1])/2,(outer[i][2]+q[2])/2,(outer[i][3]+q[3])/2)
        inside(mid) && push!(cands,mid)
    end
    isempty(cands) && throw(ErrorException(
        "$caller: no interior probe on boolean result face"))
    # farthest from the wires first: a probe a nudge off an edge reads the
    # neighbouring face's trim on its ray, where a STEP edge lies off its
    # pcurve (component8.step cut by a plane oriented the cut face into
    # both pieces)
    clear=Vector{Float64}(undef,length(cands))
    for (k,c) in enumerate(cands)
        d=Inf
        for p in wpts
            d=min(d,(c[1]-p[1])^2+(c[2]-p[2])^2+(c[3]-p[3])^2)
        end
        clear[k]=d
    end
    cands=cands[sortperm(clear;rev=true)]
    return cands,n
end

# Reprojection as a circle is exact only for orthonormal, coplanar
# frames. Keep the supplied trace for skew or scaled imported geometry.
function _model_occ_boolean_rim_trace(g,eg)
    for frame in (g,eg)
        abs(_b3dot(frame.X,frame.X)-1)<=1e-12 &&
        abs(_b3dot(frame.Y,frame.Y)-1)<=1e-12 &&
        abs(_b3dot(frame.X,frame.Y))<=1e-12 || return nothing
    end
    n=_b3cross(g.X,g.Y)
    abs(_b3dot(n,eg.X))<=1e-12 && abs(_b3dot(n,eg.Y))<=1e-12 &&
        abs(_b3dot(n,_b3(eg.center,g.center)))<=_BREP_TOL || return nothing
    return _brep_pc_circ_on_plane(g,eg.center,_b3cross(eg.X,eg.Y),eg.X,eg.r)
end

function _model_occ_boolean_face!(pub::_ModelOCCBooleanPub,s::Int,caller;
                                  stored_rev::Bool=false)
    skey=(2,s)
    haskey(pub.ids,skey) && return pub.ids[skey]
    desired=get(pub.desired,skey,0)
    kid=desired<=0 ? _model_occ_boolean_reuse(pub,2,s) : UInt64(0)
    if kid!=0
        t=_model_occ_boolean_alias(pub,2,s)
        _model_occ_boolean_keep!(pub,2,t,kid)
        pub.ids[skey]=kid
        pub.ktags[skey]=t
        return kid
    end
    desired<0 && (desired=0)
    children=UInt64[]
    g=get(pub.sm.surface_geometry,s,nothing)
    wstore=g!==nothing && haskey(g,:wstore) ? g.wstore : nothing
    wstore===nothing || (g=Base.structdiff(g,(wstore=0,)))
    for (index,loop_tag) in enumerate(pub.sm.surfaces[s])
        push!(children,_model_occ_boolean_wire!(pub,loop_tag,index>1,caller;
            stored_rev=stored_rev,store=index==1 ? wstore : nothing))
    end
    # Untyped-default materialization leaves :plane records empty; the
    # kernel face they came from carries the verbatim record to publish.
    if g===nothing
        kid=get(pub.matmap,(2,s),UInt64(0))
        kid==0 && throw(ErrorException(
            "$caller: boolean result face lacks a geometry record"))
        g=pub.kernel.shapes[kid].geometry.geometry
    end
    source_plane=haskey(g,:src_face)
    if source_plane
        # a rebuilt plane face keeps its source's frame
        skid=get(pub.matmap,(2,g.src_face),UInt64(0))
        g2=nothing
        if skid!=0
            kg=pub.kernel.shapes[skid].geometry.geometry
            get(kg,:occ,nothing)===:plane && haskey(g,:pcurves) &&
                (g2=_brep_source_frame(g,kg))
        end
        g=g2===nothing ? Base.structdiff(g,(src_face=0,)) : g2
    end
    if haskey(g,:pcurves)
        pcs=Dict{Int,NamedTuple}()
        linear=source_plane && get(g,:occ,nothing)===:plane && haskey(g,:uvb) &&
            !isempty(g.pcurves) && all(values(g.pcurves)) do pc
                entry=_brep_pc_slot(pc)
                hasproperty(entry.fwd,:lin2d) && entry.rev===nothing
            end
        umin=vmin=Inf;umax=vmax=-Inf
        for (ct,pc) in g.pcurves
            eid=_model_occ_boolean_edge!(pub,ct,caller)
            entry=_model_occ_boolean_shift_pc(pub,ct,
                _brep_pc_slot(pc))
            if get(g,:occ,nothing)===:plane
                edge=haskey(pub.staged,eid) ? pub.staged[eid] : pub.kernel.shapes[eid]
                eg=edge.geometry.geometry
                # A coincident rim can be retained from the opposite
                # operand with a different start angle or direction.
                # Reconstruct the trace in the published edge's frame.
                if get(eg,:occ,nothing)===:circle && entry.rev===nothing &&
                        hasproperty(first(_brep_pc_unneg(entry.fwd)),:circ2d)
                    exact=_model_occ_boolean_rim_trace(g,eg)
                    exact===nothing || (entry=(fwd=exact,rev=nothing))
                end
            end
            if linear
                # The scratch face's UV box predates the final line ranges.
                # A linear trace has its extrema at the first and last of
                # FillBndBox's 20 samples. Keep the separate multiply and add.
                if eg.occ===:line
                    # Project the retained line itself. Its constant
                    # coordinate can differ from the rounded scratch edge.
                    entry=(fwd=_model_occ_plane_pcurve(eg,g.center,g.X,g.Y),rev=nothing)
                end
                step=(eg.t1-eg.t0)/19
                for t in (eg.t0,eg.t0+19*step)
                    u,v=_occ_pcurve_d0(entry.fwd,t)
                    umin=min(umin,u);umax=max(umax,u)
                    vmin=min(vmin,v);vmax=max(vmax,v)
                end
            end
            pcs[pub.ktags[(1,ct)]]=entry
        end
        g=merge(g,(pcurves=pcs,))
        linear && (g=merge(g,(uvb=([umin,vmin],[umax,vmax]),)))
    end
    # The kernel face's `axis` is its natural normal — the wire's winding
    # direction — but the engine's record carries only a plane fit that
    # can disagree with the wire. When it does, flip `axis` to the
    # winding normal and toggle `reversed` so the surface parameter
    # normal (X×Y, unchanged) still round-trips the face normal.
    kind=get(pub.sm.surface_types,s,:plane)
    if kind===:plane && haskey(g,:axis)
        nw,_=_model_occ_boolean_wire_normal(pub.sm,pub.sm.surfaces[s][1])
        _dot3(nw,g.axis)<0 &&
            (g=merge(g,(axis=(.-g.axis),reversed=!get(g,:reversed,false))))
    end
    id=_model_occ_boolean_id!(pub)
    tag=desired==0 ? _model_occ_boolean_tag!(pub,2) : desired
    record=(kind=get(pub.sm.surface_types,s,:plane),geometry=g)
    # Internal vertices of the face (OpenCASCADE's `TopAbs_INTERNAL`): the
    # points where another shape's vertex touches it. They are no children
    # of the face; `synchronize` embeds the ones that are still bound.
    internal=UInt64[]
    for (dimension,e) in get(pub.sm.embeds,(2,s),())
        dimension==0 && push!(internal,_model_occ_boolean_vertex!(pub,e,caller))
        # A sheet's cut line also has a trace on the wall it crosses.
        # Evaluating that trace avoids adding the line origin in world
        # coordinates and subtracting the plane origin afterwards.
        if dimension==1
            eid=_model_occ_boolean_edge!(pub,e,caller)
            push!(internal,eid)
            if get(g,:occ,nothing)===:plane && haskey(g,:pcurves)
                edge=haskey(pub.staged,eid) ? pub.staged[eid] : pub.kernel.shapes[eid]
                eg=edge.geometry.geometry
                if eg.occ===:line
                    pc=_model_occ_plane_pcurve(eg,g.center,g.X,g.Y)
                    g.pcurves[pub.ktags[(1,e)]]=(fwd=pc,rev=nothing)
                end
            end
        end
    end
    isempty(internal) || (record=merge(record,(internal=internal,)))
    pub.staged[id]=_ModelOCCShape(2,record,children)
    push!(pub.planned,(2,tag,id))
    pub.ids[skey]=id;pub.ktags[skey]=tag
    return id
end

# Whether the scratch face `stag` is used reversed in the result solid
# `sv`. The engine's surface-loop signs track provenance (which operand
# use a piece came from), not a consistent outward orientation — under
# untyped-default materialization the record axes don't reflect it
# either — so the use direction is measured directly: a probe offset
# along the outer wire's winding normal lands inside the solid exactly
# when that normal points into it. A single interior sample can sit
# where the face is not a true outer boundary (a piece of the same solid
# covers it on both sides — inside-inside answers); walk every accepted
# wire-interior candidate before declaring the face unorientable.
function _model_occ_boolean_face_rev(pub::_ModelOCCBooleanPub,stag::Int,
                                     sv::NamedTuple,diag::Float64,
                                     sm_rev::Bool,caller)
    get(pub.sm.surface_types,stag,:plane)===:plane || return sm_rev
    cands,n=_model_occ_boolean_face_probe_cands(pub.sm,stag,caller)
    saw_in=false
    for c in cands
        previous=0.0
        for scale in (1e-6,1e-7,1e-8)
            # Keep the probe outside the classifier boundary band.
            ε=max(scale*diag,8*_BREP_TOL)
            ε==previous && break
            previous=ε
            pin=_brep_point_side(sv,c.+ε.*n,_BREP_TOL)
            pout=_brep_point_side(sv,c.-ε.*n,_BREP_TOL)
            pin===true && pout===false && return true
            pin===false && pout===true && return false
            pin===pout===true && (saw_in=true)
        end
    end
    # Every decisive candidate read inside on both sides — the face is
    # covered everywhere it was sampled: it is interior to the solid
    # (like a shared wall between two kept cells, or a boundary piece
    # engulfed by the partner operand's material). sm_rev's provenance
    # sign is the best available answer. Both-outside (and a mix with no
    # inside-inside at all) stays a hard failure — the face does not
    # touch the result volume and something upstream is broken.
    saw_in ||
        throw(ErrorException("$caller: cannot orient boolean result face"))
    return sm_rev
end

# Set a freshly staged face's `reversed` so its normal points out of the solid
# whose shell uses it. On a plane (normal X×Y, negated when reversed) `axis` is
# the wire's winding normal and `rev` this use's reversal against it; the axis,
# and with it every measure, is untouched. On a curved face `rev` refers to the
# natural normal, such as the one of a drilled hole's wall into the material.
function _model_occ_boolean_orient_face!(pub::_ModelOCCBooleanPub,fid,
                                         rev::Bool)
    shape=pub.staged[fid]
    rec=shape.geometry
    g=rec.geometry
    kind=get(g,:occ,nothing)
    want=if kind===:plane
        hasproperty(g,:axis) && hasproperty(g,:X) && hasproperty(g,:Y) || return nothing
        out=rev ? (.-g.axis) : g.axis
        _dot3(_occ_cross(g.X,g.Y),out)<0
    elseif kind===nothing
        return nothing
    else
        rev
    end
    get(g,:reversed,false)==want && return nothing
    pub.staged[fid]=_ModelOCCShape(shape.dimension,
        merge(rec,(geometry=merge(g,(reversed=want,)),)),shape.children)
    return nothing
end

# `whole` is given for a solid that is an operand's only image, and collects the
# faces such solids have oriented: they go before the solids published earlier
# (Gmsh 4.15.2: a ball fragmented with the box around it keeps its normal).
function _model_occ_boolean_shell!(pub::_ModelOCCBooleanPub,sl::Int,
                                   sv::NamedTuple,diag::Float64,caller;whole=nothing)
    uses=Tuple{UInt64,Bool}[]
    for sf in pub.sm.surface_loops[sl]
        stag=abs(sf)
        fresh=!haskey(pub.ids,(2,stag))
        fid=_model_occ_boolean_face!(pub,stag,caller;stored_rev=true)
        # A retained face may have a wire wound opposite to the scratch
        # copy. Orient the shell against the wire that will be published.
        kept=_model_occ_boolean_alias(pub,2,stag)
        wire_face=haskey(pub.sm.surfaces,kept) ? kept : stag
        rev=_model_occ_boolean_face_rev(pub,wire_face,sv,diag,sf<0,caller)
        # A new face takes its orientation from the first solid using it
        # (Gmsh 4.15.2: frag_boxes' inner wall, box 2's x = 0.5 face,
        # points out of the left region, +x)
        # A face that existed before is its operand's, normal included.
        settles=!haskey(pub.kernel.shapes,fid) &&
            (fresh || (whole!==nothing && !(fid in whole)))
        settles && kept==stag && haskey(pub.staged,fid) &&
            _model_occ_boolean_orient_face!(pub,fid,rev)
        whole===nothing || push!(whole,fid)
        push!(uses,(fid,rev))
    end
    id=_model_occ_boolean_id!(pub)
    tag=_model_occ_boolean_tag!(pub,-2)
    pub.staged[id]=_ModelOCCShape(-2,(uses=uses,),
        UInt64[u[1] for u in uses])
    push!(pub.planned,(-2,tag,id))
    return id
end

# Publish one scratch volume's shape tree at kernel tag `ktag`.
function _model_occ_boolean_solid!(pub::_ModelOCCBooleanPub,v::Int,
                                   ktag::Int,caller;whole=nothing)
    children=UInt64[]
    sv=_brep_extract(pub.sm,v,caller)
    lo=ntuple(i->minimum(p[i] for p in sv.pts),3)
    hi=ntuple(i->maximum(p[i] for p in sv.pts),3)
    diag=sqrt((hi[1]-lo[1])^2+(hi[2]-lo[2])^2+(hi[3]-lo[3])^2)
    diag==0.0 && (diag=1.0)
    for sl in pub.sm.volumes[v]
        push!(children,_model_occ_boolean_shell!(pub,sl,sv,diag,caller;whole))
    end
    prim=nothing
    rec=get(pub.sm.cylinders,v,nothing)
    rec!==nothing && (prim=(occ=:cylinder,record=rec))
    rec===nothing && (rec=get(pub.sm.spheres,v,nothing))
    rec!==nothing && prim===nothing && (prim=(occ=:sphere,record=rec))
    rec===nothing && (rec=get(pub.sm.cones,v,nothing))
    rec!==nothing && prim===nothing && (prim=(occ=:cone,record=rec))
    geometry=prim===nothing ? (kind=:solid,) : (kind=:solid,primitive=prim)
    # internal faces: no children of the solid; `synchronize` embeds them
    internal=UInt64[_model_occ_boolean_face!(pub,s,caller)
        for (d,s) in get(pub.sm.embeds,(3,v),()) if d==2]
    isempty(internal) || (geometry=merge(geometry,(internal=internal,)))
    id=_model_occ_boolean_id!(pub)
    pub.staged[id]=_ModelOCCShape(3,geometry,children)
    push!(pub.planned,(3,ktag,id))
    pub.ids[(3,v)]=id
    return id
end

# Record the (dim, sm-tag) → kernel-shape-id materialization link for one
# operand's transitive closure (sm tags carry kernel tags verbatim).
function _model_occ_boolean_matmap!(matmap,kernel,id,caller,
                                    visited=Set{UInt64}())
    id in visited && return nothing
    push!(visited,id)
    shape=kernel.shapes[id]
    if shape.dimension>=0
        tag=_model_occ_shape_tag(kernel,id,caller)
        matmap[(shape.dimension,tag)]=id
    end
    for c in shape.children
        _model_occ_boolean_matmap!(matmap,kernel,c,caller,visited)
    end
    return nothing
end

function _model_occ_boolean_dim_tags(entries,caller)
    out=Tuple{Int,Int}[]
    for entry in entries
        d=_model_occ_dimension(first(entry),caller)
        t=_model_occ_requested_tag(last(entry),caller)
        push!(out,(d,t))
    end
    return out
end

# ── the frame a Boolean works in ────────────────────────────────────────────
#
# The engine and the publication of its result compare lengths, uv distances
# and line parameters with fixed numbers (1e-9, 1e-7, 1e-12, `max(1.0,…)`),
# which suit operands of about unit size. They therefore work on operands
# multiplied by a power of two and, away from the origin, moved next to it; the
# shapes they make are taken back. Both maps are exact for the operands, so an
# operation takes the same decisions and gives the same digits for a body of
# any size, and a body far away differs only by the rounding of its own
# coordinates. Shapes the operation does not change keep their record.
# OpenCASCADE's Precision::Confusion is a length of the model, whatever its
# size: `_occ_confusion` gives it in the frame.

# A 1e-9 of the frame is 1e-9 of the smallest operand, but at least 4096 times
# the rounding error of the operands' coordinates. `operands` holds the points
# and the curve records of each.
function _occ_boolean_frame(operands)
    least=Inf
    all_lo=[Inf,Inf,Inf];all_hi=[-Inf,-Inf,-Inf]
    for (points,curves) in operands
        lo=[Inf,Inf,Inf];hi=[-Inf,-Inf,-Inf]
        add(p,r=0.0)=for i in 1:3
            lo[i]=min(lo[i],p[i]-r);hi[i]=max(hi[i],p[i]+r)
        end
        foreach(add,points)
        for g in curves
            haskey(g,:center) && (haskey(g,:r) || haskey(g,:rx)) &&
                add(g.center,get(g,:r,max(get(g,:rx,0.0),get(g,:ry,0.0))))
            haskey(g,:curve) && foreach(add,g.curve.curve.controls)
        end
        size=maximum(hi.-lo)
        size>0.0 && (least=min(least,size))
        all_lo=min.(all_lo,lo);all_hi=max.(all_hi,hi)
    end
    reach=max(maximum(abs,all_lo),maximum(abs,all_hi))
    (isfinite(least) && isfinite(reach)) ||
        return _OCCBooleanFrame(1.0,(0.0,0.0,0.0),0.0)
    s=ldexp(1.0,min(-exponent(least),exponent(1e-9/eps(reach))-12))
    # a multiple of a power of two above the operands' extent, so that the
    # difference to a coordinate at least twice as large has no rounding error
    q=ldexp(1.0,exponent(maximum(all_hi.-all_lo))+1)
    origin=ntuple(3) do i
        a,b=all_lo[i],all_hi[i]
        (a>=2q || b<=-2q) ? q*round((a+b)/2q) : 0.0
    end
    return _OCCBooleanFrame(s,origin,s*reach)
end

# The map x -> s*x+loc of the shapes, for the record transforms.
_occ_frame_map(s,loc)=_AffineTransform((s,0.0,0.0,0.0,s,0.0,0.0,0.0,s),loc,
    [(s,0.0,0.0,loc[1],0.0,s,0.0,loc[2],0.0,0.0,s,loc[3],0.0,0.0,0.0,1.0)],
    (linear=(s,0.0,0.0,0.0,s,0.0,0.0,0.0,s),loc=loc))

# One such change of the records. `rates` holds the parameter rate of every edge
# tag that is not 1, `knots` the factors that take the knots of a free-form
# curve or surface of the frame back to the model's.
struct _OCCFrameChange
    s::Float64
    t::_AffineTransform
    back::Bool
    knots::IdDict{Any,NTuple{2,Float64}}
    rates::Dict{Int,Float64}
    memo::IdDict{Any,Any}
end
_OCCFrameChange(s,loc;back=nothing)=_OCCFrameChange(s,_occ_frame_map(s,loc),
    back!==nothing,back===nothing ? IdDict{Any,NTuple{2,Float64}}() : back.knots,
    Dict{Int,Float64}(),IdDict{Any,Any}())

# Whether the frame changes nothing in operands with these records.
function _occ_frame_trivial(frame,records)
    ch=_OCCFrameChange(1.0,(0.0,0.0,0.0))
    return frame.unit==1.0 && iszero(collect(frame.origin)) &&
        all(g->!(g isa NamedTuple) ||
            _occ_frame_rate(g,ch)==1.0 && _occ_frame_uv(g,ch)==(1.0,1.0),records)
end

# `level` of a fitted pcurve after the change of frame.
struct _OCCFrameLevel{F}
    level::F
    scale::NTuple{2,Float64}
    unit::Float64
end
(l::_OCCFrameLevel)(uv)=l.unit*l.level((uv[1]/l.scale[1],uv[2]/l.scale[2]))
function _occ_frame_level(level,scale,s)
    if level isa _OCCFrameLevel
        scale=scale.*level.scale;s*=level.unit;level=level.level
    end
    return scale==(1.0,1.0) && s==1.0 ? level : _OCCFrameLevel(level,scale,s)
end

# The pcurve whose uv is `scale` times that of `pc`, on a parameter `rate`
# times as long.
function _occ_frame_pcurve(pc,scale,rate,s)
    pc===nothing && return nothing
    a,b=scale
    out=if hasproperty(pc,:neg2d)
        merge(pc,(neg2d=(_occ_frame_pcurve(pc.neg2d[1],scale,rate,s),),))
    elseif hasproperty(pc,:lin2d)
        o,d=pc.lin2d
        merge(pc,(lin2d=((a*o[1],b*o[2]),(a*d[1]/rate,b*d[2]/rate)),))
    elseif hasproperty(pc,:spl2d)
        knots,p,cps=pc.spl2d
        merge(pc,(spl2d=(rate==1.0 ? knots : knots.*rate,p,
            NTuple{2,Float64}[(a*q[1],b*q[2]) for q in cps]),))
    elseif hasproperty(pc,:circ2d) && a==b && rate==1.0
        o,x,r=pc.circ2d
        merge(pc,(circ2d=((a*o[1],a*o[2]),x,a*r),))
    elseif hasproperty(pc,:ellips2d) && a==b && rate==1.0
        o,x,rx,ry=pc.ellips2d
        merge(pc,(ellips2d=((a*o[1],a*o[2]),x,a*rx,a*ry),))
    elseif hasproperty(pc,:brep_map2d)
        base,α,β,sc,sh=pc.brep_map2d
        _occ_brep_pcurve_map(base,α/rate,β,(a*sc[1],b*sc[2]),(a*sh[1],b*sh[2]))
    else
        _occ_brep_pcurve_map(pc,1/rate,0.0,scale,(0.0,0.0))
    end
    return hasproperty(out,:lvl2d) ?
        merge(out,(lvl2d=_occ_frame_level(out.lvl2d,scale,s),)) : out
end

# A line is parametrized by its length, and so is the shadow of a line that
# became a B-spline.
_occ_frame_linear(g)=g isa NamedTuple &&
    (get(g,:occ,nothing)===:line || get(g,:converted_from,nothing)===:line)

# A dilation leaves its factor in the axes of planes and lines, so that their
# parameters stay (`_model_occ_pcurve_vscale`). The engine takes the axes for
# unit vectors: a box dilated by 2 and drilled had a volume of 324. In the
# frame the factor goes into the parameters.
_occ_stretch(v)=(n=_b3norm(v);abs(n-1.0)<=1e-12 ? 1.0 : n)
function _occ_plane_stretch(g)
    (get(g,:occ,nothing)===:plane && haskey(g,:X) && haskey(g,:Y)) || return 1.0
    a,b=_b3norm(g.X),_b3norm(g.Y)
    return abs(a-b)<=1e-12*a && abs(_b3dot(g.X,g.Y))<=1e-12*a*b ?
        _occ_stretch(g.X) : 1.0
end

# The parameters of a free-form curve or surface may be lengths (those of a
# spline through points) or not (0 to 1). Their knots get the power of two that
# takes their range into [1,2), the same at every size of the body.
function _occ_frame_knots(ch::_OCCFrameChange,object,knots...)
    ch.back && return get(ch.knots,object,(1.0,1.0))
    return ntuple(i->(r=last(knots[min(i,end)])-first(knots[min(i,end)]);
        r>0 ? ldexp(1.0,-exponent(r)) : 1.0),2)
end

# What one unit of an edge's parameter becomes; angles stay.
function _occ_frame_rate(g,ch::_OCCFrameChange)
    g isa NamedTuple || return 1.0
    _occ_frame_linear(g) &&
        return ch.s*(haskey(g,:dir) ? _occ_stretch(g.dir) : 1.0)
    get(g,:occ,nothing)===:surface_iso && return _occ_frame_uv(g.face,ch)[g.axis]
    (get(g,:curve,nothing) isa _ModelOCCNURBSCurve && !haskey(g,:converted_from) &&
        !haskey(g,:approx_of)) || return 1.0
    return first(_occ_frame_knots(ch,g.curve.curve,g.curve.curve.knots))
end

# What one unit of a face's u and v becomes; angles stay.
function _occ_frame_uv(g,ch::_OCCFrameChange)
    kind=get(g,:occ,nothing)
    kind===:plane && return (ch.s,ch.s).*_occ_plane_stretch(g)
    kind in (:cylinder,:cone) && return (1.0,ch.s)
    kind in (:tensor_bspline,:tensor_bezier) && haskey(g,:patch) || return (1.0,1.0)
    f=g.patch.surface
    k=_occ_frame_knots(ch,f,f.knots_u,f.knots_v)
    # `reparam` makes the parameter of a swept conic its angle
    maps=get(g,:reparam,nothing)
    return maps===nothing || ch.back ? k :
        (maps.u===nothing ? k[1] : 1.0,maps.v===nothing ? k[2] : 1.0)
end

# A curve or face record after the change `ch`.
function _occ_frame_record(g,ch::_OCCFrameChange)
    g isa NamedTuple || return g
    s,t,memo=ch.s,ch.t,ch.memo
    haskey(memo,g) && return memo[g]
    linear=_occ_frame_linear(g)
    kind=get(g,:occ,nothing)
    uv=_occ_frame_uv(g,ch)
    rate=_occ_frame_rate(g,ch)
    pair(q)=map((x,k)->x*k,Tuple(q),uv)
    traces(x)=Dict{Int,NamedTuple}(c=>merge(e,
        (fwd=_occ_frame_pcurve(e.fwd,uv,get(ch.rates,c,1.0),s),
         rev=_occ_frame_pcurve(get(e,:rev,nothing),uv,get(ch.rates,c,1.0),s)))
        for (c,e) in x)
    out=g
    for name in keys(g)
        x=g[name]
        y=if name in (:center,:origin)
            _occ_trsf_apply(t,x)
        elseif name in (:r,:rx,:ry,:radius,:r1,:r2,:height,:section_gap)
            x*s
        elseif name in (:t0,:t1)
            x*rate
        elseif name===:fixed
            x*_occ_frame_uv(g.face,ch)[3-g.axis]
        elseif linear && name===:dir
            x./_occ_stretch(x)
        elseif name in (:X,:Y,:axis) && _occ_plane_stretch(g)!=1.0
            x./_occ_plane_stretch(g)
        elseif name in (:face,:native_geometry,:approx_of)
            _occ_frame_record(x,ch)
        elseif name===:plane_rec
            # the plane under this face's own u and v
            cap=_transform_occ_surface_record(x,t,"OCC Boolean","cap")
            merge(cap,(X=cap.X./uv[1],Y=cap.Y./uv[2]),
                haskey(x,:pcurves) ? (pcurves=traces(x.pcurves),) : (;))
        elseif name===:patch
            get!(memo,x) do
                f=x.surface
                y=NURBS.NURBSSurface(f.degree_u,f.degree_v,f.knots_u.*uv[1],
                    f.knots_v.*uv[2],map(p->_occ_trsf_apply(t,p),f.controls),
                    f.weights)
                ch.back || (ch.knots[y]=1 ./uv)
                _ModelNURBSSurface(x.family,y)
            end
        elseif name===:curve
            _occ_frame_curve(x,rate,ch)
        elseif name===:pcurves
            traces(x)
        elseif name===:vertex_uv
            Dict{Int,NTuple{2,Float64}}(p=>pair(q) for (p,q) in x)
        elseif name===:uvb
            map(q->collect(pair(q)),x)
        elseif name===:natural_bounds
            map(pair,x)
        elseif name===:v_bounds
            x.*uv[2]
        else
            continue
        end
        out=merge(out,NamedTuple{(name,)}((y,)))
    end
    return memo[g]=out
end

function _occ_frame_curve(c,rate,ch::_OCCFrameChange)
    t=ch.t
    if c isa _ModelOCCSectionCurve
        q=c.curve
        return _ModelOCCSectionCurve(c.family,_occ_frame_record(c.face,ch),
            _occ_frame_pcurve(c.pc,_occ_frame_uv(c.face,ch),1.0,ch.s),
            NURBS.NURBSCurve(q.degree,q.knots,
                map(p->_occ_trsf_apply(t,p),q.controls),q.weights))
    elseif c isa _ModelOCCNURBSCurve
        q=c.curve
        y=NURBS.NURBSCurve(q.degree,rate==1.0 ? q.knots : q.knots.*rate,
            map(p->_occ_trsf_apply(t,p),q.controls),q.weights)
        ch.back || (ch.knots[y]=(1/rate,1/rate))
        return _ModelOCCNURBSCurve(c.family,y)
    end
    return _model_occ_transform_nurbs_curve(c,t,"OCC Boolean")
end

function _occ_frame_shape(sh::_ModelOCCShape,ch::_OCCFrameChange)
    g=sh.geometry
    t=ch.t
    caller="OCC Boolean"
    if sh.dimension==0
        g=merge(g,(point=_occ_trsf_apply(t,g.point),))
    elseif sh.dimension in (1,2)
        g=merge(g,(geometry=_occ_frame_record(g.geometry,ch),))
    elseif sh.dimension==3
        haskey(g,:primitive) && (g=merge(g,(primitive=merge(g.primitive,
            (record=_model_occ_transform_primitive(g.primitive.record,t,
                caller,"primitive"),)),)))
        haskey(g,:sector) && (g=merge(g,(sector=_model_occ_transform_sector(
            g.sector,t,caller,"sector"),)))
    else
        return sh
    end
    return _ModelOCCShape(sh.dimension,g,sh.children)
end

# Replace the shapes `ids` of a kernel by their images after the change `ch`;
# `edges` are the shapes their pcurves can refer to, `known` the change of an
# edge's parameter where the edge's record does not tell it. Returns the
# change for every edge.
function _occ_frame_shapes!(kernel,ids,ch::_OCCFrameChange;edges=ids,
                            known=Dict{UInt64,Float64}())
    changes=Dict{UInt64,Float64}()
    # a tag freed by a removed edge may belong to another one now
    for tags in (kernel.former_tags,kernel.shape_tags), id in edges
        sh=kernel.shapes[id]
        entry=sh.dimension==1 ? get(tags,id,nothing) : nothing
        entry===nothing || (ch.rates[last(entry)]=changes[id]=
            get(()->_occ_frame_rate(sh.geometry.geometry,ch),known,id))
    end
    for id in ids
        kernel.shapes[id]=_occ_frame_shape(kernel.shapes[id],ch)
    end
    return changes
end

# Run the Boolean `f` on a copy of the kernel in the frame of its operands.
# A failure leaves the kernel as it was.
function _occ_in_boolean_frame(f,m::GeoModel,in_dt)
    kernel=m.occ_kernel
    # a fragment of curves fragments its solids first, in the same frame
    _OCC_BOOLEAN_FRAME[]===nothing && all(e->haskey(kernel.bindings,e),in_dt) || return f()
    shapes(e)=[kernel.shapes[id] for id in
               _model_occ_closure(kernel,UInt64[kernel.bindings[e]])]
    frame=_occ_boolean_frame(((sh.geometry.point for sh in parts if sh.dimension==0),
        (sh.geometry.geometry for sh in parts if sh.dimension==1))
        for parts in (shapes(e) for e in in_dt))
    s=frame.unit;o=frame.origin
    framed_f()=Base.ScopedValues.with(f,_OCC_BOOLEAN_FRAME=>frame)
    _occ_frame_trivial(frame,(get(sh.geometry,:geometry,nothing)
        for e in in_dt for sh in shapes(e))) && return framed_f()
    work=_model_occ_kernel_copy(kernel)
    # every vertex: the result is matched to those of other shapes too
    ids=Set{UInt64}(_model_occ_closure(kernel,UInt64[kernel.bindings[e] for e in in_dt]))
    for id in copy(ids)
        union!(ids,_model_occ_closure(kernel,
            UInt64[get(kernel.shapes[id].geometry,:internal,UInt64[])...]))
    end
    for (id,sh) in kernel.shapes
        sh.dimension==0 && push!(ids,id)
    end
    to=_OCCFrameChange(s,(-s).*o)
    changes=_occ_frame_shapes!(work,ids,to)
    framed=Dict{UInt64,_ModelOCCShape}(id=>work.shapes[id] for id in ids)
    m.occ_kernel=work
    result=try
        framed_f()
    finally
        m.occ_kernel=kernel
    end
    # `f` may have put another kernel in place of the copy's records
    fresh=UInt64[];known=Dict{UInt64,Float64}()
    for (id,sh) in work.shapes
        if get(framed,id,nothing)===sh
            work.shapes[id]=kernel.shapes[id]
            haskey(changes,id) && (known[id]=1/changes[id])
        elseif get(kernel.shapes,id,nothing)!==sh
            push!(fresh,id)
        end
    end
    _occ_frame_shapes!(work,fresh,_OCCFrameChange(1/s,o;back=to);
        edges=filter(id->haskey(work.shapes,id),union(ids,fresh)),known=known)
    for name in fieldnames(_ModelNativeOCCKernel)
        setfield!(kernel,name,getfield(work,name))
    end
    return result
end

# The same for a Boolean `f` of the volumes `tags` that works on the model
# itself: it reads and writes the points and the curve and face records.
function _native_in_boolean_frame(f,m::GeoModel,tags)
    _OCC_BOOLEAN_FRAME[]===nothing || return f()
    faces(t)=(abs(s) for sh in m.volumes[t] for s in m.surface_loops[sh])
    curves(t)=(abs(c) for s in faces(t) for l in m.surfaces[s] for c in m.loops[l])
    records(table,ids)=(table[i] for i in ids if haskey(get(table,i,(;)),:occ))
    frame=_occ_boolean_frame(((m.points[p] for c in curves(t) for p in m.curves[c]),
        records(m.curve_geometry,curves(t))) for t in tags)
    s=frame.unit;o=frame.origin
    framed_f()=Base.ScopedValues.with(f,_OCC_BOOLEAN_FRAME=>frame)
    _occ_frame_trivial(frame,(g for t in tags for ids in ((m.curve_geometry,curves(t)),
        (m.surface_geometry,faces(t))) for g in records(ids...))) && return framed_f()
    points,edges,surfaces=m.points,m.curve_geometry,m.surface_geometry
    to=_OCCFrameChange(s,(-s).*o)
    for t in tags, c in curves(t)
        to.rates[c]=_occ_frame_rate(get(edges,c,nothing),to)
    end
    mapped(table,ids)=merge(table,Dict{Int,NamedTuple}(
        i=>_occ_frame_record(table[i],to)
        for t in tags for i in ids(t) if haskey(get(table,i,(;)),:occ)))
    work=(Dict(p=>_occ_trsf_apply(to.t,x) for (p,x) in points),
          mapped(edges,curves),mapped(surfaces,faces))
    framed=copy.(work)
    m.points,m.curve_geometry,m.surface_geometry=work
    result=try
        framed_f()
    finally
        m.points,m.curve_geometry,m.surface_geometry=points,edges,surfaces
    end
    fresh=[Dict(i=>x for (i,x) in now if get(was,i,nothing)!==x)
           for (now,was) in zip(work,framed)]
    back=_OCCFrameChange(1/s,o;back=to)
    for (c,r) in to.rates
        back.rates[c]=1/r
    end
    for (c,g) in fresh[2]
        back.rates[c]=_occ_frame_rate(g,back)
    end
    for (table,now,new) in zip((points,edges,surfaces),work,fresh)
        filter!(e->haskey(now,first(e)),table)
        for (i,x) in new
            table[i]=x isa NamedTuple ?
                _occ_frame_record(x,back) : _occ_trsf_apply(back.t,x)
        end
    end
    return result
end

# one span layout table (`_brep_with_span_layouts`) for the whole operation:
# sections, imprints and materialization project onto the same section traces
_model_occ_boolean(m::GeoModel,op::Symbol,objects,tools,tag,removeObject,
                   removeTool,caller;
                   msg_out::Union{Nothing,AbstractVector{String}}=nothing)=
    _brep_with_span_layouts(()->_model_occ_boolean_impl(
        m,op,objects,tools,tag,removeObject,removeTool,caller;msg_out=msg_out))
function _model_occ_boolean_impl(m::GeoModel,op::Symbol,objects,tools,
                                 tag,removeObject,removeTool,caller;
                                 msg_out::Union{Nothing,AbstractVector{String}}=
                                 nothing)
    caller=String(caller)
    kernel=m.occ_kernel
    removeObject isa Bool || throw(ArgumentError(
        "$caller: removeObject must be Bool"))
    removeTool isa Bool || throw(ArgumentError(
        "$caller: removeTool must be Bool"))
    tag isa Integer && !(tag isa Bool) || throw(ArgumentError(
        "$caller: tag must be an integer"))
    requested=Int(tag)
    requested<=typemax(Int32) || throw(ArgumentError(
        "$caller: tag exceeds Int32"))
    # upstream treats a nonpositive tag as automatic numbering
    explicit=requested>0 ? requested : 0
    # an empty object list is a no-op returning success upstream
    isempty(objects) && return Tuple{Int,Int}[],Vector{Tuple{Int,Int}}[]
    odt=_model_occ_boolean_dim_tags(objects,caller)
    tdt=_model_occ_boolean_dim_tags(tools,caller)
    explicit!=0 && haskey(kernel.bindings,(first(odt[1]),explicit)) &&
        throw(ArgumentError("$caller: OpenCASCADE entity with tag " *
                            "$explicit already exists"))
    for (d,t) in Iterators.flatten((odt,tdt))
        (d in (2,3) || (op===:fragments && d in (0,1))) || throw(ArgumentError(
            "$caller: OCC Boolean operands of dimension $d are not yet " *
            "supported (volumes and surfaces only)"))
        haskey(kernel.bindings,(d,t)) || throw(ArgumentError(
            "$caller: Unknown OpenCASCADE entity of dimension $d with " *
            "tag $t"))
    end
    in_dt=vcat(odt,tdt)
    length(unique(in_dt))==length(in_dt) || throw(ArgumentError(
        "$caller: Boolean operands must be distinct entities"))
    return _occ_in_boolean_frame(m,in_dt) do
        _model_occ_boolean_framed(m,op,odt,tdt,requested,removeObject,
                                  removeTool,caller;msg_out=msg_out)
    end
end

function _model_occ_boolean_framed(m::GeoModel,op::Symbol,odt,tdt,
                                   requested::Int,removeObject,removeTool,
                                   caller;msg_out=nothing)
    kernel=m.occ_kernel
    explicit=requested>0 ? requested : 0
    obj_dt=odt;tool_dt=tdt
    in_dt=vcat(obj_dt,tool_dt)
    # curves and points: `ModelOCCBooleanLowDim.jl`
    if any(e->first(e)<=1,in_dt)
        # The host solids can be split before a curve is found to be
        # unsupported. Keep the original kernel live until both steps
        # succeed. GEO also holds a reference to this kernel.
        staged=deepcopy(kernel)
        m.occ_kernel=staged
        result=try
            Base.inferencebarrier(_model_occ_boolean_lowdim)(m,op,odt,tdt,
                requested,removeObject,removeTool,caller;msg_out=msg_out)
        finally
            m.occ_kernel=kernel
        end
        for name in fieldnames(_ModelNativeOCCKernel)
            setfield!(kernel,name,getfield(staged,name))
        end
        return result
    end
    # a lone operand under union/fragments/difference maps to itself
    # upstream (A∪∅, fragments of one arg, A−∅ all return A); skipping
    # materialization keeps operands the engine cannot yet
    # re-materialize — e.g. curved boolean results — valid in that
    # degenerate call. Intersection's empty-tool result is not the
    # operand, and explicit tags run through the engine's phantom-tag
    # path, so both stay off this shortcut.
    if length(in_dt)==1 && explicit==0 && op!==:intersection
        dt=Tuple{Int,Int}[only(in_dt)]
        return dt,Vector{Tuple{Int,Int}}[dt]
    end
    if any(d->d!=3,first.(in_dt))
        return _model_occ_boolean_mixed(m,op,obj_dt,tool_dt,requested,
                                        removeObject,removeTool,caller;
                                        msg_out=msg_out)
    end
    obj_tags=Int[t for (_,t) in odt]
    tool_tags=Int[t for (_,t) in tdt]
    in_tags=vcat(obj_tags,tool_tags)
    in_set=Set(in_tags)
    n=length(in_tags)
    # materialize operands into the scratch model — kernel tags carry over
    # verbatim and shared sub-shapes dedup through `seen`
    sm=GeoModel()
    seen=Set{UInt64}()
    matmap=Dict{Tuple{Int,Int},UInt64}()
    snap=NTuple{3,Float64}[]
    for t in in_tags
        id=kernel.bindings[(3,t)]
        _model_occ_dist_materialize!(sm,kernel,3,id,seen,caller;snap=snap,
            untyped_defaults=true)
        _model_occ_boolean_matmap!(matmap,kernel,id,caller)
    end
    # the engine's `_alloc_tag!` draws on `next_tag`; seed it above the
    # materialized kernel tags or fresh entities would collide
    sm.next_tag[1]=max(sm.next_tag[1],maximum(keys(sm.points);init=0))
    sm.next_tag[2]=max(sm.next_tag[2],maximum(keys(sm.curves);init=0))
    sm.next_tag[3]=max(sm.next_tag[3],maximum(keys(sm.surfaces);init=0))
    sm.next_tag[4]=max(sm.next_tag[4],maximum(keys(sm.volumes);init=0))
    # operand bounds, for the sanity check of the result
    obounds=[_model_volume_bounds(sm,t,caller) for t in in_tags]
    # the operands' faces, as the engine is about to replace them
    osigs=[_occ_volume_face_sigs(sm,t) for t in in_tags]
    image=Vector{Int}[]
    out=boolean_volumes_multi!(sm,op,obj_tags,tool_tags;
        tag=explicit,remove_object=removeObject,remove_tool=removeTool,
        caller=caller,image_out=image,msg_out=msg_out,natural=true,
        fresh_floor=op===:union ? 0 : max(maximum(in_tags),explicit))
    # explicit-tag corner: the sole result is an unmodified operand kept in
    # place — upstream's `_multiBind` reports its own tag rather than the
    # requested one; the owning operand is the one mapping to itself
    phantom_t=0
    if explicit!=0 && !haskey(sm.volumes,explicit) && explicit in out
        owners=Int[t for (i,t) in enumerate(in_tags) if t in image[i]]
        length(owners)==1 || throw(ErrorException(
            "$caller: cannot resolve the explicit-tag result operand"))
        phantom_t=only(owners)
    end
    resolve(v)=v==explicit && phantom_t!=0 ? phantom_t : v
    rvmap=Dict{Int,Int}()
    for v in Iterators.flatten((out,Iterators.flatten(image)))
        rvmap[v]=resolve(v)
    end
    needs_publish(sv)=haskey(sm.booleans,sv) ||
        (sv==explicit && explicit!=0 && !(sv in in_set))
    desired(sv)=sv in in_set || sv==explicit ? sv : 0
    # stage every result volume's shape tree before the first kernel
    # mutation — publication order follows `out` (upstream's exploration
    # order), so fresh tags land in `outDimTags` order. Fresh volume tags
    # start after the surviving maximum like upstream's post-removal
    # `maxTag`: surviving volumes are the non-operand bindings plus the
    # operand tags that stay bound (kept or rebound), since a volume's
    # binding has no owning parent to protect it. Sub-entity fresh tags
    # stay on the pre-op maximum — shared sub-shapes can survive an
    # operand unbind through ownership, so that bound is conservative.
    surviving3=0
    for (d,t) in keys(kernel.bindings)
        d==3 && !(t in in_set) && (surviving3=max(surviving3,t))
    end
    for t in in_tags
        haskey(sm.volumes,t) && (surviving3=max(surviving3,t))
    end
    cursor=collect(kernel.maxima);cursor[6]=surviving3
    keepers=_occ_kept_operand_faces(sm,op,in_tags,osigs,length(obj_tags),
                                     removeObject,removeTool)
    function stage(cursor)
        pub=_ModelOCCBooleanPub(caller,kernel,sm,matmap,
            cursor,kernel.next_shape,
            Dict{UInt64,_ModelOCCShape}(),Tuple{Int,Int,UInt64}[],
            Dict{Tuple{Int,Int},UInt64}(),Dict{Tuple{Int,Int},Int}(),
            Dict{Tuple{Int,Int},Int}(),nothing)
        merge!(pub.desired,keepers)
        ktagmap=Dict{Int,Int}()
        for v in out
            sv=rvmap[v]
            (haskey(sm.volumes,sv) && needs_publish(sv)) || continue
            haskey(ktagmap,sv) && continue
            ktag=desired(sv)
            ktag==0 && (ktag=_model_occ_boolean_tag!(pub,3))
            ktagmap[sv]=ktag
            _model_occ_boolean_solid!(pub,sv,ktag,caller)
        end
        return pub,ktagmap
    end
    pub,ktagmap=stage(copy(cursor))
    # Which tags the removal frees depends on what the result re-binds, and
    # that is only known once it is staged: stage again from the surviving
    # maxima when they differ.
    base=_model_occ_boolean_free_maxima(m,kernel,
        UInt64[kernel.bindings[(3,t)] for t in in_tags
               if !(haskey(sm.volumes,t) && !haskey(sm.booleans,t)) &&
                  haskey(kernel.bindings,(3,t))],
        _model_occ_boolean_kept(pub))
    base[6]=max(base[6],surviving3)
    base==cursor || ((pub,ktagmap)=stage(base))
    # kernel mutation phase: unbind deleted/rebound operands recursively,
    # then bind the staged shapes — upstream's remove-then-bind order
    # operand volumes, for the sanity check of the result below
    omass=Float64[]
    for t in in_tags
        push!(omass,_model_occ_boolean_measure(kernel,kernel.bindings[(3,t)]))
    end
    # the sanity check runs on the staged result, before the kernel changes:
    # a raise leaves the model as it was, as Gmsh does on a failed Boolean
    out_ids=UInt64[]
    for v in out
        push!(out_ids,_model_occ_boolean_result_id(kernel,pub,ktagmap,rvmap[v]))
    end
    img_ids=Vector{UInt64}[]
    for im in image
        ids=UInt64[]
        for v in im
            push!(ids,_model_occ_boolean_result_id(kernel,pub,ktagmap,rvmap[v]))
        end
        push!(img_ids,ids)
    end
    added=_model_occ_boolean_show_staged!(kernel,pub)
    try
        _model_occ_boolean_sanity(kernel,op,omass,length(obj_tags),out_ids,
                                  img_ids,caller;obounds=obounds)
    finally
        _model_occ_boolean_hide_staged!(kernel,added)
    end
    for t in in_tags
        (haskey(sm.volumes,t) && !haskey(sm.booleans,t)) && continue
        id=get(kernel.bindings,(3,t),nothing)
        id===nothing || _model_occ_unbind!(kernel,id,true)
    end
    for (dim,ktag,id) in pub.planned
        _model_occ_bind_shape!(kernel,dim,ktag,id,pub.staged[id])
    end
    isempty(pub.planned) ||
        (kernel.next_shape=max(kernel.next_shape,pub.next_id))
    _model_occ_collect_shapes!(kernel)
    out_dt=Tuple{Int,Int}[(3,get(ktagmap,rvmap[v],rvmap[v])) for v in out]
    out_map=Vector{Tuple{Int,Int}}[
        Tuple{Int,Int}[(3,get(ktagmap,rvmap[v],rvmap[v])) for v in im]
        for im in image]
    return out_dt,out_map
end

# Volume of a kernel solid, NaN for one the kernel does not hold (id 0).
_model_occ_boolean_measure(kernel,id)=id==0 ? NaN :
    first(_model_occ_solid_measure(kernel,id;want_centroid=false))

# The shape of result volume `sv` of the scratch model: staged when it is
# published, else the kept operand's binding.
_model_occ_boolean_result_id(kernel,pub,ktagmap,sv)=
    haskey(ktagmap,sv) ? pub.ids[(3,sv)] : get(kernel.bindings,(3,sv),UInt64(0))

# Make the staged shapes of `pub` visible to shape measures; the caller
# removes the returned ids again. Nothing is bound, so the model is
# unchanged.
function _model_occ_boolean_show_staged!(kernel,pub)
    added=UInt64[]
    for (sid,sh) in pub.staged
        haskey(kernel.shapes,sid) && continue
        kernel.shapes[sid]=sh
        push!(added,sid)
    end
    # their planned tags, for measures that read a shape's tag
    for (dim,tag,id) in pub.planned
        id in added || continue
        haskey(kernel.shape_tags,id) || (kernel.shape_tags[id]=(dim,tag))
    end
    return added
end

function _model_occ_boolean_hide_staged!(kernel,added)
    for sid in added
        delete!(kernel.shapes,sid)
        delete!(kernel.shape_tags,sid)
    end
    return nothing
end

# A result that contradicts its operands' volumes is an engine failure, not
# a model: fuse lies between the largest operand and their sum, intersect
# below the sum of either group, cut between the largest object less the tools
# and the sum of the objects (the operands of a group may overlap), and each
# fragmented operand is the sum of its pieces. A fuse of two crossed cylinders
# once returned one of them unchanged; this raises instead. A solid outside the
# kernel has no volume to check.
function _model_occ_boolean_sanity(kernel,op,omass,nobj,out_ids,img_ids,
                                   caller;obounds=NTuple{6,Float64}[])
    all(isfinite,omass) || return nothing
    vol(id)=_model_occ_boolean_measure(kernel,id)
    rmass=Float64[]
    for id in unique(out_ids)
        push!(rmass,vol(id))
    end
    all(isfinite,rmass) || return nothing
    # A unit-volume floor makes every operand in a small assembly
    # look like the entire union. Scale mass and length separately.
    scale=max(floatmin(Float64),maximum(abs,omass;init=0.0))
    tol=1e-6*scale
    M=sum(rmass;init=0.0)
    mo=sum(omass[1:nobj]);mt=sum(omass[nobj+1:end];init=0.0)
    ok=if op===:union
        maximum(omass)-tol<=M<=sum(omass)+tol
    elseif op===:intersection
        M<=min(mo,mt)+tol
    elseif op===:difference
        maximum(omass[1:nobj])-mt-tol<=M<=mo+tol
    else
        good=true
        for (i,im) in enumerate(img_ids)
            isempty(im) && continue
            s=0.0
            for id in im
                s+=vol(id)
            end
            isfinite(s) && abs(s-omass[i])>tol && (good=false)
        end
        good && M<=sum(omass)+tol && M>=maximum(omass)-tol
    end
    # a fuse as large as one operand needs every other operand inside it, and an
    # intersection as large as a group's only operand needs the other group
    # around it: the one's box must hold the other's
    btol=1e-7*cbrt(scale)
    inbox(a,b)=all(a[k]>=b[k]-btol && a[k+3]<=b[k+3]+btol for k in 1:3)
    if ok && length(obounds)==length(omass) &&
            (op===:union || op===:intersection)
        objects=1:nobj;tools=nobj+1:length(omass)
        for i in eachindex(omass)
            abs(M-omass[i])<=tol || continue
            if op===:union
                ok&=all(b->inbox(b,obounds[i]),obounds)
            else
                own,other=i<=nobj ? (objects,tools) : (tools,objects)
                length(own)==1 || continue
                hull=ntuple(k->(k<=3 ? minimum : maximum)(
                    obounds[j][k] for j in other),6)
                ok&=inbox(obounds[i],hull)
            end
        end
    end
    ok || throw(ErrorException("$caller: the Boolean result's volume " *
        "($(M)) contradicts its operands' volumes ($(omass)); the operation " *
        "is not supported for this input"))
    return nothing
end

# `gmsh.model.occ.remove_all_duplicates` — upstream
# `OCC_Internals::removeAllDuplicates`, literally
# `booleanFragments(-1, allMaxDimEntities, {}, remove both)`: every
# bound entity at the maximum dimension fragments against its peers
# (`_getAllDimTags(dimTags, _getMaxDim())`), so overlapping solids split
# into shared cells and exact duplicates collapse into one. Non-volume
# maximum dimensions stay outside the bridge's volume-operand bound and
# reject loudly like a direct `fragment` call would.
function _model_occ_remove_all_duplicates(m::GeoModel,caller)
    kernel=m.occ_kernel
    maxdim=-1
    for (d,t) in keys(kernel.bindings)
        d>=0 && (maxdim=max(maxdim,d))
    end
    maxdim<0 && return nothing      # nothing bound — upstream no-ops
    ents=Tuple{Int,Int}[]
    for (d,t) in keys(kernel.bindings)
        d==maxdim && push!(ents,(d,t))
    end
    sort!(ents)
    length(ents)<2 && return nothing
    _model_occ_boolean(m,:fragments,ents,Int[],-1,true,true,caller)
    return nothing
end

# ════════════════════════════════════════════════════════════════════════════
# Dimension-2 operands — surfaces in OCC Booleans
#
# A surface operand runs through the same analytic arrangement as volumes: it
# is extracted into a `_brep_extract`-shaped rep whose single face has no
# enclosing shell (orev=+1), section/imprint machinery is shared verbatim, and
# its domain regions classify like volume face regions with two differences:
#   * point-in-solid containment is only meaningful against volume operands —
#     a sheet owns no inside cell, so `cont` and the cell masks only ever take
#     volume bits;
#   * a region inside volumes becomes a partition wall (uses on both sides of
#     the containing cell), a region inside nothing stays a standalone result
#     face, and a coincident region follows the same lowest-index-owner rule as
#     coincident volume faces — non-owners are credited geometrically at
#     materialization time (`_occ_face_credits`).
#
# Cells are found by connectivity, not by mask: at each result edge the
# incident faces' uses pair by angular fan so a wall that reaches the
# boundary on a closed loop splits the containing cell while a free rim
# merges its two sides. Cells with no volume membership never materialize as
# solids — faces in them surface as free (standalone) result faces, matching
# upstream `_multiBind`'s "solids then free faces" emission order.
# ════════════════════════════════════════════════════════════════════════════

# `_brep_extract` for a bare surface entity: one face, no shell, orev=+1.
function _occ_sheet_rep(m::GeoModel,tag::Int,caller)
    haskey(m.surfaces,tag) || throw(ArgumentError(
        "$caller: unknown Surface[$tag]"))
    pts=NTuple{3,Float64}[];ptags=Int[]
    edges=NamedTuple[];ctags=Int[]
    pmap=Dict{Int,Int}();emap=Dict{Int,Int}()
    function vertex(p)
        get!(pmap,p) do
            push!(pts,m.points[p]);push!(ptags,p);length(pts)
        end
    end
    stag=tag;orev=1
    sg=get(m.surface_geometry,stag,nothing)
    occ_face=sg!==nothing && hasproperty(sg,:occ)
    occ_face || (sg=_brep_plane_record(m,stag,caller))
    wires=Vector{Tuple{Int,Int,NamedTuple}}[]
    for loop_tag in m.surfaces[stag]
        wire=Tuple{Int,Int,NamedTuple}[]
        for sc in m.loops[loop_tag]
            ctag=abs(sc);sgn=sc>0 ? 1 : -1
            eidx=get!(emap,ctag) do
                curve,t0,t1=_brep_edge_curve(m,ctag)
                a,b=m.curves[ctag]
                push!(edges,(curve=curve,t0=t0,t1=t1,
                             v1=vertex(a),v2=vertex(b)))
                push!(ctags,ctag);length(edges)
            end
            local pc
            if occ_face
                ent=_brep_occ_face_pc(m,sg,ctag,stag,caller)
                pc=(sgn<0 && ent.rev!==nothing) ? ent.rev : ent.fwd
                pc===nothing && throw(ArgumentError(
                    "$caller: Surface[$stag] lacks a pcurve for " *
                    "Curve[$ctag]"))
                erec=get(m.curve_geometry,ctag,nothing)
                if erec===nothing || !hasproperty(erec,:occ)
                    e=edges[eidx]
                    pc=_occ_pcurve_record_range(pc,e.t0,e.t1)
                end
            else
                e=edges[eidx]
                pc=_brep_synth_pcurve(sg,e.curve,e.t0,e.t1,caller)
            end
            push!(wire,(eidx,sgn,pc))
        end
        push!(wires,wire)
    end
    isempty(wires) && throw(ArgumentError(
        "$caller: Surface[$stag] has no boundary wires"))
    return (pts=pts,ptags=ptags,edges=edges,ctags=ctags,
            faces=[(sg=sg,stag=stag,orev=orev,wires=wires)])
end

# `uses` entry of a kept spec: (membership mask of the adjacent cell, sign).
# Sign convention follows the volume path: cell on the −sign·record-normal
# side of the face — for a solid face orev=+1 the inside cell takes +1.
#
# `_brep_collect_faces_n` over a mixed operand list. Returns
# (kept, sheet_out, touched): `kept` carries cell-boundary specs (uses
# non-empty), `sheet_out` the standalone face pieces (uses empty),
# `touched` the geometrically-modified operand flags.
# The cut lines a sheet leaves on a solid's face without splitting it: the
# face's section pieces with a sheet operand, and the sheet edges lying on
# the face, that no region's wire uses (they end inside the face). Gmsh
# 4.15.2 keeps them as internal edges of the face, so its mesh conforms to
# the sheet (baffles.geo: Surface 26 embeds Curve 43). Returned as wire arcs
# running forward.
function _occ_sheet_cut_arcs(secs,extras,sec_ops,reps,isvol,regions,arcs,
                             cycles)
    out=NamedTuple[]
    used=Set{Any}()
    for region in regions, c in region, (k,_) in cycles[c]
        push!(used,arcs[k].key)
    end
    for sf in secs
        key=(:s,sf.se)
        key in used && continue
        oi,oj=sec_ops[sf.se]
        (isvol[oi] && isvol[oj]) && continue
        push!(out,(key=key,fwd=true,pc=sf.pc,t0=sf.span[1],t1=sf.span[2],
                   crv=sf.crv,vt0=sf.span[1],vt1=sf.span[2],neg=false))
    end
    for ex in extras
        get(ex,:esec,false) || continue
        key=ex.key
        key in used && continue
        sheet=false
        for (j,r) in enumerate(reps)
            isvol[j] && continue
            key[2] in r.ctags && (sheet=true;break)
        end
        sheet || continue
        neg=get(ex,:neg,false)
        va,vb=neg ? (-ex.t1,-ex.t0) : (ex.t0,ex.t1)
        push!(out,(key=key,fwd=true,pc=ex.pc,t0=ex.t0,t1=ex.t1,crv=ex.crv,
                   vt0=va,vt1=vb,neg=neg))
    end
    return out
end

# Whether the spans of a traced section lie on edge `e`: points inside each
# span project onto the edge's own range within 1e3·tol of the model scale.
# A trace is no record `_brep_same_curve3d` can compare (component8.step cut
# by the plane through its hexagon's edges traces those edges).
function _brep_sec_on_edge(scrv,spans,e,tol)
    e.curve.kind===:degenerate && return false
    isempty(spans) && return false
    elo,ehi=minmax(e.t0,e.t1)
    etol=tol*max(1.0,abs(elo),abs(ehi))
    for (lo,hi) in spans, f in (0.25,0.5,0.75)
        p=_brep_curve_eval(scrv,lo+(hi-lo)*f)
        tp=_brep_curve_param(e.curve,p,(e.t0+e.t1)/2)
        tp===nothing && return false
        (elo-etol<=tp<=ehi+etol) || return false
        _b3dist(p,_brep_curve_eval(e.curve,tp))<=1e3*tol*max(1.0,_b3norm(p)) ||
            return false
    end
    return true
end

function _brep_sec_on_face_edge(scrv,spans,S,f,tol)
    for w in f.wires, (eidx,_,_) in w
        _brep_sec_on_edge(scrv,spans,S.edges[eidx],tol) && return true
    end
    return false
end

# Sorted spans with touching ends joined into one run.
function _brep_join_spans(spans,tol)
    out=Tuple{Float64,Float64}[]
    for (lo,hi) in sort(collect(spans))
        if !isempty(out) && lo-out[end][2]<=tol*max(1.0,abs(lo))
            out[end]=(out[end][1],max(out[end][2],hi))
        else
            push!(out,(lo,hi))
        end
    end
    return out
end

function _occ_mixed_collect(op::Symbol,reps,isvol::Vector{Bool},nobj::Int,
                            caller)
    tol=_BREP_TOL
    N=length(reps)
    N<=62 || throw(ArgumentError(
        "$caller: at most 62 Boolean operands per operation"))
    # curve tag -> (operand, position in its stored edge order), for the
    # order of split sheet pieces
    opof=Dict{Int,Tuple{Int,Int}}()
    for (j,r) in enumerate(reps)
        pos=0
        for face in r.faces, w in face.wires, (e,_,_) in w
            pos+=1
            haskey(opof,r.ctags[e]) || (opof[r.ctags[e]]=(j,pos))
        end
    end
    coinc=NTuple{4,Int}[]
    sections=NamedTuple[]
    touched=falses(N)
    trim_cache=IdDict()
    for i in 1:N, j in i+1:N
        sheets=!isvol[i] && !isvol[j]
        for (fi,fI) in enumerate(reps[i].faces),
            (fj,fJ) in enumerate(reps[j].faces)
            if fI.sg.occ===:plane && fJ.sg.occ===:plane &&
                    _brep_planes_coincident(fI.sg,fJ.sg)
                push!(coinc,(i,fi,j,fj))
                continue
            end
            # non-coplanar sheet×sheet sections split both domains only
            # under fragments/fuse — upstream GF imprints the section edge
            # on each face there, while cut returns the object whole and
            # intersect's bare curve filters out below minDim
            sheets && (op===:difference || op===:intersection) && continue
            _brep_faces_apart(reps[i],fI,reps[j],fJ,trim_cache) && continue
            for s in _brep_face_sections(fI,fJ,caller;
                                         Sa=reps[i],Sb=reps[j])
                spansI=_brep_trim_section(reps[i],fI,s.pcA,s.closed,tol;
                                          scrv=s.curve)
                spansJ=_brep_trim_section(reps[j],fJ,s.pcB,s.closed,tol;
                                          scrv=s.curve)
                merged=_brep_intersect_spans(spansI,spansJ,s.closed,s.pcA,tol,caller)
                isempty(merged) && continue
                # a traced section running along an operand's own edge is
                # that edge: the trim cuts it wherever the trace meets the
                # wire it runs on, so its pieces are one run again
                (s.curve.kind===:bspline &&
                 (_brep_sec_on_face_edge(s.curve,merged,reps[i],fI,tol) ||
                  _brep_sec_on_face_edge(s.curve,merged,reps[j],fJ,tol))) &&
                    (merged=_brep_join_spans(merged,tol))
                s.closed && (merged=_brep_relift_spans(
                    merged,reps[i],fI,s.pcA,reps[j],fJ,s.pcB,tol))
                # one record per span: each may run along an operand's edge or not
                for span in _brep_cut_at_edge_ends(merged,s.curve,reps[i],fI,
                                                   reps[j],fJ,tol)
                    push!(sections,(curve=s.curve,closed=s.closed,pcA=s.pcA,
                                    pcB=s.pcB,oi=i,fa=fi,oj=j,fb=fj,
                                    spans=[span]))
                end
            end
        end
    end
    # operand edges piercing other operands' faces split those edges
    esplits=[Dict{Int,Vector{Float64}}() for _ in 1:N]
    for i in 1:N
        Si=reps[i];es=esplits[i]
        for (eidx,e) in enumerate(Si.edges)
            e.curve.kind===:degenerate && continue
            ps=Float64[]
            for j in 1:N
                j==i && continue
                for of in reps[j].faces
                    append!(ps,_brep_edge_face_params(reps[j],e,of,tol))
                end
            end
            isempty(ps) ||
                (es[eidx]=_brep_edge_splits(e.curve,ps,e.t0,e.t1,tol))
        end
    end
    _brep_snap_touch_pierces!(esplits,reps,sections)
    sec_cuts=Dict{Int,Vector{Float64}}()
    imps=[[Dict{Int,Vector{NamedTuple}}() for _ in reps[i].faces]
          for i in 1:N]
    for (i,fi,j,fj) in coinc
        _brep_coinc_imprints_n!(reps,i,fi,j,fj,esplits,sec_cuts,
            get!(Vector{NamedTuple},imps[i][fi],j),sections,tol)
        _brep_coinc_imprints_n!(reps,j,fj,i,fi,esplits,sec_cuts,
            get!(Vector{NamedTuple},imps[j][fj],i),sections,tol)
    end
    esec_imps=[[NamedTuple[] for _ in reps[i].faces] for i in 1:N]
    esec_skip=falses(length(sections))
    for (si,sec) in enumerate(sections)
        owners=Int[];owned=Int[]
        for k in (sec.oi,sec.oj)
            S=reps[k]
            efound=0
            for wire in S.faces[k==sec.oi ? sec.fa : sec.fb].wires,
                (eidx,_,_) in wire
                if (_brep_same_curve3d(sec.curve,S.edges[eidx].curve,tol) &&
                        _brep_span_on_edge(sec,S.edges[eidx],tol)) ||
                        (sec.curve.kind===:bspline &&
                         _brep_sec_on_edge(sec.curve,sec.spans,
                                           S.edges[eidx],tol))
                    efound=eidx;break
                end
            end
            efound==0 || (push!(owners,k);push!(owned,efound))
        end
        isempty(owners) && continue
        esec_skip[si]=true
        for k in 1:N
            (k==sec.oi || k==sec.oj) && continue
            S=reps[k];efound=0
            for tface in S.faces, wire in tface.wires,(eidx,_,_) in wire
                e=S.edges[eidx]
                _brep_same_curve3d(sec.curve,e.curve,tol) || continue
                covers=any(sec.spans) do (lo,hi)
                    pm=_brep_curve_eval(sec.curve,(lo+hi)/2)
                    tp=_brep_curve_param(e.curve,pm,(e.t0+e.t1)/2)
                    tp!==nothing && tp>=min(e.t0,e.t1)-tol &&
                        tp<=max(e.t0,e.t1)+tol
                end
                covers && (efound=eidx;break)
            end
            efound==0 || (push!(owners,k);push!(owned,efound))
        end
        wpos=argmin(owners);w=owners[wpos];weidx=owned[wpos]
        we=reps[w].edges[weidx]
        targets=Tuple{Int,Int,Any}[]
        for k in (sec.oi,sec.oj)
            k==w && continue
            kf=k==sec.oi ? sec.fa : sec.fb
            kpc=k==sec.oi ? sec.pcA : sec.pcB
            push!(targets,(k,kf,kpc))
            kp=findfirst(==(k),owners)
            if kp!==nothing
                ke=owned[kp]
                for (tf,tface) in enumerate(reps[k].faces)
                    tf==kf && continue
                    any(wr->any(x->x[1]==ke,wr),tface.wires) || continue
                    push!(targets,(k,tf,nothing))
                end
            end
        end
        for (k2,oe) in zip(owners,owned)
            (k2==w || k2==sec.oi || k2==sec.oj) && continue
            for (tf,tface) in enumerate(reps[k2].faces)
                any(wr->any(x->x[1]==oe,wr),tface.wires) || continue
                push!(targets,(k2,tf,nothing))
            end
        end
        for (lo,hi) in sec.spans
            subs=_brep_esec_tspans(we,sec.curve,lo,hi,tol)
            subs===nothing && throw(ArgumentError(
                "$caller: a coincident section endpoint does not project " *
                "onto its operand edge"))
            # an end projected within tolerance of the edge's own end is
            # that end (a traced section ends a few 1e-12 past it, which
            # split the edge there)
            elo,ehi=minmax(we.t0,we.t1)
            eptol=tol*max(1.0,abs(elo),abs(ehi))
            snap_end(x)=abs(x-elo)<=eptol ? elo : abs(x-ehi)<=eptol ? ehi : x
            for (sa,sb,ta,tb) in subs
                ta=snap_end(ta);tb=snap_end(tb)
                p1=_brep_curve_eval(sec.curve,sa)
                p2=_brep_curve_eval(sec.curve,sb)
                wlo,whi=minmax(ta,tb)
                push!(get!(Vector{Float64},esplits[w],weidx),wlo,whi)
                for (k2,oe) in zip(owners,owned)
                    k2==w && continue
                    oer=reps[k2].edges[oe]
                    omid=(oer.t0+oer.t1)/2
                    l1=_brep_curve_param(oer.curve,p1,omid)
                    l2=_brep_curve_param(oer.curve,p2,omid)
                    l1===nothing || l2===nothing || push!(get!(
                        Vector{Float64},esplits[k2],oe),min(l1,l2),
                        max(l1,l2))
                end
                for (tk,tf,spc) in targets
                    tface=reps[tk].faces[tf]
                    pc,neg = if spc!==nothing
                        α=(sb-sa)/(tb-ta);β=sa-α*ta
                        _brep_pc_reparam(spc,α,β,tol,caller)
                    else
                        _brep_pc_on_surface(tface.sg,we.curve,wlo,whi,
                                            tol,caller)
                    end
                    sslo,sshi=neg ? (-whi,-wlo) : (wlo,whi)
                    _brep_imprint_contacts_n!(reps,tk,tf,w,weidx,pc,neg,
                                              sslo,sshi,esplits,sec_cuts,
                                              sections,tol,si)
                    for te in (sslo,sshi)
                        uv=_brep_pc_eval(pc,te)
                        for wire in tface.wires,(e2,_,epc2) in wire
                            e2r=reps[tk].edges[e2]
                            lo2,hi2=minmax(e2r.t0,e2r.t1)
                            tp=_brep_pc_param(epc2,uv,lo2,hi2,10tol)
                            (tp===nothing || tp<=lo2+tol || tp>=hi2-tol) &&
                                continue
                            push!(get!(Vector{Float64},esplits[tk],e2),tp)
                        end
                    end
                    ex_i=findfirst(es->es.wside==w && es.weidx==weidx &&
                                       es.neg==neg && es.pc==pc,
                                   esec_imps[tk][tf])
                    if ex_i===nothing
                        push!(esec_imps[tk][tf],
                              (pc=pc,spans=[(wlo,whi)],neg=neg,
                               wside=w,weidx=weidx,crv=we.curve))
                    else
                        es=esec_imps[tk][tf][ex_i]
                        any(sp->abs(sp[1]-wlo)<tol && abs(sp[2]-whi)<tol,
                            es.spans) || push!(es.spans,(wlo,whi))
                    end
                end
            end
        end
    end
    # sections crossing each other on a shared face cut each other there
    _brep_section_crossings!(sec_cuts,sections,esec_skip,tol;solids=reps)
    # and where three operands meet inside their faces
    triples=_brep_section_triple_cuts!(sec_cuts,sections,esec_skip,reps,tol)
    # sections touching a face's boundary are cut where its edge is split
    _brep_section_touch_cuts!(sec_cuts,sections,esec_skip,reps,esplits,tol)
    sec_edges=NamedTuple[]
    sec_ops=Tuple{Int,Int}[]   # the two operands of each section edge
    secs_pf=[[NamedTuple[] for _ in reps[i].faces] for i in 1:N]
    # fitted-section endpoint anchors: a traced contour terminates a fit
    # residual off the wire vertex it meets; on the partner face that same
    # end is an interior pierce point whose neighbours come from other
    # sections — only a shared 3-D anchor keeps them coincident
    mscale=_brep_anchor_scale(reps)
    for (si,sec) in enumerate(sections)
        esec_skip[si] && continue
        for (lo,hi) in sec.spans
            va=_brep_sec_vertex(reps,sec.oi,sec.oj,
                                esplits[sec.oi],esplits[sec.oj],
                                sec,lo,tol,mscale)
            vb=_brep_sec_vertex(reps,sec.oi,sec.oj,
                                esplits[sec.oi],esplits[sec.oj],
                                sec,hi,tol,mscale)
            _brep_sec_register!(esplits,sec.oi,sec.oj,va,vb)
            cuts=copy(get(sec_cuts,si,Float64[]))
            seamcuts=Tuple{Float64,Int}[]
            for (side,k) in enumerate((sec.oi,sec.oj))
                S=reps[k]
                face=k==sec.oi ? S.faces[sec.fa] : S.faces[sec.fb]
                spc=k==sec.oi ? sec.pcA : sec.pcB
                for t in _brep_pc_seam_cuts(S.edges,face,spc,lo,hi,tol)
                    push!(cuts,t)
                    push!(seamcuts,(t,side))
                end
            end
            for (s0,s1) in _brep_split_ranges(lo,hi,cuts,tol)
                a0=s0-lo<tol ? va : _brep_sec_seam_vertex(reps,sec.oi,sec.oj,
                    esplits[sec.oi],esplits[sec.oj],sec,s0,seamcuts,tol,mscale)
                a1=s1-hi>-tol ? vb : _brep_sec_seam_vertex(reps,sec.oi,sec.oj,
                    esplits[sec.oi],esplits[sec.oj],sec,s1,seamcuts,tol,mscale)
                _brep_sec_register!(esplits,sec.oi,sec.oj,a0,a1)
                # a meeting of three operands: one vertex and node for all
                P0=_brep_triple_at(triples,si,s0,tol)
                P1=_brep_triple_at(triples,si,s1,tol)
                v0=P0===nothing ? _brep_sec_vfix(a0) : P0
                v1=P1===nothing ? _brep_sec_vfix(a1) : P1
                s0=_brep_vertex_param(sec.curve,v0,s0)
                s1=_brep_vertex_param(sec.curve,v1,s1)
                push!(sec_edges,(curve=sec.curve,t0=s0,t1=s1,v0=v0,v1=v1))
                se=length(sec_edges)
                push!(sec_ops,(sec.oi,sec.oj))
                fa=reps[sec.oi].faces[sec.fa]
                fb=reps[sec.oj].faces[sec.fb]
                push!(secs_pf[sec.oi][sec.fa],
                      (se=se,span=(s0,s1),pc=sec.pcA,crv=sec.curve,
                       anc0=a0,anc1=a1,myside=1,
                       fix0=P0===nothing ? _brep_anchor_uv(fa,1,a0) :
                            _brep_triple_uv(fa,P0),
                       fix1=P1===nothing ? _brep_anchor_uv(fa,1,a1) :
                            _brep_triple_uv(fa,P1)))
                push!(secs_pf[sec.oj][sec.fb],
                      (se=se,span=(s0,s1),pc=sec.pcB,crv=sec.curve,
                       anc0=a0,anc1=a1,myside=2,
                       fix0=P0===nothing ? _brep_anchor_uv(fb,2,a0) :
                            _brep_triple_uv(fb,P0),
                       fix1=P1===nothing ? _brep_anchor_uv(fb,2,a1) :
                            _brep_triple_uv(fb,P1)))
            end
        end
    end
    for i in 1:N
        es=esplits[i];S=reps[i]
        for (fidx,f) in enumerate(S.faces), sf in secs_pf[i][fidx]
            for (tend,anc) in ((sf.span[1],get(sf,:anc0,nothing)),
                               (sf.span[2],get(sf,:anc1,nothing)))
                # an endpoint anchored on this operand's own wire edge
                # already pushed its authoritative pierce param —
                # re-projecting the fitted uv would only add a
                # residual-off duplicate split
                _brep_anchor_own(get(sf,:myside,1),anc) && continue
                uv=_brep_wrap_uv(_brep_pc_eval(sf.pc,tend),S.edges,f)
                for wire in f.wires,(eidx,sign,epc) in wire
                    e=S.edges[eidx]
                    lo,hi=minmax(e.t0,e.t1)
                    t=_brep_pc_param(epc,uv,lo,hi,10tol)
                    t===nothing && continue
                    (t>lo+tol && t<hi-tol) || continue
                    push!(get!(Vector{Float64},es,eidx),t)
                end
            end
        end
    end
    coinc_by_face=[Dict{Int,Vector{Tuple{Int,Int}}}() for _ in 1:N]
    for (i,fi,j,fj) in coinc
        push!(get!(Vector{Tuple{Int,Int}},coinc_by_face[i],fi),(j,fj))
        push!(get!(Vector{Tuple{Int,Int}},coinc_by_face[j],fj),(i,fi))
    end
    kept=NamedTuple[]
    sheet_out=NamedTuple[]
    # an operand is *modified* (upstream's mapModified) only when a face's
    # resulting domain actually differs: more than one region, a dropped
    # region, or region wires that are not exactly the original full edges.
    # Imprint curves drawn through a face without cutting it — e.g. a
    # partner's rim outside its domain — change nothing and must not set
    # `touched`, or an untouched operand would be needlessly restaged.
    wires_original(S,arcs,cycles,region)=all(
        c->all(pair->begin
                ar=arcs[pair[1]]
                (ar.key isa Tuple && length(ar.key)>=4 &&
                 ar.key[1]===:e) || return false
                ei=findfirst(==(ar.key[2]),S.ctags)
                ei===nothing && return false
                e=S.edges[ei];lo,hi=minmax(e.t0,e.t1)
                ar.key[3]==lo && ar.key[4]==hi
            end, cycles[c]), region)
    for i in 1:N
        S=reps[i];es=esplits[i]
        extras=[begin
                    f=S.faces[fidx]
                    ea=NamedTuple[]
                    by_winner=Dict{Int,Vector{NamedTuple}}()
                    for spec in esec_imps[i][fidx]
                        push!(get!(Vector{NamedTuple},by_winner,spec.wside),
                              spec)
                    end
                    for w in sort!(collect(keys(by_winner)))
                        append!(ea,_brep_esec_arcs(reps[w],S,f,
                                                 by_winner[w],esplits[w],
                                                 w,tol))
                    end
                    arcs=copy(ea)
                    for j in sort!(collect(keys(imps[i][fidx])))
                        append!(arcs,_brep_imprint_arcs(
                            S,reps[j],f,imps[i][fidx][j],esplits[j],
                            secs_pf[i][fidx],j,arcs,tol))
                    end
                    arcs
                end for fidx in eachindex(S.faces)]
        for (fidx,f) in enumerate(S.faces)
            regions,arcs,cycles=_brep_face_regions(
                S,f,i,es,secs_pf[i][fidx],extras[fidx],tol,caller)
            emb_cands=isvol[i] ?
                _occ_sheet_cut_arcs(secs_pf[i][fidx],extras[fidx],sec_ops,
                    reps,isvol,regions,arcs,cycles) : NamedTuple[]
            isvol[i] || (regions=_brep_regions_sheet_order(S,f,regions,arcs,
                cycles,opof,ar->_occ_arc_operand_edge(reps,i,ar),
                (j,region)->_occ_region_in_operand(reps[j],f,arcs,cycles,
                                                   region,tol,caller)))
            # where the face builder's path walk starts each piece of a sheet
            # (`_brep_path_order`); the piece order stays the rule above
            pfirsts=nothing
            if !isvol[i]
                po=_brep_path_order(S,f,regions,arcs,cycles,tol;sheet=true)
                if po!==nothing
                    pfirsts=Dict{Int,Tuple{Any,Bool}}()
                    for (r,pf) in zip(po[1],po[2])
                        pfirsts[r[1]]=pf
                    end
                end
            end
            (length(regions)==1 &&
             wires_original(S,arcs,cycles,regions[1])) ||
                (touched[i]=true)
            cofaces=get(coinc_by_face[i],fidx,Tuple{Int,Int}[])
            for (ri,region) in enumerate(regions)
                uv=_brep_region_sample(arcs,cycles,region,tol,caller)
                P=_brep_surface_eval(f.sg,uv[1],uv[2])
                same_p=Int[];opp_p=Int[]
                for (oj,ofidx) in cofaces
                    of=reps[oj].faces[ofidx]
                    uv2=_brep_surface_uv(of.sg,P)
                    _brep_uv_in_face(reps[oj].edges,of,uv2,tol) || continue
                    sameside=(f.orev*of.orev*_b3dot(f.sg.axis,of.sg.axis))>0
                    push!(sameside ? same_p : opp_p,oj)
                end
                coincident=!isempty(same_p)||!isempty(opp_p)
                # containing volume operands only — sheets own no inside
                # cell, and coincident partners classify through same_p/opp_p
                cont=Int[]
                for k in 1:N
                    k==i && continue
                    !isvol[k] && continue
                    (k in same_p || k in opp_p) && continue
                    _brep_point_in_solid(reps[k],P,tol,caller) || continue
                    push!(cont,k)
                end
                local lin,lout,linL,loutL
                if isvol[i]
                    lin=_brep_bit(i);lout=UInt64(0)
                    linL=lin;loutL=lout
                    for oj in same_p
                        isvol[oj] && (lin|=_brep_bit(oj))
                        linL|=_brep_bit(oj)
                    end
                    for oj in opp_p
                        isvol[oj] && (lout|=_brep_bit(oj))
                        loutL|=_brep_bit(oj)
                    end
                    for k in cont
                        b=_brep_bit(k);lin|=b;lout|=b;linL|=b;loutL|=b
                    end
                else
                    # a sheet's own membership is material, not a cell —
                    # masks take only the adjacent volume cells while the
                    # keep labels see the full operand set
                    lin=UInt64(0);lout=UInt64(0)
                    for oj in same_p
                        isvol[oj] && (lin|=_brep_bit(oj))
                    end
                    for oj in opp_p
                        isvol[oj] && (lout|=_brep_bit(oj))
                    end
                    for k in cont
                        b=_brep_bit(k);lin|=b;lout|=b
                    end
                    linL=_brep_bit(i)|lin;loutL=_brep_bit(i)|lout
                    for oj in vcat(same_p,opp_p)
                        b=_brep_bit(oj);linL|=b;loutL|=b
                    end
                end
                keep_in=_brep_label_keep(op,linL,nobj)
                keep_out=_brep_label_keep(op,loutL,nobj)
                uses=Tuple{UInt64,Int}[]
                if coincident
                    owner=minimum(vcat(i,same_p,opp_p))
                    if owner!=i
                        touched[i]=true
                        # the owner's piece stands in for this sheet's own
                        # region in its image order
                        isvol[i] || _occ_mark_standin!(sheet_out,kept,owner,
                                                       i,ri,P,tol)
                        # a volume's draft solid holds the owner's piece of
                        # the wall where its own face was (two boxes with a
                        # sheet across their shared wall: Gmsh 4.15.2 starts
                        # box 2's shell at that wall)
                        if isvol[i] && isvol[owner] && f.sg.occ===:plane
                            for (fo,ks) in enumerate(kept)
                                get(ks,:oi,0)==owner || continue
                                ks.sg.occ===:plane || continue
                                _brep_planes_coincident(ks.sg,f.sg) || continue
                                uvo=_brep_surface_uv(ks.sg,P)
                                _occ_spec_in_uv(ks,uvo[1],uvo[2],tol) ||
                                    continue
                                any(t->t[1]==i,get(ks,:also,())) && break
                                also=vcat(get(ks,:also,Tuple{Int,Float64}[]),
                                          [(i,length(kept)+0.5)])
                                kept[fo]=merge(ks,(also=also,))
                                break
                            end
                        end
                        continue
                    end
                    if !isempty(opp_p) &&
                            (op===:union || op===:intersection)
                        touched[i]=true;continue
                    end
                    keep_in && push!(uses,(lin,f.orev))
                    keep_out && push!(uses,(lout,-f.orev))
                else
                    keep_in && push!(uses,(lin,f.orev))
                    keep_out && push!(uses,(lout,-f.orev))
                end
                wires=[ [ (key=arcs[k].key,fwd=fwd,pc=arcs[k].pc,
                           t0=arcs[k].t0,t1=arcs[k].t1,crv=arcs[k].crv,
                           vt0=arcs[k].vt0,vt1=arcs[k].vt1,neg=arcs[k].neg)
                         for (k,fwd) in cycles[c] ] for c in region ]
                pf=pfirsts===nothing ? nothing : get(pfirsts,region[1],nothing)
                if !isvol[i] && isempty(lin) && isempty(lout)
                    # sheet region touching no volume — a free result face
                    if _brep_label_keep(op,linL|loutL,nobj) ||
                            !isempty(uses)
                        push!(sheet_out,
                              (sg=f.sg,stag=f.stag,wires=wires,
                               uses=Tuple{UInt64,Int}[],oi=i,ruv=uv,rk=ri,sgn=1,
                               sev=sec_edges,pfirst=pf))
                    else
                        touched[i]=true
                    end
                    continue
                end
                if op===:union && length(uses)==2
                    # a wall between two kept cells is internal to a fuse —
                    # for sheet operands it stays a standalone piece instead
                    if isvol[i]
                        empty!(uses);touched[i]=true;continue
                    else
                        push!(sheet_out,(sg=f.sg,stag=f.stag,wires=wires,
                                         uses=Tuple{UInt64,Int}[],oi=i,
                                         ruv=uv,rk=ri,sgn=1,sev=sec_edges,
                                         pfirst=pf))
                        continue
                    end
                end
                isempty(uses) && (touched[i]=true;continue)
                if !isvol[i] && op===:intersection
                    # a kept sheet region under intersection IS the result
                    # face — upstream binds the section as the sheet's
                    # image; it is not a cell wall of any volume piece
                    push!(sheet_out,(sg=f.sg,stag=f.stag,wires=wires,
                                     uses=Tuple{UInt64,Int}[],oi=i,ruv=uv,rk=ri,
                                     sgn=1,sev=sec_edges,pfirst=pf))
                    continue
                end
                emb=NamedTuple[]
                for ar in emb_cands
                    q=_brep_pc_eval(ar.pc,(ar.t0+ar.t1)/2)
                    _occ_spec_in_uv((wires=wires,),q[1],q[2],tol) &&
                        push!(emb,ar)
                end
                push!(kept,(sg=f.sg,stag=f.stag,wires=wires,uses=uses,
                            sgn=uses[1][2],oi=i,ruv=uv,rk=ri,sev=sec_edges,
                            emb=emb,pfirst=isvol[i] ? nothing : pf))
            end
        end
    end
    if op===:union
        # Volume faces unify the same way sheets do: abutting operands
        # carry coincident rim edges under distinct operand keys, so a
        # fuse that keeps both coplanar partners would otherwise emit the
        # shared seam as two curves that each occur once in the shell.
        # Relabel the rims first, then merge coplanar partners — OCC's
        # same-domain unification produces one merged face.
        kept=_occ_shared_rim_keys(kept,tol)
        kept=_brep_unify_union(kept,tol,caller)
        sheet_out=_occ_shared_rim_keys(sheet_out,tol)
        # operands whose rims meet a merge partner are *modified* — the
        # union replaces them by a shared face, so leaving `touched`
        # false would republish the operand verbatim beside the merge
        uf=collect(eachindex(sheet_out))
        findr=function(x)
            while uf[x]!=x;uf[x]=uf[uf[x]];x=uf[x] end
            x
        end
        for x in eachindex(sheet_out), y in x+1:length(sheet_out)
            _brep_unifiable(sheet_out[x],sheet_out[y],tol) || continue
            join=any(w->any(a->any(w2->any(b->b.key==a.key,w2),
                                     sheet_out[y].wires),
                            w),sheet_out[x].wires)
            if join
                ra,rb=findr(x),findr(y)
                ra!=rb && (uf[ra]=rb)
            end
        end
        comps=Dict{Int,Vector{Int}}()
        for x in eachindex(sheet_out)
            push!(get!(Vector{Int},comps,findr(x)),x)
        end
        for mem in values(comps)
            length(mem)>1 || continue
            for mi in mem
                oi=get(sheet_out[mi],:oi,0)
                oi>0 && (touched[oi]=true)
            end
        end
        sheet_out=_brep_unify_union(sheet_out,tol,caller)
    end
    if op===:fragments && length(kept)>1 && !all(isvol)
        # General Fuse shares coincident boundary edges between sheets that
        # touch along a rim (two abutting rectangles): one curve bounds both
        # faces, so both operands are modified. Only rims used once in the
        # kept set relabel (`_occ_shared_rim_keys`), so closed shells keep
        # their own edges.
        before=[Any[ar.key for w in s.wires for ar in w] for s in kept]
        kept=_occ_shared_rim_keys(kept,tol)
        for (k,s) in enumerate(kept)
            for w in s.wires, a in w
                a.key in before[k] && continue
                touched[s.oi]=true
                for (k2,s2) in enumerate(kept)
                    a.key in before[k2] && (touched[s2.oi]=true)
                end
            end
        end
    end
    op===:intersection &&
        (kept=_brep_unify_union(
            _occ_shared_rim_keys(kept,tol),tol,caller;same_uses=true))
    return kept,sheet_out,touched
end

# Relabel boundary arcs that trace the same 3-D segment in different
# operand faces onto a shared canonical key. `_brep_unify_union` groups
# merge components by `(:e,ctag)` keys, and `_brep_merge_union_faces`
# drops interior arcs only within a key group — both miss distinct
# operand edges that merely coincide in space, so without relabeling an
# adjacent pair of coplanar sheets never fuses. Coincidence is judged on
# evaluated endpoints, not params: partner rims run opposite directions.
#
# `cross=true` (fragments of volumes): every edge coincident with another
# operand's edge relabels, however many faces of its own operand use it —
# General Fuse shares an edge along which two solids touch (two boxes
# meeting along an edge keep one curve there).
function _occ_shared_rim_keys(specs,tol;cross::Bool=false)
    locs=Tuple{Int,Int,Int}[]
    # Relabeling matters for rims left dangling: a count-1 key references
    # no partner in the kept set (its coincident sibling face dropped or
    # bounds another cell), so it must weld onto the coincident partner's
    # canon. When BOTH sides already wire a kept partner (count≥2 each)
    # they belong to separate valid shells — unifying them would fuse
    # faces across result cells.
    counts=Dict{Any,Int}()
    for (si,spec) in enumerate(specs),(wi,w) in enumerate(spec.wires),
        (ai,ar) in enumerate(w)
        push!(locs,(si,wi,ai))
        counts[ar.key]=get(counts,ar.key,0)+1
    end
    length(locs)<2 && return specs
    idx=Dict{Tuple{Int,Int,Int},Int}(l=>k for (k,l) in enumerate(locs))
    # parity union-find: `par[x]` is the direction flip from x to its
    # parent — 0 when both records parametrize the shared segment in the
    # same direction, 1 when anti-parallel. The emitted curve follows the
    # canonical arc's record, so a relabeled arc whose own record runs
    # opposite must flip `fwd` to keep `fwd⊻neg` signed against the
    # canonical direction.
    uf=collect(eachindex(locs));par=zeros(Int,length(locs))
    function findr(x)
        if uf[x]!=x
            r,p=findr(uf[x])
            uf[x]=r;par[x]=par[x]⊻p
        end
        return uf[x],par[x]
    end
    for x in eachindex(locs), y in x+1:length(locs)
        sx,wx,ax=locs[x];sy,wy,ay=locs[y]
        sx==sy && continue
        a1=specs[sx].wires[wx][ax];a2=specs[sy].wires[wy][ay]
        a1.crv.kind===:degenerate && continue
        a2.crv.kind===:degenerate && continue
        a1.key==a2.key && continue
        if cross
            get(specs[sx],:oi,0)!=get(specs[sy],:oi,0) || continue
        else
            (get(counts,a1.key,0)==1 || get(counts,a2.key,0)==1) || continue
        end
        _brep_same_curve3d(a1.crv,a2.crv,tol) || continue
        p1a=_brep_vertex_eval(a1.crv,a1.vt0)
        p1b=_brep_vertex_eval(a1.crv,a1.vt1)
        p2a=_brep_vertex_eval(a2.crv,a2.vt0)
        p2b=_brep_vertex_eval(a2.crv,a2.vt1)
        d=if _b3dist(p1a,p2a)<tol && _b3dist(p1b,p2b)<tol
            0
        elseif _b3dist(p1a,p2b)<tol && _b3dist(p1b,p2a)<tol
            1
        else
            continue
        end
        # two arcs of one closed conic can share both endpoints and still be
        # different edges — the two halves of a great circle between a
        # sphere's poles; the same segment also shares its midpoint
        pm1=_brep_vertex_eval(a1.crv,(a1.vt0+a1.vt1)/2)
        pm2=_brep_vertex_eval(a2.crv,(a2.vt0+a2.vt1)/2)
        _b3dist(pm1,pm2)<1e-6*max(1.0,_b3norm(pm1)) || continue
        ra,pa=findr(x);rb,pb=findr(y)
        ra!=rb && (uf[ra]=rb;par[ra]=pa⊻pb⊻d)
    end
    canon=Dict{Int,Any}();canon_par=Dict{Int,Int}()
    canon_arc=Dict{Int,Any}()
    out=NamedTuple[]
    for (si,spec) in enumerate(specs)
        wires=map(enumerate(spec.wires)) do (wi,w)
            map(enumerate(w)) do (ai,ar)
                li=idx[(si,wi,ai)];r,pi=findr(li)
                ck=get(canon,r,nothing)
                if ck===nothing
                    # first arc of the group becomes the canonical record —
                    # remember its parity so partners measure direction
                    # against it
                    canon[r]=ar.key;canon_par[r]=pi;canon_arc[r]=ar
                    return ar
                end
                ck==ar.key && return ar
                # The emitted edge materializes the canonical arc's curve
                # record, so the relabeled arc's pcurve must be re-expressed
                # in that record's parameter: the partner edge generally has
                # another origin or runs the other way (two abutting boxes'
                # coincident edges do), and a pcurve left in its own
                # parameter traces the shared edge from the wrong end on this
                # face — the wire then encloses a wrong area.
                moved=_occ_rim_reparam(ar,canon_arc[r],ck,tol)
                moved===nothing || return moved
                # flip `fwd` when this arc's own record is anti-parallel to
                # the canonical record that the emitted edge materializes
                flip=pi⊻canon_par[r]
                flip==1 ? merge(ar,(key=ck,fwd=!ar.fwd)) :
                          merge(ar,(key=ck,))
            end
        end
        push!(out,merge(spec,(wires=wires,)))
    end
    return out
end

# Re-express a rim arc on the canonical arc's curve record `ca.crv` — the
# member→canonical affine parameter map composed into the pcurve, exactly as
# `_brep_merge_edge_pieces` relabels fused pieces. Returns `nothing` when the
# two records afford no affine map or the pcurve no reparametrization (the
# caller then keeps the key-only relabel).
function _occ_rim_reparam(ar,ca,ck,tol)
    ar.crv===ca.crv && return merge(ar,(key=ck,))
    mp=_brep_canonical_map(ar.crv,ca.crv,ar.vt0,tol)
    mp===nothing && return nothing
    α,β=mp
    abs(abs(α)-1.0)<=1e-12 && (α=α<0 ? -1.0 : 1.0)
    vlo,vhi=minmax(α*ar.vt0+β,α*ar.vt1+β)
    if ca.crv.kind===:circle || ca.crv.kind===:ellipse
        # the angular lift may sit whole turns off the canonical arc's span
        clo=min(ca.vt0,ca.vt1)
        k=round((clo-vlo)/_OCC_TWO_PI)
        β+=k*_OCC_TWO_PI;vlo+=k*_OCC_TWO_PI;vhi+=k*_OCC_TWO_PI
    end
    γ,δ=ar.neg ? (-1/α,β/α) : (1/α,-β/α)
    _brep_pc_reparamable(ar.pc,γ,tol) || return nothing
    pc2,f=_brep_pc_reparam(ar.pc,γ,δ,tol,"OCC Boolean")
    fwd2=xor(ar.fwd,α<0,ar.neg,f)
    return merge(ar,(key=ck,fwd=fwd2,pc=pc2,crv=ca.crv,vt0=vlo,vt1=vhi,
                     neg=f,t0=f ? -vhi : vlo,t1=f ? -vlo : vhi))
end

# uv containment against a kept region spec's wires (outer + holes —
# parity toggles per wire)
function _occ_spec_in_uv(spec,pu,pv,tol)
    # The +u ray at pv must miss the wire vertices: through a vertex where a
    # wire is tangent to the ray (a hole circle's leftmost point, as on
    # component8.step's end face) the endpoint rule counts one crossing
    # where there are none or two. Move pv off every vertex by a step far
    # below any region's size.
    scale=1.0
    for w in spec.wires, ar in w, t in (ar.t0,ar.t1)
        q=_brep_pc_eval(ar.pc,t)
        scale=max(scale,abs(q[1]),abs(q[2]))
    end
    for k in 1:8
        clash=false
        for w in spec.wires, ar in w, t in (ar.t0,ar.t1)
            q=_brep_pc_eval(ar.pc,t)
            q[1]>pu-1e-9*scale && abs(q[2]-pv)<=1e-9*scale && (clash=true;break)
        end
        clash || break
        pv+=1e-7*scale*k
    end
    inside=false
    for w in spec.wires
        c=0
        for ar in w
            c+=_brep_pc_ray_crossings(ar.pc,ar.t0,ar.t1,pu,pv,tol)
        end
        isodd(c) && (inside=!inside)
    end
    return inside
end

# One face's 3-D tangent at an edge midpoint — the fan's reference direction.
function _occ_edge_tangent(crv,t,tol)
    crv.kind===:degenerate && return nothing
    if crv.kind===:line
        return crv.d
    end
    # B-spline records (including generated section curves, which carry no
    # t0/t1 on the record) evaluate an exact derivative through the OCC
    # curve evaluators.
    crv.kind===:bspline &&
        return _model_occ_curve_d2(crv.curve,t)[2]
    dt=0.25*max(tol,hasproperty(crv,:t1) ? abs(crv.t1-crv.t0) : 1.0)
    a=_brep_curve_eval(crv,t-dt);b=_brep_curve_eval(crv,t+dt)
    return _b3(b,a)
end

# Decompose kept face specs into result cells. Two uses land in the same
# cell when every shared edge pairs them through the angular fan: at an edge
# the incident faces sort by in-plane radial direction, consecutive faces'
# adjacent wedges pair the uses on the wedge's side, and a face alone on a
# free edge merges its own sides. Uses never paired into a cell keep their
# volume-membership mask — a cell emits a solid only when its mask passes
# the op's keep rule, so dropped regions emit no solid while their boundary
# faces may still materialize.
function _occ_mixed_cells(kept,op::Symbol,nobj::Int,caller)
    tol=_BREP_TOL
    # result-edge incidence table (one fan entry per spec per edge)
    emap=Dict{Any,Int}();inc=Vector{Tuple{Int,NamedTuple}}[]
    for (fi,spec) in enumerate(kept), wire in spec.wires, ar in wire
        ei=get(emap,ar.key,0)
        if ei==0
            ei=length(inc)+1;emap[ar.key]=ei
            push!(inc,Tuple{Int,NamedTuple}[])
        end
        push!(inc[ei],(fi,ar))
    end
    uflat=Tuple{Int,Int}[]
    for (fi,spec) in enumerate(kept),ui in eachindex(spec.uses)
        push!(uflat,(fi,ui))
    end
    pos=Dict{Tuple{Int,Int},Int}(u=>k for (k,u) in enumerate(uflat))
    uf=collect(eachindex(uflat))
    function findx(x)
        r=x;while uf[r]!=r;uf[r]=uf[uf[r]];r=uf[r];end
        while uf[x]!=r;uf[x],x=r,uf[x];end
        r
    end
    function uni(a,b)
        ra,rb=findx(a),findx(b)
        ra!=rb && (uf[ra]=rb)
        return nothing
    end
    function useid(fi,sgn)
        for (ui,u) in enumerate(kept[fi].uses)
            u[2]==sgn && return pos[(fi,ui)]
        end
        return 0
    end
    for lst in inc
        # a pole is a point: no two sides meet there
        lst[1][2].crv.kind===:degenerate && continue
        # one row per use: a closed face meets itself at its seam
        if length(lst)==1
            fi=lst[1][1]
            a=useid(fi,+1);b=useid(fi,-1)
            a!=0 && b!=0 && uni(a,b)
            continue
        end
        ar0=lst[1][2]
        tm=(ar0.vt0+ar0.vt1)/2
        Pe=_brep_curve_eval(ar0.crv,tm)
        t=_occ_edge_tangent(ar0.crv,tm,tol)
        if t===nothing || _b3norm(t)<tol
            for (a,_) in lst,(b,_) in lst
                a<b || continue
                for s in (1,-1)
                    x=useid(a,s);y=useid(b,s)
                    x!=0 && y!=0 && uni(x,y)
                end
            end
            continue
        end
        t=_b3unit(t)
        # stable basis of the fan plane
        ref=abs(t[1])<0.9 ? (1.0,0.0,0.0) : (0.0,1.0,0.0)
        u1=_b3unit(_b3cross(t,ref));u2=_b3cross(t,u1)
        rows=NamedTuple[]
        for (fi,ar) in lst
            spec=kept[fi]
            tm2=(ar.t0+ar.t1)/2
            uvm=_brep_pc_eval(ar.pc,tm2)
            n=_brep_surface_normal(spec.sg,uvm[1],uvm[2])
            # the fan radial must aim at the region's LOCAL interior side at
            # this edge — a spec's stored interior sample can sit on the
            # wrong side of a short arc of a non-convex region (e.g. a
            # contour loop kissing the sheet boundary leaves the outside
            # region a self-touching wire whose global sample lies inside
            # a lobe). Nudge the edge midpoint in uv ⊥ the arc tangent and
            # keep the side that lands inside this spec's wires.
            Pin=nothing
            dt=_brep_pc_tangent(ar.pc,tm2)
            dn=hypot(dt[1],dt[2])
            if dn>0
                nx,ny=-dt[2]/dn,dt[1]/dn
                ext=max(_brep_pc_uv_extent(ar.pc,ar.t0,ar.t1),tol)
                for fδ in (1e-2,1e-3,1e-1,1e-4)
                    δ=fδ*ext
                    pt=nothing;nside=0
                    for sgn in (1,-1)
                        q=(uvm[1]+sgn*δ*nx,uvm[2]+sgn*δ*ny)
                        _occ_spec_in_uv(spec,q[1],q[2],tol) || continue
                        nside+=1;pt=q
                    end
                    nside==1 || continue
                    Pin=_brep_surface_eval(spec.sg,pt[1],pt[2])
                    break
                end
            end
            Pin===nothing && (Pin=_brep_surface_eval(
                spec.sg,spec.ruv[1],spec.ruv[2]))
            r=_b3(Pin,Pe);r=_b3(r,_b3mul(t,_b3dot(r,t)))
            rl=_b3norm(r);rl<tol && continue
            r=(r[1]/rl,r[2]/rl,r[3]/rl)
            push!(rows,(fi=fi,θ=atan(_b3dot(r,u2),_b3dot(r,u1)),n=n))
        end
        sort!(rows,by=x->x.θ)
        mlen=length(rows)
        for k in 1:mlen
            ra=rows[k];rb2=rows[mod1(k+1,mlen)]
            bisθ=k==mlen ? (ra.θ+rb2.θ+2π)/2 : (ra.θ+rb2.θ)/2
            b=_b3mul(u1,cos(bisθ)) .+ _b3mul(u2,sin(bisθ))
            sa=_b3dot(b,ra.n)>0 ? -1 : 1
            sb=_b3dot(b,rb2.n)>0 ? -1 : 1
            x=useid(ra.fi,sa);y=useid(rb2.fi,sb)
            x!=0 && y!=0 && uni(x,y)
        end
    end
    classes=Dict{Int,Vector{Int}}()
    for k in eachindex(uflat)
        push!(get!(Vector{Int},classes,findx(k)),k)
    end
    cells=NamedTuple[]
    for members in values(classes)
        mask=UInt64(0)
        for k in members
            fi,ui=uflat[k];mask|=kept[fi].uses[ui][1]
        end
        order=minimum(uflat[k][1] for k in members)
        push!(cells,(mask=mask,members=members,order=order))
    end
    sort!(cells,by=c->c.order)
    return cells,uflat
end

# Whether a produced face's geometry lies on sheet operand `i`'s original
# domain — its uv footprint on the partner face record must coincide and the
# sample must land inside the original wire. Credit for shared/coincident
# pieces resolves this way rather than by owner, matching OCC's image maps
# listing the shared face under every operand covering it.
function _occ_spec_on_sheet(repi,spec,P,tol)
    for of in repi.faces
        of.sg.occ===spec.sg.occ || continue
        if of.sg.occ===:plane
            _brep_planes_coincident(of.sg,spec.sg) || continue
        else
            # curved carriers coincide only for verbatim same records here
            spec.stag==of.stag || continue
        end
        uv=_brep_surface_uv(of.sg,P)
        _brep_uv_in_face(repi.edges,of,uv,10tol) && return true
    end
    return false
end

# Sheet-operand credit mask of an emitted face: every sheet operand whose
# original domain covers any of the face's sampled points.
function _occ_face_credits(reps,isvol,spec,tol)
    credit=UInt64(0)
    pts=NTuple{3,Float64}[]
    # a region's interior sample decides alone: an edge midpoint can sit on
    # a partner sheet's rim (two abutting rectangles) without the face
    # lying on that sheet
    if hasproperty(spec,:ruv)
        push!(pts,_brep_surface_eval(spec.sg,spec.ruv[1],spec.ruv[2]))
    else
        for wire in spec.wires, ar in wire
            push!(pts,_brep_curve_eval(ar.crv,(ar.vt0+ar.vt1)/2))
        end
    end
    for i in eachindex(reps)
        isvol[i] && continue
        for P in pts
            _occ_spec_on_sheet(reps[i],spec,P,tol) || continue
            credit|=_brep_bit(i);break
        end
    end
    return credit
end

# Newell normal (unnormalized) of a closed chain of 3-D samples.
function _occ_newell(pts)
    n=(0.0,0.0,0.0)
    for i in eachindex(pts)
        p=pts[i];q=pts[mod1(i+1,length(pts))]
        n=(n[1]+(p[2]-q[2])*(p[3]+q[3]),
           n[2]+(p[3]-q[3])*(p[1]+q[1]),
           n[3]+(p[1]-q[1])*(p[2]+q[2]))
    end
    return n
end

# 3-D samples along a chain of (curve, from, to) traversals.
function _occ_chain_samples(trav)
    pts=NTuple{3,Float64}[]
    for (crv,a,b) in trav
        for k in 0:3
            push!(pts,_brep_vertex_eval(crv,a+(b-a)*k/4))
        end
    end
    return pts
end

# Position (wire index, signed parameter) on the source face's outer wire of
# the source edge that a foreign arc lies on, or `nothing`.
function _occ_source_slot(rep,src,ar)
    ar.crv.kind===:degenerate && return nothing
    pm=_brep_vertex_eval(ar.crv,(ar.vt0+ar.vt1)/2)
    scale=max(1.0,abs(pm[1]),abs(pm[2]),abs(pm[3]))
    for (k,(e,sg,_)) in enumerate(src)
        ed=rep.edges[e]
        ed.curve.kind===:degenerate && continue
        t=_brep_curve_param(ed.curve,pm,(ed.t0+ed.t1)/2)
        t===nothing && continue
        lo,hi=minmax(ed.t0,ed.t1)
        (lo-_BREP_TOL<=t<=hi+_BREP_TOL) || continue
        _b3dist(_brep_curve_eval(ed.curve,t),pm)<=1e-9*scale || continue
        return (k,sg>0 ? t : -t)
    end
    return nothing
end

# A rebuilt planar sheet face in OpenCASCADE's form. General Fuse keeps the
# face's natural normal: the outer wire winds counterclockwise about the
# source face's normal (its outer wire's winding) and every hole the other
# way. Its stored cycle keeps the source's edge order from the first piece
# of the source face's first edge, a shared rim taken over from another
# operand included where the source had its own: Gmsh 4.15.2 stores two
# abutting rectangles' fragments as 1,2,3,4 and 5,6,7,-2
# (`getBoundary(...; combined=false)`).
#
# The block order of every edge of sheet operand `rep`'s rebuilt face, over
# all its pieces `specs`: its own edges in stored (chain) order, each one's
# pieces by parameter, then the section edges; every edge stores its start
# vertex first (BRepBuilderAPI_MakeEdge, and the operation's new edges).
# Returns arc key => rank.
function _occ_sheet_block_rank(specs,rep)
    src=rep.faces[1].wires[1]
    srcpos=Dict{Int,Int}()
    for (k,(e,_,_)) in enumerate(src)
        srcpos[rep.ctags[e]]=k
    end
    arcs=Any[];seen=Set{Any}()
    for spec in specs, w in spec.wires, ar in w
        ar.key in seen && continue
        push!(seen,ar.key);push!(arcs,ar)
        # measured only for sheets cut by solids' faces: another sheet's
        # edge lying on it (simple3.geo) enters the splitter otherwise
        key=ar.key
        (key isa Tuple && length(key)>=4 && key[1]===:e &&
         !haskey(srcpos,key[2])) && return nothing
        (key isa Tuple && (key[1]===:e || key[1]===:s)) || return nothing
    end
    n=length(arcs)
    pts=NTuple{3,Float64}[]
    function vid(q)
        for (i,p) in enumerate(pts)
            _b3dist(p,q)<=_occ_confusion() && return i
        end
        push!(pts,q);return length(pts)
    end
    sv=Vector{NTuple{2,Int}}(undef,n)
    ord=Vector{Tuple{Int,Int,Float64}}(undef,n)
    for (k,ar) in enumerate(arcs)
        lo,hi=minmax(ar.vt0,ar.vt1)
        sv[k]=(vid(_brep_vertex_eval(ar.crv,lo)),vid(_brep_vertex_eval(ar.crv,hi)))
        key=ar.key
        pos=key isa Tuple && length(key)>=4 && key[1]===:e ?
            get(srcpos,key[2],0) : 0
        ord[k]=pos>0 ? (0,pos,lo) : (1,k,0.0)
    end
    out=_brep_level_blocks(sv,sortperm(ord),length(pts))
    rank=Dict{Any,Int}()
    vpts=NTuple{3,Float64}[]     # vertices in the splitter's map order
    vin=falses(length(pts))
    for (r,k) in enumerate(out)
        rank[arcs[k].key]=r
        for v in sv[k]
            vin[v] || (vin[v]=true;push!(vpts,pts[v]))
        end
    end
    return rank,vpts
end

# A sheet face a solid's faces split along a section is traced by the wire
# splitter's path walk: over the block's vertices in map order, each one's
# unused outgoing edge starts a loop along the face's orientation, stored
# backwards, so Gmsh lists it from the edge before that one (`brank`, from
# `_occ_sheet_block_rank`): a rectangle crossing a box's x = 0 face lists
# its outside piece from its x-minimum edge and its inside piece from the
# cut (Gmsh 4.15.2). Sheets cut only by sheets keep the rule below.
function _occ_sheet_spec_canon(spec,rep,split::Bool=false,brank=nothing)
    spec.sg.occ===:plane || return spec
    src=rep.faces[1].wires[1]
    ns=_occ_newell(_occ_chain_samples(
        [(rep.edges[e].curve,sg>0 ? rep.edges[e].t0 : rep.edges[e].t1,
          sg>0 ? rep.edges[e].t1 : rep.edges[e].t0) for (e,sg,_) in src]))
    trav(w)=[(ar.crv,(ar.fwd⊻ar.neg) ? ar.vt0 : ar.vt1,
              (ar.fwd⊻ar.neg) ? ar.vt1 : ar.vt0) for ar in w]
    normals=[_occ_newell(_occ_chain_samples(trav(w))) for w in spec.wires]
    isempty(normals) && return spec
    outer=argmax([abs(_b3dot(n,ns)) for n in normals])
    srcpos=Dict{Int,Tuple{Int,Int}}()
    for (k,(e,sg,_)) in enumerate(src)
        srcpos[rep.ctags[e]]=(k,sg)
    end
    wires=map(enumerate(spec.wires)) do (wi,w)
        d=_b3dot(normals[wi],ns)
        if (wi==outer) == (d<0)
            w=[merge(ar,(fwd=!ar.fwd,)) for ar in Iterators.reverse(w)]
        end
        n=length(w)
        start=nothing
        begin
            best=nothing
            for (k,ar) in enumerate(w)
                (ar.key isa Tuple && length(ar.key)>=4 && ar.key[1]===:e) ||
                    continue
                pos=get(srcpos,ar.key[2],nothing)
                # OpenCASCADE starts a sheet face it cut at the last piece
                # of its source wire's last edge and stores it backwards
                # from there (published with `stored_rev`): Gmsh 4.15.2
                # numbers a split square's left edge Curve 1 and its corner
                # (0,1) Point 1. A sheet only joined at its rim keeps its
                # chain from the first edge.
                r=if pos!==nothing
                    split ? (-pos[1],pos[2]>0 ? -ar.key[3] : ar.key[4]) :
                        (pos[1],pos[2]>0 ? ar.key[3] : -ar.key[4])
                else
                    # a rim taken over from another operand sits where the
                    # source edge it replaced was
                    sl=_occ_source_slot(rep,src,ar)
                    sl===nothing ? nothing : split ? (-sl[1],-sl[2]) : sl
                end
                r===nothing && continue
                (best===nothing || r<best[1]) && (best=(r,k))
            end
            start=best===nothing ? 1 : best[2]
        end
        # the face builder's path walk (`_brep_path_order`) decides where
        # the outer wire starts
        pf=wi==outer ? get(spec,:pfirst,nothing) : nothing
        if pf!==nothing
            k=findfirst(ar->ar.key==pf[1] && ar.fwd==pf[2],w)
            k===nothing && (k=findfirst(ar->ar.key==pf[1],w))
            k===nothing || return k==1 ? w : vcat(w[k:n],w[1:k-1])
        end
        if split && brank!==nothing && wi==outer
            rank,vpts=brank
            e1=0;r1=(typemax(Int),typemax(Int))
            for (k,ar) in enumerate(w)
                p=_brep_vertex_eval(ar.crv,(ar.fwd⊻ar.neg) ? ar.vt0 : ar.vt1)
                vr=findfirst(q->_b3dist(q,p)<=_occ_confusion(),vpts)
                r=(vr===nothing ? typemax(Int) : vr,
                   get(rank,ar.key,typemax(Int)))
                r<r1 && (r1=r;e1=k)
            end
            e1==0 || (start=mod1(e1-1,n))
        end
        start==1 ? w : vcat(w[start:n],w[1:start-1])
    end
    return merge(spec,(wires=wires,))
end

# The operand edge (other than operand `i`'s) a section arc lies on:
# (operand, position in its stored edge order, parameter), or `nothing`.
function _occ_arc_operand_edge(reps,i::Int,ar)
    ar.crv.kind===:degenerate && return nothing
    pm=_brep_vertex_eval(ar.crv,(ar.vt0+ar.vt1)/2)
    scale=max(1.0,abs(pm[1]),abs(pm[2]),abs(pm[3]))
    for (j,r) in enumerate(reps)
        j==i && continue
        pos=0
        for face in r.faces, w in face.wires, (e,_,_) in w
            pos+=1
            ed=r.edges[e]
            ed.curve.kind===:degenerate && continue
            t=_brep_curve_param(ed.curve,pm,(ed.t0+ed.t1)/2)
            t===nothing && continue
            lo,hi=minmax(ed.t0,ed.t1)
            (lo-_BREP_TOL<=t<=hi+_BREP_TOL) || continue
            _b3dist(_brep_curve_eval(ed.curve,t),pm)<=1e-9*scale || continue
            return (j,pos,t)
        end
    end
    return nothing
end

# Whether a region of face `f` lies on a face of operand rep `R` (a sheet
# piece covered by another sheet) or inside it (a solid).
function _occ_region_in_operand(R,f,arcs,cycles,region,tol,caller)
    uv=_brep_region_sample(arcs,cycles,region,tol,caller)
    P=_brep_surface_eval(f.sg,uv[1],uv[2])
    for of in R.faces
        uv2=_brep_surface_uv(of.sg,P)
        _b3dist(_brep_surface_eval(of.sg,uv2[1],uv2[2]),P)<=1e-7*max(1.0,
            abs(P[1]),abs(P[2]),abs(P[3])) || continue
        _brep_uv_in_face(R.edges,of,uv2,tol) && return true
    end
    return false
end

# Record on the owner's piece covering `P` that it stands in for region `ri`
# of sheet operand `i` (`standin`: operand => rank), so `i`'s image lists
# its pieces in its own order.
function _occ_mark_standin!(sheet_out,kept,owner::Int,i::Int,ri::Int,P,tol)
    for list in (sheet_out,kept), k in eachindex(list)
        s=list[k]
        get(s,:oi,0)==owner || continue
        uv=_brep_surface_uv(s.sg,P)
        _occ_spec_in_uv(s,uv[1],uv[2],tol) || continue
        list[k]=merge(s,(standin=vcat(get(s,:standin,Tuple{Int,Int}[]),
                                      [(i,ri)]),))
        return nothing
    end
    return nothing
end

# A sheet operand's rank of a piece: its own region index, or the region a
# coincident owner's piece stands in for.
function _occ_sheet_rank(spec,i::Int)
    get(spec,:oi,0)==i && return get(spec,:rk,typemax(Int))
    for (j,r) in get(spec,:standin,())
        j==i && return r
    end
    return typemax(Int)
end

# A spec's uv interior sample — merged specs (union/intersection unify)
# carry no `ruv`, so rebuild one over the spec's own wires.
function _occ_spec_ruv(spec,tol,caller)
    r=get(spec,:ruv,nothing)
    r===nothing || return r
    arcs=NamedTuple[];cycles=Vector{Tuple{Int,Bool}}[]
    for wire in spec.wires
        cy=Tuple{Int,Bool}[]
        for ar in wire
            push!(arcs,(pc=ar.pc,t0=ar.t0,t1=ar.t1))
            push!(cy,(length(arcs),ar.fwd))
        end
        push!(cycles,cy)
    end
    return _brep_region_sample(arcs,cycles,collect(eachindex(cycles)),
                               tol,caller)
end

# The cells join faces that share an edge, so the wall of a cavity (a solid
# standing free inside another one) is a cell of its own and became a solid of
# its own: the box around it kept its full volume and the cavity's wall was
# published once more as a copy of the enclosed solid. Such a piece has its
# material outside its shell. Attach that shell to the innermost piece of the
# same operands around it, as the containment forest of the volume route does.
function _occ_mixed_attach_voids!(pieces,kept,member,touched,scale,tol,caller)
    count_of=Dict{UInt64,Int}()
    for p in pieces
        count_of[p.srcs]=get(count_of,p.srcs,0)+1
    end
    all(==(1),values(count_of)) && return pieces
    views=Dict{Int,NamedTuple}()
    view(k)=get!(()->_brep_spec_solid_view(kept,first(pieces[k].comps)),views,k)
    holds(k,P)=try
        _brep_point_in_solid(view(k),P,tol,caller)
    catch cause
        cause isa InterruptException && rethrow()
        nothing
    end
    # a point of the piece's material next to a face, if it lies outside the shell
    function void_point(k)
        sgn=Dict{Int,Int}(member[pieces[k].cell])
        for fi in first(pieces[k].comps)
            uv=_occ_spec_ruv(kept[fi],tol,caller)
            P=_brep_surface_eval(kept[fi].sg,uv[1],uv[2])
            n=_b3unit(_brep_surface_normal(kept[fi].sg,uv[1],uv[2]))
            for step in (1e-6,1e-7,1e-8)
                ε=max(step*scale,8*_BREP_TOL)
                inner=P .- (ε*sgn[fi]) .* n;outer=P .+ (ε*sgn[fi]) .* n
                a=holds(k,inner);b=holds(k,outer)
                a===true && b===false && return nothing
                a===false && b===true && return inner
            end
        end
        return nothing
    end
    voids=Dict{Int,NTuple{3,Float64}}()
    for (k,p) in enumerate(pieces)
        count_of[p.srcs]>1 || continue
        P=void_point(k)
        P===nothing || (voids[k]=P)
    end
    isempty(voids) && return pieces
    for k in sort!(collect(keys(voids)))
        around=[j for (j,p) in enumerate(pieces) if p.srcs==pieces[k].srcs &&
                !haskey(voids,j) && holds(j,voids[k])===true]
        isempty(around) && continue
        depth=[count(i->i!=j && _brep_spec_inside(kept,first(pieces[j].comps),
                                                  view(i),tol,caller),around)
               for j in around]
        j=around[argmax(depth)]
        pieces[j]=merge(pieces[j],(comps=vcat(pieces[j].comps,pieces[k].comps),
                                   voids=vcat(pieces[j].voids,pieces[k].cell)))
        # a solid with a new cavity is a rebuilt one
        for i in eachindex(touched)
            (pieces[j].srcs&_brep_bit(i))!=0 && (touched[i]=true)
        end
        voids[k]=(NaN,NaN,NaN)
    end
    return [p for (k,p) in enumerate(pieces)
            if !(haskey(voids,k) && isnan(voids[k][1]))]
end

# Materialize the mixed Boolean into the scratch model. Returns
# (pieces, vol_image, faces, face_image):
#   pieces     — ordered (vtag, srcs, pseudo, cell) — vtag is the sm volume
#                tag (0 for a pseudo operand kept in place)
#   vol_image  — piece indices crediting each volume operand
#   faces      — ordered free-face entries (stag, credit) — `stag` is the sm
#                surface tag (existing tag when a verbatim operand face is
#                republished unchanged)
#   face_image — ordered sm surface tags crediting each sheet operand,
#                free faces first then shell-absorbed pieces
function _occ_mixed_materialize!(m::GeoModel,op::Symbol,tags::Vector{Int},
        isvol::Vector{Bool},reps,kept,sheet_out,cells,uflat,touched,
        nops::Int,nobj::Int,caller;boxedges::Set{Int}=Set{Int}())
    tol=_BREP_TOL
    scale=1.0
    for p in values(m.points)
        scale=max(scale,abs(p[1]),abs(p[2]),abs(p[3]))
    end
    tol3=1e-9*scale
    volmask=UInt64(0)
    for i in 1:nops
        isvol[i] && (volmask|=_brep_bit(i))
    end
    # emitted cells: volume membership that passes the op's keep rule
    emitted=NamedTuple[]
    cellof=Dict{Tuple{Int,Int},Int}()
    for c in cells
        (c.mask&volmask)!=0 || continue
        _brep_label_keep(op,c.mask,nobj) || continue
        push!(emitted,c)
        ci=length(emitted)
        for k in c.members
            cellof[uflat[k]]=ci
        end
    end
    # shell membership per emitted cell — a spec whose every use lands in
    # one single emitted cell is interior free material, not boundary
    member=Dict{Int,Vector{Tuple{Int,Int}}}()   # cell -> [(fi, sign)]
    interior=falses(length(kept))
    for (fi,spec) in enumerate(kept)
        isempty(spec.uses) && continue
        ec=Int[]
        for (ui,u) in enumerate(spec.uses)
            ci=get(cellof,(fi,ui),0);ci!=0 && push!(ec,ci)
        end
        if length(ec)>=2 && length(ec)==length(spec.uses) &&
                all(==(ec[1]),ec)
            interior[fi]=true
            # the solid holding an internal face is rebuilt around it
            # (Gmsh 4.15.2: a box with a rectangle inside gets fresh faces
            # and embeds the rectangle)
            for i in 1:nops
                isvol[i] && (emitted[ec[1]].mask&_brep_bit(i))!=0 &&
                    (touched[i]=true)
            end
            continue
        end
        for (ui,u) in enumerate(spec.uses)
            ci=get(cellof,(fi,ui),0);ci==0 && continue
            push!(get!(Vector{Tuple{Int,Int}},member,ci),(fi,u[2]))
        end
    end
    # per cell: componentize members on shared result edges, then order the
    # components by the containment forest into volume groups (outer first)
    pieces=NamedTuple[]   # (srcs,pseudo,comps,order,cell)
    for (ci,c) in enumerate(emitted)
        mem=get(member,ci,Tuple{Int,Int}[])
        isempty(mem) && continue
        mfis=sort!(unique(fi for (fi,_) in mem))
        pos=Dict{Int,Int}(fi=>k for (k,fi) in enumerate(mfis))
        uf=collect(1:length(mfis))
        function findroot(x)
            while uf[x]!=x;uf[x]=uf[uf[x]];x=uf[x] end
            x
        end
        edge_faces=Dict{Any,Int}()
        for fi in mfis, wire in kept[fi].wires, ar in wire
            j=get(edge_faces,ar.key,0)
            if j==0
                edge_faces[ar.key]=fi
            else
                ri,rj=findroot(pos[fi]),findroot(pos[j])
                ri!=rj && (uf[ri]=rj)
            end
        end
        compsd=Dict{Int,Vector{Int}}()
        for fi in mfis
            push!(get!(Vector{Int},compsd,findroot(pos[fi])),fi)
        end
        comp_faces=sort!(collect(values(compsd));by=minimum)
        ncomp=length(comp_faces)
        inside=falses(ncomp,ncomp);inside_count=zeros(Int,ncomp)
        for a in 1:ncomp,b in 1:ncomp
            a==b && continue
            if _brep_spec_inside(kept,comp_faces[a],
                    _brep_spec_solid_view(kept,comp_faces[b]),tol,caller)
                inside[b,a]=true;inside_count[a]+=1
            end
        end
        for vg in _brep_volume_groups(inside,inside_count,caller)
            comps=[comp_faces[x] for x in vg]
            srcs=c.mask&volmask
            push!(pieces,(srcs=srcs,pseudo=0,comps=comps,order=c.order,
                          cell=ci,voids=Int[]))
        end
    end
    pieces=_occ_mixed_attach_voids!(pieces,kept,member,touched,scale,tol,caller)
    vol_image=[Int[] for _ in 1:nops]
    for (pi,p) in enumerate(pieces)
        for i in 1:nops
            isvol[i] && (p.srcs&_brep_bit(i))!=0 && push!(vol_image[i],pi)
        end
    end
    for (pi,p) in enumerate(pieces)
        for i in 1:nops
            (p.srcs&_brep_bit(i))!=0 || continue
            if !touched[i] && vol_image[i]==[pi]
                pieces[pi]=merge(p,(pseudo=i,));break
            end
        end
    end
    # pieces of one operand in the order its shell splitter meets them
    # (`_brep_block_rank`, as on the volume route): slicer.geo's slabs that
    # fall into two disjoint solids list both before the next slab, where
    # the lowest face index put the second one after every other slab
    wires0=Vector{Any}(undef,length(kept))
    for (fi,s) in enumerate(kept)
        wires0[fi]=s.wires
    end
    rks=Dict{Int,Dict{Int,Int}}()
    prank=Vector{Int}(undef,length(pieces))
    for (pi,p) in enumerate(pieces)
        o=trailing_zeros(p.srcs)+1
        rk=get!(()->_brep_block_rank(kept,wires0,o),rks,o)
        best=typemax(Int)
        for cf in p.comps, fi in cf
            best=min(best,get(rk,fi,typemax(Int)))
        end
        prank[pi]=best
    end
    perm=sortperm(collect(eachindex(pieces));by=pi->(
        trailing_zeros(pieces[pi].srcs),pieces[pi].srcs,prank[pi],
        pieces[pi].order))
    pieces=pieces[perm]
    vol_image=[Int[] for _ in 1:nops]
    for (pi,p) in enumerate(pieces)
        for i in 1:nops
            isvol[i] && (p.srcs&_brep_bit(i))!=0 && push!(vol_image[i],pi)
        end
    end
    # faces bound inside emitted shells + free faces (interior, dropped-cell
    # and standalone specs)
    emit=falses(length(kept))
    for p in pieces
        p.pseudo==0 || continue
        for cf in p.comps, fi in cf
            emit[fi]=true
        end
    end
    # A sheet whose domain survived whole (one region over its own edges:
    # a wall splitting a box) stays the same face in the result's shells,
    # with its edges and vertices: Gmsh 4.15.2 keeps Surface 7 bounded by
    # Curves 13-16 when two rectangles cut a box into slabs. A sheet that
    # was split or trimmed is a fresh entity.
    sheet_whole=Set{Int}()
    for (fi,spec) in enumerate(kept)
        emit[fi] || continue
        oi=get(spec,:oi,0)
        (oi>0 && !isvol[oi]) || continue
        if !touched[oi] && spec.stag==tags[oi] &&
                count(s->get(s,:oi,0)==oi,kept)==1
            push!(sheet_whole,fi)
        else
            touched[oi]=true
        end
    end
    pseudo_surf=Dict{Int,Set{Int}}()
    pseudo_ctag=Dict{Int,Vector{Int}}()
    for p in pieces
        p.pseudo==0 && continue
        ss=Set{Int}()
        for sh in m.volumes[tags[p.pseudo]], sc in m.surface_loops[sh]
            push!(ss,abs(sc))
        end
        pseudo_surf[p.pseudo]=ss
        pseudo_ctag[p.pseudo]=reps[p.pseudo].ctags
    end
    reuse=falses(length(kept))
    reuse_ctag=Dict{Any,Int}()
    for (fi,spec) in enumerate(kept)
        emit[fi] || continue
        spec.stag>0 || continue
        i=0
        for u in spec.uses
            for (pi,p) in enumerate(pieces)
                if p.pseudo!=0 && (u[1]&_brep_bit(p.pseudo))!=0
                    i=p.pseudo;break
                end
            end
            i==0 || break
        end
        i==0 && continue
        spec.stag in pseudo_surf[i] || continue
        ok=true
        pset=Set(pseudo_ctag[i])
        for w in spec.wires, ar in w
            (ar.key isa Tuple && length(ar.key)>=2 &&
             ar.key[1]===:e && ar.key[2] in pset) || (ok=false;break)
        end
        ok || continue
        reuse[fi]=true;emit[fi]=false
        for w in spec.wires, ar in w
            reuse_ctag[ar.key]=ar.key[2]
        end
    end
    for fi in sheet_whole
        spec=kept[fi]
        all(ar->ar.key isa Tuple && length(ar.key)>=2 && ar.key[1]===:e &&
                ar.key[2] in reps[spec.oi].ctags,
            (ar for w in spec.wires for ar in w)) || (touched[spec.oi]=true;continue)
        reuse[fi]=true;emit[fi]=false
        for w in spec.wires, ar in w
            reuse_ctag[ar.key]=ar.key[2]
        end
    end
    # free faces = interior specs + specs whose surviving uses all landed
    # in dropped cells; an unmodified operand's spec republishes verbatim
    free=Int[]
    for (fi,spec) in enumerate(kept)
        emit[fi] && continue
        reuse[fi] && continue
        any_emitted=false
        for (ui,u) in enumerate(spec.uses)
            get(cellof,(fi,ui),0)!=0 && (any_emitted=true;break)
        end
        isempty(spec.uses) || interior[fi] || !any_emitted || continue
        push!(free,fi)
    end
    # a verbatim spec re-publishes its operand's own sm surface
    verbatim(fi_or_spec)=begin
        spec=fi_or_spec isa Int ? kept[fi_or_spec] : fi_or_spec
        oi=get(spec,:oi,0)
        oi>0 && !isvol[oi] && !touched[oi] && spec.stag==tags[oi]
    end
    # result edge table + 3-D vertex dedupe over everything emitted
    res_edges=NamedTuple[]
    res_verts=NTuple{3,Float64}[]
    emap=Dict{Any,Int}()
    function vertex_of(p)
        for (i,q) in enumerate(res_verts)
            _b3dist(p,q)<tol3 && return i
        end
        push!(res_verts,p);return length(res_verts)
    end
    # anchored section span ends materialize at the operand-edge pierce
    # eval — every fitted trace's endpoint sits a few ulps off it, which
    # would split one result vertex into two and dead-end the wire
    sev=nothing
    for spec in Iterators.flatten((kept,sheet_out))
        hasproperty(spec,:sev) && spec.sev!==nothing &&
            (sev=spec.sev;break)
    end
    emap_sev=Dict{Int,NamedTuple}()
    function scan_arcs(spec)
        for wire in spec.wires, ar in wire
            ei=get!(emap,ar.key) do
                push!(res_edges,(curve=ar.crv,t0=ar.vt0,t1=ar.vt1))
                length(res_edges)
            end
            # rim-relabeled partners share the key but carry their own
            # curve record — foreign params; the canonical span already
            # covers the coincident segment, so only same-record arcs widen it
            e=res_edges[ei]
            if ar.crv===e.curve
                lo=min(e.t0,ar.vt0,ar.vt1);hi=max(e.t1,ar.vt0,ar.vt1)
                (lo==e.t0 && hi==e.t1) ||
                    (res_edges[ei]=(curve=e.curve,t0=lo,t1=hi))
            end
            if sev!==nothing && !haskey(emap_sev,ei) &&
                    ar.key isa Tuple && length(ar.key)>=2 &&
                    ar.key[1]===:s && 1<=ar.key[2]<=length(sev)
                emap_sev[ei]=sev[ar.key[2]]
            end
        end
        return nothing
    end
    for (fi,spec) in enumerate(kept)
        # shell members always emit with result-canonical edges — reusing
        # the operand's stored surface would carry its private rim curves
        # where the section table expects the shared `(:s,se)` curve
        (emit[fi] || (fi in free && !verbatim(fi))) && scan_arcs(spec)
    end
    for spec in sheet_out
        verbatim(spec) || scan_arcs(spec)
    end
    ekey=Vector{Any}(nothing,length(res_edges))
    for (k,i) in emap
        ekey[i]=k
    end
    # source edge spans of the volume operands (a whole edge keeps its
    # stored vertex order)
    srcspan=Dict{Int,Tuple{Float64,Float64}}()
    for i in 1:nops
        isvol[i] || continue
        rep=reps[i]
        for (e,ed) in enumerate(rep.edges)
            srcspan[rep.ctags[e]]=minmax(ed.t0,ed.t1)
        end
    end
    # result vertices: a vertex is one wiring NODE shared by every arc that
    # ends there, not an independent evaluation per curve — a numerically
    # fitted section curve can terminate a fit-residual away from the wire
    # vertex it meets, so distance-deduping per-edge evals breaks the chain.
    # Members are (edge, param-end) pairs unioned by wire adjacency; arcs
    # resolved to a reused operand curve anchor their group to that curve's
    # stored endpoint tag, and operand-edge evals outrank fitted evals for
    # the group's position.
    upar=Int[];upos=NTuple{3,Float64}[]
    upref=Int[];uanchor=Int[]
    umk=Dict{Tuple{Symbol,Int,Int},Int}()
    function ufind(x)
        while upar[x]!=x
            upar[x]=upar[upar[x]];x=upar[x]
        end
        return x
    end
    function umem(key,p;anchor::Int=0,pref::Int=0)
        i=get!(umk,key) do
            push!(upar,length(upar)+1);push!(upos,p)
            push!(upref,pref);push!(uanchor,anchor)
            return length(upar)
        end
        pref>upref[i] && (upref[i]=pref;upos[i]=p)
        anchor!=0 && uanchor[i]==0 && (uanchor[i]=anchor)
        return i
    end
    function uunion(a,b)
        ra,rb=ufind(a),ufind(b)
        ra==rb && return ra
        upar[rb]=ra
        upref[rb]>upref[ra] && (upref[ra]=upref[rb];upos[ra]=upos[rb])
        uanchor[rb]!=0 && uanchor[ra]==0 && (uanchor[ra]=uanchor[rb])
        return ra
    end
    # occurrence members at an arc's two ends — index 0 = vt0 side
    function arc_members(ar)
        c=get(reuse_ctag,ar.key,0)
        pa=_brep_vertex_eval(ar.crv,ar.vt0)
        pb=_brep_vertex_eval(ar.crv,ar.vt1)
        if c!=0
            # the operand curve's own endpoints anchor both occurrences —
            # decide by position which stored end each arc end lands on
            ea,eb=m.curves[c]
            qa,qb=m.points[ea],m.points[eb]
            sa=_b3dist(pa,qb)<_b3dist(pa,qa) ? 1 : 0
            sb=_b3dist(pb,qb)<_b3dist(pb,qa) ? 1 : 0
            a0=umem((:c,c,sa),pa;anchor=sa==0 ? ea : eb,pref=3)
            b0=umem((:c,c,sb),pb;anchor=sb==0 ? ea : eb,pref=3)
            return a0,b0
        end
        ei=get(emap,ar.key,0)
        ei==0 && return 0,0
        pref=(ar.key isa Tuple && ar.key[1]===:e) ? 2 : 1
        # an anchored section endpoint welds to the operand-edge pierce
        # eval — the fitted trace's own eval is fit-residual off it
        if pref==1
            fx=get(emap_sev,ei,nothing)
            if fx!==nothing
                fx.v0!==nothing && ar.vt0==fx.t0 && (pa=fx.v0)
                fx.v1!==nothing && ar.vt1==fx.t1 && (pb=fx.v1)
            end
        end
        return umem((:e,ei,0),pa;pref=pref),
               umem((:e,ei,1),pb;pref=pref)
    end
    function wire_unions(spec)
        for wire in spec.wires
            prev=0;first=0
            for ar in wire
                m0,m1=arc_members(ar)
                (ar.fwd ⊻ ar.neg) || ((m0,m1)=(m1,m0))
                prev!=0 && m0!=0 && uunion(prev,m0)
                first==0 && (first=m0)
                prev=m1
            end
            prev!=0 && first!=0 && uunion(prev,first)
        end
        return nothing
    end
    for (fi,spec) in enumerate(kept)
        (emit[fi] || (fi in free && !verbatim(fi))) && wire_unions(spec)
    end
    for spec in sheet_out
        verbatim(spec) || wire_unions(spec)
    end
    gvert=Dict{Int,Int}()        # uf root -> res_verts index
    ganch=Dict{Int,Int}()        # res_verts index -> fixed operand tag
    function group_vert(i)
        r=ufind(i)
        get!(gvert,r) do
            uanchor[r]!=0 && (upos[r]=m.points[uanchor[r]])
            vi=vertex_of(upos[r])
            if uanchor[r]!=0 && !haskey(ganch,vi)
                ganch[vi]=uanchor[r]
            end
            return vi
        end
    end
    edge_verts=Vector{Tuple{Int,Int}}(undef,length(res_edges))
    for (ei,e) in enumerate(res_edges)
        fx=get(emap_sev,ei,nothing)
        p0=fx!==nothing && e.t0==fx.t0 && fx.v0!==nothing ?
            fx.v0 : _brep_vertex_eval(e.curve,e.t0)
        p1=fx!==nothing && e.t1==fx.t1 && fx.v1!==nothing ?
            fx.v1 : _brep_vertex_eval(e.curve,e.t1)
        i0=umem((:e,ei,0),p0;pref=2)
        i1=umem((:e,ei,1),p1;pref=2)
        edge_verts[ei]=(group_vert(i0),group_vert(i1))
    end
    points=Int[];curves=Int[];loops=Int[];surfaces=Int[];shells=Int[]
    pieces_out=Vector{NamedTuple}(undef,length(pieces))
    faces_out=NamedTuple[]    # (stag,credit)
    face_image=[Int[] for _ in 1:nops]
    shell_img=[Int[] for _ in 1:nops]
    srank=Dict{Tuple{Int,Int},Int}()
    try
        ptag=Vector{Int}(undef,length(res_verts))
        for (i,p) in enumerate(res_verts)
            # anchored groups reuse the operand's own endpoint tag so the
            # emitted chain meets the verbatim curve exactly
            ptag[i]=get(ganch,i,_add_occ_point!(m,p))
            push!(points,ptag[i])
        end
        for p in points
            delete!(m.point_size,p)
            delete!(m.point_w,p)
        end
        ctag=Vector{Int}(undef,length(res_edges))
        for (i,e) in enumerate(res_edges)
            va,vb=edge_verts[i]
            crv=e.curve
            local c
            if crv.kind===:degenerate
                c=_add_occ_degenerate!(m,ptag[va])
            elseif crv.kind===:line
                c=_alloc_tag!(m,1,0,caller)
                m.curves[c]=(ptag[va],ptag[vb])
                m.curve_geometry[c]=(occ=:line,origin=crv.o,dir=crv.d,
                                     t0=e.t0,t1=e.t1)
            elseif crv.kind===:circle
                c=_add_occ_circle!(m,ptag[va],ptag[vb],crv.c,crv.n,
                                   crv.x,crv.y,crv.r,e.t0,e.t1)
            elseif crv.kind===:ellipse
                c=_alloc_tag!(m,1,0,caller)
                m.curves[c]=(ptag[va],ptag[vb])
                m.curve_types[c]=:ellipse
                m.curve_geometry[c]=(occ=:ellipse,center=crv.c,n=crv.n,
                                     X=crv.x,Y=crv.y,rx=crv.rx,ry=crv.ry,
                                     t0=e.t0,t1=e.t1)
            else
                # :bspline — re-emit the evaluator record restamped to the
                # result span; `crv.ctype` preserves the source curve kind
                crv.kind===:bspline || throw(ArgumentError(
                    "$caller: unsupported result curve kind $(crv.kind)"))
                c=_alloc_tag!(m,1,0,caller)
                m.curves[c]=(ptag[va],ptag[vb])
                m.curve_types[c]=crv.ctype
                m.curve_geometry[c]=merge(crv.g,(t0=e.t0,t1=e.t1))
            end
            ctag[i]=c;push!(curves,c)
        end
        stag=zeros(Int,length(kept))
        # a sheet the operation cut (into pieces, or by a section) is
        # rebuilt; one only joined at its rim keeps its wire
        function sheet_split(spec)
            oi=get(spec,:oi,0)
            (oi>0 && !isvol[oi]) || return false
            # its pieces, its own and those an owner's piece stands in for
            n=0
            for list in (kept,sheet_out), s in list
                get(s,:oi,0)==oi && (n+=1)
                for (j,_) in get(s,:standin,())
                    j==oi && (n+=1)
                end
            end
            n>1 && return true
            for w in spec.wires, ar in w
                ar.key isa Tuple && ar.key[1]===:s && return true
            end
            return false
        end
        # a piece several sheets share is rebuilt from the last of them
        # (extrude.geo: the square's and the rectangle's pieces inside the
        # disk start at a disk arc)
        function sheet_source(spec)
            src=get(spec,:oi,0)
            for (j,_) in get(spec,:standin,())
                !isvol[j] && j>src && (src=j)
            end
            return src
        end
        branks=Dict{Int,Union{Nothing,
                              Tuple{Dict{Any,Int},Vector{NTuple{3,Float64}}}}}()
        function sheet_brank(src)
            # measured only for sheets cut by solids
            any(isvol) || return nothing
            get!(branks,src) do
                specs=Any[]
                for list in (kept,sheet_out), s in list
                    get(s,:oi,0)==src && push!(specs,s)
                end
                _occ_sheet_block_rank(specs,reps[src])
            end
        end
        sheet_canon(spec)=(oi=get(spec,:oi,0);
            oi>0 && !isvol[oi] ?
                _occ_sheet_spec_canon(spec,reps[sheet_source(spec)],
                    sheet_split(spec),
                    sheet_split(spec) ? sheet_brank(sheet_source(spec)) :
                                        nothing) : spec)
        function emit_spec(spec)
            pcdict=Dict{Int,NamedTuple}()
            loop_tags=Int[]
            wstore=Int[]
            for (wi,wire) in enumerate(spec.wires)
                ids=Int[]
                for ar in wire
                    c=haskey(reuse_ctag,ar.key) ? reuse_ctag[ar.key] :
                        ctag[emap[ar.key]]
                    efwd=ar.fwd ⊻ ar.neg
                    push!(ids,efwd ? c : -c)
                    pcst=_brep_stored_pc(m,c,
                        ar.neg ? _brep_flip_pc(ar.pc,caller) : ar.pc)
                    ent=get(pcdict,c,nothing)
                    if efwd
                        if !(ent===nothing || ent.fwd===nothing)
                            throw(ErrorException(
                                "$caller: duplicate forward pcurve " *
                                "on Curve[$c]"))
                        end
                        pcdict[c]=(fwd=pcst,
                                   rev=ent===nothing ? nothing : ent.rev)
                    else
                        ent===nothing || ent.rev===nothing ||
                            throw(ErrorException(
                                "$caller: duplicate reverse pcurve " *
                                "on Curve[$c]"))
                        pcdict[c]=(fwd=ent===nothing ? nothing : ent.fwd,
                                   rev=pcst)
                    end
                end
                # a hole is stored as the negated reversal of its traversal,
                # as for every model face (`_model_occ_dist_materialize!`);
                # publication reverses it back, so the kernel's hole winds
                # against the outer wire
                wi==1 && haskey(spec,:store) &&
                    (wstore=Int[abs(ids[q]) for q in spec.store])
                wi>1 && (ids=_brep_hole_loop(ids))
                lt=add_curve_loop!(m,ids)
                push!(loops,lt);push!(loop_tags,lt)
            end
            sg=_brep_piece_sg(spec,pcdict)
            # the stored edge order publication binds the outer wire in
            haskey(spec,:store) && (sg=merge(sg,(wstore=wstore,)))
            st=_add_occ_surface!(m,spec.sg.occ,loop_tags,sg)
            push!(surfaces,st)
            # a sheet's cut line inside the face is an internal edge of it
            for ar in get(spec,:emb,())
                c=haskey(reuse_ctag,ar.key) ? reuse_ctag[ar.key] :
                    (haskey(emap,ar.key) ? ctag[emap[ar.key]] : 0)
                # the whole edge of a sheet kept as it was (baffles.geo's
                # Surface 17 lying on the box's y = 1 face) is its own curve
                if c==0 && ar.key[1]===:e && haskey(m.curves,ar.key[2])
                    _,e0,e1=_brep_edge_curve(m,ar.key[2])
                    lo,hi=minmax(e0,e1)
                    ptol=tol*max(1.0,abs(lo),abs(hi))
                    abs(ar.key[3]-lo)<=ptol && abs(ar.key[4]-hi)<=ptol &&
                        (c=ar.key[2])
                end
                c==0 && continue
                inner=get!(Vector{NTuple{2,Int}},m.embeds,(2,st))
                (1,c) in inner || push!(inner,(1,c))
            end
            face=m.surface_geometry[st]
            for wire in spec.wires, ar in wire
                c=haskey(reuse_ctag,ar.key) ? reuse_ctag[ar.key] :
                    ctag[emap[ar.key]]
                ar.crv.kind===:degenerate &&
                    _occ_bind_degenerate!(m,c,face)
            end
            return st
        end
        # a solid's face is stored in its source face's orientation
        flipped=falses(length(kept))
        natw=Any[spec.wires for spec in kept]
        # edges two operands share (a block of coincident edges) are made
        # anew by the operation, like split pieces
        keyops=Dict{Any,UInt64}()
        keycrv=Dict{Any,Any}()       # key -> one arc on it
        vtxops=Tuple{NTuple{3,Float64},UInt64}[]
        for (fi,spec) in enumerate(kept)
            emit[fi] || continue
            bits=UInt64(0)
            oi=get(spec,:oi,0)
            oi>0 && (bits|=_brep_bit(oi))
            for (j,_) in get(spec,:also,())
                bits|=_brep_bit(j)
            end
            for w in spec.wires, ar in w
                keyops[ar.key]=get(keyops,ar.key,UInt64(0))|bits
                haskey(keycrv,ar.key) || (keycrv[ar.key]=ar)
                key=ar.key
                (key isa Tuple && length(key)>=4 && key[1]===:e) || continue
                for t in (key[3],key[4])
                    p=_brep_curve_eval(ar.crv,t)
                    k=findfirst(q->_b3dist(q[1],p)<=tol3,vtxops)
                    k===nothing ? push!(vtxops,(p,bits)) :
                        (vtxops[k]=(vtxops[k][1],vtxops[k][2]|bits))
                end
            end
        end
        # a vertex two operands share is replaced by a new one, and every
        # edge ending there is rebuilt (two boxes on a common wall: box 1's
        # y = 0 face binds its z = 1 edge before the wall's edge pieces)
        function vshared(ar,t)
            p=_brep_curve_eval(ar.crv,t)
            k=findfirst(q->_b3dist(q[1],p)<=tol3,vtxops)
            return k!==nothing && count_ones(vtxops[k][2])>1
        end
        function endfirst(key)
            (key isa Tuple && key[1]===:e && key[2] in boxedges) ||
                return false
            count_ones(get(keyops,key,UInt64(0)))<=1 || return false
            crv=get(keycrv,key,nothing)
            crv===nothing && return false
            (vshared(crv,key[3]) || vshared(crv,key[4])) && return false
            span=get(srcspan,key[2],nothing)
            span===nothing && return false
            lo,hi=minmax(key[3],key[4])
            ptol=1e-9*max(1.0,abs(span[1]),abs(span[2]))
            return abs(lo-span[1])<=ptol && abs(hi-span[2])<=ptol
        end
        for (i,e) in enumerate(res_edges)
            key=ekey[i]
            key===nothing && continue
            c=ctag[i]
            g=get(m.curve_geometry,c,nothing)
            (g!==nothing && get(g,:occ,nothing)===:line) || continue
            m.curve_geometry[c]=merge(g,(vrev=endfirst(key),))
        end
        for (fi,spec) in enumerate(kept)
            if reuse[fi]
                stag[fi]=spec.stag
                continue
            end
            if emit[fi]
                oi=get(spec,:oi,0)
                if oi>0 && isvol[oi] && spec.stag>0
                    rep=reps[oi]
                    k=findfirst(f->f.stag==spec.stag,rep.faces)
                    if k!==nothing
                        spec,fl=_brep_spec_natural(spec,rep.faces[k],rep.edges)
                        spec=_brep_spec_start(spec,rep.faces[k],rep.edges,
                                              rep.ctags;alias=true)
                        flipped[fi]=fl
                        sw=rep.faces[k].wires
                        spos=Dict{Int,Int}()
                        if !isempty(sw)
                            ns=length(sw[1])
                            for (q,(e,_,_)) in enumerate(sw[1])
                                spos[rep.ctags[e]]=q==1 ? 1 : ns+2-q
                            end
                        end
                        st=_brep_regular_store(spec,spos,endfirst,tol3,
                            _brep_src_alias(spec,rep.faces[k],rep.edges,
                                            rep.ctags))
                        if st!==nothing
                            w=spec.wires[1]
                            j=st[1]
                            rot=vcat(j:length(w),1:j-1)
                            pos=invperm(rot)
                            w2=w[rot]
                            st2=Int[pos[q] for q in st]
                            wires=copy(spec.wires);wires[1]=w2
                            spec=merge(spec,(wires=wires,store=st2))
                            nw=copy(spec.wires)
                            nw[1]=w2[vcat(st2[1:1],reverse(st2[2:end]))]
                            natw[fi]=nw
                        end
                    end
                end
                haskey(spec,:store) || (natw[fi]=spec.wires)
                stag[fi]=emit_spec(spec)
                # shell faces absorbed into solids still credit their sheet
                # operands — appended after the free-face images below
                cr=_occ_face_credits(reps,isvol,spec,tol)
                for i in 1:nops
                    (cr&_brep_bit(i))!=0 && push!(shell_img[i],stag[fi])
                end
            end
        end
        # shells per piece component — the shell entry sign is the use's
        # sign recorded for this piece's cell
        ranks=Dict{Int,Dict{Int,Int}}()
        for (pi,p) in enumerate(pieces)
            if p.pseudo!=0
                pieces_out[pi]=(vtag=0,srcs=p.srcs,pseudo=p.pseudo,cell=p.cell)
                continue
            end
            sgnof=Dict{Int,Int}()
            for ci in (p.cell,p.voids...), (fi,sgn) in member[ci]
                sgnof[fi]=sgn
            end
            pshells=Int[]
            for cf in p.comps
                # OpenCASCADE's face order (its owner is the lowest volume
                # operand)
                if op===:union
                    cf=_brep_shell_bfs(cf,natw)
                else
                    own=trailing_zeros(p.srcs)+1
                    draft=_brep_piece_draft(p.comps,kept,own,
                                            length(vol_image[own]))
                    # a solid holding an internal face is rebuilt by the
                    # shell splitter (a box with a rectangle inside: Gmsh
                    # 4.15.2 lists its faces x=0, y=0, z=1, z=0, y=1, x=1)
                    if draft
                        pmask=emitted[p.cell].mask
                        for (fi,spec) in enumerate(kept)
                            interior[fi] || continue
                            any(u->(u[1]&volmask)==pmask,spec.uses) &&
                                (draft=false;break)
                        end
                    end
                    rk=draft ? nothing :
                        get!(()->_brep_block_rank(kept,natw,own),ranks,own)
                    cf=_brep_shell_faces(cf,kept,natw,own,draft,rk)
                end
                stags=Int[]
                for fi in cf
                    push!(stags,(flipped[fi] ? -1 : 1)*sgnof[fi]*stag[fi])
                end
                sh=add_surface_loop!(m,stags)
                push!(shells,sh);push!(pshells,sh)
            end
            v=_alloc_tag!(m,3,0,caller)
            m.volumes[v]=pshells
            pieces_out[pi]=(vtag=v,srcs=p.srcs,pseudo=p.pseudo,cell=p.cell)
        end
        # free faces — interior + dropped-cell specs first (kept order),
        # then standalone specs
        for fi in free
            spec=kept[fi]
            stag[fi]=verbatim(fi) ? spec.stag : emit_spec(sheet_canon(spec))
            cr=_occ_face_credits(reps,isvol,spec,tol)
            push!(faces_out,(stag=stag[fi],credit=cr,
                             srev=!verbatim(fi) && sheet_split(spec)))
            for i in 1:nops
                (cr&_brep_bit(i))!=0 || continue
                push!(face_image[i],stag[fi])
                srank[(i,stag[fi])]=_occ_sheet_rank(spec,i)
            end
            # a face inside one result solid is an internal face of it
            # (OpenCASCADE's TopAbs_INTERNAL): Gmsh's synchronize embeds it
            # in that volume (baffles.geo: Volume 1 embeds Surfaces
            # 17,22,24,20)
            if interior[fi]
                # the face's own cell carries no shell; the solid is the
                # piece of the cell with the same operand membership
                ci=get(cellof,(fi,1),0)
                mask=ci==0 ? UInt64(0) : emitted[ci].mask
                # the cell of a sheet crossing a wall between two solids
                # joins its pieces on both sides (baffles.geo's Surface 19):
                # the piece's own membership names its solid
                smask=spec.uses[1][1]&volmask
                all(u->(u[1]&volmask)==smask,spec.uses) && smask!=0 &&
                    (mask=smask)
                # a sheet piece outside every solid is embedded in none
                # (baffles.geo's Surface 21, outside the box)
                oi=get(spec,:oi,0)
                (oi>0 && !isvol[oi] &&
                 all(u->(u[1]&volmask)==0,spec.uses)) && (mask=UInt64(0))
                for po in pieces_out
                    (po.vtag!=0 && emitted[po.cell].mask==mask) || continue
                    inner=get!(Vector{NTuple{2,Int}},m.embeds,(3,po.vtag))
                    (2,stag[fi]) in inner || push!(inner,(2,stag[fi]))
                    break
                end
            end
        end
        for spec in sheet_out
            st=verbatim(spec) ? spec.stag : emit_spec(sheet_canon(spec))
            cr=_occ_face_credits(reps,isvol,spec,tol)
            push!(faces_out,(stag=st,credit=cr,
                             srev=!verbatim(spec) && sheet_split(spec)))
            for i in 1:nops
                (cr&_brep_bit(i))!=0 || continue
                push!(face_image[i],st)
                srank[(i,st)]=_occ_sheet_rank(spec,i)
            end
        end
        # faces kept bound on a pseudo (unmodified) operand still credit
        # sheet operands covering them — upstream's Generated images list
        # the shared face the same way
        for (fi,spec) in enumerate(kept)
            emit[fi] && continue
            fi in free && continue
            spec.stag>0 || continue
            cr=_occ_face_credits(reps,isvol,spec,tol)
            for i in 1:nops
                (cr&_brep_bit(i))!=0 && push!(shell_img[i],spec.stag)
            end
        end
        # a sheet lists its free pieces in its own region order
        for i in 1:nops
            isvol[i] || sort!(face_image[i];
                by=st->get(srank,(i,st),typemax(Int)))
            append!(face_image[i],shell_img[i])
        end
    catch
        for sh in shells
            delete!(m.surface_loops,sh)
        end
        _occ_materialize_rollback!(m,points,curves,loops,surfaces,0)
        rethrow()
    end
    return pieces_out,vol_image,faces_out,face_image,Set{Int}(surfaces)
end

# The mixed-dimensional path: at least one operand is a surface. Volume
# results materialize through the same analytic cell decomposition as the
# volume-only engine; surface results come back as free faces. Operation
# rules mirror the oracle: fuse never mixes solids with sheets, and
# difference rejects a solid object minus a surface tool — OCCT's
# BOPAlgo_AlertBOPNotAllowed for both.
function _model_occ_boolean_mixed(m::GeoModel,op::Symbol,odt,tdt,requested,
                                  removeObject,removeTool,caller;
                                  msg_out::Union{Nothing,AbstractVector{String}}=
                                  nothing)
    kernel=m.occ_kernel
    nobj=length(odt)
    in_dt=vcat(odt,tdt)
    N=length(in_dt)
    anyvol=any(d->d==3,first.(in_dt))
    if op===:union && anyvol
        throw(ErrorException("Union failed - BOPAlgo_AlertBOPNotAllowed"))
    end
    if op===:difference && anyvol &&
            any(d->d==2,first.(tdt))
        throw(ErrorException(
            "Difference failed - BOPAlgo_AlertBOPNotAllowed"))
    end
    sm=GeoModel()
    seen=Set{UInt64}()
    matmap=Dict{Tuple{Int,Int},UInt64}()
    snap=NTuple{3,Float64}[]
    for (d,t) in in_dt
        id=kernel.bindings[(d,t)]
        _model_occ_dist_materialize!(sm,kernel,d,id,seen,caller;snap=snap,
            untyped_defaults=true)
        _model_occ_boolean_matmap!(matmap,kernel,id,caller)
    end
    sm.next_tag[1]=max(sm.next_tag[1],maximum(keys(sm.points);init=0))
    sm.next_tag[2]=max(sm.next_tag[2],maximum(keys(sm.curves);init=0))
    sm.next_tag[3]=max(sm.next_tag[3],maximum(keys(sm.surfaces);init=0))
    sm.next_tag[4]=max(sm.next_tag[4],maximum(keys(sm.volumes);init=0))
    tags=Int[t for (_,t) in in_dt]
    isvol=Bool[d==3 for (d,_) in in_dt]
    reps=NamedTuple[]
    for i in 1:N
        push!(reps,isvol[i] ? _brep_extract(sm,tags[i],caller) :
                              _occ_sheet_rep(sm,tags[i],caller))
    end
    kept,sheet_out,touched=_occ_mixed_collect(op,reps,isvol,nobj,caller)
    cells,uflat=_occ_mixed_cells(kept,op,nobj,caller)
    # edges of OpenCASCADE boxes (BRepPrim stores their end vertex first)
    boxedges=Set{Int}()
    for ((d,t),id) in matmap
        d==1 || continue
        g=kernel.shapes[id].geometry
        g isa NamedTuple && hasproperty(g,:geometry) || continue
        get(g.geometry,:primitive,nothing)===:box && push!(boxedges,t)
    end
    pieces,vol_image,faces,face_image,fresh_faces=_occ_mixed_materialize!(
        sm,op,tags,isvol,reps,kept,sheet_out,cells,uflat,touched,N,nobj,
        caller;boxedges=boxedges)
    # ── disposition (upstream preserve-numbering) ──
    # preserved: untouched operand whose result is itself — stays bound
    # deleted:   image empty — unbound when its group's remove flag is set
    # modified:  Extent>=1 — unbind+rebind at tag for a 1:1 image, else the
    #            operand unbinds and images bind fresh (without remove, the
    #            operand stays bound and images bind fresh beside it)
    preserved=falses(N)
    for i in 1:N
        if isvol[i]
            imgs=vol_image[i]
            preserved[i]=!touched[i] && length(imgs)==1 &&
                pieces[imgs[1]].pseudo==i
        else
            preserved[i]=!touched[i]
        end
    end
    # under difference the tool is consumed, never imaged — upstream's
    # mapModified lists it empty and `_multiBind` unbinds it on
    # removeTool; border-touching credits must not leak object faces
    # into the tool's map
    if op===:difference
        for i in nobj+1:N
            preserved[i]=false
            empty!(vol_image[i])
            empty!(face_image[i])
        end
    end
    rem(i)=i<=nobj ? removeObject : removeTool
    # explicit tag — upstream `_multiBind(result, tag, …, highestDimOnly,
    # recursive)`: the first top-dim entity binds at `tag` (sub-shapes
    # recursively); any second one is a `Msg::Error`, not a throw, and the
    # unbound remainder is dropped from the model.
    if requested>0
        top_dim=isempty(pieces) ? 2 : 3
        members=top_dim==3 ? pieces : faces
        isempty(members) && return Tuple{Int,Int}[],
                                 [Tuple{Int,Int}[] for _ in 1:N]
        # upstream `_multiBind(result, tag, …, highestDimOnly=true)` binds
        # the FIRST top-dim piece at `tag` (recursively), then reports
        # `Msg::Error` and drops the rest — the operator still returns true,
        # so no `Could not apply` follows.
        length(members)>1 && _boolean_bind_msg!(msg_out,
            "Cannot bind multiple " *
            (top_dim==3 ? "volumes" : "surfaces") *
            " to single tag $requested")
        member=members[1]
        function stage_tagged(cursor)
            pub=_ModelOCCBooleanPub(caller,kernel,sm,matmap,
                cursor,kernel.next_shape,
                Dict{UInt64,_ModelOCCShape}(),Tuple{Int,Int,UInt64}[],
                Dict{Tuple{Int,Int},UInt64}(),Dict{Tuple{Int,Int},Int}(),
                Dict{Tuple{Int,Int},Int}(),nothing)
            if top_dim==3
                _model_occ_boolean_solid!(pub,member.vtag,requested,caller)
            else
                # the face publisher takes an explicit tag through `desired`
                pub.desired[(2,member.stag)]=requested
                _model_occ_boolean_face!(pub,member.stag,caller)
            end
            return pub
        end
        cursor=collect(kernel.maxima)
        pub=stage_tagged(copy(cursor))
        base=_model_occ_boolean_free_maxima(m,kernel,
            UInt64[kernel.bindings[in_dt[i]] for i in 1:N
                   if rem(i) && haskey(kernel.bindings,in_dt[i])],
            _model_occ_boolean_kept(pub))
        base==cursor || (pub=stage_tagged(base))
        for (i,(d,t)) in enumerate(in_dt)
            rem(i) || continue
            id=get(kernel.bindings,(d,t),nothing)
            id===nothing || _model_occ_unbind!(kernel,id,true)
        end
        for (dim,ktag,id) in pub.planned
            _model_occ_bind_shape!(kernel,dim,ktag,id,pub.staged[id])
        end
        isempty(pub.planned) ||
            (kernel.next_shape=max(kernel.next_shape,pub.next_id))
        _model_occ_collect_shapes!(kernel)
        out=Tuple{Int,Int}[(top_dim,requested)]
        out_map=Vector{Tuple{Int,Int}}[]
        for (i,(d,t)) in enumerate(in_dt)
            lst=Tuple{Int,Int}[]
            if preserved[i]
                rem(i) || push!(lst,(d,t))
            elseif isvol[i]
                # only the operand(s) producing the bound piece map to the
                # tag — dropped pieces leave no bound image
                top_dim==3 && (1 in vol_image[i]) &&
                    push!(lst,(3,requested))
            else
                top_dim==2 && (member.stag in face_image[i]) &&
                    push!(lst,(2,requested))
            end
            push!(out_map,lst)
        end
        return out,out_map
    end
    # 1:1 rebind choice: an operand whose whole image is one fresh entity
    # rebinds at its own tag (upstream mapModified with a single image).
    # Operand order decides contention — the first sole claimant wins.
    claim=Dict{Tuple{Int,Int},Int}()    # (dim, sm tag|piece) -> operand
    for i in 1:N
        preserved[i] && continue
        if isvol[i]
            # the Extent==1 rebind counts only fresh (modified) images —
            # a piece reusing an existing operand is not a modification
            # — but the solid left around an enclosed operand has that one as
            # its second image, and takes a fresh tag (Gmsh 4.15.2: a box
            # around a free box and a sheet, 1 and 13, comes back as 14)
            imgs=Int[pi for pi in vol_image[i] if pieces[pi].pseudo==0]
            length(imgs)==1 && (length(vol_image[i])==1 ||
                    length(sm.volumes[pieces[imgs[1]].vtag])==1) &&
                (claim[(3,pieces[imgs[1]].vtag)]=get(claim,
                    (3,pieces[imgs[1]].vtag),i))
        else
            imgs=Int[st for st in face_image[i] if st in fresh_faces]
            length(imgs)==1 &&
                (claim[(2,imgs[1])]=get(claim,(2,imgs[1]),i))
        end
    end
    # fresh-tag cursors: surviving maxima like upstream's post-removal
    # `_recomputeMaxTag` — bound entities not among the operands plus the
    # operand tags that stay bound (preserved or reclaimed 1:1)
    surviving=[0,0,0,0]
    in_set=Set(in_dt)
    for (d,t) in keys(kernel.bindings)
        d<0 && continue
        (d,t) in in_set && continue
        surviving[d+1]=max(surviving[d+1],t)
    end
    for (i,(d,t)) in enumerate(in_dt)
        preserved[i] && (surviving[d+1]=max(surviving[d+1],t))
        preserved[i] && continue
        rem(i) || continue
        if isvol[i]
            imgs=Int[pi for pi in vol_image[i] if pieces[pi].pseudo==0]
            if length(imgs)==1 &&
                    get(claim,(3,pieces[imgs[1]].vtag),0)==i
                surviving[4]=max(surviving[4],t)
            end
        else
            imgs=Int[st for st in face_image[i] if st in fresh_faces]
            if length(imgs)==1 && get(claim,(2,imgs[1]),0)==i
                surviving[3]=max(surviving[3],t)
            end
        end
    end
    cursor=collect(kernel.maxima)
    # top-level dims reseed to post-removal maxima
    cursor[5]=surviving[3];cursor[6]=surviving[4]
    # free faces (standalone and internal sheet pieces) in the sheets'
    # order, each sheet's pieces in its image order
    fpos=Dict{Int,Tuple{Int,Int}}()
    for (i,(d,t)) in enumerate(in_dt)
        isvol[i] && continue
        for (k,st) in enumerate(face_image[i])
            haskey(fpos,st) || (fpos[st]=(i,k))
        end
    end
    ofaces=sort(faces;by=fe->get(fpos,fe.stag,(N+1,0)))
    # Fresh tags in Gmsh 4.15.2's order: the solids a sheet split (each
    # one's faces as its shell meets them), then the free faces, then the
    # solids rebound 1:1 at an operand's tag. baffles.geo numbers the sheet
    # pieces 21-25 and then the boxes' faces 26-36; a box split by a wall
    # numbers its pieces' faces before the wall's outside piece. Claimed
    # faces pick up their operand tag inside shell staging through
    # `pub.desired`.
    claimed_piece(p)=(i=get(claim,(3,p.vtag),0);i!=0 && rem(i))
    function stage_mixed(cursor)
        pub=_ModelOCCBooleanPub(caller,kernel,sm,matmap,
            cursor,kernel.next_shape,
            Dict{UInt64,_ModelOCCShape}(),Tuple{Int,Int,UInt64}[],
            Dict{Tuple{Int,Int},UInt64}(),Dict{Tuple{Int,Int},Int}(),
            Dict{Tuple{Int,Int},Int}(),nothing)
        for ((dim,st),i) in claim
            rem(i) && (pub.desired[(dim,st)]=tags[i])
        end
        ktag3=Dict{Int,Int}()   # sm vtag -> kernel tag
        for p in pieces
            p.pseudo==0 || continue
            claimed_piece(p) && continue
            ktag=_model_occ_boolean_tag!(pub,3)
            ktag3[p.vtag]=ktag
            _model_occ_boolean_solid!(pub,p.vtag,ktag,caller)
        end
        ktag2=Dict{Int,Int}()   # sm stag -> kernel tag for free faces
        for fe in ofaces
            st=fe.stag
            _model_occ_boolean_face!(pub,st,caller;
                                     stored_rev=get(fe,:srev,false))
            ktag2[st]=pub.ktags[(2,st)]
        end
        whole=Set{UInt64}()
        for p in pieces
            p.pseudo==0 || continue
            claimed_piece(p) || continue
            ktag=tags[claim[(3,p.vtag)]]
            ktag3[p.vtag]=ktag
            _model_occ_boolean_solid!(pub,p.vtag,ktag,caller;whole)
        end
        return pub,ktag3,ktag2
    end
    pub,ktag3,ktag2=stage_mixed(copy(cursor))
    # Sub-entity tags continue from what survives the operand removal, and
    # which shapes survive depends on what the staged result re-binds: stage
    # again from those maxima when they differ. Operand tags that stay bound
    # or are reclaimed 1:1 keep counting at their own dimension.
    base=_model_occ_boolean_free_maxima(m,kernel,
        UInt64[kernel.bindings[in_dt[i]] for i in 1:N
               if !preserved[i] && rem(i) && haskey(kernel.bindings,in_dt[i])],
        _model_occ_boolean_kept(pub))
    for (i,(d,t)) in enumerate(in_dt)
        (preserved[i] || !rem(i)) && continue
        if isvol[i]
            imgs=Int[pi for pi in vol_image[i] if pieces[pi].pseudo==0]
            length(imgs)==1 && get(claim,(3,pieces[imgs[1]].vtag),0)==i &&
                (base[6]=max(base[6],t))
        else
            imgs=Int[st for st in face_image[i] if st in fresh_faces]
            length(imgs)==1 && get(claim,(2,imgs[1]),0)==i &&
                (base[5]=max(base[5],t))
        end
    end
    base==cursor || ((pub,ktag3,ktag2)=stage_mixed(base))
    # a volume operand is the sum of its pieces (a sheet only divides it),
    # checked on the staged result before the kernel changes, so a raise
    # leaves the model as it was
    added=_model_occ_boolean_show_staged!(kernel,pub)
    try
        for (i,(d,t)) in enumerate(in_dt)
            (d==3 && isvol[i] && !preserved[i]) || continue
            isempty(vol_image[i]) && continue
            om=_model_occ_boolean_measure(kernel,
                get(kernel.bindings,(d,t),UInt64(0)))
            isfinite(om) || continue
            s=0.0
            for pi in vol_image[i]
                p=pieces[pi]
                id=p.pseudo!=0 ?
                    get(kernel.bindings,(3,tags[p.pseudo]),UInt64(0)) :
                    get(pub.ids,(3,p.vtag),UInt64(0))
                s+=_model_occ_boolean_measure(kernel,id)
            end
            (isfinite(s) && abs(s-om)>1e-5*max(1.0,abs(om))) &&
                throw(ErrorException("$caller: the pieces of Volume[$t] "*
                    "measure $(s) where it measured $(om); the operation is "*
                    "not supported for this input"))
        end
    finally
        _model_occ_boolean_hide_staged!(kernel,added)
    end
    # kernel mutation: unbind removed operands recursively, then bind the
    # staged shapes — upstream's remove-then-bind order. With
    # remove=false modified operands stay bound beside their images.
    for (i,(d,t)) in enumerate(in_dt)
        preserved[i] && continue
        rem(i) || continue
        id=get(kernel.bindings,(d,t),nothing)
        id===nothing || _model_occ_unbind!(kernel,id,true)
    end
    for (dim,ktag,id) in pub.planned
        _model_occ_bind_shape!(kernel,dim,ktag,id,pub.staged[id])
    end
    isempty(pub.planned) ||
        (kernel.next_shape=max(kernel.next_shape,pub.next_id))
    _model_occ_collect_shapes!(kernel)
    # `out` — upstream `_multiBind` FACE traversal: each result face lists
    # once per compound visit while `!exists || _toPreserve`. A face bound
    # at an operand tag (preserved or 1:1-claimed) pushes per shell
    # occurrence plus its own top-level binding; a fresh face pushes only
    # at its standalone visit — shell-internal fresh faces never list.
    resolve2=st->begin
        st===nothing && return 0
        # verbatim faces of preserved operands keep their original binding
        get(ktag2,st,get(pub.ktags,(2,st),
                         get(matmap,(2,st),0)!=0 ? st : 0))
    end
    out=Tuple{Int,Int}[]
    for p in pieces
        if p.pseudo!=0
            push!(out,(3,tags[p.pseudo]))
        else
            push!(out,(3,ktag3[p.vtag]))
        end
    end
    # faces kept at an operand's tag: a surface operand kept as it was or
    # rebound 1:1 (a fresh face whose tag merely equals a removed
    # operand's tag is no operand face)
    operand_tags=Set{Int}()
    for (i,(d,t)) in enumerate(in_dt)
        d==2 || continue
        preserved[i] && (push!(operand_tags,t);continue)
        for ((dim,_),j) in claim
            dim==2 && j==i && rem(i) && push!(operand_tags,t)
        end
    end
    topreserve(st)=resolve2(st) in operand_tags
    # shell visits in piece order — preserved faces push per occurrence
    for p in pieces
        p.pseudo==0 || continue
        claimed_piece(p) && continue
        for sh in sm.volumes[p.vtag], ss in sm.surface_loops[sh]
            st=abs(ss)
            topreserve(st) || continue
            push!(out,(2,resolve2(st)))
        end
    end
    # standalone visits: free faces once each, in the sheets' order with a
    # sheet kept as it was in its place (baffles.geo: 17, 21-25, 20)
    free_stags=Set{Int}(fe.stag for fe in faces)
    listed=Set{Int}()
    for (i,(d,t)) in enumerate(in_dt)
        isvol[i] && continue
        if preserved[i]
            # a kept wall inside the shells lists with them below
            t in free_stags && (push!(listed,t);push!(out,(2,t)))
            continue
        end
        for st in face_image[i]
            (st in free_stags && !(st in listed)) || continue
            push!(listed,st);push!(out,(2,ktag2[st]))
        end
    end
    for fe in ofaces
        fe.stag in listed && continue
        push!(listed,fe.stag);push!(out,(2,ktag2[fe.stag]))
    end
    # a solid rebound 1:1 at its operand's tag lists its faces as its shell
    # meets them, then its internal faces: a fresh face the first time, a
    # face kept at an operand tag at every visit (baffles.geo's Volume 1:
    # 26-31, 17, 20; Volume 2: 32-36)
    klisted=Set{Int}()
    for st in listed
        push!(klisted,get(ktag2,st,st))
    end
    for p in pieces
        (p.pseudo==0 && claimed_piece(p)) || continue
        sts=Int[]
        for sh in sm.volumes[p.vtag], ss in sm.surface_loops[sh]
            push!(sts,abs(ss))
        end
        for (dim,st) in get(sm.embeds,(3,p.vtag),())
            dim==2 && push!(sts,st)
        end
        for st in sts
            k=resolve2(st)
            k==0 && continue
            if topreserve(st)
                push!(out,(2,k))
            elseif !(k in klisted)
                push!(klisted,k);push!(out,(2,k))
            end
        end
    end
    pushed_binding=Set{Int}()
    for p in pieces
        p.pseudo==0 || continue
        claimed_piece(p) && continue
        for sh in sm.volumes[p.vtag], ss in sm.surface_loops[sh]
            st=abs(ss)
            (topreserve(st) && !(st in free_stags) &&
             !(st in pushed_binding)) || continue
            push!(pushed_binding,st);push!(out,(2,resolve2(st)))
        end
    end
    for (i,(d,t)) in enumerate(in_dt)
        preserved[i] || continue
        dt=(d,t)
        dt in out || push!(out,dt)
    end
    # maps: volumes list volume pieces; surfaces list credited faces — free
    # faces first then shell-absorbed pieces
    out_map=Vector{Tuple{Int,Int}}[]
    for (i,(d,t)) in enumerate(in_dt)
        lst=Tuple{Int,Int}[]
        if preserved[i]
            push!(lst,(d,t))
        elseif isvol[i]
            for pi in vol_image[i]
                p=pieces[pi]
                push!(lst,(3,p.pseudo!=0 ? tags[p.pseudo] :
                           ktag3[p.vtag]))
            end
        else
            for st in face_image[i]
                kt=resolve2(st)
                kt!=0 && push!(lst,(2,kt))
            end
        end
        push!(out_map,lst)
    end
    return out,out_map
end
