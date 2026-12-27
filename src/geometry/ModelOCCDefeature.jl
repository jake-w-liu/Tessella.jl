# Faces taken off solids (`occ.defeature`), after BRepAlgoAPI_Defeaturing.
#
# The faces to remove fall into features, sets that hang together over edges. The faces
# on the other side of those edges are the feature's neighbours. Without the feature the
# solid has a gap, which parts of the neighbours' surfaces close:
#
# - A feature that stands inside its neighbours, as a hole or a boss does, leaves a whole
#   inner wire in each of them. The wire goes.
# - Otherwise the neighbours' surfaces are laid out around the gap, and cut along their
#   faces and along each other. The pieces that change sides, those that the neighbours
#   gain and those that they lose, bound the space between the old solid and the new one
#   together with the feature. `_occ_fill` finds them: every edge must have two faces.
#
# The solids are taken apart as for a Boolean (`_BrepSolid`), and the result is made and
# numbered like that of a Boolean.

# The faces at each edge of a solid.
function _occ_faces_around(S)
    around=[Int[] for _ in S.edges]
    for (f,face) in enumerate(S.faces), w in face.wires, (e,_,_) in w
        f in around[e] || push!(around[e],f)
    end
    return around
end

# The faces `lost` in sets that hang together over edges.
function _occ_features(S,around,lost)
    out=Vector{Int}[];left=Set{Int}(lost)
    for start in lost
        start in left || continue
        delete!(left,start);feature=[start]
        for f in feature, w in S.faces[f].wires, (e,_,_) in w, g in around[e]
            g in left && (delete!(left,g);push!(feature,g))
        end
        push!(out,sort!(feature))
    end
    return out
end

# The edges of a feature that other faces have too.
_occ_gap(S,around,feature)=Set{Int}(e for f in feature for w in S.faces[f].wires for (e,_,_) in w
                                    if any(g->!(g in feature),around[e]))

_occ_with_faces(S,faces)=_BrepSolid(S.pts,S.ptags,S.edges,S.ctags,faces,false,S.listing,nothing)

# The wires that the feature leaves in its neighbours, if each is a whole inner one:
# face => places of its wires. `nothing` for any other feature.
function _occ_inner_rims(S,around,feature)
    gap=_occ_gap(S,around,feature);rims=Dict{Int,Vector{Int}}()
    for f in unique!(sort!(Int[f for e in gap for f in around[e] if !(f in feature)]))
        for (k,w) in enumerate(S.faces[f].wires)
            n=count(x->x[1] in gap,w)
            n==0 && continue
            k>1 && n==length(w) || return nothing
            push!(get!(Vector{Int},rims,f),k)
        end
    end
    return rims
end

# The solid S without the faces of the Surfaces `gone`.
function _occ_without_faces(S,gone,fresh,tol,caller)
    any(f->f.stag in gone,S.faces) || return S
    lost(S)=findall(f->f.stag in gone,S.faces)
    around=_occ_faces_around(S);out=Set{Int}();rims=Dict{Int,Vector{Int}}()
    for feature in _occ_features(S,around,lost(S))
        inner=_occ_inner_rims(S,around,feature)
        inner===nothing && continue
        mergewith!(vcat,rims,inner);union!(out,feature)
    end
    if !isempty(rims)
        # (inside its hole a wire bounds what the face gains)
        gains=_BrepFace[_BrepFace(S.faces[f].sg,0,S.faces[f].orev,[S.faces[f].wires[k]]) for f in sort!(collect(keys(rims))) for k in rims[f]]
        _occ_refuse_crossings(_occ_part(S,gains),S,Int[k for k in eachindex(S.faces) if !(k in out)],tol,caller)
    end
    S=_occ_with_faces(S,_BrepFace[haskey(rims,k) ? _BrepFace(f.sg,f.stag,f.orev,
        [w for (n,w) in enumerate(f.wires) if !(n in rims[k])]) : f
        for (k,f) in enumerate(S.faces) if !(k in out)])
    while true
        around=_occ_faces_around(S);features=_occ_features(S,around,lost(S))
        isempty(features) && break
        S=_occ_close_gap(S,around,features[1],fresh,tol,caller)
    end
    isempty(S.faces) && throw(ArgumentError("$caller: no face of the solid is left"))
    return S
end

# Numbers for new edges, and those made so far: solids that share a wall share its edges.
mutable struct _OCCFreshEdges
    last::Int
    known::Vector{Tuple{Int,_BrepEdge,NTuple{2,NTuple{3,Float64}}}}
end

# Faces with the edges and vertices of S that they use, as a sheet for the Boolean engine.
function _occ_part(S,faces)
    used=sort!(unique!(Int[e for f in faces for w in f.wires for (e,_,_) in w]));place=Dict(e=>k for (k,e) in enumerate(used))
    ends=sort!(unique!(Int[v for e in S.edges[used] for v in (e.v1,e.v2)]));spot=Dict(v=>k for (k,v) in enumerate(ends))
    return _BrepSolid(S.pts[ends],S.ptags[ends],[_BrepEdge(e.curve,e.t0,e.t1,spot[e.v1],spot[e.v2]) for e in S.edges[used]],
        S.ctags[used],[_BrepFace(f.sg,f.stag,f.orev,[Tuple{Int,Int,NamedTuple}[(place[e],s,pc) for (e,s,pc) in w] for w in f.wires])
        for f in faces],true,nothing,nothing)
end

# Refuse new parts of faces that another face of the solid runs through.
function _occ_refuse_crossings(sheet,S,others,tol,caller)
    box(P,f)=(at=[_brep_vertex_eval(P.edges[e].curve,P.edges[e].t0+(P.edges[e].t1-P.edges[e].t0)*k/16) for w in f.wires for (e,_,_) in w for k in 0:16];
        b=_brep_face_box(P,f);all(isfinite,(b[1]...,b[2]...)) ? b : (reduce((a,b)->min.(a,b),at),reduce((a,b)->max.(a,b),at)))
    boxes=[box(sheet,f) for f in sheet.faces]
    near=filter(k->(b=box(S,S.faces[k]);any(a->!_brep_boxes_apart(a,b,1e-6),boxes)),others)
    isempty(near) && return nothing
    (;secs_pf)=_brep_arrangement(:fragments,[sheet,_occ_part(S,S.faces[near])],falses(2),caller)
    k=findfirst(!isempty,secs_pf[2])
    k===nothing || throw(ArgumentError("$caller: what closes the gap runs into Surface[$(S.faces[near[k]].stag)]"))
    return nothing
end

# ── the surfaces around a gap ───────────────────────────────────────────────

# The faces `members` of S, which lie on one surface, and the free parts of that surface
# around them, up to a window that holds `box`: a sheet for the Boolean engine. `walls`
# are other faces on the surface. Returns the sheet and for each of its faces the face of
# S that it is, 0 for a free part.
function _occ_sheet(S,members,walls,gap,box,fresh,tol,caller)
    ref=S.faces[members[1]];sg=ref.sg
    edges=_BrepEdge[];ctags=Int[];pts=NTuple{3,Float64}[];known=Dict{Int,Int}()
    function vertex(p)
        k=findfirst(q->_b3dist(p,q)<=tol*max(1.0,maximum(abs,p)),pts)
        k===nothing || return k
        push!(pts,p);return length(pts)
    end
    function edge!(curve,t0,t1,c,a=_brep_vertex_eval(curve,t0),b=_brep_vertex_eval(curve,t1))
        push!(edges,_BrepEdge(curve,t0,t1,vertex(a),vertex(b)));push!(ctags,c)
        return length(edges)
    end
    old!(e)=get!(known,e) do
        ed=S.edges[e];edge!(ed.curve,ed.t0,ed.t1,S.ctags[e],S.pts[ed.v1],S.pts[ed.v2])
    end
    new!(curve,t0,t1)=edge!(curve,t0,t1,fresh.last+=1)
    faces=_BrepFace[]
    # The rim of all these faces in the chart of the first. `side` is 1 where they lie to the
    # left of the growing parameter, and -1 where they lie to the right. With `cut` they lie
    # on both sides, along a cut of the chart or between two of them.
    uses=Dict{Int,Int}();all_of=vcat(members,walls)
    for f in all_of, w in S.faces[f].wires, (e,_,_) in w
        uses[e]=get(uses,e,0)+1
    end
    rim=@NamedTuple{pc::Any,e::Int,side::Int,cut::Bool}[]
    for f in all_of
        face=_occ_in_chart(S,S.faces[f],ref,caller)
        f in members && push!(faces,_BrepFace(sg,face.stag,face.orev,
            [Tuple{Int,Int,NamedTuple}[(old!(e),s,pc) for (e,s,pc) in w] for w in face.wires]))
        for (k,w) in enumerate(face.wires)
            left=_occ_runs_left(S,face,k)
            append!(rim,((pc=pc,e=e,side=(s>0)==left ? 1 : -1,cut=uses[e]>1) for (e,s,pc) in w))
        end
    end
    lo,hi,turns=_occ_window(S,sg,ref,rim,box)
    arcs=NamedTuple[]
    arc!(pc,e,side)=(ed=edges[e];push!(arcs,(pc=pc,t0=ed.t0,t1=ed.t1,e=e,side=side,key=(:e,ctags[e],ed.t0,ed.t1),
        crv=ed.curve,neg=false)))
    seams=_occ_rim_arcs!(arc!,S,sg,all_of,rim,old!,new!,lo,hi,turns,tol,caller)
    nodes,at=_brep_uv_nodes(Tuple{Float64,Float64}[_brep_pc_eval(ar.pc,t) for ar in arcs for t in (ar.t0,ar.t1)],1e2tol)
    arcs=[merge(ar,(a=at[2k-1],b=at[2k])) for (k,ar) in enumerate(arcs)]
    cycles=_brep_part_cycles(arcs,_brep_uv_arrange(arcs,length(nodes),tol,caller))
    taken(c)=any(((k,fwd),)->arcs[k].side!=0 && (arcs[k].side>0)==fwd,cycles[c])
    regions,_=_brep_group_cycles(arcs,cycles,_occ_window_face(sg,lo,hi)...,tol,caller)
    filter!(r->!any(taken,r),regions)
    # those at the gap, and what goes on from them over a cut of the chart
    curves(r)=(arcs[k].e for c in r for (k,_) in cycles[c])
    gaps=Set(known[e] for e in gap if haskey(known,e))
    near=filter(r->any(in(gaps),curves(r)),regions)
    for r in near, q in regions
        q in near || isdisjoint(curves(r),Iterators.filter(in(seams),curves(q))) || push!(near,q)
    end
    for r in near
        push!(faces,_BrepFace(sg,0,ref.orev,[Tuple{Int,Int,NamedTuple}[
            (arcs[k].e,fwd ? 1 : -1,arcs[k].pc) for (k,fwd) in cycles[c]] for c in r]))
    end
    sheet=_occ_part(_BrepSolid(pts,-collect(eachindex(pts)),edges,ctags,faces,true,nothing,nothing),faces)
    return sheet,vcat(members,zeros(Int,length(near)))
end

# Whether the k-th wire of a face has the face to its left in the chart.
function _occ_runs_left(S,face,k)
    area=sum(face.wires[k];init=0.0) do (e,s,pc)
        ed=S.edges[e];_brep_pc_arc_area(pc,s>0 ? ed.t0 : ed.t1,s>0 ? ed.t1 : ed.t0)
    end
    return (k==1)==(area>0)
end

# The normal of a surface to which the sign of a face in its shell refers.
_occ_sense(sg,uv)=sg.occ===:plane ? sg.axis : ((_,du,dv)=_occ_surface_d1(sg,uv...);_b3cross(du,dv))

# The face with its traces in the chart of the face `ref` on the same surface.
function _occ_in_chart(S,face,ref,caller)
    face===ref && return face
    map=_brep_coinc_map(ref.sg,face.sg)
    map===:same && return _BrepFace(ref.sg,face.stag,face.orev,face.wires)
    map===nothing && throw(ArgumentError("$caller: Surface[$(face.stag)] and Surface[$(ref.stag)] " *
        "lie on one surface, and their parameters cannot be compared"))
    wires=[Tuple{Int,Int,NamedTuple}[(e,s,((q,turned)=_brep_map_pc(pc,map);turned ? (neg2d=(q,),) : q)) for (e,s,pc) in w]
           for w in face.wires]
    e,_,pc=face.wires[1][1];uv=_brep_pc_eval(pc,S.edges[e].t0)
    same=_b3dot(_occ_sense(face.sg,uv),_occ_sense(ref.sg,_brep_surface_uv(ref.sg,_brep_surface_eval(face.sg,uv...))))>0
    return _BrepFace(ref.sg,face.stag,same ? face.orev : -face.orev,wires)
end

# The window of a chart that holds the rim of the faces and the points of `box`, and the
# lengths of its two directions that close on themselves.
function _occ_window(S,sg,ref,rim,box)
    ranges=[(ed=S.edges[r.e];(_brep_pc_urange(r.pc,ed.t0,ed.t1),_brep_pc_vrange(r.pc,ed.t0,ed.t1))) for r in rim]
    lo=[minimum(first,(r[k] for r in ranges);init=Inf) for k in 1:2]
    hi=[maximum(last,(r[k] for r in ranges);init=-Inf) for k in 1:2]
    turns=(_brep_uperiod(sg),_brep_vperiod(sg))
    around=[(box[i][1],box[j][2],box[k][3]) for i in 1:2 for j in 1:2 for k in 1:2]
    if sg.occ===:plane
        for p in around, (k,x) in enumerate(_brep_plane_uv(sg,p))
            lo[k]=min(lo[k],x);hi[k]=max(hi[k],x)
        end
    elseif sg.occ in (:cylinder,:cone)
        slant=sg.occ===:cone ? _occ_cone_slant(sg.height,sg.r2-sg.r1)/sg.height : 1.0
        for p in around
            v=_b3dot(_b3(p,sg.center),sg.axis)*slant
            lo[2]=min(lo[2],v);hi[2]=max(hi[2],v)
        end
        lo[1]=_brep_face_ubase(S.edges,ref);hi[1]=lo[1]+turns[1]
    end
    margin=0.1 .*(hi.-lo)
    if sg.occ===:plane
        lo.-=margin;hi.+=margin
    elseif sg.occ in (:cylinder,:cone)
        lo[2]-=margin[2];hi[2]+=margin[2]
        if sg.occ===:cone && sg.r1!=sg.r2
            # a cone ends in its tip
            tip=-sg.r1*_occ_cone_slant(sg.height,sg.r2-sg.r1)/(sg.r2-sg.r1)
            sg.r2>sg.r1 ? (lo[2]=max(lo[2],tip)) : (hi[2]=min(hi[2],tip))
        end
    else
        least,most=_occ_surface_bounds(sg)
        base=(_brep_face_ubase(S.edges,ref),_brep_face_vbase(S.edges,ref))
        for k in 1:2
            lo[k],hi[k]=turns[k]>0 ? (base[k],base[k]+turns[k]) : (least[k],most[k])
        end
    end
    return (lo[1],lo[2]),(hi[1],hi[2]),turns
end

# The window as a face, for the engine.
function _occ_window_face(sg,lo,hi)
    corners=((lo[1],lo[2]),(hi[1],lo[2]),(hi[1],hi[2]),(lo[1],hi[2]))
    wire=Tuple{Int,Int,NamedTuple}[(k,1,(lin2d=(corners[k],corners[mod1(k+1,4)].-corners[k]),)) for k in 1:4]
    return [_BrepEdge((kind=:none,),0.0,1.0) for _ in 1:4],_BrepFace(sg,0,1,[wire])
end

# The curve on a surface along which one chart coordinate is `x` and the other runs from
# `a` to `b`: its record, and its parameters at the ends.
function _occ_chart_line(sg,k,x,a,b)
    at(t)=k==1 ? (x,t) : (t,x)
    P(t)=_brep_surface_eval(sg,at(t)...)
    if k==2 && _brep_uv_singular(sg,at(a),1e-9)
        return (kind=:degenerate,xyz=P(a)),a,b
    elseif sg.occ===:plane || k==1 && sg.occ in (:cylinder,:cone)
        p=P(a);d=_b3(P(b),p);l=_b3norm(d)
        return (kind=:line,o=_b3(p,_b3mul(d,a/l)),d=_b3mul(d,1/l)),a,b
    elseif sg.occ in (:cylinder,:cone,:sphere,:torus)
        # a circle around the axis, or one through it: its centre and its first directions
        c=k==1 ? (sg.occ===:sphere ? sg.center :
                _b3add(sg.center,_b3mul(_b3unit(_b3(_b3add(P(0.0),P(Float64(π))),_b3mul(sg.center,2.0))),sg.r1))) :
            _b3mul(_b3add(P(0.0),P(Float64(π))),0.5)
        X=_b3(P(0.0),c);r=_b3norm(X);X=_b3mul(X,1/r);Y=_b3mul(_b3(P(π/2),c),1/r)
        return (kind=:circle,c=c,n=_b3cross(X,Y),x=X,y=Y,r=r),a,b
    end
    record=(occ=:surface_iso,face=sg,axis=3-k,fixed=x,t0=a,t1=b)
    curve,_,_=_brep_record_curve(record,:surface_iso)
    return curve,a,b
end

# Hand the arcs that bound the free parts of a window to `arc!`: the rim of the faces, that
# of the window, and the cuts where the chart closes on itself. Returns the edges of those
# cuts.
function _occ_rim_arcs!(arc!,S,sg,faces,rim,old!,new!,lo,hi,turns,tol,caller)
    near=1e2tol;seams=Set{Int}()
    shift(pc,k,x)=k==1 ? _brep_shift_pc(pc,x) : _brep_shift_pc_v(pc,x)
    range(pc,ed,k)=k==1 ? _brep_pc_urange(pc,ed.t0,ed.t1) : _brep_pc_vrange(pc,ed.t0,ed.t1)
    # The arcs of the rim in the window. One along a cut of the chart is at both ends of the
    # window, unless it has the faces on both sides: then each use lies beside its face.
    placed=eltype(rim)[]
    for r in rim
        ed=S.edges[r.e];pcs=Any[r.pc]
        for k in 1:2
            turns[k]>0 || continue
            pcs=reduce(vcat,map(pcs) do pc
                a,b=range(pc,ed,k)
                n=floor((a+b)/2/turns[k]-lo[k]/turns[k])
                if b-a<=near && min(mod(a-lo[k],turns[k]),mod(lo[k]-a,turns[k]))<=near
                    n=round((a-lo[k])/turns[k])
                    r.cut || return [shift(pc,k,n*turns[k]),shift(pc,k,(n-1)*turns[k])]
                    # (along it the other coordinate grows or falls)
                    below=(_brep_pc_tangent(pc,(ed.t0+ed.t1)/2)[3-k]>0)==((k==1)==(r.side>0))
                    n-=below ? 1 : 0
                elseif a<lo[k]+n*turns[k]-near || b>lo[k]+(n+1)*turns[k]+near
                    throw(ArgumentError("$caller: the faces around the gap run over a cut of their surface"))
                end
                return n==0 ? [pc] : [shift(pc,k,n*turns[k])]
            end)
        end
        append!(placed,(merge(r,(pc=pc,)) for pc in pcs))
    end
    middle(r)=(ed=S.edges[r.e];_brep_pc_eval(r.pc,(ed.t0+ed.t1)/2))
    placed=[r for (i,r) in enumerate(placed) if !(r.cut && any(((j,q),)->j!=i && q.e==r.e &&
        hypot((middle(q).-middle(r))...)<=near,enumerate(placed)))]
    for k in 1:2
        # the two sides where the k-th coordinate is constant
        other=3-k
        for x in (turns[k]>0 ? (lo[k],) : (lo[k],hi[k]))
            stops=[lo[other],hi[other]];along=NTuple{2,Float64}[]
            for r in placed
                ed=S.edges[r.e];a,b=range(r.pc,ed,k)
                on(y)=abs(y-x)<=near || turns[k]>0 && abs(y-hi[k])<=near
                on(a) && on(b) && b-a<=near && push!(along,range(r.pc,ed,other))
                for t in (ed.t0,ed.t1)
                    uv=_brep_pc_eval(r.pc,t)
                    on(uv[k]) && push!(stops,uv[other])
                end
            end
            sort!(stops)
            for (a,b) in zip(stops,@view stops[2:end])
                b-a>near && !any(r->r[1]<(a+b)/2<r[2],along) || continue
                uv=(m=(a+b)/2;s=x+1e-6*(hi[k]-lo[k])*(x==hi[k] ? -1 : 1);k==1 ? (s,m) : (m,s))
                P=_brep_surface_eval(sg,uv...)
                any(f->_brep_point_in_face(S.edges,S.faces[f],P,tol),faces) && continue
                e=new!(_occ_chart_line(sg,k,x,a,b)...)
                line(y)=(lin2d=k==1 ? ((y,0.0),(0.0,1.0)) : ((0.0,y),(1.0,0.0)),)
                arc!(line(x),e,0)
                turns[k]>0 && (arc!(line(hi[k]),e,0);push!(seams,e))
            end
        end
    end
    foreach(r->arc!(r.pc,old!(r.e),r.side),placed)
    return seams
end

# ── the pieces that close a gap ─────────────────────────────────────────────

# A piece of a sheet: the face of the solid of which it is a part (0 for a free part of the
# surface), how often it has each edge, and its size.
struct _OCCPiece
    sheet::Int
    face::Int
    spec::NamedTuple
    edges::Dict{Int,Int}
    size::Float64
end

# The solid S without the faces of a feature, closed by its neighbours.
function _occ_close_gap(S,around,feature,fresh,tol,caller)
    gap=_occ_gap(S,around,feature);lost=Set(feature)
    keep=Int[f for f in eachindex(S.faces) if !(f in lost)]
    beside=sort!(unique!(Int[f for e in gap for f in around[e] if !(f in lost)]))
    isempty(beside) && return _occ_with_faces(S,S.faces[keep])
    fail(why="")=throw(ArgumentError("$caller: the faces beside " *
        join(("Surface[$(S.faces[f].stag)]" for f in feature),", ") * " do not close the gap" * why))
    x0,y0,z0,x1,y1,z1=_brep_points_box(S);reach=hypot(x1-x0,y1-y0,z1-z0)
    near=[_brep_curve_eval(ed.curve,ed.t0+(ed.t1-ed.t0)*k/16) for e in gap for ed in (S.edges[e],) for k in 0:16]
    window=(reduce((a,b)->min.(a,b),near).-reach,reduce((a,b)->max.(a,b),near).+reach)
    # neighbours on one surface share a sheet
    sheets=_BrepSolid[];owners=Vector{Int}[];groups=Vector{Int}[]
    for f in beside
        g=findfirst(g->_brep_faces_coincident(S.faces[g[1]].sg,S.faces[f].sg),groups)
        g===nothing ? push!(groups,[f]) : push!(groups[g],f)
    end
    pieces,names,flips=try
        for group in groups
            walls=Int[f for f in keep if !(f in group) && _brep_faces_coincident(S.faces[group[1]].sg,S.faces[f].sg)]
            sheet,owner=_occ_sheet(S,group,walls,gap,window,fresh,tol,caller)
            push!(sheets,sheet);push!(owners,owner)
        end
        pieces,names=_occ_pieces(sheets,owners,tol,caller)
        pieces,names,_occ_fill(S,keep,beside,pieces,names)
    catch err                                  # the surfaces meet in a way that is no edge
        err isa Union{ArgumentError,ErrorException} || rethrow()
        fail(": "*replace(err.msg,"$caller: "=>""))
    end
    flips===nothing && fail()
    gains=[pieces[k].spec for k in flips if pieces[k].face==0]
    isempty(gains) || _occ_refuse_crossings(_occ_spec_sheet(gains),S,setdiff(keep,beside),tol,caller)
    return _occ_filled(S,keep,beside,gap,pieces,names,flips,fresh,tol,caller)
end

# Pieces as a sheet of their own.
function _occ_spec_sheet(specs)
    edges=_BrepEdge[];ctags=Int[];pts=NTuple{3,Float64}[];known=Dict{Any,Int}()
    vertex(p)=(push!(pts,p);length(pts))
    faces=map(specs) do s
        _BrepFace(s.sg,0,s.sgn,[Tuple{Int,Int,NamedTuple}[(get!(known,ar.key) do
            push!(edges,_BrepEdge(ar.crv,minmax(ar.vt0,ar.vt1)...,vertex(_brep_piece_vertex(s,ar,min(ar.vt0,ar.vt1))),
                vertex(_brep_piece_vertex(s,ar,max(ar.vt0,ar.vt1)))));push!(ctags,-length(edges));length(edges)
        end,ar.fwd⊻ar.neg ? 1 : -1,ar.neg ? _brep_flip_pc(ar.pc,"defeature") : ar.pc) for ar in w] for w in s.wires])
    end
    return _BrepSolid(pts,-collect(eachindex(pts)),edges,ctags,faces,true,nothing,nothing)
end

# The pieces into which the sheets cut each other, with a number for every edge.
function _occ_pieces(sheets,owners,tol,caller)
    n=length(sheets)
    (;esplits,secs_pf,sec_edges,extra_arcs)=_brep_arrangement(:fragments,sheets,falses(n),caller)
    # an edge that two sheets have is cut alike in both
    cuts=Dict{Int,Vector{Float64}}()
    for (i,S) in enumerate(sheets), (e,ts) in esplits[i]
        append!(get!(Vector{Float64},cuts,S.ctags[e]),ts)
    end
    foreach(sort!,values(cuts))
    names=Dict{Any,Int}();pieces=_OCCPiece[]
    for (i,S) in enumerate(sheets)
        splits=Dict{Int,Vector{Float64}}(e=>cuts[c] for (e,c) in enumerate(S.ctags) if haskey(cuts,c))
        for (k,f) in enumerate(S.faces)
            regions,arcs,cycles=_brep_face_regions(S,f,i,splits,secs_pf[i][k],extra_arcs[i][k],tol,caller)
            for r in regions
                wires=[[_brep_wire_arc(arcs[a],fwd) for (a,fwd) in cycles[c]] for c in r]
                spec=(sg=f.sg,stag=f.stag,sgn=f.orev,wires=wires,sev=sec_edges)
                count=Dict{Int,Int}()
                for w in wires, ar in w
                    e=get!(names,ar.key,length(names)+1);count[e]=get(count,e,0)+1
                end
                push!(pieces,_OCCPiece(i,owners[i][k],spec,count,_occ_piece_size(f.sg,arcs,cycles,r,tol,caller)))
            end
        end
    end
    return pieces,names
end

# About the area of a piece.
function _occ_piece_size(sg,arcs,cycles,region,tol,caller)
    area=abs(sum(c->_brep_cycle_area(arcs,cycles[c]),region))
    uv=_brep_region_sample(arcs,cycles,region,tol,caller)
    _,du,dv=_occ_surface_d1(sg,uv...)
    return area*_b3norm(_b3cross(du,dv))
end

# The way in which a use of an edge runs around the outside of its face: +1 along the
# edge. `along` tells whether it runs so in the chart, with the face to its left.
function _occ_turn(sg,orev,along)
    turned=sg.occ===:plane && _b3dot(_b3cross(sg.X,sg.Y),sg.axis)<0
    return xor(along,orev<0,turned) ? 1 : -1
end

# The pieces that change sides when a feature goes: of the free parts of the neighbours'
# surfaces those that become faces, of the neighbours those that are lost. After that every
# edge has no face or two, which go on in one another. Of several ways the one is taken in
# which the neighbours lose the least, and then the smallest. `nothing` if there is none.
function _occ_fill(S,keep,beside,pieces,names)
    n=length(names);uses=zeros(Int,n);turns=zeros(Int,n);counts=trues(n)
    at=[Int[] for _ in 1:n];ways=[Tuple{Int,Int}[] for _ in pieces]
    for (k,p) in enumerate(pieces)
        for w in p.spec.wires, ar in w
            e=names[ar.key]
            ar.crv.kind===:degenerate && (counts[e]=false)
            push!(ways[k],(e,_occ_turn(p.spec.sg,p.spec.sgn,ar.fwd⊻ar.neg)))
        end
        foreach(e->push!(at[e],k),keys(p.edges))
    end
    change!(k,s)=for (e,t) in ways[k];uses[e]+=s;turns[e]+=s*t;end
    foreach(k->pieces[k].face!=0 && change!(k,1),eachindex(pieces))
    # the faces that are not cut
    fixed=Dict{Int,Vector{Int}}()
    for f in keep
        f in beside && continue
        face=S.faces[f]
        for (k,w) in enumerate(face.wires), left in (_occ_runs_left(S,face,k),), (e,s,_) in w
            push!(get!(Vector{Int},fixed,S.ctags[e]),_occ_turn(face.sg,face.orev,(s>0)==left))
        end
    end
    for (key,e) in names
        key isa Tuple && key[1]===:e || continue
        for t in get(fixed,key[2],());uses[e]+=1;turns[e]+=t;end
    end
    state=zeros(Int,length(pieces));best=Inf;answer=nothing;steps=0
    price=[p.size*(p.face==0 ? 1.0 : 1e3) for p in pieces]
    function open_edge()
        pick=0;least=typemax(Int)
        for e in 1:n
            counts[e] && !(uses[e]==0 || uses[e]==2 && turns[e]==0) || continue
            m=count(k->state[k]==0,at[e])
            m<least && (pick=e;least=m)
        end
        return pick
    end
    function go(cost)
        (cost<best && (steps+=1)<=100_000) || return nothing
        e=open_edge()
        e==0 && (best=cost;answer=findall(==(1),state);return nothing)
        tried=sort!(filter(k->state[k]==0,at[e]);by=k->price[k])
        for k in tried
            s=pieces[k].face==0 ? 1 : -1
            change!(k,s);state[k]=1
            go(cost+price[k])
            change!(k,-s);state[k]=-1
        end
        foreach(k->state[k]=0,tried)
        return nothing
    end
    go(0.0)
    return answer
end

# ── the solid with its gap closed ───────────────────────────────────────────

# The solid of the faces `keep`, with the pieces `flips` of its faces `beside` changed. Each
# of these takes in the free parts that it gains, and faces that so come to touch on one
# surface become one. An edge that ended at the gap goes on in what continues it.
function _occ_filled(S,keep,beside,gap,pieces,names,flips,fresh,tol,caller)
    flipped=Set(flips)
    chosen=[k for (k,p) in enumerate(pieces) if (p.face!=0)⊻(k in flipped)]
    sort!(chosen;by=k->(p=pieces[k];(p.face==0 ? typemax(Int) : p.face,k)))
    root=Dict(k=>k for k in chosen);find(k)=(while root[k]!=k;k=root[k];end;k)
    owner=Dict{NTuple{2,Int},Int}()
    for k in chosen, e in keys(pieces[k].edges)
        o=get!(owner,(pieces[k].sheet,e),k)
        a,b=find(o),find(k);a==b || (root[max(a,b)]=min(a,b))
    end
    specs=NamedTuple[];place=Int[]               # the new faces, and where they stand
    for k in chosen
        find(k)==k || continue
        group=[pieces[j].spec for j in chosen if find(j)==k]
        made=length(group)==1 ? group : _brep_merge_union_faces(group,collect(eachindex(group)),tol,caller)
        for spec in made
            push!(specs,_occ_whole_edges(spec,tol))
            push!(place,pieces[k].face==0 ? length(S.faces)+1 : pieces[k].face)
        end
    end
    # An edge can go on in another where one ended before: at the gap, and at an edge between
    # two faces that are one now. The other faces there have such edges too.
    left=Set{Int}(ar.key[2] for s in specs for w in s.wires for ar in w if ar.key isa Tuple && ar.key[1]===:e)
    corners=Set{Int}(v for f in beside for w in S.faces[f].wires for (e,_,_) in w
        if e in gap || !(S.ctags[e] in left) for v in (S.edges[e].v1,S.edges[e].v2))
    for f in keep
        (f in beside || !any(((e,_,_),)->S.edges[e].v1 in corners || S.edges[e].v2 in corners,
            Iterators.flatten(S.faces[f].wires))) && continue
        push!(specs,_occ_face_spec(S,f,tol,caller));push!(place,f)
    end
    stay=NTuple{3,Float64}[p for (v,p) in enumerate(S.pts) if !(v in corners)]
    specs=_occ_join_edges(specs,stay,tol,caller)
    # the faces with their edges by number
    edges=copy(S.edges);ctags=copy(S.ctags);pts=copy(S.pts);ptags=copy(S.ptags)
    number=Dict{Any,Int}((:e,S.ctags[e],minmax(ed.t0,ed.t1)...)=>e for (e,ed) in enumerate(S.edges))
    scale=maximum(p->maximum(abs,p),pts;init=1.0)
    function vertex(p)
        k=findfirst(q->_b3dist(p,q)<=1e-9*scale,pts)
        k===nothing || return k
        push!(pts,p);push!(ptags,-length(pts));return length(pts)
    end
    function edge(spec,ar)
        get!(number,ar.key) do
            lo,hi=minmax(ar.vt0,ar.vt1);a,b=_brep_piece_vertex(spec,ar,lo),_brep_piece_vertex(spec,ar,hi)
            push!(edges,_BrepEdge(ar.crv,lo,hi,vertex(a),vertex(b)))
            push!(ctags,_occ_fresh_tag!(fresh,edges[end],a,b,tol));length(edges)
        end
    end
    # (the normal of a plane is that of its wire: it runs as before)
    function face(spec,f)
        left=f>length(S.faces) || _occ_runs_left(S,S.faces[f],1)
        wires=map(spec.wires) do w
            wire=Tuple{Int,Int,NamedTuple}[(edge(spec,ar),ar.fwd⊻ar.neg==left ? 1 : -1,
                ar.neg ? _brep_flip_pc(ar.pc,caller) : ar.pc) for ar in w]
            left ? wire : reverse!(wire)
        end
        return _BrepFace(spec.sg,spec.stag,spec.sgn,wires)
    end
    faces=_BrepFace[]
    for f in vcat(keep,length(S.faces)+1)
        new=[face(specs[k],f) for k in eachindex(specs) if place[k]==f]
        append!(faces,isempty(new) && f<=length(S.faces) && !(f in beside) ? [S.faces[f]] : new)
    end
    return _BrepSolid(pts,ptags,edges,ctags,faces,false,S.listing,nothing)
end

# The number of a new edge: that of the same edge of a solid closed before, if there is one.
function _occ_fresh_tag!(fresh,ed,a,b,tol)
    near=1e2tol*max(1.0,maximum(abs,a),maximum(abs,b))
    for (c,old,ends) in fresh.known
        (_b3dist(a,ends[1])<=near && _b3dist(b,ends[2])<=near) && _brep_same_curve3d(ed.curve,old.curve,tol) &&
            _b3dist(_brep_curve_eval(ed.curve,(ed.t0+ed.t1)/2),_brep_curve_eval(old.curve,(old.t0+old.t1)/2))<=near && return c
    end
    fresh.last+=1;push!(fresh.known,(fresh.last,ed,(a,b)))
    return fresh.last
end

# A face of S, which nothing cuts, as a piece of a Boolean.
function _occ_face_spec(S,f,tol,caller)
    face=S.faces[f]
    regions,arcs,cycles=_brep_face_regions(S,face,1,Dict{Int,Vector{Float64}}(),NamedTuple[],NamedTuple[],tol,caller)
    length(regions)==1 || throw(ErrorException("$caller: Surface[$(face.stag)] falls apart"))
    at=Dict(c=>e for (e,c) in enumerate(S.ctags))
    wires=[map(cycles[c]) do (a,fwd)
        ar=_brep_wire_arc(arcs[a],fwd);ed=S.edges[at[ar.key[2]]]
        merge(ar,(v0=S.pts[ar.vt0==ed.t0 ? ed.v1 : ed.v2],v1=S.pts[ar.vt1==ed.t1 ? ed.v2 : ed.v1]))
    end for c in regions[1]]
    return (sg=face.sg,stag=face.stag,sgn=face.orev,wires=wires)
end

# The spec with the pieces of an edge that follow each other as one piece.
function _occ_whole_edges(spec,tol)
    named(ar)=ar.key isa Tuple && ar.key[1]===:e
    follows(a,b)=named(a) && named(b) && a.key[2]==b.key[2] && a.neg==b.neg && a.fwd==b.fwd &&
        abs((a.fwd ? a.t1 : a.t0)-(b.fwd ? b.t0 : b.t1))<=tol*max(1.0,abs(a.t1),abs(b.t1))
    function one(a,b)
        lo,hi=min(a.vt0,b.vt0),max(a.vt1,b.vt1)
        merge(a,(key=(:e,a.key[2],lo,hi),t0=min(a.t0,b.t0),t1=max(a.t1,b.t1),vt0=lo,vt1=hi))
    end
    wires=map(spec.wires) do w
        out=NamedTuple[]
        for ar in w
            !isempty(out) && follows(out[end],ar) ? (out[end]=one(out[end],ar)) : push!(out,ar)
        end
        length(out)>1 && follows(out[end],out[1]) && (out[1]=one(pop!(out),out[1]))
        out
    end
    return merge(spec,(wires=wires,))
end

# Join the edges that go on in one another where no third one meets them, except at the
# places `stay`.
function _occ_join_edges(specs,stay,tol,caller)
    T=_brep_edge_table(specs);near=1e-9*maximum(p->maximum(abs,p),T.points;init=1.0)
    fixed=[any(q->_b3dist(p,q)<=near,stay) for p in T.points]
    at=[Int[] for _ in T.points]
    for e in eachindex(T.keys)
        T.degenerate[e] || foreach(v->push!(at[v],e),unique(T.ends[e]))
    end
    way(e,v)=(k=T.ends[e][1]==v ? 1 : 2;d=last(_brep_curve_d1(T.curves[e],T.ranges[e][k]));k==1 ? d : _b3mul(d,-1.0))
    function next(e,v)                                 # the edge that continues e at v
        (fixed[v] || length(at[v])!=2) && return 0
        g=at[v][1]==e ? at[v][2] : at[v][1]
        a,b=T.curves[e],T.curves[g]
        T.ends[e][1]!=T.ends[e][2] && T.ends[g][1]!=T.ends[g][2] && _brep_same_curve3d(a,b,tol) || return 0
        p,q=way(e,v),way(g,v)
        return _b3dot(p,q)<0 && _b3norm(_b3cross(p,q))<=1e-6*_b3norm(p)*_b3norm(q) ? g : 0
    end
    used=falses(length(T.keys));runs=Vector{Tuple{Int,Bool}}[]
    for e in eachindex(T.keys)
        (used[e] || T.degenerate[e]) && continue
        used[e]=true;run=[(e,true)]
        for back in (true,false)
            g=e;v=T.ends[e][back ? 1 : 2]
            while true
                h=next(g,v)
                (h==0 || used[h]) && break
                used[h]=true;first_end=T.ends[h][1]==v
                back ? pushfirst!(run,(h,!first_end)) : push!(run,(h,first_end))
                g=h;v=T.ends[h][first_end ? 2 : 1]
            end
        end
        length(run)>1 && push!(runs,run)
    end
    return isempty(runs) ? specs : _brep_join_runs(specs,T,runs,tol,caller)
end

# ── the operation ───────────────────────────────────────────────────────────

# The faces of the solids as pieces of a Boolean, those that two solids share once.
function _occ_solid_specs(solids,tol,caller)
    kept=NamedTuple[]
    for (i,S) in enumerate(solids), k in eachindex(S.faces)
        f=S.faces[k];ends=Dict(c=>S.edges[e] for (e,c) in enumerate(S.ctags))
        regions,arcs,cycles=_brep_face_regions(S,f,i,Dict{Int,Vector{Float64}}(),NamedTuple[],NamedTuple[],tol,caller)
        length(regions)==1 || throw(ErrorException("$caller: a face of the solid falls apart"))
        regions,stored,flipped,_=_brep_face_orders(S,f,regions,arcs,cycles,tol)
        use=(_brep_bit(i),f.orev);keys=Set(arcs[a].key for c in regions[1] for (a,_) in cycles[c])
        twin=findfirst(s->s.oi!=i && s.names==keys && _brep_faces_coincident(s.sg,f.sg),kept)
        if twin!==nothing
            o=kept[twin];P=_brep_surface_eval(o.sg,o.ruv...)
            same=_b3dot(_occ_sense(o.sg,o.ruv),_occ_sense(f.sg,_brep_surface_uv(f.sg,P)))>0
            kept[twin]=merge(o,(uses=vcat(o.uses,(use[1],same ? use[2] : -use[2])),
                also=vcat(get(o,:also,Tuple{Int,Float64}[]),(i,Float64(length(kept)+1)))))
            continue
        end
        wires=[map(cycles[c]) do (a,fwd)
            ar=_brep_wire_arc(arcs[a],fwd);ed=ends[ar.key[2]]
            merge(ar,(v0=S.pts[ar.vt0==ed.t0 ? ed.v1 : ed.v2],v1=S.pts[ar.vt1==ed.t1 ? ed.v2 : ed.v1]))
        end for c in regions[1]]
        spots=[Int[findfirst(==((a,fwd⊻flipped)),cycles[c]) for (a,fwd) in stored[c]] for c in regions[1]]
        push!(kept,(sg=f.sg,stag=f.stag,wires=wires,uses=[use],sgn=f.orev,oi=i,
            ruv=_brep_region_sample(arcs,cycles,regions[1],tol,caller),rk=1,stored=spots,against=flipped,names=keys))
    end
    return kept
end

# What becomes of the volumes `in_dt` as the plan of a Boolean (`_occ_finish_boolean!`):
# `change(S,fresh,tol)` gives the new solid for each, S itself where nothing changes.
function _occ_rework_plan(change,m::GeoModel,in_dt,caller)
    kernel=m.occ_kernel;tags=Int[t for (_,t) in in_dt];n=length(tags);tol=_BREP_TOL
    sm=GeoModel();seen=Set{UInt64}();matmap=Dict{Tuple{Int,Int},UInt64}();snap=NTuple{3,Float64}[]
    for t in tags
        id=kernel.bindings[(3,t)]
        _model_occ_dist_materialize!(sm,kernel,3,id,seen,caller;snap,untyped_defaults=true)
        _model_occ_boolean_matmap!(matmap,kernel,id,caller)
    end
    for (k,known) in enumerate((sm.points,sm.curves,sm.surfaces,sm.volumes))
        sm.next_tag[k]=max(sm.next_tag[k],maximum(keys(known);init=0))
    end
    listing=_model_occ_boolean_listing(kernel,matmap);stored=Dict{Int,Vector{Int}}()
    pieces,image=_brep_with_span_layouts() do
        fresh=_OCCFreshEdges(maximum(keys(sm.curves);init=0),[])
        parts=[_brep_extract(sm,t,caller;listing) for t in tags]
        solids=[change(S,fresh,tol) for S in parts]
        kept=_occ_solid_specs(solids,tol,caller)
        # OpenCASCADE makes the solid anew from its first face that stays as it is on
        whole=[Dict(f.stag=>f for f in S.faces) for S in parts]
        same(s)=(f=get(whole[s.oi],s.stag,nothing);f!==nothing && s.names==Set(
            (:e,parts[s.oi].ctags[e],minmax(parts[s.oi].edges[e].t0,parts[s.oi].edges[e].t1)...) for w in f.wires for (e,_,_) in w))
        changed=[!same(s) for s in kept]
        ranks=map(1:n) do i
            mine=findall(s->any(u->u[1]==_brep_bit(i),s.uses),kept)
            Dict(k=>r for (r,k) in enumerate(sort(mine;by=k->(changed[k],k))))
        end
        kept=[changed[k] ? merge(s,(oi=0,)) : s for (k,s) in enumerate(kept)]
        touched=[now!==S for (now,S) in zip(solids,parts)]
        _brep_materialize_multi!(sm,:fragments,tags,kept,touched,n,n,caller;listing,stored_out=stored,ranks)
    end
    pub=_ModelOCCBooleanPub(caller,kernel,sm,matmap;stored)
    tops=map(pieces) do p
        p.pseudo==0 || return kernel.bindings[(3,tags[p.pseudo])]
        v=_alloc_tag!(sm,3,0,caller);sm.volumes[v]=p.shells
        _model_occ_boolean_solid!(pub,v,caller)
    end
    added=_model_occ_boolean_show_staged!(kernel,pub)
    try
        for id in tops
            _model_occ_boolean_measure(kernel,id)>0 || throw(ArgumentError(
                "$caller: the faces that are left bound no solid"))
        end
    finally
        _model_occ_boolean_hide_staged!(kernel,added)
    end
    return _occ_boolean_plan(pub.staged,_model_occ_boolean_tags(kernel,pub),pub.explorer,UInt64[tops...],
        Vector{UInt64}[UInt64[tops[k] for k in im] for im in image])
end

# Copies of the old shapes below `tops` for the plan of an operation whose result shares
# nothing with its operands. An edge then lists its start first. Returns the new `tops`.
function _occ_renew!(kernel,made::Dict{UInt64,_ModelOCCShape},tags,explorer,tops)
    shape(id)=get(()->kernel.shapes[id],made,id)
    old=UInt64[];seen=Set{UInt64}();stack=collect(UInt64,tops)
    while !isempty(stack)
        id=pop!(stack)
        id in seen && continue
        push!(seen,id);haskey(made,id) || push!(old,id)
        append!(stack,_model_occ_parts(shape(id)))
    end
    free=max(kernel.next_shape,maximum(keys(made);init=UInt64(0))+UInt64(1))
    copies=Dict{UInt64,UInt64}(id=>free+UInt64(k-1) for (k,id) in enumerate(sort!(old)))
    to(id)=get(copies,id,id);all_ids=Dict{UInt64,UInt64}(id=>to(id) for id in seen)
    moved(sh)=_ModelOCCShape(sh.dimension,_model_occ_remap_uses(sh.geometry,all_ids),to.(sh.children))
    for (id,sh) in collect(made)
        id in seen && (made[id]=moved(sh))
    end
    foreach(((id,order),)->explorer[id]=to.(order),collect(explorer))
    # the old records name curves and points by their tags, the plan by those in `tags`
    names(d)=Dict{Int,Int}(last(kernel.shape_tags[id])=>last(tags[id]) for id in old
        if haskey(kernel.shape_tags,id) && first(kernel.shape_tags[id])==d)
    curves,points=names(1),names(0)
    for id in old
        sh=kernel.shapes[id];new=copies[id]
        kernel.shapes[new]=moved(sh)
        _model_occ_rekey_pcurves!(kernel,Dict(new=>kernel.shapes[new]),curves;tagmap0=points)
        made[new]=kernel.shapes[new];delete!(kernel.shapes,new)
        haskey(tags,id) && (tags[new]=pop!(tags,id))
        sh.dimension!=1 && haskey(kernel.explorer,id) && (explorer[new]=to.(kernel.explorer[id]))
    end
    return to.(tops)
end

# Take the Surfaces `remove_tags` off the volumes and close the gaps. The new volumes share
# nothing with the old ones, which with `remove` give up their tags first, as in Gmsh.
# Returns the new volumes.
_model_occ_defeature(m::GeoModel,args...;kwargs...)=_model_occ_transaction(
    ()->_model_occ_defeature_build(m,args...;kwargs...),m)
function _model_occ_defeature_build(m::GeoModel,volume_tags,remove_tags;remove::Bool=true,caller="OCC.defeature")
    kernel=m.occ_kernel
    tags=unique!(Int[abs(_model_occ_requested_tag(t,caller)) for t in volume_tags])
    faces=Set{Int}()
    for t in tags
        id=get(kernel.bindings,(3,t),nothing)
        id===nothing && throw(ArgumentError("$caller: unknown OCC Volume[$t]"))
        for shell in kernel.shapes[id].children, (f,_) in kernel.shapes[shell].geometry.uses
            push!(faces,_model_occ_shape_tag(kernel,f,caller))
        end
    end
    gone=Set{Int}(abs(_model_occ_requested_tag(t,caller)) for t in remove_tags)
    isempty(gone) && throw(ArgumentError("$caller: no faces given to remove"))
    for t in sort!(collect(gone))
        t in faces || throw(ArgumentError("$caller: Surface[$t] is not a face of " *
            (length(tags)==1 ? "Volume[$(tags[1])]" : "the volumes")))
    end
    in_dt=Tuple{Int,Int}[(3,t) for t in tags];n=length(tags)
    _model_occ_need_parts!(m,kernel,_model_occ_closure(kernel,UInt64[kernel.bindings[e] for e in in_dt]),caller)
    out,_=_occ_in_boolean_frame(m,in_dt) do
        k=m.occ_kernel
        plan=_occ_rework_plan(m,in_dt,caller) do S,fresh,tol
            _occ_without_faces(S,gone,fresh,tol,caller)
        end
        made=Dict{UInt64,_ModelOCCShape}(id=>sh for (id,sh) in plan.shapes if !haskey(k.shapes,id))
        orders=Dict{UInt64,Vector{UInt64}}(id=>o for (id,o) in plan.explorer if haskey(made,id))
        operands=UInt64[k.bindings[e] for e in in_dt]
        same=_occ_unchanged!(k,made,plan.tags,orders,operands;solids=false)
        _occ_wire_orders!(k,made,orders,operands)
        tops=_occ_renew!(k,made,plan.tags,orders,UInt64[get(same,id,id) for id in plan.tops])
        _occ_bind_result!(m,(shapes=made,explorer=orders,shape_tags=plan.tags),tops,
            [UInt64[] for _ in 1:n],trues(n),in_dt,n,0,(remove,remove),caller;preserve=false)
    end
    return Int[t for (d,t) in out if d==3]
end
