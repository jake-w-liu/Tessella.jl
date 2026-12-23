# The shapes a Boolean leaves alone. The engine makes every face, edge and
# vertex of its result anew; OpenCASCADE keeps the operands' own wherever the
# operation did not change them, and Gmsh's tags follow the shapes. A vertex is
# an operand's if only one operand has a vertex there, an edge if it runs
# between two such vertices as an operand's edge does, a face if it has the
# edges of an operand's face, and a solid if it has the faces of an operand.

# Point of an edge's record at `t`, or `nothing` for one without a curve.
function _occ_record_point(g,t)
    kind=get(g,:occ,nothing)
    kind===:line && return _occ_line_point(g,t)
    kind===:circle && return _occ_circle_point(g,t)
    kind===:ellipse && return _occ_ellipse_point(g,t)
    kind===:copied_curve && return _model_occ_curve_d2(g.curve,t)[1]
    return nothing
end

# A box around the edge of a record, or `nothing`.
function _occ_record_box(g)
    kind=get(g,:occ,nothing)
    if kind===:line
        a,b=_occ_record_point(g,g.t0),_occ_record_point(g,g.t1)
        return min.(a,b),max.(a,b)
    elseif kind===:circle || kind===:ellipse
        rx,ry=kind===:circle ? (g.r,g.r) : (g.rx,g.ry)
        reach=ntuple(k->hypot(rx*g.X[k],ry*g.Y[k]),Val(3))
        return g.center.-reach,g.center.+reach
    elseif kind===:copied_curve && g.curve isa _ModelOCCNURBSCurve && all(>(0.0),g.curve.curve.weights)
        controls=g.curve.curve.controls
        return reduce((a,b)->min.(a,b),controls),reduce((a,b)->max.(a,b),controls)
    end
    return nothing
end

# `(a,b)` such that the record `g` at `t` is `old` at `a+b*t`, if they are one
# curve over one range.
function _occ_record_shift(old,g,tol)
    kind=get(g,:occ,nothing)
    (kind===get(old,:occ,nothing) && hasproperty(g,:t0) && hasproperty(old,:t0)) || return nothing
    t0,t1=Float64(g.t0),Float64(g.t1);o0,o1=Float64(old.t0),Float64(old.t1)
    kind===:degenerate && return abs(t0-o0)<=1e-9 && abs(t1-o1)<=1e-9 ? (0.0,1.0) : nothing
    ends=(_occ_record_point(g,t0),_occ_record_point(g,t1))
    any(isnothing,ends) && return nothing
    abs((t1-t0)-(o1-o0))<=1e-6*max(1.0,abs(o1-o0)) || return nothing
    for (a,b) in ((o0-t0,1.0),(o1+t0,-1.0))
        all((0.0,0.3,0.5,0.8,1.0)) do x
            t=t0+x*(t1-t0)
            _b3dist(_occ_record_point(g,t),_occ_record_point(old,a+b*t))<=tol
        end && return (abs(a)<=1e-14*max(1.0,abs(o0)) ? 0.0 : a,b)
    end
    return nothing
end

# The trace `pc` of an edge in the parameter `a+b*t` of the edge it is, or
# `nothing` if the trace has no such form.
function _occ_trace_along(pc,a::Float64,b::Float64)
    pc===nothing && return nothing
    a==0.0 && b==1.0 && return pc
    hasproperty(pc,:lin2d) && return _occ_pcurve_reparam(pc,-a/b,1/b)
    inner,turned=_brep_pc_unneg(pc)
    # pc(t) with t=(s-a)/b, for a turned trace inner(-t)
    sign=turned ? -b : b                  # inner runs along sign*s
    shift=turned ? a/b : -a/b             # inner at s=0
    moved=if hasproperty(inner,:lin2d)
        return _occ_pcurve_reparam(inner,shift,sign)
    elseif hasproperty(inner,:circ2d)
        c,x,r=inner.circ2d;s0,c0=_gm_sincos(shift)
        (circ2d=(c,(c0*x[1]-s0*x[2],c0*x[2]+s0*x[1]),r),)
    elseif hasproperty(inner,:spl2d)
        knots,p,cps=inner.spl2d
        (spl2d=(knots.-shift,p,cps),)
    else
        return shift==0.0 ? (sign>0 ? inner : (neg2d=(inner,),)) : missing
    end
    return sign>0 ? moved : (neg2d=(moved,),)
end

# Replace the shapes in `made` that are an operand's by that one. `tags` are
# the tags the records of the new shapes use, for old shapes too; without
# `solids` a solid stays a new one. Returns new => old.
function _occ_unchanged!(kernel,made::Dict{UInt64,_ModelOCCShape},tags,explorer,
                         operands::Vector{UInt64};solids::Bool=true)
    olds=UInt64[];seen=Set{UInt64}();stack=copy(operands)
    while !isempty(stack)
        id=pop!(stack)
        id in seen && continue
        push!(seen,id);push!(olds,id)
        append!(stack,kernel.shapes[id].children)
        append!(stack,get(kernel.shapes[id].geometry,:internal,UInt64[]))
    end
    news(d)=sort!(UInt64[id for (id,sh) in made if sh.dimension==d && !haskey(kernel.shapes,id)])
    old(d)=(id for id in olds if kernel.shapes[id].dimension==d)
    scale=maximum(id->maximum(abs,kernel.shapes[id].geometry.point),old(0);init=1.0)
    tol=1e-9*max(1.0,scale)
    same=Dict{UInt64,UInt64}();along=Dict{UInt64,NTuple{2,Float64}}()
    index=_PointIndex{UInt64}(_point_index_cell(scale))
    for id in old(0)
        _point_index_add!(index,kernel.shapes[id].geometry.point,id)
    end
    for id in news(0)
        here=UInt64[]
        _point_index_near(index,made[id].geometry.point,tol) do _,x
            x in here || push!(here,x)
        end
        length(here)==1 && (same[id]=here[1])
    end
    ends(sh)=(a=get(same,sh.children[1],sh.children[1]);b=get(same,sh.children[2],sh.children[2]);minmax(a,b))
    between=Dict{NTuple{2,UInt64},Vector{UInt64}}()
    for id in old(1)
        push!(get!(Vector{UInt64},between,minmax(kernel.shapes[id].children...)),id)
    end
    for id in news(1)
        for x in get(between,ends(made[id]),())
            shift=_occ_record_shift(kernel.shapes[x].geometry.geometry,made[id].geometry.geometry,10tol)
            shift===nothing && continue
            same[id]=x;along[id]=shift
            break
        end
    end
    # New faces trace the old edges in those edges' own parameter; an edge that
    # one of them cannot trace so stays a new one.
    edge_at=Dict{Int,UInt64}(t=>id for (id,(d,t)) in tags if d==1 && haskey(same,id))
    traces(sh)=(g=sh.geometry.geometry;g isa NamedTuple && hasproperty(g,:pcurves) ? g.pcurves : nothing)
    for id in news(2), (t,entry) in something(traces(made[id]),())
        e=get(edge_at,t,UInt64(0))
        haskey(same,e) && any(pc->_occ_trace_along(pc,along[e]...)===missing,
            (entry.fwd,get(entry,:rev,nothing))) && (delete!(same,e);delete!(along,e))
    end
    along_old(pcurves)=Dict{Int,NamedTuple}(map(collect(pcurves)) do (t,entry)
        e=get(edge_at,t,UInt64(0))
        (haskey(same,e) && along[e]!=(0.0,1.0)) || return t=>entry
        slot=_brep_pc_slot(entry)
        fwd,rev=(_occ_trace_along(pc,along[e]...) for pc in (slot.fwd,slot.rev))
        along[e][2]<0 && rev!==nothing && ((fwd,rev)=(rev,fwd))
        return t=>(fwd=fwd,rev=rev)
    end)
    uses(sh)=Tuple{UInt64,Bool}[(get(same,e,e),r⊻(get(along,e,(0.0,1.0))[2]<0)) for (e,r) in sh.geometry.uses]
    for id in news(-1)
        sh=made[id];u=uses(sh)
        made[id]=_ModelOCCShape(-1,merge(sh.geometry,(uses=u,)),UInt64[first(x) for x in u])
    end
    shape(id)=get(()->kernel.shapes[id],made,id)
    listed(sh)=UInt64[get(same,x,x) for x in get(sh.geometry,:internal,())]
    inner(sh)=sort!(listed(sh))
    rim(sh)=sort!(UInt64[e for w in sh.children for (e,_) in shape(w).geometry.uses])
    around=Dict{Vector{UInt64},Vector{UInt64}}()
    for id in old(2)
        push!(get!(Vector{UInt64},around,rim(kernel.shapes[id])),id)
    end
    turned=Dict{UInt64,Bool}()      # the old face points the other way
    for id in news(2)
        sh=made[id];g=sh.geometry.geometry
        traces(sh)===nothing || (g=merge(g,(pcurves=along_old(g.pcurves),)))
        sh=made[id]=_ModelOCCShape(2,merge(sh.geometry,(geometry=g,),
            haskey(sh.geometry,:internal) ? (internal=listed(sh),) : (;)),sh.children)
        x=findfirst(get(around,rim(sh),UInt64[])) do x
            o=kernel.shapes[x]
            get(o.geometry,:kind,nothing)===get(sh.geometry,:kind,nothing) && inner(o)==inner(sh)
        end
        x===nothing && continue
        x=around[rim(sh)][x];same[id]=x
        turned[id]=_occ_faces_opposed(shape,sh,kernel.shapes[x])
    end
    for id in news(-2)
        sh=made[id]
        u=Tuple{UInt64,Bool}[(get(same,f,f),r⊻get(turned,f,false)) for (f,r) in sh.geometry.uses]
        made[id]=_ModelOCCShape(-2,merge(sh.geometry,(uses=u,)),UInt64[first(x) for x in u])
    end
    for id in news(1)
        haskey(same,id) && continue
        sh=made[id]
        made[id]=_ModelOCCShape(1,sh.geometry,UInt64[get(same,x,x) for x in sh.children])
    end
    walls(sh)=(sort!(UInt64[f for s in sh.children for (f,_) in shape(s).geometry.uses]),inner(sh))
    within=Dict{NTuple{2,Vector{UInt64}},UInt64}()
    for id in old(3)
        get!(within,walls(kernel.shapes[id]),id)
    end
    for id in news(3)
        sh=made[id]
        haskey(sh.geometry,:internal) &&
            (sh=made[id]=_ModelOCCShape(3,merge(sh.geometry,(internal=listed(sh),)),sh.children))
        x=solids ? get(within,walls(sh),nothing) : nothing
        x===nothing || (same[id]=x)
    end
    for (id,order) in collect(explorer)
        id in seen || (explorer[id]=UInt64[get(same,x,x) for x in order])
    end
    # the records name an old edge or vertex by the tag of the new one it is
    for (id,x) in same
        delete!(made,id)
        haskey(tags,id) && (tags[x]=tags[id])
    end
    return same
end

# Whether two shapes of one face have opposite senses, to which the uses in
# shells refer (`_occ_point_outward!`).
function _occ_faces_opposed(shape,new,old)
    g,h=new.geometry.geometry,old.geometry.geometry
    get(g,:occ,nothing)===:plane && hasproperty(g,:axis) && hasproperty(h,:axis) &&
        return _dot3(g.axis,h.axis)<0
    side(s,q)=_brep_surface_normal(merge(s,(reversed=false,)),_brep_surface_uv(s,q)...)
    for w in new.children, (e,_) in shape(w).geometry.uses
        edge=shape(e).geometry.geometry
        hasproperty(edge,:t0) || continue
        q=_occ_record_point(edge,(edge.t0+edge.t1)/2)
        q===nothing && continue
        d=_dot3(side(g,q),side(h,q))
        d==0 || return d<0
    end
    return false
end

# A face whose edges alone were cut (BOPAlgo_Builder's draft face) keeps the
# order of its wires, each edge's pieces by parameter in its place. Gmsh lists a
# wire from its first stored edge on, one used backwards from its last
# (ShapeExtend_WireData). The wires of the other new faces run from the first
# edge the explorer meets.
function _occ_wire_orders!(kernel,made::Dict{UInt64,_ModelOCCShape},explorer,operands::Vector{UInt64})
    olds=UInt64[];seen=Set{UInt64}();stack=copy(operands)
    while !isempty(stack)
        id=pop!(stack)
        id in seen && continue
        push!(seen,id);push!(olds,id);append!(stack,kernel.shapes[id].children)
    end
    shape(id)=get(()->kernel.shapes[id],made,id)
    beside=Dict{UInt64,Vector{UInt64}}()          # old edge -> the old faces it bounds
    for f in olds
        kernel.shapes[f].dimension==2 || continue
        for w in kernel.shapes[f].children, (e,_) in kernel.shapes[w].geometry.uses
            f in get!(Vector{UInt64},beside,e) || push!(beside[e],f)
        end
    end
    # the old edges a new one is a part of, with its place on each
    rims=sort!(collect(keys(beside)))
    boxes=[_occ_record_box(kernel.shapes[o].geometry.geometry) for o in rims]
    boxed=findall(!isnothing,boxes);unboxed=findall(isnothing,boxes)
    size=maximum(b->max(maximum(abs,b[1]),maximum(abs,b[2])),boxes[boxed];init=1.0)
    near=_BoxIndex(NTuple{2,NTuple{3,Float64}}[boxes[i] for i in boxed],1e-7*max(1.0,size))
    origins=Dict{UInt64,Vector{Tuple{UInt64,Float64}}}()
    function parts(e)
        get!(origins,e) do
            haskey(beside,e) && return [(e,0.0)]
            g=shape(e).geometry.geometry
            found=Tuple{UInt64,Float64}[]
            hasproperty(g,:t0) || return found
            q=_occ_record_point(g,(g.t0+g.t1)/2)
            q===nothing && return found
            for i in Iterators.flatten(((boxed[k] for k in _box_index_at(near,q)),unboxed))
                o=rims[i];h=kernel.shapes[o].geometry.geometry
                get(h,:occ,nothing)===get(g,:occ,nothing) || continue
                t=_occ_record_place(h,q)
                t===nothing || push!(found,(o,t))
            end
            return found
        end
    end
    for (f,sh) in collect(made)
        (sh.dimension==2 && !haskey(kernel.shapes,f)) || continue
        wires=[UInt64[e for (e,_) in shape(w).geometry.uses] for w in sh.children]
        edges=unique!(reduce(vcat,wires;init=UInt64[]))
        source=nothing
        if !isempty(edges) && !any(x->shape(x).dimension==1,get(sh.geometry,:internal,()))
            for (o,_) in parts(edges[1]), f0 in beside[o]
                rim=Set(e for w in kernel.shapes[f0].children for (e,_) in kernel.shapes[w].geometry.uses)
                all(e->any(p->p[1] in rim,parts(e)),edges) &&
                    issubset(rim,Set(p[1] for e in edges for p in parts(e))) && (source=f0;break)
            end
        end
        if source!==nothing
            order=UInt64[];last_first=Set{UInt64}()
            for w in kernel.shapes[source].children
                rim=unique!(UInt64[e for (e,_) in kernel.shapes[w].geometry.uses])
                stored=UInt64[e for e in get(kernel.explorer,source,rim) if e in rim]
                pieces=[UInt64[e for (_,e) in sort!([(p[2],e) for e in edges for p in parts(e) if p[1]==o])]
                        for o in stored]
                append!(order,reduce(vcat,pieces;init=UInt64[]))
                get(kernel.shapes[w].geometry,:backwards,false) && !isempty(pieces) &&
                    push!(last_first,pieces[end][end])
            end
            explorer[f]=unique!(order)
        end
        source===nothing && _occ_plain_wires!(shape,explorer,f,wires,parts,beside,kernel)
        first_met=get(explorer,f,edges)
        for (w,rim) in zip(sh.children,wires)
            haskey(kernel.shapes,w) && continue
            start=source===nothing ? nothing : findfirst(in(last_first),rim)
            start===nothing && (start=something(findfirst(==(something(
                findfirst(in(rim),first_met),1) |> i->get(first_met,i,rim[1])),rim),1))
            geometry=merge(made[w].geometry,(uses=circshift(made[w].geometry.uses,1-start),))
            source===nothing || isempty(last_first) || !(rim[start] in last_first) ||
                (geometry=merge(geometry,(backwards=true,)))
            made[w]=_ModelOCCShape(-1,geometry,UInt64[e for (e,_) in geometry.uses])
        end
    end
    return nothing
end

# In a face the builder made anew, a wire of the source's own edges that meets
# no other edge is a plain loop to its splitter, which keeps the edges as it
# collects them: level by level from the first one's vertex.
function _occ_plain_wires!(shape,explorer,f,wires,parts,beside,kernel)
    at(e)=get(()->shape(e).children,kernel.explorer,e)
    meeting=Dict{UInt64,Int}()
    for e in unique!(vcat(reduce(vcat,wires;init=UInt64[]),get(shape(f).geometry,:internal,UInt64[])))
        shape(e).dimension==1 && foreach(v->meeting[v]=get(meeting,v,0)+1,unique(at(e)))
    end
    met=get(explorer,f,UInt64[]);out=UInt64[];changed=false
    # an old face that has all edges of the wire
    source(w)=for (o,_) in parts(w[1]), f0 in beside[o]
        all(e->any(p->f0 in beside[p[1]],parts(e)),w) && return f0
    end
    for w in wires
        f0=length(w)>1 && all(e->all(v->meeting[v]==2,at(e)),w) ? source(w) : nothing
        if f0===nothing
            append!(out,(e for e in met if e in w))
            continue
        end
        stored=get(kernel.explorer,f0) do
            UInt64[e for x in kernel.shapes[f0].children for (e,_) in kernel.shapes[x].geometry.uses]
        end
        own=unique(w)
        listed=UInt64[e for o in stored
                      for (_,e) in sort!([(p[2],e) for e in own for p in parts(e) if p[1]==o])]
        level=UInt64[at(listed[1])[1]];seen=Set(level);taken=Set{UInt64}()
        while !isempty(level)
            following=UInt64[]
            for v in level, e in listed
                (e in taken || !(v in at(e))) && continue
                push!(taken,e);push!(out,e)
                for x in at(e)
                    x in seen || (push!(seen,x);push!(following,x))
                end
            end
            level=following
        end
        changed=true
    end
    changed && (explorer[f]=unique!(vcat(out,met)))
    return nothing
end

# Parameter of `q` on the record `g` if it lies on the edge, else `nothing`.
function _occ_record_place(g,q)
    kind=get(g,:occ,nothing);tol=1e-8*max(1.0,maximum(abs,q))
    t=if kind===:line
        _dot3(_arc_sub(q,g.origin),g.dir)
    elseif kind===:circle
        d=_arc_sub(q,g.center);atan(_dot3(d,g.Y),_dot3(d,g.X))
    elseif kind===:ellipse
        d=_arc_sub(q,g.center);atan(_dot3(d,g.Y)/g.ry,_dot3(d,g.X)/g.rx)
    elseif kind===:copied_curve
        found=_model_occ_curve_project(g.curve,q,Float64(g.t0),Float64(g.t1))
        found===nothing ? NaN : found[1]
    else
        NaN
    end
    kind in (:circle,:ellipse) && (t=(m=(g.t0+g.t1)/2;m+mod(t-m+π,_OCC_TWO_PI)-π))
    g.t0-1e-9<=t<=g.t1+1e-9 || return nothing
    return _b3dist(_occ_record_point(g,t),q)<=tol ? Float64(t) : nothing
end

# The end of every Boolean: `staged` are the shapes the engine made, `tags` the
# tags their records use, `tops` the shapes of the result and `images` what
# each operand of `in_dt` turned into, both by the engine's ids. `places` are the
# operands in the order of the lists, the first `nobj` of them the objects.
#
# `stays` are the operands that are neither changed nor used up. An operand in
# `itself` counts as replaced although its shape is the same: OpenCASCADE lists as
# the image of an edge that touches another shape, or of a face that coincides
# with another one, the shape itself, and Gmsh then releases the tags below it
# that nothing bound holds.
function _occ_finish_boolean!(m::GeoModel,staged,tags,explorer,tops::Vector{UInt64},
                              images::Vector{Vector{UInt64}},in_dt,places::Vector{Int},nobj::Int,
                              requested::Int,removes::NTuple{2,Bool},caller;stays=(),itself=(),
                              fused::Bool=false,merged::Bool=false,preserve::Bool=true,
                              msg_out=nothing)
    kernel=m.occ_kernel
    made=Dict{UInt64,_ModelOCCShape}(id=>sh for (id,sh) in staged if !haskey(kernel.shapes,id))
    orders=Dict{UInt64,Vector{UInt64}}(id=>o for (id,o) in explorer if haskey(made,id))
    operands=UInt64[kernel.bindings[e] for e in in_dt]
    same=_occ_unchanged!(kernel,made,tags,orders,operands;solids=!fused)
    _occ_wire_orders!(kernel,made,orders,operands)
    old(id)=get(same,id,id)
    images=[unique!(UInt64[old(x) for x in image]) for image in images]
    tops=unique!(UInt64[old(x) for x in tops])
    itself=Set{Int}(itself)
    gone=[isempty(image) && !(i in stays) for (i,image) in enumerate(images)]
    if fused && any(e->e[1]==3,in_dt)
        # A union builds its solids anew, whatever they are made of, and lists
        # none as the image of an operand. One that nothing touches stays, and is
        # replaced by itself if the union joined any faces or edges.
        apart=[images[i]==[operands[i]] for i in eachindex(images)]
        all(apart) || for i in eachindex(images)
            apart[i] ? merged && push!(itself,i) : (empty!(images[i]);gone[i]=true)
        end
    end
    for (i,image) in enumerate(images)
        image==[operands[i]] && !(i in itself) && empty!(image)
    end
    return _occ_bind_result!(m,(shapes=made,explorer=orders,shape_tags=tags),tops,images[places],
        gone[places],in_dt[places],nobj,requested,removes,caller;preserve,msg_out)
end
