# Where two free traces on a chart meet: two splines, or a spline and another curve that
# has no level function. A stretch that both run along counts by its two ends.

# A piece of a trace: its parameters, its ends, a box around it and how far its tangents
# turn from the straight line between the ends (π where that is not known).
struct _BrepTraceCell
    a::Float64
    b::Float64
    p::NTuple{2,Float64}
    q::NTuple{2,Float64}
    lo::NTuple{2,Float64}
    hi::NTuple{2,Float64}
    turn::Float64
end

function _brep_trace_cell(pc,a,b)
    p=_brep_pc_eval(pc,a);q=_brep_pc_eval(pc,b)
    lo=min.(p,q);hi=max.(p,q);chord=q.-p;len=hypot(chord...);bulge=0.0;turn=len>0 ? 0.0 : Float64(π)
    for k in 0:4
        x,d,_=_occ_pcurve_d2(pc,a+(b-a)*k/4)
        lo=min.(lo,x);hi=max.(hi,x)
        off=x.-p.-chord.*(k/4);bulge=max(bulge,hypot(off...))
        turn==π || (turn=max(turn,abs(atan(chord[1]*d[2]-chord[2]*d[1],chord[1]*d[1]+chord[2]*d[2]))))
    end
    # the samples between which the piece could bulge or turn a little further
    return _BrepTraceCell(a,b,p,q,lo.-bulge/2,hi.+bulge/2,min(1.5turn,Float64(π)))
end

# The pieces of a trace, the box around them, and groups of them with theirs.
const _BrepTraceBox=NTuple{2,NTuple{2,Float64}}
struct _BrepTraceCells
    cells::Vector{_BrepTraceCell}
    box::_BrepTraceBox
    groups::Vector{Tuple{UnitRange{Int},_BrepTraceBox}}
end
function _BrepTraceCells(cells)
    box(cs)=(reduce((x,y)->min.(x,y),(c.lo for c in cs)),reduce((x,y)->max.(x,y),(c.hi for c in cs)))
    groups=[(r=k:min(k+15,length(cells));(r,box(view(cells,r)))) for k in 1:16:length(cells)]
    return _BrepTraceCells(cells,box(cells),groups)
end

# The pieces of a trace between its nodes `ts`. Those of a spline are its nearly straight
# pieces, kept while the operation runs: the same trace meets many others.
function _brep_trace_cells(pc,ts)::_BrepTraceCells
    lo,hi=ts[1],ts[end];layouts=_BREP_SPL_SPAN_LAYOUTS[]
    if hasproperty(pc,:spl2d)
        knots,deg,cps=pc.spl2d
        spans=deg isa Integer && 0<=deg<=7 && length(cps)>deg ? _brep_spl_span_layout(knots,Int(deg),cps,lo,hi) : nothing
        if spans!==nothing
            made()=_BrepTraceCells(_BrepTraceCell[_brep_trace_cell(pc,q.a,q.b) for q in spans.pieces if q.a<q.b])
            layouts===nothing && return made()
            return lock(layouts.lock) do
                kept=get!(()->Tuple{Vector{Float64},Float64,Float64,_BrepTraceCells}[],layouts.feet,cps)
                k=findfirst(x->x[1]===knots && x[2]==lo && x[3]==hi,kept)
                k===nothing || return kept[k][4]
                push!(kept,(knots,lo,hi,made()));kept[end][4]
            end
        end
    end
    return _BrepTraceCells(_BrepTraceCell[_brep_trace_cell(pc,ts[k],ts[k+1]) for k in 1:length(ts)-1])
end

_brep_cells_apart(c,d,shift,near)=c.lo[1]+shift[1]>d.hi[1]+near || c.hi[1]+shift[1]<d.lo[1]-near ||
    c.lo[2]+shift[2]>d.hi[2]+near || c.hi[2]+shift[2]<d.lo[2]-near

# Whether no tangent of one piece is parallel to one of the other: they cross once at most.
function _brep_cells_cross_once(c,d)
    x=c.q.-c.p;y=d.q.-d.p
    between=abs(atan(x[1]*y[2]-x[2]*y[1],x[1]*y[1]+x[2]*y[2]))
    return min(between,π-between)>c.turn+d.turn
end

# The parameters of the first trace, moved by `shift`, and the second where they cross
# (`touch=false`) or run parallel at the shortest distance (`touch=true`), by Newton's
# method from the middle of two pieces; no more than one piece beyond them.
function _brep_traces_meet(first,second,c,d,shift,touch)
    s=(c.a+c.b)/2;t=(d.a+d.b)/2;ds=c.b-c.a;dt=d.b-d.a;last=Inf
    for _ in 1:30
        a,a1,a2=_occ_pcurve_d2(first,clamp(s,c.a-ds,c.b+ds));b,b1,b2=_occ_pcurve_d2(second,clamp(t,d.a-dt,d.b+dt))
        r=b.-a.-shift
        if touch
            # a'×b' = 0 and (b-a)·a' = 0
            f=a1[1]*b1[2]-a1[2]*b1[1];g=r[1]*a1[1]+r[2]*a1[2]
            fs=a2[1]*b1[2]-a2[2]*b1[1];ft=a1[1]*b2[2]-a1[2]*b2[1]
            gs=r[1]*a2[1]+r[2]*a2[2]-a1[1]^2-a1[2]^2;gt=b1[1]*a1[1]+b1[2]*a1[2]
        else
            f,g=r;fs,gs=-1 .*a1;ft,gt=b1
        end
        det=fs*gt-ft*gs
        det==0 && return nothing
        u=(-f*gt+g*ft)/det;v=(-g*fs+f*gs)/det
        s+=clamp(u,-ds,ds);t+=clamp(v,-dt,dt)
        (c.a-ds<=s<=c.b+ds && d.a-dt<=t<=d.b+dt) || return nothing
        # at the end rounding moves the point to and fro
        moved=max(abs(u)/ds,abs(v)/dt)
        moved<=1e-15 || moved<1e-6 && moved>=last/2 && return s,t
        last=moved
    end
    return last<1e-2 ? (s,t) : nothing     # slowly, where they also have one curvature
end

# The parameters of `edge` in the piece `d` where the piece `c` of `sec`, moved by
# `shift`, meets it.
function _brep_cell_hits!(hits,sec,edge,c,d,shift,near,clear,depth=0)
    _brep_cells_apart(c,d,shift,near) && return hits
    clear(d.a,d.b) && return hits
    once=_brep_cells_cross_once(c,d);small=max(hypot((c.q.-c.p)...),hypot((d.q.-d.p)...))<=3e-5
    if once || small || depth>=24
        found=_brep_traces_meet(sec,edge,c,d,shift,!once)
        if found!==nothing
            s=clamp(found[1],c.a,c.b);t=clamp(found[2],d.a,d.b)
            # (the method can also end at a crossing beyond the pieces)
            hypot((_brep_pc_eval(sec,s).+shift.-_brep_pc_eval(edge,t))...)<=near && (push!(hits,t);return hits)
        end
        (small || depth>=24) && return hits
    end
    # halve the longer piece
    if hypot((c.q.-c.p)...)>hypot((d.q.-d.p)...)
        m=(c.a+c.b)/2
        for half in (_brep_trace_cell(sec,c.a,m),_brep_trace_cell(sec,m,c.b))
            _brep_cell_hits!(hits,sec,edge,half,d,shift,near,clear,depth+1)
        end
    else
        m=(d.a+d.b)/2
        for half in (_brep_trace_cell(edge,d.a,m),_brep_trace_cell(edge,m,d.b))
            _brep_cell_hits!(hits,sec,edge,c,half,shift,near,clear,depth+1)
        end
    end
    return hits
end

# The stretches of `edge` that run along `sec`: `off` is how far a point of it is from
# `sec`. Two splines part at a knot or an end of one of them, so between nodes of both.
# `ts` and `ss` are the nodes that can lie on the other trace.
function _brep_shared_stretches(off,sec,edge,ss,ts,trange,shift,near)
    nodes=Float64[t for t in ts if off(t)<=near]
    for s in ss
        t,gap=_brep_pc_project_res(edge,_brep_pc_eval(sec,s).+shift,trange...)
        gap<=near && push!(nodes,t)
    end
    sort!(nodes);least=1e-9*max(1.0,abs(trange[1]),abs(trange[2]));out=NTuple{2,Float64}[]
    for (a,b) in zip(nodes,Iterators.drop(nodes,1))
        b-a>least && all(x->off(a+x*(b-a))<=near,(0.5,0.23,0.81)) || continue
        !isempty(out) && a-out[end][2]<=least ? (out[end]=(out[end][1],b)) : push!(out,(a,b))
    end
    return out
end

# The parameters of `edge`, whose nodes are `ts`, where it meets `sec`, on any lift of a
# chart with the periods `pu` and `pv`.
function _brep_pc_curve_hits(sec,edge,ts,tol;pu=0.0,pv=0.0)
    slo,shi=_brep_pc_domain(sec);reach=4*_OCC_TWO_PI
    slo=max(slo,-reach);shi=min(shi,reach)
    ts=unique(Float64.(ts));ss=unique(_brep_pc_grid(sec,slo,shi))
    length(ts)>1 && length(ss)>1 || return Float64[]
    first_,second=_brep_trace_cells(sec,ss),_brep_trace_cells(edge,ts)
    C,D=first_.cells,second.cells;(clo,chi),(dlo,dhi)=first_.box,second.box
    near=10tol*max(1.0,maximum(abs,dlo),maximum(abs,dhi))
    lifts(k,period)=period>0 ? (ceil(Int,(dlo[k]-near-chi[k])/period):floor(Int,(dhi[k]+near-clo[k])/period)) : (0:0)
    breaks(pc,lo,hi)=hasproperty(pc,:spl2d) ? Set{Float64}([lo;hi;pc.spl2d[1]]) : Set{Float64}((lo,hi))
    sbreaks=breaks(sec,slo,shi);tbreaks=breaks(edge,ts[1],ts[end])
    hits=Float64[]
    for ku in lifts(1,pu), kv in lifts(2,pv)
        shift=(ku*pu,kv*pv);pairs=NTuple{2,Int}[]
        (any(clo.+shift.>dhi.+near) || any(chi.+shift.<dlo.-near)) && continue
        # most groups of pieces are far apart
        for (rc,(alo,ahi)) in first_.groups, (rd,(blo,bhi)) in second.groups
            (any(alo.+shift.>bhi.+near) || any(ahi.+shift.<blo.-near)) && continue
            for i in rc, j in rd
                _brep_cells_apart(C[i],D[j],shift,near) || push!(pairs,(i,j))
            end
        end
        isempty(pairs) && continue
        some(cells,ks)=unique!(sort!(Float64[x for k in ks for x in (cells[k].a,cells[k].b)]))
        off(t)=_brep_pc_project_res(sec,_brep_pc_eval(edge,t).-shift,slo,shi)[2]
        shared=_brep_shared_stretches(off,sec,edge,filter(in(sbreaks),some(C,first.(pairs))),
            filter(in(tbreaks),some(D,last.(pairs))),(ts[1],ts[end]),shift,near)
        for (a,b) in shared;push!(hits,a,b);end
        clear(a,b)=any(r->r[1]<=a && b<=r[2],shared)
        found=Float64[]
        for (i,j) in pairs
            _brep_cell_hits!(found,sec,edge,C[i],D[j],shift,near,clear)
        end
        # an end of one on the other
        append!(found,filter(t->off(t)<=near,[ts[1],ts[end]]))
        for s in (slo,shi)
            t,gap=_brep_pc_project_res(edge,_brep_pc_eval(sec,s).+shift,ts[1],ts[end])
            gap<=near && push!(found,t)
        end
        # one contact where the two do not part between, and the end of a stretch next to it
        before=nothing
        for t in sort!(found)
            P=_brep_pc_eval(edge,t)
            any(r->r[1]<=t<=r[2] || any(x->hypot((_brep_pc_eval(edge,x).-P)...)<=1e3near,r),shared) && continue
            before===nothing || hypot((_brep_pc_eval(edge,before).-P)...)<=1e-2 &&
                off((before+t)/2)<=near && (before=t;continue)
            push!(hits,t);before=t
        end
    end
    return unique!(sort!(hits))
end
