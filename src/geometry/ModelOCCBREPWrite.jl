# Writes the OpenCASCADE shapes of a model as an ASCII BREP file, the format that
# ModelOCCBREP.jl reads: tables of curves and surfaces, then every shape after its
# parts. Grammar: https://github.com/Open-Cascade-SAS/OCCT/wiki/brep_format
#
# Lines, conics, B-splines and the five elementary surfaces are written as they
# are. OpenCASCADE has no form for the other curves that a model can hold (the
# trace of a Boolean, an arc under a rational chart); a B-spline of degree 5
# takes their place, with the same parameter and as close as `_BREP_FIT`.

const _BREP_FIT=1e-10

_brep_text(x::Real)=@sprintf("%.17g",Float64(x))
_brep_text(p::Tuple)=join((_brep_text(x) for x in p)," ")

struct _BrepWriter{M,K}
    model::M
    kernel::K
    version::Int
    curves2::Vector{String}
    curves3::Vector{String}
    surfaces::Vector{String}
    order::Vector{UInt64}                   # every shape after its parts
    place::Dict{UInt64,Int}
    traces::Dict{UInt64,Vector{String}}     # what an edge says about its faces
    tolerance::Dict{UInt64,Float64}
    uses::Dict{UInt64,Vector{Tuple{UInt64,Bool}}}        # the edges of a wire, oriented
    holders::Dict{UInt64,Tuple{Int,Vector{UInt64}}}      # wires and shells around inner parts
end
_BrepWriter(model,version)=_BrepWriter(model,model.occ_kernel,version,String[],String[],String[],UInt64[],
    Dict{UInt64,Int}(),Dict{UInt64,Vector{String}}(),Dict{UInt64,Float64}(),
    Dict{UInt64,Vector{Tuple{UInt64,Bool}}}(),Dict{UInt64,Tuple{Int,Vector{UInt64}}}())

_brep_entry!(table,text)=(push!(table,text);length(table))

# `number multiplicity` of each distinct knot.
function _brep_knots(knots)
    out=Tuple{Float64,Int}[]
    for k in knots
        isempty(out) || out[end][1]!=k ? push!(out,(k,1)) : (out[end]=(k,out[end][2]+1))
    end
    return out
end
_brep_knot_text(knots)=join((_brep_text(k)*" $m" for (k,m) in knots)," ")

# A B-spline (`7`) in two or three dimensions, or a Bezier curve (`6`).
function _brep_spline_text(degree,knots,poles,weights=nothing;bezier=false)
    rational=weights!==nothing && any(!=(weights[1]),weights)
    distinct=_brep_knots(knots)
    body=join((_brep_text(p)*(rational ? " "*_brep_text(weights[i]) : "")
        for (i,p) in enumerate(poles)),"  ")
    bezier && return "6 $(Int(rational)) $degree $body"
    return "7 $(Int(rational)) 0 $degree $(length(poles)) $(length(distinct)) $body\n $(_brep_knot_text(distinct))"
end

# A B-spline of degree 5 with the values and slopes of `d2` at the ends of its
# spans and two values between them. A span is halved until three more points
# fit; `breaks` are parameters at which `d2` is less smooth.
function _brep_fit(d2,a::Float64,b::Float64,scale::Float64;breaks=())
    at(P,s)=let r=1-s
        r^5 .*P[1].+(5r^4*s).*P[2].+(10r^3*s^2).*P[3].+(10r^2*s^3).*P[4].+(5r*s^4).*P[5].+s^5 .*P[6]
    end
    # The Bezier points of the span from x to y.
    function points(x,y,p,q)
        zero=0 .*p[1]
        known=(p[1],p[1].+((y-x)/5).*p[2],zero,zero,q[1].-((y-x)/5).*q[2],q[1])
        m,n=(d2(x+s*(y-x))[1].-at(known,s) for s in (1/3,2/3))
        return (known[1],known[2],(243/120).*(2 .*m.-n),(243/120).*(2 .*n.-m),known[5],known[6])
    end
    knots=fill(a,6);poles=Any[]
    function span(x,y,p,q,depth)
        P=points(x,y,p,q)
        fits=all(s->maximum(abs,at(P,s).-d2(x+s*(y-x))[1])<=_BREP_FIT*scale,(1/6,1/2,5/6))
        if fits || depth>=24
            isempty(poles) && push!(poles,P[1])
            append!(poles,P[2:5]);append!(knots,fill(y,y==b ? 6 : 4))
            y==b && push!(poles,P[6])
        else
            m=(x+y)/2;r=d2(m)
            span(x,m,p,r,depth+1);span(m,y,r,q,depth+1)
        end
    end
    cuts=[a;sort!(unique!(Float64[k for k in breaks if a<k<b]));b]
    length(cuts)<5 && (cuts=sort!(unique!([cuts;[a+(b-a)*i/4 for i in 1:3]])))
    p=d2(a)
    for (x,y) in zip(cuts,cuts[2:end])
        q=d2(y);span(x,y,p,q,0);p=q
    end
    return 5,knots,identity.(poles)
end

_brep_unit(d)=abs(sqrt(sum(abs2,d))-1)<=1e-12
_brep_right(n,X,Y)=_dot3(_occ_cross(X,Y),n)>0

# The 3-D curve of an edge, over its own parameter: a line, a conic with a
# right-handed frame, or a B-spline.
function _model_occ_export_curve(g,d2)
    if g.occ===:line && _brep_unit(g.dir)
        return (kind=:line,origin=g.origin,dir=g.dir)
    elseif g.occ===:circle || (g.occ===:ellipse && g.rx>=g.ry)
        # OpenCASCADE takes the second direction from the normal and the first.
        n=_brep_right(g.n,g.X,g.Y) ? g.n : .-g.n
        radii=g.occ===:circle ? (g.r,g.r) : (g.rx,g.ry)
        return (kind=g.occ,center=g.center,n=n,X=g.X,Y=g.Y,radii=radii)
    elseif g.occ===:copied_curve && g.curve isa _ModelOCCNURBSCurve
        c=g.curve.curve
        return (kind=:spline,degree=c.degree,knots=c.knots,poles=c.controls,weights=c.weights,
            bezier=g.curve.family===:bezier && _brep_single(c.knots,c.degree))
    elseif g.occ===:surface_iso && !_model_nurbs_reparametrized(g.face)
        rim=_brep_rim(g)
        rim===nothing || return rim
    end
    scale=max(1e-3,maximum(abs,d2(g.t0)[1].-d2((g.t0+g.t1)/2)[1]),maximum(abs,d2(g.t0)[1].-d2(g.t1)[1]))
    trace=g.occ===:copied_curve && g.curve isa _ModelOCCSectionCurve ? g.curve.pc : nothing
    degree,knots,poles=_brep_fit(d2,g.t0,g.t1,scale;
        breaks=trace!==nothing && hasproperty(trace,:spl2d) ? trace.spl2d[1] : ())
    return (kind=:spline,degree=degree,knots=knots,poles=poles,weights=ones(length(poles)),bezier=false)
end
# A Bezier curve has one span, from 0 to 1.
_brep_single(knots,degree)=length(knots)==2degree+2 && knots[1]==0 && knots[end]==1

# The rim of a B-spline face has the outer row of its poles.
function _brep_rim(g)
    s=g.face.patch.surface;along=g.axis==1
    degree,knots=along ? (s.degree_v,s.knots_v) : (s.degree_u,s.knots_u)
    row=if g.fixed==knots[1]==knots[degree+1]
        1
    elseif g.fixed==knots[end]==knots[end-degree]
        size(s.controls,along ? 2 : 1)
    else
        return nothing
    end
    pick(table)=along ? table[:,row] : table[row,:]
    return (kind=:spline,degree=along ? s.degree_u : s.degree_v,knots=along ? s.knots_u : s.knots_v,
        poles=pick(s.controls),weights=pick(s.weights),
        bezier=g.face.patch.family===:bezier && _brep_single(along ? s.knots_u : s.knots_v,along ? s.degree_u : s.degree_v))
end

function _brep_curve_text(g,d2)
    c=_model_occ_export_curve(g,d2)
    c.kind===:line && return "1 $(_brep_text(c.origin)) $(_brep_text(c.dir))"
    c.kind===:spline && return _brep_spline_text(c.degree,c.knots,c.poles,c.weights;c.bezier)
    frame="$(_brep_text(c.center)) $(_brep_text(c.n)) $(_brep_text(c.X)) $(_brep_text(c.Y))"
    return c.kind===:circle ? "2 $frame $(_brep_text(c.radii[1]))" : "3 $frame $(_brep_text(c.radii))"
end

# A curve in the parameters of a surface, after the map of `chart`.
function _brep_pcurve_text(pc,chart,t0,t1)
    if chart===nothing
        sign,base=hasproperty(pc,:neg2d) ? (-1.0,pc.neg2d[1]) : (1.0,pc)
        if hasproperty(base,:lin2d)
            o,d=base.lin2d
            _brep_unit(d) && return "1 $(_brep_text(o)) $(_brep_text(sign.*d))"
        elseif hasproperty(base,:circ2d) || (hasproperty(base,:ellips2d) && base.ellips2d[3]>=base.ellips2d[4])
            o,x=hasproperty(base,:circ2d) ? base.circ2d : base.ellips2d
            frame="$(_brep_text(o)) $(_brep_text(x)) $(_brep_text((-sign*x[2],sign*x[1])))"
            hasproperty(base,:circ2d) && return "2 $frame $(_brep_text(base.circ2d[3]))"
            return "3 $frame $(_brep_text(base.ellips2d[3])) $(_brep_text(base.ellips2d[4]))"
        elseif hasproperty(pc,:spl2d)
            knots,degree,poles=pc.spl2d
            return _brep_spline_text(degree,knots,poles)
        end
    end
    d2=chart===nothing ? t->_occ_pcurve_d2(pc,t) : t->_brep_chart_d2(chart,_occ_pcurve_d2(pc,t)...)
    a=d2(t0);b=d2(t1);m=d2((t0+t1)/2)
    if all(p->maximum(abs,p[3])<=1e-14*max(1.0,maximum(abs,p[2])),(a,b,m)) &&
            maximum(abs,(a[1].+b[1])./2 .-m[1])<=1e-13*max(1.0,maximum(abs,m[1]))
        return _brep_spline_text(1,[t0,t0,t1,t1],[a[1],b[1]])
    end
    return _brep_spline_text(_brep_fit(d2,t0,t1,1.0)...)
end

# A swept B-spline face has the angle of its conic as a parameter, its B-spline
# has the rational one: `chart` holds the maps from the first to the second.
function _brep_chart_d2(chart,p,d,dd)
    u,du,ddu=chart.u===nothing ? (p[1],1.0,0.0) : _occ_conic_reparam(chart.u,p[1])
    v,dv,ddv=chart.v===nothing ? (p[2],1.0,0.0) : _occ_conic_reparam(chart.v,p[2])
    return (u,v),(du*d[1],dv*d[2]),(ddu*d[1]^2+du*dd[1],ddv*d[2]^2+dv*dd[2])
end
_brep_chart(g)=_model_nurbs_surface(g) && _model_nurbs_reparametrized(g) &&
    !(g.reparam.u===nothing && g.reparam.v===nothing) ? g.reparam : nothing

function _brep_surface_text(g)
    if _model_nurbs_surface(g)
        s=g.patch.surface
        rational=any(!=(s.weights[1]),s.weights)
        U=_brep_knots(s.knots_u);V=_brep_knots(s.knots_v)
        nu,nv=size(s.controls)
        head="9 $(Int(rational)) $(Int(rational)) 0 0 $(s.degree_u) $(s.degree_v) $nu $nv $(length(U)) $(length(V))"
        rows=(join((_brep_text(s.controls[i,j])*(rational ? " "*_brep_text(s.weights[i,j]) : "")
            for j in 1:nv),"  ") for i in 1:nu)
        g.patch.family===:bezier && _brep_single(s.knots_u,s.degree_u) && _brep_single(s.knots_v,s.degree_v) &&
            return "8 $(Int(rational)) $(Int(rational)) $(s.degree_u) $(s.degree_v) $(join(rows,"\n"))"
        return "$head $(join(rows,"\n"))\n$(join((_brep_text(k)*" $m" for (k,m) in U),"\n"))\n" *
            join((_brep_text(k)*" $m" for (k,m) in V),"\n")
    end
    frame="$(_brep_text(g.center)) $(_brep_text(g.axis)) $(_brep_text(g.X)) $(_brep_text(g.Y))"
    g.occ===:plane && return "1 $frame"
    g.occ===:cylinder && return "2 $frame $(_brep_text(g.radius))"
    g.occ===:sphere && return "4 $frame $(_brep_text(g.radius))"
    g.occ===:torus && return "5 $frame $(_brep_text(g.r1)) $(_brep_text(g.r2))"
    g.occ===:cone && return "3 $frame $(_brep_text(g.r1)) $(_brep_text(atan(g.r2-g.r1,g.height)))"
    throw(ArgumentError("BREP export: surface kind $(g.occ) has no BREP record"))
end

# The parts of a shape as the file has them, with the sign of each. OpenCASCADE
# puts a curve inside a face into a wire, and a face inside a solid into a shell.
function _brep_parts!(w::_BrepWriter,id)
    haskey(w.holders,id) && return [part=>"i" for part in w.holders[id][2]]
    shape=w.kernel.shapes[id];d=shape.dimension
    d==0 && return Pair{UInt64,String}[]
    d==1 && return [[shape.children[1]=>"+",shape.children[end]=>"-"];
        [part=>"i" for part in get(shape.geometry,:internal,())]]
    d==-1 && return [edge=>(reversed ? "-" : "+") for (edge,reversed) in w.uses[id]]
    d==-2 && return [face=>(reversed ? "-" : "+") for (face,reversed) in shape.geometry.uses]
    parts=Pair{UInt64,String}[child=>"+" for child in shape.children]
    held=UInt64[]
    for part in get(shape.geometry,:internal,())
        w.kernel.shapes[part].dimension==d-1 && push!(held,part)
    end
    if !isempty(held)
        holder=typemax(UInt64)-id
        w.holders[holder]=(d==2 ? -1 : -2,held)
        push!(parts,holder=>"+")
    end
    append!(parts,[part=>"i" for part in get(shape.geometry,:internal,()) if !(part in held)])
    return parts
end

# Numbers the parts of `id` before it, and remembers what each edge has on the
# faces around it.
function _brep_collect!(w::_BrepWriter,id)
    haskey(w.place,id) && return nothing
    shape=get(w.kernel.shapes,id,nothing)
    shape!==nothing && shape.dimension==2 && _brep_face_traces!(w,id,shape)
    foreach(part->_brep_collect!(w,first(part)),_brep_parts!(w,id))
    push!(w.order,id);w.place[id]=length(w.order)
    return nothing
end

function _brep_trace(w,g,edge)
    tag=last(w.kernel.shape_tags[edge])
    entry=get(g.pcurves,tag,nothing)
    entry===nothing && throw(ArgumentError("BREP export: Curve[$tag] has no trace on one of its Surfaces"))
    return entry
end

# The wires of a face, each with a flag that says whether the two traces of a
# seam change places. In the parameters of the face the outer wire has to run
# counterclockwise and a hole clockwise, whatever way the model stores them. The
# edges of a wire need not be stored in the order in which they meet.
function _brep_orient_wires!(w,g,wires)
    traced=map(wires) do wire
        uses=w.kernel.shapes[wire].geometry.uses
        path(swap)=begin
            starts=NTuple{2,Float64}[];ends=NTuple{2,Float64}[];area=0.0
            for (edge,reversed) in uses
                e=w.kernel.shapes[edge].geometry.geometry;entry=_brep_trace(w,g,edge)
                pc=entry.rev===nothing || reversed==swap ? entry.fwd : entry.rev
                own=[_occ_pcurve_d0(pc,e.t0+(e.t1-e.t0)*i/32) for i in 0:32]
                reversed && reverse!(own)
                push!(starts,own[1]);push!(ends,own[end])
                area+=sum(i->own[i][1]*own[i+1][2]-own[i+1][1]*own[i][2],1:32)
            end
            return area,sum(p->minimum(q->maximum(abs,p.-q),ends),starts)
        end
        (area,gap),(other,othergap)=path(false),path(true)
        swap=othergap<gap
        (;wire,uses,swap,area=swap ? other : area)
    end
    outer=isempty(traced) ? 0 : argmax([abs(t.area) for t in traced])
    return map(enumerate(traced)) do (i,t)
        turn=(t.area<0)==(i==outer)
        w.uses[t.wire]=turn ? [(edge,!reversed) for (edge,reversed) in reverse(t.uses)] : t.uses
        (t.wire,t.swap!=turn)
    end
end

function _brep_face_traces!(w,id,shape)
    g=shape.geometry.geometry
    surface=_brep_entry!(w.surfaces,_brep_surface_text(g))
    w.traces[id]=[string(surface)]
    wires=_brep_orient_wires!(w,g,shape.children)
    g.occ===:plane && !_model_nurbs_surface(g) && return nothing   # found from the curve
    chart=_brep_chart(g)
    seen=Set{UInt64}()
    # The face has no trace of a curve inside it.
    inner=Dict(edge=>(fwd=_trim_project_pcurve(w.model,w.kernel,g,edge,"BREP export"),rev=nothing)
        for edge in get(shape.geometry,:internal,()) if w.kernel.shapes[edge].dimension==1)
    edges=[[(edge,swap) for (wire,swap) in wires for (edge,_) in w.uses[wire]];[(edge,false) for edge in keys(inner)]]
    for (edge,swap) in edges
        edge in seen && continue
        push!(seen,edge)
        e=w.kernel.shapes[edge].geometry.geometry
        entry=haskey(inner,edge) ? inner[edge] : _brep_trace(w,g,edge)
        both=entry.rev===nothing ? (entry.fwd,) : swap ? (entry.rev,entry.fwd) : (entry.fwd,entry.rev)
        numbers=[_brep_entry!(w.curves2,_brep_pcurve_text(pc,chart,e.t0,e.t1)) for pc in both]
        line=length(both)==1 ? "2  $(numbers[1]) $surface 0" : "3  $(numbers[1]) $(numbers[2])CN $surface 0"
        line*=" $(_brep_text(e.t0)) $(_brep_text(e.t1))"
        # Format 2 adds the ends on the surface, of a seam those of the second trace.
        w.version==2 && (line*="\n"*join((_brep_text(chart===nothing ? _occ_pcurve_d0(both[end],t) :
            _brep_chart_d2(chart,_occ_pcurve_d2(both[end],t)...)[1]) for t in (e.t0,e.t1))," "))
        push!(get!(()->String[],w.traces,edge),line)
        # The farthest that the curve on this face is from the edge.
        e.occ===:degenerate && continue
        d2=_brep_edge_d2(w.kernel,edge)
        for i in 0:16,pc in both
            t=e.t0+(e.t1-e.t0)*i/16
            distance=sqrt(sum(abs2,_occ_surface_point(g,_occ_pcurve_d0(pc,t)...).-d2(t)[1]))
            w.tolerance[edge]=max(get(w.tolerance,edge,1e-7),1.1distance)
        end
    end
    return nothing
end

# The evaluator of an edge. The rim of a B-spline face is a curve of constant
# parameter on that face.
function _brep_edge_d2(kernel,id)
    g=kernel.shapes[id].geometry.geometry
    if g.occ===:surface_iso
        at=g.axis==1 ? (t->(t,g.fixed)) : (t->(g.fixed,t))
        return t->let (p,su,sv,suu,svv,_)=_occ_surface_d2(g.face,at(t)...)
            g.axis==1 ? (p,su,suu) : (p,sv,svv)
        end
    end
    return t->_occ_brep_edge_d2(g,t)
end

function _brep_shape(io,w::_BrepWriter,id)
    kernel=w.kernel
    # A part is called by its place from the end; the compound comes last.
    parts=join(("$sign$(length(w.order)-w.place[part]+2) 0 " for (part,sign) in _brep_parts!(w,id)))*"*"
    if haskey(w.holders,id)
        println(io,w.holders[id][1]==-1 ? "Wi" : "Sh","\n\n0101000\n",parts)
        return nothing
    end
    shape=kernel.shapes[id];d=shape.dimension
    if d==0
        print(io,"Ve\n",_brep_text(get(w.tolerance,id,1e-7)),"\n",_brep_text(shape.geometry.point),
            "\n0 0\n\n0101101\n")
    elseif d==1
        g=shape.geometry.geometry;degenerate=g.occ===:degenerate
        print(io,"Ed\n ",_brep_text(get(w.tolerance,id,1e-7))," 1 1 $(Int(degenerate))\n")
        degenerate || println(io,"1  ",_brep_entry!(w.curves3,_brep_curve_text(g,_brep_edge_d2(kernel,id))),
            " 0 ",_brep_text(g.t0)," ",_brep_text(g.t1))
        foreach(line->println(io,line),get(w.traces,id,String[]))
        print(io,"0\n\n0101000\n")
    elseif d==-1
        print(io,"Wi\n\n0101$(Int(_brep_wire_closed(kernel,w.uses[id])))00\n")
    elseif d==2
        print(io,"Fa\n$(Int(isempty(shape.children)))  1e-07 ",only(w.traces[id])," 0\n\n0111000\n")
    elseif d==-2
        print(io,"Sh\n\n0101$(Int(_brep_shell_closed(kernel,shape.geometry.uses)))00\n")
    else
        print(io,"So\n\n0100000\n")
    end
    println(io,parts)
    return nothing
end

function _brep_wire_closed(kernel,uses)
    degree=Dict{UInt64,Int}()
    for (edge,_) in uses,vertex in (kernel.shapes[edge].children[1],kernel.shapes[edge].children[end])
        degree[vertex]=get(degree,vertex,0)+1
    end
    return all(iseven,values(degree))
end
function _brep_shell_closed(kernel,uses)
    count=Dict{UInt64,Int}()
    for (face,_) in uses,wire in kernel.shapes[face].children,(edge,_) in kernel.shapes[wire].geometry.uses
        kernel.shapes[edge].geometry.geometry.occ===:degenerate && continue
        count[edge]=get(count,edge,0)+1
    end
    return all(iseven,values(count))
end

# A vertex is as loose as the edges that end there, and at least as far from
# its place as their ends are.
function _brep_vertex_tolerances!(w)
    for id in w.order
        shape=get(w.kernel.shapes,id,nothing)
        shape!==nothing && shape.dimension==1 || continue
        g=shape.geometry.geometry
        g.occ===:degenerate && continue
        d2=_brep_edge_d2(w.kernel,id)
        for (vertex,t) in ((shape.children[1],g.t0),(shape.children[end],g.t1))
            distance=sqrt(sum(abs2,w.kernel.shapes[vertex].geometry.point.-d2(t)[1]))
            w.tolerance[vertex]=max(get(w.tolerance,vertex,1e-7),get(w.tolerance,id,1e-7),1.1distance)
        end
    end
    return nothing
end

# The shapes that no other listed shape holds, as Gmsh collects them: volumes,
# then faces, curves and points. With `visible`, a hidden entity stays out and
# its parts count as free.
function _model_occ_export_roots(m::GeoModel,caller;visible=Returns(true))
    kernel=m.occ_kernel
    roots=UInt64[];held=Set{UInt64}()
    hold(id)=(id in held && return;push!(held,id);foreach(hold,_model_occ_parts(kernel.shapes[id])))
    for d in 3:-1:0
        for tag in sort!([t for ((dimension,t),_) in kernel.bindings if dimension==d])
            id=kernel.bindings[(d,tag)]
            id in held && continue
            visible(d,tag) || continue
            push!(roots,id);hold(id)
        end
    end
    return roots
end

"""
    _model_occ_brep(m,caller;version=1,visible) -> (text,references)

The OpenCASCADE shapes of a model as BREP text. `references` maps each entity
to the number that an XAO file calls it by: its place in a walk from the
compound to the parts, each shape counted once.
"""
function _model_occ_brep(m::GeoModel,caller;version=1,visible=Returns(true))
    kernel=m.occ_kernel
    kernel.changed && throw(ArgumentError(
        "$caller: OpenCASCADE shapes changed since the last synchronize"))
    roots=_model_occ_export_roots(m,caller;visible)
    isempty(roots) && throw(ArgumentError("$caller: no OpenCASCADE geometry to export"))
    version=version in (1,2) ? version : 3
    w=_BrepWriter(m,version)
    foreach(id->_brep_collect!(w,id),roots)
    _brep_vertex_tolerances!(w)
    shapes=IOBuffer()
    foreach(id->_brep_shape(shapes,w,id),w.order)
    n=length(w.order)+1
    reversed(id)=kernel.shapes[id].dimension==2 && get(kernel.shapes[id].geometry.geometry,:reversed,false)
    println(shapes,"Co\n\n1100000\n",join(("$(reversed(id) ? "-" : "+")$(n-w.place[id]+1) 0" for id in roots)," ")," *")
    io=IOBuffer()
    println(io,"CASCADE Topology V$version, (c) ",version==3 ? "Open Cascade" : "Matra-Datavision")
    println(io,"Locations 0")
    for (name,table) in (("Curve2ds",w.curves2),("Curves",w.curves3))
        println(io,name," ",length(table));foreach(line->println(io,line),table)
    end
    println(io,"Polygon3D 0\nPolygonOnTriangulations 0\nSurfaces ",length(w.surfaces))
    foreach(line->println(io,line),w.surfaces)
    println(io,"Triangulations 0\n\nTShapes ",n)
    write(io,take!(shapes));print(io,"\n+1 0 ")
    references=Dict{Tuple{Int,Int},Int}();seen=Set{UInt64}();count=1
    function walk(id)
        id in seen && return
        push!(seen,id);count+=1
        haskey(kernel.shape_tags,id) && kernel.shape_tags[id][1]>=0 && (references[kernel.shape_tags[id]]=count)
        foreach(part->walk(first(part)),_brep_parts!(w,id))
    end
    foreach(walk,roots)
    return String(take!(io)),references
end
