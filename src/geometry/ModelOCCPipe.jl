# `gmsh.model.occ.addPipe` and `Extrude ... Using Wire`: `BRepOffsetAPI_MakePipe`. The
# pipe runs along the whole spine, and the profile lies where the spine passes it. The
# section turns with the tangent of the spine. Along a line it is only translated,
# along a circular arc turned about the arc's axis: these parts have the exact
# surfaces of an extrusion and of a revolution. Along any other curve a cubic spline
# follows the motion. At a corner between two curves of the spine the section keeps its
# direction, as in Gmsh. All profiles of one dimension are swept together, so faces with
# a common edge share the walls over it.

_pipe_product(A,B)=ntuple(9) do k
    row,column=3*((k-1)÷3),(k-1)%3+1
    fma(A[row+1],B[column],fma(A[row+2],B[column+3],A[row+3]*B[column+6]))
end

# The least rotation that takes the unit vector a to b, which is not opposite to it.
function _pipe_rotation(a,b)
    axis=_occ_cross(a,b);sine=_occ_modulus(axis)
    sine<=1.0e-15 && return (1.0,0.0,0.0,0.0,1.0,0.0,0.0,0.0,1.0)
    return _occ_rotation_matrix(axis,atan(sine,_dot3(a,b)))
end

_pipe_place(L,o)=_AffineTransform(L,o,NTuple{16,Float64}[],(linear=L,loc=o))

_pipe_back(a)=_pipe_place(ntuple(k->a.occ.linear[3*((k-1)%3)+(k-1)÷3+1],9),
    .-_pipe_before(a,a.occ.loc))

# The motion a, then the motion b.
_pipe_then(a,b)=_pipe_place(_pipe_product(b.occ.linear,a.occ.linear),_occ_trsf_apply(b,a.occ.loc))

# The direction that a motion turns to d.
_pipe_before(a,d)=ntuple(k->sum(a.occ.linear[k+3*(i-1)]*d[i] for i in 1:3),3)

# The names that Gmsh knows. `BRepFill_Pipe` takes all but the first two for the
# corrected Frenet trihedron.
const _PIPE_TRIHEDRA=("DiscreteTrihedron","Frenet","CorrectedFrenet","Fixed","ConstantNormal",
    "Darboux","GuideAC","GuidePlan","GuideACWithContact","GuidePlanWithContact")
function _pipe_trihedron(name,warn)
    isempty(name) && return "DiscreteTrihedron"
    name in _PIPE_TRIHEDRA && return String(name)
    warn("Unknown trihedron mode for pipe: using 'DiscreteTrihedron'")
    return "DiscreteTrihedron"
end

# How a section turns between two points of a curve, for each kind of trihedron of
# `BRepFill_Pipe`: "Frenet", "DiscreteTrihedron", and for every other name the corrected
# Frenet trihedron, which does not turn about the tangent. `curve(s)` gives the point and
# its two derivatives.
function _pipe_turning(curve,tangent,trihedron,caller)
    trihedron=="DiscreteTrihedron" && return (a,b)->_pipe_rotation(tangent(a),tangent(b))
    if trihedron=="Frenet"
        function frame(s)
            _,d1,d2=curve(s)
            normal=_occ_cross(d1,d2)
            _occ_modulus(normal)>1.0e-9*_occ_modulus(d1)*_occ_modulus(d2) || throw(ArgumentError(
                "$caller: the spine has no Frenet trihedron where it is straight"))
            t,b=_occ_dir(d1),_occ_dir(normal);n=_occ_cross(b,t)
            return (t[1],n[1],b[1],t[2],n[2],b[2],t[3],n[3],b[3])
        end
        return function (a,b)
            F,G=frame(a),frame(b)
            F[2]*G[2]+F[5]*G[5]+F[8]*G[8]>0 || throw(ArgumentError(
                "$caller: the Frenet trihedron of the spine turns over at an inflection"))
            return _pipe_product(G,(F[1],F[4],F[7],F[2],F[5],F[8],F[3],F[6],F[9]))
        end
    end
    # two reflections per step (Wang et al., ACM Trans. Graph. 27, 2008)
    reflection(v)=(w=2/_dot3(v,v);(1-w*v[1]*v[1],-w*v[1]*v[2],-w*v[1]*v[3],-w*v[2]*v[1],
        1-w*v[2]*v[2],-w*v[2]*v[3],-w*v[3]*v[1],-w*v[3]*v[2],1-w*v[3]*v[3]))
    return function (a,b)
        turn=_pipe_rotation((1.0,0.0,0.0),(1.0,0.0,0.0))
        for k in 1:8
            s,t=a+(b-a)*(k-1)/8,a+(b-a)*k/8
            first_mirror=reflection(_arc_sub(curve(t)[1],curve(s)[1]))
            mirrored=_occ_matvec(first_mirror,tangent(s))
            second=_arc_sub(tangent(t),mirrored)
            turn=_pipe_product(_pipe_product(reflection(second),first_mirror),turn)
        end
        return turn
    end
end

# The parameters at which `GeomFill_DiscreteTrihedron` samples a curve, ten in every
# knot span, in pieces that end where the curve is only C1. A conic turns evenly. The
# samples of a curve that runs backwards are mirrored.
function _pipe_samples(g,reversed)
    pieces=_pipe_samples(g)
    reversed || return pieces
    mirrored=[g.t0+g.t1 .- @view(piece[end:-1:1]) for piece in Iterators.reverse(pieces)]
    mirrored[1][1]=g.t0;mirrored[end][end]=g.t1
    return mirrored
end

function _pipe_samples(g)
    if g.occ===:copied_curve && g.curve isa _ModelOCCNURBSCurve
        curve=g.curve.curve
        spans=unique!(sort!(clamp.(curve.knots,g.t0,g.t1)))
        parts=Vector{Float64}[]
        piece=Float64[g.t0]
        for (a,b) in zip(spans,@view spans[2:end])
            b-a>1.0e-12*(g.t1-g.t0) || continue
            append!(piece,(a+(b-a)*k/10 for k in 1:9));push!(piece,b)
            if b<g.t1 && count(==(b),curve.knots)>=curve.degree-1
                push!(parts,piece);piece=Float64[b]
            end
        end
        push!(parts,piece)
        return parts
    end
    n=max(10,ceil(Int,(g.t1-g.t0)/(π/64)))
    return [Float64[g.t0+(g.t1-g.t0)*k/n for k in 0:n]]
end

# The motion of a section along a curve: `maps[i]` gives the i-th control point of the
# path of a point x as `x[1]*c[1]+x[2]*c[2]+x[3]*c[3]+c[4]`. The cubic through the samples,
# without a knot at the second and the last but one, keeps a cubic spine.
function _pipe_motion(point,tangent,turning,parts,caller)
    unit=ntuple(k->ntuple(i->Float64(i==k),3),3)
    knots=Float64[];maps=NTuple{4,NTuple{3,Float64}}[]
    turn=_pipe_rotation(unit[1],unit[1]);place=(unit...,(0.0,0.0,0.0))
    start=point(first(first(parts)))
    for (index,part) in enumerate(parts)
        samples=[place]
        if index>1
            δ=1.0e-6*min(part[2]-part[1],part[1]-parts[index-1][end-1])
            _occ_modulus(_arc_sub(tangent(part[1]-δ),tangent(part[1]+δ)))<=0.01 || throw(
                ArgumentError("$caller: a curve of the spine has a corner at " *
                    "$(point(part[1])); use a curve for each side of it"))
        end
        for (before,s) in zip(part,@view part[2:end])
            turn=_pipe_product(turning(before,s),turn)
            place=((turn[k:3:9] for k in 1:3)...,_arc_sub(point(s),_occ_matvec(turn,start)))
            push!(samples,place)
        end
        n=length(part)
        flat=[fill(part[1],4);part[3:n-2];fill(part[n],4)]
        columns=[_model_occ_spline_solve(flat,3,part,zeros(Int,n),
            NTuple{3,Float64}[sample[k] for sample in samples],caller) for k in 1:4]
        controls=[ntuple(k->columns[k][i],4) for i in 1:n]
        controls[1]=first(samples);controls[n]=last(samples)
        # two pieces share the control point at their joint
        append!(maps,index==1 ? controls : @view(controls[2:n]))
        append!(knots,index==1 ? flat : @view(flat[5:end]))
        index<length(parts) && pop!(knots)
    end
    return (knots=knots,maps=maps,place=_pipe_place(turn,last(place)))
end

# The motion of a section from the start of a curve to the parameter s: from the last
# sample before s as between two samples.
function _pipe_motion_to(point,tangent,turning,parts,s)
    turn=_pipe_rotation((1.0,0.0,0.0),(1.0,0.0,0.0));before=first(first(parts))
    for part in parts, next in @view part[2:end]
        before<s || break
        turn=_pipe_product(turning(before,min(next,s)),turn);before=next
    end
    return _pipe_place(turn,_arc_sub(point(s),_occ_matvec(turn,point(first(first(parts))))))
end

_pipe_moved(c,x)=c[4] .+ x[1] .* c[1] .+ x[2] .* c[2] .+ x[3] .* c[3]

# The parts of a spine in the order of its wire, each with its ends, the motion from its
# start to its end and to the parameter s, the parameters with which `at` samples it,
# and the direction in which a point of the section sets off.
function _pipe_parts(m,kernel,wire_id,trihedron,caller)
    parts=NamedTuple[]
    for (edge_id,reversed) in kernel.shapes[wire_id].geometry.uses
        g=kernel.shapes[edge_id].geometry.geometry
        g.occ===:degenerate && continue
        circle=_model_occ_as_circle(g)
        tag=_model_occ_shape_tag(kernel,edge_id,caller)
        parameter(s)=!reversed ? s : s==g.t0 ? g.t1 : s==g.t1 ? g.t0 : g.t0+g.t1-s
        point(s)=_model_occ_edge_point(m,g,tag,parameter(s),caller)
        function tangent(s)
            d=_occ_dir(g.occ===:line ? g.dir : _occ_curve_first_der(m,g,tag,parameter(s),caller))
            return reversed ? .-d : d
        end
        ends=(start=point(g.t0),stop=point(g.t1))
        if g.occ===:line
            d=_arc_sub(ends.stop,ends.start)
            push!(parts,(;kind=:line,d,ends...,place=_affine_translation(d,caller),
                velocity=Returns(d),at=s->_occ3_add(ends.start,_occ3_scale(d,s)),samples=[0.0,1.0],
                place_to=s->_affine_translation(_occ3_scale(d,s),caller)))
        elseif circle!==nothing
            n=_occ_dir(_occ_cross(circle.X,circle.Y));reversed && (n=.-n)
            a=g.t1-g.t0;p=g.center
            abs(a-_OCC_TWO_PI)<=1.0e-12 && (a=_OCC_TWO_PI)
            Ma,loca=_occ_trsf_rot(p,n,a)
            push!(parts,(;kind=:arc,p,n,a,Ma,loca,spec=_extrude_spec_rotate(n,p,a,caller),
                ends...,place=_affine_rotation(n,p,a,caller),
                velocity=q->_occ_cross(n,_arc_sub(q,p)),
                at=s->_occ_trsf_apply(_affine_rotation(n,p,s,caller),ends.start),
                samples=[a*k/32 for k in 0:32],place_to=s->_affine_rotation(n,p,s,caller)))
        else
            # every trihedron turns alike along a plane conic
            free=g.occ===:copied_curve ? trihedron : "DiscreteTrihedron"
            turning=_pipe_turning(s->_model_occ_curve_d2(g.curve,parameter(s)),tangent,free,caller)
            samples=_pipe_samples(g,reversed)
            motion=_pipe_motion(point,tangent,turning,samples,caller)
            push!(parts,(;kind=:curve,motion...,v0=g.t0,v1=g.t1,ends...,
                velocity=q->_arc_sub(_pipe_moved(motion.maps[2],q),q),at=point,
                samples=unique!(reduce(vcat,samples)),
                place_to=s->_pipe_motion_to(point,tangent,turning,samples,s)))
        end
    end
    isempty(parts) && throw(ArgumentError("$caller: spine wire has no edges"))
    return parts
end

_pipe_closed(parts)=_model_occ_vertices_coincide(first(parts).start,last(parts).stop)

# The copy of an edge at another place, with the copies of its vertices.
function _pipe_moved_edge!(m,sw,kernel,id,place,caller)
    haskey(sw.emap,id) && return sw.emap[id]
    shape=kernel.shapes[id]
    circle=shape.geometry.geometry.occ===:ellipse ?
        _model_occ_as_circle(shape.geometry.geometry) : nothing
    circle===nothing || (shape=_ModelOCCShape(1,merge(shape.geometry,(kind=:circle,
        geometry=circle)),shape.children))
    function moved(source,parts)
        made=_model_occ_sweep_id!(sw,kernel);dimension=source.dimension
        _model_occ_sweep_bind!(sw,dimension,_model_occ_sweep_tag!(sw,kernel,dimension),made,
            _ModelOCCShape(dimension,_model_occ_transform_geometry(m,source,place,caller,
                "the profile"),parts))
        return made
    end
    return sw.emap[id]=moved(shape,UInt64[get!(()->moved(kernel.shapes[vertex],UInt64[]),
        sw.vmap,vertex) for vertex in shape.children])
end

# The path of a vertex along a curved part.
function _pipe_path!(sw,kernel,vertex,part)
    haskey(sw.lmap,vertex) && return sw.lmap[vertex]
    x=kernel.shapes[vertex].geometry.point
    controls=NTuple{3,Float64}[_pipe_moved(c,x) for c in part.maps]
    id=_model_occ_sweep_id!(sw,kernel)
    tag=_model_occ_sweep_tag!(sw,kernel,1)
    _model_occ_sweep_bind!(sw,1,tag,id,_ModelOCCShape(1,(kind=:tensor_bspline,
        geometry=(occ=:copied_curve,curve=_ModelOCCNURBSCurve(:bspline,NURBS.NURBSCurve(
            3,part.knots,controls,ones(length(controls)))),
            t0=part.v0,t1=part.v1)),UInt64[vertex,sw.vmap[vertex]]))
    sw.lmap[vertex]=id
    return id
end

# The wall that an edge of the section sweeps along a part of the spine: its face,
# the edge itself, the paths of its two ends (0 for one on the axis of an arc) and the
# edge's copy at the end.
function _pipe_wall!(m,sw,kernel,edge_id,part,reversed,xp,caller)
    vertices=kernel.shapes[edge_id].children
    wall(face,paths)=(face=face,from=edge_id,paths=paths,to=get(sw.emap,edge_id,edge_id))
    if part.kind===:line
        _model_occ_extrude_check_edge(kernel,edge_id,part.d,caller,"a profile curve")
        face,_=_model_occ_extrude_side!(sw,kernel,edge_id,xp,caller;forward=true,reversed)
        return wall(face,map(vertex->sw.lmap[vertex],vertices))
    elseif part.kind===:arc
        face=_model_occ_revol_side!(sw,kernel,edge_id,
            _model_occ_revol_check_line(kernel,edge_id,part.p,part.n,caller),
            part.p,part.n,part.a,part.Ma,part.loca,part.spec,caller)
        _model_occ_sweep_orient!(sw,face,reversed)
        shape=sw.shapes[face]
        # Gmsh's name of such a wall
        shape.geometry.kind===:plane || (sw.shapes[face]=_ModelOCCShape(2,merge(shape.geometry,
            (geometry=merge(shape.geometry.geometry,(native_type=part.a==_OCC_TWO_PI ?
                "Surface of Revolution" : "Unknown",)),)),shape.children))
        return wall(face,map(vertices) do vertex
            rim=sw.rmap[vertex]
            rim==0 ? get(sw.lmap,vertex,rim) : rim
        end)
    end
    top=_pipe_moved_edge!(m,sw,kernel,edge_id,part.place,caller)
    la,lb=(_pipe_path!(sw,kernel,vertex,part) for vertex in vertices)
    g=kernel.shapes[edge_id].geometry.geometry
    curve,angle=_model_occ_sweep_generatrix(g,caller)
    controls=NTuple{3,Float64}[_pipe_moved(c,x) for x in curve.controls, c in part.maps]
    patch=_ModelNURBSSurface(:bspline,NURBS.NURBSSurface(curve.degree,3,curve.knots,
        part.knots,controls,repeat(curve.weights,1,length(part.maps))))
    tag_of=id->_model_occ_sweep_tag_of(sw,kernel,id,caller)
    v0,v1=part.v0,part.v1
    pcurves=Dict{Int,NamedTuple}()
    # The wire runs forward along the edge and along the path of its end. A closed
    # spine ends on the edge itself.
    _model_occ_sweep_side_pcurves!(pcurves,tag_of(edge_id),(lin2d=((0.0,v0),(1.0,0.0)),),
        tag_of(top),(lin2d=((0.0,v1),(1.0,0.0)),))
    _model_occ_sweep_side_pcurves!(pcurves,tag_of(lb),(lin2d=((g.t1,0.0),(0.0,1.0)),),
        tag_of(la),(lin2d=((g.t0,0.0),(0.0,1.0)),))
    corners=Dict{Int,NTuple{2,Float64}}()
    for (ids,v) in ((vertices,v0),(_model_occ_sweep_shape_of(sw,kernel,top).children,v1)),
            (id,u) in zip(ids,(g.t0,g.t1))
        get!(corners,tag_of(id),(u,v))
    end
    uses=_model_occ_sweep_wire(kernel,edge_id,la,lb,top;forward=true)
    geometry=(occ=:tensor_bspline,patch=patch,
        reparam=angle===nothing ? nothing : (u=angle,v=nothing),pcurves=pcurves,
        vertex_uv=corners)
    normal=la==lb || top==edge_id ? nothing : _pipe_flat_normal(controls)
    if normal!==nothing
        # `BRepFill_Sweep` gives a flat wall its plane
        _,du,dv=_occ_surface_d1(geometry,(g.t0+g.t1)/2,(v0+v1)/2)
        geometry=_model_occ_plane_face_geometry(id->_model_occ_sweep_shape_of(sw,kernel,id),
            tag_of,[uses],caller;orient=_dot3(normal,_occ_cross(du,dv))<0 ? .-normal : normal)
    end
    face=_model_occ_sweep_face!(sw,kernel,uses,merge(geometry,(reversed=reversed,)))
    sw.smap[face]=edge_id
    return wall(face,[la,lb])
end

# The points of the profile by which `BRepFill_SectionPlacement` places it: ten on
# every knot span of the curves that join on to its first one.
function _pipe_section_points(m,kernel,dimension,ids,caller)
    uses=dimension==2 ? kernel.shapes[first(kernel.shapes[first(ids)].children)].geometry.uses :
        [(id,false) for id in ids]
    points=NTuple{3,Float64}[]
    for (n,(id,reversed)) in enumerate(uses)
        g=kernel.shapes[id].geometry.geometry
        g.occ===:degenerate && continue
        spans=g.occ===:line ? [[g.t0,g.t1]] : _pipe_samples(g)
        own=[_model_occ_edge_point(m,g,_model_occ_shape_tag(kernel,id,caller),t,caller)
            for span in spans for t in (g.occ===:line ?
                (span[1]+(span[2]-span[1])*k/10 for k in 0:10) : span)]
        reversed && reverse!(own)
        if n>1
            touch=findfirst(x->any(y->_model_occ_vertices_coincide(x,y),(points[1],points[end])),
                (own[1],own[end]))
            touch===nothing && break
        end
        append!(points,own)
    end
    return points
end

# The place of the profile on the spine as the motion that brings a section from the
# start of the spine to it (`GeomFill_SectionPlacement`): of the points where the spine
# meets the plane of the profile the one nearest to its middle, else the end that is
# nearer to the plane. A profile without a plane, a line, lies at the nearer end.
function _pipe_origin(m,kernel,dimension,ids,parts,caller)
    points=_pipe_section_points(m,kernel,dimension,ids,caller)
    middle=_occ3_scale(reduce(_occ3_add,points),1/length(points))
    normal=_pipe_flat_normal(points)
    ends=(first(parts).start,last(parts).stop)
    here=_affine_translation((0.0,0.0,0.0),caller)
    if normal===nothing
        gap(x)=minimum(y->_occ_modulus(_arc_sub(x,y)),points)
        gap(ends[1])<=gap(ends[2]) && return here
        return foldl(_pipe_then,(part.place for part in parts))
    end
    height(x)=_dot3(normal,_arc_sub(x,middle))
    best=Inf;origin=here
    function try!(x,place)
        distance=_occ_modulus(_arc_sub(x,middle))
        distance<best && (best=distance;origin=place())
        return nothing
    end
    abs(height(ends[1]))<=1.0e-5 && try!(ends[1],()->here)
    before=here
    for part in parts
        reach=_pipe_then(before,part.place)
        for (a,b) in zip(part.samples,@view part.samples[2:end])
            low,high=height(part.at(a)),height(part.at(b))
            low*high<=0 && low!=high || continue
            for _ in 1:60
                s=(a+b)/2
                height(part.at(s))*low>0 ? (a=s) : (b=s)
            end
            s=low==0 ? a : b;start=before
            # an end of the spine counts as such
            any(x->_model_occ_vertices_coincide(x,part.at(s)),ends) ||
                try!(part.at(s),()->_pipe_then(start,part.place_to(s)))
        end
        before=reach
    end
    if abs(height(ends[2]))<=1.0e-5
        stop=before;try!(ends[2],()->stop)
    end
    isfinite(best) && return origin
    return abs(height(ends[1]))<abs(height(ends[2])) ? here : before
end

# The unit normal of the plane that holds all points, nothing if there is none.
function _pipe_flat_normal(points)
    o=first(points)
    _,a=findmax(x->_occ_modulus(_arc_sub(x,o)),points)
    along=_occ_dir(_arc_sub(points[a],o))
    height,b=findmax(x->_occ_modulus(_occ_cross(along,_arc_sub(x,o))),points)
    height>_OCC_CONFUSION || return nothing
    normal=_occ_dir(_occ_cross(along,_arc_sub(points[b],o)))
    return all(x->abs(_dot3(normal,_arc_sub(x,o)))<=_OCC_CONFUSION,points) ? normal : nothing
end

# The motion from the start of the spine to its end, and for each face whether it looks
# along the spine, which must not change. The section of a closed spine must come back
# to its place.
function _pipe_course(kernel,dimension,ids,parts,origin,closed,caller)
    place=_pipe_back(origin);ahead=fill(true,length(ids))
    for (k,part) in enumerate(parts)
        for (n,id) in enumerate(ids)
            dimension==2 || continue
            forth=_model_occ_sweeps_along(q->_pipe_before(place,
                part.velocity(_occ_trsf_apply(place,q))),kernel,id,caller)
            k==1 && (ahead[n]=forth)
            forth==ahead[n] || throw(ArgumentError(
                "$caller: the spine turns back at $(part.start)"))
        end
        place=_pipe_then(place,part.place)
    end
    closed && for id in ids, edge in (dimension==1 ? (id,) : _occ_xp_edges(kernel,id)),
            vertex in kernel.shapes[edge].children
        x=kernel.shapes[vertex].geometry.point
        _model_occ_vertices_coincide(_occ_trsf_apply(_pipe_back(origin),x),
            _occ_trsf_apply(place,x)) || throw(ArgumentError(
            "$caller: the section does not come back to its place along the closed spine"))
    end
    return place,ahead
end

# Sweep the faces or curves `ids` along the parts of a spine.
function _pipe_sweep!(m,kernel,dimension,ids,parts,requested,caller)
    first_id=kernel.next_shape;base=copy(kernel.maxima)
    closed=_pipe_closed(parts)
    origin=_pipe_origin(m,kernel,dimension,ids,parts,caller)
    total,ahead=_pipe_course(kernel,dimension,ids,parts,origin,closed,caller)
    # the edges that sweep walls, each with whether its face lies on its left
    profiles=[dimension==1 ? [(id,true)] : _model_occ_profile_edges(kernel,id,caller) for id in ids]
    inner=[dimension==1 ? UInt64[] : _occ_inner(kernel,id,1) for id in ids]
    edges=unique!(append!([edge for profile in profiles for (edge,_) in profile],inner...))
    inward=Dict{UInt64,Bool}()
    for (profile,forth) in zip(profiles,ahead), (edge,left) in profile
        get!(inward,edge,dimension==2 && left!=forth)
    end
    foreach(edge->get!(inward,edge,false),edges)
    # Copies of the profiles start the pipe, a closed one has no caps. The points of the
    # pipe keep no mesh size: Gmsh looks one up by place, so a section where the profile
    # lies has its sizes and the others have none.
    sw=_model_occ_sweep_setup((0.0,0.0,0.0),caller,kernel);xp=Dict{UInt64,Vector{UInt64}}()
    start=_pipe_back(origin)
    first_edge(edge)=_pipe_moved_edge!(m,sw,kernel,edge,start,caller)
    starts=dimension==1 || closed ? UInt64[] :
        UInt64[_model_occ_sweep_cap!(first_edge,q->_occ_trsf_apply(start,q),
            sw,kernel,id,start,forth,xp,caller) for (id,forth) in zip(ids,ahead)]
    foreach(first_edge,edges)
    begun=copy(sw.emap);section=copy(begun)
    _pipe_publish!(kernel,sw,xp)
    walls=Dict(edge=>NamedTuple[] for edge in edges)
    joined!(target,from,to)=for edge in edges
        target.emap[from[edge]]=to[edge]
        for (a,b) in zip(kernel.shapes[from[edge]].children,kernel.shapes[to[edge]].children)
            target.vmap[a]=b
        end
    end
    for (k,part) in enumerate(parts)
        sw=_model_occ_sweep_setup(part.kind===:line ? part.d : (0.0,0.0,0.0),caller,kernel)
        empty!(xp)
        # the last part of a closed spine ends on the first section
        closed && k==length(parts) && joined!(sw,section,begun)
        for edge in edges
            # the wall of an arc winds the other way round
            wall=_pipe_wall!(m,sw,kernel,section[edge],part,
                xor(inward[edge],dimension==2 && part.kind===:arc),xp,caller)
            push!(walls[edge],wall);section[edge]=wall.to
        end
        part.kind===:arc && _model_occ_revol_explorer!(xp,sw,kernel)
        _pipe_publish!(kernel,sw,xp)
    end
    # The solids with the profiles' last copies, and every shape in the order in which
    # Gmsh binds the result: of a wall the path of the edge's start, the edge, the path
    # of its end and the edge's copy.
    sw=_model_occ_sweep_setup((0.0,0.0,0.0),caller,kernel);empty!(xp)
    joined!(sw,Dict(edge=>edge for edge in edges),section)
    order=UInt64[];listed=Set{UInt64}()
    shape_of(id)=_model_occ_sweep_shape_of(sw,kernel,id)
    list(id)=(id in listed || (push!(listed,id);push!(order,id)); nothing)
    function list_edge(id,left)
        list(id);foreach(list,left ? shape_of(id).children : reverse(shape_of(id).children))
    end
    function list_cap(cap,left)
        list(cap);foreach(list,shape_of(cap).children)
        foreach(edge->list_edge(edge,get(left,edge,true)),get(xp,cap) do
            kernel.explorer[cap]
        end)
    end
    function list_wall(wall,left)
        list(wall.face);foreach(list,shape_of(wall.face).children)
        paths=left ? wall.paths : reverse(wall.paths)
        own=filter!(!iszero,[paths[1],wall.from,paths[2],wall.to])
        foreach(edge->list_edge(edge,left || edge in paths),own)
        kernel.explorer[wall.face]=unique!(own)
    end
    results=UInt64[]
    for (index,(id,profile)) in enumerate(zip(ids,profiles))
        if dimension==1
            foreach(wall->list_wall(wall,true),walls[id])
            append!(results,(wall.face for wall in walls[id]));continue
        end
        wires=kernel.shapes[id].children
        wire_of=closed ? Dict(edge=>w for (w,wire) in enumerate(wires)
            for (edge,_) in kernel.shapes[wire].geometry.uses) : Dict{UInt64,Int}()
        shells=[Tuple{UInt64,Bool}[] for _ in 1:(closed ? length(wires) : 1)]
        closed || push!(shells[1],(starts[index],ahead[index]))
        for (edge,left) in profile, (wall,part) in zip(walls[edge],parts)
            push!(shells[get(wire_of,edge,1)],
                (wall.face,xor(left!=ahead[index],part.kind===:arc)))
        end
        closed || push!(shells[1],(_model_occ_sweep_cap!(
            edge->_pipe_moved_edge!(m,sw,kernel,edge,total,caller),q->_occ_trsf_apply(total,q),
            sw,kernel,id,total,!ahead[index],xp,caller),!ahead[index]))
        filter!(!isempty,shells)
        held=UInt64[wall.face for edge in inner[index] for wall in walls[edge]]
        _model_occ_sweep_solid!(sw,kernel,id,shells,merge(
            length(parts)==1 && parts[1].kind===:line ?
                _model_occ_prism_record(kernel,id,profile,parts[1].d) : (kind=:solid,),
            _model_occ_held(held)),caller)
        push!(results,last(sw.pending)[3])
        list(last(results));foreach(list,shape_of(last(results)).children)
        closed || list_cap(starts[index],Dict(begun[edge]=>left for (edge,left) in profile))
        for (edge,left) in profile, wall in walls[edge]
            list_wall(wall,left)
        end
        for edge in inner[index], wall in walls[edge]
            list_wall(wall,true)
        end
        closed || list_cap(shells[1][end][1],Dict(section[edge]=>left for (edge,left) in profile))
    end
    _pipe_publish!(kernel,sw,xp)
    # Gmsh types a section that a curved part begins or ends BSpline, whatever its
    # curves are, but not one that a line or an arc has ended
    for edge in edges, (k,(wall,part)) in enumerate(zip(walls[edge],parts)),
            id in (k==1 ? (wall.from,wall.to) : (wall.to,))
        part.kind===:curve || continue
        shape=kernel.shapes[id]
        kernel.shapes[id]=_ModelOCCShape(1,merge(shape.geometry,
            (geometry=merge(shape.geometry.geometry,(native_type="BSpline",)),)),shape.children)
    end
    _pipe_number!(kernel,first_id,base,order,first(results),requested,caller)
    return Tuple{Int,Int}[kernel.shape_tags[id] for id in results]
end

# Bind what a part of the pipe has made, its points without a mesh size.
function _pipe_publish!(kernel,sw,xp)
    for (dimension,_,id,_) in sw.pending
        dimension==0 || continue
        shape=sw.shapes[id]
        sw.shapes[id]=_ModelOCCShape(0,merge(shape.geometry,(mesh_size=0.0,)),shape.children)
    end
    return _model_occ_sweep_publish!(kernel,sw,xp)
end

# Number the shapes made since `first_id` anew above `base`, in the given order.
function _pipe_number!(kernel,first_id,base,order,first_result,requested,caller)
    old=Dict{UInt64,Int}()
    for ((dimension,tag),id) in collect(kernel.bindings)
        id>=first_id || continue
        old[id]=tag
        _model_occ_entity_map_unbind!(kernel.entity_maps[dimension+3],tag)
        delete!(kernel.bindings,(dimension,tag));delete!(kernel.shape_tags,id)
    end
    kernel.maxima.=base
    curves=Dict{Int,Int}();points=Dict{Int,Int}()
    for id in order
        shape=kernel.shapes[id];dimension=shape.dimension
        tag=_model_occ_next_tag(kernel,dimension,id==first_result ? requested : -1,caller)
        _model_occ_bind_shape!(kernel,dimension,tag,id,shape)
        dimension==1 && (curves[old[id]]=tag)
        dimension==0 && (points[old[id]]=tag)
    end
    length(order)==length(old) || throw(ErrorException("$caller: a part of the pipe has no number"))
    _model_occ_rekey_pcurves!(kernel,Dict{UInt64,_ModelOCCShape}(id=>kernel.shapes[id]
        for id in order if kernel.shapes[id].dimension in (1,2)),curves;tagmap0=points)
    kernel.changed=true
    return nothing
end

# `profiles` is a (dim, tag) pair or a list of such pairs of Curves and Surfaces, or
# the tag of a wire, whose curves are swept (not in Gmsh). `tag` names the first result.
_model_occ_pipe!(m::GeoModel,profiles,wire_tag;kwargs...)=_model_occ_with_wires(
    ()->_model_occ_pipe_build!(m,profiles,wire_tag;kwargs...),m,
    profiles isa Integer ? (profiles,wire_tag) : (wire_tag,))
function _model_occ_pipe_build!(m,profiles,wire_tag;tag=-1,trihedron="DiscreteTrihedron")
    caller="OCC.addPipe"
    kernel=m.occ_kernel
    listed=profiles isa Integer ? () : profiles isa Tuple{Any,Any} && first(profiles) isa Real ?
        (profiles,) : profiles
    faces=UInt64[];curves=UInt64[]
    if profiles isa Integer
        wire=get(kernel.bindings,(-1,abs(Int(profiles))),nothing)
        wire===nothing && throw(ArgumentError("$caller: unknown OCC Wire[$(abs(Int(profiles)))]"))
        append!(curves,first.(kernel.shapes[wire].geometry.uses))
    end
    for (dim,entity) in listed
        dimension=_model_occ_requested_tag(dim,caller)
        name=abs(_model_occ_requested_tag(entity,caller))
        dimension in (1,2) || throw(ArgumentError(
            "$caller: cannot sweep an entity of dimension $dimension along a pipe"))
        id=get(kernel.bindings,(dimension,name),nothing)
        id===nothing && throw(ArgumentError(
            "$caller: unknown OCC $(dimension==2 ? "Surface" : "Curve")[$name]"))
        push!(dimension==2 ? faces : curves,id)
    end
    isempty(faces) && isempty(curves) && throw(ArgumentError("$caller: no profile"))
    spine=abs(_model_occ_requested_tag(wire_tag,caller))
    wire=get(kernel.bindings,(-1,spine),nothing)
    wire===nothing && throw(ArgumentError("$caller: unknown OCC Wire[$spine]"))
    requested=_model_occ_requested_tag(tag,caller)
    return _model_occ_transaction(m) do
        parts=_pipe_parts(m,kernel,wire,trihedron,caller)
        out=Tuple{Int,Int}[]
        for (dimension,ids) in ((1,unique!(curves)),(2,unique!(faces)))
            isempty(ids) && continue
            append!(out,_pipe_sweep!(m,kernel,dimension,ids,parts,
                isempty(out) ? requested : -1,caller))
        end
        return out
    end
end
