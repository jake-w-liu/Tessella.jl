using ..SizeField: AbstractAnisoField, metric_edge_length,
                   isotropic_metric, BoundedSize, GMSH_MAX_SIZE
import ..SizeField: metric_at, field_value, metric_size,
                    _gmsh_metric_intersection, Metric3
using ..PipelineSupport: pipeline_float, pipeline_limit, PIPELINE_DEFAULT_MAX_NODES
using ..Mesh3D: _EHeap, _hpush!, _hpop!

@inline _metric_surface_edges(cell)=((cell[1],cell[2]),(cell[2],cell[3]),(cell[3],cell[1]))
# Column `i` of a 3-row matrix as a tuple: `Tuple(M[:,i])` slices a vector
# first, a heap object per element.
@inline _metric_column3(M,i)=(M[1,i],M[2,i],M[3,i])
# Unsigned parametric (u,v) triangle area — `orient2` is a sign predicate, so
# the conservation certificates use the raw determinant.
@inline _metric_uv_area(pa,pb,pc)=
    abs((pb[1]-pa[1])*(pc[2]-pa[2])-(pb[2]-pa[2])*(pc[1]-pa[1]))/2
@inline _metric_uv_signed(pa,pb,pc)=
    ((pb[1]-pa[1])*(pc[2]-pa[2])-(pb[2]-pa[2])*(pc[1]-pa[1]))/2

function _meshadapt_vertex_sizes(m,tag,options,coordinates,cells,owners)
    geometry=get(m.surface_geometry,tag,nothing)
    # A natural domain has no actual lower Curve discretization. Its chart
    # cuts seed the algorithm but do not prescribe a physical size field.
    geometry!==nothing && hasproperty(geometry,:natural_bounds) && return nothing
    extend=_resolved_extend_from_boundary(m,2,tag)
    (extend>0 || extend==-2) || return nothing
    sizes=fill(Inf,length(coordinates))
    for cell in cells,pair in _metric_surface_edges(cell)
        a,b=pair;pa,pb=coordinates[a],coordinates[b]
        distance=hypot((pb[axis]-pa[axis] for axis in 1:3)...)
        # Distinct pole-row preimages denote the same actual Point. Their
        # zero physical span supplies no sizing constraint.
        iszero(distance) && continue
        sizes[a]=min(sizes[a],distance);sizes[b]=min(sizes[b],distance)
    end
    if options.from_points
        for row in eachindex(owners)
            owner=owners[row]
            owner[1]==0 || continue
            h=_model_vertex_lc(m,Int(owner[2]))
            h=min(max(min(h,options.ctx_lc),options.lc_min),options.lc_max)*options.lc_factor
            h>0 && (sizes[row]=min(sizes[row],h))
        end
    end
    # The retained Curve discretization is the boundary extension's actual
    # scale. Interior scaffold spokes must not shrink its endpoints below
    # that scale: two arbitrarily short interior spokes cannot span a fixed
    # long Curve cell, and repeated bisection would approach that cell forever.
    incidence=_metric_surface_incidence(cells,"MeshAdapt")
    boundary_sizes=zeros(Float64,length(coordinates))
    for ((a,b),hits) in incidence
        length(hits)==1 || continue
        pa,pb=coordinates[a],coordinates[b]
        distance=hypot((pb[axis]-pa[axis] for axis in 1:3)...)
        boundary_sizes[a]=max(boundary_sizes[a],distance)
        boundary_sizes[b]=max(boundary_sizes[b],distance)
    end
    for row in eachindex(sizes)
        boundary_sizes[row]>0 && (sizes[row]=boundary_sizes[row])
    end
    all(size->isfinite(size) && size>0,sizes) || throw(ArgumentError(
        "MeshAdapt: initial vertex sizes must be finite and positive"))
    return sizes
end

function _metric_surface_incidence(cells,caller)
    incidence=Dict{NTuple{2,Int32},Vector{Int}}()
    for (column,cell) in enumerate(cells),edge in _metric_surface_edges(cell)
        push!(get!(()->Int[],incidence,minmax(edge...)),column)
    end
    all(hits->length(hits) in (1,2),values(incidence)) || throw(ArgumentError(
        "$caller: initial Surface has nonmanifold edge incidence"))
    return incidence
end

# A periodic cover is a disk, while its physical quotient may be closed.
# Test the actual quotient complex, including vertex links: disk link tests
# alone cannot detect a collapse joining the two sides of a chart seam.
function _metric_surface_quotient_ok(cells,coordinates,boundary)
    canonical=Dict{NTuple{3,Float64},Int32}()
    rows=Int32[get!(canonical,p) do;Int32(length(canonical)+1);end for p in coordinates]
    wanted_counts=Dict{NTuple{2,Int32},Int}()
    for (a,b) in boundary
        rows[a]==rows[b] && continue
        edge=minmax(rows[a],rows[b])
        wanted_counts[edge]=get(wanted_counts,edge,0)+1
    end
    all(<=(2),values(wanted_counts)) || return false
    wanted=Set(edge for (edge,count) in wanted_counts if count==1)
    seen=Set{NTuple{3,Int32}}()
    incidence=Dict{NTuple{2,Int32},Int}()
    links=Dict{Int32,Dict{Int32,Set{Int32}}}()
    for cell in cells
        a,b,c=(rows[row] for row in cell)
        (a==b || b==c || c==a) && continue
        key=Tuple(sort!(Int32[a,b,c]))
        key in seen && return false
        push!(seen,key)
        for (v,x,y) in ((a,b,c),(b,c,a),(c,a,b))
            edge=minmax(v,x)
            count=get(incidence,edge,0)+1
            count<=2 || return false
            incidence[edge]=count
            link=get!(()->Dict{Int32,Set{Int32}}(),links,v)
            push!(get!(()->Set{Int32}(),link,x),y)
            push!(get!(()->Set{Int32}(),link,y),x)
        end
    end
    Set(edge for (edge,count) in incidence if count==1)==wanted || return false
    rim=Set(v for edge in wanted for v in edge)
    for (vertex,link) in links
        degrees=length.(values(link))
        if vertex in rim
            all(in((1,2)),degrees) && count(==(1),degrees)==2 || return false
        else
            all(==(2),degrees) || return false
        end
        reached=Set{Int32}();todo=Int32[first(keys(link))]
        while !isempty(todo)
            v=pop!(todo);v in reached && continue
            push!(reached,v)
            append!(todo,link[v])
        end
        length(reached)==length(link) || return false
    end
    return !isempty(seen)
end

# The certificate above, answered per operation. An operation replaces the
# cells of a small disk, so on a valid complex the certificate of the result
# can only fail at the vertices of the replaced and the new cells: their
# stars decide it. Rebuilding the whole quotient for each collapse and flip
# made MeshAdapt quadratic (a cone of top radius 1e-5: 31 s, 12.4 GiB).
mutable struct _MetricQuotientState
    canon::Dict{NTuple{3,Float64},Int32}    # world position -> quotient vertex
    row::Vector{Int32}                      # sheet row -> quotient vertex
    star::Dict{Int32,Vector{Int}}           # quotient vertex -> its cells, dead ones included
    rim::Dict{Int32,Vector{Int32}}          # ends of the wanted boundary edges at a vertex
    announced::Vector{NTuple{3,Int32}}      # cells of the last accepted operation
    synced::Int                             # cells entered in `star`
    mode::Int                               # 0 not certified yet, 1 valid, 2 whole complex only
end

function _MetricQuotientState(coordinates,boundary)
    q=_MetricQuotientState(Dict{NTuple{3,Float64},Int32}(),Int32[],
        Dict{Int32,Vector{Int}}(),Dict{Int32,Vector{Int32}}(),NTuple{3,Int32}[],0,0)
    _metric_quotient_rows!(q,coordinates)
    counts=Dict{NTuple{2,Int32},Int}()
    for (a,b) in boundary
        q.row[a]==q.row[b] && continue
        edge=minmax(q.row[a],q.row[b])
        counts[edge]=get(counts,edge,0)+1
    end
    for ((a,b),count) in counts
        count<=2 || (q.mode=2)
        count==1 || continue
        push!(get!(()->Int32[],q.rim,a),b);push!(get!(()->Int32[],q.rim,b),a)
    end
    return q
end

# Enter the rows born since the last call; false when one of them landed on a
# position that already had a vertex.
function _metric_quotient_rows!(q::_MetricQuotientState,coordinates)
    distinct=true
    for row in length(q.row)+1:length(coordinates)
        known=length(q.canon)
        push!(q.row,get!(()->Int32(known+1),q.canon,coordinates[row]))
        distinct&=length(q.canon)>known
    end
    return distinct
end

@inline _metric_quotient_cell(q::_MetricQuotientState,cell)=
    (q.row[cell[1]],q.row[cell[2]],q.row[cell[3]])
@inline _metric_flat_cell(t)=t[1]==t[2] || t[2]==t[3] || t[3]==t[1]
@inline function _metric_cell_key(t)
    low,high=minmax(t[1],t[2])
    return t[3]<low ? (t[3],low,high) : t[3]<high ? (low,t[3],high) : (low,high,t[3])
end

# The certificate's conditions at vertex `v`, whose cells are `star`: no cell
# twice, one cell on a boundary edge and two on every other, and a link that
# is one cycle (one path between two boundary edges on the rim).
function _metric_quotient_star_ok(q::_MetricQuotientState,v::Int32,star)
    ends=get(q.rim,v,nothing)
    ends===nothing || length(ends)==2 || return false
    isempty(star) && return ends===nothing
    link=NTuple{2,Int32}[]
    for (a,b,c) in star
        pair=v==a ? minmax(b,c) : v==b ? minmax(c,a) : minmax(a,b)
        pair in link && return false
        push!(link,pair)
    end
    for pair in link,w in pair
        hits=count(other->w==other[1] || w==other[2],link)
        hits==(ends!==nothing && w in ends ? 1 : 2) || return false
    end
    ends===nothing || all(w->any(pair->w in pair,link),ends) || return false
    # Every link vertex has the degree of a cycle or a path, so the walk from
    # one pair visits all pairs exactly when the link is connected.
    reached=falses(length(link));reached[1]=true;todo=[1]
    while !isempty(todo)
        x,y=link[pop!(todo)]
        for (k,pair) in enumerate(link)
            (reached[k] || !(x in pair || y in pair)) && continue
            reached[k]=true;push!(todo,k)
        end
    end
    return all(reached)
end

function _metric_quotient_star(q::_MetricQuotientState,cells,alive,v,removed,added)
    star=NTuple{3,Int32}[]
    for column in get(q.star,v,Int[])
        alive[column] && !(column in removed) &&
            push!(star,_metric_quotient_cell(q,cells[column]))
    end
    for t in added
        _metric_flat_cell(t) || v in t && push!(star,t)
    end
    return star
end

# Whether replacing the live cells `removed` by `added` (a negative row is the
# vertex `future` the operation would create) keeps the welded sheet a
# manifold with its boundary: the answer of `_metric_surface_quotient_ok` for
# the whole result. Some operations (a split, a Steiner commit) never ask.
# Their cells at a welded row were not announced by an accepted operation, so
# the stars they touched are certified before the next answer; a complex that
# fails there keeps the whole-complex test.
function _metric_quotient_answer!(q::_MetricQuotientState,cells,alive,coordinates,
                                  aliases,boundary,removed,added,future)
    distinct=_metric_quotient_rows!(q,coordinates)
    touched=Int32[]
    for column in q.synced+1:length(cells)
        t=_metric_quotient_cell(q,cells[column])
        _metric_flat_cell(t) && continue
        for v in t;push!(get!(()->Int[],q.star,v),column);end
        any(row->coordinates[row] in aliases,cells[column]) || continue
        _metric_cell_key(t) in q.announced || append!(touched,t)
    end
    q.synced=length(cells);empty!(q.announced)
    if q.mode==0 || (q.mode==1 && !distinct)
        q.mode=_metric_surface_quotient_ok(
            (cells[column] for column in eachindex(cells) if alive[column]),
            coordinates,boundary) ? 1 : 2
    elseif q.mode==1 && !all(v->_metric_quotient_star_ok(q,v,
            _metric_quotient_star(q,cells,alive,v,(),())),unique!(touched))
        q.mode=2
    end
    if q.mode==2
        row=Int32(length(coordinates)+1)
        whole=NTuple{3,Int32}[cells[column] for column in eachindex(cells)
            if alive[column] && !(column in removed)]
        append!(whole,(ntuple(i->cell[i]<0 ? row : Int32(cell[i]),3) for cell in added))
        return _metric_surface_quotient_ok(whole,
            future===nothing ? coordinates : vcat(coordinates,[future]),boundary)
    end
    born=future===nothing ? Int32(0) :
        get(q.canon,future,Int32(length(q.canon)+1))
    new=NTuple{3,Int32}[ntuple(i->cell[i]<0 ? born : q.row[cell[i]],3) for cell in added]
    empty!(touched)
    for column in removed
        t=_metric_quotient_cell(q,cells[column])
        _metric_flat_cell(t) || append!(touched,t)
    end
    for t in new;_metric_flat_cell(t) || append!(touched,t);end
    kept=false
    for v in unique!(touched)
        star=_metric_quotient_star(q,cells,alive,v,removed,new)
        kept|=!isempty(star)
        _metric_quotient_star_ok(q,v,star) || return false
    end
    kept || any(column->alive[column] && !(column in removed) &&
        !_metric_flat_cell(_metric_quotient_cell(q,cells[column])),eachindex(cells)) ||
        return false
    for t in new;_metric_flat_cell(t) || push!(q.announced,_metric_cell_key(t));end
    return true
end

function _metric_surface_birth(high,count,caller,label)
    UInt64(count)<=typemax(UInt64)-high || throw(ArgumentError(
        "$caller: $label births exhaust UInt64 labels"))
    return high+UInt64(count)
end

function _metric_surface_admit(m,tag,caller;ruled=false)
    haskey(m.surfaces,tag) || throw(ArgumentError("$caller: unknown Surface[$tag]"))
    kind=_surface_type(m,tag)
    # Upstream's BAMG runs on `RuledSurface` GFaces parametrically too, so the
    # algorithm-7 selector admits the declared ruled/tric patch kinds — they
    # route to the built-in ruled chart front. The explicit tensor overload
    # keeps the documented planar contract (`ruled=false`).
    kind===:plane || (ruled && kind in (:ruled,:tric)) || throw(ArgumentError(
        "$caller: requires a planar Surface"))
    haskey(m.meshing.transfinite_surfaces,tag) && throw(ArgumentError(
        "$caller: transfinite Surface construction is not supported"))
    _extrude_gate(m,2,tag)===nothing || throw(ArgumentError(
        "$caller: extruded Surface construction is not supported"))
    # Upstream's BAMG triangles recombine through the ordinary
    # `recombineIntoQuads` pass — the native metric producer feeds its
    # certified triangulation into the shared pairing kernel, so the
    # triangle-pairing policies (0 simple, 1 blossom) apply verbatim.
    # The full-quad subdivision policies (2 simple, 3 blossom) take the same
    # certified triangulation through the shared boundary-halving and
    # subdivision stages upstream's `meshGFace` runs. The bipartite pipeline
    # keeps its loud not-implemented rejection.
    if _model_surface_recombined(m,tag)
        m.meshing.recombine_algo in (0,1,2,3) || throw(ArgumentError(
            "$caller: Mesh.RecombinationAlgorithm=$(m.meshing.recombine_algo) " *
            "on Surface[$tag] is not implemented — supported values are " *
            "0 (simple), 1 (blossom), 2 (simple full-quad) and " *
            "3 (blossom full-quad)"))
    end
    embeddings=get(m.embeds,(2,tag),NTuple{2,Int}[])
    isempty(embeddings) || kind===:plane || throw(ArgumentError(
        "$caller: embedded constraints on ruled Surfaces are not supported"))
    # Per-Surface elliptic smoothing belongs to transfinite construction.
    # Ordinary native fronts retain that attribute without applying it.
    curves=_metric_surface_lower_curves(m,tag,caller)
    # Upstream's BAMG selector reaches real curved boundaries on plane
    # faces — a builtin arc-bounded Plane or an OCC Plane record carries
    # circles, ellipses, splines or iso/copied edges whose actual lower
    # products the strict retained-boundary certificate measures like any
    # line's. Only non-geometric pseudo-curves keep rejecting: a
    # collapsed `:degenerate` apex has no span to grade, and a
    # `:boundary_layer` chapeau belongs to its own construction path.
    all(curve->_curve_type(m,curve) in
        (:line,:circle,:ellipse,:spline,:bspline,:bezier,:nurbs,
         :tensor_bezier,:tensor_bspline,:copied_curve,:surface_iso),
        curves) || throw(ArgumentError(
        "$caller: requires geometric boundary Curves"))
    curve_set=Set(curves)
    any(constraint->constraint.dim==2 &&
        abs(Int(constraint.slave_entity))==tag ||
        constraint.dim==1 && abs(Int(constraint.slave_entity)) in curve_set,
        model_periodic_constraints(m)) && throw(ArgumentError(
        "$caller: a periodic slave requires the ordinary owned copy producer"))
    # The plane certificate applies to the planar front's mean-Plane frame;
    # a ruled patch's own parameter domain is the certified chart instead.
    kind===:plane && _model_surface_plane(m,tag,caller)
    return nothing
end

# Refinement and recombination replace the initial constructor's node and cell
# sets. A periodic copy must consume the final owned product, with its actual
# new labels; keeping the seed constructor would fail its binding certificate.
function _metric_surface_bind_constructor(m,tag,production)
    any(constraint->constraint.dim==2 && Int(constraint.master_entity)==tag,
        model_periodic_constraints(m)) || return production
    mesh=production.mesh
    constructor=mesh isa Mesh ? Mesh(copy(mesh.coords);tris=copy(mesh.tris)) :
        MixedMesh(copy(mesh.coords),ElementBlock[ElementBlock(block.msh,
            copy(block.nodes),copy(block.tags)) for block in mesh.blocks])
    return _ModelSurfaceProduction(mesh,production.node_tags,production.node_owners,
        production.node_parameters,production.retained_nodes,production.node_high_water,
        production.element_tags,production.element_high_water,production.birth_rows,
        constructor,production.source_node_updates,production.native_recombine_events,
        production.curve_chains)
end

function _metric_surface_lower_curves(m,tag,caller)
    curves=_gmsh_native_surface_curves(m,tag)
    _,embedded=_model_surface_embedding_tags(m,tag,caller)
    for curve in embedded
        curve in curves || push!(curves,curve)
    end
    return curves
end

# A refinement may retriangulate an arbitrary cavity, but it must preserve
# every literal lower Curve edge with its original number of incident cells.
# This check uses producer node rows, never a coordinate-derived identity.
function _metric_preserves_constraints(cells,removed,added,constraints)
    (constraints===nothing || isempty(constraints)) && return true
    delta=Dict{NTuple{2,Int32},Int}()
    for column in removed,edge in _metric_surface_edges(cells[column])
        key=minmax(edge...)
        key in constraints || continue
        delta[key]=get(delta,key,0)-1
    end
    for cell in added,edge in _metric_surface_edges(cell)
        key=minmax(edge...)
        key in constraints || continue
        delta[key]=get(delta,key,0)+1
    end
    return all(iszero,values(delta))
end

# A stored Curve discretization is stale for this producer when any edge it
# would emit fails the same strict certificate the retained boundary is
# checked against below: the world chord of every consecutive parameter pair,
# measured under `field` in this Surface's entity context, must not exceed
# `target`.
function _metric_boundary_curve_stale(m,curve,params,tag,field,target,caller)
    γ=u->_model_curve_point(m,curve,u,caller)
    previous=γ(first(params))
    for u in Iterators.drop(params,1)
        point=γ(u)
        metric_edge_length(field,previous,point;entity=(2,tag))<=target ||
            return true
        previous=point
    end
    return false
end

# The worst emitted-cell certificate over a stored Curve discretization —
# the same `metric_edge_length` bound the retained boundary is certified
# against below, reported as a value rather than a stale flag so the regrade
# loop can scale its grading field by the observed overshoot.
function _metric_boundary_curve_worst(m,curve,params,tag,field,caller)
    γ=u->_model_curve_point(m,curve,u,caller)
    previous=γ(first(params));worst=0.0
    for u in Iterators.drop(params,1)
        point=γ(u)
        worst=max(worst,metric_edge_length(field,previous,point;
                                         entity=(2,tag)))
        previous=point
    end
    return worst
end

# Regrade-only adapter: the strict retained-boundary certificate is measured
# under `field`, but the lazy boundary grader only reads
# `options.inner_field`. When the integrand-graded discretization leaves an
# under-resolution remnant above the stricter max-sampled certificate,
# tightening the grading metric by `factor` draws proportionally more nodes
# from the same upstream placement law; the emitted boundary is then
# re-measured under the unchanged certificate field.
struct _MetricScaledAniso{F<:AbstractAnisoField} <: AbstractAnisoField
    input::F
    factor::Float64
end
metric_at(field::_MetricScaledAniso,x,y,z)=
    _metric_scale(metric_at(field.input,x,y,z),field.factor)
metric_at(field::_MetricScaledAniso,x,y,z,entity::Tuple{T,U}) where
        {T<:Integer,U<:Integer}=
    _metric_scale(metric_at(field.input,x,y,z,entity),field.factor)
field_value(field::_MetricScaledAniso,x,y,z)=
    metric_size(metric_at(field,x,y,z))
field_value(field::_MetricScaledAniso,x,y,z,entity::Tuple{T,U}) where
        {T<:Integer,U<:Integer}=
    metric_size(metric_at(field,x,y,z,entity))

# The certificate of a Curve shared by several metric faces, as one field:
# the tightest of the faces' scalar-context metrics at each point. It is the
# grading base when no tensor background is selected (`Mesh.Algorithm=1` on a
# face without a field, or with a scalar one): the face certificate then
# measures the Curve against the face's own isotropic size, and that size is
# what has to be tightened.
struct _MetricCertificateMin{V} <: AbstractAnisoField
    fields::V
end
function metric_at(field::_MetricCertificateMin,x,y,z)
    size=Inf
    for (_,certificate) in field.fields
        size=min(size,metric_size(metric_at(certificate,x,y,z)))
    end
    return isotropic_metric(size)
end
metric_at(field::_MetricCertificateMin,x,y,z,entity::Tuple{T,U}) where
        {T<:Integer,U<:Integer}=metric_at(field,x,y,z)
field_value(field::_MetricCertificateMin,x,y,z)=
    metric_size(metric_at(field,x,y,z))
field_value(field::_MetricCertificateMin,x,y,z,entity::Tuple{T,U}) where
        {T<:Integer,U<:Integer}=metric_size(metric_at(field,x,y,z))

# Grading field for the next attempt of a Curve whose emitted cells exceed a
# face certificate: the selected tensor background tightened by `scale`, or,
# when the selection is scalar or absent, the certificates themselves
# tightened by it. A certificate already carries lcFactor, which the grader
# applies again to its background field: divide it out (`lc_factor²`).
function _model_curve_tightened_grading(inner,cert_fields,scale::Float64,
                                        lc_factor::Float64=1.0)
    inner isa AbstractAnisoField && return _MetricScaledAniso(inner,scale)
    factor=isfinite(lc_factor) && lc_factor>0 ? lc_factor*lc_factor : 1.0
    return _MetricScaledAniso(_MetricCertificateMin(cert_fields),scale*factor)
end

# The faces' certificate metrics intersected, as one field.
struct _MetricCertificateIntersection{V} <: AbstractAnisoField
    fields::V
end
function metric_at(field::_MetricCertificateIntersection,x,y,z)
    local metric
    for (index,(face,certificate)) in enumerate(field.fields)
        current=metric_at(certificate,x,y,z,(2,face))
        metric=index==1 ? current : _gmsh_metric_intersection(metric,current)
    end
    return metric
end
metric_at(field::_MetricCertificateIntersection,x,y,z,entity::Tuple{T,U}) where
        {T<:Integer,U<:Integer}=metric_at(field,x,y,z)
field_value(field::_MetricCertificateIntersection,x,y,z)=
    metric_size(metric_at(field,x,y,z))
field_value(field::_MetricCertificateIntersection,x,y,z,entity::Tuple{T,U}) where
        {T<:Integer,U<:Integer}=metric_size(metric_at(field,x,y,z))

# A face metric bounded by Mesh.AnisoMax is not the background field the 1-D
# pass grades with, and the certificate loop's isotropic tightening crawled
# towards it (OCC unit square, h=(0.05,0.5), AnisoMax=2: eight attempts ended
# one ulp above the bound, 10 Lines where the face needs 11, and the surface
# rejected its boundary). Such a Curve is graded under its faces' metrics
# directly, as the producer grades its own Curves; `nothing` otherwise.
function _model_curve_bounded_grading(cert_fields,lc_factor::Float64)
    any(entry->entry[2] isa _MetricTangentAnisoBound,cert_fields) || return nothing
    return _metric_grading_field(_MetricCertificateIntersection(cert_fields),lc_factor)
end

# Whether `triangle_area(a,b,c)` is finite, and whether it is positive, without
# its value. A split point is admitted when each child cell has a positive
# area; the search for one on a razor cell tries candidates one ulp apart,
# whose children are too thin for `triangle_area` to certify in Float64, so
# it computed every such area in Rational{BigInt} arithmetic only to compare
# it with zero: a third of a run on a rectangle. The area is zero exactly
# when the three rows are collinear, which three exact `orient2` tests on the
# coordinate planes decide (filtered, like every predicate).
function _metric_area_sign(a,b,c)
    all(isfinite,a) && all(isfinite,b) && all(isfinite,c) || return false,false
    ux=b[1]-a[1];uy=b[2]-a[2];uz=b[3]-a[3]
    vx=c[1]-a[1];vy=c[2]-a[2];vz=c[3]-a[3]
    cx=uy*vz-uz*vy;cy=uz*vx-ux*vz;cz=ux*vy-uy*vx
    norm=hypot(cx,cy,cz)
    fast=0.5*norm
    # The certificate of `triangle_area`: the floating norm exceeds its
    # rounding bound, so the area it returns is `fast`, finite and positive.
    permanent=(abs(uy*vz)+abs(uz*vy))+(abs(uz*vx)+abs(ux*vz))+
              (abs(ux*vy)+abs(uy*vx))
    isfinite(fast) && fast>0 && isfinite(permanent) &&
        (permanent==0 || norm>16eps(Float64)*permanent) && return true,true
    if isfinite(fast) && fast<1e300 && isfinite(permanent)
        collinear=orient2((a[1],a[2]),(b[1],b[2]),(c[1],c[2]))==0 &&
                  orient2((a[2],a[3]),(b[2],b[3]),(c[2],c[3]))==0 &&
                  orient2((a[3],a[1]),(b[3],b[1]),(c[3],c[1]))==0
        # Collinear rows have area zero; any others a positive area no
        # larger than the finite floating estimate allows.
        return true,!collinear
    end
    area=triangle_area(a,b,c)
    return isfinite(area),area>0
end

# Regrade stale boundary Curves under the producer's certificate field — and
# under a progressively tightened metric while an under-resolution remnant
# persists — before the lower products are consumed. `input!==nothing`
# carries already-owned products and can never be regraded. Transfinite
# pins re-derive identical parameters under any field, so a stale pinned
# curve is left for the strict certificate to report rather than iterated.
function _metric_surface_boundary_grade!(m,tag,field,target,options,input,
                                         node_high_water,caller,
                                         allow_regrade::Bool)
    unfactored=_metric_grading_field(field,options.lc_factor)
    grading=unfactored;scale=1.0
    local authority,limit
    for _ in 1:8
        pinned=false
        # The higher-dimensional assembly emits boundary Curve products
        # before the Surface phase runs: their `curve_params` entries are
        # live transport sources and purging them desynchronizes emitted
        # node ownership. `allow_regrade=false` callers therefore consume
        # the stored discretization verbatim and let an under-resolved
        # remnant reject through the strict retained-boundary certificate.
        if allow_regrade && input===nothing
            for curve in _metric_surface_lower_curves(m,tag,caller)
                params=get(m.curve_params,curve,nothing)
                params===nothing && continue
                _metric_boundary_curve_stale(m,curve,params,tag,field,target,
                                             caller) || continue
                if haskey(m.meshing.transfinite_curves,curve)
                    pinned=true;continue
                end
                delete!(m.curve_params,curve)
                for dep in _model_curve_mesh_dependencies(m,curve)
                    delete!(m.curve_params,dep)
                end
            end
        end
        authority,limit=_gmsh_native_surface_lower_input(m,
            _mesh1d_options_with_inner_field(options,grading),input,
            node_high_water,caller)
        input!==nothing && return authority,limit
        pinned && return authority,limit
        allow_regrade || return authority,limit
        worst=0.0
        for curve in _metric_surface_lower_curves(m,tag,caller)
            params=get(m.curve_params,curve,nothing)
            params===nothing && continue
            worst=max(worst,_metric_boundary_curve_worst(m,curve,params,
                                                       tag,field,caller))
        end
        worst<=target && return authority,limit
        scale*=max((worst/target)^2,1.05)
        grading=_MetricScaledAniso(unfactored,scale)
    end
    return authority,limit
end

# ── shared certified metric refinement core ──────────────────────────────────
#
# The BAMG-like certified loop behind `Mesh.Algorithm=7`: a priority queue of
# metric-Delaunay Steiner insertions, conforming edge bisections and the
# razor/star repair family, followed by certified metric-flip and vertex
# dissolution sweeps. `chart` supplies the surface's parameter geometry:
#
#   chart.lift(u,v)                  — world position of a parametric point
#   chart.metric(u,v)                — pullback metric J'MJ at (u,v)
#   chart.split(pa,pb,wa,wb)         — canonical representable bisection
#   chart.candidates(pa,pb,wa,wb)    — dyadic+ULP fallback splits
#   chart.fan(polygon,cuv,coordinates) — world point for a cavity-fan Steiner
#
mutable struct _MetricCoreCounters
    live::Int
    node_max::UInt64
    cell_max::UInt64
end

# The planar producer's chart is the affine mean-Plane frame (a constant
# pullback); the OCC chart is the face's own non-affine parametrization with
# the Jacobian of `_occ_surface_d1`. `data` carries the initial triangulation
# state — unwrapped coordinates, parametric positions, cells, edge incidence
# and the retained boundary — and is refined in place; the return holds the
# surviving rows and the consumed label high waters.
function _metric_surface_refine_core(tag,field,target,node_limit,
        triangle_limit,caller,chart,data;local_adaptation::Bool=false)
    coordinates=data.coordinates;parameters=data.parameters;cells=data.cells
    incidence=data.incidence;boundary=data.boundary
    constraints=hasproperty(data,:constraints) ? data.constraints : nothing
    protected=constraints===nothing || isempty(constraints) ? boundary : union(boundary,constraints)
    local_sizes=local_adaptation && hasproperty(data,:local_sizes) ? data.local_sizes : nothing
    numbers=data.numbers;owners=data.owners;node_parameters=data.node_parameters
    retained=data.retained;birth_rows=data.birth_rows;labels=data.labels
    # Running counters live in one record: closures below assign them, and a
    # captured local that a closure assigns is a `Core.Box` (dynamic dispatch
    # and a heap object at every birth).
    counters=_MetricCoreCounters(length(cells),data.node_max,data.cell_max)
    # The two ends of a collapsed pole row are distinct vertices on the
    # cover but carry one actual Point UID. A natural face can instead carry
    # a boundary fiber certified from its analytic pole or constant control
    # row, with all rows owned by that Surface. A triangle spanning either is
    # a carrier of the UV domain and disappears in the final quotient. Its
    # children may keep that same collapsed edge; no other flat physical
    # triangle is admitted.
    collapsed_groups=hasproperty(data,:collapsed_groups) ? data.collapsed_groups : nothing
    pole_pair(a,b)=local_adaptation && isequal(coordinates[a],coordinates[b]) &&
        (retained[a] && retained[b] && owners[a][1]==0 &&
            owners[a]==owners[b] && numbers[a]==numbers[b] ||
         collapsed_groups!==nothing && get(collapsed_groups,a,0)>0 &&
            get(collapsed_groups,a,0)==get(collapsed_groups,b,0))
    # The metric length of an edge depends only on its two end rows, whose
    # coordinates never change, so it is evaluated once per ordered pair. The
    # sweeps below ask for the same edges again on every round (each ear of
    # every star, each diagonal of every flip): on a PostView tensor
    # background that was 64% of the run, 29,000 heap objects per triangle.
    edge_lengths=Dict{NTuple{2,Int32},Float64}()
    function score(edge)
        key=(Int32(edge[1]),Int32(edge[2]))
        known=get(edge_lengths,key,nothing)
        value=if known===nothing
            fresh=Float64(metric_edge_length(field,coordinates[edge[1]],
                coordinates[edge[2]];entity=(2,tag)))
            edge_lengths[key]=fresh
            fresh
        else
            known
        end
        if local_sizes!==nothing && !(minmax(edge...) in protected)
            a,b=edge;pa,pb=coordinates[a],coordinates[b]
            distance=hypot((pb[axis]-pa[axis] for axis in 1:3)...)
            # A split transports the edge's linearly interpolated scalar
            # size. Boundary extension remains attached to actual rows.
            h=local_sizes[a]/2+local_sizes[b]/2
            value=max(value,distance/h)
        end
        return value
    end
    alive=trues(length(cells))
    node_alive=trues(length(coordinates))
    heap=_EHeap();queued=Set{NTuple{2,Int32}}()
    function enqueue(edge)
        haskey(incidence,edge) && !(edge in queued) || return
        violation=score(edge)
        isfinite(violation) && violation>=0 || throw(ArgumentError(
            "$caller: edge metric must be finite and nonnegative"))
        if violation>target
            edge in boundary && throw(ArgumentError("$caller: retained boundary metric changed"))
            edge in protected && throw(ArgumentError("$caller: retained embedded Curve metric changed"))
            push!(queued,edge);_hpush!(heap,(violation,edge[1],edge[2]))
        end
    end
    for edge in sort!(collect(keys(incidence)));enqueue(edge);end
    positions=Dict{NTuple{3,Float64},Int32}()
    for (index,point) in enumerate(coordinates);positions[point]=Int32(index);end
    quotient=local_adaptation && length(positions)<length(coordinates)
    aliases=Set{NTuple{3,Float64}}()
    # Algorithm 7 runs no whole-sheet quotient certificate per operation, yet
    # its sheet welds seam and pole rows too: a new sheet edge whose two world
    # ends are those of another live edge gives the welded edge three or four
    # cells, and the closing certificate then rejects the whole Surface (OCC
    # torus and sphere at h=1.5 once vertex removal conserved the (u,v) area).
    # Gmsh's parametric collapse refuses the same configuration (a neighbour's
    # `_periodicCounterpart`, BDS.cpp). Every welded position's rows are fixed
    # boundary rows, so the groups are built once.
    alias_rows=Dict{NTuple{3,Float64},Vector{Int32}}()
    # The table already holds one representative of each position. Only
    # repeated rows need storage, even on a large sheet with a short seam.
    if length(positions)<length(coordinates)
        for (index,point) in enumerate(coordinates)
            representative=positions[point]
            index==representative && continue
            if quotient
                push!(aliases,point)
            else
                push!(get!(()->Int32[representative],alias_rows,point),Int32(index))
            end
        end
    end
    # Whether a new sheet edge (p,q) welds onto no other live edge: its ends
    # are distinct world points and no other representative pair is an edge.
    function seam_edge_ok(p,q)
        gp=get(alias_rows,coordinates[p],nothing)
        gq=get(alias_rows,coordinates[q],nothing)
        gp===nothing && gq===nothing && return true
        isequal(coordinates[p],coordinates[q]) && return false
        if gp===nothing
            for b in gq
                b!=q && haskey(incidence,minmax(p,b)) && return false
            end
        elseif gq===nothing
            for a in gp
                a!=p && haskey(incidence,minmax(a,q)) && return false
            end
        else
            for a in gp,b in gq
                (a==p && b==q) && continue
                haskey(incidence,minmax(a,b)) && return false
            end
        end
        return true
    end
    quotient_state=quotient ? _MetricQuotientState(coordinates,boundary) : nothing
    # One method, all arguments positional: a local function with optional
    # or keyword arguments is captured as a `Core.Box`.
    function quotient_safe(removed,added,future)
        if !quotient
            # Algorithm 7: every operation retriangulates a disk of the sheet,
            # so only its new edges can weld onto another one. A placeholder
            # row (a fan's future vertex) is a fresh, unwelded position.
            isempty(alias_rows) && return true
            for cell in added,(p,q) in _metric_surface_edges(cell)
                (p>0 && q>0) || continue
                haskey(incidence,minmax(p,q)) && continue
                seam_edge_ok(p,q) || return false
            end
            return true
        end
        any(column->any(row->coordinates[row] in aliases,cells[column]),removed) ||
            any(cell->any(row->row>0 && coordinates[row] in aliases,cell),added) ||
            return true
        return _metric_quotient_answer!(quotient_state::_MetricQuotientState,cells,
            alive,coordinates,aliases,boundary,removed,added,future)
    end
    # Dissolved vertex positions stay reserved so a later split cannot birth a
    # vertex back onto the exact razor site the repair just removed.
    retired=Set{NTuple{3,Float64}}()
    # On a curved chart the exact (u,v) winding certifies the side a cell's flat
    # world facet faces only while the cell is well shaped in the chart. Three
    # rows of one lattice latitude of a sphere — a (u,v) sliver whose `orient2`
    # sign is rounding noise — span a chord of that parallel facing into the
    # sphere (OCC sphere, h=0.3: one such cell, cosine -0.96 against the
    # outward normal), and a cell hanging from a pole row whose other corners
    # sit at different latitudes can turn over with a sound (u,v) triangle. A
    # cell born on a curved chart must therefore face the chart's own normal
    # du×dv, times the sheet winding `w`, at every corner where the chart is
    # regular; a pole or apex row (du×dv = 0) carries no direction. A facet of
    # zero area has no side to certify: the area certificates decide it.
    curved=hasproperty(chart,:normal)
    row_normals=NTuple{3,Float64}[]
    function row_normal(row)
        while length(row_normals)<row
            push!(row_normals,(NaN,NaN,NaN))
        end
        n=row_normals[row]
        isnan(n[1]) || return n
        uv=parameters[row]
        n=chart.normal(uv[1],uv[2])
        row_normals[row]=n
        return n
    end
    # The cosine between the facet normal and `w` times the chart normal at its
    # worst regular corner; Inf when nothing is certifiable.
    function facet_tilt(pa,pb,pc,na,nb,nc,w)
        n=_b3cross(_b3(pb,pa),_b3(pc,pa))
        area2=_b3dot(n,n)
        area2>0 || return Inf
        worst=Inf
        for corner in (na,nb,nc)
            size=_b3dot(corner,corner)
            (isfinite(size) && size>0) || continue
            worst=min(worst,w*_b3dot(n,corner)/sqrt(area2*size))
        end
        return worst
    end
    facet_faces(pa,pb,pc,na,nb,nc,w)=facet_tilt(pa,pb,pc,na,nb,nc,w)>0
    cell_tilt(cell,w)=facet_tilt(coordinates[cell[1]],coordinates[cell[2]],
        coordinates[cell[3]],row_normal(cell[1]),row_normal(cell[2]),
        row_normal(cell[3]),w)
    cell_faces(cell,w)=!curved || cell_tilt(cell,w)>0
    # Coarsening may also stand a facet up on the surface without turning it
    # over: a chord across a pole whose plane holds the axis, or three rows on
    # one geodesic (OCC sphere, h=1.5: a cell at cosine 0.0, the sphere belt a
    # sliver at 0.043). Such a facet covers no piece of the surface. The
    # metric flips and vertex removals may not tilt a cell past 60° (cosine
    # 0.5, an equilateral facet of side 1.5R on a sphere of radius R) unless a
    # cell they replace already leaned further.
    function coarsening_tilt_ok(old_columns,new_cells,w)
        curved || return true
        before=minimum(column->cell_tilt(cells[column],w),old_columns)
        after=minimum(cell->cell_tilt(cell,w),new_cells)
        return after>=min(0.5,before)
    end
    # Pullback metric at a parametric point. In the affine plane coordinates
    # J'MJ gives exactly the `metric_edge_length` of any in-plane chord, so
    # circumcenter and in-circle computations in (u,v) are the world tests on
    # lifted points; on an OCC face the same quadratic form is the local
    # tangent-space metric — evaluated pointwise through the chart, not a
    # constant frame.
    uv_metric(u,v)=chart.metric(u,v)
    # Metric circumcircle of a live cell under `metric` (a 2x2 pullback).
    # `_gmsh_sys2x2` hands back (0,0) on a degenerate solve, so the returned
    # center is re-certified by equal metric distance to all three corners.
    function uv_circumcircle(column,metric)
        cell=cells[column]
        pa,pb,pc=parameters[cell[1]],parameters[cell[2]],parameters[cell[3]]
        cc,r2=Mesh2D._gmsh_circumcenter_metric(pa,pb,pc,metric)
        (isfinite(cc[1]) && isfinite(cc[2]) && isfinite(r2) && r2>0) ||
            return nothing
        for corner in (pa,pb,pc)
            other=Mesh2D._gmsh_metric_distance2(cc,corner,metric)
            (isfinite(other) && abs(other-r2)<=1e-9*r2) || return nothing
        end
        return cc,r2
    end
    # Visibility walk to the live cell containing `q` in parameter space,
    # starting from cell `seed`. Every live cell carries the same winding `w`;
    # crossing the edge whose orientation disagrees advances the walk. Returns
    # `nothing` when `q` leaves the domain or the walk cannot converge.
    function uv_locate(seed,q,w)
        column=seed;seen=Set{Int}()
        while true
            column in seen && return nothing
            push!(seen,column)
            alive[column] || return nothing
            cell=cells[column]
            # Cross the edge whose Float64 signed area against `q` is most
            # violated — the steepest-descent visibility walk that resists
            # cycling on non-Delaunay intermediate triangulations. A violated
            # boundary edge only means `q` left the domain through it; another
            # violated edge with a live neighbour still advances the walk.
            best=0.0;next_column=0;crossed_boundary=false
            for index in 1:3
                u=cell[index];v=cell[mod1(index+1,3)]
                x1,y1=parameters[u];x2,y2=parameters[v]
                violation=-w*((x2-x1)*(q[2]-y1)-(y2-y1)*(q[1]-x1))
                (isfinite(violation) && violation>0) || continue
                nb=0
                for candidate in get(incidence,minmax(u,v),Int[])
                    candidate!=column && (nb=candidate)
                end
                nb==0 && (crossed_boundary=true;continue)
                violation>best && (best=violation;next_column=nb)
            end
            next_column!=0 && (column=next_column;continue)
            crossed_boundary && return nothing
            return column
        end
    end
    steiner_budget=Dict{NTuple{2,Int32},Int}()
    steiner_stats=[0,0]  # temporary diagnostic: attempts, commits
    steiner_fail=Dict{Symbol,Int}()
    # Commit one Bowyer-Watson insertion: flood the constant-local-metric
    # cavity from `home` through interior edges while neighbours' metric
    # circumcircles contain p, certify the disk and the retriangulated fan,
    # then apply the shared bookkeeping. Boundary edges carry one live cell,
    # so the flood can never leave the domain.
    function _metric_steiner_commit(p_uv,p_world,home,mp,w)
        cavity=Set{Int}(home);stack=Int[home]
        while !isempty(stack) && length(cavity)<=2048
            column=pop!(stack)
            for cav_edge in _metric_surface_edges(cells[column])
                minmax(cav_edge...) in protected && continue
                neighbours=get(incidence,minmax(cav_edge...),Int[])
                length(neighbours)==2 || continue
                for neighbour in neighbours
                    (neighbour in cavity || !alive[neighbour]) && continue
                    solved=uv_circumcircle(neighbour,mp)
                    solved===nothing && continue
                    Mesh2D._gmsh_metric_distance2(solved[1],p_uv,mp)<solved[2] ||
                        continue
                    push!(cavity,neighbour);push!(stack,neighbour)
                end
            end
        end
        (isempty(stack) && length(cavity)<=2048) || return false
        # Cavity perimeter: edges carried by exactly one cavity cell. The
        # cavity must be a topological disk — a degree-two single cycle.
        count_in=Dict{NTuple{2,Int32},Int}()
        for column in cavity
            for cav_edge in _metric_surface_edges(cells[column])
                key=minmax(cav_edge...)
                count_in[key]=get(count_in,key,0)+1
            end
        end
        perimeter=[key for (key,c) in count_in if c==1]
        isempty(perimeter) && (steiner_fail[:disk]=get(steiner_fail,:disk,0)+1;return false)
        adjacency=Dict{Int32,Vector{Int32}}()
        for (first,last) in perimeter
            push!(get!(()->Int32[],adjacency,first),last)
            push!(get!(()->Int32[],adjacency,last),first)
        end
        (length(adjacency)==length(perimeter) &&
            all(choices->length(choices)==2,values(adjacency))) || (steiner_fail[:disk]=get(steiner_fail,:disk,0)+1;return false)
        polygon=Int32[]
        start=perimeter[1][1];cur=start;prev=Int32(0)
        for _ in 1:length(perimeter)+1
            push!(polygon,cur)
            choices=adjacency[cur]
            nxt=choices[1]==prev ? choices[2] : choices[1]
            prev,cur=cur,nxt
            cur==start && break
        end
        (cur==start && length(polygon)==length(perimeter)) || (steiner_fail[:disk]=get(steiner_fail,:disk,0)+1;return false)
        # Orient the walk with the cavity winding, then p must see every
        # perimeter edge from the inside — the fan star-shaped certificate.
        shoelace=sum(parameters[polygon[index]][1]*
                     parameters[polygon[mod1(index+1,length(polygon))]][2]-
                     parameters[polygon[index]][2]*
                     parameters[polygon[mod1(index+1,length(polygon))]][1]
                     for index in 1:length(polygon))
        sign(shoelace)==w || reverse!(polygon)
        inset=Set(polygon)
        interior=Set{Int32}()
        for column in cavity
            for vertex in cells[column]
                vertex in inset || push!(interior,vertex)
            end
        end
        all(vertex->node_alive[vertex] && !retained[vertex],interior) ||
            (steiner_fail[:interior]=get(steiner_fail,:interior,0)+1;return false)
        for vertex in polygon
            Mesh2D._gmsh_metric_distance2(p_uv,parameters[vertex],mp)>
                (0.02*target)^2 || (steiner_fail[:close]=get(steiner_fail,:close,0)+1;return false)
        end
        newcells=NTuple{3,Int32}[]
        p_normal=curved ? chart.normal(p_uv[1],p_uv[2]) : (0.0,0.0,0.0)
        for index in 1:length(polygon)
            u=polygon[index];v=polygon[mod1(index+1,length(polygon))]
            orient2(parameters[u],parameters[v],p_uv)==w || (steiner_fail[:star]=get(steiner_fail,:star,0)+1;return false)
            area=triangle_area(coordinates[u],coordinates[v],p_world)
            (isfinite(area) && area>0) || (steiner_fail[:star]=get(steiner_fail,:star,0)+1;return false)
            curved && !facet_faces(coordinates[u],coordinates[v],p_world,
                row_normal(u),row_normal(v),p_normal,w) &&
                (steiner_fail[:fold]=get(steiner_fail,:fold,0)+1;return false)
            push!(newcells,(u,v,Int32(-1)))
        end
        _metric_preserves_constraints(cells,cavity,newcells,constraints) || return false
        # No surviving live vertex may land strictly inside a new cell; the
        # cavity's own interior vertices are dying with it.
        near=Set{Int32}(polygon)
        for column in cavity
            for vertex in cells[column];push!(near,vertex);end
        end
        for column in cavity
            for cav_edge in _metric_surface_edges(cells[column])
                for neighbour in get(incidence,minmax(cav_edge...),Int[])
                    alive[neighbour] && !(neighbour in cavity) || continue
                    for vertex in cells[neighbour];push!(near,vertex);end
                end
            end
        end
        setdiff!(near,interior)
        for child in newcells
            c1,c2=child[1],child[2]
            for wtest in near
                (wtest==c1 || wtest==c2) && continue
                pw=parameters[wtest]
                o1=orient2(parameters[c1],parameters[c2],pw)
                o2=orient2(parameters[c2],p_uv,pw)
                o3=orient2(p_uv,parameters[c1],pw)
                (o1==w && o2==w && o3==w) && (steiner_fail[:inside]=get(steiner_fail,:inside,0)+1;return false)
                # Strictly on a fan edge is no better than strictly inside:
                # the new edge would carry a T-junction vertex it cannot
                # express, so reject rather than emit a nonmanifold cell.
                for (o,(s,e)) in ((o1,(parameters[c1],parameters[c2])),
                                  (o2,(parameters[c2],p_uv)),
                                  (o3,(p_uv,parameters[c1])))
                    o==0 || continue
                    (min(s[1],e[1])<=pw[1]<=max(s[1],e[1]) &&
                     min(s[2],e[2])<=pw[2]<=max(s[2],e[2])) && (steiner_fail[:onedge]=get(steiner_fail,:onedge,0)+1;return false)
                end
            end
        end
        (length(coordinates)-length(interior)<node_limit &&
            counters.live-length(cavity)+length(newcells)<=triangle_limit) ||
            (steiner_fail[:limit]=get(steiner_fail,:limit,0)+1;return false)
        next_node=_metric_surface_birth(counters.node_max,1,caller,"node")
        next_cell=_metric_surface_birth(counters.cell_max,length(newcells),
                                        caller,"cell")
        row=Int32(length(coordinates)+1)
        push!(coordinates,p_world);push!(parameters,p_uv)
        positions[p_world]=row
        push!(numbers,next_node);push!(owners,(2,Int32(tag)))
        push!(node_parameters,NodeParameter(p_uv[1],p_uv[2]))
        push!(retained,false);push!(birth_rows,row);push!(node_alive,true)
        counters.node_max=next_node
        for column in cavity
            alive[column]=false
            for old_edge in _metric_surface_edges(cells[column])
                key=minmax(old_edge...)
                filter!(!=(column),incidence[key])
                isempty(incidence[key]) && delete!(incidence,key)
            end
        end
        new_edges=Set{NTuple{2,Int32}}()
        for child in newcells
            born=(child[1],child[2],row)
            push!(cells,born);push!(alive,true)
            counters.cell_max+=UInt64(1);push!(labels,counters.cell_max)
            for child_edge in _metric_surface_edges(born)
                key=minmax(child_edge...)
                push!(get!(()->Int[],incidence,key),length(cells))
                push!(new_edges,key)
            end
        end
        counters.cell_max==next_cell ||
            error("$caller: internal cell birth count mismatch")
        for vertex in interior
            node_alive[vertex]=false
            push!(retired,coordinates[vertex])
            delete!(positions,coordinates[vertex])
        end
        counters.live+=length(newcells)-length(cavity)
        for new_edge in sort!(collect(new_edges));enqueue(new_edge);end
        return true
    end
    # Metric-Delaunay Steiner insertion. Conforming midpoint bisection can
    # only shorten edges — it can never reorient connectivity onto the metric
    # ellipse — so under strongly anisotropic fields every direction collapses
    # toward h_min and the fill overshoots the prescribed triangle count by
    # tens of times. The upstream remedy is an anisotropic Delaunay
    # construction; here the worst violating edge's incident cells nominate a
    # Steiner point at their metric circumcenter, inserted through an
    # anisotropic Bowyer-Watson cavity under the constant local metric at the
    # point. The commit keeps every certificate of the split path:
    # the perimeter — including every retained boundary edge — survives
    # verbatim as fan edges, each fan cell carries the cavity winding and a
    # positive physical area, no surviving live vertex lands strictly inside
    # a fan cell, cavity-interior vertices are non-retained and dissolve like
    # the razor repair, and the birth is a distinct representable position.
    # Any failed check falls through to the certified midpoint split.
    function _metric_insert_steiner(sides,hits)
        length(sides)==2 || return false
        (f1,l1,o1),(f2,l2,o2)=sides
        o1!=o2 || return false
        (f2,l2)==(l1,f1) || return false
        w=orient2(parameters[f1],parameters[l1],parameters[o1])
        (isfinite(w) && w!=0 &&
         orient2(parameters[f2],parameters[l2],parameters[o2])==w) ||
            return false
        # Candidate insertion points are the incident cells' metric
        # circumcenters, worst first. An outside center is the usual case for
        # a metric-obtuse violating cell — locate the containing cell by a
        # parameter-space visibility walk and let the cavity flood reach the
        # popped edge's cells when the metric says they belong.
        for column in sort!(collect(hits);by=column->begin
                cell=cells[column]
                pa,pb,pc=parameters[cell[1]],parameters[cell[2]],parameters[cell[3]]
                centroid=((pa[1]+pb[1]+pc[1])/3,(pa[2]+pb[2]+pc[2])/3)
                solved=uv_circumcircle(column,
                    uv_metric(centroid[1],centroid[2]))
                solved===nothing ? 0.0 : solved[2]
            end,rev=true)
            cell=cells[column]
            pa,pb,pc=parameters[cell[1]],parameters[cell[2]],parameters[cell[3]]
            centroid=((pa[1]+pb[1]+pc[1])/3,(pa[2]+pb[2]+pc[2])/3)
            solved=uv_circumcircle(column,
                uv_metric(centroid[1],centroid[2]))
            solved===nothing && (steiner_fail[:cc]=get(steiner_fail,:cc,0)+1;continue)
            p_uv,_=solved
            p_world=chart.lift(p_uv[1],p_uv[2])
            (haskey(positions,p_world) || p_world in retired) && (steiner_fail[:dup]=get(steiner_fail,:dup,0)+1;continue)
            home=uv_locate(column,p_uv,w)
            home===nothing && (steiner_fail[:locate]=get(steiner_fail,:locate,0)+1;continue)
            mp=uv_metric(p_uv[1],p_uv[2])
            _metric_steiner_commit(p_uv,p_world,home,mp,w) && return true
        end
        return false
    end
    function _metric_steiner_attempt(sides,hits)
        steiner_stats[1]+=1
        ok=_metric_insert_steiner(sides,hits)
        ok && (steiner_stats[2]+=1)
        return ok
    end
    deferred=Set{NTuple{2,Int32}}()
    edge_deferrals=Dict{NTuple{2,Int32},Int}()
    deferred_signature=Dict{NTuple{2,Int32},NTuple{2,NTuple{3,Int32}}}()
    retried_stars=Set{Tuple{NTuple{2,Int32},NTuple{2,NTuple{3,Int32}}}}()
    edge_star_retries=Dict{NTuple{2,Int32},Int}()
    star_signature(first,second)=minmax(_model_projection_face_key(first),
                                         _model_projection_face_key(second))
    while !isempty(heap.d) || !isempty(deferred)
        if isempty(heap.d)
            # Letting neighboring refinement change a deferred edge's star is
            # what the bounded deferral below buys; re-queue every stalled
            # edge in one pass so the loop either progresses or exhausts the
            # per-edge budgets and reports the certificate that remains.
            for stalled in sort!(collect(deferred))
                delete!(deferred,stalled);push!(queued,stalled)
                _hpush!(heap,(score(stalled),stalled[1],stalled[2]))
            end
        end
        _,a,b=_hpop!(heap);edge=(a,b);delete!(queued,edge)
        haskey(incidence,edge) || continue
        score(edge)>target || continue
        hits=copy(incidence[edge]);length(hits)==2 || throw(ArgumentError(
            "$caller: metric refinement would split an owned lower boundary"))
        length(coordinates)<node_limit && counters.live+length(hits)<=triangle_limit ||
            throw(ArgumentError("$caller: metric refinement exceeds max_nodes or max_triangles"))
        sides=[begin
            cell=cells[column]
            slot=only(index for index in 1:3 if
                minmax(cell[index],cell[mod1(index+1,3)])==edge)
            (cell[slot],cell[mod1(slot+1,3)],cell[mod1(slot+2,3)])
        end for column in hits]
        # Prefer a metric-Delaunay Steiner insertion over splitting: the
        # cavity commit above carries the same certificates while building
        # the connectivity the metric actually prescribes. The per-edge
        # budget keeps an unresolvable edge on the certified split path.
        if !local_adaptation && get(steiner_budget,edge,0)<2
            steiner_budget[edge]=get(steiner_budget,edge,0)+1
            if _metric_steiner_attempt(sides,hits)
                # The insertion point can land outside this edge's star — the
                # popped edge then survives its pop and must go back on the
                # queue rather than escape the certificate.
                enqueue(edge)
                continue
            end
        end
        # A split point is admissible when every incident cell keeps both
        # exact-orientation children and a representable physical area — the
        # certificate the canonical midpoint is checked against below.
        # The children halve their parent in (u,v), so neither is a sliver of
        # a sound parent: the facet certificate of `facet_faces` is not asked
        # (a coarse cone cell spanning half the surface is as upright as its
        # children, and refusing them left MeshAdapt no split point at all).
        function admissible(point,point_uv)
            for (first,last,other) in sides
                winding=orient2(parameters[first],parameters[last],parameters[other])
                first_child=orient2(parameters[first],point_uv,parameters[other])
                second_child=orient2(point_uv,parameters[last],parameters[other])
                isfinite(winding) && isfinite(first_child) && isfinite(second_child) &&
                    winding!=0 && sign(first_child)==sign(winding) &&
                    sign(second_child)==sign(winding) || return false
                finite1,positive1=_metric_area_sign(coordinates[first],point,
                                                    coordinates[other])
                finite2,positive2=_metric_area_sign(point,coordinates[last],
                                                    coordinates[other])
                finite1 && (positive1 || pole_pair(first,other)) &&
                    finite2 && (positive2 || pole_pair(last,other)) || return false
            end
            return true
        end
        midpoint,uv=chart.split(parameters[a],parameters[b],
                                coordinates[a],coordinates[b])
        splitpoint=midpoint;split_uv=uv
        if haskey(positions,midpoint) || midpoint in retired ||
               !admissible(midpoint,uv)
            # On a near-degenerate Float64 lattice the canonical split point
            # can land on an existing vertex or produce razor children even
            # when the parents are nondegenerate — the same representability
            # failure the volumetric kernel's `fallback_split_point`
            # (refine_to_size, Mesh3D.jl) resolves. The chart searches dyadic
            # positions near 1/2 with widening ULP shifts — on the world
            # chord for a plane, in (u,v) for a curved patch — and the core
            # keeps the most balanced admissible candidate; the certificate
            # itself is unchanged.
            found=nothing;found_score=nothing
            for (point,point_uv,candidate) in chart.candidates(
                    parameters[a],parameters[b],coordinates[a],coordinates[b])
                haskey(positions,point)&&continue
                point in retired && continue
                admissible(point,point_uv)||continue
                (found_score===nothing||candidate<found_score)&&
                    (found=(point,point_uv);found_score=candidate)
            end
            if found===nothing
                # When no representable split point exists — razor parent
                # cells make every on-edge child flat or inverted — a 2-2
                # diagonal flip is the same edge-star retriangulation the
                # volumetric kernel applies (`retriangulate_edge!`): swap the
                # diagonal (a,b) of quad (a,o1,b,o2) for (o1,o2), removing the
                # unresolvable edge outright. The flip is itself certified:
                # both incident cells must share one consistent winding with
                # opposite edge traversal, the new diagonal must not already
                # exist, and both children must pass the same orientation and
                # physical-area certificates as a split. Perimeter edges —
                # including every boundary edge — are retained verbatim.
                function try_flip()
                    length(sides)==2 || return false
                    (f1,l1,o1),(f2,l2,o2)=sides
                    o1!=o2 || return false
                    (f2,l2)==(l1,f1) || return false
                    haskey(incidence,minmax(o1,o2)) && return false
                    # On a strip only one ULP wide, neither diagonal may
                    # admit a split. Recreating an already attempted pair
                    # would skip the remaining certified cavity repairs.
                    otherstar=(minmax(o1,o2),star_signature((f1,o2,o1),(o2,l1,o1)))
                    otherstar in retried_stars && return false
                    w1=orient2(parameters[f1],parameters[l1],parameters[o1])
                    w2=orient2(parameters[f2],parameters[l2],parameters[o2])
                    (isfinite(w1) && isfinite(w2) && w1!=0 && w1==w2) ||
                        return false
                    orient2(parameters[f1],parameters[o2],parameters[o1])==w1 &&
                        orient2(parameters[o2],parameters[l1],parameters[o1])==w1 ||
                        return false
                    area1=triangle_area(coordinates[f1],coordinates[o2],coordinates[o1])
                    area2=triangle_area(coordinates[o2],coordinates[l1],coordinates[o1])
                    (isfinite(area1) && area1>0 &&
                     isfinite(area2) && area2>0) || return false
                    cell_faces((f1,o2,o1),w1) && cell_faces((o2,l1,o1),w1) ||
                        return false
                    _metric_preserves_constraints(cells,hits,
                        ((f1,o2,o1),(o2,l1,o1)),constraints) || return false
                    quotient_safe(hits,((f1,o2,o1),(o2,l1,o1)),nothing) || return false
                    _metric_surface_birth(counters.cell_max,2,caller,"cell")
                    for column in hits
                        alive[column]=false
                        for old_edge in _metric_surface_edges(cells[column])
                            key=minmax(old_edge...)
                            filter!(!=(column),incidence[key])
                            isempty(incidence[key]) && delete!(incidence,key)
                        end
                    end
                    new_edges=Set{NTuple{2,Int32}}()
                    for child in ((f1,o2,o1),(o2,l1,o1))
                        push!(cells,child);push!(alive,true)
                        counters.cell_max+=UInt64(1);push!(labels,counters.cell_max)
                        for child_edge in _metric_surface_edges(child)
                            key=minmax(child_edge...)
                            push!(get!(()->Int[],incidence,key),length(cells))
                            push!(new_edges,key)
                        end
                    end
                    for new_edge in sort!(collect(new_edges));enqueue(new_edge);end
                    return true
                end
                # The razor-chain signature is an encroached edge: a vertex
                # folded onto the segment interior, so every representable
                # midpoint lands inside an existing flat cell's footprint and
                # no diagonal flip exists. The certified repair is splitting
                # the edge at the encroaching vertex itself — the flat cell
                # folded over the edge is absorbed (its two short edges are
                # exactly the subdivided path), while every other side still
                # contributes its pair of children. The retriangulation is
                # fully simulated before commit: children keep the parent
                # winding and a positive physical area, every affected edge
                # ends deleted, on its one retained boundary cell, or
                # manifold with opposite-side apices, and no neighbouring
                # vertex lands strictly inside a child.
                function try_split_at_vertex()
                    length(sides)==2 || return false
                    (f1,l1,o1),(f2,l2,o2)=sides
                    pa=parameters[a];pb=parameters[b]
                    seglen2=sum((coordinates[b][i]-coordinates[a][i])^2
                                for i in 1:3)
                    for v in (o2,o1)
                        (v==a || v==b) && continue
                        pv=parameters[v]
                        orient2(pa,pb,pv)==0 || triangle_area(
                            coordinates[a],coordinates[b],
                            coordinates[v])<=1e-6seglen2 || continue
                        all(i->min(pa[i],pb[i])<=pv[i]<=max(pa[i],pb[i]),
                            1:2) || continue
                        newcells=NTuple{3,Int32}[];ok=true
                        for (first,last,other) in sides
                            # The apex-on-edge cell is the absorbed flat.
                            other==v && continue
                            w0=orient2(parameters[first],parameters[last],
                                       parameters[other])
                            w0!=0 || (ok=false;break)
                            for child in ((first,v,other),(v,last,other))
                                orient2(parameters[child[1]],
                                        parameters[child[2]],
                                        parameters[child[3]])==w0 ||
                                    (ok=false;break)
                                area=triangle_area(coordinates[child[1]],
                                    coordinates[child[2]],coordinates[child[3]])
                                (isfinite(area) && area>0) || (ok=false;break)
                                cell_faces(child,w0) || (ok=false;break)
                                push!(newcells,child)
                            end
                            ok || break
                        end
                        (ok && !isempty(newcells)) || continue
                        delta=Dict{NTuple{2,Int32},Int}()
                        for column in hits
                            for old_edge in _metric_surface_edges(cells[column])
                                key=minmax(old_edge...)
                                delta[key]=get(delta,key,0)-1
                            end
                        end
                        for child in newcells
                            for child_edge in _metric_surface_edges(child)
                                key=minmax(child_edge...)
                                delta[key]=get(delta,key,0)+1
                            end
                        end
                        _metric_preserves_constraints(cells,hits,newcells,constraints) || continue
                        quotient_safe(hits,newcells,nothing) || continue
                        all(keys(delta)) do key
                            final=length(get(incidence,key,Int[]))+delta[key]
                            final==0 ||
                                (key in boundary ? final==1 : final==2)
                        end || continue
                        # A reused path edge pairs each new child with one
                        # pre-existing partner; their apices must sit on
                        # opposite sides of the edge (or on it).
                        manifold=true
                        for key in (minmax(a,v),minmax(b,v))
                            haskey(delta,key) || continue
                            for column in get(incidence,key,Int[])
                                column in hits && continue
                                cell=cells[column]
                                apex=only(c for c in cell if
                                          c!=key[1] && c!=key[2])
                                side_old=orient2(parameters[key[1]],
                                    parameters[key[2]],parameters[apex])
                                for child in newcells
                                    (key[1] in child && key[2] in child) ||
                                        continue
                                    apex_new=only(c for c in child if
                                                  c!=key[1] && c!=key[2])
                                    side_new=orient2(parameters[key[1]],
                                        parameters[key[2]],parameters[apex_new])
                                    (side_old==0 || side_new==0 ||
                                     side_old!=side_new) ||
                                        (manifold=false;break)
                                end
                                manifold || break
                            end
                            manifold || break
                        end
                        manifold || continue
                        # No live vertex may land strictly inside a child;
                        # the union of the stars of a, b and v bounds the
                        # overlap check locally.
                        near=Set{Int32}((a,b,v,o1,o2))
                        for index in eachindex(cells,alive)
                            alive[index] || continue
                            cell=cells[index]
                            (cell[1] in near || cell[2] in near ||
                             cell[3] in near) || continue
                            push!(near,cell[1]);push!(near,cell[2])
                            push!(near,cell[3])
                        end
                        inside=false
                        for child in newcells
                            c1,c2,c3=child
                            wc=orient2(parameters[c1],parameters[c2],
                                       parameters[c3])
                            wc!=0 || (inside=true;break)
                            for wtest in near
                                (wtest==c1 || wtest==c2 || wtest==c3) &&
                                    continue
                                orient2(parameters[c1],parameters[c2],
                                        parameters[wtest])==wc &&
                                orient2(parameters[c2],parameters[c3],
                                        parameters[wtest])==wc &&
                                orient2(parameters[c3],parameters[c1],
                                        parameters[wtest])==wc ||
                                    continue
                                inside=true;break
                            end
                            inside && break
                        end
                        inside && continue
                        _metric_surface_birth(counters.cell_max,length(newcells),
                                              caller,"cell")
                        for column in hits
                            alive[column]=false
                            for old_edge in _metric_surface_edges(cells[column])
                                key=minmax(old_edge...)
                                filter!(!=(column),incidence[key])
                                isempty(incidence[key]) &&
                                    delete!(incidence,key)
                            end
                        end
                        new_edges=Set{NTuple{2,Int32}}()
                        for child in newcells
                            push!(cells,child);push!(alive,true)
                            counters.cell_max+=UInt64(1);push!(labels,counters.cell_max)
                            for child_edge in _metric_surface_edges(child)
                                key=minmax(child_edge...)
                                push!(get!(()->Int[],incidence,key),
                                      length(cells))
                                push!(new_edges,key)
                            end
                        end
                        counters.live+=length(newcells)-length(hits)
                        for new_edge in sort!(collect(new_edges))
                            enqueue(new_edge)
                        end
                        return true
                    end
                    return false
                end
                # A razor failure is rarely local to one vertex: the rail is
                # a connected cluster of sliver cells, and removing a single
                # vertex just lets refinement re-birth the same site. The
                # certified repair is a cavity dissolution: flood-fill the
                # razor cluster, take one ring of healthy neighbours so the
                # cavity polygon carries real area, then re-triangulate the
                # polygon from its boundary vertices alone. Polygon vertices
                # — including every retained and boundary vertex — survive
                # verbatim; only razor-interior born vertices die, which is
                # exactly what prevents the removal/rebirth cycle. The whole
                # retriangulation is simulated before commit: the cavity must
                # be a topological disk, interior vertices must be live and
                # non-retained, every ear keeps the cavity winding and a
                # positive physical area, no diagonal may belong to a live
                # cell outside the cavity, and no live vertex may land
                # strictly inside a new cell.
                function try_dissolve_cavity()
                    length(sides)==2 || return false
                    cell_area(column)=begin
                        cell=cells[column]
                        triangle_area(coordinates[cell[1]],coordinates[cell[2]],
                                      coordinates[cell[3]])
                    end
                    cell_span(column)=begin
                        cell=cells[column]
                        maximum(sum((coordinates[cell[mod1(index+1,3)]][axis]-
                                     coordinates[cell[index]][axis])^2
                                    for axis in 1:3) for index in 1:3)
                    end
                    cluster=Set{Int}(hits);stack=collect(hits)
                    while !isempty(stack) && length(cluster)<=96
                        column=pop!(stack)
                        for cavity_edge in _metric_surface_edges(cells[column])
                            key=minmax(cavity_edge...)
                            key in protected && continue
                            for neighbour in get(incidence,key,Int[])
                                (neighbour in cluster || !alive[neighbour]) &&
                                    continue
                                cell_area(neighbour)<=1e-10cell_span(neighbour) ||
                                    continue
                                push!(cluster,neighbour);push!(stack,neighbour)
                            end
                        end
                    end
                    isempty(stack) || return false
                    # Grow rings until the perimeter polygon carries real
                    # width — a razor cluster's first ring is often still on
                    # the rail — but never past the cap.
                    cavity=Set{Int}(cluster);ring=Set{Int}(cluster)
                    for _ in 1:4
                        next_ring=Set{Int}()
                        for column in ring
                            for cavity_edge in _metric_surface_edges(
                                    cells[column])
                                key=minmax(cavity_edge...)
                                key in protected && continue
                                for neighbour in get(incidence,key,Int[])
                                    (neighbour in cavity ||
                                     !alive[neighbour]) && continue
                                    push!(next_ring,neighbour)
                                    push!(cavity,neighbour)
                                end
                            end
                        end
                        isempty(next_ring) && break
                        length(cavity)>192 &&
                            return false
                        ring=next_ring
                        span=maximum(cell_span(column) for column in cluster)
                        width=maximum(cell_area(column) for column in cavity)
                        width>1e-6span && break
                    end
                    length(cavity)<=192 ||
                        return false
                    # Cavity perimeter: edges carried by exactly one cavity
                    # cell (mesh-boundary perimeter edges included).
                    count_in=Dict{NTuple{2,Int32},Int}()
                    for column in cavity
                        for cavity_edge in _metric_surface_edges(cells[column])
                            key=minmax(cavity_edge...)
                            count_in[key]=get(count_in,key,0)+1
                        end
                    end
                    perimeter=[key for (key,hits_in) in count_in if hits_in==1]
                    # A disk cavity's perimeter has degree two everywhere.
                    adjacency=Dict{Int32,Vector{Int32}}()
                    for (first,last) in perimeter
                        push!(get!(()->Int32[],adjacency,first),last)
                        push!(get!(()->Int32[],adjacency,last),first)
                    end
                    (length(adjacency)==length(perimeter) &&
                        all(choices->length(choices)==2,
                            values(adjacency))) || return false
                    # Walk the single cycle; reject multicavities.
                    polygon=Int32[]
                    start=perimeter[1][1];cur=start;prev=Int32(0)
                    for _ in 1:length(perimeter)+1
                        push!(polygon,cur)
                        choices=adjacency[cur]
                        nxt=choices[1]==prev ? choices[2] : choices[1]
                        prev,cur=cur,nxt
                        cur==start && break
                    end
                    (cur==start && length(polygon)==length(perimeter)) ||
                        return false
                    length(polygon)<=96 || return false
                    inset=Set(polygon)
                    interior=Set{Int32}()
                    for column in cavity
                        for vertex in cells[column]
                            vertex in inset || push!(interior,vertex)
                        end
                    end
                    all(vertex->node_alive[vertex] && !retained[vertex],
                        interior) || return false
                    # Orient the walk with the cavity winding.
                    seed=cells[first(cavity)]
                    w=orient2(parameters[seed[1]],parameters[seed[2]],
                              parameters[seed[3]])
                    w!=0 || return false
                    shoelace=sum(parameters[polygon[index]][1]*
                                 parameters[polygon[mod1(index+1,
                                 length(polygon))]][2]-
                                 parameters[polygon[index]][2]*
                                 parameters[polygon[mod1(index+1,
                                 length(polygon))]][1]
                                 for index in 1:length(polygon))
                    sign(shoelace)==w || reverse!(polygon)
                    newcells=NTuple{3,Int32}[];ear_ok=true
                    remaining=collect(polygon)
                    while length(remaining)>3
                        m=length(remaining);best=0;best_area=-Inf
                        for index in 1:m
                            prev=remaining[mod1(index-1,m)]
                            vtx=remaining[index]
                            nxtv=remaining[mod1(index+1,m)]
                            orient2(parameters[prev],parameters[vtx],
                                    parameters[nxtv])==w || continue
                            area=triangle_area(coordinates[prev],
                                coordinates[vtx],coordinates[nxtv])
                            (isfinite(area) && area>0) || continue
                            cell_faces((prev,vtx,nxtv),w) || continue
                            any(k->k!=mod1(index-1,m) && k!=index &&
                                    k!=mod1(index+1,m) &&
                                    begin
                                        q=parameters[remaining[k]]
                                        orient2(parameters[prev],
                                                parameters[vtx],q)==w &&
                                        orient2(parameters[vtx],
                                                parameters[nxtv],q)==w &&
                                        orient2(parameters[nxtv],
                                                parameters[prev],q)==w
                                    end,1:m) && continue
                            diagonal=minmax(prev,nxtv)
                            any(column->!(column in cavity),
                                get(incidence,diagonal,Int[])) && continue
                            area>best_area && (best=index;best_area=area)
                        end
                        best==0 && (ear_ok=false;break)
                        index=best
                        prev=remaining[mod1(index-1,m)]
                        vtx=remaining[index]
                        nxtv=remaining[mod1(index+1,m)]
                        push!(newcells,(prev,vtx,nxtv))
                        deleteat!(remaining,index)
                    end
                    if ear_ok
                        prev,vtx,nxtv=remaining
                        area=triangle_area(coordinates[prev],coordinates[vtx],
                                           coordinates[nxtv])
                        ear_ok=orient2(parameters[prev],parameters[vtx],
                                       parameters[nxtv])==w &&
                               isfinite(area) && area>0 &&
                               cell_faces((prev,vtx,nxtv),w)
                        ear_ok && push!(newcells,(prev,vtx,nxtv))
                    end
                    # When the zigzag perimeter admits no ear, fall back to a
                    # centroid fan: one Steiner vertex on the rail midline
                    # still gives every fan cell the ring's real width.
                    # The chart resolves the fan vertex — on a plane the
                    # world centroid and the parameter centroid coincide,
                    # while a curved patch lifts the uv centroid.
                    steiner=nothing
                    if !ear_ok
                        empty!(newcells)
                        nump=length(polygon)
                        cuv=(sum(parameters[v][1] for v in polygon)/nump,
                             sum(parameters[v][2] for v in polygon)/nump)
                        cxyz=chart.fan(polygon,cuv,coordinates)
                        (haskey(positions,cxyz) || cxyz in retired) &&
                            return false
                        fan=NTuple{3,Int32}[];fan_ok=true
                        c_normal=curved ? chart.normal(cuv[1],cuv[2]) : (0.0,0.0,0.0)
                        for index in 1:nump
                            first=polygon[index]
                            last=polygon[mod1(index+1,nump)]
                            orient2(parameters[first],parameters[last],
                                    cuv)==w || (fan_ok=false;break)
                            area=triangle_area(coordinates[first],
                                coordinates[last],cxyz)
                            (isfinite(area) && area>0) || (fan_ok=false;break)
                            curved && !facet_faces(coordinates[first],
                                coordinates[last],cxyz,row_normal(first),
                                row_normal(last),c_normal,w) && (fan_ok=false;break)
                            push!(fan,(first,last,Int32(-1)))
                        end
                        fan_ok || return false
                        steiner=(cxyz,cuv);newcells=fan
                    end
                    # No surviving live vertex may sit strictly inside a new
                    # cell; the cavity's own interior vertices are dying.
                    near=Set{Int32}(polygon)
                    for column in cavity
                        for vertex in cells[column];push!(near,vertex);end
                    end
                    for column in cavity
                        for cavity_edge in _metric_surface_edges(cells[column])
                            for neighbour in get(incidence,
                                               minmax(cavity_edge...),Int[])
                                alive[neighbour] && !(neighbour in cavity) ||
                                    continue
                                for vertex in cells[neighbour]
                                    push!(near,vertex)
                                end
                            end
                        end
                    end
                    setdiff!(near,interior)
                    vertex_uv=(vertex)->vertex<0 ? steiner[2] : parameters[vertex]
                    for child in newcells
                        c1,c2,c3=child
                        for wtest in near
                            (wtest==c1 || wtest==c2 || wtest==c3) && continue
                            orient2(vertex_uv(c1),vertex_uv(c2),
                                    parameters[wtest])==w &&
                            orient2(vertex_uv(c2),vertex_uv(c3),
                                    parameters[wtest])==w &&
                            orient2(vertex_uv(c3),vertex_uv(c1),
                                    parameters[wtest])==w || continue
                            return false
                        end
                    end
                    # Commit. A fan first births its Steiner vertex, then the
                    # placeholder resolves to the new row.
                    _metric_preserves_constraints(cells,cavity,newcells,constraints) || return false
                    quotient_safe(cavity,newcells,
                        steiner===nothing ? nothing : steiner[1]) || return false
                    steiner===nothing ||
                        (_metric_surface_birth(counters.node_max,1,caller,"node"))
                    _metric_surface_birth(counters.cell_max,length(newcells),
                                          caller,"cell")
                    if steiner!==nothing
                        cxyz,cuv=steiner
                        row=Int32(length(coordinates)+1)
                        next_node=_metric_surface_birth(counters.node_max,1,caller,
                                                      "node")
                        push!(coordinates,cxyz);push!(parameters,cuv)
                        local_sizes===nothing || push!(local_sizes,
                            minimum(local_sizes[vertex] for column in cavity for vertex in cells[column]))
                        positions[cxyz]=row
                        push!(numbers,next_node)
                        push!(owners,(2,Int32(tag)))
                        push!(node_parameters,NodeParameter(cuv[1],cuv[2]))
                        push!(retained,false);push!(birth_rows,row)
                        push!(node_alive,true);counters.node_max=next_node
                        newcells=NTuple{3,Int32}[
                            (cell[1],cell[2],row) for cell in newcells]
                    end
                    for column in cavity
                        alive[column]=false
                        for old_edge in _metric_surface_edges(cells[column])
                            key=minmax(old_edge...)
                            filter!(!=(column),incidence[key])
                            isempty(incidence[key]) && delete!(incidence,key)
                        end
                    end
                    new_edges=Set{NTuple{2,Int32}}()
                    for child in newcells
                        push!(cells,child);push!(alive,true)
                        counters.cell_max+=UInt64(1);push!(labels,counters.cell_max)
                        for child_edge in _metric_surface_edges(child)
                            key=minmax(child_edge...)
                            push!(get!(()->Int[],incidence,key),length(cells))
                            push!(new_edges,key)
                        end
                    end
                    for vertex in interior
                        node_alive[vertex]=false
                        push!(retired,coordinates[vertex])
                        delete!(positions,coordinates[vertex])
                    end
                    counters.live+=length(newcells)-length(cavity)
                    for new_edge in sort!(collect(new_edges))
                        enqueue(new_edge)
                    end
                    return true
                end
                # When the two-cell star admits no valid retriangulation —
                # a razor quadrilateral with a reflex apex — dissolve the
                # whole vertex star instead: remove a non-retained interior
                # vertex and re-triangulate its link polygon. The covered
                # polygon is unchanged, so the area and boundary certificates
                # hold exactly; the new cells only have to pass the same
                # orientation and physical-area certificates. This is the
                # 2-D counterpart of the volumetric kernel's near-coincident
                # cavity dissolution and is what actually releases a locked
                # razor cluster.
                function try_remove_vertex(u)
                    node_alive[u] && !retained[u] || return false
                    starcells=Int32[]
                    for index in eachindex(cells,alive)
                        alive[index] && u in cells[index] && push!(starcells,index)
                    end
                    length(starcells)>=3 || return false
                    link=NTuple{2,Int32}[]
                    for column in starcells
                        cell=cells[column]
                        slot=only(index for index in 1:3 if cell[index]==u)
                        minmax(u,cell[mod1(slot+1,3)]) in protected &&
                            return false
                        minmax(u,cell[mod1(slot+2,3)]) in protected &&
                            return false
                        push!(link,(cell[mod1(slot+1,3)],cell[mod1(slot+2,3)]))
                    end
                    length(unique(minmax(e...) for e in link))==length(link) ||
                        return false
                    nxt=Dict{Int32,Int32}(e[1]=>e[2] for e in link)
                    length(nxt)==length(link) || return false
                    polygon=Int32[];start=link[1][1];cur=start
                    for _ in 1:length(link)
                        push!(polygon,cur)
                        cur=get(nxt,cur,Int32(0))
                        cur==0 && return false
                    end
                    cur==start || return false
                    w=orient2(parameters[cells[starcells[1]][1]],
                              parameters[cells[starcells[1]][2]],
                              parameters[cells[starcells[1]][3]])
                    (isfinite(w) && w!=0) || return false
                    # Ear-clip the link polygon in parameter space, enforcing
                    # the star's winding, no vertex strictly inside an ear and
                    # the physical-area certificate on every candidate.
                    remaining=collect(polygon)
                    newcells=NTuple{3,Int32}[]
                    while length(remaining)>3
                        m=length(remaining)
                        best=0;best_area=-Inf
                        for index in 1:m
                            prev=remaining[mod1(index-1,m)]
                            vtx=remaining[index]
                            nxtv=remaining[mod1(index+1,m)]
                            orient2(parameters[prev],parameters[vtx],
                                    parameters[nxtv])==w || continue
                            area=triangle_area(coordinates[prev],coordinates[vtx],
                                               coordinates[nxtv])
                            (isfinite(area) && area>0) || continue
                            cell_faces((prev,vtx,nxtv),w) || continue
                            any(k->k!=mod1(index-1,m) && k!=index &&
                                    k!=mod1(index+1,m) &&
                                    begin
                                        q=parameters[remaining[k]]
                                        orient2(parameters[prev],parameters[vtx],q)==w &&
                                        orient2(parameters[vtx],parameters[nxtv],q)==w &&
                                        orient2(parameters[nxtv],parameters[prev],q)==w
                                    end,1:m) && continue
                            haskey(incidence,minmax(prev,nxtv)) && continue
                            area>best_area && (best=index;best_area=area)
                        end
                        best==0 && return false
                        index=best
                        prev=remaining[mod1(index-1,m)]
                        vtx=remaining[index]
                        nxtv=remaining[mod1(index+1,m)]
                        push!(newcells,(prev,vtx,nxtv))
                        deleteat!(remaining,index)
                    end
                    prev,vtx,nxtv=remaining
                    orient2(parameters[prev],parameters[vtx],
                            parameters[nxtv])==w || return false
                    area=triangle_area(coordinates[prev],coordinates[vtx],
                                       coordinates[nxtv])
                    (isfinite(area) && area>0) || return false
                    cell_faces((prev,vtx,nxtv),w) || return false
                    push!(newcells,(prev,vtx,nxtv))
                    _metric_preserves_constraints(cells,starcells,newcells,constraints) || return false
                    quotient_safe(starcells,newcells,nothing) || return false
                    _metric_surface_birth(counters.cell_max,length(newcells),caller,"cell")
                    for column in starcells
                        alive[column]=false
                        for old_edge in _metric_surface_edges(cells[column])
                            key=minmax(old_edge...)
                            filter!(!=(column),incidence[key])
                            isempty(incidence[key]) && delete!(incidence,key)
                        end
                    end
                    new_edges=Set{NTuple{2,Int32}}()
                    for child in newcells
                        push!(cells,child);push!(alive,true)
                        counters.cell_max+=UInt64(1);push!(labels,counters.cell_max)
                        for child_edge in _metric_surface_edges(child)
                            key=minmax(child_edge...)
                            push!(get!(()->Int[],incidence,key),length(cells))
                            push!(new_edges,key)
                        end
                    end
                    node_alive[u]=false;push!(retired,coordinates[u])
                    delete!(positions,coordinates[u])
                    counters.live-=2
                    for new_edge in sort!(collect(new_edges));enqueue(new_edge);end
                    return true
                end
                star=(edge,star_signature(sides[1],sides[2]))
                retries=get(edge_star_retries,edge,0)
                repaired=false
                if !(star in retried_stars) && retries<32
                    push!(retried_stars,star);edge_star_retries[edge]=retries+1
                    repaired=try_flip() || try_split_at_vertex() ||
                             try_dissolve_cavity()
                    if !repaired && length(sides)==2
                        for u in (sides[1][3],sides[2][3],sides[1][1],
                                  sides[1][2])
                            try_remove_vertex(u) && (repaired=true;break)
                        end
                    end
                end
                repaired && continue
                signature=star[2]
                deferrals=get(edge_deferrals,edge,0)
                if get(deferred_signature,edge,nothing)!=signature && deferrals<8
                    deferred_signature[edge]=signature
                    edge_deferrals[edge]=deferrals+1
                    push!(deferred,edge)
                    continue
                end
                haskey(positions,midpoint) && throw(ArgumentError(
                    "$caller: edge midpoint is not a distinct representable Surface vertex"))
                # Re-run the certificate sequence on the canonical midpoint
                # to report the original failure kind.
                for (first,last,other) in sides
                    winding=orient2(parameters[first],parameters[last],parameters[other])
                    first_child=orient2(parameters[first],uv,parameters[other])
                    second_child=orient2(uv,parameters[last],parameters[other])
                    isfinite(winding) && isfinite(first_child) && isfinite(second_child) &&
                        winding!=0 && sign(first_child)==sign(winding) &&
                        sign(second_child)==sign(winding) || throw(ArgumentError(
                            "$caller: midpoint creates a flat or inverted Surface triangle"))
                    child_areas=(triangle_area(coordinates[first],midpoint,coordinates[other]),
                                 triangle_area(midpoint,coordinates[last],coordinates[other]))
                    isfinite(child_areas[1]) &&
                        (child_areas[1]>0 || pole_pair(first,other)) &&
                        isfinite(child_areas[2]) &&
                        (child_areas[2]>0 || pole_pair(last,other)) || throw(ArgumentError(
                        "$caller: midpoint creates an unrepresentable physical Surface triangle"))
                end
                error("$caller: unreachable split-admissibility state")
            end
            splitpoint,split_uv=found
        end
        split_node=_metric_surface_birth(counters.node_max,1,caller,"node")
        split_cell=_metric_surface_birth(counters.cell_max,2length(hits),caller,"cell")
        split_row=Int32(length(coordinates)+1)
        children=NTuple{3,Int32}[]
        for (first,last,other) in sides
            push!(children,(first,split_row,other),(split_row,last,other))
        end
        _metric_preserves_constraints(cells,hits,children,constraints) ||
            throw(ErrorException("$caller: metric split changes an embedded Curve cell"))
        push!(coordinates,splitpoint);push!(parameters,split_uv);positions[splitpoint]=split_row
        local_sizes===nothing || push!(local_sizes,(local_sizes[a]+local_sizes[b])/2)
        push!(numbers,split_node);push!(owners,(2,Int32(tag)));push!(node_parameters,NodeParameter(split_uv[1],split_uv[2]))
        push!(retained,false);push!(birth_rows,split_row);push!(node_alive,true);counters.node_max=split_node
        for column in hits
            alive[column]=false
            for old_edge in _metric_surface_edges(cells[column])
                key=minmax(old_edge...);filter!(!=(column),incidence[key])
                isempty(incidence[key]) && delete!(incidence,key)
            end
        end
        split_edges=Set{NTuple{2,Int32}}()
        for child in children
            push!(cells,child);push!(alive,true);counters.cell_max+=UInt64(1);push!(labels,counters.cell_max)
            for child_edge in _metric_surface_edges(child)
                key=minmax(child_edge...);push!(get!(()->Int[],incidence,key),length(cells));push!(split_edges,key)
            end
        end
        counters.cell_max==split_cell || error("$caller: internal cell birth count mismatch")
        counters.live+=length(hits)
        for split_edge in sort!(collect(split_edges));enqueue(split_edge);end
    end
    # ── Certified coarsening post-pass ───────────────────────────────────
    # Edge bisection can only shorten edges: it cannot reorient connectivity
    # onto the metric ellipse, so under anisotropic fields the fill packs
    # vertices toward the smallest prescribed direction and overshoots the
    # requested density by orders of magnitude. Two certified sweeps undo
    # that collapse once every edge already satisfies the bound:
    #
    #  * metric diagonal flips trade the longer diagonal of every interior
    #    quad for the shorter one — the same certified 2-2 edge-star
    #    retriangulation the razor repair uses — walking the connectivity
    #    toward the metric-Delaunay triangulation without touching the
    #    boundary or any vertex;
    #  * star dissolution removes a non-retained interior vertex whose link
    #    polygon ear-clips with every new chord at or below `target`, so
    #    removal never recreates a violating edge.
    #
    # Both keep the boundary set, manifold incidence, exact winding and the
    # physical-area certificate; the pair repeats while either makes
    # progress so alignment created by a flip can unblock the next removal.
    vertcells=Dict{Int32,Vector{Int}}()
    for (column,cell) in enumerate(cells)
        alive[column] || continue
        for vertex in cell
            push!(get!(()->Int[],vertcells,vertex),column)
        end
    end
    function starcells_of(vertex)
        star=Int32[]
        for column in get(vertcells,vertex,Int[])
            alive[column] && vertex in cells[column] && push!(star,column)
        end
        return star
    end
    # Change clock of the sweeps: `changed[row]` is the tick of the last cell
    # added to or dropped from that row's star.
    clock=Ref(0)
    changed=zeros(Int,length(coordinates))
    function drop_cell(column)
        alive[column] || return
        alive[column]=false
        clock[]+=1
        for vertex in cells[column];changed[vertex]=clock[];end
        for old_edge in _metric_surface_edges(cells[column])
            key=minmax(old_edge...)
            filter!(!=(column),incidence[key])
            isempty(incidence[key]) && delete!(incidence,key)
        end
        for vertex in cells[column]
            hits_v=get(vertcells,vertex,nothing)
            hits_v===nothing || filter!(!=(column),hits_v)
        end
    end
    function add_cell(child)
        push!(cells,child);push!(alive,true)
        clock[]+=1
        for vertex in child;changed[vertex]=clock[];end
        counters.cell_max+=UInt64(1);push!(labels,counters.cell_max)
        for child_edge in _metric_surface_edges(child)
            push!(get!(()->Int[],incidence,minmax(child_edge...)),length(cells))
        end
        for vertex in child
            push!(get!(()->Int[],vertcells,vertex),length(cells))
        end
    end
    function cell_quality(cell)
        a,b,c=(coordinates[row] for row in cell)
        ab=ntuple(axis->b[axis]-a[axis],3)
        ac=ntuple(axis->c[axis]-a[axis],3)
        scale=max(maximum(abs,ab),maximum(abs,ac))
        isfinite(scale) && scale>0 || return 0.0
        u=ntuple(axis->ab[axis]/scale,3);v=ntuple(axis->ac[axis]/scale,3)
        cross=(u[2]*v[3]-u[3]*v[2],u[3]*v[1]-u[1]*v[3],u[1]*v[2]-u[2]*v[1])
        denominator=sum(axis->u[axis]^2+v[axis]^2+(u[axis]-v[axis])^2,1:3)
        return 2sqrt(3.0)*hypot(cross...)/denominator
    end
    # MeshAdapt collapses an actual short edge onto one surviving endpoint.
    # The link condition and signed chart areas certify the disk topology;
    # lower identities and their literal edge incidence remain protected.
    function collapse_edge(edge)
        score(edge)<target/2 || return false
        hits=get(incidence,edge,Int[])
        length(hits)==2 || return false
        for (removed,kept) in (edge,reverse(edge))
            node_alive[removed] && node_alive[kept] && !retained[removed] || continue
            star=starcells_of(removed)
            length(star)>=3 || continue
            any(column->any(pair->removed in pair && minmax(pair...) in protected,
                _metric_surface_edges(cells[column])),star) && continue
            neighbours=Set(vertex for column in star for vertex in cells[column]
                           if vertex!=removed)
            other_neighbours=Set(vertex for column in starcells_of(kept)
                for vertex in cells[column] if vertex!=kept)
            common=intersect(neighbours,other_neighbours)
            opposites=Set(vertex for column in hits for vertex in cells[column]
                          if !(vertex in edge))
            common==opposites || continue
            children=NTuple{3,Int32}[]
            valid=true
            for column in star
                cell=cells[column]
                kept in cell && continue
                child=ntuple(i->cell[i]==removed ? kept : cell[i],3)
                old_winding=orient2((parameters[row] for row in cell)...)
                new_winding=orient2((parameters[row] for row in child)...)
                if old_winding==0 || old_winding!=new_winding ||
                        !(triangle_area((coordinates[row] for row in child)...)>0) ||
                        !cell_faces(child,old_winding) ||
                        any(new_edge->score(new_edge)>target,_metric_surface_edges(child))
                    valid=false;break
                end
                push!(children,child)
            end
            valid && length(children)==length(star)-2 || continue
            minimum(cell_quality,children)>=minimum(column->cell_quality(cells[column]),star) || continue
            old_area=sum(column->_metric_uv_area((parameters[row] for row in cells[column])...),star)
            new_area=sum(child->_metric_uv_area((parameters[row] for row in child)...),children)
            isapprox(old_area,new_area;rtol=1e-9,atol=1024eps(Float64)*old_area) || continue
            _metric_preserves_constraints(cells,star,children,constraints) || continue
            quotient_safe(star,children,nothing) || continue
            _metric_surface_birth(counters.cell_max,length(children),caller,"cell")
            for column in star;drop_cell(column);end
            for child in children;add_cell(child);end
            node_alive[removed]=false
            push!(retired,coordinates[removed]);delete!(positions,coordinates[removed])
            counters.live-=2
            return true
        end
        return false
    end
    # Certified 2-2 diagonal flip for the post-pass: MeshAdapt improves the
    # minimum triangle quality; the metric mode shortens the diagonal. The
    # quad must be strictly convex in parameter space, the diagonal must not
    # already exist, and both children keep the winding and a positive
    # physical area. A convex quad contains no other live vertex, so the
    # children inherit the no-inside-vertex certificate from their parents.
    function metric_flip(edge)
        edge in protected && return false
        hits=copy(get(incidence,edge,Int[]))
        (length(hits)!=2 ||
         !alive[hits[1]] || !alive[hits[2]]) && return false
        cell1,cell2=cells[hits[1]],cells[hits[2]]
        slot1=only(index for index in 1:3 if
                   minmax(cell1[index],cell1[mod1(index+1,3)])==edge)
        slot2=only(index for index in 1:3 if
                   minmax(cell2[index],cell2[mod1(index+1,3)])==edge)
        f1,l1,o1=cell1[slot1],cell1[mod1(slot1+1,3)],cell1[mod1(slot1+2,3)]
        f2,l2,o2=cell2[slot2],cell2[mod1(slot2+1,3)],cell2[mod1(slot2+2,3)]
        (f2,l2)==(l1,f1) && o1!=o2 || return false
        old=score((f1,l1));new=score((o1,o2))
        isfinite(new) && new<=target || return false
        if local_adaptation
            before=min(cell_quality(cell1),cell_quality(cell2))
            after=min(cell_quality((f1,o2,o1)),cell_quality((o2,l1,o1)))
            after>before*(1+1e-9) || return false
        else
            new<old*(1-1e-9) || return false
        end
        haskey(incidence,minmax(o1,o2)) && return false
        w1=orient2(parameters[f1],parameters[l1],parameters[o1])
        w2=orient2(parameters[f2],parameters[l2],parameters[o2])
        (isfinite(w1) && isfinite(w2) && w1!=0 && w1==w2) || return false
        # The perimeter in the parents' winding is (f1,o2,l1,o1).
        # The two parent turns above and two child turns below certify
        # all four corners. The opposite traversal reverses every sign.
        orient2(parameters[f1],parameters[o2],parameters[o1])==w1 &&
            orient2(parameters[o2],parameters[l1],parameters[o1])==w1 ||
            return false
        area1=triangle_area(coordinates[f1],coordinates[o2],coordinates[o1])
        area2=triangle_area(coordinates[o2],coordinates[l1],coordinates[o1])
        (isfinite(area1) && area1>0 && isfinite(area2) && area2>0) ||
            return false
        cell_faces((f1,o2,o1),w1) && cell_faces((o2,l1,o1),w1) || return false
        local_adaptation || coarsening_tilt_ok(hits,((f1,o2,o1),(o2,l1,o1)),w1) ||
            return false
        # A diagonal swap on a curved patch changes the flat world facets'
        # area. The conserved domain is its parametric quad; on an affine
        # chart this is equivalent to the world-area certificate.
        isapprox(_metric_uv_area(parameters[f1],parameters[o2],parameters[o1])+
                 _metric_uv_area(parameters[o2],parameters[l1],parameters[o1]),
                 _metric_uv_area(parameters[f1],parameters[l1],parameters[o1])+
                 _metric_uv_area(parameters[l1],parameters[f1],parameters[o2]);
                 rtol=1e-9,atol=0) ||
            return false
        quotient_safe(hits,((f1,o2,o1),(o2,l1,o1)),nothing) || return false
        _metric_surface_birth(counters.cell_max,2,caller,"cell")
        drop_cell(hits[1]);drop_cell(hits[2])
        add_cell((f1,o2,o1));add_cell((o2,l1,o1))
        return true
    end
    # Certified vertex removal for the post-pass: ear-clip the interior
    # vertex's link polygon in the star's winding exactly like the razor
    # dissolution, and additionally require every emitted chord to score at
    # or below `target` — coarsening must not hand the loop a violating
    # edge it has already drained.
    function remove_star(vertex)
        node_alive[vertex] && !retained[vertex] || return false
        star=starcells_of(vertex)
        length(star)>=3 || return false
        link=NTuple{2,Int32}[]
        for column in star
            cell=cells[column]
            slot=only(index for index in 1:3 if cell[index]==vertex)
            minmax(vertex,cell[mod1(slot+1,3)]) in protected && return false
            minmax(vertex,cell[mod1(slot+2,3)]) in protected && return false
            push!(link,(cell[mod1(slot+1,3)],cell[mod1(slot+2,3)]))
        end
        length(unique(minmax(e...) for e in link))==length(link) ||
            return false
        nxt=Dict{Int32,Int32}(e[1]=>e[2] for e in link)
        length(nxt)==length(link) || return false
        polygon=Int32[];start=link[1][1];cur=start
        for _ in 1:length(link)
            push!(polygon,cur)
            cur=get(nxt,cur,Int32(0));cur==0 && return false
        end
        cur==start || return false
        w=orient2(parameters[cells[star[1]][1]],
                  parameters[cells[star[1]][2]],
                  parameters[cells[star[1]][3]])
        (isfinite(w) && w!=0) || return false
        remaining=collect(polygon);newcells=NTuple{3,Int32}[]
        while length(remaining)>3
            m=length(remaining);best=0;best_area=-Inf
            for index in 1:m
                prev=remaining[mod1(index-1,m)]
                vtx=remaining[index]
                nxtv=remaining[mod1(index+1,m)]
                orient2(parameters[prev],parameters[vtx],
                        parameters[nxtv])==w || continue
                area=triangle_area(coordinates[prev],coordinates[vtx],
                                   coordinates[nxtv])
                (isfinite(area) && area>0) || continue
                cell_faces((prev,vtx,nxtv),w) || continue
                any(k->k!=mod1(index-1,m) && k!=index &&
                        k!=mod1(index+1,m) &&
                        begin
                            q=parameters[remaining[k]]
                            orient2(parameters[prev],parameters[vtx],q)==w &&
                            orient2(parameters[vtx],parameters[nxtv],q)==w &&
                            orient2(parameters[nxtv],parameters[prev],q)==w
                        end,1:m) && continue
                haskey(incidence,minmax(prev,nxtv)) && continue
                score((prev,nxtv))<=target || continue
                area>best_area && (best=index;best_area=area)
            end
            best==0 && return false
            index=best
            prev=remaining[mod1(index-1,m)]
            vtx=remaining[index]
            nxtv=remaining[mod1(index+1,m)]
            push!(newcells,(prev,vtx,nxtv))
            deleteat!(remaining,index)
        end
        prev,vtx,nxtv=remaining
        orient2(parameters[prev],parameters[vtx],
                parameters[nxtv])==w || return false
        area=triangle_area(coordinates[prev],coordinates[vtx],
                           coordinates[nxtv])
        (isfinite(area) && area>0) || return false
        cell_faces((prev,vtx,nxtv),w) || return false
        score((prev,nxtv))<=target || return false
        push!(newcells,(prev,vtx,nxtv))
        # Overlap certificates. The ear-clip above only inspects polygon
        # corners; a neighbouring vertex could still sit strictly inside or
        # strictly on an emitted ear. Check every vertex of every live cell
        # touching the polygon (the star cells themselves are about to be
        # removed, so only their corners matter as emitters).
        near=Set{Int32}(polygon)
        for column in star
            for corner in cells[column];push!(near,corner);end
        end
        for index in 1:length(polygon)
            u=polygon[index];v=polygon[mod1(index+1,length(polygon))]
            for column in get(incidence,minmax(u,v),Int[])
                column in star && continue
                alive[column] || continue
                for corner in cells[column];push!(near,corner);end
            end
        end
        delete!(near,vertex)
        for child in newcells
            c1,c2,c3=child
            for wtest in near
                (wtest==c1 || wtest==c2 || wtest==c3) && continue
                pw=parameters[wtest]
                o1=orient2(parameters[c1],parameters[c2],pw)
                o2=orient2(parameters[c2],parameters[c3],pw)
                o3=orient2(parameters[c3],parameters[c1],pw)
                (o1==w && o2==w && o3==w) && return false
                for (o,(s,e)) in ((o1,(parameters[c1],parameters[c2])),
                                  (o2,(parameters[c2],parameters[c3])),
                                  (o3,(parameters[c3],parameters[c1])))
                    o==0 || continue
                    (min(s[1],e[1])<=pw[1]<=max(s[1],e[1]) &&
                     min(s[2],e[2])<=pw[2]<=max(s[2],e[2])) && return false
                end
            end
        end
        # The emitted ears must retile exactly the region the star covered:
        # any ear escaping a self-intersecting link polygon, or overlapping
        # a neighbour, unbalances the area sum. On a plane that is the world
        # area. A curved chart's flat facets change world area whenever a
        # vertex leaves the surface, so the world sum almost never balanced
        # there and the pass coarsened nothing (OCC sphere, h=1.5: 396
        # triangles kept); the domain the sheet tiles is its (u,v) footprint,
        # the quantity the flips and the closing certificate conserve.
        new_area=curved ?
            sum(_metric_uv_area(parameters[child[1]],parameters[child[2]],
                                parameters[child[3]]) for child in newcells) :
            sum(triangle_area(coordinates[child[1]],
                              coordinates[child[2]],
                              coordinates[child[3]])
                for child in newcells)
        star_area=curved ?
            sum(_metric_uv_area(parameters[cells[column][1]],
                                parameters[cells[column][2]],
                                parameters[cells[column][3]]) for column in star) :
            sum(triangle_area(coordinates[cells[column][1]],
                              coordinates[cells[column][2]],
                              coordinates[cells[column][3]])
                for column in star)
        (isfinite(new_area) && isfinite(star_area) &&
         isapprox(new_area,star_area;rtol=1e-9,
                  atol=1024eps(Float64)*star_area)) || return false
        coarsening_tilt_ok(star,newcells,w) || return false
        _metric_preserves_constraints(cells,star,newcells,constraints) || return false
        quotient_safe(star,newcells,nothing) || return false
        _metric_surface_birth(counters.cell_max,length(newcells),caller,"cell")
        for column in star;drop_cell(column);end
        for child in newcells;add_cell(child);end
        node_alive[vertex]=false
        push!(retired,coordinates[vertex])
        delete!(positions,coordinates[vertex])
        counters.live-=2
        return true
    end
    star_tried=fill(-1,length(coordinates))
    welded=falses(length(coordinates))
    for group in values(alias_rows),row in group;welded[row]=true;end
    for _ in 1:64
        moved=false
        for edge in sort!(collect(keys(incidence)));metric_flip(edge) && (moved=true);end
        if local_adaptation
            short_edges=sort!(collect(keys(incidence));by=edge->(score(edge),edge))
            for edge in short_edges
                haskey(incidence,edge) && collapse_edge(edge) && (moved=true)
            end
            moved || break
            continue
        end
        verts=Int32[vertex for vertex in eachindex(node_alive) if
                    node_alive[vertex] && !retained[vertex]]
        shortest=Dict{Int32,Float64}()
        for (edge,hits) in incidence
            isempty(hits) && continue
            violation=score(edge)
            isfinite(violation) || continue
            for vertex in edge
                node_alive[vertex] || continue
                shortest[vertex]=min(get(shortest,vertex,Inf),violation)
            end
        end
        sort!(verts,by=vertex->get(shortest,vertex,Inf))
        for vertex in verts
            node_alive[vertex] || continue
            # A removal that failed fails again until a cell changes in the
            # star of the vertex or of one of its link vertices: everything
            # `remove_star` reads (the star, the chords between link rows,
            # the cells across the link) lives in those cells. Every round
            # used to clip every star again, most of them unchanged. A welded
            # link row's verdict also reads the edges of its other
            # representatives (`seam_edge_ok`), outside those stars.
            if !quotient && star_tried[vertex]>=0
                stale=false
                for column in get(vertcells,vertex,Int[])
                    (alive[column] && vertex in cells[column]) || continue
                    for row in cells[column]
                        changed[row]>star_tried[vertex] && (stale=true)
                        row<=length(welded) && welded[row] && (stale=true)
                    end
                end
                stale || continue
            end
            if remove_star(vertex)
                moved=true
            else
                star_tried[vertex]=clock[]
            end
        end
        moved || break
    end
    get(ENV,"TESS_METRIC_DEBUG","")!="" && println(stderr,
        "metric steiner: attempts=$(steiner_stats[1]) commits=$(steiner_stats[2]) fails=$(sort!(collect(steiner_fail))) tris=$(counters.live) nodes=$(count(node_alive))")
    return (live=findall(alive),live_nodes=findall(node_alive),
        node_alive=node_alive,node_max=counters.node_max,cell_max=counters.cell_max)
end

# ── surface charts ───────────────────────────────────────────────────────────
#
# A chart maps the refinement core's shared operations onto one surface's
# parametric geometry. Both constructors share the dyadic+ULP representable
# fallback contract: the candidate rank is `(abs(n-16), radius, |shift|₁, …)`
# so the most balanced nearest-representable point wins deterministically.

# The planar chart: the mean-Plane frame's affine (u,v). Its pullback J'MJ is
# constant, the canonical split is the world midpoint (whose uv is the frame
# image), the fallback shifts the world point's ULP lattice and the cavity-fan
# centroid is the world mean of the ring.
function _metric_surface_planar_chart(frame,field,tag)
    lift=(u,v)->_surface_metric_lift(frame,u,v)
    function metric(u,v)
        point=lift(u,v)
        mm=metric_at(field,point[1],point[2],point[3],(2,tag))
        f=frame.first;s=frame.second
        a=mm.m11*f[1]*f[1]+mm.m22*f[2]*f[2]+mm.m33*f[3]*f[3]+
          2*(mm.m12*f[1]*f[2]+mm.m13*f[1]*f[3]+mm.m23*f[2]*f[3])
        b=mm.m11*f[1]*s[1]+mm.m22*f[2]*s[2]+mm.m33*f[3]*s[3]+
          mm.m12*(f[1]*s[2]+f[2]*s[1])+mm.m13*(f[1]*s[3]+f[3]*s[1])+
          mm.m23*(f[2]*s[3]+f[3]*s[2])
        d=mm.m11*s[1]*s[1]+mm.m22*s[2]*s[2]+mm.m33*s[3]*s[3]+
          2*(mm.m12*s[1]*s[2]+mm.m13*s[1]*s[3]+mm.m23*s[2]*s[3])
        return (a,b,d)
    end
    split=(pa_uv,pb_uv,wa,wb)->(
        ntuple(axis->_convex_coordinate(wa[axis],wb[axis],.5),3),
        ntuple(axis->_convex_coordinate(pa_uv[axis],pb_uv[axis],.5),2))
    lerp(x,y,t)=signbit(x)==signbit(y) ? muladd(t,y-x,x) : (1-t)*x+t*y
    function shiftulp(x,k)
        y=x
        k<0 && for _ in 1:-k;y=prevfloat(y);end
        k>0 && for _ in 1:k;y=nextfloat(y);end
        return y
    end
    function candidates(pa_uv,pb_uv,wa,wb)
        found=Tuple{NTuple{3,Float64},NTuple{2,Float64},NTuple{6,Int}}[]
        for radius in 0:2,n in 1:31
            n==16&&continue
            t=n/32
            base=(lerp(wa[1],wb[1],t),lerp(wa[2],wb[2],t),lerp(wa[3],wb[3],t))
            for ox in -radius:radius,oy in -radius:radius,oz in -radius:radius
                max(abs(ox),abs(oy),abs(oz))==radius||continue
                ((wa[1]==wb[1]&&ox!=0)||(wa[2]==wb[2]&&oy!=0)||
                 (wa[3]==wb[3]&&oz!=0))&&continue
                point=(shiftulp(base[1],ox),shiftulp(base[2],oy),
                       shiftulp(base[3],oz))
                all(i->min(wa[i],wb[i])<=point[i]<=max(wa[i],wb[i]),1:3)||continue
                (point!=wa && point!=wb)||continue
                # Keep the candidate's parameter consistent with its world
                # point: for a ULP-perturbed point `lerp` would put the uv
                # exactly back on the edge's parametric segment, so
                # razor-chain children would stay exactly flat no matter how
                # the world coordinate is perturbed. The affine frame map
                # carries the perturbation into parameter space and is the
                # same map used for every born vertex.
                point_uv=_gmsh_native_surface_parameters(frame,point)
                rank=(abs(n-16),radius,abs(ox)+abs(oy)+abs(oz),ox,oy,oz)
                push!(found,(point,point_uv,rank))
            end
        end
        return found
    end
    fan=(polygon,cuv,coordinates)->(
        sum(coordinates[v][1] for v in polygon)/length(polygon),
        sum(coordinates[v][2] for v in polygon)/length(polygon),
        sum(coordinates[v][3] for v in polygon)/length(polygon))
    return (lift=lift,metric=metric,split=split,candidates=candidates,fan=fan)
end

# The OCC parametric chart: the face's own (u,v) coordinates. The lift is
# `_occ_surface_point`; the pullback is J'MJ with the Jacobian of
# `_occ_surface_d1` and the world metric evaluated at the lifted point —
# the non-affine counterpart of the planar frame's constant pullback. The
# canonical split is the (u,v) midpoint lifted back onto the surface so every
# born vertex stays on the face, and the fallback searches the same dyadic+ULP
# lattice in (u,v). Unwrapped periodic seams are ordinary sheet coordinates;
# the two sheets weld only at output.
# Parametric-domain bisection helpers shared by the curved charts: the same
# dyadic+ULP representable fallback contract the planar chart keeps, expressed
# against the chart's own `lift`. The OCC and ruled fronts differ only in how
# `lift` and `metric` are supplied — a stored OCC record with
# `_occ_surface_d1` on one side, the built-in `_ruled_surface_point` blend and
# its finite-difference Jacobian on the other.
function _metric_parametric_split_helpers(lift)
    split=function(pa_uv,pb_uv,wa,wb)
        uv=ntuple(axis->_convex_coordinate(pa_uv[axis],pb_uv[axis],.5),2)
        return (lift(uv[1],uv[2]),uv)
    end
    lerp(x,y,t)=signbit(x)==signbit(y) ? muladd(t,y-x,x) : (1-t)*x+t*y
    function shiftulp(x,k)
        y=x
        k<0 && for _ in 1:-k;y=prevfloat(y);end
        k>0 && for _ in 1:k;y=nextfloat(y);end
        return y
    end
    function candidates(pa_uv,pb_uv,wa,wb)
        found=Tuple{NTuple{3,Float64},NTuple{2,Float64},NTuple{6,Int}}[]
        for radius in 0:2,n in 1:31
            n==16&&continue
            t=n/32
            base=(lerp(pa_uv[1],pb_uv[1],t),lerp(pa_uv[2],pb_uv[2],t))
            for ou in -radius:radius,ov in -radius:radius
                max(abs(ou),abs(ov))==radius||continue
                ((pa_uv[1]==pb_uv[1]&&ou!=0)||(pa_uv[2]==pb_uv[2]&&ov!=0))&&continue
                point_uv=(shiftulp(base[1],ou),shiftulp(base[2],ov))
                all(i->min(pa_uv[i],pb_uv[i])<=point_uv[i]<=
                          max(pa_uv[i],pb_uv[i]),1:2)||continue
                (point_uv!=pa_uv && point_uv!=pb_uv)||continue
                point=lift(point_uv[1],point_uv[2])
                rank=(abs(n-16),radius,abs(ou)+abs(ov),ou,ov,0)
                push!(found,(point,point_uv,rank))
            end
        end
        return found
    end
    fan=(polygon,cuv,coordinates)->lift(cuv[1],cuv[2])
    return (split=split,candidates=candidates,fan=fan)
end

# A map from (u,v) to three numbers, without its type. The type of a chart
# spells out every field of the record of its face, so each kind of face
# compiled the refinement core again, for about 4 s.
struct _MetricChartMap
    root::Any               # keeps the map alive at the address `data`
    data::Ptr{Cvoid}
    entry::Ptr{Cvoid}
end
function _metric_chart_entry(map::F,u::Float64,v::Float64) where {F}
    a,b,c=map(u,v)
    return (Float64(a),Float64(b),Float64(c))
end
@generated _metric_chart_pointer(::Type{F}) where {F}=
    :(@cfunction(_metric_chart_entry,NTuple{3,Float64},(Ref{$F},Float64,Float64)))
function _MetricChartMap(map::F) where {F<:Function}
    root=Base.cconvert(Ref{F},map)
    data=Ptr{Cvoid}(Base.unsafe_convert(Ref{F},root))
    return _MetricChartMap((root,map),data,_metric_chart_pointer(F))
end
@inline function (chart::_MetricChartMap)(u,v)
    root=chart.root
    GC.@preserve root ccall(chart.entry,NTuple{3,Float64},
        (Ptr{Cvoid},Float64,Float64),chart.data,u,v)
end

# All curved faces have charts of this one type.
function _metric_curved_chart(lift::_MetricChartMap,metric,normal)
    helpers=_metric_parametric_split_helpers(lift)
    return (lift=lift,metric=_MetricChartMap(metric),split=helpers.split,
        candidates=helpers.candidates,fan=helpers.fan,normal=_MetricChartMap(normal))
end

function _metric_occ_chart(sg,field,tag)
    lift=_MetricChartMap((u,v)->_occ_surface_point(sg,u,v))
    function metric(u,v)
        _,du,dv=_occ_surface_d1(sg,u,v)
        p=_occ_surface_point(sg,u,v)
        mm=metric_at(field,p[1],p[2],p[3],(2,tag))
        a=mm.m11*du[1]*du[1]+mm.m22*du[2]*du[2]+mm.m33*du[3]*du[3]+
          2*(mm.m12*du[1]*du[2]+mm.m13*du[1]*du[3]+mm.m23*du[2]*du[3])
        b=mm.m11*du[1]*dv[1]+mm.m22*du[2]*dv[2]+mm.m33*du[3]*dv[3]+
          mm.m12*(du[1]*dv[2]+du[2]*dv[1])+mm.m13*(du[1]*dv[3]+du[3]*dv[1])+
          mm.m23*(du[2]*dv[3]+du[3]*dv[2])
        d=mm.m11*dv[1]*dv[1]+mm.m22*dv[2]*dv[2]+mm.m33*dv[3]*dv[3]+
          2*(mm.m12*dv[1]*dv[2]+mm.m13*dv[1]*dv[3]+mm.m23*dv[2]*dv[3])
        return (a,b,d)
    end
    # The chart's own orientation du×dv (zero at a pole or apex): the side the
    # (u,v) winding lifts to. See `facet_faces` in the core.
    function normal(u,v)
        _,du,dv=_occ_surface_d1(sg,u,v)
        return _b3cross(du,dv)
    end
    return _metric_curved_chart(lift,metric,normal)
end

# The built-in ruled patch's own chart: `_ruled_surface_point` evaluates the
# three/four-curve blend, `_ruled_surface_d1` its finite-difference Jacobian —
# upstream's BAMG runs the same parametric construction on a `RuledSurface`
# GFace, whose `parBounds` domain and `point(u,v)` evaluator are exactly these
# records.
function _metric_ruled_chart(m,tag,field,caller)
    lift=_MetricChartMap((u,v)->_ruled_surface_point(m,tag,u,v,caller))
    function metric(u,v)
        du,dv=_ruled_jacobian(m,tag,u,v,caller)
        p=lift(u,v)
        mm=metric_at(field,p[1],p[2],p[3],(2,tag))
        return _ruled_metric_pullback(mm,du,dv)
    end
    function normal(u,v)
        du,dv=_ruled_jacobian(m,tag,u,v,caller)
        return _b3cross(du,dv)
    end
    return _metric_curved_chart(lift,metric,normal)
end

# A single OCC chart can use the same retained Curve and embedded-edge
# certificates as a plane. Seed it directly from the recovered BDS cells
# so that UVs come from actual lower products, including temporarily
# coarsened Lines. The metric core must run before any recombination.
function _occ_metric_chart_seed(m,tag,chart,source,options,limit,element_high_water,caller)
    points,curves=_model_surface_embedding_tags(m,tag,caller)
    _occ_chart_validate_embeds(m,chart,source,points,curves,Float64(options.ctx_lc),caller)
    T,inside,initial=_gmsh_native_ruled_initial(source,tag,chart.form)
    product=_gmsh_native_surface_export(T,inside,source.tags,source,chart,tag,limit;initial)
    mesh=product.mesh
    cells=ntris(mesh)
    cells>0 || throw(ArgumentError("$caller: Surface[$tag] has no interior cells"))
    high_water=_metric_surface_birth(element_high_water,cells,caller,"element")
    births=UInt64[element_high_water+UInt64(column) for column in 1:cells]
    parameters=Vector{NTuple{2,Float64}}(undef,nnodes(mesh))
    for (row,uid) in enumerate(product.node_tags)
        src=source.positions[uid]
        parameters[row]=(source.x[src],source.y[src])
    end
    a,b,c=mesh.tris[1,1],mesh.tris[2,1],mesh.tris[3,1]
    if (orient2(parameters[a],parameters[b],parameters[c])<0) ⊻ get(chart.geometry,:reversed,false)
        mesh=_reversed_surface_mesh(mesh,caller,tag)
    end
    seed=_ModelSurfaceProduction(mesh,product.node_tags,product.node_owners,
        product.node_parameters,product.retained_nodes,product.node_high_water,births,
        high_water,product.birth_rows,nothing,product.source_node_updates,
        product.native_recombine_events,_gmsh_native_surface_curve_chains(source))
    return seed,parameters
end

# ── planar and single-chart constrained fronts ───────────────────────────────
function _metric_surface_refine(m,tag,field,target,node_limit,triangle_limit,
                                input,options,node_high_water,element_high_water,caller;
                                allow_regrade::Bool=true,local_adaptation::Bool=false,
                                occ_chart=nothing)
    geometry=get(m.surface_geometry,tag,nothing)
    if geometry!==nothing && hasproperty(geometry,:natural_bounds)
        return _occ_metric_surface_refine(m,tag,field,target,node_limit,triangle_limit,
            input,options,node_high_water,element_high_water,caller;
            allow_regrade,local_adaptation)
    end
    # Boundary cells that are lazily graded while building the lower input
    # must satisfy this producer's strict `metric_edge_length` certificate
    # against `field`. The curve graders only see `options.inner_field` and
    # the `F_Lc_aniso` dispatch on `m.meshing.algorithm_2d`, so transport the
    # certificate requirement into the grading context: bind the resolved
    # field as the background field and select the BAMG integrand for the
    # duration of the lower-dimensional pass. `m` is the working model; the
    # stored flag is restored afterwards so unrelated surfaces keep their
    # caller's resolution.
    options=_mesh1d_options_with_inner_field(options,
        _metric_grading_field(field,options.lc_factor))
    saved_algorithm=m.meshing.algorithm_2d
    m.meshing.algorithm_2d=local_adaptation ? 1 : 7
    local authority, limit
    try
        # A boundary Curve may already carry parameters graded under a
        # different sizing context — e.g. `mesh_model_surface`'s
        # `Mesh1D`-before-`Mesh2D` front pass (`_attribute_forced_parameters`)
        # grades lazily under the model's scalar options before this
        # producer's dispatch, and `reuse_curve_params` then keeps them
        # verbatim. A retained boundary cell must already satisfy the strict
        # certificate below, so re-grade any stored boundary discretization
        # whose edges violate it; the lower pass then derives it under the
        # transported metric. Periodic dependencies of a stale curve are
        # dropped too — a slave's params are only a copy of its master's.
        authority,limit=_metric_surface_boundary_grade!(m,tag,field,target,
            options,input,node_high_water,caller,allow_regrade)
    finally
        m.meshing.algorithm_2d=saved_algorithm
    end
    # Full-quad recombination (Mesh.RecombinationAlgorithm=2/3): upstream's
    # `meshGFace` halves the graded 1-D cells into temporary coarse Curve
    # constructors and meshes the surface at twice lc before pairing,
    # subdividing and restoring the halved segments. `_gmsh_fullquad_input`
    # produces that temporary authority; the certificate field below is the
    # producer's metric quartered, so the coarse boundary and the interior
    # fill are refined and certified at the same doubled element size while
    # the stored Curve middles restore at the true bound.
    quad_input=_model_surface_recombined(m,tag) &&
        m.meshing.recombine_algo in (2,3) ?
        _gmsh_fullquad_input(m,tag,authority,element_high_water,options,caller) :
        nothing
    if quad_input!==nothing
        occ_chart!==nothing && !quad_input.admitted && throw(ArgumentError(
            "$caller: full-quad Surface[$tag] requires divisible Curve cells"))
        authority=quad_input.authority
        element_high_water=quad_input.element_high_water
        limit=max(limit,quad_input.node_high_water)
    end
    cert_field=quad_input!==nothing && quad_input.admitted ?
        _MetricScaledAniso(field,0.25) : field
    frame=occ_chart===nothing ? _gmsh_native_surface_frame(m,tag,options,caller) : occ_chart
    source=_gmsh_native_surface_source(m,tag,authority,frame,caller;ctx_lc=options.ctx_lc)
    _gmsh_native_surface_split_constraints!(source)
    length(source.tags)<=node_limit || throw(ArgumentError(
        "$caller: retained lower vertices exceed max_nodes"))
    # Euler's disk-with-holes relation counts interior vertices twice. Actual
    # embedded Point/Curve rows and on-segment splits come from the source;
    # their UID identities are never inferred from an output coordinate.
    boundary_nodes=Set(vertex for edge in source.boundaries for vertex in edge)
    initial_count=2length(source.tags)-length(boundary_nodes)+2(length(m.surfaces[tag])-1)-2
    initial_count<=triangle_limit || throw(ArgumentError(
        "$caller: initial Surface exceeds max_triangles"))
    # The initial surface is consumed as the refinement's seed triangulation,
    # so its own recombination stage is suppressed — the certified triangles
    # recombine once, after refinement, through this producer's own pass.
    # Every retained metric edge must have literal face incidence. A Point
    # on an embedded Curve therefore splits both the face and its Line chain.
    if occ_chart===nothing
        initial=_gmsh_native_initial_surface(m,tag,options,authority,limit,caller;
            algorithm=3,element_high_water,_allow_recombine=false,_retain_constraint_splits=true)
    else
        initial,parameters=_occ_metric_chart_seed(m,tag,frame,source,options,limit,
            element_high_water,caller)
    end
    mesh=initial.mesh
    nnodes(mesh)<=node_limit && ntris(mesh)<=triangle_limit || throw(ArgumentError(
        "$caller: initial lower mesh exceeds max_nodes or max_triangles"))
    # Holes may touch each other or the outer loop at a Point; that vertex
    # carries one triangle fan per boundary visit.
    _model_validate_surface(m,tag,mesh,initial.node_owners).ok ||
        throw(ArgumentError("$caller: initial Surface is invalid"))
    coordinates=NTuple{3,Float64}[_metric_column3(mesh.coords,row) for row in axes(mesh.coords,2)]
    if occ_chart===nothing
        parameters=NTuple{2,Float64}[_gmsh_native_surface_parameters(frame,point) for point in coordinates]
    end
    cells=NTuple{3,Int32}[_metric_column3(mesh.tris,column) for column in axes(mesh.tris,2)]
    incidence=_metric_surface_incidence(cells,caller)
    boundary=Set(edge for (edge,hits) in incidence if length(hits)==1)
    original_boundary=Set(minmax(initial.node_tags[edge[1]],initial.node_tags[edge[2]]) for edge in boundary)
    wanted_boundary=Set(minmax(source.tags[edge[1]],source.tags[edge[2]]) for edge in source.boundaries)
    original_boundary==wanted_boundary || throw(ArgumentError(
        "$caller: initial Surface loses its actual lower Curve-cell incidence"))
    row_of=Dict(uid=>Int32(row) for (row,uid) in enumerate(initial.node_tags))
    constraints=Set{NTuple{2,Int32}}()
    for (a,b) in source.internals
        first=get(row_of,source.tags[a],Int32(0))
        last=get(row_of,source.tags[b],Int32(0))
        first>0 && last>0 || throw(ArgumentError(
            "$caller: initial Surface loses an actual embedded Curve vertex"))
        edge=minmax(first,last)
        length(get(incidence,edge,Int[]))==2 || throw(ArgumentError(
            "$caller: initial Surface loses an actual embedded Curve cell"))
        push!(constraints,edge)
    end
    score(edge)=metric_edge_length(cert_field,coordinates[edge[1]],coordinates[edge[2]];entity=(2,tag))
    all(edge->score(edge)<=target,boundary) || throw(ArgumentError(
        "$caller: retained boundary exceeds max_metric_edge; provide finer lower Curve cells"))
    all(edge->score(edge)<=target,constraints) || throw(ArgumentError(
        "$caller: retained embedded Curve exceeds max_metric_edge; provide finer lower Curve cells"))
    data=(coordinates=coordinates,parameters=parameters,cells=cells,
        incidence=incidence,boundary=boundary,constraints=constraints,
        local_sizes=local_adaptation ? _meshadapt_vertex_sizes(m,tag,options,
            coordinates,cells,initial.node_owners) : nothing,
        numbers=copy(initial.node_tags),owners=copy(initial.node_owners),
        node_parameters=deepcopy(initial.node_parameters),
        retained=copy(initial.retained_nodes),
        birth_rows=copy(initial.birth_rows),
        labels=copy(initial.element_tags),
        node_max=initial.node_high_water,cell_max=initial.element_high_water)
    chart=occ_chart===nothing ? _metric_surface_planar_chart(frame,cert_field,tag) :
        _metric_occ_chart(frame.geometry,cert_field,tag)
    state=_metric_surface_refine_core(tag,cert_field,target,node_limit,
        triangle_limit,caller,chart,data;local_adaptation)
    live=state.live;live_nodes=state.live_nodes;node_alive=state.node_alive
    node_max=state.node_max;cell_max=state.cell_max
    numbers=data.numbers;owners=data.owners
    node_parameters=data.node_parameters;retained=data.retained
    birth_rows=data.birth_rows;labels=data.labels
    # Star dissolutions retire born vertices in place; compact the node rows
    # so the emitted mesh carries only live vertices. Every retained lower row
    # is always live, so the retained prefix keeps its order and coordinates.
    remap=zeros(Int32,length(coordinates))
    for (index,row) in enumerate(live_nodes);remap[row]=Int32(index);end
    connectivity=Matrix{Int32}(undef,3,length(live))
    for (column,index) in enumerate(live)
        cell=cells[index]
        connectivity[:,column].=(remap[cell[1]],remap[cell[2]],remap[cell[3]])
    end
    output_coordinates=Matrix{Float64}(undef,3,length(live_nodes))
    for (row,point) in enumerate(coordinates[live_nodes]);output_coordinates[:,row].=point;end
    output=Mesh(output_coordinates;tris=connectivity)
    _model_validate_surface(m,tag,output,owners[live_nodes]).ok ||
        throw(ErrorException("$caller: refined Surface is invalid"))
    final_incidence=_metric_surface_incidence(NTuple{3,Int32}[_metric_column3(output.tris,column)
        for column in axes(output.tris,2)],caller)
    output_boundary=Set((remap[edge[1]],remap[edge[2]]) for edge in boundary)
    Set(edge for (edge,hits) in final_incidence if length(hits)==1)==output_boundary || throw(ErrorException(
        "$caller: refined Surface changes its retained boundary"))
    protected=Set{NTuple{2,Int32}}()
    for edge in constraints
        first,last=remap[edge[1]],remap[edge[2]]
        first>0 && last>0 || throw(ErrorException(
            "$caller: refinement deletes an embedded Curve vertex"))
        mapped=minmax(first,last)
        length(get(final_incidence,mapped,Int[]))==2 || throw(ErrorException(
            "$caller: refinement changes an actual embedded Curve cell"))
        push!(protected,mapped)
    end
    output_score(edge)=metric_edge_length(cert_field,
        _metric_column3(output_coordinates,edge[1]),_metric_column3(output_coordinates,edge[2]);
        entity=(2,tag))
    all(edge->output_score(edge)<=target,keys(final_incidence)) ||
        throw(ErrorException("$caller: final edge exceeds max_metric_edge"))
    area(mesh)=sum(triangle_area(_metric_column3(mesh.coords,mesh.tris[1,column]),
        _metric_column3(mesh.coords,mesh.tris[2,column]),
        _metric_column3(mesh.coords,mesh.tris[3,column])) for column in axes(mesh.tris,2))
    if occ_chart===nothing
        initial_area=area(mesh);final_area=area(output)
    else
        # Curved facets change world area under refinement. Their chart
        # footprint must be conserved, including all trims and holes.
        uvarea(cell)=_metric_uv_area(parameters[cell[1]],parameters[cell[2]],parameters[cell[3]])
        initial_area=sum(uvarea,eachcol(mesh.tris))
        final_area=sum(i->uvarea(cells[i]),live)
    end
    isfinite(initial_area) && initial_area>0 && isfinite(final_area) &&
        isapprox(final_area,initial_area;rtol=256eps(Float64)*max(1,ntris(output)),atol=0) ||
        throw(ErrorException("$caller: refinement changes the Surface area"))
    isequal(output.coords[:,1:nnodes(mesh)],mesh.coords) &&
        numbers[live_nodes][1:nnodes(mesh)]==initial.node_tags ||
        throw(ErrorException("$caller: refinement changes a retained lower vertex"))
    curve_chains=quad_input!==nothing && quad_input.admitted ?
        _gmsh_fullquad_restored_chains(m,source,initial.curve_chains,quad_input,caller) :
        initial.curve_chains
    production=_ModelSurfaceProduction(output,numbers[live_nodes],
        owners[live_nodes],node_parameters[live_nodes],
        retained[live_nodes],node_max,labels[live],cell_max,
        Int32[remap[row] for row in birth_rows if node_alive[row]],
        initial.constructor_mesh,initial.source_node_updates,
        initial.native_recombine_events,curve_chains)
    _model_surface_recombined(m,tag) || return production
    # _finish_occ_surface pairs modes 0 and 1 once the face has its final
    # orientation. Only the full-quad pass needs the temporary Curve view.
    occ_chart!==nothing && quad_input===nothing && return production
    if quad_input===nothing
        m.meshing.recombine_algo in (0,1) || throw(ArgumentError(
            "$caller: Mesh.RecombinationAlgorithm=$(m.meshing.recombine_algo) " *
            "on Surface[$tag] is not implemented — supported values are " *
            "0 (simple), 1 (blossom), 2 (simple full-quad) and " *
            "3 (blossom full-quad)"))
    else
        # A compound Surface consumes a member's generated mesh and skips the
        # recombination stage — the scalar native producer's same parity.
        quad_input.admitted || return production
    end
    # Upstream `meshGFace` pairs the freshly generated BAMG triangles through
    # `recombineIntoQuads` before its per-entity passes — the certified
    # triangulation feeds the shared native kernel in its parametric-storage
    # form (uv rows for geometry tests, world rows for the angle/quality
    # measures and the frame's lift for relocations). Topology passes may
    # retire surface-owned interior vertices only; retained lower products
    # keep their rows bitwise.
    n_out=nnodes(output)
    uv=zeros(Float64,3,n_out)
    for (column,row) in enumerate(live_nodes)
        uv[1,column],uv[2,column]=parameters[row]
    end
    uv_product=_ModelSurfaceProduction(Mesh(uv;tris=connectivity),
        production.node_tags,production.node_owners,
        production.node_parameters,production.retained_nodes,
        production.node_high_water,production.element_tags,
        production.element_high_water,production.birth_rows)
    if quad_input!==nothing
        # Full-quad arm: pair the certified coarse triangles, subdivide each
        # retained quad (and leftover triangle) at the doubled metric size,
        # restore the halved Curve segments through the stored middles, and
        # run the second pairing stage — the shared
        # `_gmsh_native_surface_fullquad` lifecycle the scalar producer runs
        # on the same certified triangulation.
        rec,world_rows=_gmsh_native_surface_fullquad(m,tag,uv_product,
            output_coordinates,protected,frame,quad_input,caller;
            point_lift=occ_chart===nothing ? nothing : frame.lift)
        lifted=MixedMesh(copy(world_rows),rec.mesh.blocks)
        return _ModelSurfaceProduction(lifted,rec.node_tags,rec.node_owners,
            rec.node_parameters,rec.retained_nodes,rec.node_high_water,
            rec.element_tags,rec.element_high_water,rec.birth_rows,
            production.constructor_mesh,rec.source_node_updates,
            rec.native_recombine_events,production.curve_chains)
    end
    state=_native_recombine_state(uv_product,output_coordinates,frame,caller)
    _native_recombine_process!(state,m,tag,protected)
    rec=_native_recombine_export(uv_product,state,tag,caller)
    survivors=findall(state.alive)
    survivor_index=zeros(Int32,n_out)
    survivor_index[survivors].=Int32.(eachindex(survivors))
    lifted=MixedMesh(copy(state.world[:,survivors]),rec.mesh.blocks)
    return _ModelSurfaceProduction(lifted,rec.node_tags,rec.node_owners,
        rec.node_parameters,rec.retained_nodes,rec.node_high_water,
        rec.element_tags,rec.element_high_water,
        Int32[survivor_index[row] for row in production.birth_rows
              if state.alive[row]],
        production.constructor_mesh,production.source_node_updates,
        rec.native_recombine_events,production.curve_chains)
end

# ── OCC parametric front ─────────────────────────────────────────────────────
#
# The actual lower product cell set the unwrapped boundary must carry:
# consecutive node pairs of every wire Curve's actual mesh product, plus the
# degenerate apex's welded self-pair for a collapsed pole row. This is the
# curved counterpart of the planar front's `source.boundaries` — the same
# strict incidence certificate, keyed by the product's own external tags.
function _occ_metric_wanted_boundary(m,tag,authority,lookup,caller)
    wanted=Set{NTuple{2,UInt64}}()
    for loop_id in m.surfaces[tag],signed in m.loops[loop_id]
        curve=abs(signed)
        crec=get(m.curve_geometry,curve,nothing)
        if (crec!==nothing && get(crec,:occ,nothing)===:degenerate) ||
                get(m.curve_types,curve,nothing)===:degenerate
            a,_=m.curves[curve]
            uid=get(lookup,(0,a,m.points[a]),UInt64(0))
            uid==0 && throw(ArgumentError(
                "$caller: Surface[$tag] degenerate Curve[$curve] apex lacks its actual Point product"))
            push!(wanted,(uid,uid))
            continue
        end
        product=_model_mesh_product(authority,1,curve;caller)
        (product===nothing || product.entity_data===nothing) && throw(ArgumentError(
            "$caller: Surface[$tag] boundary lacks actual Curve[$curve] products"))
        data=product.entity_data
        cells_seen=0
        for block in product.blocks
            block.msh==1 || throw(ArgumentError(
                "$caller: actual Curve[$curve] products must be linear"))
            for column in axes(block.nodes,2)
                push!(wanted,minmax(data.external_node_tags[block.nodes[1,column]],
                                    data.external_node_tags[block.nodes[2,column]]))
                cells_seen+=1
            end
        end
        cells_seen==0 && throw(ArgumentError(
            "$caller: actual Curve[$curve] products carry no Line cells"))
    end
    return wanted
end

# The `Mesh.Algorithm=7` producer for parametric OCC faces. The tracked OCC
# builder supplies the unwrapped parametric sheet — the same PSLG/CDT the
# Delaunay-family policies lift — and the shared core refines it in (u,v)
# under the J'MJ pullback. Refined sheet rows weld back onto bitwise-equal
# world positions exactly like the lifted CDT does, so the periodic seam and
# degenerate poles close; the emitted mesh, certificates and production record
# all live on the welded world triangulation.
function _occ_metric_surface_refine(m,tag,field,target,node_limit,
        triangle_limit,input,options,node_high_water,element_high_water,caller;
        allow_regrade::Bool=true,local_adaptation::Bool=false,constrained_chart::Bool=false)
    sg=get(m.surface_geometry,tag,nothing)
    sg===nothing && throw(ArgumentError(
        "$caller: Surface[$tag] has no parametric OCC record"))
    if constrained_chart
        chart=_GmshOCCChart(sg,_GmshOCCLift(sg),_GmshOCCFirstForm(sg),tag,true)
        return _metric_surface_refine(m,tag,field,target,node_limit,triangle_limit,
            input,options,node_high_water,element_high_water,caller;
            allow_regrade,local_adaptation,occ_chart=chart)
    end
    options=_mesh1d_options_with_inner_field(options,
        _metric_grading_field(field,options.lc_factor))
    saved_algorithm=m.meshing.algorithm_2d
    m.meshing.algorithm_2d=local_adaptation ? 1 : 7
    local authority,limit,unwrapped
    try
        authority,limit=_metric_surface_boundary_grade!(m,tag,field,target,
            options,input,node_high_water,caller,allow_regrade)
        _,_,_,unwrapped=_model_occ_curved_surface_mesh_tracked(
            m,tag,caller;_mesh1d_options=options,initial_only=local_adaptation,
            raw_preimage=local_adaptation &&
                (get(sg,:occ,nothing) in (:sphere,:cone,:torus) ||
                 hasproperty(sg,:natural_bounds)))
    finally
        m.meshing.algorithm_2d=saved_algorithm
    end
    # Resolve the unwrapped sheet's rows against the actual lower products:
    # curve-owned and point-owned rows keep their product UID bitwise, interior
    # rows mint fresh labels above the consumed high water — the
    # `_occ_curved_surface_production` identity contract.
    src=authority.mesh
    data_src=src===nothing ? nothing : src.entity_data
    lookup=Dict{Tuple{Int,Int32,NTuple{3,Float64}},UInt64}()
    if data_src!==nothing
        for row in 1:nnodes(src)
            entity=data_src.node_entities[row]
            entity===nothing && continue
            key=(entity[1],entity[2],
                 (src.coords[1,row],src.coords[2,row],src.coords[3,row]))
            haskey(lookup,key) || (lookup[key]=data_src.external_node_tags[row])
        end
    end
    nrows=length(unwrapped.u)
    coordinates=unwrapped.world
    parameters=NTuple{2,Float64}[(unwrapped.u[r],unwrapped.v[r]) for r in 1:nrows]
    cells=copy(unwrapped.cells)
    numbers=Vector{UInt64}(undef,nrows)
    owners=copy(unwrapped.owners)
    node_parameters=Union{Nothing,NodeParameter}[
        p===nothing ? nothing : copy(p) for p in unwrapped.params]
    retained=falses(nrows)
    next=UInt64(limit)
    for row in 1:nrows
        owner=owners[row]
        found=owner[1]<2 ? get(lookup,(owner[1],owner[2],coordinates[row]),
            UInt64(0)) : UInt64(0)
        if found!=0
            numbers[row]=found;retained[row]=true
        else
            next=_metric_surface_birth(next,1,caller,"node")
            numbers[row]=next
        end
    end
    nrows<=node_limit || throw(ArgumentError(
        "$caller: retained lower vertices exceed max_nodes"))
    length(cells)<=triangle_limit || throw(ArgumentError(
        "$caller: initial Surface exceeds max_triangles"))
    labels=UInt64[element_high_water+UInt64(i) for i in 1:length(cells)]
    cell_max=element_high_water+UInt64(length(cells))
    incidence=_metric_surface_incidence(cells,caller)
    boundary=Set(edge for (edge,hits) in incidence if length(hits)==1)
    original_boundary=Set(minmax(numbers[edge[1]],numbers[edge[2]]) for edge in boundary)
    wanted_boundary=hasproperty(sg,:natural_bounds) ?
        _occ_natural_surface_boundary(sg,parameters,numbers,caller) :
        _occ_metric_wanted_boundary(m,tag,authority,lookup,caller)
    original_boundary==wanted_boundary || throw(ArgumentError(
        "$caller: initial Surface loses its actual lower Curve-cell incidence"))
    score(edge)=metric_edge_length(field,coordinates[edge[1]],
        coordinates[edge[2]];entity=(2,tag))
    all(edge->score(edge)<=target,boundary) || throw(ArgumentError(
        "$caller: retained boundary exceeds max_metric_edge; provide finer lower Curve cells"))
    # Planar-embedding certificate for the unwrapped sheet: the lifted weld
    # repair may leave covering-position cells (a star rebuilt across the
    # seam on the covering sheet), which is fine for the welded product but
    # not a uv triangulation the parametric refinement can certify on. A
    # trimmed face covers only part of its surface's analytic parameter
    # rectangle, so the domain is measured through the sheet's own
    # boundary chain rather than the support bounds: the directed shoelace
    # sum must reproduce the signed tiled area (exactly one winding of a
    # single cover — hole loops stay admissible, a reversed hole wire
    # subtracts its enclosed area in the same sum), and every chain
    # vertex must carry exactly one outgoing edge — a 1-manifold chain.
    # Cracks, T-junctions, bowties and duplicated boundary slivers all
    # violate one of the two conditions.
    signed_a=0.0;abs_a=0.0
    for cell in cells
        pa,pb,pc=parameters[cell[1]],parameters[cell[2]],parameters[cell[3]]
        signed_a+=_metric_uv_signed(pa,pb,pc)
        abs_a+=_metric_uv_area(pa,pb,pc)
    end
    boundary_shoe=0.0
    boundary_out=Dict{Int32,Int}()
    for cell in cells,edge in _metric_surface_edges(cell)
        length(get(incidence,minmax(edge...),Int[]))==1 || continue
        pa,pb=parameters[edge[1]],parameters[edge[2]]
        boundary_shoe+=pa[1]*pb[2]-pb[1]*pa[2]
        boundary_out[edge[1]]=get(boundary_out,edge[1],0)+1
    end
    all(==(1),values(boundary_out)) && isfinite(signed_a) &&
        isfinite(abs_a) && isfinite(boundary_shoe) && abs_a>0 &&
        isapprox(abs(signed_a),abs_a;rtol=1e-9,atol=1e-9*max(1.0,abs_a)) &&
        isapprox(boundary_shoe/2,signed_a;rtol=1e-9,
                 atol=1e-9*max(1.0,abs_a)) || throw(
        ArgumentError("$caller: Mesh.Algorithm=$(local_adaptation ? 1 : 7) on Surface[$tag] requires " *
            "a planar-embedded unwrapped parametric sheet"))
    data=(coordinates=coordinates,parameters=parameters,cells=cells,
         incidence=incidence,boundary=boundary,
         local_sizes=local_adaptation ? _meshadapt_vertex_sizes(m,tag,options,
             coordinates,cells,owners) : nothing,
         collapsed_groups=hasproperty(sg,:natural_bounds) ?
             _occ_natural_collapsed_groups(sg,parameters,coordinates) : nothing,
         numbers=numbers,owners=owners,node_parameters=node_parameters,
         retained=retained,birth_rows=Int32.(1:nrows),
         labels=labels,node_max=next,cell_max=cell_max)
    state=_metric_surface_refine_core(tag,field,target,node_limit,
        triangle_limit,caller,_metric_occ_chart(sg,field,tag),
        data;local_adaptation)
    live=state.live;live_nodes=state.live_nodes
    node_max=state.node_max;cell_max=state.cell_max
    _metric_surface_quotient_ok((cells[column] for column in live),coordinates,boundary) ||
        throw(ErrorException("$caller: refined Surface quotient is not a manifold with its retained boundary"))
    # Weld the refined sheet back onto bitwise-equal world rows — the tracked
    # builder's own contract: the lowest-dimensional preimage supplies
    # ownership, cells collapsed by degenerate rows drop, and the surviving
    # edges keep their incidence.
    weld=Dict{NTuple{3,Float64},Int32}()
    remap=zeros(Int32,length(coordinates))
    kept=Int32[]
    for row in live_nodes
        r=get(weld,coordinates[row],Int32(0))
        r==0 && (push!(kept,row);r=Int32(length(kept));weld[coordinates[row]]=r)
        remap[row]=r
    end
    srcrow=Vector{Int32}(undef,length(kept))
    for (k,row) in enumerate(kept);srcrow[k]=row;end
    for row in live_nodes
        k=remap[row]
        owners[row][1]<owners[srcrow[k]][1] && (srcrow[k]=row)
    end
    out_params=Union{Nothing,NodeParameter}[
        node_parameters[srcrow[k]] for k in eachindex(srcrow)]
    # A closed seam row's canonical face parameter is the wrapped one — the
    # same fold `_gmsh_native_surface_record` applies to shared boundary rows.
    if unwrapped.period>0.0
        ulo=_occ_surface_bounds(sg)[1][1]
        for k in eachindex(srcrow)
            owners[srcrow[k]][1]==2 || continue
            p=out_params[k]
            p===nothing && continue
            out_params[k]=Elements._node_parameter(Base.setindex(p.values,
                ulo+mod(p[1]-ulo,unwrapped.period),1),length(p))
        end
    end
    out_cells=NTuple{3,Int32}[]
    out_labels=UInt64[]
    decision=0
    for column in live
        cell=cells[column]
        c=(remap[cell[1]],remap[cell[2]],remap[cell[3]])
        (c[1]==c[2] || c[2]==c[3] || c[3]==c[1]) && continue
        decision==0 && (decision=column)
        push!(out_cells,c);push!(out_labels,labels[column])
    end
    isempty(out_cells) && throw(ArgumentError(
        "$caller: Surface[$tag] parametric triangulation collapsed entirely"))
    out_coords=Matrix{Float64}(undef,3,length(kept))
    for (k,row) in enumerate(kept)
        out_coords[1,k]=coordinates[row][1]
        out_coords[2,k]=coordinates[row][2]
        out_coords[3,k]=coordinates[row][3]
    end
    # Align the patch with the face's geometric normal: the unwrapped uv-CCW
    # winding lifts to either side depending on the parametrization's
    # handedness — the tracked builder's own flip, repeated on the weld.
    # Decide on the sheet cell behind the first welded cell: its three rows
    # carry one sheet's (u,v). A welded seam or pole node keeps only its
    # first preimage, so a cell touching one would average parameters from
    # both sheets (a third of the period away on a full turn) and read the
    # normal at an unrelated point of the face. The welded rows share the
    # sheet rows' bitwise world positions.
    sheet=cells[decision]
    pa,pb,pc=parameters[sheet[1]],parameters[sheet[2]],parameters[sheet[3]]
    nn=_brep_surface_normal(sg,(pa[1]+pb[1]+pc[1])/3,(pa[2]+pb[2]+pc[2])/3)
    a,b,c=coordinates[sheet[1]],coordinates[sheet[2]],coordinates[sheet[3]]
    if _b3dot(_b3cross(_b3(b,a),_b3(c,a)),nn)<0
        for i in eachindex(out_cells)
            cell=out_cells[i];out_cells[i]=(cell[1],cell[3],cell[2])
        end
    end
    out_tris=Matrix{Int32}(undef,3,length(out_cells))
    for (i,c) in enumerate(out_cells)
        out_tris[1,i]=c[1];out_tris[2,i]=c[2];out_tris[3,i]=c[3]
    end
    output=Mesh(out_coords;tris=out_tris)
    diag=validate(output)
    diag.ok || throw(ErrorException("$caller: refined Surface is invalid — "*
        join(diag.messages,"; ")))
    # Manifold welded-boundary audit: every unwrapped boundary edge's welded
    # image either survives as the unique output perimeter edge (a real rim)
    # or appears twice — the periodic seam's two sheets closing on the same
    # world edge. Degenerate-row images collapse and cannot appear.
    welded_boundary=Dict{NTuple{2,Int32},Int}()
    for edge in boundary
        wa,wb=remap[edge[1]],remap[edge[2]]
        wa==wb && continue
        key=minmax(wa,wb)
        welded_boundary[key]=get(welded_boundary,key,0)+1
    end
    all(<=(2),values(welded_boundary)) || throw(ErrorException(
        "$caller: refined Surface boundary weld is not manifold"))
    final_incidence=_metric_surface_incidence(out_cells,caller)
    output_boundary=Set(key for (key,hits) in final_incidence if length(hits)==1)
    output_boundary==Set(key for (key,count) in welded_boundary if count==1) ||
        throw(ErrorException("$caller: refined Surface changes its retained boundary"))
    output_score(edge)=metric_edge_length(field,
        _metric_column3(out_coords,edge[1]),_metric_column3(out_coords,edge[2]);
        entity=(2,tag))
    all(edge->output_score(edge)<=target,keys(final_incidence)) || throw(
        ErrorException("$caller: final edge exceeds max_metric_edge"))
    # The planar front certifies world-area conservation; on a curved patch
    # the conserved quantity is the parametric footprint — every certified
    # operation preserves the (u,v) domain exactly.
    uv_area(cell)=_metric_uv_area(parameters[cell[1]],parameters[cell[2]],
                                  parameters[cell[3]])
    initial_uv=sum(uv_area,unwrapped.cells)
    final_uv=sum(uv_area(cells[column]) for column in live)
    isfinite(initial_uv) && initial_uv>0 && isfinite(final_uv) &&
        isapprox(final_uv,initial_uv;rtol=256eps(Float64)*max(1,length(live)),atol=0) ||
        throw(ErrorException("$caller: refinement changes the Surface parameter domain"))
    for row in live_nodes
        retained[row] || continue
        isequal(_metric_column3(out_coords,remap[row]),coordinates[row]) || throw(
            ErrorException("$caller: refinement changes a retained lower vertex"))
    end
    minpre=Vector{Int32}(undef,length(kept))
    for (k,row) in enumerate(kept);minpre[k]=row;end
    for row in live_nodes
        k=remap[row];row<minpre[k] && (minpre[k]=row)
    end
    return _ModelSurfaceProduction(output,numbers[srcrow],owners[srcrow],
        out_params,retained[srcrow],node_max,out_labels,cell_max,
        Int32.(sortperm(minpre)))
end

# `Mesh.Algorithm=7` dispatch entry for parametric OCC faces. Upstream's BAMG
# selector requires a metric field on curved faces — a scalar or absent
# selection rejects rather than degrading to the planar isotropic fallback,
# which has no surface parameter meaning on a non-affine chart.
function _model_occ_metric_surface_mesh(m::GeoModel,tag::Int,
        caller::AbstractString;size_field=nothing,_mesh_input=nothing,
        _mesh1d_options=nothing,_mesh_node_high_water=nothing,
        _mesh_element_high_water=UInt64(0),_boundary_regrade::Bool=true,
        _constrained_chart::Bool=false)
    options=_model_algorithm_size_options(m,_mesh1d_options,caller)
    raw=options.inner_field===nothing ? size_field : options.inner_field
    geometry=get(m.surface_geometry,tag,nothing)
    natural_plane=geometry!==nothing && get(geometry,:occ,nothing)===:plane &&
        hasproperty(geometry,:natural_bounds)
    (raw isa AbstractAnisoField || natural_plane) || throw(ArgumentError(
        "$caller: Mesh.Algorithm=7 on curved Surface[$tag] requires an " *
        "anisotropic (tensor) background size field"))
    field=opaque_field(_metric_surface_algorithm_field(m,tag,options,size_field,caller))
    return _occ_metric_surface_refine(m,tag,field,1.0,
        PIPELINE_DEFAULT_MAX_NODES,20_000_000,_mesh_input,options,
        _mesh_node_high_water,_mesh_element_high_water,caller;
        allow_regrade=_boundary_regrade,constrained_chart=_constrained_chart)
end

function _model_occ_meshadapt_surface_mesh(m::GeoModel,tag::Int,
        caller::AbstractString;size_field=nothing,_mesh_input=nothing,
        _mesh1d_options=nothing,_mesh_node_high_water=nothing,
        _mesh_element_high_water=UInt64(0),_boundary_regrade::Bool=true,
        _constrained_chart::Bool=false)
    options=_model_algorithm_size_options(m,_mesh1d_options,caller)
    field=opaque_field(_MetricIsotropicSize(_ModelAlgorithmBackgroundSize(m,2,tag,
        options,size_field,caller)))
    product=_occ_metric_surface_refine(m,tag,field,1.0,
        PIPELINE_DEFAULT_MAX_NODES,20_000_000,_mesh_input,options,
        _mesh_node_high_water,_mesh_element_high_water,caller;
        allow_regrade=_boundary_regrade,local_adaptation=true,
        constrained_chart=_constrained_chart)
    return _metric_surface_bind_constructor(m,tag,product)
end

# ── built-in ruled parametric front ───────────────────────────────────────────
#
# Upstream's BAMG selector runs `RuledSurface` GFaces parametrically too —
# `parBounds` is the blend's own unit-square (or triangular, three-generatrix)
# parameter domain and `point(u,v)` its lift, so the native producer refines a
# CDT of that domain under the patch's own J'MJ pullback. The boundary rows
# come from the actual lower Curve products exactly like the OCC front's
# unwrapped sheet: every boundary node's product UID, owner and stored
# parametric row is carried verbatim, and the same strict certificates —
# actual lower-cell incidence, retained-boundary metric edges, the
# planar-embedded-sheet shoelace — apply on the (u,v) domain. No weld pass is
# needed: the built-in ruled sheet is a single closed polygon without a
# periodic seam.
function _ruled_metric_surface_refine(m,tag,field,target,node_limit,
        triangle_limit,input,options,node_high_water,element_high_water,caller;
        allow_regrade::Bool=true,local_adaptation::Bool=false)
    options=_mesh1d_options_with_inner_field(options,
        _metric_grading_field(field,options.lc_factor))
    saved_algorithm=m.meshing.algorithm_2d
    m.meshing.algorithm_2d=local_adaptation ? 1 : 7
    local authority,limit
    try
        authority,limit=_metric_surface_boundary_grade!(m,tag,field,target,
            options,input,node_high_water,caller,allow_regrade)
    finally
        m.meshing.algorithm_2d=saved_algorithm
    end
    # The same full-quad lifecycle the planar front runs: the graded 1-D cells
    # halve into temporary coarse Curve constructors upstream's `meshGFace`
    # pairs, while the producer's certificates and interior fill run at the
    # quartered metric — the doubled element size — before the stored Curve
    # middles restore at the true bound.
    quad_input=_model_surface_recombined(m,tag) &&
        m.meshing.recombine_algo in (2,3) ?
        _gmsh_fullquad_input(m,tag,authority,element_high_water,options,caller) :
        nothing
    if quad_input!==nothing
        authority=quad_input.authority
        element_high_water=quad_input.element_high_water
        limit=max(limit,quad_input.node_high_water)
    end
    cert_field=quad_input!==nothing && quad_input.admitted ?
        _MetricScaledAniso(field,0.25) : field
    src=authority.mesh
    data_src=src===nothing ? nothing : src.entity_data
    lookup=Dict{Tuple{Int,Int32,NTuple{3,Float64}},UInt64}()
    if data_src!==nothing
        for row in 1:nnodes(src)
            entity=data_src.node_entities[row]
            entity===nothing && continue
            key=(entity[1],entity[2],
                 (src.coords[1,row],src.coords[2,row],src.coords[3,row]))
            haskey(lookup,key) || (lookup[key]=data_src.external_node_tags[row])
        end
    end
    lc=_model_lc(m)
    silent=Returns(nothing)
    lift=(u,v)->_ruled_surface_point(m,tag,u,v,caller)
    # Boundary chain per loop: walk the signed generators, resolve every
    # actual Curve product node onto the ruled domain through
    # `_ruled_curve_parameters` (the `parBounds` boundary map upstream's
    # RuledSurface reports), and close the loop's consecutive constraint
    # segments. Corner nodes shared by adjacent generators are the same Point
    # product node — deduplicated by their actual UID.
    xs=Float64[];ys=Float64[];segs=Tuple{Int,Int}[]
    row_uv=NTuple{2,Float64}[];row_world=NTuple{3,Float64}[]
    row_uid=UInt64[];row_owner=Tuple{Int,Int32}[]
    row_param=Union{Nothing,NodeParameter}[]
    by_uid=Dict{UInt64,Int}()
    for loop_id in m.surfaces[tag]
        chain=Int[]
        for signed in m.loops[loop_id]
            curve=abs(signed)
            product=_model_mesh_product(authority,1,curve;caller)
            (product===nothing || product.entity_data===nothing) &&
                throw(ArgumentError(
                    "$caller: Surface[$tag] boundary lacks actual " *
                    "Curve[$curve] products"))
            data=product.entity_data
            t0,t1=_model_curve_param_bounds(m,curve,caller)
            first_point,last_point=m.curves[curve]
            visited=Int32[]
            for block in product.blocks
                block.msh==1 || throw(ArgumentError(
                    "$caller: actual Curve[$curve] products must be linear"))
                append!(visited,vec(block.nodes))
            end
            isempty(visited) && throw(ArgumentError(
                "$caller: actual Curve[$curve] products carry no Line cells"))
            unique!(visited)
            entries=Tuple{Float64,Int}[]
            for row in visited
                entity=data.node_entities[row]
                p=data.node_parametric[row]
                parameter=if p!==nothing && !isempty(p)
                    p[1]
                elseif entity[1]==0 && Int(entity[2])==first_point
                    t0
                elseif entity[1]==0 && Int(entity[2])==last_point
                    t1
                else
                    throw(ArgumentError(
                        "$caller: actual Curve[$curve] node lacks its " *
                        "parameter"))
                end
                push!(entries,(parameter,row))
            end
            # The loop's signed order walks each generator along its own
            # parameter direction; `_ruled_curve_parameters` folds the sign
            # into the domain position itself.
            sort!(entries;by=first,alg=Base.Sort.MergeSort)
            signed<0 && reverse!(entries)
            for (parameter,row) in entries
                uid=data.external_node_tags[row]
                vertex=get(by_uid,uid,0)
                if vertex==0
                    u,v=_ruled_curve_parameters(m,tag,curve,parameter,lc,
                        false,silent,silent,caller,false)
                    (isfinite(u) && isfinite(v)) || throw(ArgumentError(
                        "$caller: Curve[$curve] node has no finite " *
                        "parameter on Surface[$tag]"))
                    vertex=length(row_uv)+1
                    by_uid[uid]=vertex
                    push!(row_uv,(u,v));push!(xs,u);push!(ys,v)
                    push!(row_world,(product.coords[1,row],
                        product.coords[2,row],product.coords[3,row]))
                    push!(row_uid,uid);push!(row_owner,data.node_entities[row])
                    p=data.node_parametric[row]
                    push!(row_param,p===nothing ? nothing : copy(p))
                end
                (isempty(chain) || chain[end]!=vertex) && push!(chain,vertex)
            end
        end
        length(chain)>1 && chain[end]==chain[1] && pop!(chain)
        length(chain)>=3 || throw(ArgumentError(
            "$caller: Surface[$tag] loop needs at least three boundary nodes"))
        for i in eachindex(chain)
            push!(segs,(chain[i],chain[mod1(i+1,length(chain))]))
        end
    end
    T=constrained_delaunay(xs,ys,segs)
    interior_mask=classify_interior(T)
    cells=NTuple{3,Int32}[]
    for t in eachindex(T.alive)
        interior_mask[t] || continue
        push!(cells,(_vert(T,t,1),_vert(T,t,2),_vert(T,t,3)))
    end
    isempty(cells) && throw(ArgumentError(
        "$caller: Surface[$tag] produced no parametric cells"))
    T.nreal<=node_limit || throw(ArgumentError(
        "$caller: retained lower vertices exceed max_nodes"))
    length(cells)<=triangle_limit || throw(ArgumentError(
        "$caller: initial Surface exceeds max_triangles"))
    # Transport the triangulation onto the product rows: every CDT vertex
    # resolves to its boundary chain row by bitwise (u,v); a vertex with no
    # chain row is a constraint-recovery Steiner point and births a fresh
    # surface-owned label above the consumed high water.
    by_uv=Dict{NTuple{2,Float64},Int}()
    for v in eachindex(row_uv);by_uv[row_uv[v]]=v;end
    coordinates=NTuple{3,Float64}[];parameters=NTuple{2,Float64}[]
    numbers=UInt64[];owners=Tuple{Int,Int32}[]
    node_parameters=Union{Nothing,NodeParameter}[]
    retained=BitVector()
    next=UInt64(limit)
    for v in 1:T.nreal
        uv=(T.x[v],T.y[v])
        brow=get(by_uv,uv,0)
        if brow!=0
            push!(coordinates,row_world[brow]);push!(numbers,row_uid[brow])
            push!(owners,row_owner[brow])
            push!(node_parameters,row_param[brow]);push!(retained,true)
        else
            next=_metric_surface_birth(next,1,caller,"node")
            push!(coordinates,lift(uv[1],uv[2]));push!(numbers,next)
            push!(owners,(2,Int32(tag)));push!(node_parameters,NodeParameter(uv[1],uv[2]))
            push!(retained,false)
        end
        push!(parameters,uv)
    end
    labels=UInt64[element_high_water+UInt64(i) for i in 1:length(cells)]
    cell_max=element_high_water+UInt64(length(cells))
    incidence=_metric_surface_incidence(cells,caller)
    boundary=Set(edge for (edge,hits) in incidence if length(hits)==1)
    original_boundary=Set(minmax(numbers[edge[1]],numbers[edge[2]]) for edge in boundary)
    wanted_boundary=_occ_metric_wanted_boundary(m,tag,authority,lookup,caller)
    original_boundary==wanted_boundary || throw(ArgumentError(
        "$caller: initial Surface loses its actual lower Curve-cell incidence"))
    score(edge)=metric_edge_length(cert_field,coordinates[edge[1]],
        coordinates[edge[2]];entity=(2,tag))
    all(edge->score(edge)<=target,boundary) || throw(ArgumentError(
        "$caller: retained boundary exceeds max_metric_edge; provide finer lower Curve cells"))
    # The same planar-embedding certificate the OCC front applies to its
    # unwrapped sheet: the directed shoelace of the boundary chain must
    # reproduce the signed tiled area and every chain vertex must carry
    # exactly one outgoing edge.
    signed_a=0.0;abs_a=0.0
    for cell in cells
        pa,pb,pc=parameters[cell[1]],parameters[cell[2]],parameters[cell[3]]
        signed_a+=_metric_uv_signed(pa,pb,pc)
        abs_a+=_metric_uv_area(pa,pb,pc)
    end
    boundary_shoe=0.0
    boundary_out=Dict{Int32,Int}()
    for cell in cells,edge in _metric_surface_edges(cell)
        length(get(incidence,minmax(edge...),Int[]))==1 || continue
        pa,pb=parameters[edge[1]],parameters[edge[2]]
        boundary_shoe+=pa[1]*pb[2]-pb[1]*pa[2]
        boundary_out[edge[1]]=get(boundary_out,edge[1],0)+1
    end
    all(==(1),values(boundary_out)) && isfinite(signed_a) &&
        isfinite(abs_a) && isfinite(boundary_shoe) && abs_a>0 &&
        isapprox(abs(signed_a),abs_a;rtol=1e-9,atol=1e-9*max(1.0,abs_a)) &&
        isapprox(boundary_shoe/2,signed_a;rtol=1e-9,
                 atol=1e-9*max(1.0,abs_a)) || throw(
        ArgumentError("$caller: Mesh.Algorithm=7 on Surface[$tag] requires " *
            "a planar-embedded ruled parameter sheet"))
    # Snapshot the initial domain footprint before the core mutates `cells`:
    # the conserved quantity on a parametric patch is the (u,v) footprint.
    initial_uv=sum(cell->_metric_uv_area(
            parameters[cell[1]],parameters[cell[2]],parameters[cell[3]]),cells)
    birth_rows=Int32.(1:T.nreal)
    data=(coordinates=coordinates,parameters=parameters,cells=cells,
         incidence=incidence,boundary=boundary,
         local_sizes=local_adaptation ? _meshadapt_vertex_sizes(m,tag,options,
             coordinates,cells,owners) : nothing,
         collapsed_groups=nothing, # the same type as for an OCC face
         numbers=numbers,owners=owners,node_parameters=node_parameters,
         retained=retained,birth_rows=birth_rows,
         labels=labels,node_max=next,cell_max=cell_max)
    state=_metric_surface_refine_core(tag,cert_field,target,node_limit,
        triangle_limit,caller,_metric_ruled_chart(m,tag,cert_field,caller),
        data;local_adaptation)
    live=state.live;live_nodes=state.live_nodes;node_alive=state.node_alive
    node_max=state.node_max;cell_max=state.cell_max
    remap=zeros(Int32,length(coordinates))
    for (index,row) in enumerate(live_nodes);remap[row]=Int32(index);end
    connectivity=Matrix{Int32}(undef,3,length(live))
    for (column,index) in enumerate(live)
        cell=cells[index]
        connectivity[:,column].=(remap[cell[1]],remap[cell[2]],remap[cell[3]])
    end
    output_coordinates=Matrix{Float64}(undef,3,length(live_nodes))
    for (row,point) in enumerate(coordinates[live_nodes])
        output_coordinates[:,row].=point
    end
    # Align the patch winding with the ruled face's parametric normal — the
    # CDT cells are consistently wound in (u,v); the blend's Jacobian decides
    # which world side they face.
    cell=Tuple(connectivity[:,1])
    um=0.0;vm=0.0
    for vertex in cell
        uvp=parameters[live_nodes[vertex]]
        um+=uvp[1];vm+=uvp[2]
    end
    um/=3.0;vm/=3.0
    nn=_ruled_surface_normal(m,tag,um,vm,caller)
    pa=output_coordinates[:,cell[1]];pb=output_coordinates[:,cell[2]]
    pc=output_coordinates[:,cell[3]]
    n3=_b3cross(_b3(pb,pa),_b3(pc,pa))
    if _b3dot(n3,nn)<0
        flipped=Matrix{Int32}(undef,3,length(live))
        flipped[1,:].=connectivity[1,:]
        flipped[2,:].=connectivity[3,:]
        flipped[3,:].=connectivity[2,:]
        connectivity=flipped
    end
    output=Mesh(output_coordinates;tris=connectivity)
    validate(output).ok || throw(ErrorException(
        "$caller: refined Surface is invalid"))
    final_incidence=_metric_surface_incidence(
        NTuple{3,Int32}[_metric_column3(output.tris,column) for column in axes(output.tris,2)],caller)
    output_boundary=Set((remap[edge[1]],remap[edge[2]]) for edge in boundary)
    Set(edge for (edge,hits) in final_incidence if length(hits)==1)==
        output_boundary || throw(ErrorException(
            "$caller: refined Surface changes its retained boundary"))
    output_score(edge)=metric_edge_length(cert_field,
        _metric_column3(output_coordinates,edge[1]),
        _metric_column3(output_coordinates,edge[2]);entity=(2,tag))
    all(edge->output_score(edge)<=target,keys(final_incidence)) ||
        throw(ErrorException("$caller: final edge exceeds max_metric_edge"))
    # The conserved quantity on a parametric patch is the (u,v) footprint —
    # every certified operation preserves the domain exactly.
    final_uv=sum(column->_metric_uv_area(
            parameters[cells[column][1]],parameters[cells[column][2]],
            parameters[cells[column][3]]),live)
    isfinite(initial_uv) && initial_uv>0 && isfinite(final_uv) &&
        isapprox(final_uv,initial_uv;rtol=256eps(Float64)*max(1,length(live)),
                 atol=0) ||
        throw(ErrorException(
            "$caller: refinement changes the Surface parameter domain"))
    for row in live_nodes
        retained[row] || continue
        isequal(_metric_column3(output_coordinates,remap[row]),coordinates[row]) ||
            throw(ErrorException(
                "$caller: refinement changes a retained lower vertex"))
    end
    production=_ModelSurfaceProduction(output,numbers[live_nodes],
        owners[live_nodes],node_parameters[live_nodes],
        retained[live_nodes],node_max,labels[live],cell_max,
        Int32[remap[row] for row in birth_rows if node_alive[row]])
    _model_surface_recombined(m,tag) || return production
    if quad_input===nothing
        m.meshing.recombine_algo in (0,1) || throw(ArgumentError(
            "$caller: Mesh.RecombinationAlgorithm=$(m.meshing.recombine_algo) " *
            "on Surface[$tag] is not implemented — supported values are " *
            "0 (simple), 1 (blossom), 2 (simple full-quad) and " *
            "3 (blossom full-quad)"))
    else
        # A compound Surface consumes a member's generated mesh and skips the
        # recombination stage — the scalar native producer's same parity.
        quad_input.admitted || return production
    end
    # The same post-refinement pairing the planar front runs — the certified
    # triangulation feeds the shared native kernel in its parametric-storage
    # form, with the ruled lift keeping relocations on the patch.
    n_out=nnodes(output)
    uv=zeros(Float64,3,n_out)
    for (column,row) in enumerate(live_nodes)
        uv[1,column],uv[2,column]=parameters[row]
    end
    uv_product=_ModelSurfaceProduction(Mesh(uv;tris=connectivity),
        production.node_tags,production.node_owners,
        production.node_parameters,production.retained_nodes,
        production.node_high_water,production.element_tags,
        production.element_high_water,production.birth_rows)
    if quad_input!==nothing
        # Full-quad arm on the ruled patch's own chart: boundary middles map
        # through the generatrix parameter map (gmshEdge::reparamOnFace) or
        # the corner vertex map, and subdivision middles/centers lift back
        # onto the patch through `_ruled_surface_point`.
        middle_uv_of=function(payload,point)
            if payload.owner[1]==1
                value=payload.parameter===nothing || isempty(payload.parameter) ?
                    0.0 : payload.parameter[1]
                return _ruled_curve_parameters(m,tag,Int(payload.owner[2]),value,lc,
                    false,silent,silent,caller,false)
            end
            return _ruled_vertex_parameters(m,tag,Int(payload.owner[2]),lc,
                true,silent,silent,caller,false)
        end
        rec,world_rows=_gmsh_native_surface_fullquad(m,tag,uv_product,
            output_coordinates,nothing,nothing,quad_input,caller;
            lift,middle_uv_of,point_lift=lift)
        lifted=MixedMesh(copy(world_rows),rec.mesh.blocks)
        return _ModelSurfaceProduction(lifted,rec.node_tags,rec.node_owners,
            rec.node_parameters,rec.retained_nodes,rec.node_high_water,
            rec.element_tags,rec.element_high_water,rec.birth_rows,
            production.constructor_mesh,rec.source_node_updates,
            rec.native_recombine_events,production.curve_chains)
    end
    state=_native_recombine_state_lift(uv_product,output_coordinates,lift,
        caller)
    _native_recombine_process!(state,m,tag,nothing)
    rec=_native_recombine_export(uv_product,state,tag,caller)
    survivors=findall(state.alive)
    survivor_index=zeros(Int32,n_out)
    survivor_index[survivors].=Int32.(eachindex(survivors))
    lifted=MixedMesh(copy(state.world[:,survivors]),rec.mesh.blocks)
    return _ModelSurfaceProduction(lifted,rec.node_tags,rec.node_owners,
        rec.node_parameters,rec.retained_nodes,rec.node_high_water,
        rec.element_tags,rec.element_high_water,
        Int32[survivor_index[row] for row in production.birth_rows
              if state.alive[row]],
        production.constructor_mesh,production.source_node_updates,
        rec.native_recombine_events,production.curve_chains)
end

"""
    mesh_model_surface(model, tag, field::AbstractAnisoField;
                       max_metric_edge=1.0, max_nodes=10_000_000,
                       max_triangles=20_000_000) -> Mesh

Generate an ordinary planar triangular Surface using a spatially varying tensor
field. Interior refinement prefers metric-Delaunay Steiner insertions at
certified circumcenters, falls back to conforming edge bisection that measures
the full world-coordinate metric — equivalently its tangential pullback — at
both endpoints and the midpoint of every edge, and finishes with certified
metric flip and vertex-removal sweeps so the count tracks the prescribed
density. The output satisfies
`metric_edge_length(field,a,b)<=max_metric_edge`.

Actual lower Point/Curve products retain their UID, XYZ and incidence. Embedded
Points and Curves are supported on planar Surfaces; interior Curve cells remain
Surface edges with two incident cells, and supplied Points on a Curve split its
actual chain. Lower Curve cells must already satisfy the requested bound: coarse
edges are rejected instead of replacing owned cells. Planar boundaries, including
holes and geometric curved boundaries, are supported. Recombination algorithms 0–3 recombine the certified
triangulation through the shared native pairing and full-quad subdivision
kernels (algorithms 2/3 first halve the 1-D mesh and mesh at doubled metric
size, then restore the stored Curve middles). Periodic masters retain the final
owned constructor for the ordinary copy producer; a slave is generated through
that producer. Transfinite and extruded Surfaces retain their separate paths.
Per-Surface elliptic smoothing is a transfinite attribute. New vertices and cells
have owned constructor births; resource and representability failures return no
partial mesh or model mutation. The supplied field, including any explicit
wrapper, is used as given.

This explicit tensor overload leaves the existing native scalar generation path
unchanged. It does not claim BAMG ordering, native anisotropic API generation, a
minimum triangle angle, or pointwise bounds between the three metric samples.
"""
function mesh_model_surface(m::GeoModel,tag::Integer,field::AbstractAnisoField;
        max_metric_edge=1.0,max_nodes=PIPELINE_DEFAULT_MAX_NODES,max_triangles=20_000_000,
        _mesh_input=nothing,_mesh1d_options=nothing,_mesh_node_high_water=nothing,
        _mesh_element_high_water=UInt64(0),_return_surface_production=false,
        _boundary_regrade::Bool=true)
    caller="mesh_model_surface tensor metric"
    target=pipeline_float(max_metric_edge,caller,"max_metric_edge")
    target>0 || throw(ArgumentError("$caller: max_metric_edge must be positive"))
    node_limit=pipeline_limit(max_nodes,caller,"max_nodes",typemax(Int32))
    triangle_limit=pipeline_limit(max_triangles,caller,"max_triangles",typemax(Int32)÷2)
    t=_tag(tag,caller,2);_metric_surface_admit(m,t,caller)
    working=_model_mesh_transaction_copy(m)
    options=_model_algorithm_size_options(working,_mesh1d_options,caller)
    product=_metric_surface_refine(working,t,opaque_field(field),target,node_limit,triangle_limit,
        _mesh_input,options,_mesh_node_high_water,_mesh_element_high_water,caller;
        allow_regrade=_boundary_regrade)
    product=_metric_surface_bind_constructor(working,t,product)
    return _return_surface_production ? product : product.mesh
end

# ── `Mesh.Algorithm=7` (upstream BAMG selector) ──────────────────────────────
#
# The ordinary surface dispatcher resolves algorithm 7 to the conforming
# tensor-bisection producer above — the native metric-driven construction for
# planar Surfaces, not a renamed BAMG. Its metric is the selected tensor-valued
# background field; when the selection is scalar — or no field is selected at
# all — the ordinary size context is wrapped as the isotropic metric I/h²,
# which is BAMG's own scalar fallback. The bisection target is the BAMG unit
# metric length 1.0.

# Scalar sizing context as the isotropic metric I/h²: `_ModelAlgorithmBackgroundSize`
# already evaluates BGM_MeshSize (raw field or the `size_field` argument, the
# curvature and callback terms, the CTX::lc cap, the lcMin/lcMax clamp and
# lcFactor), so wrapping it keeps the fallback on the exact scalar contract.
struct _MetricIsotropicSize{F} <: AbstractAnisoField
    size::F
end

metric_at(field::_MetricIsotropicSize,x,y,z)=isotropic_metric(field.size(x,y,z))

# `BGM_MeshMetric`'s isotropic case, the algorithm-7 scalar metric: the base
# size — CTX::lc clamped into [lcMin, lcMax]; a Surface has no Point or entity
# size term — intersected with I/L² of the scalar background field (or the
# `size_field` argument) and the curvature and callback terms, then the lcFactor
# rescale. Unlike `BGM_MeshSize` (`_ModelAlgorithmBackgroundSize`), lcMin bounds
# only that base, so a field size below it is kept. Gmsh 4.15.2, unit square,
# MathEval 0.02 as background: 5,732 BAMG triangles with and without
# Mesh.MeshSizeMin=0.05, while Frontal-Delaunay drops to 940.
struct _MetricBackgroundIsotropic{B}
    background::B # _ModelAlgorithmBackgroundSize (defined after this file)
end

function (size::_MetricBackgroundIsotropic)(x,y,z)::Float64
    background=size.background;options=background.options
    dimension=background.dimension;tag=background.tag
    base=_model_algorithm_bounded_size(background,GMSH_MAX_SIZE)
    options.inner_field===nothing && background.field===nothing &&
        options.callback===nothing && !(dimension==2 && options.from_curvature>0) &&
        return base
    value::Float64=if options.inner_field!==nothing
        _model_field_value(background.query,options.inner_field,
            Float64(x),Float64(y),Float64(z),dimension,tag)
    elseif background.field!==nothing
        size_at(background.field,x,y,z,(dimension,tag))
    else
        GMSH_MAX_SIZE
    end
    if dimension==2 && options.from_curvature>0
        parameters=model_parametrization(background.model,2,tag,[x,y,z])
        curvature=only(model_curvature(background.model,2,tag,parameters))
        curvature>0 && (value=min(value,2π/curvature/options.from_curvature))
    end
    options.callback===nothing || (value=_model_algorithm_callback(
        options.callback,dimension,tag,x,y,z,value,background.caller))
    if !(value>0)
        _model_mesh_error(options,
            "Wrong mesh element size lc = $value on entity ($dimension,$tag)")
        return base
    end
    return min(value*options.lc_factor,base)
end

# The 1-D graders (`_model_curve_bgm`, `_model_curve_bgm_metric`) and
# BGM_MeshSize end with the lcFactor rescale of the background field they read,
# while the producer's resolved field already carries that factor. Handing them
# the resolved field graded its Curves at lcFactor² (unit square, h=0.2 tensor,
# Mesh.MeshSizeFactor=0.5: 84 boundary edges instead of about 40), so they get
# it with the factor divided out: metric times lcFactor².
struct _MetricUnfactored{F<:AbstractAnisoField} <: AbstractAnisoField
    input::F
    factor::Float64
end
metric_at(field::_MetricUnfactored,x,y,z)=
    _metric_scale(metric_at(field.input,x,y,z),field.factor)
metric_at(field::_MetricUnfactored,x,y,z,entity::Tuple{T,U}) where
        {T<:Integer,U<:Integer}=
    _metric_scale(metric_at(field.input,x,y,z,entity),field.factor)
field_value(field::_MetricUnfactored,x,y,z)=
    metric_size(metric_at(field,x,y,z))
field_value(field::_MetricUnfactored,x,y,z,entity::Tuple{T,U}) where
        {T<:Integer,U<:Integer}=
    metric_size(metric_at(field,x,y,z,entity))

_metric_grading_field(field,lc_factor::Float64)=
    isfinite(lc_factor) && lc_factor>0 && lc_factor!=1 ?
        _MetricUnfactored(field,lc_factor*lc_factor) : field

# `Mesh.AnisoMax` for `Mesh.Algorithm=7`. It is no `BGM_MeshMetric` term:
# meshGFaceBamg hands it to BAMG (args[16]), whose `BoundAnisotropy` runs
# `BoundAniso2(1/anisoMax²)` on each vertex's 2x2 face metric and raises the
# smaller eigenvalue to λmax/anisoMax², refining the coarse direction until
# hmax/hmin <= anisoMax (anisoMax below 1 acts as 1). The bound acts here on
# the restriction R = T'MT to an orthonormal tangent frame T — on a plane that
# is BAMG's own metric, a Plane's parametrization being orthonormal — and the
# rank-one update M + δww' along the coarse in-plane eigenvector w gives every
# in-plane chord the bounded metric length (it depends on the plane only, not
# on the basis). Gmsh 4.15.2, unit square with h=(0.02,0.2): 552 triangles,
# 1408 with Mesh.AnisoMax=4. BAMG keeps the boundary Lines as required edges
# and leaves stretched cells along them (50/5 Lines per side either way);
# here every retained boundary cell must satisfy the face metric, so the
# Lines of the face's coarse direction are graded under the bounded metric
# too. `tangent(x,y,z)` returns T.
struct _MetricTangentAnisoBound{F<:AbstractAnisoField,T} <: AbstractAnisoField
    input::F
    tangent::T
    coefficient::Float64
end

_metric_aniso_bound_active(aniso_max::Float64)=!isnan(aniso_max) && aniso_max<1e33

function _metric_tangent_aniso_bound(field,tangent,aniso_max::Float64)
    _metric_aniso_bound_active(aniso_max) || return field
    return _MetricTangentAnisoBound(field,tangent,inv(max(aniso_max,1.0))^2)
end

# An orthonormal tangent frame of the plane normal to `normal`.
function _metric_tangent_frame(normal)
    n=_b3unit((Float64(normal[1]),Float64(normal[2]),Float64(normal[3])))
    reference=abs(n[1])<=abs(n[2]) && abs(n[1])<=abs(n[3]) ? (1.0,0.0,0.0) :
        abs(n[2])<=abs(n[3]) ? (0.0,1.0,0.0) : (0.0,0.0,1.0)
    first=_b3unit(_b3cross(n,reference))
    return first,_b3cross(n,first)
end

@inline _metric_quadratic(m,a,b)=
    m.m11*a[1]*b[1]+m.m22*a[2]*b[2]+m.m33*a[3]*b[3]+
    m.m12*(a[1]*b[2]+a[2]*b[1])+m.m13*(a[1]*b[3]+a[3]*b[1])+
    m.m23*(a[2]*b[3]+a[3]*b[2])

function _metric_bound_tangent(m::Metric3,frame,coefficient::Float64)
    frame===nothing && return m
    t1,t2=frame
    a=_metric_quadratic(m,t1,t1);b=_metric_quadratic(m,t1,t2)
    c=_metric_quadratic(m,t2,t2)
    (isfinite(a) && isfinite(b) && isfinite(c)) || return m
    largest=(a+c)/2+hypot((a-c)/2,b)
    largest>0 || return m
    # The determinant over the larger root keeps the smaller one accurate
    # when the restriction is strongly anisotropic.
    smallest=max((a*c-b*b)/largest,0.0)
    increment=largest*coefficient-smallest
    increment>0 || return m
    # Eigenvector of the smaller root: the better conditioned of the two
    # rows of R - λI.
    v=if b==0
        a<=c ? (1.0,0.0) : (0.0,1.0)
    else
        first=(b,smallest-a);second=(smallest-c,b)
        hypot(first...)>=hypot(second...) ? first : second
    end
    scale=hypot(v...)
    w=_b3unit(((v[1]*t1[1]+v[2]*t2[1])/scale,(v[1]*t1[2]+v[2]*t2[2])/scale,
               (v[1]*t1[3]+v[2]*t2[3])/scale))
    return Metric3(m.m11+increment*w[1]*w[1],m.m22+increment*w[2]*w[2],
        m.m33+increment*w[3]*w[3],m.m12+increment*w[1]*w[2],
        m.m13+increment*w[1]*w[3],m.m23+increment*w[2]*w[3])
end

metric_at(field::_MetricTangentAnisoBound,x,y,z)=
    _metric_bound_tangent(metric_at(field.input,x,y,z),
        field.tangent(x,y,z),field.coefficient)
metric_at(field::_MetricTangentAnisoBound,x,y,z,entity::Tuple{T,U}) where
        {T<:Integer,U<:Integer}=
    _metric_bound_tangent(metric_at(field.input,x,y,z,entity),
        field.tangent(x,y,z),field.coefficient)
field_value(field::_MetricTangentAnisoBound,x,y,z)=
    metric_size(metric_at(field,x,y,z))
field_value(field::_MetricTangentAnisoBound,x,y,z,entity::Tuple{T,U}) where
        {T<:Integer,U<:Integer}=
    metric_size(metric_at(field,x,y,z,entity))

# Tangent frames for the bound: a plane's constant parametrization basis, or,
# on a curved chart, the plane normal to the surface at the closest point —
# the certificates also sample chord midpoints, which leave the surface.
struct _MetricPlaneTangent
    frame::NTuple{2,NTuple{3,Float64}}
end
(tangent::_MetricPlaneTangent)(x,y,z)=tangent.frame
struct _MetricOCCTangent{G}
    geometry::G
    caller::String
end
# A point without a closest surface point (a chord midpoint on a cylinder's
# axis, of a Curve meshed with one cell) has no tangent plane; its sample keeps
# the input metric, the looser one, since the bound only raises it.
function (tangent::_MetricOCCTangent)(x,y,z)
    point=(Float64(x),Float64(y),Float64(z))
    uv=_occ_surface_project(tangent.geometry,point)
    uv===nothing && return nothing
    return _metric_tangent_frame(_brep_surface_normal(tangent.geometry,
        Float64(uv[1]),Float64(uv[2])))
end
struct _MetricModelTangent
    model::GeoModel
    tag::Int
end
function (tangent::_MetricModelTangent)(x,y,z)
    m=tangent.model;tag=tangent.tag
    return _metric_tangent_frame(model_normal(m,tag,
        model_parametrization(m,2,tag,[Float64(x),Float64(y),Float64(z)])))
end

function _metric_surface_tangent(m::GeoModel,tag::Int,options,caller::AbstractString)
    geometry=get(m.surface_geometry,tag,nothing)
    if geometry!==nothing && hasproperty(geometry,:occ)
        geometry.occ===:plane && return _MetricPlaneTangent(_metric_tangent_frame(geometry.axis))
        return _MetricOCCTangent(geometry,String(caller))
    end
    _surface_type(m,tag)===:plane && return _MetricPlaneTangent(_metric_tangent_frame(
        _gmsh_native_surface_frame(m,tag,options,caller).normal))
    return _MetricModelTangent(m,tag)
end

# Resolve the producer's metric field the way `BGM_MeshMetric` resolves the
# metric BAMG reads: `options.inner_field` is the raw selected background and
# shadows the `size_field` argument. The isotropic base — CTX::lc clamped into
# [lcMin, lcMax] — is intersected with a tensor selection's metric, so it caps
# every directional size while a size below lcMin is kept (only the base is
# clamped), and lcFactor rescales the result; a scalar or absent selection
# takes the same policy's isotropic metric. A `size_field` tensor arriving
# without `inner_field` (a direct Model call) is wrapped by the same policy
# rather than used raw, matching how a scalar `size_field` is treated.
function _metric_surface_algorithm_field(m::GeoModel,tag::Int,options,
        size_field,caller::AbstractString)
    raw=options.inner_field===nothing ? size_field : options.inner_field
    if raw isa AbstractAnisoField
        lc_min=isnan(options.lc_min) ? 0.0 : options.lc_min
        lc_max=isnan(options.lc_max) ? GMSH_MAX_SIZE : options.lc_max
        lo=min(lc_min,lc_max)
        hi=max(lo,min(lc_max,options.ctx_lc))
        bounded=BoundedSize(raw;size_max=hi,factor=options.lc_factor)
        _metric_aniso_bound_active(options.aniso_max) || return bounded
        return _metric_tangent_aniso_bound(bounded,
            _metric_surface_tangent(m,tag,options,caller),options.aniso_max)
    end
    return _MetricIsotropicSize(_MetricBackgroundIsotropic(
        _ModelAlgorithmBackgroundSize(m,2,tag,options,size_field,caller)))
end

# The working model is meshed in place: the producer's lazy boundary grading
# writes `curve_params` exactly like the scalar path, while the public
# tensor endpoint keeps its own transaction copy for its no-mutation
# contract. `forced`/`param_sizes` stay with the CDT refinement path — the
# producer consumes the actual lower Curve products through its source.
function _metric_surface_algorithm_mesh(m::GeoModel,tag::Int,caller::AbstractString;
        size_field=nothing,_mesh_input=nothing,_mesh1d_options=nothing,
        _mesh_node_high_water=nothing,_mesh_element_high_water=UInt64(0),
        _boundary_regrade::Bool=true)
    _metric_surface_admit(m,tag,caller;ruled=true)
    options=_model_algorithm_size_options(m,_mesh1d_options,caller)
    field=opaque_field(_metric_surface_algorithm_field(m,tag,options,size_field,caller))
    # A declared ruled/tric patch meshes its own parameter domain — the same
    # certified tensor-bisection construction on the blend's (u,v) chart
    # rather than the planar frame.
    product=if _surface_type(m,tag) in (:ruled,:tric)
        _ruled_metric_surface_refine(m,tag,field,1.0,
            PIPELINE_DEFAULT_MAX_NODES,20_000_000,_mesh_input,options,
            _mesh_node_high_water,_mesh_element_high_water,caller;
            allow_regrade=_boundary_regrade)
    else
        _metric_surface_refine(m,tag,field,1.0,
            PIPELINE_DEFAULT_MAX_NODES,20_000_000,_mesh_input,options,
            _mesh_node_high_water,_mesh_element_high_water,caller;
            allow_regrade=_boundary_regrade)
    end
    return _metric_surface_bind_constructor(m,tag,product)
end

# Algorithm 1 uses local edge adaptation on the initial constrained mesh.
# Its scalar size context is distinct from the anisotropic cavity-insertion
# policy selected by algorithm 7, while both share geometry and certificates.
function _meshadapt_surface_algorithm_mesh(m::GeoModel,tag::Int,caller::AbstractString;
        size_field=nothing,_mesh_input=nothing,_mesh1d_options=nothing,
        _mesh_node_high_water=nothing,_mesh_element_high_water=UInt64(0),
        _boundary_regrade::Bool=true)
    _metric_surface_admit(m,tag,caller;ruled=true)
    options=_model_algorithm_size_options(m,_mesh1d_options,caller)
    field=opaque_field(_MetricIsotropicSize(_ModelAlgorithmBackgroundSize(m,2,tag,
        options,size_field,caller)))
    product=if _surface_type(m,tag) in (:ruled,:tric)
        _ruled_metric_surface_refine(m,tag,field,1.0,
            PIPELINE_DEFAULT_MAX_NODES,20_000_000,_mesh_input,options,
            _mesh_node_high_water,_mesh_element_high_water,caller;
            allow_regrade=_boundary_regrade,local_adaptation=true)
    else
        _metric_surface_refine(m,tag,field,1.0,
            PIPELINE_DEFAULT_MAX_NODES,20_000_000,_mesh_input,options,
            _mesh_node_high_water,_mesh_element_high_water,caller;
            allow_regrade=_boundary_regrade,local_adaptation=true)
    end
    return _metric_surface_bind_constructor(m,tag,product)
end
