# Native recombination stages, independently expressed from their numerical
# and topological contracts. The SDK controls are kept outside this module;
# no Gmsh or restricted matching implementation is embedded here.
struct _PrimarySurfaceContext{F,P}
    entity::Int32
    node_entities::Vector{Tuple{Int,Int32}}
    node_tags::Vector{UInt64}
    parameters::Matrix{Float64}
    evaluate::F
    parameter_present::BitVector
    project::P
    reposition::Bool
    topology_passes::Int
    smoothing::Int
    topology_admitted::Bool
    # Rows on a seam Curve of a periodic face (met twice in its loops) and
    # collapsed pole Points. Their one stored parameter sits on one side of
    # the seam, so upstream `relocateVertex` leaves every vertex whose cells
    # touch one alone ("do not take any chance"); averaging across it moved
    # cylinder nodes to the far side of the chart.
    seam::BitVector
    # The periods of the two parameters, zero for none. The end Points of a seam have one
    # stored parameter as well; next to them the copy nearest the vertex counts.
    period::NTuple{2,Float64}
end

@inline _near_copy(value,here,period)=period>0 ? value+period*round((here-value)/period) : value

function _PrimarySurfaceContext(entity,node_entities,node_tags,parameters,evaluate;
        reposition=true,topology_passes=5,smoothing=1,topology_admitted=true,
        parameter_present=trues(length(node_tags)),project=nothing,
        seam=falses(length(node_tags)),period=(0.0,0.0))
    length(node_entities)==length(node_tags)==size(parameters,2) ||
        throw(ArgumentError("native Surface context rows do not align"))
    size(parameters,1)==2 || throw(ArgumentError("native Surface context requires two parameter rows"))
    length(parameter_present)==length(node_tags) && all(value->value isa Bool,parameter_present) ||
        throw(ArgumentError("native Surface context parameter presence does not bind input rows"))
    all(owner->owner[1] in 0:3 && owner[2]>0,node_entities) ||
        throw(ArgumentError("native Surface context requires classified positive entity identities"))
    all(tag->tag isa Integer && !(tag isa Bool) && 0<tag<=typemax(UInt64),node_tags) &&
        allunique(node_tags) || throw(ArgumentError("native Surface context requires unique positive public node identities"))
    topology_passes isa Integer && !(topology_passes isa Bool) &&
        smoothing isa Integer && !(smoothing isa Bool) ||
        throw(ArgumentError("native optimization pass counts must be integers"))
    length(seam)==length(node_tags) && all(value->value isa Bool,seam) ||
        throw(ArgumentError("native Surface context seam rows do not bind input rows"))
    return _PrimarySurfaceContext(Int32(entity),Tuple{Int,Int32}[(Int(d),Int32(t)) for (d,t) in node_entities],
        UInt64.(node_tags),copy(parameters),evaluate,BitVector(parameter_present),project,Bool(reposition),Int(topology_passes),
        Int(smoothing),Bool(topology_admitted),BitVector(seam),Float64.(period))
end

# This is the affine Plane operation order used by native public evaluation
# and by relocation's successive Float64 additions.
struct _PrimaryPlaneEvaluation
    origin::NTuple{3,Float64}
    first::NTuple{3,Float64}
    second::NTuple{3,Float64}
end
@inline (plane::_PrimaryPlaneEvaluation)(u,v)=ntuple(axis->
    plane.origin[axis]+plane.first[axis]*u+plane.second[axis]*v,3)
@inline function _primary_surface_parameters(plane::_PrimaryPlaneEvaluation,point)
    delta=ntuple(axis->point[axis]-plane.origin[axis],3)
    return (_dot3(delta,plane.first),_dot3(delta,plane.second))
end
struct _PrimaryParametricEvaluation{V,U}
    value::V
    inverse::U
end
@inline (evaluation::_PrimaryParametricEvaluation)(u,v)=evaluation.value(u,v)
@inline _primary_surface_parameters(evaluation::_PrimaryParametricEvaluation,point)=
    evaluation.inverse(point)

function _primary_relocation_fraction(quality_at)
    target=quality_at(0.0)
    target>0.5 && return 0.0
    root=sqrt(5.0);ratio=(root-1.0)*0.5;complement=(3.0-root)*0.5
    lower=0.0;upper=1.0
    left=upper-ratio*(upper-lower);right=lower+ratio*(upper-lower)
    left_score=quality_at(left);right_score=quality_at(right)
    while abs(upper-lower)>=1e-6
        if left_score<right_score
            lower=left
            abs(upper-lower)<1e-6 && break
            left=right;left_score=right_score
            right=upper-complement*(upper-lower);right_score=quality_at(right)
        else
            upper=right
            abs(upper-lower)<1e-6 && break
            right=left;right_score=left_score
            left=lower+complement*(upper-lower);left_score=quality_at(left)
        end
    end
    return quality_at(lower)<target ? 0.0 : lower
end

function _signed_area(place,cell)
    a=place(cell[1])
    return sum(2:length(cell)-1) do k
        b=place(cell[k]);c=place(cell[k+1])
        ((b[1]-a[1])*(c[2]-a[2])-(b[2]-a[2])*(c[1]-a[1]))/2
    end
end

# Whether a cell covers its part of the plane once, in the direction `winding`. A
# quadrangle does, also a concave one, if one of its diagonals parts it into two such
# triangles.
_covers_once(place,t::NTuple{3},winding)=orient2(place(t[1]),place(t[2]),place(t[3]))==winding
_covers_once(place,(a,b,c,d)::NTuple{4},winding)=
    (_covers_once(place,(a,b,c),winding) && _covers_once(place,(c,d,a),winding)) ||
    (_covers_once(place,(b,c,d),winding) && _covers_once(place,(d,a,b),winding))

function _primary_relocate_vertex!(coords,parameters,triangles,quadrangles,vertex,evaluate,
                                   triangle_columns,quad_columns,period)
    before=(parameters[1,vertex],parameters[2,vertex])
    place(node)=(_near_copy(parameters[1,node],before[1],period[1]),
        _near_copy(parameters[2,node],before[2],period[2]))
    total_u=0.0;total_v=0.0;count=0
    for column in triangle_columns,node in triangles[column]
        u,v=place(node);total_u+=u;total_v+=v;count+=1
    end
    for column in quad_columns,node in quadrangles[column]
        u,v=place(node);total_u+=u;total_v+=v;count+=1
    end
    count==0 && return nothing
    reciprocal=1.0/count
    target=(total_u*reciprocal,total_v*reciprocal)
    all(isfinite,target) && all(isfinite,before) || throw(ArgumentError(
        "native relocation requires stored finite Surface parameters"))
    original=ntuple(axis->coords[axis,vertex],3)
    function quality_at(fraction)
        trial_u=target[1]*(1.0-fraction)+before[1]*fraction
        trial_v=target[2]*(1.0-fraction)+before[2]*fraction
        trial_point=evaluate(trial_u,trial_v)
        all(isfinite,trial_point) || throw(ArgumentError("native Surface evaluation is nonfinite"))
        for axis in 1:3;coords[axis,vertex]=trial_point[axis];end
        score=1.0
        try
            for column in triangle_columns
                score=_primary_min(abs(_primary_triangle_gamma(coords,triangles[column])),score)
            end
            for column in quad_columns
                score=_primary_min(_gmsh_recombine_pair_measure(coords,quadrangles[column]),score)
            end
            return score
        finally
            for axis in 1:3;coords[axis,vertex]=original[axis];end
        end
    end
    # The quality of a cell does not show that it is turned over. In the plane of the
    # parameters no cell may lose the direction of the patch.
    winding=sum(column->_signed_area(place,triangles[column]),triangle_columns;init=0.0)+
        sum(column->_signed_area(place,quadrangles[column]),quad_columns;init=0.0)<0 ? -1 : 1
    function turned(at)
        point(node)=node==vertex ? at : place(node)
        turns(cell)=_covers_once(place,cell,winding) && !_covers_once(point,cell,winding)
        return any(column->turns(triangles[column]),triangle_columns) ||
            any(column->turns(quadrangles[column]),quad_columns)
    end
    fraction=_primary_relocation_fraction(quality_at)
    u=target[1]*(1.0-fraction)+before[1]*fraction
    v=target[2]*(1.0-fraction)+before[2]*fraction
    for _ in 1:8
        turned((u,v)) || break
        u=(u+before[1])/2;v=(v+before[2])/2
    end
    turned((u,v)) && return nothing
    point=evaluate(u,v)
    all(isfinite,point) || throw(ArgumentError("native Surface evaluation is nonfinite"))
    for axis in 1:3;coords[axis,vertex]=point[axis];end
    parameters[1,vertex]=u;parameters[2,vertex]=v
    return nothing
end

function _primary_relocate_world_vertex!(coords,triangles,quadrangles,vertex,project,
                                        triangle_columns,quad_columns)
    project===nothing && throw(ArgumentError("native relocation requires a supported closest-point context"))
    total_x=0.0;total_y=0.0;total_z=0.0;count=0
    for column in triangle_columns,node in triangles[column]
        total_x+=coords[1,node];total_y+=coords[2,node];total_z+=coords[3,node];count+=1
    end
    for column in quad_columns,node in quadrangles[column]
        total_x+=coords[1,node];total_y+=coords[2,node];total_z+=coords[3,node];count+=1
    end
    count==0 && return nothing
    reciprocal=1.0/count;target=(total_x*reciprocal,total_y*reciprocal,total_z*reciprocal)
    original=ntuple(axis->coords[axis,vertex],3)
    function point_at(fraction)
        query=ntuple(axis->target[axis]*(1.0-fraction)+original[axis]*fraction,3)
        projected=project(query)
        all(isfinite,projected) || throw(ArgumentError("native Surface closest point is nonfinite"))
        return projected
    end
    function quality_at(fraction)
        trial_point=point_at(fraction)
        for axis in 1:3;coords[axis,vertex]=trial_point[axis];end
        score=1.0
        try
            for column in triangle_columns
                score=_primary_min(abs(_primary_triangle_gamma(coords,triangles[column])),score)
            end
            for column in quad_columns
                score=_primary_min(_gmsh_recombine_pair_measure(coords,quadrangles[column]),score)
            end
            return score
        finally
            for axis in 1:3;coords[axis,vertex]=original[axis];end
        end
    end
    point=point_at(_primary_relocation_fraction(quality_at))
    for axis in 1:3;coords[axis,vertex]=point[axis];end
    # An unparameterized native vertex retains empty raw parameter storage.
    return nothing
end

function _primary_relocate!(coords,triangles,quadrangles,context::_PrimarySurfaceContext)
    (!context.reposition || context.evaluate===nothing || context.smoothing<=0) && return nothing
    triangles_at=[Int[] for _ in axes(coords,2)]
    quads_at=[Int[] for _ in axes(coords,2)]
    for (column,cell) in enumerate(triangles),node in cell;push!(triangles_at[node],column);end
    for (column,cell) in enumerate(quadrangles),node in cell;push!(quads_at[node],column);end
    order=sortperm(context.node_tags)
    for _ in 1:context.smoothing,vertex in order
        context.node_entities[vertex][1]==2 || continue
        isempty(triangles_at[vertex]) && isempty(quads_at[vertex]) && continue
        (any(column->any(node->context.seam[node],triangles[column]),triangles_at[vertex]) ||
         any(column->any(node->context.seam[node],quadrangles[column]),quads_at[vertex])) && continue
        if context.parameter_present[vertex]
            _primary_relocate_vertex!(coords,context.parameters,triangles,quadrangles,vertex,
                context.evaluate,triangles_at[vertex],quads_at[vertex],context.period)
        else
            _primary_relocate_world_vertex!(coords,triangles,quadrangles,vertex,
                context.project,triangles_at[vertex],quads_at[vertex])
            # A subsequently moved parameterized neighbor reparametrizes this
            # vertex from its current XYZ; this local cache is never raw storage.
            uv=_primary_surface_parameters(context.evaluate,ntuple(axis->coords[axis,vertex],3))
            context.parameters[1,vertex]=uv[1];context.parameters[2,vertex]=uv[2]
        end
    end
    return nothing
end

# One complete degree-two pass. Repeating passes is controlled by the native
# outer stage schedule, including its final empty pass and relocation.
function _primary_collapse_degree_two(coords,triangles,quadrangles,tags,births,
                                     context::_PrimarySurfaceContext,counter)
    adjacency=[Tuple{Bool,Int}[] for _ in axes(coords,2)]
    for (column,cell) in enumerate(triangles),node in cell;push!(adjacency[node],(false,column));end
    for (column,cell) in enumerate(quadrangles),node in cell;push!(adjacency[node],(true,column));end
    touched=falses(length(quadrangles));removed=falses(size(coords,2))
    added=NTuple{4,Int32}[];added_tags=Int32[];added_births=UInt64[]
    for vertex in sortperm(context.node_tags)
        context.node_entities[vertex]==(2,context.entity) || continue
        incident=adjacency[vertex]
        length(incident)==2 && all(first,incident) || continue
        first_quad=incident[1][2];second_quad=incident[2][2]
        (touched[first_quad] || touched[second_quad]) && continue
        first_cell=quadrangles[first_quad];second_cell=quadrangles[second_quad]
        position=findfirst(==(Int32(vertex)),first_cell)
        a=first_cell[mod1(position+1,4)];b=first_cell[mod1(position+2,4)]
        c=first_cell[mod1(position+3,4)]
        remaining=Int32[node for node in second_cell if node!=vertex && node!=a && node!=c]
        # On the edge of a Surface without boundary Curves the two cells share
        # only one neighbour of the vertex. Gmsh merges them, too, and so loses
        # most of such a mesh.
        length(remaining)==1 && a in second_cell && c in second_cell || continue
        tags[first_quad]==tags[second_quad] || throw(ArgumentError(
            "native degree-two topology crosses a physical-tag boundary"))
        merged=(a,b,c,only(remaining))
        allunique(merged) || throw(ArgumentError("native degree-two topology repeats a vertex"))
        counter=Base.checked_add(counter,UInt64(1))
        push!(added,merged);push!(added_tags,tags[first_quad]);push!(added_births,counter)
        touched[first_quad]=true;touched[second_quad]=true;removed[vertex]=true
    end
    return (quadrangles=append!(quadrangles[.!touched],added),
        tags=append!(tags[.!touched],added_tags),births=append!(births[.!touched],added_births),
        removed,counter,changes=length(added))
end

# A diamond contracts the opposite degree-three vertices of one quadrangle.
# The two remaining corners must have higher valence: contracting a four-way
# degree-three patch would create doublets instead of the intended diamond.
# Keep the surviving cells' identities; only the central cell is consumed.
function _primary_patch_boundary(cells)
    edges=Dict{Tuple{Int32,Int32},Tuple{Int,Int}}()
    for cell in cells,i in 1:4
        a=cell[i];b=cell[mod1(i+1,4)];key=minmax(a,b)
        count,balance=get(edges,key,(0,0))
        edges[key]=(count+1,balance+(a<b ? 1 : -1))
    end
    boundary=Set{Tuple{Int32,Int32}}()
    for ((a,b),(count,balance)) in edges
        if count==1
            push!(boundary,balance==1 ? (a,b) : (b,a))
        elseif count!=2 || balance!=0
            return nothing
        end
    end
    return boundary
end

function _primary_quad_projection(coords,cell)
    for axes in ((1,2),(2,3),(3,1))
        reference=orient2((_projected_point(coords,cell[i],axes) for i in 1:3)...)
        reference==0 && continue
        all(i->orient2(_projected_point(coords,cell[i],axes),
            _projected_point(coords,cell[mod1(i+1,4)],axes),
            _projected_point(coords,cell[mod1(i+2,4)],axes))==reference,2:4) || continue
        return (axes,reference)
    end
    return nothing
end

function _primary_collapse_diamonds!(coords,triangles,quadrangles,tags,births,
                                     context::_PrimarySurfaceContext,sources)
    removed=falses(size(coords,2));moved=falses(size(coords,2));changes=0
    context.evaluate===nothing && return (
        quadrangles=quadrangles,tags=tags,births=births,removed=removed,moved=moved,changes=changes)
    adjacency=[Int[] for _ in axes(coords,2)]
    for (column,cell) in enumerate(quadrangles),node in cell
        push!(adjacency[node],column)
    end
    # Upstream's `touched` vertices: every triangle vertex, then the four
    # corners of each contracted quadrangle. A quadrangle with a touched
    # corner waits for the next sweep.
    touched=Set{Int32}(node for cell in triangles for node in cell)
    patched=falses(length(quadrangles));consumed=falses(length(quadrangles))
    keys=Set(Tuple(sort(collect(cell))) for cell in quadrangles)
    for (column,cell) in enumerate(quadrangles)
        patched[column] && continue
        any(node->node in touched,cell) && continue
        all(node->context.node_entities[node]==(2,context.entity),cell) || continue
        # Upstream `_removeDiamonds`: the corners 1 and 3 when both carry three
        # quadrangles, otherwise -- or when that contraction is refused --
        # corners 2 and 4.
        for (keep,drop) in ((cell[1],cell[3]),(cell[2],cell[4]))
            length(adjacency[keep])==length(adjacency[drop])==3 || continue
            _primary_try_diamond!(coords,quadrangles,tags,context,sources,keys,
                adjacency,column,cell,keep,drop,patched) || continue
            consumed[column]=true
            union!(touched,cell)
            removed[drop]=true;moved[keep]=true;changes+=1
            break
        end
    end
    return (quadrangles=quadrangles[.!consumed],tags=tags[.!consumed],
        births=births[.!consumed],removed,moved,changes)
end

# One diamond contraction of `drop` into `keep` at their parametric midpoint,
# committed only when it raises the worst shape measure of the neighbouring
# quadrangles (upstream `_tryToCollapseThatVertex`: worst_quality_new >
# worst_quality_old, with qmQuadrangle::eta) and every replacement stays a
# certified strictly convex quadrangle.
function _primary_try_diamond!(coords,quadrangles,tags,context,sources,keys,
                               adjacency,column,cell,keep,drop,touched)
    intersect(adjacency[keep],adjacency[drop])==[column] || return false
    patch=sort!(union(adjacency[keep],adjacency[drop]))
    any(index->touched[index],patch) && return false
    all(index->tags[index]==tags[column],patch) || return false
    old_cells=quadrangles[patch]
    boundary=_primary_patch_boundary(old_cells)
    boundary===nothing && return false
    any(edge->keep in edge || drop in edge,boundary) && return false
    neighbors=filter(!=(column),patch)
    old_neighbors=quadrangles[neighbors]
    replacements=[ntuple(i->nodes[i]==drop ? keep : nodes[i],4) for nodes in old_neighbors]
    all(allunique,replacements) || return false
    _primary_patch_boundary(replacements)==boundary || return false
    certificates=[_primary_quad_projection(coords,nodes) for nodes in old_neighbors]
    any(isnothing,certificates) && return false
    old_keys=[Tuple(sort(collect(nodes))) for nodes in old_neighbors]
    new_keys=[Tuple(sort(collect(nodes))) for nodes in replacements]
    allunique(new_keys) || return false
    any(key->key in keys && !(key in old_keys),new_keys) && return false
    # UV averaging is lifted through the actual surface; divide before adding so
    # opposite finite coordinates cannot overflow the midpoint.
    u=context.parameters[1,keep]*0.5+context.parameters[1,drop]*0.5
    v=context.parameters[2,keep]*0.5+context.parameters[2,drop]*0.5
    point=context.evaluate(u,v)
    all(isfinite,point) || return false
    worst_old=1.0
    for nodes in old_neighbors
        worst_old=min(worst_old,_gmsh_recombine_pair_measure(coords,nodes))
    end
    before=ntuple(axis->coords[axis,keep],3)
    for axis in 1:3;coords[axis,keep]=point[axis];end
    worst_new=1.0
    for nodes in replacements
        worst_new=min(worst_new,_gmsh_recombine_pair_measure(coords,nodes))
    end
    valid=worst_new>worst_old && all(zip(replacements,certificates)) do (nodes,certificate)
        axes,reference=certificate
        all(i->orient2(_projected_point(coords,nodes[i],axes),
            _projected_point(coords,nodes[mod1(i+1,4)],axes),
            _projected_point(coords,nodes[mod1(i+2,4)],axes))==reference,1:4) &&
            last(_quad_quality_range_result(coords,nodes))
    end
    if !valid
        for axis in 1:3;coords[axis,keep]=before[axis];end
        return false
    end
    lineage=[get(sources,key,key) for key in old_keys]
    for key in old_keys;delete!(sources,key);delete!(keys,key);end
    delete!(keys,Tuple(sort(collect(cell))))
    for (index,nodes,key,source) in zip(neighbors,replacements,new_keys,lineage)
        quadrangles[index]=nodes;sources[key]=source;push!(keys,key)
    end
    context.parameters[1,keep]=u;context.parameters[2,keep]=v
    touched[patch].=true
    return true
end

function _primary_optimized_emission(coords,source_triangles,source_tags,
                                     emission::_PrimaryWeightedEmission,context::_PrimarySurfaceContext,
                                     minimum_quality::Float64)
    size(coords,2)==length(context.node_tags) || throw(ArgumentError("native Surface context does not bind input rows"))
    triangles=NTuple{3,Int32}[];triangle_tags=Int32[];triangle_births=UInt64[]
    for column in axes(source_triangles,2)
        emission.used[column] && continue
        push!(triangles,ntuple(row->source_triangles[row,column],3))
        push!(triangle_tags,source_tags[column]);push!(triangle_births,UInt64(0))
    end
    append!(triangles,emission.triangles);append!(triangle_tags,emission.triangle_tags)
    append!(triangle_births,emission.triangle_births)
    quadrangles=copy(emission.quadrangles);quad_tags=copy(emission.quadrangle_tags)
    quad_births=copy(emission.quadrangle_births);counter=emission.factory_births
    removed=falses(size(coords,2));topology_moved=falses(size(coords,2))
    quad_sources=Dict{NTuple{4,Int32},NTuple{4,Int32}}()
    _primary_relocate!(coords,triangles,quadrangles,context)
    if context.topology_passes>0 && context.topology_admitted
        for _ in 0:context.topology_passes
            changes=0
            while true
                pass=_primary_collapse_degree_two(coords,triangles,quadrangles,quad_tags,quad_births,context,counter)
                quadrangles=pass.quadrangles;quad_tags=pass.tags;quad_births=pass.births
                counter=pass.counter;removed .|= pass.removed;changes+=pass.changes
                pass.changes==0 && break
            end
            # Upstream `removeDiamonds` repeats its sweep until none is left.
            while true
                diamonds=_primary_collapse_diamonds!(coords,triangles,quadrangles,
                    quad_tags,quad_births,context,quad_sources)
                quadrangles=diamonds.quadrangles;quad_tags=diamonds.tags;quad_births=diamonds.births
                removed .|= diamonds.removed;topology_moved .|= diamonds.moved;changes+=diamonds.changes
                diamonds.changes==0 && break
            end
            _primary_relocate!(coords,triangles,quadrangles,context)
            changes==0 && break
        end
    end
    # Split what is below the minimum quality, relocate, and split what that folded.
    for quality in (minimum_quality,0.0)
        kept=trues(length(quadrangles))
        for (index,nodes) in enumerate(quadrangles)
            split=_primary_postquality_split(coords,nodes,quality)
            split===nothing && continue
            kept[index]=false
            for (cell,offset) in zip(split.triangles,split.birth_offsets)
                push!(triangles,cell);push!(triangle_tags,quad_tags[index])
                push!(triangle_births,Base.checked_add(counter,UInt64(offset)))
            end
            counter=Base.checked_add(counter,UInt64(split.reserved))
        end
        quadrangles=quadrangles[kept];quad_tags=quad_tags[kept];quad_births=quad_births[kept]
        quality===minimum_quality && _primary_relocate!(coords,triangles,quadrangles,context)
    end
    result=_PrimaryWeightedEmission(trues(size(source_triangles,2)),triangles,triangle_tags,triangle_births,
        quadrangles,quad_tags,quad_births,counter,emission.pair_count,emission.pair_passes)
    return (emission=result,removed_nodes=removed,node_parameters=context.parameters,
        topology_moved_nodes=topology_moved,primary_quad_sources=quad_sources)
end
