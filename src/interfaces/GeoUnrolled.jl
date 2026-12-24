"""
    GeoUnrolled

`.geo_unrolled` serialization — the output of Gmsh 4.15.2's `-0` batch
action. Every model entity emits one `.geo` statement in a fixed order:
`cl__N` mesh-size variables in first-use order, points, then each curve
followed by its `Transfinite Curve`, each surface preceded by its lazily
emitted `Curve Loop`s and followed by `Transfinite Surface`/`Recombine
Surface`/`In` embeds, each volume preceded by its `Surface Loop`s and
followed by `Transfinite Volume`, then physical groups, size fields and
the background field. `Nurbs` curves write their control points, knots and
degree like `gmshEdge::writeGEO`.
Periodic constraints and `BSpline Surface`/`Nurbs Surface` records do not
serialize into the unrolled format upstream and are dropped, matching the
observed 4.15.2 output.
"""
module GeoUnrolled

using Printf: @sprintf
using ..Model: GeoModel, _curve_type
using ..Elements: MixedMesh
import ..StepExport

export write_geo_unrolled

const _UNROLLED_UNSET_SIZE=1e22

_gnum(x)=@sprintf("%.16g",Float64(x))

const _DIM_NAMES=("Point","Curve","Surface","Volume")

function _clvar!(clmap,clnames,size)
    get!(clmap,size) do
        push!(clnames,_gnum(size))
        length(clnames)
    end
end

function _unrolled_curve_statement(tag,kind,curves,control_points)
    kw=kind==:circle ? "Circle" : kind==:ellipse ? "Ellipse" :
       kind==:spline ? "Spline" : kind==:bspline ? "BSpline" :
       kind==:bezier ? "Bezier" : "Line"
    verts=kind==:line ? collect(get(curves,tag,(0,0))) :
          get(control_points,tag,Int[])
    return "$kw($tag) = {$(join(verts,", "))};"
end

# `gmshEdge::writeGEO` for `MSH_SEGM_NURBS`: control points with a line
# break after every eighth, the stored (float) knots with one after every
# fifth, then the inferred degree.
function _unrolled_nurbs_statement(tag,points,record)
    io=IOBuffer()
    print(io,"Nurbs($tag) = {")
    for (i,point) in enumerate(points)
        i>1 && print(io,", ")
        print(io,point)
        i%8==0 && i!=length(points) && print(io,"\n")
    end
    print(io,"}\n  Knots {")
    for (j,knot) in enumerate(record.knots)
        j>1 && print(io,", ")
        print(io,_gnum(knot))
        j%5==0 && j!=length(record.knots) && print(io,"\n        ")
    end
    print(io,"}\n  Order $(record.deg);")
    return String(take!(io))
end

# A curve has a `.geo` statement when its kind has one and its record keeps
# the point list that statement needs. OpenCASCADE curves keep analytic
# geometry instead (a circle without its centre point) and have none.
function _unrolled_curve_writable(m,tag,kind)
    kind===:line && return true
    points=get(m.curve_control_points,tag,nothing)
    points===nothing && return false
    all(point->haskey(m.points,point),points) || return false
    kind===:circle && return length(points)==3
    kind===:ellipse && return length(points)==4
    kind in (:spline,:bspline,:bezier,:polyline) && return length(points)>=2
    if kind===:nurbs
        record=get(m.curve_geometry,tag,nothing)
        return record!==nothing && hasproperty(record,:knots) && hasproperty(record,:deg)
    end
    return false
end

# The members of the physical groups and all that their statements use, by
# dimension: what `Print.GeoOnlyPhysicals` leaves in the script.
function _unrolled_physical_members(m)
    kept=ntuple(_->Set{Int}(),4)
    for ((dim,_),members) in m.physical, tag in members
        push!(kept[dim+1],abs(tag))
    end
    embedded(dim,tag)=for (d,t) in get(m.embeds,(dim,tag),NTuple{2,Int}[])
        push!(kept[d+1],t)
    end
    for tag in kept[4]
        for loop in get(m.volumes,tag,Int[]), surface in get(m.surface_loops,abs(loop),Int[])
            push!(kept[3],abs(surface))
        end
        embedded(3,tag)
    end
    for tag in kept[3]
        for loop in get(m.surfaces,tag,Int[]), curve in get(m.loops,abs(loop),Int[])
            push!(kept[2],abs(curve))
        end
        embedded(2,tag)
    end
    for tag in kept[2]
        union!(kept[1],get(m.curves,tag,()),get(m.curve_control_points,tag,()))
    end
    return kept
end

# `Physical Dim = {…}` with an auto-assigned tag does not serialize
# upstream — only named groups and explicitly numbered ones survive.
function _unrolled_physical_statement(dim,tag,name)
    label=name===nothing ? "($tag)" : "(\"$(replace(name,"\\"=>"\\\\","\""=>"\\\""))\")"
    return "Physical $(_DIM_NAMES[dim+1])$label = "
end

# `writeFieldGEO`: every field by tag, its options by name, then the
# background field. Gmsh also lists the options left at their default; only
# the ones the script set are written here, which reads back the same field.
function _unrolled_fields(io::IO,fields,background::Integer)
    for tag in sort!(collect(keys(fields)))
        spec=fields[tag]
        println(io,"Field[$tag] = $(spec.kind);")
        for name in sort!(collect(keys(spec.options)))
            println(io,"Field[$tag].$name = $(spec.options[name]);")
        end
    end
    background>0 && println(io,"Background Field = $background;")
    return nothing
end

"""
    write_geo_unrolled(io::IO, m::GeoModel; fields=Dict(), background=0,
                       labels=true, only_physicals=false)
    write_geo_unrolled(path::AbstractString, m::GeoModel; kwargs...)

Serialize `m` as a `.geo_unrolled` script matching the Gmsh 4.15.2 `-0`
output documented in the module header. `fields` maps field tags to records
with a `kind` and an `options` dictionary of evaluated `.geo` values, such as
`GeoExecution.params.fields`; `background` is the background field's tag, or
0 for none. `labels` and `only_physicals` are Gmsh's options `Print.GeoLabels`
(physical groups with their names) and `Print.GeoOnlyPhysicals` (only the
members of physical groups and what they are made of).

A model with OpenCASCADE shapes only is saved to `<path>.xao`, and the script at
`path` loads that file.
"""
function write_geo_unrolled(io::IO,m::GeoModel;fields=Dict{Int,Any}(),background::Integer=0,
                            labels::Bool=true,only_physicals::Bool=false)
    kept=only_physicals ? _unrolled_physical_members(m) : nothing
    omitted(dim,tag)=kept!==nothing && !(tag in kept[dim+1])
    clmap=Dict{Float64,Int}();clnames=String[]
    point_lines=String[]
    for tag in sort!(collect(keys(m.points)))
        x,y,z=m.points[tag]
        size=get(m.point_size,tag,_UNROLLED_UNSET_SIZE)
        # A point declared without a size stores 0 here; upstream keeps
        # `MAX_LC` for it and writes 1e+22.
        size==0 && (size=_UNROLLED_UNSET_SIZE)
        n=_clvar!(clmap,clnames,size)
        omitted(0,tag) || push!(point_lines,"Point($tag) = {$(_gnum(x)), $(_gnum(y)), " *
            "$(_gnum(z)), cl__$n};")
    end
    for (i,value) in enumerate(clnames)
        println(io,"cl__$i = $value;")
    end
    for line in point_lines
        println(io,line)
    end
    # Entities without a `.geo` statement are omitted together with every
    # loop, shell, embedding and group member that uses them; a warning
    # reports them. Gmsh writes such models to `.xao` instead.
    dropped=(Set{Int}(),Set{Int}(),Set{Int}())
    for tag in sort!(collect(keys(m.curves)))
        omitted(1,tag) && continue
        # A `Line` of more than two points reads as :polyline and is written
        # with all of them, as `gmshEdge::writeGEO` does.
        kind=_curve_type(m,tag)
        # `GEdge::writeGEO` returns early for `MSH_SEGM_BND_LAYER` — a
        # boundary-layer chapeau has no `.geo` statement.
        kind===:boundary_layer && continue
        _unrolled_curve_writable(m,tag,kind) || (push!(dropped[1],tag);continue)
        if kind===:nurbs
            # `gmshEdge::writeGEO` returns right after a Nurbs statement.
            println(io,_unrolled_nurbs_statement(tag,m.curve_control_points[tag],
                m.curve_geometry[tag]))
            continue
        end
        println(io,_unrolled_curve_statement(
            tag,kind,m.curves,m.curve_control_points))
        tf=get(m.meshing.transfinite_curves,tag,nothing)
        if tf!==nothing
            kindname=tf.kind==:bump ? "Bump" : "Progression"
            # `typeTransfinite < 0` (a `{-tag}` declaration) writes `-tag`.
            signed=getproperty(tf,:reversed)===true ? -tag : tag
            println(io,"Transfinite Curve {$signed} = $(tf.num_nodes) " *
                "Using $kindname $(_gnum(tf.coef));")
        end
        # `gmshEdge::writeGEO` spells a reversed curve mesh `Reverse Line`.
        get(m.meshing.reverse,(1,tag),false) && println(io,"Reverse Line {$tag};")
    end
    emitted_loops=Set{Int}()
    loop_written(loop)=haskey(m.loops,loop) &&
        !any(curve->abs(curve) in dropped[1],m.loops[loop])
    for tag in sort!(collect(keys(m.surfaces)))
        omitted(2,tag) && continue
        stype=get(m.surface_types,tag,:plane)
        stype in (:nurbs,:bspline_surface,:nurbs_surface) && continue
        loops=m.surfaces[tag]
        # `GFace::writeGEO` writes a non-planar surface only as a 3- or
        # 4-sided `Surface`, the one form that reads back.
        if !all(lp->loop_written(abs(lp)),loops) || (stype!==:plane &&
                !(length(loops)==1 && length(m.loops[abs(only(loops))]) in (3,4)))
            push!(dropped[2],tag)
            continue
        end
        for lp in m.surfaces[tag]
            loop=abs(lp)
            loop in emitted_loops && continue
            push!(emitted_loops,loop)
            println(io,"Curve Loop($loop) = {$(join(m.loops[loop],", "))};")
        end
        kw=stype==:plane ? "Plane Surface" : "Surface"
        println(io,"$kw($tag) = {$(join(m.surfaces[tag],", "))};")
        tf=get(m.meshing.transfinite_surfaces,tag,nothing)
        if tf!==nothing
            isempty(tf.corners) ?
                println(io,"Transfinite Surface {$tag};") :
                println(io,"Transfinite Surface {$tag} = {$(join(tf.corners,","))};")
        end
        if haskey(m.meshing.recombine,(2,tag)) ||
           haskey(m.meshing.recombine,(3,tag))
            println(io,"Recombine Surface {$tag};")
        end
        get(m.meshing.reverse,(2,tag),false) && println(io,"Reverse Surface {$tag};")
        for (edim,etag) in get(m.embeds,(2,tag),NTuple{2,Int}[])
            edim==1 && etag in dropped[1] && continue
            # `GFace::writeGEO` spells embedded curves `Line {..}`.
            println(io,"$(edim==1 ? "Line" : _DIM_NAMES[edim+1]) {$etag} In Surface {$tag};")
        end
    end
    for tag in sort!(collect(keys(m.loops)))
        tag in emitted_loops && continue
        loop_written(tag) && !any(curve->omitted(1,abs(curve)),m.loops[tag]) || continue
        println(io,"Curve Loop($tag) = {$(join(m.loops[tag],", "))};")
    end
    emitted_surface_loops=Set{Int}()
    shell_written(loop)=haskey(m.surface_loops,loop) &&
        !any(surface->abs(surface) in dropped[2],m.surface_loops[loop])
    for tag in sort!(collect(keys(m.volumes)))
        omitted(3,tag) && continue
        all(lp->shell_written(abs(lp)),m.volumes[tag]) ||
            (push!(dropped[3],tag);continue)
        for lp in m.volumes[tag]
            loop=abs(lp)
            loop in emitted_surface_loops && continue
            push!(emitted_surface_loops,loop)
            println(io,"Surface Loop($loop) = {$(join(m.surface_loops[loop],", "))};")
        end
        println(io,"Volume($tag) = {$(join(m.volumes[tag],", "))};")
        corners=get(m.meshing.transfinite_volumes,tag,nothing)
        # `GRegion::writeGEO` writes a transfinite volume without corners too.
        corners===nothing || println(io,isempty(corners) ?
            "Transfinite Volume {$tag};" :
            "Transfinite Volume {$tag} = {$(join(corners,","))};")
        for (edim,etag) in get(m.embeds,(3,tag),NTuple{2,Int}[])
            1<=edim<=2 && etag in dropped[edim] && continue
            println(io,"$(edim==1 ? "Line" : _DIM_NAMES[edim+1]) {$etag} In Volume {$tag};")
        end
    end
    for tag in sort!(collect(keys(m.surface_loops)))
        tag in emitted_surface_loops && continue
        shell_written(tag) &&
            !any(surface->omitted(2,abs(surface)),m.surface_loops[tag]) || continue
        println(io,"Surface Loop($tag) = {$(join(m.surface_loops[tag],", "))};")
    end
    for key in sort!(collect(keys(m.physical)))
        dim,tag=key
        entities=dim==0 ? m.physical[key] :
            [entity for entity in m.physical[key] if !(abs(entity) in dropped[dim])]
        isempty(entities) && continue
        name=labels ? get(m.physical_names,key,nothing) : nothing
        println(io,_unrolled_physical_statement(dim,tag,name) *
            "{$(join(entities,", "))};")
    end
    _unrolled_fields(io,fields,background)
    counts=length.(dropped)
    sum(counts)==0 || @warn "Exporting non 'built-in' CAD kernel entities in .geo " *
        "format is for debugging only: $(counts[1]) curves, $(counts[2]) surfaces " *
        "and $(counts[3]) volumes have no .geo statement and are omitted with the " *
        "entities that use them"
    return nothing
end

function write_geo_unrolled(path::AbstractString,m::GeoModel;fields=Dict{Int,Any}(),
                            background::Integer=0,kwargs...)
    if StepExport.only_shapes(m)
        # OpenCASCADE shapes have no complete `.geo` form. Like Gmsh, the script
        # loads them from an XAO file beside it.
        StepExport.write_shapes(path*".xao",m,".xao")
        text=sprint() do io
            println(io,"Merge \"",basename(path),".xao\";")
            _unrolled_fields(io,fields,background)
        end
    else
        # Serialize completely first: a failure must not truncate an older file.
        text=sprint(io->write_geo_unrolled(io,m;fields,background,kwargs...))
    end
    write(path,text)
    return path
end

"""
    write_geo_unrolled(io::IO, m::MixedMesh)

Mesh-input `-0`: upstream emits only the model's discrete point records
(without a size field — `cl__N = 1e+22`) and warns that non-built-in
entities are debugging output. Element and higher-dimension entity records
do not serialize; partition/ghost metadata is ignored.
"""
function write_geo_unrolled(io::IO,m::MixedMesh)
    data=m.entity_data
    data===nothing && return nothing
    points=sort!([entity for entity in values(data.entities) if entity.dim==0];
        by=e->Int(e.tag))
    isempty(points) && return nothing
    println(io,"cl__1 = $(_gnum(_UNROLLED_UNSET_SIZE));")
    for entity in points
        b=entity.bbox
        println(io,"Point($(entity.tag)) = {$(_gnum(b[1])), $(_gnum(b[2])), " *
            "$(_gnum(b[3])), cl__1};")
    end
    return nothing
end

function write_geo_unrolled(path::AbstractString,m::MixedMesh)
    open(path,"w") do io
        write_geo_unrolled(io,m)
    end
    return path
end

end # module GeoUnrolled
