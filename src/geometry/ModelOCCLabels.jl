# Names and colors of the parts of a CAD file. As in Gmsh, `synchronize` finds the
# entity of a name or color by its bounding box: a part keeps them when a Boolean makes
# it again, and a copy in its place gets them, too.
const _MODEL_OCC_LABEL_TOLERANCE=1e-8

function _model_occ_label!(m::GeoModel,entity,name,color=nothing,boundary=-1)
    kernel=m.occ_kernel
    push!(kernel.labels,_ModelOCCLabel(entity[1],_model_occ_shape_bbox(kernel,kernel.bindings[entity]),
        String(name),color,boundary))
    return nothing
end

function _model_occ_apply_labels!(m::GeoModel)
    kernel=m.occ_kernel
    for dim in 0:3
        labels=sort!([label for label in kernel.labels if label.dimension==dim];by=label->label.box[1],alg=MergeSort)
        isempty(labels) && continue
        starts=[label.box[1] for label in labels];colored=any(label->label.color!==nothing,labels)
        for entity in sort!([entity for entity in keys(kernel.bindings) if entity[1]==dim])
            haskey(_model_entity_dictionary(m,dim),entity[2]) || continue
            haskey(m.entity_names,entity) && (!colored || haskey(m.entity_colors,entity)) && continue
            box=_model_occ_shape_bbox(kernel,kernel.bindings[entity])
            for label in @view labels[searchsortedfirst(starts,box[1]-_MODEL_OCC_LABEL_TOLERANCE):end]
                label.box[1]>box[1]+_MODEL_OCC_LABEL_TOLERANCE && break
                all(i->abs(label.box[i]-box[i])<_MODEL_OCC_LABEL_TOLERANCE,1:6) || continue
                isempty(label.name) || haskey(m.entity_names,entity) || (m.entity_names[entity]=label.name)
                (label.color===nothing || haskey(m.entity_colors,entity)) && continue
                m.entity_colors[entity]=label.color
                label.boundary<0 && continue
                for id in _model_occ_closure(kernel,UInt64[kernel.bindings[entity]])
                    part=get(kernel.shape_tags,id,nothing)
                    part===nothing || part[1]!=label.boundary || get!(m.entity_colors,part,label.color)
                end
            end
        end
    end
    return nothing
end

# ── STEP ─────────────────────────────────────────────────────────────────────

# The colors of a file: the number of a styled item => its color as a surface and as a
# curve, each `nothing` when the style has none.
function _occ_step_colors(entities)
    colors=Dict{Int,NTuple{2,Union{Nothing,NTuple{4,Int}}}}()
    for item in values(entities)
        item.kind in ("STYLED_ITEM","OVER_RIDING_STYLED_ITEM") && length(item.args)>=3 || continue
        target=BRep._deref_entity(entities,item.args[3]);target===nothing && continue
        found=(nothing,nothing)
        for style in _occ_step_references(entities,item.args[2])
            found=map(_occ_first_color,found,_occ_step_style_colors(entities,style,0))
        end
        found==(nothing,nothing) || (colors[target.id]=found)
    end
    return colors
end
_occ_first_color(a,b)=a===nothing ? b : a

_occ_step_references(entities,arg)=filter!(!isnothing,Any[BRep._deref_entity(entities,x)
    for x in (arg isa Vector ? arg : Any[arg])])

# The style entities lead from an item to its colors through a few levels.
function _occ_step_style_colors(entities,style,depth)
    depth>8 && return (nothing,nothing)
    if style.kind=="CURVE_STYLE"
        list=length(style.args)<4 ? Any[] : _occ_step_references(entities,style.args[4])
        return (nothing,isempty(list) ? nothing : _occ_step_color(entities,first(list)))
    elseif style.kind in ("COLOUR_RGB","DRAUGHTING_PRE_DEFINED_COLOUR")
        return (_occ_step_color(entities,style),nothing)
    elseif !(style.kind in ("PRESENTATION_STYLE_ASSIGNMENT","PRESENTATION_STYLE_BY_CONTEXT","SURFACE_STYLE_USAGE",
            "SURFACE_SIDE_STYLE","SURFACE_STYLE_FILL_AREA","SURFACE_STYLE_BOUNDARY","FILL_AREA_STYLE",
            "FILL_AREA_STYLE_COLOUR","SURFACE_STYLE_RENDERING","SURFACE_STYLE_RENDERING_WITH_PROPERTIES"))
        return (nothing,nothing)
    end
    found=(nothing,nothing)
    for arg in style.args, next in _occ_step_references(entities,arg)
        found=map(_occ_first_color,found,_occ_step_style_colors(entities,next,depth+1))
    end
    return found
end

const _OCC_STEP_NAMED_COLORS=Dict("red"=>(1,0,0),"green"=>(0,1,0),"blue"=>(0,0,1),"yellow"=>(1,1,0),
    "magenta"=>(1,0,1),"cyan"=>(0,1,1),"black"=>(0,0,0),"white"=>(1,1,1))
function _occ_step_color(entities,color)
    values=color.kind=="COLOUR_RGB" && length(color.args)>=4 ? color.args[2:4] :
        color.kind=="DRAUGHTING_PRE_DEFINED_COLOUR" && !isempty(color.args) ?
        get(_OCC_STEP_NAMED_COLORS,lowercase(string(color.args[1])),nothing) : nothing
    values!==nothing && all(x->x isa Real,values) || return nothing
    return (map(_occ_color_level,Tuple(values))...,255)
end
# Halves go down: the colors of Gmsh have been through single precision.
_occ_color_level(value)=clamp(ceil(Int,value*255-0.5),0,255)

# Name and color of an imported solid; `parts` has the STEP numbers of its faces and
# curves with their tags.
function _occ_step_label!(m,entity,item,name,colors,parts)
    surface,curve=get(colors,item,(nothing,nothing))
    color=_occ_first_color(surface,curve)
    _model_occ_label!(m,entity,name,color,color===nothing ? -1 : surface===nothing ? 1 : entity[1]-1)
    return _occ_step_label_parts!(m,colors,parts)
end

function _occ_step_label_parts!(m,colors,parts)
    for (number,part) in parts
        haskey(colors,number) || continue
        surface,curve=colors[number]
        _model_occ_label!(m,part,"",_occ_first_color(surface,curve))
    end
    return nothing
end

# Free faces: the name of a part goes to a face that is all of it, a color to every
# face of the shell that has it.
function _occ_step_label_faces!(m,names,colors,parts)
    kernel=m.occ_kernel;shapes=Dict{String,Vector{Tuple{Int,Int}}}()
    for (number,face) in parts
        name=get(names,number,"")
        isempty(name) || push!(get!(()->Tuple{Int,Int}[],shapes,name),face)
    end
    for (name,faces) in shapes
        box=mapreduce(face->_model_occ_shape_bbox(kernel,kernel.bindings[face]),_model_bounds_union,unique(faces))
        push!(kernel.labels,_ModelOCCLabel(2,box,name,nothing,-1))
    end
    return _occ_step_label_parts!(m,colors,parts)
end

# The tags of the styled curves of a solid. A straight edge is known by its ends only.
function _occ_step_curve_parts!(parts,entities,d,st,kernel,colors)
    for number in keys(colors)
        edge=get(entities,number,nothing)
        edge!==nothing && edge.kind=="EDGE_CURVE" && length(edge.args)>=3 || continue
        hit=get(st.edge_map,number,nothing)
        if hit===nothing
            ends=map(edge.args[2:3]) do vertex
                entity=BRep._deref_entity(entities,vertex)
                point=entity===nothing ? nothing : BRep._deref_entity(entities,entity.args[end])
                point===nothing && return 0
                something(findfirst(p->_model_occ_vertices_coincide(p,Tuple(Float64.(point.args[end]))),d.ppos),0)
            end
            any(iszero,ends) && continue
            hit=get(d.edge,minmax(d.ptag[ends[1]],d.ptag[ends[2]]),nothing)
            hit===nothing && continue
        end
        append!(parts,[(number,kernel.shape_tags[piece]) for piece in _occ_import_pieces(st,first(hit))])
    end
    return parts
end

# The label of every solid, shell and face of a file, `Shapes/` and the name of its
# product. Several solids in one product have no name: it is that of all of them.
function _occ_step_part_names(entities)
    names=Dict{Int,String}();together=Set{Int}()
    for entity in values(entities)
        endswith(entity.kind,"SHAPE_REPRESENTATION") && length(entity.args)>=2 || continue
        solids=[part.id for part in _occ_step_references(entities,entity.args[2]) if part.kind in BRep._STEP_BREP_SOLID_KINDS]
        length(solids)>1 && union!(together,solids)
    end
    for relation in values(entities)
        relation.kind=="SHAPE_DEFINITION_REPRESENTATION" && length(relation.args)>=2 || continue
        shape=BRep._deref_entity(entities,relation.args[1]);representation=BRep._deref_entity(entities,relation.args[2])
        shape!==nothing && representation!==nothing && length(shape.args)>=3 &&
            length(representation.args)>=2 || continue
        name=_occ_step_product_name(entities,shape.args[3])
        isempty(name) && continue
        for part in _occ_step_references(entities,representation.args[2])
            names[part.id]=part.id in together ? "" : "Shapes/"*name
        end
    end
    return names,together
end
