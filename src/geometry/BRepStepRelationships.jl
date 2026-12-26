# Product-usage placements are a separate producer from representation maps.
# Every selected placement binds literal product and representation references;
# source definitions are never emitted as unplaced independent solids.
const _STEP_RELATIONSHIP_TRIGGERS=("NEXT_ASSEMBLY_USAGE_OCCURRENCE",
    "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION",
    "REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION","ITEM_DEFINED_TRANSFORMATION")

# These are the SI_PREFIX values in the STEP schema. Output coordinates use
# millimetres, so a declared metre prefix with exponent e has factor 10^(e+3).
const _STEP_RELATIONSHIP_SI_EXPONENTS=Dict(
    ".EXA."=>18,".PETA."=>15,".TERA."=>12,".GIGA."=>9,".MEGA."=>6,
    ".KILO."=>3,".HECTO."=>2,".DECA."=>1,".DECI."=>-1,".CENTI."=>-2,
    ".MILLI."=>-3,".MICRO."=>-6,".NANO."=>-9,".PICO."=>-12,
    ".FEMTO."=>-15,".ATTO."=>-18)

function _step_relationship_parts(entity)
    parts=entity.kind=="COMPLEX" ? entity.args : [entity]
    all(part->part isa StepEntity,parts) &&
        allunique(part.kind for part in parts) || throw(ArgumentError(
        "import_step: ambiguous complex assembly entity #$(entity.id)"))
    return Dict(part.kind=>part for part in parts)
end

function _step_relationship_entity(entities,reference,kind)
    reference isa Tuple && length(reference)==2 && reference[1]===:ref ||
        throw(ArgumentError("import_step: assembly $kind requires a literal reference"))
    entity=_deref_entity(entities,reference)
    entity!==nothing && entity.kind==kind || throw(ArgumentError(
        "import_step: assembly requires an actual $kind reference"))
    return entity
end

# One unit entity resolves to its dimension category and absolute factor —
# 10^(e+3) mm per SI length prefix, 10^e for angular SI prefixes, and a
# CONVERSION_BASED_UNIT measure recursively times its base unit's factor.
const _STEP_UNIT_CATEGORIES=("LENGTH_UNIT","PLANE_ANGLE_UNIT","SOLID_ANGLE_UNIT")
const _STEP_UNIT_MEASURES=Dict(
    "LENGTH_MEASURE"=>"LENGTH_UNIT","PLANE_ANGLE_MEASURE"=>"PLANE_ANGLE_UNIT",
    "SOLID_ANGLE_MEASURE"=>"SOLID_ANGLE_UNIT")
const _STEP_UNIT_MEASURE_WITH_UNITS=Dict(
    "LENGTH_MEASURE_WITH_UNIT"=>"LENGTH_UNIT",
    "PLANE_ANGLE_MEASURE_WITH_UNIT"=>"PLANE_ANGLE_UNIT",
    "SOLID_ANGLE_MEASURE_WITH_UNIT"=>"SOLID_ANGLE_UNIT")

# The dimensions a conversion-based unit's NAMED_UNIT states: derived (`*`),
# or a DIMENSIONAL_EXPONENTS whose seven exponents (length, mass, time,
# current, temperature, amount, luminous intensity) are the category's —
# (1,0,…,0) for a length unit, all zero for an angle unit.
function _step_conversion_dimensions_ok(entities,named_args,kind)
    named_args==Any[nothing] && return true
    length(named_args)==1 || return false
    dims=_deref_entity(entities,named_args[1])
    (dims!==nothing && dims.kind=="DIMENSIONAL_EXPONENTS" &&
     length(dims.args)==7 &&
     all(x->x isa Real && !(x isa Bool),dims.args)) || return false
    expected=kind=="LENGTH_UNIT" ? (1,0,0,0,0,0,0) : (0,0,0,0,0,0,0)
    return all(i->dims.args[i]==expected[i],1:7)
end

function _step_unit_declaration(entities,unit;depth::Int=8)
    depth>0 || throw(ArgumentError("import_step: assembly unit conversion is too deep"))
    unit_parts=_step_relationship_parts(unit)
    part_kinds=Set(keys(unit_parts))
    if haskey(unit_parts,"CONVERSION_BASED_UNIT")
        # A conversion-based unit complex still carries its dimensional
        # category part; the measure's typed value must agree with it.
        category=intersect(part_kinds,Set(_STEP_UNIT_CATEGORIES))
        length(category)==1 &&
            part_kinds==union(category,Set(("NAMED_UNIT","CONVERSION_BASED_UNIT"))) ||
            throw(ArgumentError("import_step: assembly supports explicit SI or conversion-based unit contexts only"))
        kind=only(category)
        # NAMED_UNIT's dimensions are derived for an SI unit only: a
        # conversion-based one states them (`NAMED_UNIT(#dims)`, as CATIA,
        # SolidWorks and OpenCASCADE write DEGREE and INCH), or leaves them
        # derived (`*`)
        isempty(unit_parts[kind].args) &&
            _step_conversion_dimensions_ok(entities,unit_parts["NAMED_UNIT"].args,
                                           kind) ||
            throw(ArgumentError("import_step: assembly unit declaration is malformed"))
        args=unit_parts["CONVERSION_BASED_UNIT"].args
        length(args)==2 && args[1] isa AbstractString || throw(ArgumentError(
            "import_step: assembly conversion unit is truncated"))
        measure=_deref_entity(entities,args[2])
        measure!==nothing || throw(ArgumentError("import_step: assembly unit measure is missing"))
        (haskey(_STEP_UNIT_MEASURE_WITH_UNITS,measure.kind) ||
            measure.kind=="MEASURE_WITH_UNIT") && length(measure.args)==2 ||
            throw(ArgumentError("import_step: assembly conversion measure is truncated"))
        value=measure.args[1]
        value isa StepEntity && length(value.args)==1 && value.args[1] isa Real &&
            !(value.args[1] isa Bool) && isfinite(value.args[1]) && value.args[1]>0 ||
            throw(ArgumentError("import_step: assembly conversion factor is malformed"))
        measure_kind=get(_STEP_UNIT_MEASURES,value.kind,nothing)
        measure_kind==kind || throw(ArgumentError(
            "import_step: assembly conversion measure and unit categories disagree"))
        haskey(_STEP_UNIT_MEASURE_WITH_UNITS,measure.kind) &&
            _STEP_UNIT_MEASURE_WITH_UNITS[measure.kind]!=kind && throw(ArgumentError(
            "import_step: assembly conversion measure and unit categories disagree"))
        base=_deref_entity(entities,measure.args[2])
        base!==nothing || throw(ArgumentError("import_step: assembly conversion base unit is missing"))
        declaration=_step_unit_declaration(entities,base;depth=depth-1)
        declaration.kind==kind || throw(ArgumentError(
            "import_step: assembly conversion measure and base unit categories disagree"))
        factor=value.args[1]*declaration.factor
        isfinite(factor) && factor>0 || throw(ArgumentError(
            "import_step: invalid assembly conversion factor"))
        return (kind=kind,factor=factor,name=args[1],prefix=nothing)
    end
    category=intersect(part_kinds,Set(_STEP_UNIT_CATEGORIES))
    length(category)==1 && part_kinds==union(category,Set(("NAMED_UNIT","SI_UNIT"))) ||
        throw(ArgumentError("import_step: assembly supports explicit SI or conversion-based unit contexts only"))
    kind=only(category)
    isempty(unit_parts[kind].args) && unit_parts["NAMED_UNIT"].args==Any[nothing] ||
        throw(ArgumentError("import_step: assembly unit declaration is malformed"))
    si=unit_parts["SI_UNIT"].args
    expected=kind=="LENGTH_UNIT" ? ".METRE." : kind=="PLANE_ANGLE_UNIT" ? ".RADIAN." : ".STERADIAN."
    length(si)==2 && si[2]==expected || throw(ArgumentError("import_step: invalid assembly SI unit"))
    exponent=si[1]===nothing ? 0 : get(_STEP_RELATIONSHIP_SI_EXPONENTS,si[1],nothing)
    exponent!==nothing || throw(ArgumentError("import_step: unsupported STEP SI prefix"))
    factor=kind=="LENGTH_UNIT" ? 10.0^(exponent+3) : 10.0^exponent
    isfinite(factor) && factor>0 || throw(ArgumentError("import_step: invalid assembly SI factor"))
    return (kind=kind,factor=factor,name=si[2],prefix=si[1])
end

function _step_relationship_context(entities,reference)
    context=_deref_entity(entities,reference)
    context!==nothing || throw(ArgumentError("import_step: assembly context is missing"))
    parts=_step_relationship_parts(context)
    required=Set(("REPRESENTATION_CONTEXT","GEOMETRIC_REPRESENTATION_CONTEXT",
        "GLOBAL_UNIT_ASSIGNED_CONTEXT"))
    required ⊆ Set(keys(parts)) && Set(keys(parts)) ⊆ union(required,
        Set(("GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT",))) || throw(ArgumentError(
        "import_step: assembly needs an explicit geometric unit context"))
    labels=parts["REPRESENTATION_CONTEXT"].args
    length(labels)==2 && all(value->value isa AbstractString,labels) ||
        throw(ArgumentError("import_step: assembly context labels are truncated"))
    dimension=parts["GEOMETRIC_REPRESENTATION_CONTEXT"].args
    length(dimension)==1 && dimension[1] isa Real && !(dimension[1] isa Bool) &&
        dimension[1]==3 || throw(ArgumentError("import_step: assembly context must be three-dimensional"))
    # one unit per category, the length unit among them: a context may leave
    # out the angle units it has no use for
    assigned=parts["GLOBAL_UNIT_ASSIGNED_CONTEXT"].args
    length(assigned)==1 && assigned[1] isa AbstractVector &&
        1<=length(assigned[1])<=3 &&
        allunique(assigned[1]) || throw(ArgumentError("import_step: assembly unit context is truncated"))
    kinds=Set{String}();units=Set{Int}();length_factor=0.0
    witnesses=Dict{String,NamedTuple}()
    for reference in assigned[1]
        unit=_deref_entity(entities,reference)
        unit!==nothing || throw(ArgumentError("import_step: assembly unit reference is missing"))
        declaration=_step_unit_declaration(entities,unit)
        kind=declaration.kind
        kind in kinds && throw(ArgumentError("import_step: duplicate assembly unit category"))
        push!(kinds,kind);push!(units,unit.id)
        witnesses[kind]=(id=unit.id,prefix=declaration.prefix,
            name=declaration.name,factor=declaration.factor)
        kind=="LENGTH_UNIT" && (length_factor=declaration.factor)
    end
    "LENGTH_UNIT" in kinds || throw(ArgumentError(
        "import_step: assembly unit context declares no length unit"))
    if haskey(parts,"GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT")
        uncertainty=parts["GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT"].args
        length(uncertainty)==1 && uncertainty[1] isa AbstractVector ||
            throw(ArgumentError("import_step: assembly uncertainty context is truncated"))
        for reference in uncertainty[1]
            measure=_step_relationship_entity(entities,reference,"UNCERTAINTY_MEASURE_WITH_UNIT")
            length(measure.args)==4 && all(value->value isa AbstractString,measure.args[3:4]) ||
                throw(ArgumentError("import_step: assembly uncertainty declaration is truncated"))
            value=measure.args[1];unit=_deref_entity(entities,measure.args[2])
            # An uncertainty unit may alias any equivalent declaration; its
            # resolved factor — not its entity identity — must match the
            # context length unit. Malformed units fail with their own error.
            alias=unit===nothing ? nothing : _step_unit_declaration(entities,unit)
            value isa StepEntity && value.kind=="LENGTH_MEASURE" && length(value.args)==1 &&
                value.args[1] isa Real && !(value.args[1] isa Bool) && isfinite(value.args[1]) &&
                value.args[1]>=0 && alias!==nothing && alias.kind=="LENGTH_UNIT" &&
                alias.factor==length_factor ||
                throw(ArgumentError("import_step: invalid assembly uncertainty measure"))
        end
    end
    return context.id,units,witnesses
end

# Each reader selects the dimensions its geometry needs. A solid shared by
# incompatible contexts is ambiguous. Unrepresented solids keep raw units.
function _step_representation_units(resolve,entities,representations,::Type{T}) where T
    factors=Dict{Int,T}()
    representation_factors=Dict{Int,T}()
    for entity in values(entities)
        entity.kind in representations || continue
        length(entity.args)>=3 && entity.args[2] isa AbstractVector || continue
        context=_deref_entity(entities,entity.args[end])
        context===nothing && continue
        haskey(_step_relationship_parts(context),"GLOBAL_UNIT_ASSIGNED_CONTEXT") || continue
        _,_,witnesses=_step_relationship_context(entities,entity.args[end])
        factor=resolve(witnesses)
        representation_factors[entity.id]=factor
        for reference in entity.args[2]
            item=_deref_entity(entities,reference)
            item===nothing && continue
            # A placement is interpreted in its own representation's
            # units. Different products may share the same origin frame.
            item.kind=="AXIS2_PLACEMENT_3D" && continue
            previous=get(factors,item.id,nothing)
            previous===nothing || previous==factor || throw(ArgumentError(
                "import_step: solid #$(item.id) is declared in incompatible unit contexts"))
            factors[item.id]=factor
        end
    end
    return factors,representation_factors
end

_step_member_unit_factors(entities)=first(_step_representation_units(
    units->units["LENGTH_UNIT"].factor,entities,_STEP_OCCURRENCE_REPRESENTATIONS,Float64))

function _step_relationship_transform(entities,source,target,child_units,parent_units)
    a,A=_step_occurrence_frame(entities,source)
    b,B=_step_occurrence_frame(entities,target)
    child_factor=child_units["LENGTH_UNIT"].factor
    parent_factor=parent_units["LENGTH_UNIT"].factor
    child_origin=ntuple(i->child_factor*a[i],3)
    parent_origin=ntuple(i->parent_factor*b[i],3)
    all(isfinite,(child_origin...,parent_origin...)) ||
        throw(ArgumentError("import_step: converted assembly frame origin is nonfinite"))
    rotation=ntuple(i->ntuple(j->sum(A[i][k]*B[j][k] for k in 1:3),3),3)
    translation=ntuple(i->sum(A[i][j]*(parent_origin[j]-child_origin[j]) for j in 1:3),3)
    return _step_occurrence_compose(_STEP_OCCURRENCE_IDENTITY,(rotation,translation))
end

function _step_relationship_product(entities,definition)
    length(definition.args)==4 && all(value->value isa AbstractString,definition.args[1:2]) ||
        throw(ArgumentError("import_step: assembly product definition is truncated"))
    formation=_step_relationship_entity(entities,definition.args[3],"PRODUCT_DEFINITION_FORMATION")
    length(formation.args)==3 && all(value->value isa AbstractString,formation.args[1:2]) ||
        throw(ArgumentError("import_step: assembly product formation is truncated"))
    product=_step_relationship_entity(entities,formation.args[3],"PRODUCT")
    length(product.args)==4 && all(value->value isa AbstractString,product.args[1:3]) &&
        product.args[4] isa AbstractVector && !isempty(product.args[4]) ||
        throw(ArgumentError("import_step: assembly product is truncated"))
    definition_context=_step_relationship_entity(entities,definition.args[4],"PRODUCT_DEFINITION_CONTEXT")
    length(definition_context.args)==3 && all(value->value isa AbstractString,
        definition_context.args[[1,3]]) || throw(ArgumentError("import_step: assembly product context is truncated"))
    application=_step_relationship_entity(entities,definition_context.args[2],"APPLICATION_CONTEXT")
    length(application.args)==1 && application.args[1] isa AbstractString ||
        throw(ArgumentError("import_step: assembly application context is truncated"))
    for reference in product.args[4]
        context=_step_relationship_entity(entities,reference,"PRODUCT_CONTEXT")
        length(context.args)==3 && all(value->value isa AbstractString,context.args[[1,3]]) &&
            context.args[2]==definition_context.args[2] ||
            throw(ArgumentError("import_step: incompatible assembly product contexts"))
    end
    return product,formation
end

function _step_relationship_import(entities,fill_solids)
    kinds(entity)=entity.kind=="COMPLEX" ? [part.kind for part in entity.args] : [entity.kind]
    any(entity->any(kind->kind in _STEP_RELATIONSHIP_TRIGGERS,kinds(entity)),values(entities)) || return nothing
    for entity in values(entities)
        any(kind->kind in ("ASSEMBLY_COMPONENT_USAGE","PRODUCT_DEFINITION_USAGE",
            "PRODUCT_DEFINITION_RELATIONSHIP","SPECIFIED_HIGHER_USAGE_OCCURRENCE"),
            kinds(entity)) && throw(ArgumentError("import_step: unsupported mixed assembly relationship workflow"))
        endswith(entity.kind,"SOLID") && !(entity.kind in _STEP_BREP_SOLID_KINDS) &&
            throw(ArgumentError("import_step: unsupported assembly solid #$(entity.id) $(entity.kind)"))
    end
    selected(kind)=sort!([entity for entity in values(entities) if kind in kinds(entity)];by=entity->entity.id)
    usages=selected("NEXT_ASSEMBLY_USAGE_OCCURRENCE")
    !isempty(usages) && length(usages)<=4096 ||
        throw(ArgumentError("import_step: assembly needs one to 4096 actual usages"))
    parents=Set{Int}();children=Set{Int}();outgoing=Dict{Int,Vector{StepEntity}}()
    for usage in usages
        usage.kind=="NEXT_ASSEMBLY_USAGE_OCCURRENCE" && length(usage.args)==6 &&
            all(value->value isa AbstractString,usage.args[1:3]) &&
            (usage.args[6]===nothing || usage.args[6] isa AbstractString) ||
            throw(ArgumentError("import_step: assembly usage is truncated"))
        parent=_step_relationship_entity(entities,usage.args[4],"PRODUCT_DEFINITION")
        child=_step_relationship_entity(entities,usage.args[5],"PRODUCT_DEFINITION")
        push!(parents,parent.id);push!(children,child.id)
        push!(get!(Vector{StepEntity},outgoing,parent.id),usage)
    end
    # A definition with no incoming usage is a root: multiple independent
    # product trees (and standalone products holding their own geometry)
    # expand side by side into the same occurrence assembly.
    definitions=Set(entity.id for entity in selected("PRODUCT_DEFINITION"))
    parents ⊆ definitions && children ⊆ definitions || throw(ArgumentError(
        "import_step: assembly usage endpoints are not product definitions"))
    roots=setdiff(definitions,children)
    !isempty(roots) || throw(ArgumentError(
        "import_step: assembly usages need an actual root product definition"))
    # The literal usage graph must be reachable and acyclic before any
    # expansion, fill or factory use. A definition can be both child and parent.
    reached=Set{Int}(roots);pending=collect(roots)
    while !isempty(pending)
        definition=pop!(pending)
        for usage in get(outgoing,definition,StepEntity[])
            child=usage.args[5][2]
            child in reached || (push!(reached,child);push!(pending,child))
        end
    end
    reached==definitions || throw(ArgumentError(
        "import_step: assembly has definitions unreachable from their roots"))
    indegree=Dict{Int,Int}(definition=>0 for definition in definitions)
    for usage in usages
        child=usage.args[5][2];indegree[child]+=1
    end
    queue=[definition for definition in definitions if indegree[definition]==0]
    processed=0
    while !isempty(queue)
        definition=pop!(queue);processed+=1
        for usage in get(outgoing,definition,StepEntity[])
            child=usage.args[5][2]
            (indegree[child]-=1)==0 && push!(queue,child)
        end
    end
    processed==length(definitions) || throw(ArgumentError(
        "import_step: assembly product usages form a cycle"))
    products=Dict{Int,StepEntity}();formations=Set{Int}()
    representations=Dict{Int,NamedTuple}();shape_definitions=Set{Int}()
    for definition in selected("PRODUCT_DEFINITION")
        product,formation=_step_relationship_product(entities,definition)
        products[definition.id]=product;push!(formations,formation.id)
    end
    Set(entity.id for entity in selected("PRODUCT"))==Set(product.id for product in values(products)) &&
        Set(entity.id for entity in selected("PRODUCT_DEFINITION_FORMATION"))==formations ||
        throw(ArgumentError("import_step: assembly has unreachable products or formations"))
    for binding in selected("SHAPE_DEFINITION_REPRESENTATION")
        binding.kind=="SHAPE_DEFINITION_REPRESENTATION" && length(binding.args)==2 ||
            throw(ArgumentError("import_step: assembly shape binding is truncated"))
        shape=_step_relationship_entity(entities,binding.args[1],"PRODUCT_DEFINITION_SHAPE")
        length(shape.args)==3 && all(value->value isa AbstractString,shape.args[1:2]) ||
            throw(ArgumentError("import_step: assembly product shape is truncated"))
        definition=_step_relationship_entity(entities,shape.args[3],"PRODUCT_DEFINITION")
        definition.id in definitions && !haskey(representations,definition.id) ||
            throw(ArgumentError("import_step: ambiguous assembly product shape binding"))
        representation=_deref_entity(entities,binding.args[2])
        representation!==nothing &&
            (representation.kind in _STEP_OCCURRENCE_REPRESENTATIONS ||
             representation.kind in _STEP_AUXILIARY_REPRESENTATIONS) &&
            length(representation.args)==3 && representation.args[1] isa AbstractString &&
            representation.args[2] isa AbstractVector && !isempty(representation.args[2]) &&
            allunique(representation.args[2]) ||
            throw(ArgumentError("import_step: assembly representation is truncated or unsupported"))
        auxiliary=representation.kind in _STEP_AUXILIARY_REPRESENTATIONS
        context,units,unit_witnesses=_step_relationship_context(entities,representation.args[3])
        items=StepEntity[]
        for reference in representation.args[2]
            item=_deref_entity(entities,reference)
            item!==nothing || throw(ArgumentError("import_step: assembly representation item is missing"))
            item.kind=="AXIS2_PLACEMENT_3D" && _step_occurrence_frame(entities,reference)
            push!(items,item)
        end
        representations[definition.id]=(;representation,context,units,unit_witnesses,items,auxiliary)
        push!(shape_definitions,shape.id)
    end
    Set(keys(representations))==definitions &&
        allunique(info.representation.id for info in values(representations)) ||
        throw(ArgumentError("import_step: assembly product representations are incomplete or shared ambiguously"))
    # Any definition — root, intermediate or leaf — may place literal closed
    # solids and mapped items alongside its placement frames. A mapped item
    # binds an actual REPRESENTATION_MAP whose source representation carries
    # its own declared SI context; an AXIS2 target must be a literal member of
    # the containing representation, while a Cartesian operator is validated
    # like the standalone mapped producer.
    solid_roots=Dict(entity.id=>entity for entity in _step_solid_roots(entities))
    leaf_ids=setdiff(definitions,parents)
    direct_solids=Dict{Int,Vector{StepEntity}}(definition=>StepEntity[] for definition in definitions)
    mapped_items=Dict{Int,Vector{StepEntity}}(definition=>StepEntity[] for definition in definitions)
    mapped_reps=Dict{Int,NamedTuple}();pending_sources=StepEntity[]
    function classify_rep_items(items,solids,mapped)
        member_ids=Set(item.id for item in items)
        for item in items
            if item.kind=="AXIS2_PLACEMENT_3D"
                continue
            elseif haskey(solid_roots,item.id)
                push!(solids,item)
            elseif item.kind=="MAPPED_ITEM"
                length(item.args)==3 || throw(ArgumentError(
                    "import_step: assembly mapped item is truncated"))
                map=_step_relationship_entity(entities,item.args[2],"REPRESENTATION_MAP")
                length(map.args)==2 || throw(ArgumentError(
                    "import_step: assembly representation map is truncated"))
                source=_deref_entity(entities,map.args[2])
                source!==nothing && source.kind in _STEP_OCCURRENCE_REPRESENTATIONS &&
                    length(source.args)==3 && source.args[2] isa AbstractVector &&
                    !isempty(source.args[2]) && allunique(source.args[2]) || throw(ArgumentError(
                    "import_step: assembly mapped source representation is truncated or unsupported"))
                _step_occurrence_frame(entities,map.args[1])
                target=_deref_entity(entities,item.args[3])
                if target!==nothing && target.kind=="CARTESIAN_TRANSFORMATION_OPERATOR_3D"
                    _step_occurrence_cartesian_transform(entities,target)
                else
                    frame=_step_relationship_entity(entities,item.args[3],"AXIS2_PLACEMENT_3D")
                    frame.id in member_ids || throw(ArgumentError(
                        "import_step: assembly mapped transform frame is not a literal representation member"))
                end
                push!(mapped,item);push!(pending_sources,source)
            else
                throw(ArgumentError(
                    "import_step: unsupported assembly representation item $(item.kind) #$(item.id)"))
            end
        end
        return nothing
    end
    for definition in definitions
        representations[definition].auxiliary ||
            classify_rep_items(representations[definition].items,
                direct_solids[definition],mapped_items[definition])
        definition in leaf_ids && isempty(direct_solids[definition]) &&
            isempty(mapped_items[definition]) &&
            !representations[definition].auxiliary && throw(ArgumentError(
            "import_step: each assembly leaf must bind an actual closed solid"))
    end
    # Mapped sources expand transitively; each carries its own declared SI
    # context and literal member-frame provenance like a product rep.
    while !isempty(pending_sources)
        source=pop!(pending_sources)
        haskey(mapped_reps,source.id) && continue
        context,units,unit_witnesses=_step_relationship_context(entities,source.args[3])
        items=StepEntity[]
        for reference in source.args[2]
            item=_deref_entity(entities,reference)
            item!==nothing || throw(ArgumentError(
                "import_step: assembly mapped source item is missing"))
            item.kind=="AXIS2_PLACEMENT_3D" && _step_occurrence_frame(entities,reference)
            push!(items,item)
        end
        solids=StepEntity[];mapped=StepEntity[]
        classify_rep_items(items,solids,mapped)
        mapped_reps[source.id]=(;representation=source,context,units,
            unit_witnesses,items,solids,mapped)
    end
    placed=Set{Int}()
    for vector in values(direct_solids),solid in vector
        push!(placed,solid.id)
    end
    for info in values(mapped_reps),solid in info.solids
        push!(placed,solid.id)
    end
    Set(keys(solid_roots))==placed || throw(ArgumentError(
        "import_step: assembly has unplaced closed-solid definitions"))
    Set(entity.id for entity in values(entities) if entity.kind in _STEP_OCCURRENCE_REPRESENTATIONS)==
        union(Set(info.representation.id for info in values(representations)
                  if info.representation.kind in _STEP_OCCURRENCE_REPRESENTATIONS),
              Set(keys(mapped_reps))) ||
        throw(ArgumentError("import_step: assembly has unselected shape representations"))
    placements=Dict{Int,NamedTuple}();relations=Set{Int}();transforms=Set{Int}()
    for placement in selected("CONTEXT_DEPENDENT_SHAPE_REPRESENTATION")
        placement.kind=="CONTEXT_DEPENDENT_SHAPE_REPRESENTATION" && length(placement.args)==2 ||
            throw(ArgumentError("import_step: assembly placement binding is truncated"))
        shape=_step_relationship_entity(entities,placement.args[2],"PRODUCT_DEFINITION_SHAPE")
        length(shape.args)==3 && all(value->value isa AbstractString,shape.args[1:2]) ||
            throw(ArgumentError("import_step: assembly placement product shape is truncated"))
        usage=_step_relationship_entity(entities,shape.args[3],"NEXT_ASSEMBLY_USAGE_OCCURRENCE")
        usage.id in (item.id for item in usages) && !haskey(placements,usage.id) ||
            throw(ArgumentError("import_step: duplicate or unselected assembly placement usage"))
        relation=_deref_entity(entities,placement.args[1])
        relation!==nothing || throw(ArgumentError("import_step: assembly relationship is missing"))
        parts=_step_relationship_parts(relation)
        Set(keys(parts))==Set(("REPRESENTATION_RELATIONSHIP",
            "REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION","SHAPE_REPRESENTATION_RELATIONSHIP")) ||
            throw(ArgumentError("import_step: assembly needs an actual transformed shape relationship"))
        relationship=parts["REPRESENTATION_RELATIONSHIP"].args
        transformed=parts["REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION"].args
        length(relationship)==4 && all(value->value isa AbstractString,relationship[1:2]) &&
            length(transformed)==1 && isempty(parts["SHAPE_REPRESENTATION_RELATIONSHIP"].args) ||
            throw(ArgumentError("import_step: assembly relationship is truncated"))
        parent=usage.args[4][2];child=usage.args[5][2]
        info=representations[child];parent_info=representations[parent]
        relationship[3]==(:ref,info.representation.id) &&
            relationship[4]==(:ref,parent_info.representation.id) ||
            throw(ArgumentError("import_step: relationship direction disagrees with parent/child usage"))
        # an angle unit one context leaves out constrains nothing
        info.context!=parent_info.context && all(begin
                a=get(info.unit_witnesses,kind,nothing)
                b=get(parent_info.unit_witnesses,kind,nothing)
                a===nothing || b===nothing || a.factor==b.factor
            end for kind in ("PLANE_ANGLE_UNIT","SOLID_ANGLE_UNIT")) ||
            throw(ArgumentError("import_step: assembly needs distinct compatible three-dimensional unit contexts"))
        transform=_step_relationship_entity(entities,transformed[1],"ITEM_DEFINED_TRANSFORMATION")
        length(transform.args)==4 && transform.args[1] isa AbstractString &&
            (transform.args[2]===nothing || transform.args[2] isa AbstractString) ||
            throw(ArgumentError("import_step: assembly item transformation is truncated"))
        source=_step_relationship_entity(entities,transform.args[3],"AXIS2_PLACEMENT_3D")
        target=_step_relationship_entity(entities,transform.args[4],"AXIS2_PLACEMENT_3D")
        source.id in (item.id for item in info.items) && target.id in (item.id for item in parent_info.items) ||
            throw(ArgumentError("import_step: assembly transform frames are not literal representation members"))
        rigid=_step_relationship_transform(entities,transform.args[3],transform.args[4],
            info.unit_witnesses,parent_info.unit_witnesses)
        placements[usage.id]=(;usage,parent,child,rigid)
        push!(shape_definitions,shape.id);push!(relations,relation.id);push!(transforms,transform.id)
    end
    Set(keys(placements))==Set(usage.id for usage in usages) &&
        Set(entity.id for entity in selected("PRODUCT_DEFINITION_SHAPE"))==shape_definitions &&
        Set(entity.id for entity in selected("ITEM_DEFINED_TRANSFORMATION"))==transforms &&
        Set(entity.id for entity in selected("REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION"))==relations &&
        Set(entity.id for entity in selected("REPRESENTATION_RELATIONSHIP"))==relations &&
        Set(entity.id for entity in selected("SHAPE_REPRESENTATION_RELATIONSHIP"))==relations ||
        throw(ArgumentError("import_step: assembly placement inventory is incomplete or orphaned"))
    records=NamedTuple[];surfaces=Dict{Int,Mesh}();counts=[0,0]
    root_product=Ref{StepEntity}()
    active=Set{Int}();consumed=Set{Int}();mapped_active=Set{Int}()
    visited_mapped=Set{Int}();visited_maps=Set{Int}()
    function path_label(with_names)
        parts=String["STEP PRODUCT #$(root_product[].id) $(root_product[].args[2])"]
        for (usage,product) in edges
            push!(parts,"NAUO #$(usage.id)"*(with_names ? " $(usage.args[2])" : ""))
            push!(parts,"PRODUCT #$(product.id)"*(with_names ? " $(product.args[2])" : ""))
        end
        return join(parts,"/")
    end
    function fit_text(text,budget)
        ncodeunits(text)<=budget && return text
        used=0;stop=0
        for index in eachindex(text)
            size=ncodeunits(text[index])
            used+size>budget && break
            used+=size;stop=index
        end
        return text[1:stop]
    end
    function occurrence_name(suffix)
        # MSH physical names are bounded; deeper paths compact gracefully while
        # retaining the literal root/usage/product/item identifier chain.
        budget=MSH_PHYSICAL_NAME_MAX_BYTES-ncodeunits(" boundary")
        name=path_label(true)*"/"*suffix
        ncodeunits(name)<=budget && return name
        parts=String["STEP PRODUCT #$(root_product[].id) $(root_product[].args[2])"]
        for (usage,product) in edges
            push!(parts,"NAUO #$(usage.id) $(usage.args[2])")
            push!(parts,"PRODUCT #$(product.id)")
        end
        name=join(parts,"/")*"/"*suffix
        ncodeunits(name)<=budget && return name
        segments=split(path_label(false)*"/"*suffix,"/")
        head=fit_text(first(segments),budget-ncodeunits("/...")-ncodeunits(last(segments)))
        tail=String[last(segments)]
        rest=budget-ncodeunits(head)-ncodeunits("/...")-ncodeunits(last(segments))
        for segment in Iterators.reverse(segments[2:end-1])
            ncodeunits(segment)+1<=rest || break
            pushfirst!(tail,segment);rest-=ncodeunits(segment)+1
        end
        return head*"/..."*join(tail,"/")
    end
    function emit(solid,factor,transform,name)
        length(records)<4096 || throw(ArgumentError(
            "import_step: more than 4096 solid occurrences"))
        surface=get!(surfaces,solid.id) do
            _step_root_surface(solid,entities)
        end
        counts[1]=_checked_brep_add(counts[1],nnodes(surface),0,"import_step","assembly occurrence nodes")
        counts[2]=_checked_brep_add(counts[2],size(surface.tris,2),0,"import_step","assembly occurrence triangles")
        counts[1]<=_BREP_MAX_SURFACE_NODES && counts[2]<=_BREP_MAX_SURFACE_TRIS ||
            throw(ArgumentError("import_step: product usages exceed assembly surface storage limits"))
        rotation,translation=transform
        coordinates=Matrix{Float64}(undef,size(surface.coords))
        for column in axes(coordinates,2),i in 1:3
            coordinates[i,column]=translation[i]+sum(rotation[i][j]*(factor*surface.coords[j,column]) for j in 1:3)
        end
        all(isfinite,coordinates) || throw(ArgumentError("import_step: assembly occurrence coordinates are nonfinite"))
        push!(records,(name=name,surface=Mesh(coordinates;tris=surface.tris)))
    end
    function emit_mapped(item,transform,owner_units,path,depth)
        depth<=128 || throw(ArgumentError("import_step: assembly mapped nesting exceeds 128"))
        map=_step_relationship_entity(entities,item.args[2],"REPRESENTATION_MAP")
        source=mapped_reps[_deref_entity(entities,map.args[2]).id]
        source.representation.id in mapped_active && throw(ArgumentError(
            "import_step: mapped representation cycle at #$(source.representation.id)"))
        # The map origin lives in the source context and the target frame in
        # the owner's — the same s·b − s·a law as the usage edges. A
        # Cartesian target is already an operator in owner coordinates.
        target=_deref_entity(entities,item.args[3])
        local_transform=if target.kind=="CARTESIAN_TRANSFORMATION_OPERATOR_3D"
            rotation,origin=_step_occurrence_cartesian_transform(entities,target)
            factor=owner_units["LENGTH_UNIT"].factor
            rotation,ntuple(i->factor*origin[i],3)
        else
            _step_relationship_transform(entities,map.args[1],item.args[3],
                source.unit_witnesses,owner_units)
        end
        composed=_step_occurrence_compose(transform,local_transform)
        push!(visited_mapped,item.id);push!(visited_maps,map.id)
        push!(mapped_active,source.representation.id)
        segment=isempty(path) ? "MAPPED_ITEM #$(item.id)" : path*"/MAPPED_ITEM #$(item.id)"
        emitted=length(records)
        for source_item in source.items
            if haskey(solid_roots,source_item.id)
                emit(source_item,source.unit_witnesses["LENGTH_UNIT"].factor,composed,
                    occurrence_name(segment*"/$(source_item.kind) #$(source_item.id)"))
            elseif source_item.kind=="MAPPED_ITEM"
                emit_mapped(source_item,composed,source.unit_witnesses,segment,depth+1)
            end
        end
        length(records)>emitted || throw(ArgumentError(
            "import_step: mapped source representation emits no solid occurrence"))
        delete!(mapped_active,source.representation.id)
        return nothing
    end
    function expand(definition,transform,edges,depth)
        depth<=128 || throw(ArgumentError("import_step: assembly product-usage nesting exceeds 128"))
        # Each node occurrence emits its own placed geometry once; per-edge
        # occurrences then carry the composed path transform into children.
        factor=representations[definition].unit_witnesses["LENGTH_UNIT"].factor
        for solid in direct_solids[definition]
            emit(solid,factor,transform,
                occurrence_name("$(solid.kind) #$(solid.id)"))
        end
        for item in mapped_items[definition]
            emit_mapped(item,transform,representations[definition].unit_witnesses,"",depth+1)
        end
        for usage in get(outgoing,definition,StepEntity[])
            placement=placements[usage.id];child=placement.child
            child in active && throw(ArgumentError(
                "import_step: assembly product usages form a cycle"))
            push!(consumed,usage.id)
            composed=_step_occurrence_compose(transform,placement.rigid)
            product=products[child]
            push!(edges,(usage,product))
            push!(active,child)
            expand(child,composed,edges,depth+1)
            delete!(active,child)
            pop!(edges)
        end
        return nothing
    end
    edges=Tuple{StepEntity,StepEntity}[]
    for root in sort!(collect(roots))
        root_product[]=products[root]
        expand(root,_STEP_OCCURRENCE_IDENTITY,edges,0)
    end
    consumed==Set(usage.id for usage in usages) || throw(ArgumentError(
        "import_step: assembly usages are unreachable from their roots"))
    visited_mapped==Set(entity.id for entity in selected("MAPPED_ITEM")) ||
        throw(ArgumentError("import_step: assembly has unselected mapped items"))
    visited_maps==Set(entity.id for entity in selected("REPRESENTATION_MAP")) ||
        throw(ArgumentError("import_step: assembly has unselected representation maps"))
    isempty(records) && throw(ArgumentError("import_step: the assembly has no solid"))
    length(records)>1 && return _brep_assembly(records,fill_solids,"import_step")
    surface=only(records).surface
    validate(surface).ok || throw(ArgumentError("import_step: invalid product-usage solid"))
    _brep_assembly_shell_certificate(surface.coords,surface.tris,"import_step")
    return fill_solids ? _filled(surface,"import_step") : surface
end
