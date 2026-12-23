# SPDX-FileCopyrightText: 1997-2025 C. Geuzaine, J.-F. Remacle
# SPDX-FileCopyrightText: 2026 Jake Liu
# SPDX-License-Identifier: MIT AND GPL-2.0-or-later
# Contains Gmsh 4.15.2 adaptations: geo/GEdge.cpp; geo/GFace.cpp; meshCompound; recreateConsecutiveElements.
# Julia adaptation/changes: Tessella contributors, 2026.
# Licenses apply to their respective portions; see LICENSES/README.md and NOTICES.md#gmsh.

# ---- compounds: `Compound Curve`, `Compound Surface`, `mesh.set_compound` ------
#
# The members are meshed with `Mesh.CompoundMeshSizeFactor`. Their cells are the
# geometry of one discrete entity, which is then meshed as a whole.

# The discrete entity of a compound.
_model_compound_tag(members)=first(members)+100000

# The compounds of a dimension, as lists of their live members. An entity in
# several lists belongs to the last of them. A list is meshed if its first member
# still belongs to it.
function _model_compounds(m::GeoModel,dimension::Int)
    lists=Vector{Int}[];owner=Dict{Int,Int}()
    for (dim,tags) in m.meshing.compounds
        dim==dimension || continue
        members=unique(Int[tag for tag in tags if _model_entity_known(m,dim,Int(tag))])
        isempty(members) && continue
        push!(lists,members)
        for tag in members
            owner[tag]=length(lists)
        end
    end
    return Vector{Int}[members for (index,members) in enumerate(lists)
        if owner[first(members)]==index]
end

_in_compound(m::GeoModel,dimension::Int,tag::Int)=any(
    pair->pair[1]==dimension && tag in pair[2],m.meshing.compounds)

# The discrete Surface of the meshed compound that a Surface is a member of.
function _model_compound_face(m::GeoModel,surface::Int)
    _in_compound(m,2,surface) || return nothing
    for members in _model_compounds(m,2)
        tag=_model_compound_tag(members)
        surface in members && _discrete_face_param(m,tag)!==nothing && return tag
    end
    return nothing
end

# The Curves whose lines are in no cell of a compound Surface: those between its
# members and those that a compound Curve stands for.
function _model_compound_inner_curves(m::GeoModel,caller)
    inner=Set{Int}()
    isempty(m.meshing.compounds) && return inner
    for members in _model_compounds(m,2)
        tag=_model_compound_tag(members)
        _discrete_face_param(m,tag)===nothing && continue
        for member in members,(dim,curve) in _model_direct_boundary(m,2,member,caller;
                canonical_orientation=false)
            dim==1 && push!(inner,abs(curve))
        end
        for (dim,curve) in m.discrete[(2,tag)].boundary
            dim==1 && delete!(inner,abs(curve))
        end
    end
    return inner
end

# Give every compound its discrete entity before a pass lists the entities.
function _model_declare_compounds!(m::GeoModel,dimensions,caller)
    for dim in dimensions,members in _model_compounds(m,dim)
        tag=_model_compound_tag(members)
        haskey(m.discrete,(dim,tag)) && continue
        _model_entity_known(m,dim,tag) && throw(ArgumentError(
            "$caller: the compound of $(dim==1 ? "Curves" : "Surfaces") $(join(members,", ")) " *
            "needs the tag $tag, which another entity has"))
        m.discrete[(dim,tag)]=DiscreteEntity()
    end
    return nothing
end

# meshGRegion.cpp: with Mesh.CompoundClassify=0 a compound Surface bounds the
# volumes in place of its members.
function _model_compound_volume_boundaries!(m::GeoModel)
    m.meshing.compound_classify==0 || return nothing
    for members in _model_compounds(m,2)
        tag=_model_compound_tag(members)
        _discrete_face_param(m,tag)===nothing && continue
        for (loop,surfaces) in m.surface_loops
            slot=findfirst(surface->abs(surface) in members,surfaces)
            slot===nothing && continue
            m.surface_loops[loop]=Int[index==slot ? copysign(tag,surface) : surface
                for (index,surface) in enumerate(surfaces)
                if index==slot || !(abs(surface) in members)]
        end
    end
    return nothing
end

# Sizes on a member are those of `BGM_MeshSize` with the entity's own factor.
_model_compound_options(m::GeoModel,options::_ModelMesh1DOptions)=_mesh1d_options_with(options;
    lc_factor=options.lc_factor*m.meshing.compound_lc_factor)

# The physical groups of the members go to the entity that has the cells.
function _model_compound_groups!(m::GeoModel,dimension::Int,members,tag::Int)
    owned=Set{Int}(members)
    moved=get(m.entity_physicals,(dimension,tag),Int[])
    for member in members
        for group in pop!(m.entity_physicals,(dimension,member),Int[])
            any(entry->abs(entry)==abs(group),moved) || push!(moved,group)
        end
    end
    isempty(moved) && return nothing
    m.entity_physicals[(dimension,tag)]=moved
    for (key,tags) in m.physical
        key[1]==dimension && any(in(owned),tags) || continue
        m.physical[key]=unique!(Int[entity in owned ? tag : entity for entity in tags])
    end
    return nothing
end

# recreateConsecutiveElements and discreteEdge::createGeometry: the lines of the
# members as one chain from a Point to a Point. A geometry stays as it was made.
function _model_compound_curve_geometry!(m::GeoModel,members,lines,point,owner,caller)
    tag=_model_compound_tag(members)
    _model_discrete_curve_geometry(m,tag)===nothing || return tag
    chain=try
        _model_discrete_curve_chain(lines,caller,tag)
    catch err
        err isa ArgumentError || rethrow()
        throw(ArgumentError("$caller: the Curves $(join(members,", ")) of a compound " *
            "do not form one chain"))
    end
    start=findfirst(node->owner(node)[1]==0,chain)
    if first(chain)==last(chain) && start!==nothing
        pop!(chain)
        chain=vcat(chain[start:end],chain[1:start])
    end
    owner(first(chain))[1]==0 && owner(last(chain))[1]==0 || throw(ArgumentError(
        "$caller: the compound of Curves $(join(members,", ")) has no begin or end Point"))
    record=m.discrete[(1,tag)]
    m.curve_geometry[tag]=_model_discrete_curve_snapshot(
        NTuple{3,Float64}[point(node) for node in chain],Float64.(0:length(chain)-1))
    record.boundary=NTuple{2,Int}[(0,Int(owner(first(chain))[2])),(0,Int(owner(last(chain))[2]))]
    record.geometry_parametrized=true
    return tag
end

# The entity that stands for a Curve on the boundary of a compound Surface.
function _model_compound_curve_owners(m::GeoModel)
    owners=Dict{Int,Int}()
    for members in _model_compounds(m,1)
        tag=_model_compound_tag(members)
        _model_discrete_curve_geometry(m,tag)===nothing && continue
        for member in members
            owners[member]=tag
        end
    end
    return owners
end

# GFace.cpp: meshCompound. A Curve that an odd number of members use is on the
# boundary; a compound Curve stands for its members. The Points and Curves
# embedded in the members are embedded in the compound.
function _model_compound_topology!(m::GeoModel,members,caller)
    tag=_model_compound_tag(members)
    boundary=Set{Int}();points=Set{Int}();curves=Set{Int}()
    for member in members
        used=Set{Int}(abs(curve) for (dim,curve) in _model_direct_boundary(m,2,member,caller;
            canonical_orientation=false) if dim==1)
        symdiff!(boundary,used)
        for (dim,entity) in get(m.embeds,(2,member),NTuple{2,Int}[])
            dim==0 && push!(points,entity)
            dim==1 && push!(curves,entity)
        end
    end
    replaced=_model_compound_curve_owners(m)
    outer=sort!(unique!(Int[get(replaced,curve,curve) for curve in boundary]))
    m.discrete[(2,tag)].boundary=NTuple{2,Int}[(1,curve) for curve in outer]
    embedded=vcat(NTuple{2,Int}[(0,point) for point in sort!(collect(points))],
        NTuple{2,Int}[(1,curve) for curve in sort!(collect(curves))])
    isempty(embedded) ? delete!(m.embeds,(2,tag)) : (m.embeds[(2,tag)]=embedded)
    return tag
end

# discreteFace::createGeometry on the triangles of all members, in their order.
function _model_compound_face_geometry!(m::GeoModel,members,triangles,point,caller)
    tag=_model_compound_tag(members)
    coords=Dict{UInt64,NTuple{3,Float64}}(node=>point(node)
        for triangle in triangles for node in triangle)
    param=_discrete_face_create_geometry(triangles,coords;
        curvatures=m.meshing.discrete_curvatures)
    param===nothing && throw(ArgumentError("$caller: the compound of Surfaces " *
        "$(join(members,", ")) cannot be parametrized: " *
        last(_discrete_face_compute_parametrization(triangles,coords))))
    m.surface_geometry[tag]=(discrete_surface=true,param=param)
    m.discrete[(2,tag)].geometry_parametrized=true
    return param
end
