# BoundaryLayer on a 3D mesh uses Surfaces as walls. Volumes selects the
# receiving region of an internal wall. Linear triangles extrude into prisms
# and quads into hexahedra, with tetrahedral, pyramid, prism or hex cores.
# Open patches follow existing side planes and curves. Closed patches offset
# all wall vertices together. Branches, ambiguous interfaces and cells that
# cannot be certified positive fail before the caller publishes the mesh.
#
# Grow one column per wall vertex. The original wall remains in place and
# the innermost front replaces it in the incident volume cells. A free edge
# of the wall sweeps out quads on its neighbouring surface, with new lines
# wherever that surface meets another side along a declared curve.
const _BLVolumeFace = NTuple{4,Int32}
const _BLVolumePoint = NTuple{3,Float64}

@inline function _blv_key(face)
    a, b, c = face
    d = length(face) == 4 ? face[4] : Int32(0)
    return _native_order_sort4((a, b, c, d))
end

# A volume face's incidence identifies the owner and the side to extrude
# even when the surface mesh is reversed. Only retain faces incident on a
# wall vertex. Internal faces have a second incidence and no exterior side.
function _blv_incidence(mixed, selected_surfaces, selected_volumes, caller)
    data = mixed.entity_data
    walls = Dict{_BLVolumeFace,Tuple{Int,Int}}()
    on_wall = falses(nnodes(mixed))
    for (bi, block) in enumerate(mixed.blocks)
        block.msh in (15, 1, 2, 3, 4, 5, 6, 7) || throw(ArgumentError(
            "$caller: expected a linear mesh of triangles, quads and standard volume cells"))
        block.msh in (2, 3) || continue
        for j in axes(block.nodes, 2)
            data.block_entities[bi][j] in selected_surfaces || continue
            face = @view block.nodes[:, j]
            key = _blv_key(face)
            haskey(walls, key) && throw(ArgumentError("$caller: duplicate wall face"))
            walls[key] = (bi, j)
            for node in face
                on_wall[node] = true
            end
        end
    end
    isempty(walls) && throw(ArgumentError("$caller: selected surfaces have no mesh faces"))
    # (block, column, local face), or zeros for an internal face.
    adjacent = Dict{_BLVolumeFace,NTuple{3,Int}}()
    excluded = Set{_BLVolumeFace}()
    interfaces = Tuple{_BLVolumeFace,Int32,Int32}[]
    for (bi, block) in enumerate(mixed.blocks)
        block.msh in (4, 5, 6, 7) || continue
        faces = _cut_mesh_faces(Int32(block.msh), nothing)
        for j in axes(block.nodes, 2)
            cell = @view block.nodes[:, j]
            any(i -> on_wall[i], cell) || continue
            skip = !isempty(selected_volumes) && !(data.block_entities[bi][j] in selected_volumes)
            for (k, local_face) in enumerate(faces)
                any(i -> on_wall[cell[i]], local_face) || continue
                key = _blv_key(map(i -> cell[i], local_face))
                if skip
                    push!(excluded, key)
                elseif haskey(adjacent, key)
                    other_bi, other_j, _ = adjacent[key]
                    other_bi != 0 || throw(ArgumentError(
                        "$caller: non-manifold volume face at the wall"))
                    other = data.block_entities[other_bi][other_j]
                    owner = data.block_entities[bi][j]
                    owner == other || push!(interfaces, (key, owner, other))
                    adjacent[key] = (0, 0, 0)
                else
                    adjacent[key] = (bi, j, k)
                end
            end
        end
    end
    owners = Dict{Int32,Int32}()
    normals = Dict{Int32,Vector{_BLVolumePoint}}()
    edge_count = Dict{NTuple{2,Int32},Int}()
    wall_cells = Tuple{Int,Int,Int,Int,Bool}[]
    for (bi, j) in sort!(collect(values(walls)))
        face = @view mixed.blocks[bi].nodes[:, j]
        vi, vj, _ = get(adjacent, _blv_key(face), (0, 0, 0))
        vi != 0 || throw(ArgumentError(
            "$caller: select a unique incident volume for each wall face"))
        cell = @view mixed.blocks[vi].nodes[:, vj]
        owner = data.block_entities[vi][vj]
        normal = _bl_unit(_bl_cell_normal(mixed.coords, face), caller)
        _bl_cell_positive(mixed.coords, face, normal) || throw(ArgumentError(
            "$caller: invalid wall face"))
        inside = first(node for node in cell if !(node in face))
        flip = _bl_dot(normal, _bl_edge(mixed.coords, first(face), inside)) < 0
        inward = flip ? map(-, normal) : normal
        push!(wall_cells, (bi, j, vi, vj, flip))
        a = last(face)
        for b in face
            get!(owners, b, owner) == owner || throw(ArgumentError(
                "$caller: wall node $b borders multiple selected volumes"))
            push!(get!(Vector{_BLVolumePoint}, normals, b), inward)
            edge = minmax(a, b)
            count = edge_count[edge] = get(edge_count, edge, 0) + 1
            count <= 2 || throw(ArgumentError("$caller: branched wall edge $edge"))
            a = b
        end
    end
    # A wall can coincide with an interface when exactly one side is
    # selected. A column cannot end on a *different* region interface
    # without remeshing both volumes along that interface.
    for (key, first_owner, second_owner) in interfaces
        any(n -> get(owners, n, 0) in (first_owner, second_owner), key) &&
            throw(ArgumentError("$caller: a side crosses a volume interface"))
    end
    # A side plane constrains the column even in a mesh that omits the
    # corresponding surface elements. Keep its edges for curve ownership.
    side_normals = Dict{Int32,Vector{_BLVolumePoint}}()
    side_edges = Set{NTuple{2,Int32}}()
    sides = Set{_BLVolumeFace}()
    for (key, (bi, j, k)) in adjacent
        (bi == 0 || haskey(walls, key)) && continue
        owner = data.block_entities[bi][j]
        block = mixed.blocks[bi]
        cell = @view block.nodes[:, j]
        local_face = _cut_mesh_faces(Int32(block.msh), nothing)[k]
        face = map(i -> cell[i], local_face)
        any(v -> get(owners, v, 0) == owner, face) || continue
        key in excluded && throw(ArgumentError(
            "$caller: a side surface shared with an unselected volume would be split"))
        push!(sides, key)
        normal = _bl_unit(_bl_cell_normal(mixed.coords, face), caller)
        a = last(face)
        for b in face
            if get(owners, b, 0) == owner
                push!(get!(Vector{_BLVolumePoint}, side_normals, b), normal)
            end
            push!(side_edges, minmax(a, b))
            a = b
        end
    end
    return (; owners, normals, edge_count, wall_cells, sides, side_edges, side_normals)
end

# Solve n⋅d = 1 on the wall and n⋅d = 0 on the sides by orthogonalizing
# at most three independent directions. Thus a thickness is measured normal
# to the wall, also at a corner or where an oblique side meets it.
function _blv_direction(walls, sides, line, caller)
    direction = if line !== nothing
        ray = _bl_unit(line, caller)
        projection = sum(n -> _bl_dot(ray, n), walls) / length(walls)
        projection > 0 || throw(ArgumentError("$caller: side curve does not enter the volume"))
        ray ./ projection
    else
        met, basis, tangents = _blv_common_point(walls, sides)
        # A curved, triangulated wall can supply more independent offset
        # equations than coordinates. Use its mean normal in the tangent
        # space of the sides if the individual planes cannot meet.
        any(n -> abs(_bl_dot(n, met) - 1) > 1e-7, walls) ? _blv_mean_direction(walls, basis[1:tangents]) : met
    end
    all(isfinite, direction) && all(n -> _bl_dot(n, direction) > 0, walls) ||
        throw(ArgumentError("$caller: wall normals do not admit an inward layer"))
    all(n -> abs(_bl_dot(n, direction)) <= 1e-7 * hypot(direction...), sides) ||
        throw(ArgumentError("$caller: the layer cannot follow the side surfaces"))
    return direction
end

# The point at which up to three of those planes meet, the orthonormal directions used and
# how many of them come from the sides.
function _blv_common_point(walls, sides)
    basis = _BLVolumePoint[]
    point = (0.0, 0.0, 0.0)
    tangents = 0
    for (normals, offset) in ((sides, 0.0), (walls, 1.0))
        for n in normals
            length(basis) == 3 && break
            residual = n
            for u in basis
                residual = residual .- _bl_dot(residual, u) .* u
            end
            magnitude = hypot(residual...)
            magnitude > 1e-8 || continue
            unit = residual ./ magnitude
            push!(basis, unit)
            point = point .+ ((offset - _bl_dot(point, n)) / magnitude) .* unit
        end
        iszero(offset) && (tangents = length(basis))
    end
    return point, basis, tangents
end

function _blv_mean_direction(walls, tangents)
    ray = foldl((ray, n) -> ray .- _bl_dot(ray, n) .* n, tangents; init=reduce(_bl_add, walls))
    return ray ./ (sum(n -> _bl_dot(ray, n), walls) / length(walls))
end

# Select the lowest-dimensional entity along each new column. A side line
# takes precedence over its surfaces. Curves and points on the wall stay put.
function _blv_columns(mixed, incidence, offsets, caller)
    data = mixed.entity_data
    nodes = sort!(collect(keys(incidence.owners)))
    old_count = nnodes(mixed)
    count = Base.checked_add(old_count, Base.checked_mul(length(nodes), length(offsets)))
    count <= typemax(Int32) || throw(ArgumentError("$caller: too many layer nodes"))
    column_owner = Dict(n => (3, incidence.owners[n]) for n in nodes)
    lines = Dict{Int32,_BLVolumePoint}()
    for (bi, block) in enumerate(mixed.blocks)
        block.msh in (1, 2, 3) || continue
        for j in axes(block.nodes, 2)
            cell = @view block.nodes[:, j]
            tag = data.block_entities[bi][j]
            if block.msh == 1
                a, b = cell
                edge = minmax(a, b)
                edge in incidence.side_edges && !haskey(incidence.edge_count, edge) || continue
                for (node, other) in ((a, b), (b, a))
                    haskey(column_owner, node) || continue
                    haskey(lines, node) && throw(ArgumentError(
                        "$caller: multiple side curves leave node $node"))
                    lines[node] = _bl_edge(mixed.coords, node, other)
                    column_owner[node] = (1, tag)
                end
            elseif _blv_key(cell) in incidence.sides
                for node in cell
                    get(column_owner, node, (0, 0))[1] > 2 && (column_owner[node] = (2, tag))
                end
            end
        end
    end
    coords = Matrix{Float64}(undef, 3, count)
    copyto!(coords, mixed.coords)
    tags = copy(data.external_node_tags)
    owners = copy(data.node_entities)
    parameters = copy(data.node_parametric)
    sizehint!(tags, count)
    sizehint!(owners, count)
    sizehint!(parameters, count)
    next_node = max(NODE_TAG_MAX[], maximum(tags; init=UInt64(0)))
    starts = zeros(Int32, old_count)
    front = collect(Int32, 1:old_count)
    for node in nodes
        line = get(lines, node, nothing)
        direction = _blv_direction(incidence.normals[node], get(incidence.side_normals, node, ()),
                                   line, caller)
        starts[node] = length(tags)
        for distance in offsets
            next_node = Base.checked_add(next_node, UInt64(1))
            push!(tags, next_node)
            push!(owners, column_owner[node])
            push!(parameters, nothing)
            front[node] = length(tags)
            for axis in 1:3
                coords[axis, front[node]] = mixed.coords[axis, node] + distance * direction[axis]
            end
        end
    end
    return (; coords, starts, front, tags, owners, parameters, next_node)
end

@inline _blv_vertices(coords, cell, n) =
    ntuple(j -> ntuple(i -> coords[i, cell[j]], Val(3)), n)

# Exact signs on tetrahedra and complete P1 map certificates on warped
# cells. A tetrahedral subdivision alone can miss a folded prism or hex.
function _blv_certify(coords, cell, msh, caller)
    if msh == 5
        Model._extrude_nonew_hex_jacobian_certify(_blv_vertices(coords, cell, Val(8)), 1, caller)
        return
    end
    corners = _blv_vertices(coords, cell, msh == 4 ? Val(4) : msh == 6 ? Val(6) : Val(5))
    tip = msh == 7 ? 5 : 4
    Model.orient3(corners[1], corners[2], corners[3], corners[tip]) < 0 ||
        throw(ArgumentError("$caller: layer insertion collapses or inverts a volume cell"))
    if msh == 6
        Model._extrude_nonew_prism_jacobian_certify(corners, caller)
    elseif msh == 7
        Model._extrude_nonew_pyramid_jacobian_certify(corners, caller)
    end
    return
end

struct _BLVolumeCells
    nodes::Vector{Int32}
    owners::Vector{Int32}
    physical::Vector{Int32}
end

_BLVolumeCells() = _BLVolumeCells(Int32[], Int32[], Int32[])

function _blv_append!(group, cell, owner, physical)
    append!(group.nodes, cell)
    push!(group.owners, owner)
    push!(group.physical, physical)
end

# Retain original element numbers. Only cells in the active region and its
# adjacent side carriers move to the inner front.
function _bl_build_volume(mixed, selected_surfaces, selected_volumes, offsets, caller)
    data = mixed.entity_data
    incidence = _blv_incidence(mixed, selected_surfaces, selected_volumes, caller)
    columns = _blv_columns(mixed, incidence, offsets, caller)
    coords, starts, front = columns.coords, columns.starts, columns.front
    additions = Dict(msh => _BLVolumeCells() for msh in (1, 3, 5, 6))
    for (bi, j, vi, vj, flip) in incidence.wall_cells
        base = @view mixed.blocks[bi].nodes[:, j]
        wall = length(base) == 3 ? (base[1], base[2], base[3]) :
                                   (base[1], base[2], base[3], base[4])
        flip && (wall = reverse(wall))
        msh = length(wall) == 3 ? 6 : 5
        owner = data.block_entities[vi][vj]
        physical = mixed.blocks[vi].tags[vj]
        previous = wall
        for layer in eachindex(offsets)
            current = map(node -> starts[node] + Int32(layer), wall)
            cell = (previous..., current...)
            _blv_certify(coords, cell, msh, caller)
            _blv_append!(additions[msh], cell, owner, physical)
            previous = current
        end
    end
    blocks = ElementBlock[]
    owners = Vector{Int32}[]
    tags = Vector{UInt64}[]
    next_element = ELEMENT_TAG_MAX[]
    for (bi, block) in enumerate(mixed.blocks)
        msh = block.msh
        nodes = copy(block.nodes)
        for j in axes(nodes, 2)
            original = @view block.nodes[:, j]
            any(i -> starts[i] != 0, original) || continue
            cell = @view nodes[:, j]
            owner = data.block_entities[bi][j]
            physical = block.tags[j]
            if msh in (4, 5, 6, 7)
                changed = false
                for k in eachindex(cell)
                    get(incidence.owners, cell[k], 0) == owner || continue
                    cell[k] = front[cell[k]]
                    changed = true
                end
                changed && _blv_certify(coords, cell, msh, caller)
            elseif msh in (2, 3) && _blv_key(original) in incidence.sides
                reference = _bl_cell_normal(mixed.coords, original)
                a = last(original)
                for (k, b) in enumerate(original)
                    cell[k] = front[b]
                    if get(incidence.edge_count, minmax(a, b), 0) == 1
                        a0, b0 = a, b
                        for layer in eachindex(offsets)
                            a1 = starts[a] + Int32(layer)
                            b1 = starts[b] + Int32(layer)
                            quad = (a0, b0, b1, a1)
                            _bl_cell_positive(coords, quad, reference) || throw(ArgumentError(
                                "$caller: layer insertion inverts a side quad"))
                            _blv_append!(additions[3], quad, owner, physical)
                            a0, b0 = a1, b1
                        end
                    end
                    a = b
                end
                _bl_cell_positive(coords, cell, reference) || throw(ArgumentError(
                    "$caller: layer insertion inverts a side surface"))
            elseif msh == 1
                edge = minmax(original...)
                edge in incidence.side_edges && !haskey(incidence.edge_count, edge) || continue
                for (k, node) in enumerate(original)
                    starts[node] == 0 && continue
                    previous = node
                    for layer in eachindex(offsets)
                        current = starts[node] + Int32(layer)
                        line = k == 1 ? (previous, current) : (current, previous)
                        _blv_append!(additions[1], line, owner, physical)
                        previous = current
                    end
                    cell[k] = front[node]
                end
                old_ray = _bl_unit(_bl_edge(mixed.coords, original...), caller)
                _bl_dot(old_ray, _bl_edge(coords, cell...)) > 0 || throw(ArgumentError(
                    "$caller: layer consumes a side curve"))
            end
        end
        push!(blocks, ElementBlock(msh, nodes, block.tags))
        push!(owners, data.block_entities[bi])
        push!(tags, data.external_element_tags[bi])
        next_element = max(next_element, maximum(tags[end]; init=UInt64(0)))
    end
    for msh in (1, 3, 5, 6)
        extra = additions[msh]
        count = length(extra.owners)
        count == 0 && continue
        first_tag = Base.checked_add(next_element, UInt64(1))
        next_element = Base.checked_add(next_element, UInt64(count))
        push!(blocks, ElementBlock(msh, reshape(extra.nodes, :, count), extra.physical))
        push!(owners, extra.owners)
        push!(tags, collect(first_tag:next_element))
    end
    metadata = Elements.MixedEntityData(data.entities;
        node_entities=columns.owners, node_parametric=columns.parameters,
        external_node_tags=columns.tags, block_entities=owners, external_element_tags=tags,
        _native_mesh_tags=data.native_mesh_tags)
    replacement = MixedMesh(coords, blocks; physical_names=mixed.physical_names,
        entity_data=metadata, elementary_entities=owners)
    return replacement, columns.next_node, next_element
end
