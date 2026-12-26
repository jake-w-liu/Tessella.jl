module TessellaGridapExt

using Tessella
using Tessella.Predicates: orient2, orient3
using Gridap.Arrays: Table
using Gridap.TensorValues: VectorValue
import Gridap.Geometry as G
import Gridap.ReferenceFEs as R

Tessella.gridap_model(path::AbstractString; identify_periodic::Bool=true) =
    gridap_model(read_mixed_msh(path); identify_periodic)
Tessella.gridap_model(mesh::Mesh; identify_periodic::Bool=true) =
    gridap_model(simplex_to_mixed(mesh); identify_periodic)

function Tessella.gridap_model(mesh::MixedMesh; identify_periodic::Bool=true)
    mesh.partition_data === nothing || throw(ArgumentError(
        "gridap_model requires a global mesh without partition ghosts"))
    all(b -> b isa ElementBlock, mesh.blocks) ||
        throw(ArgumentError("gridap_model requires fixed-node elements"))
    check = validate(mesh; reject_duplicate_cells=false, certify_jacobians=true)
    check.ok || throw(ArgumentError(join(check.messages, ", ")))
    dim = maximum((msh_dimension(b.msh) for b in mesh.blocks if !isempty(b.nodes)); init=0)
    dim in 1:3 || throw(ArgumentError("gridap_model requires at least one positive-dimensional cell"))
    spec = nothing
    for b in mesh.blocks
        isempty(b.nodes) && continue
        b = b::ElementBlock
        s = msh_spec(b.msh)
        s.family in (:pnt,:lin,:tri,:tet) && !s.serendipity && (s.dim == 0 || s.order > 0) ||
            throw(ArgumentError("expected complete Lagrange simplices, found MSH type $(b.msh)"))
        s.dim == dim || continue
        spec === nothing || spec.msh == s.msh ||
            throw(ArgumentError("inconsistent order of top-dimensional cells"))
        spec = s
    end
    _check_gridap_geometry(mesh,spec)
    ambient = dim
    for axis in dim+1:3
        any(!iszero, @view mesh.coords[axis,:]) && (ambient = axis)
    end
    # Specialize the cell loop on the identity range or periodic parent
    # vector. A union of the two would box each corner lookup.
    n = Val(dim+1)
    roots = _periodic_vertices(mesh,spec,n,identify_periodic)
    return _model(mesh, spec, n, Val(ambient), roots)
end

# Adjacent simplices must induce the same polynomial on each shared edge
# and face. A positive Jacobian on both sides alone cannot establish this.
# Pair each nonzero barycentric weight with its physical corner ID. Padding
# with zero covers both edges and triangle interiors in one fixed-size key.
const TraceKey = NTuple{3,Tuple{Int32,Int}}

include("GridapGeometryChecks.jl")

function _check_traces(mesh, spec)
    nodes = Dict{TraceKey,Int32}()
    for b in mesh.blocks
        b = b::ElementBlock
        isempty(b.nodes) && continue
        s = msh_spec(b.msh)
        s.order > 1 && s.dim > 0 || continue
        s.order == spec.order || throw(ArgumentError(
            "curved face order $(s.order) differs from cell order $(spec.order)"))
        points = lagrange_nodes(s.msh)
        s.dim == 1 && (points[1,:] .= (points[1,:] .+ 1) ./ 2)
        for i in s.dim+2:s.nnodes
            weights = _barycentric(view(points,:,i),s.order,Val(s.dim+1))
            corners = findall(!iszero,weights)
            length(corners) <= spec.dim || continue
            pairs = ntuple(j -> j > length(corners) ? (0,0) :
                (corners[j],weights[corners[j]]),3)
            _check_trace_node!(nodes,b.nodes,i,pairs)
        end
    end
    return nodes
end

function _check_trace_node!(nodes,cells,i,pairs)
    for cell in eachcol(cells)
        key = _sorted(ntuple(3) do j
            k,w = pairs[j]
            (iszero(k) ? Int32(0) : cell[k],w)
        end)
        get!(nodes,key,cell[i]) == cell[i] || throw(ArgumentError(
            "inconsistent nodes on shared high-order trace $key"))
    end
end

# The integer barycentric coordinates identify a reference node even after
# changing vertex order. Cache the at most 24 possible local permutations.
function _barycentric(x, p, ::Val{N}) where N
    tail = ntuple(i -> round(Int, p*x[i]), N-1)
    return (p-sum(tail), tail...)
end

function _node_lookup(spec, reffe, n::Val{N}) where N
    reference = lagrange_nodes(spec.msh)
    N == 2 && (reference[1,:] .= (reference[1,:] .+ 1) ./ 2)
    from = Dict(_barycentric(x,spec.order,n) => i for (i,x) in enumerate(eachcol(reference)))
    to = [_barycentric(x,spec.order,n) for x in R.get_node_coordinates(reffe)]
    length(from) == length(to) == spec.nnodes || error("inconsistent reference node count")
    return from, to
end

function _node_permutation(from, to, order::NTuple{N,Int}) where N
    inverse = ntuple(i -> something(findfirst(==(i),order)),N)
    return [from[ntuple(i -> weights[inverse[i]],N)] for weights in to]
end

@inline function _sorted(values::NTuple{N,T}) where {N,T}
    for i in 2:N
        for j in i:-1:2
            a,b = values[j-1],values[j]
            a <= b && break
            values = Base.setindex(Base.setindex(values,b,j-1),a,j)
        end
    end
    return values
end

function _check_cell(x, ids::NTuple{4,Int32})
    a,b,c,d = ids
    orient3(x[a],x[b],x[c],x[d]) < 0 ||
        throw(ArgumentError("inverted or degenerate tetrahedron $ids"))
end
function _check_cell(x, ids::NTuple{3,Int32})
    a,b,c = ids
    for (i,j) in ((1,2),(2,3),(3,1))
        max(i,j) <= length(x[a]) || continue
        orient2((x[a][i],x[a][j]),(x[b][i],x[b][j]),(x[c][i],x[c][j])) != 0 && return
    end
    throw(ArgumentError("degenerate triangle $ids"))
end
function _check_cell(x, ids::NTuple{2,Int32})
    x[ids[1]] != x[ids[2]] || throw(ArgumentError("degenerate line $ids"))
end

function _root!(parents, i)
    while parents[i] != i
        parents[i] = parents[parents[i]]
        i = parents[i]
    end
    return i
end

function _join!(parents, a, b)
    a = _root!(parents,a)
    b = _root!(parents,b)
    parents[max(a,b)] = min(a,b)
end

# A Gridap simplex is identified by its unordered corner IDs. Distinct
# physical edges or faces may acquire the same corners in the quotient.
# They can coincide only when a periodic map covers the whole subface
# (possibly through a chain of maps of that dimension or higher).
function _check_periodic_subfaces(parts::Dict{NTuple{K,Int32},Int}, parents,
                                  links, maps, owners) where K
    isempty(parts) && return
    classes = collect(1:length(parts))
    for (part,id) in parts
        for i in get(owners,part[1],())
            links[i].dim >= K-1 || continue
            mapping = maps[i]
            # Missing corners map to zero, which cannot be a node ID.
            image = _sorted(ntuple(j -> get(mapping,part[j],Int32(0)),Val(K)))
            other = get(parts,image,0)
            other == 0 || _join!(classes,id,other)
        end
    end
    quotient = Dict{NTuple{K,Int32},Int}()
    for (part,id) in parts
        key = _sorted(ntuple(j -> parents[part[j]],Val(K)))
        K == 2 && key[1] == key[2] &&
            throw(ArgumentError("periodicity collapses edge $part"))
        root = _root!(classes,id)
        if get!(quotient,key,root) != root
            kind = K == 2 ? "edges" : "faces"
            throw(ArgumentError("periodicity would merge distinct $kind at $key: " *
                "no periodic link of dimension $(K-1) or higher maps all their corners"))
        end
    end
end

function _periodic_vertices(mesh, spec, ::Val{N}, identify_periodic) where N
    ids = Int32(1):Int32(size(mesh.coords,2))
    links = mesh.periodic_links
    (!identify_periodic || isempty(links)) && return ids
    parents = collect(ids)
    maps = [Dict(zip(link.slave_nodes,link.master_nodes)) for link in links]
    owners = Dict{Int32,Vector{Int}}()
    for (i,mapping) in pairs(maps), (s,m) in mapping
        _join!(parents,s,m)
        push!(get!(Vector{Int},owners,s),i)
    end
    # Only entities touching a nontrivial vertex class can collide. Mark
    # both the representative and every member, including master nodes.
    active = falses(length(parents))
    for i in eachindex(parents)
        root = _root!(parents,Int32(i))
        if i != root
            active[i] = active[root] = true
        end
    end
    edges = Dict{NTuple{2,Int32},Int}()
    faces = Dict{NTuple{3,Int32},Int}()
    for b in mesh.blocks
        b.msh == spec.msh || continue
        for cell in eachcol(b.nodes)
            marked = ntuple(i -> active[cell[i]],Val(N))
            any(marked) || continue
            for i in 1:N-1, j in i+1:N
                marked[i] || marked[j] || continue
                get!(edges,minmax(cell[i],cell[j]),length(edges)+1)
            end
            if N == 4
                for (i,j,k) in ((1,2,3),(1,2,4),(1,3,4),(2,3,4))
                    marked[i] || marked[j] || marked[k] || continue
                    get!(faces,_sorted((cell[i],cell[j],cell[k])),length(faces)+1)
                end
            end
        end
    end
    _check_periodic_subfaces(edges,parents,links,maps,owners)
    N == 4 && _check_periodic_subfaces(faces,parents,links,maps,owners)
    return parents
end

function _model(mesh, spec, n::Val{N}, ::Val{D}, roots) where {N,D}
    poly = N == 4 ? R.TET : N == 3 ? R.TRI : R.SEGMENT
    reffe = R.LagrangianRefFE(Float64,poly,spec.order)
    coords = [VectorValue(ntuple(i -> mesh.coords[i,j],D)) for j in axes(mesh.coords,2)]
    from,to = _node_lookup(spec,reffe,n)
    permutations = Dict{NTuple{N,Int},Vector{Int}}()
    data = Int32[]
    corner_data = Int32[]
    seen = Dict{NTuple{N,Int32},Int}()
    count = sum(size(b.nodes,2) for b in mesh.blocks if b.msh == spec.msh)
    sizehint!(data,count*spec.nnodes)
    sizehint!(corner_data,count*N)
    sizehint!(seen,count)
    used = falses(length(coords))
    for b in mesh.blocks
        b.msh == spec.msh || continue
        b = b::ElementBlock
        for cell in eachcol(b.nodes)
            primary = ntuple(i -> cell[i],N)
            _check_cell(coords,primary)
            vertices = ntuple(i -> roots[primary[i]],N)
            key = _sorted(vertices)
            order = ntuple(i -> something(findfirst(==(key[i]),vertices)),N)
            perm = get!(permutations,order) do
                _node_permutation(from,to,order)
            end
            # MSH 2.2 can carry the same geometric element once per group.
            # A conflicting edge node or a second cell with the same quotient
            # corners is a real ambiguity, so only identical copies coalesce.
            pos = get(seen,key,0)
            if pos != 0
                all(i -> data[pos+i-1] == cell[perm[i]],eachindex(perm)) ||
                    throw(ArgumentError("conflicting cells share vertices $key"))
                continue
            end
            seen[key] = length(data)+1
            for i in perm
                push!(data,cell[i])
            end
            for v in key
                used[v] = true
                push!(corner_data,v)
            end
        end
    end
    vertex_nodes = findall(used)
    number = cumsum(used)
    map!(v -> Int32(number[v]),corner_data,corner_data)
    cells = Table(data,collect(Int32,1:spec.nnodes:length(data)+1))
    vertices = Table(corner_data,collect(Int32,1:N:length(corner_data)+1))
    grid = G.UnstructuredGrid(coords,cells,[reffe],fill(Int8(1),length(cells)),G.Oriented())
    topo = G.UnstructuredGridTopology(grid,vertices,vertex_nodes)
    labels = G.FaceLabeling([G.num_faces(topo,d) for d in 0:N-1])
    _labels!(labels,mesh,topo,roots,vertex_nodes,N-1)
    return G.UnstructuredDiscreteModel(grid,topo,labels)
end

function _mark!(tags, multiple, i, tag)
    iszero(tag) && return
    first = tags[i]
    if iszero(first)
        tags[i] = tag
    elseif first != tag
        ids = get!(() -> Int32[first],multiple,i)
        tag in ids || push!(ids,tag)
    end
    return
end

# Topological faces use compact vertex numbers. Match with the unordered
# primary node IDs, never coordinates (two terminals can be coincident).
function _assign!(tags, multiple, mesh, topo, roots, vertices, ::Val{N}) where N
    any(b -> msh_dimension(b.msh) == N-1 && !isempty(b.nodes), mesh.blocks) || return
    faces = G.get_faces(topo,N-1,0)
    lookup = Dict{NTuple{N,Int32},Int}()
    sizehint!(lookup,length(faces))
    for i in eachindex(faces)
        offset = Int(faces.ptrs[i])-1
        key = _sorted(ntuple(j -> Int32(vertices[faces.data[offset+j]]),N))
        lookup[key] = i
    end
    meta = mesh.entity_data
    for (bi,b) in enumerate(mesh.blocks)
        msh_dimension(b.msh) == N-1 || continue
        b = b::ElementBlock
        for (j,cell) in enumerate(eachcol(b.nodes))
            tag = b.tags[j]
            more = if meta !== nothing
                entity = get(meta.entities,(N-1,Int(meta.block_entities[bi][j])),nothing)
                entity === nothing ? () : entity.physical_tags
            else
                ()
            end
            iszero(tag) && isempty(more) && continue
            key = _sorted(ntuple(k -> roots[cell[k]],N))
            index = get(lookup,key,0)
            index > 0 || throw(ArgumentError("tagged face $key is absent from the cell topology"))
            _mark!(tags,multiple,index,tag)
            for t in more
                _mark!(tags,multiple,index,t)
            end
        end
    end
end

function _entity!(by_dim, sets, memberships, d, tags)
    return get!(by_dim[d+1],tags) do
        id = Int32(length(sets)+1)
        push!(sets,(d,tags))
        for tag in tags
            push!(get!(()->Int32[],memberships,(d,tag)),id)
        end
        id
    end
end

function _label_name(names,key)
    name = get(names,key,"")
    return isempty(name) ? "$(key[1]):$(key[2])" : name
end

# Intersect Gridap labels. Adjacent patches with different physical numbers
# but the same name also share that label on their common edges and vertices.
# Cache pairs of group combinations, not individual mesh edges.
function _common_entity!(cache, by_dim, sets, memberships, names, a, b)
    return get!(cache,minmax(a,b)) do
        d,left = sets[a]
        right = sets[b][2]
        tags = Int32[t for t in left if t in right ||
            (!isempty(names) && any(u -> _label_name(names,(d,t)) ==
                                         _label_name(names,(d,u)),right))]
        _entity!(by_dim,sets,memberships,d,tags)
    end
end

function _labels!(labels,mesh,topo,roots,vertices,dim)
    # Each combination of physical groups is one disjoint Gridap entity.
    # Multiple groups can then select that same entity without duplicating
    # cells or confusing equal numeric tags in different dimensions.
    memberships = Dict{Tuple{Int,Int},Vector{Int32}}()
    sets = Tuple{Int,Vector{Int32}}[]
    by_dim = [Dict{Vector{Int32},Int32}() for _ in 0:dim]
    common = Dict{Tuple{Int32,Int32},Int32}()
    for d in dim:-1:0
        entities = G.get_face_entity(labels,d)
        # Store the first tag directly. Only overlapping groups require
        # a list, and most meshes have a single material per cell.
        multiple = Dict{Int,Vector{Int32}}()
        _assign!(entities,multiple,mesh,topo,roots,vertices,Val(d+1))
        single = Dict{Int32,Int32}()
        for i in eachindex(entities)
            tag = entities[i]
            iszero(tag) && continue
            if !haskey(multiple,i)
                id = get(single,tag,Int32(0))
                if iszero(id)
                    id = single[tag] = _entity!(by_dim,sets,memberships,d,Int32[tag])
                end
                entities[i] = id
                continue
            end
            entities[i] = _entity!(by_dim,sets,memberships,d,sort!(multiple[i]))
        end
        # A boundary edge can also meet interior facets. Its explicit wall
        # takes priority over material inherited by those facets, or PEC
        # conditions would leave the edge degrees of freedom unconstrained.
        # Do not choose arbitrarily between equally specific entities.
        if d < dim
            parent = G.get_face_entity(labels,d+1)
            incidence = G.get_faces(topo,d,d+1)
            for i in eachindex(entities)
                iszero(entities[i]) || continue
                start = Int(incidence.ptrs[i])
                stop = Int(incidence.ptrs[i+1])-1
                start > stop && continue
                best = dim+1
                owner = Int32(0)
                for j in start:stop
                    id = parent[incidence.data[j]]
                    iszero(id) && continue
                    rank = sets[id][1]
                    if rank < best
                        best = rank
                        owner = id
                    elseif rank == best && id != owner
                        owner = _common_entity!(common,by_dim,sets,memberships,
                                                mesh.physical_names,owner,id)
                    end
                end
                entities[i] = owner
            end
        end
    end
    # An empty intersection still carries its source dimension while we
    # propagate labels. Otherwise a plate/rim junction can inherit a rim
    # through another edge after the conflicting edges became unmarked.
    if !isempty(common)
        # A pairwise intersection can disappear when we visit a third
        # facet. Its ID must be free for callers adding synthetic entities.
        active = falses(length(sets))
        for d in 0:dim
            entities = G.get_face_entity(labels,d)
            for i in eachindex(entities)
                id = entities[i]
                iszero(id) && continue
                if isempty(sets[id][2])
                    entities[i] = 0
                else
                    active[id] = true
                end
            end
        end
        for ids in values(memberships)
            filter!(id -> active[id],ids)
        end
    end
    # A boundary can share its name with a material. Use the first
    # physical number in the highest dimension for that name's position.
    # Otherwise adding a boundary changes the order of the material vector.
    names = Dict{String,Vector{Int32}}()
    positions = Dict{String,Tuple{Int,Int}}()
    for (key,ids) in memberships
        name = _label_name(mesh.physical_names,key)
        if haskey(names,name)
            append!(names[name],ids)
            old = positions[name]
            if key[1]>old[1] || (key[1]==old[1] && key[2]<old[2])
                positions[name] = key
            end
        else
            names[name] = ids
            positions[name] = key
        end
    end
    for name in sort!(collect(keys(names));by=n -> positions[n])
        G.add_tag!(labels,name,unique!(sort!(names[name])))
    end
end

# Gridap and its dependencies define methods that invalidate a large part of the
# compiled mesher: the first mesh of a session took two minutes. The extension is
# compiled with Gridap loaded, so it keeps the common meshing calls once more.
if Tessella.PrecompileTools.workload_enabled(Tessella)
    Tessella.PrecompileTools.@compile_workload Tessella._precompile_meshing_workload()
end

end # module
