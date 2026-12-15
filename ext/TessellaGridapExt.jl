module TessellaGridapExt

using Tessella
using Tessella.Predicates: orient2, orient3
using Gridap.Arrays: Table
using Gridap.TensorValues: VectorValue
import Gridap.Geometry as G
import Gridap.ReferenceFEs as R

Tessella.gridap_model(path::AbstractString) = gridap_model(read_mixed_msh(path))
Tessella.gridap_model(mesh::Mesh) = gridap_model(simplex_to_mixed(mesh))

function Tessella.gridap_model(mesh::MixedMesh)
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
        s = msh_spec(b.msh)
        s.family in (:pnt,:lin,:tri,:tet) && !s.serendipity && (s.dim == 0 || s.order > 0) ||
            throw(ArgumentError("expected complete Lagrange simplices, found MSH type $(b.msh)"))
        s.dim == dim || continue
        spec === nothing || spec.msh == s.msh ||
            throw(ArgumentError("inconsistent order of top-dimensional cells"))
        spec = s
    end
    ambient = dim
    for axis in dim+1:3
        any(!iszero, @view mesh.coords[axis,:]) && (ambient = axis)
    end
    return _model(mesh, spec, Val(dim+1), Val(ambient))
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

# An endpoint equivalence alone does not imply an edge equivalence. Two
# different paths around a periodic domain can share the same endpoint
# classes. Only a single declared mapping of both ends can join two edges.
function _periodic_vertices(mesh, spec, ::Val{N}) where N
    parents = collect(Int32, axes(mesh.coords,2))
    isempty(mesh.periodic_links) && return parents
    edges = Dict{Tuple{Int32,Int32},Int}()
    for b in mesh.blocks
        b.msh == spec.msh || continue
        for cell in eachcol(b.nodes), i in 1:N-1, j in i+1:N
            get!(edges, minmax(cell[i],cell[j]), length(edges)+1)
        end
    end
    classes = collect(1:length(edges))
    adjacent = [Int32[] for _ in parents]
    for (a,b) in keys(edges)
        push!(adjacent[a],b)
    end
    for link in mesh.periodic_links
        mapping = Dict(zip(link.slave_nodes,link.master_nodes))
        for (s,m) in mapping
            _join!(parents,s,m)
            for b in adjacent[s]
                haskey(mapping,b) || continue
                other = get(edges,minmax(m,mapping[b]),0)
                other == 0 || _join!(classes,edges[(s,b)],other)
            end
        end
    end
    for i in eachindex(parents)
        _root!(parents,Int32(i))
    end
    quotient = Dict{Tuple{Int32,Int32},Int}()
    for ((a,b),i) in edges
        pair = minmax(parents[a],parents[b])
        pair[1] != pair[2] || throw(ArgumentError("periodicity collapses edge ($a, $b)"))
        id = _root!(classes,i)
        get!(quotient,pair,id) == id ||
            throw(ArgumentError("periodicity would merge distinct edges at $pair"))
    end
    return parents
end

function _model(mesh, spec, n::Val{N}, ::Val{D}) where {N,D}
    poly = N == 4 ? R.TET : N == 3 ? R.TRI : R.SEGMENT
    reffe = R.LagrangianRefFE(Float64,poly,spec.order)
    coords = [VectorValue(ntuple(i -> mesh.coords[i,j],D)) for j in axes(mesh.coords,2)]
    from,to = _node_lookup(spec,reffe,n)
    permutations = Dict{NTuple{N,Int},Vector{Int}}()
    roots = _periodic_vertices(mesh,spec,n)
    data = Int32[]
    corner_data = Int32[]
    seen = Dict{NTuple{N,Int32},Int}()
    used = falses(length(coords))
    for b in mesh.blocks
        b.msh == spec.msh || continue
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

# Topological faces use compact vertex numbers. Match with the unordered
# primary node IDs, never coordinates (two terminals can be coincident).
function _assign!(groups, mesh, topo, roots, vertices, ::Val{N}) where N
    faces = G.get_faces(topo,N-1,0)
    lookup = Dict{NTuple{N,Int32},Int}()
    sizehint!(lookup,length(faces))
    for (i,face) in enumerate(faces)
        key = _sorted(ntuple(j -> Int32(vertices[face[j]]),N))
        lookup[key] = i
    end
    meta = mesh.entity_data
    for (bi,b) in enumerate(mesh.blocks)
        msh_dimension(b.msh) == N-1 || continue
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
            ids = get!(()->Int32[],groups,index)
            iszero(tag) || tag in ids || push!(ids,tag)
            for t in more
                t in ids || push!(ids,t)
            end
        end
    end
end

function _labels!(labels,mesh,topo,roots,vertices,dim)
    # Each combination of physical groups is one disjoint Gridap entity.
    # Multiple groups can then select that same entity without duplicating
    # cells or confusing equal numeric tags in different dimensions.
    memberships = Dict{Tuple{Int,Int},Vector{Int32}}()
    next = Int32(0)
    for d in dim:-1:0
        groups = Dict{Int,Vector{Int32}}()
        _assign!(groups,mesh,topo,roots,vertices,Val(d+1))
        entities = G.get_face_entity(labels,d)
        combinations = Dict{Vector{Int32},Int32}()
        for i in eachindex(entities)
            haskey(groups,i) || continue
            ids = sort!(groups[i])
            id = get(combinations,ids,Int32(0))
            if iszero(id)
                next = Base.checked_add(next,Int32(1))
                id = combinations[ids] = next
                for tag in ids
                    push!(get!(()->Int32[],memberships,(d,tag)),id)
                end
            end
            entities[i] = id
        end
        # An unmarked subface inherits a unique parent entity. At a
        # material interface there may be no unique owner.
        if d < dim
            parent = G.get_face_entity(labels,d+1)
            incidence = G.get_faces(topo,d,d+1)
            for i in eachindex(entities)
                iszero(entities[i]) || continue
                owners = incidence[i]
                isempty(owners) && continue
                id = parent[first(owners)]
                all(j -> parent[j] == id,owners) && (entities[i] = id)
            end
        end
    end
    names = Dict{String,Vector{Int32}}()
    for key in sort!(collect(keys(memberships)))
        name = get(mesh.physical_names,key,"")
        isempty(name) && (name = "$(key[1]):$(key[2])")
        if haskey(names,name)
            append!(names[name], memberships[key])
        else
            names[name] = memberships[key]
            G.add_tag!(labels,name,names[name])
        end
    end
end

end # module
