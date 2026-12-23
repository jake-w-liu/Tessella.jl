# Shared by the api_partition_*_test.jl files: small discrete models written as
# tables, their partition, and the rows that describe the result.
include("api_mesh_common.jl")
const E = Tessella.Elements

# ------------------------------------------------------------------ models
# A model is (places, entities). An entity is (dim, tag, boundary, cells) and a cell
# (type, columns of places). Entities come by dimension, the last one is a top one.
const Cell = Tuple{Int,Vector{Int}}
const Entity = Tuple{Int,Int,Vector{Int},Vector{Cell}}
const Shape = Tuple{Matrix{Float64},Vector{Entity}}
at(places...) = reduce(hcat, [collect(Float64, p) for p in places])
entity(dim, tag, boundary, cells...) = (dim, tag, collect(Int, boundary), Cell[(t, collect(Int, c)) for (t, c) in cells])::Entity

# Two tetrahedra above and below the triangle 1, 2, 3, bounded by six triangles.
const TWO = at((0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (0, 0, -1))
const PAIR = [(4, [1, 2, 3, 4]), (4, [1, 3, 2, 5])]
const SKIN = [(2, c) for c in ([1, 2, 4], [2, 3, 4], [3, 1, 4], [1, 3, 5], [3, 2, 5], [2, 1, 5])]
skin() = (TWO, [entity(2, 30, [], SKIN...), entity(3, 11, [30], PAIR...)])
open_skin() = (TWO, [[entity(2, 30 + k, [], SKIN[k]) for k in 1:6]; entity(3, 11, 31:36, PAIR...)])
regions() = (TWO, [entity(3, 11, [], PAIR[1]), entity(3, 22, [], PAIR[2])])

# Node n of the table gets the tag 10 + n, elements are numbered from 501. A node goes
# to the first entity that uses it, or with `loose` to the last one, as in a file that
# keeps all nodes on the Volume.
function build((places, model)::Shape; groups=(), loose=false)
    A.model.add("parts"); A.option("Mesh.Renumber", 0)
    foreach(e -> A.model.add_discrete_entity(e[1:3]...), model)
    placed = Set{Int}()
    for (dim, tag, _, cells) in (loose ? reverse(model) : model), (_, c) in cells, n in (loose ? axes(places, 2) : c)
        n in placed && continue
        push!(placed, n); G.add_nodes(dim, tag, [10 + n], places[:, n])
    end
    uid = 500
    for (_, tag, _, cells) in model, (type, c) in cells
        G.add_elements_by_type(tag, type, [uid += 1], 10 .+ c)
    end
    foreach(g -> A.model.add_physical_group(g[1], collect(Int, g[3]); tag=g[2]), groups)
    G.generate(model[end][1])
end

# Elements of an entity: tag => (type, nodes).
function owned(dim, tag=-1)
    found = Dict{Int,Tuple{Int,Vector{Int}}}()
    for (type, tags, nodes) in zip(G.get_elements(dim, tag)...)
        width = E.msh_num_nodes(type)
        for (k, uid) in enumerate(tags)
            found[uid] = (type, nodes[width*(k-1)+1:width*k])
        end
    end
    return found
end
top() = maximum(first, A.model.get_entities())

# Elements and their parts: `parts` are those of the top elements by tag, and an
# element below them takes the lowest part of the top elements that hold its nodes.
function split_elements(parts)
    above = sort!(collect(owned(top())); by=first)
    tags = Int[]; owners = Int[]
    for dim in 0:top(), (uid, (_, nodes)) in sort!(collect(owned(dim)); by=first)
        push!(tags, uid)
        push!(owners, minimum((p for ((_, (_, all)), p) in zip(above, parts) if issubset(nodes, all)); init=maximum(parts)))
    end
    return tags, owners
end
partition(parts; strict=false) = G.partition(maximum(parts), split_elements(parts)...; strict_brep=strict)

# ------------------------------------------------------------------ results
kind(e) = first(split(A.model.get_type(e...)))
parents(dim, parent) = [t for (d, t) in A.model.get_entities(dim) if kind((d, t)) == "Partition" && A.model.get_parent(d, t) == parent]
bounds(dim, tag) = dim == 0 || kind((dim, tag)) == "Ghost" ? Int[] : Int[b[2] for b in A.model.get_boundary([(dim, tag)], false, true, false)]
ghosts(e) = kind(e) == "Ghost" ? sort!([(Int(t), Int(p)) for (t, p) in zip(G.get_ghost_elements(e...)...)]) : Tuple{Int,Int}[]

described() = Dict(e => (A.model.get_type(e...), A.model.get_parent(e...), Int.(A.model.get_partitions(e...)), Set(bounds(e...)), owned(e...), ghosts(e))
                   for e in A.model.get_entities())

digest(v) = "$(length(v)):$(sum(i * Int(x) for (i, x) in enumerate(v); init=0))"
ints(v) = join(Int.(v), ",")
# One row for each entity and Physical group, in the form of the table of Gmsh's
# results: fixtures/gmsh_4152_api_partition_tables.txt.
function rows()
    table = String[]
    for (dim, tag) in A.model.get_entities()
        e = (dim, tag); part = kind(e) == "Partition"
        cells = join(("$(Int(t))=$(digest(i))/$(digest(n))" for (t, i, n) in zip(G.get_elements(dim, tag)...)), " ")
        boundary = dim == 3 ? sort!(abs.(bounds(dim, tag))) : bounds(dim, tag)
        push!(table, join(("$dim $tag", digest(G.get_nodes(dim, tag)[1]), cells, ints(part ? A.model.get_parent(dim, tag) : (-1, -1)),
            ints(part || kind(e) == "Ghost" ? A.model.get_partitions(dim, tag) : Int[]), ints(boundary),
            join(("$t:$p" for (t, p) in ghosts(e)), " ")), "|"))
    end
    for (dim, tag) in A.model.get_physical_groups()
        push!(table, "group $dim $tag|" * ints(sort(A.model.get_entities_for_physical_group(dim, tag))))
    end
    return table
end

# Corners of the faces of a cell in three dimensions and of the edges of one in two,
# turned outwards.
const TOPOLOGY = Tessella.MeshEntityTopology
function sides(type, nodes)
    patterns = E.msh_dimension(type) == 2 ? TOPOLOGY._simplex_edge_patterns(type) :
        (TOPOLOGY._simplex_face_patterns(type, 3)..., TOPOLOGY._simplex_face_patterns(type, 4)...)
    return Vector{Int}[nodes[collect(p)] for p in patterns]
end
corners(type, nodes) = nodes[1:E.msh_num_nodes(E.msh_type(E.msh_family(type), 1))]
# The same corners in the same sense, starting anywhere; `turned` gives the other one.
from_lowest(c) = circshift(c, 1 - argmin(c))
turned(c) = [c[1]; reverse(c[2:end])]
senses(c) = length(c) == 2 ? (c, reverse(c)) : (from_lowest(c), from_lowest(turned(c)))
# Sides of the cells of an entity that no other of its cells has.
function border(dim, tag)
    count = Dict{Vector{Int},Vector{Vector{Int}}}()
    for (type, nodes) in values(owned(dim, tag)), s in sides(type, nodes)
        push!(get!(Vector{Vector{Int}}, count, sort(s)), senses(s)[1])
    end
    return Set(only(s) for s in values(count) if length(s) == 1)
end
# Cells of the boundary of an entity, each in the sense its sign gives.
walls(dim, tag) = [senses(corners(cell...))[b > 0 ? 1 : 2] for b in bounds(dim, tag) for cell in values(owned(dim - 1, abs(b)))]
closed(dim, tag) = (w = walls(dim, tag); allunique(w) && Set(w) == border(dim, tag))
