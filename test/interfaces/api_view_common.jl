# Shared by the api_view_*_test.jl files.
include("api_mesh_common.jl")
const V = A.view

# A new view with list data: (type, data) blocks of one element each, or of n.
function list_view(blocks...; name="list")
    v = V.add(name)
    foreach(b -> V.add_list_data(v, b[1], length(b) == 3 ? b[3] : 1, b[2]), blocks)
    return v
end
# A new model with one entity of each dimension that holds the elements (type, tag, node numbers); node i
# gets the tag 10i+1+offset. Returns the tags.
function mesh_model(name, places, elements...; offset=0)
    A.model.add(name); dims = unique(Tessella.Elements.msh_dimension(e[1]) for e in elements); dim = maximum(dims); foreach(d -> A.model.add_discrete_entity(d, 1), dims)
    tags = UInt64.(10 .* axes(places, 2) .+ 1 .+ offset); G.add_nodes(dim, 1, tags, vec(Float64.(places)))
    foreach(e -> G.add_elements_by_type(1, e[1], [e[2]], tags[collect(e[3])]), elements)
    A.option("Mesh.Renumber", 0); G.generate(dim)     # a probe by the name of the model reads the mesh
    return tags
end
# A new view with one step for each (step, model, kind, tags, rows).
function model_view(steps...; name="data")
    v = V.add(name)
    foreach(s -> V.add_model_data(v, s...), steps)
    return v
end
line(xs...) = [collect(Float64, xs)'; zeros(2, length(xs))]
rows(values) = [[Float64(v)] for v in values]
text(path) = replace(read(path, String), "\r\n" => "\n")
