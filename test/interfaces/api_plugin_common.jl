# Shared by the api_plugin_*_test.jl files.
include("api_view_common.jl")
const NODES = Dict('P' => 1, 'L' => 2, 'T' => 3, 'Q' => 4, 'S' => 4, 'H' => 8, 'I' => 6, 'Y' => 5)
title(tag) = V.get_string(tag, "Name")
data(tag) = Dict(zip(V.get_list_data(tag)...))
set(plugin, options...) = foreach(((k, v),) -> v isa String ? A.plugin.set_string(plugin, k, v) : A.plugin.set_number(plugin, k, v), options)
# Runs a plugin with options; gives the tags of the views that it makes.
function run_plugin(plugin, options...)
    set(plugin, options...); before = V.get_tags(); A.plugin.run(plugin)
    return setdiff(V.get_tags(), before)
end
# The same, for a plugin that makes one view of list data: its type => data.
made(plugin, options...) = data(only(run_plugin(plugin, options...)))
# The values of list data without the coordinates.
function values_of(tag)
    types, counts, blocks = Tessella.gmsh.view.getListData(tag)
    return Dict(t => vec(reshape(b, :, Int(n))[3NODES[t[2]]+1:end, :]) for (t, n, b) in zip(types, counts, blocks))
end
# List data equal to 1e-12, or to the given tolerance.
near(a, b; atol=1e-12) = keys(a) == keys(b) && all(k -> length(a[k]) == length(b[k]) && isapprox(a[k], b[k]; atol, rtol=0), keys(b))
