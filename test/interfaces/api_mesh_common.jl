# Shared by the api_mesh_*_test.jl files: sessions, small models and meshes, and
# checks that run over a table of calls `(function, arguments, ...)`. A table needs
# no closure for each call, which would be compiled one by one.
# The bodies of these tests run once: interpreting them costs less than compiling them.
Base.Experimental.@compiler_options compile=min optimize=0 infer=false
const A = Tessella.API
const G = A.mesh
const M = Tessella.Model
const NO_NODES = (UInt64[], Float64[], Float64[])
const NO_ELEMENTS = (Int32[], Vector{UInt64}[], Vector{UInt64}[])

# Bytes of a call that has run before. Its module is not part of this one, so it is compiled.
const COMPILED = Module(:Compiled)
Core.eval(COMPILED, :(measured(f, args...) = @allocated f(args...)))
bytes_of(f, args...) = (COMPILED.measured(f, args...); COMPILED.measured(f, args...))

function session(@nospecialize(action), options...)
    A.finalize(); A.initialize()
    try
        A.option("General.Terminal", 0)
        foreach(o -> A.option(o...), options)
        action()
    finally
        A.finalize()
    end
end

# Opens a mesh file and keeps its data and comments with the mesh; otherwise they become views.
function open_with_data(path)
    A.open(path); mesh = Tessella.read_mixed_msh(path)
    lock(A.STATE_LOCK) do
        A._replace_mesh_cache_locked!(mesh, A._higher_classification_from_data(mesh, "test"))
    end
end

function open_source(text)
    mktempdir() do directory
        path = joinpath(directory, "model.geo")
        write(path, text)
        A.open_geo!(path; mesh_dim=0).lists
    end
end

# ------------------------------------------------------------------ meshes
# Installs a mesh without entities, as after reading a file that has none.
function install(mesh)
    lock(A.STATE_LOCK) do
        A._replace_mesh_cache_locked!(A._copy_mesh(mesh))
        A._native_lookup_invalidate_locked!()
    end
end
cells(width, nodes...) = reshape(Int32[nodes...], width, :)
# One line, one triangle and one tetrahedron: elements 1, 2 and 3.
tetrahedron(x=1.0, y=1.0, z=1.0) = Tessella.Mesh([0 x 0 0; 0 0 y 0; 0 0 0 z];
    segs=cells(2, 1, 2), tris=cells(3, 1, 2, 3), tets=cells(4, 1, 2, 3, 4))
chain(n) = Tessella.Mesh([(0:n)'; zeros(2, n + 1)]; segs=Int32[(1:n)'; (2:n+1)'])

# ------------------------------------------------------------------ models
# The unit square, Point, Curve and Surface tags from 1. With `n`, every Curve has
# n nodes and the triangles are structured.
function square(; n=0, size=0.0)
    for (t, (x, y)) in enumerate(((0, 0), (1, 0), (1, 1), (0, 1)))
        A.model.add_point(x, y, 0; tag=t, meshSize=size)
    end
    for t in 1:4
        A.model.add_line(t, mod1(t + 1, 4); tag=t)
        n > 0 && G.set_transfinite_curve(t, n)
    end
    A.model.add_curve_loop([1, 2, 3, 4]; tag=1)
    A.model.add_plane_surface([1]; tag=1)
    n > 0 && G.set_transfinite_surface(1)
end

# The unit square with nx by ny cells, swept with QuadTriNoNewVerts.
sweep(nx=5, ny=1; layers="1", height=1, x=0, first=1, name="sweep", recombine=true, laterals="") = (p = first - 1; """
    Point($(p+1))={$x,0,0,1};Point($(p+2))={$(x+1),0,0,1};Point($(p+3))={$(x+1),1,0,1};Point($(p+4))={$x,1,0,1};
    Line($(p+1))={$(p+1),$(p+2)};Line($(p+2))={$(p+2),$(p+3)};Line($(p+3))={$(p+3),$(p+4)};Line($(p+4))={$(p+4),$(p+1)};
    Curve Loop($(p+1))={$(p+1),$(p+2),$(p+3),$(p+4)};Plane Surface($(p+1))={$(p+1)};
    Transfinite Curve{$(p+1),$(p+3)}=$(nx+1);Transfinite Curve{$(p+2),$(p+4)}=$(ny+1);Transfinite Surface{$(p+1)};
    $(recombine ? "Recombine Surface{$(p+1)};" : "")
    $name[]=Extrude{0,0,$height}{Surface{$(p+1)};Layers{$layers};Recombine;QuadTriNoNewVerts $laterals;};
    """)

# ----------------------------------------------------------------- queries
nodes() = G.get_nodes()[1]
elements() = reduce(vcat, G.get_elements()[2]; init=UInt64[])
place(n) = G.get_node(n)[1]
entities(dim) = last.(A.model.get_entities(dim))
types(dim=-1, tag=-1) = Dict(Int(t) => length(e) for (t, e) in zip(G.get_elements(dim, tag)[1:2]...))
record(dim, tag) = (G.get_nodes(dim, tag), G.get_elements(dim, tag))
records() = Dict(e => record(e...) for e in A.model.get_entities())
state() = (G.get_nodes(), G.get_elements(), G.get_max_node_tag(), G.get_max_element_tag())
consistent() = allunique(nodes()) && allunique(elements()) &&
    issubset(reduce(vcat, G.get_elements()[3]; init=UInt64[]), nodes())

# Length, area or volume of the elements of an entity, none of them turned over.
function measure(dim, tag=-1)
    total = 0.0
    for t in G.get_element_types(dim, tag)
        q, w = G.get_integration_points(t, "Gauss3")
        d = G.get_jacobians(t, q, tag)[2]
        @test all(>(0), d)
        total += sum(w .* reshape(d, length(w), :))
    end
    return total
end

# ------------------------------------------------------------------ tables
# Calls whose value or type differs from the expected one.
function wrong(table)
    got = Any[(f, args, f(args...)) for (f, args, _) in table]
    return [(nameof(g[1]), g[2:3]...) for (g, t) in zip(got, table) if !(g[3] == t[3] && typeof(g[3]) === typeof(t[3]))]
end

# Calls that do not throw `error`, a type, an exception or a part of the message, or
# that change what `kept()` returns.
function accepted(@nospecialize(error), table; kept=state)
    before = kept()
    thrown(f, args) = try f(args...); nothing catch e; e end
    fits(e) = error isa Type ? e isa error : error isa Exception ? typeof(e) === typeof(error) && e.msg == error.msg :
        occursin(error, sprint(showerror, e))
    return [(nameof(f), args) for (f, args) in table if !(e = thrown(f, args); e !== nothing && fits(e) && kept() == before)]
end
