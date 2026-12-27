# Every global name that a method of Tessella refers to must exist. Julia finds a
# missing one only when the line runs. A name built at run time cannot be checked
# and hides the use of a function, so such lookups are reported too. So is the call
# of a function whose name a local variable has taken, as in `last = 3; last(x)`, or a
# module: `view` is one in the API.
# In the inner loops named below a variable that an inner function uses must be assigned
# once. Otherwise it lives in a box, and each use is a call at run time that allocates.
module UndefinedNamesTest
using Test, Tessella

const INNER_LOOP_FILES = r"^(Model(OCC)?Boolean\w*|ModelOCCMeasures|ModelNURBSSurfaces|ModelCurved)\.jl$"
const INNER_LOOPS = (:_triangle_angle_shape_from, :_p2_scaled_range, :_location_uvw, :_dist_ray_patch,
    :_dist_ray_ruled, :_dist_encoded_contains, :_ruled_principal_curvatures, :_adapt_collapse_pass,
    :_adapt_triangles, :_bamg_grade!, :_model_curve_curvature_metric, :_occ_import_project_pcurve,
    :_occ_move_traces!, :_rb_gate, :_vertexflipstar, :getvertexstar!, :tri_edge_2d, :_symmetric_jacobi,
    :_probe_simplex, :_blv_direction)
is_inner_loop(method) = method.name in INNER_LOOPS ||
    occursin(INNER_LOOP_FILES, basename(replace(string(method.file), '\\' => '/')))

function missing_names(root::Module, inner_loop=is_inner_loop)
    modules = Module[]
    function add(m)
        m in modules && return
        push!(modules, m)
        for s in names(m; all=true)
            isdefined(m, s) || continue
            v = getfield(m, s)
            v isa Module && parentmodule(v) === m && add(v)
        end
    end
    add(root)
    found = Set{String}(); seen = Set{Method}()
    scan(x, at) = nothing
    # `@sync` and `@async` agree on a variable with a generated name.
    scan(x::GlobalRef, at) = isdefined(x.mod, x.name) || startswith(string(x.name), "##") ||
        push!(found, "$(x.mod).$(x.name) in $at")
    scan(x::Expr, at) = foreach(y -> scan(y, at), x.args)
    value(x, code) = x isa Core.SSAValue ? value(code[x.id], code) :
        x isa GlobalRef && isdefined(x.mod, x.name) ? getglobal(x.mod, x.name) : x
    function scan(x::Core.CodeInfo, at)
        for y in x.code
            scan(y, at)
            Meta.isexpr(y, :(=)) && (y = y.args[2])
            Meta.isexpr(y, :call) && value(y.args[1], x.code) isa Module &&
                push!(found, "module $(value(y.args[1], x.code)) called in $at")
            Meta.isexpr(y, :call) && length(y.args) >= 3 || continue
            f, m, name = (value(y.args[i], x.code) for i in 1:3)
            (f === getfield || f === getglobal || f === getproperty) && m isa Module &&
                !(name isa QuoteNode) && push!(found, "name built at run time in $at")
        end
    end
    function scan_locals(x, method, at)
        assigned = Dict{Int,Vector{Any}}()
        for y in x.code
            Meta.isexpr(y, :(=)) && y.args[1] isa Core.SlotNumber &&
                push!(get!(assigned, y.args[1].id, []), y.args[2])
        end
        # A variable that gets an argument, an inner function or a global one is meant to be called.
        callable(y, seen) = y isa GlobalRef ? value(y, x.code) isa Function : Meta.isexpr(y, :new)
        callable(y::Core.SSAValue, seen) = callable(x.code[y.id], seen)
        callable(y::Core.SlotNumber, seen) = y.id <= method.nargs || y.id in seen ||
            all(z -> callable(z, [seen; y.id]), get(assigned, y.id, []))
        for y in x.code
            Meta.isexpr(y, :(=)) && (y = y.args[2])
            Meta.isexpr(y, :call) || continue
            f = y.args[1]
            f isa Core.SSAValue && (f = x.code[f.id])
            f isa Core.SlotNumber && !callable(f, Int[]) || continue
            name = x.slotnames[f.id]
            isdefined(method.module, name) && getglobal(method.module, name) isa Function &&
                push!(found, "local variable $name called in $at")
        end
    end
    function scan_boxes(x, at)
        for y in x.code
            slot = Meta.isexpr(y, :(=)) ? y.args[1] : nothing
            slot isa Core.SlotNumber && (y = y.args[2])
            (Meta.isexpr(y, :call) || Meta.isexpr(y, :new)) && y.args[1] == GlobalRef(Core, :Box) &&
                push!(found, "boxed variable $(slot isa Core.SlotNumber ? x.slotnames[slot.id] : "") in $at")
        end
    end
    scan(x::Core.ReturnNode, at) = isdefined(x, :val) && scan(x.val, at)
    scan(x::Core.GotoIfNot, at) = scan(x.cond, at)
    for m in modules, s in names(m)
        isdefined(m, s) || push!(found, "$m exports $s")
    end
    for m in modules, s in names(m; all=true)
        isdefined(m, s) || continue
        v = getfield(m, s)
        v isa Union{Function,Type} || continue
        list = collect(methods(v))
        # An inner function or `do` block is a type of the module. Its body is a method of the instances.
        v isa Type && v <: Function && append!(list, [x.method for x in
            Base._methods_by_ftype(Tuple{v,Vararg{Any}}, -1, Base.get_world_counter())])
        for method in list
            (method in seen || !(method.module in modules) || !isdefined(method, :source)) && continue
            push!(seen, method)
            source = Base.uncompressed_ast(method); at = "$(method.file):$(method.line)"
            scan(source, at)
            scan_locals(source, method, at)
            inner_loop(method) && scan_boxes(source, at)
        end
    end
    return found, length(seen)
end

module Broken
    export works, gone
    works(x) = x + 1
    fails(x) = x > 0 ? works(x) : not_there(x)
    hides(x) = getfield(@__MODULE__, Symbol("wor", x))(1)
    takes(x) = (last = 3; last(x))
    inner(x) = (first(y) = lost(y); first(x))
    chosen(x) = (last = x > 0 ? sin : cos; last(x))
    shares(x) = (total = 0.0; foreach(y -> total += y, x); total)
    module view end
    looks(x) = view(x, 1:2)
end

@testset "every global name exists" begin
    found, count = missing_names(Broken, method -> true)
    @test count == 10 && length(found) == 7
    @test any(contains("not_there"), found) && any(contains("lost"), found) &&
          any(endswith("exports gone"), found) &&
          any(startswith("name built"), found) && any(startswith("local variable last"), found) &&
          any(startswith("boxed variable total"), found) && any(contains("view called"), found)
    found, count = missing_names(Tessella)
    @test isempty(found)
    @test count > 20_000
end
end
