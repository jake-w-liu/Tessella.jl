# Every global name that a method of Tessella refers to must exist. Julia finds a
# missing one only when the line runs. A name built at run time cannot be checked
# and hides the use of a function, so such lookups are reported too.
module UndefinedNamesTest
using Test, Tessella

function missing_names(root::Module)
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
            Meta.isexpr(y, :call) && length(y.args) >= 3 || continue
            f, m, name = (value(y.args[i], x.code) for i in 1:3)
            (f === getfield || f === getglobal || f === getproperty) && m isa Module &&
                !(name isa QuoteNode) && push!(found, "name built at run time in $at")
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
        for method in methods(v)
            (method in seen || !(method.module in modules) || !isdefined(method, :source)) && continue
            push!(seen, method)
            scan(Base.uncompressed_ast(method), "$(method.file):$(method.line)")
        end
    end
    return found, length(seen)
end

module Broken
    export works, gone
    works(x) = x + 1
    fails(x) = x > 0 ? works(x) : not_there(x)
    hides(x) = getfield(@__MODULE__, Symbol("wor", x))(1)
end

@testset "every global name exists" begin
    found, count = missing_names(Broken)
    @test count == 3 && length(found) == 3
    @test any(contains("not_there"), found) && any(endswith("exports gone"), found) &&
          any(startswith("name built"), found)
    found, count = missing_names(Tessella)
    @test isempty(found)
    @test count > 10_000
end
end
