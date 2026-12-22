# Every `*_test.jl` below test/ (except test/integration, which needs optional
# packages) runs compiled, in its own module, on a pool of worker processes.
# There is no list to maintain. See README.md for filters and settings.
#
#     julia --project=. test/runtests.jl [filter...]      # filters match paths
#     TESSELLA_TEST_WORKERS=4                             # default: by CPU and memory
using Test

const ROOT = @__DIR__

# Files that take long enough to matter are started first.
const SLOW_FIRST = [
    "functional/adapt_mesh_test.jl",
    "fields/sizefield_test.jl",
    "interfaces/api_nonew_b4_free_strip_boundary_test.jl",
    "interfaces/cli_onelab_listener_test.jl",
    "interfaces/cli_onelab_remote_test.jl",
    "meshing/mesh3d_test.jl",
    "geometry/model_occ_curved_standalone_test.jl",
    "geometry/geo_quadtri_nonew_shapes_test.jl",
    "geometry/model_metric_algorithm7_functional_test.jl",
    "geometry/brep_assembly_functional_test.jl",
    "interfaces/api_occ_boolean_crossed_cylinders_test.jl",
    "interfaces/api_mixed_cache_test.jl",
]

# ---------------------------------------------------------------- one worker
function run_file(path, log)
    scope = Core.eval(Main, :(module $(gensym(:TestFile)) end))
    Core.eval(scope, :(using Test, LinearAlgebra, Tessella))
    api = getfield(Main, :Tessella).API
    started = time()
    counts = open(log, "w") do io
        redirect_stdio(stdout=io, stderr=io) do
            try
                set = @testset "$path" begin
                    Base.include(scope, joinpath(ROOT, path))
                end
                c = Test.get_test_counts(set)
                (c.passes + c.cumulative_passes, c.fails + c.cumulative_fails,
                 c.errors + c.cumulative_errors, c.broken + c.cumulative_broken)
            catch err
                err isa Test.TestSetException || rethrow()
                (err.pass, err.fail, err.error, err.broken)
            finally
                api.CURRENT[] === nothing || api.finalize()
            end
        end
    end
    return (counts..., time() - started)
end

# Creating the claim directory is atomic, so each file runs exactly once.
function worker(queue, id)
    Core.eval(Main, :(using Tessella))
    files = readlines(joinpath(queue, "files"))
    open(joinpath(queue, "results-$id"), "w") do results
        for (i, path) in enumerate(files)
            try
                mkdir(joinpath(queue, "claim-$i"))
            catch
                continue
            end
            write(joinpath(queue, "claim-$i", "worker"), id)
            row = Base.invokelatest(run_file, path, joinpath(queue, "log-$i"))
            println(results, join((i, row...), '\t'))
            flush(results)
        end
    end
end

# ------------------------------------------------------------------- the pool
function discover(filters)
    files = String[]
    for (dir, _, names) in walkdir(ROOT), name in names
        endswith(name, "_test.jl") || continue
        path = replace(relpath(joinpath(dir, name), ROOT), '\\' => '/')
        startswith(path, "integration/") && continue
        isempty(filters) || any(f -> occursin(f, path), filters) || continue
        push!(files, path)
    end
    isempty(files) && error("no test file matches $(join(filters, ", "))")
    return sort!(files; by=f -> (something(findfirst(==(f), SLOW_FIRST), typemax(Int)), f))
end

# A worker needs one core and about 2.5 GB (measured peaks: 1.6 to 2.4 GB).
function worker_count(nfiles)
    n = tryparse(Int, get(ENV, "TESSELLA_TEST_WORKERS", ""))
    n === nothing && (n = min(Sys.CPU_THREADS, Int(Sys.total_memory() ÷ (5 * 2^29)), 8))
    return clamp(n, 1, nfiles)
end

function run_pool(files)
    queue = mktempdir()
    write(joinpath(queue, "files"), join(files, '\n'))
    n = worker_count(length(files))
    println("Running ", length(files), " test files on ", n, " workers."); flush(stdout)
    project = dirname(Base.active_project())
    started = time()
    julia = `$(Base.julia_cmd()) --project=$project --startup-file=no --check-bounds=yes --compile=yes -O0 --threads=1`
    run(`$julia -e "using Tessella"`)       # build the package image once
    workers = map(1:n) do id
        cmd = `$julia $(@__FILE__) --worker $queue $id`
        run(pipeline(ignorestatus(cmd); stdout=joinpath(queue, "out-$id"),
                     stderr=joinpath(queue, "err-$id")); wait=false)
    end
    foreach(wait, workers)
    rows = Dict{Int,Vector{Float64}}()
    for id in 1:n, line in eachline(joinpath(queue, "results-$id"))
        fields = split(line, '\t')
        rows[parse(Int, fields[1])] = parse.(Float64, fields[2:end])
    end
    return queue, rows, time() - started
end

function report(files, queue, rows, elapsed)
    bad = 0
    for (i, path) in enumerate(files)
        row = get(rows, i, nothing)
        if row === nothing
            bad += 1
            println("\nCRASHED  ", path)
            claim = joinpath(queue, "claim-$i", "worker")
            isfile(claim) && print(read(joinpath(queue, "err-" * read(claim, String)), String))
        elseif row[2] + row[3] > 0
            bad += 1
            println("\nFAILED   ", path)
        elseif sum(view(row, 1:4)) == 0
            bad += 1
            println("\nEMPTY    ", path, " ran no assertion")
        else
            continue
        end
        log = joinpath(queue, "log-$i")
        isfile(log) && println(last(read(log, String), 20_000))
    end
    total(k) = Int(sum(r[k] for r in values(rows); init=0.0))
    slow = sort!([(r[5], files[i]) for (i, r) in rows]; rev=true)
    println("\nSlowest files:")
    foreach(((t, f),) -> println(lpad(round(t; digits=1), 8), " s  ", f), first(slow, 10))
    println("\n", total(1), " passed, ", total(2), " failed, ", total(3), " errored, ",
            total(4), " broken in ", length(files), " files, ", round(elapsed; digits=1), " s")
    out = get(ENV, "TESSELLA_TEST_TIMINGS", "")
    isempty(out) || write(out, join(("$(files[i])\t$(join(r, '\t'))" for (i, r) in sort!(collect(rows))), '\n'))
    return bad
end

if length(ARGS) == 3 && ARGS[1] == "--worker"
    worker(ARGS[2], ARGS[3])
else
    files = isfile(get(ENV, "TESSELLA_TEST_FILES", "")) ?
        readlines(ENV["TESSELLA_TEST_FILES"]) : discover(ARGS)
    bad = report(files, run_pool(files)...)
    bad == 0 || error("$bad test files failed")
end
