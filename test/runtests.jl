# Source tests run compiled, in their own modules, on a pool of workers.
# Optional integrations and local build products are outside that pool.
# There is no list to maintain. See README.md for filters and settings.
#
#     julia --project=. test/runtests.jl [filter...]      # filters match paths
#     TESSELLA_TEST_WORKERS=4                             # default: by CPU and memory
#     TESSELLA_TEST_PART=2/4                              # the second quarter of the files
using Test

const ROOT = @__DIR__

# Nearly all of the time goes into compiling the code under test, once in each
# worker that needs it. Files on the same subject are neighbours in the queue
# and a worker takes neighbours, so that few workers compile the same code.
const SUBJECTS = [r"metric|algorithm7|adapt_mesh", r"nonew|quadtri", r"occ", r"brep",
                  r"onelab", r"high_?order|higher|p2", r"transfinite", r"hybrid|pyramid"]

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

# The next file: the one after `last`, or if another worker has it, the middle
# of the longest run of files that nobody has claimed.
function next_file(queue, n, last)
    # Workers normally take the adjacent file. Only scan the whole queue
    # when another worker has already taken it or we reached the end.
    last < n && !ispath(joinpath(queue, "claim-$(last+1)")) && return last + 1
    free = [!ispath(joinpath(queue, "claim-$i")) for i in 1:n]
    best = run = 0
    at = nothing
    for i in 1:n
        run = free[i] ? run + 1 : 0
        run > best && ((best, at) = (run, i - run ÷ 2))
    end
    return at
end

# Creating the claim directory is atomic, so each file runs exactly once.
function worker(queue, id, last)
    Core.eval(Main, :(using Tessella))
    files = readlines(joinpath(queue, "files"))
    open(joinpath(queue, "results-$id"), "w") do results
        while (i = next_file(queue, length(files), last)) !== nothing
            try
                mkdir(joinpath(queue, "claim-$i"))
            catch err
                err isa Base.IOError && err.code == Base.UV_EEXIST || rethrow()
                continue
            end
            last = i
            if haskey(ENV, "GITHUB_ACTIONS")
                println("Worker ", id, " starting ", files[i])
                flush(stdout)
            end
            write(joinpath(queue, "claim-$i", "worker"), id)
            row = Base.invokelatest(run_file, files[i], joinpath(queue, "log-$i"))
            println(results, join((i, row...), '\t'))
            flush(results)
        end
    end
end

# ------------------------------------------------------------------- the pool
function discover(filters)
    files = String[]
    for (dir, subdirs, names) in walkdir(ROOT)
        dir == ROOT && filter!(d -> d ∉ ("integration", "tmp", "artifacts"), subdirs)
        for name in names
            endswith(name, "_test.jl") || continue
            path = replace(relpath(joinpath(dir, name), ROOT), '\\' => '/')
            isempty(filters) || any(f -> occursin(f, path), filters) || continue
            push!(files, path)
        end
    end
    isempty(files) && error("no test file matches $(join(filters, ", "))")
    return sort!(files; by=f -> (something(findfirst(s -> occursin(s, f), SUBJECTS), typemax(Int)), f))
end

# One part of the queue, so that files on the same subject stay together.
function part_of(files, part)
    isempty(files) && error("no test files selected")
    isempty(part) && return files
    pair = split(part, '/')
    length(pair) == 2 || error("TESSELLA_TEST_PART=$part needs k/n")
    k, n = parse.(Int, pair)
    1 <= k <= n || error("TESSELLA_TEST_PART=$part is not a part")
    stop(i) = Int(widemul(i, length(files)) ÷ n)
    before, after = stop(k-1), stop(k)
    before < after || error("TESSELLA_TEST_PART=$part selects no test files")
    return files[before+1:after]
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
        cmd = `$julia $(@__FILE__) --worker $queue $id $((id - 1) * length(files) ÷ n)`
        output = haskey(ENV, "GITHUB_ACTIONS") ? stdout : joinpath(queue, "out-$id")
        run(pipeline(ignorestatus(cmd); stdout=output,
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

# On GitHub the first failures of a file, or the start of a crash, also become an
# annotation, which can be read without the log.
function annotate(path, text)
    haskey(ENV, "GITHUB_ACTIONS") || return nothing
    lines = split(text, '\n')
    starts = findall(l -> occursin(r"Test Failed at|Error During Test at|^ERROR|signal \(?\d+|EXCEPTION_", l), lines)
    isempty(starts) && (starts = [max(1, length(lines) - 30)])
    picked = [join(lines[i:min(i + 9, end)], '\n') for i in first(starts, 3)]
    message = replace(first(join(picked, "\n...\n"), 3000), '%' => "%25", '\r' => "", '\n' => "%0A")
    println("::error file=test/$path,title=$path::$message")
    return nothing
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
        text = isfile(log) ? read(log, String) : "no output"
        println(last(text, 20_000))
        annotate(path, text)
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

if length(ARGS) == 4 && ARGS[1] == "--worker"
    worker(ARGS[2], ARGS[3], parse(Int, ARGS[4]))
else
    list = get(ENV, "TESSELLA_TEST_FILES", "")
    files = isempty(list) ? discover(ARGS) : readlines(list)
    files = part_of(files, get(ENV, "TESSELLA_TEST_PART", ""))
    bad = report(files, run_pool(files)...)
    bad == 0 || error("$bad test files failed")
end
