module APIPartitionWorkersTest
# General.NumThreads bounds the tasks that work on a partition, a mesh check or a
# quality query, and changes no result.
using Test, Tessella
include("api_partition_common.jl")

# A vector that counts how many tasks read it at the same time.
struct Watched <: AbstractVector{Int}
    values::Vector{Int}
    active::Threads.Atomic{Int}
    peak::Threads.Atomic{Int}
end
Watched(values) = Watched(values, Threads.Atomic{Int}(0), Threads.Atomic{Int}(0))
Base.size(w::Watched) = size(w.values)
function Base.getindex(w::Watched, i::Int)
    Threads.atomic_max!(w.peak, Threads.atomic_add!(w.active, 1) + 1)
    try
        sleep(0.001); return w.values[i]
    finally
        Threads.atomic_sub!(w.active, 1)
    end
end

@testset "never more tasks at work than asked for" begin
    session() do
        pool = Threads.threadpoolsize(:default)
        for asked in (0, 1, 2, pool + 1)
            A.option("General.NumThreads", asked)
            workers = A._partition_workers()
            @test workers == (asked == 0 ? pool : asked) && Tessella.MeshTypes._parallel_workers() == workers
            for n in (0, 1, 8)
                w = Watched(collect(1:n)); seen = zeros(Int, n)
                A._partition_parallel_for(i -> seen[w[i]] += 1, 1:n, workers)
                @test all(==(1), seen) && w.active[] == 0 && min(n, 1) <= w.peak[] <= min(workers, pool)
            end
            w = Watched(collect(1:32)); flags = zeros(Int8, 8)
            Tessella.MeshTypes._scan_out_of_range!(flags, reshape(w, 4, 8), 32, workers)
            @test all(iszero, flags) && 1 <= w.peak[] <= min(workers, pool)
            w = Watched(ones(Int, 8)); values = zeros(8)
            mesh = Tessella.Mesh([0.0 1 0 0; 0 0 1 0; 0 0 0 1]; tets=cells(4, 1, 2, 3, 4))
            Tessella.MeshElementQuality._scan_qualities!(values, mesh, w, "volume", 0, 0, workers)
            @test values == fill(1/6, 8) && 1 <= w.peak[] <= min(workers, pool)
        end
        # All tasks have ended when the error of one of them is thrown.
        w = Watched(collect(1:8))
        @test_throws "third" A._partition_parallel_for(i -> w[i] == 3 && error("third"), 1:8, 2)
        @test w.active[] == 0
    end
end

@testset "the same parts for one worker and for three" begin
    session(("Mesh.PartitionCreateGhostCells", 1)) do
        triangles = at((0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0)), [entity(2, 11, [], (2, [1, 2, 3])), entity(2, 22, [], (2, [1, 3, 4]))]
        for shape in (open_skin(), triangles), strict in (false, true)
            found = map((1, 3)) do workers
                A.clear(); A.option("General.NumThreads", workers)
                build(shape); partition([1, 2]; strict)
                (rows(), state())
            end
            @test found[1] == found[2] && any(e -> kind(e) == "Ghost", A.model.get_entities())
        end
    end
end

end
