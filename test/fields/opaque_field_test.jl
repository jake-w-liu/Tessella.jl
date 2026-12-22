# Fields whose type is hidden behind a function pointer answer like the field
# they hold, so the mesh kernels compile once for every Field graph.
module OpaqueFields
using Test, Tessella
const F = Tessella.SizeField
const A = Tessella.API

struct Tensor <: F.AbstractAnisoField end
F.metric_at(::Tensor, x, y, z) = F.isotropic_metric(0.5 + x)
struct Inconsistent <: F.AbstractAnisoField end
F.metric_at(::Inconsistent, x, y, z) = 1.0

const POINT = (0.3, 0.4, 0.2)
answers(field) = [f(field, POINT..., entity...) for f in (F.size_at, F.field_value, F.metric_at)
                  for entity in ((), (nothing,), ((2, 7),), ((3, 1),))]

@testset "same answers" begin
    distance = F.DistanceField(; points=[(0.0, 0.0, 0.0)])
    box = F.BoxField(0, 0.35, 0, 1, 0, 1; vin=0.1, vout=0.4)
    for field in (F.ConstantSize(0.2), F.FunctionSize((x, y, z) -> 0.1 + x * y), F.BoundedSize(distance; size_min=0.1),
            F.RestrictField(box; surfaces=[7]), F.MinSize((F.ConstantSize(0.3), box)), Tensor())
        opaque = F.opaque_field(field)
        @test typeof(opaque) === (field isa F.AbstractAnisoField ? F.OpaqueAniso : F.OpaqueSize)
        @test answers(opaque) == answers(field)
        @test F.opaque_field(opaque) === opaque
    end
    scalar = F.opaque_field(distance)
    @test scalar isa F.OpaqueField && !(scalar isa F.AbstractSizeField)
    @test F.field_value(scalar, POINT...) == F.field_value(distance, POINT...)
    @test F.opaque_field(nothing) === nothing
end

@testset "errors pass through" begin
    @test_throws r"non-positive" F.size_at(F.opaque_field(F.FunctionSize((x, y, z) -> -1.0)), POINT...)
    @test_throws r"not Metric3" F.metric_at(F.opaque_field(Inconsistent()), POINT...)
    @test_throws "user error" F.size_at(F.opaque_field(F.FunctionSize((x, y, z) -> error("user error"))), POINT...)
end

@testset "the field stays alive and a query allocates nothing" begin
    opaque = let values = fill(0.25, 1000)
        F.opaque_field(F.FunctionSize((x, y, z) -> values[1 + floor(Int, 999x)]))
    end
    GC.gc()
    total(field, n) = sum(F.size_at(field, i / n, 0.0, 0.0) for i in 1:n)
    @test total(opaque, 100) == 25
    @test @allocated(total(opaque, 100)) <= 64
end

@testset "the session and .geo files mesh with opaque fields" begin
    A.initialize()
    try
        A.option("General.Terminal", 0)
        A.model.occ.add_rectangle(0, 0, 0, 1, 1)
        A.model.occ.synchronize()
        field = A.mesh.field.add("MathEval")
        A.mesh.field.set_string(field, "F", "0.1+0.2*x")
        @test A._session_size_field_locked(A.CURRENT[]) === nothing
        A.mesh.field.set_as_background_mesh(field)
        @test A._session_size_field_locked(A.CURRENT[]) isa F.OpaqueSize
    finally
        A.finalize()
    end
end
end
