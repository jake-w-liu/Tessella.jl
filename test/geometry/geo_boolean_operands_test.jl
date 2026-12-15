# `.geo` Boolean operand groups — the upstream
# `'{' ListOfShapes BooleanOption '}'` production (Gmsh.y `Boolean`/
# `BooleanShape`). Operand members are `ListOfShapes` items of any
# dimension (`Point`/`Curve`/`Line`/`Surface`/`Volume` blocks, `Line` as
# the `Curve` lexer alias, `GeoEntity{d}` clauses, `Physical`/`Parent`
# selectors, `:` wildcards and inline `Kind(tag) = ...` definitions), then
# the trailing `Delete`/`Recursive Delete` option with an optional `FExpr`
# gate. Operand lists reduce — side effects included — before the
# OpenCASCADE factory gate upstream, so resolution happens even under
# built-in. Typed OCC solids and mixed-dimensional operations use the
# same native kernel as `model.occ.*`. Operand dims the bounded kernel cannot
# map (0/1) surface the endpoint's own message plus the recoverable
# `Could not apply boolean operator`, and the statement stream continues.

using Test
using Tessella

function _execute_geo_source(source::AbstractString;mesh_dim=0)
    mktempdir() do dir
        path=joinpath(dir,"script.geo")
        write(path,source)
        execute_geo(path;mesh_dim=mesh_dim)
    end
end

# A unit box plus a `1×1` wall exactly covering its mid-plane — the
# `occ.fragment` volume-by-surface fixture from the API suite.
const _BOX_WALL="""
    SetFactory("OpenCASCADE");
    Box(1) = {0,0,0, 1,1,1};
    Rectangle(7) = {0,0,0.5, 1,1};
"""

@testset "volume fragmented by a surface wall" begin
    ex=_execute_geo_source(_BOX_WALL * """
        BooleanFragments{ Volume{1}; Delete; }{ Surface{7}; Delete; }
        """)
    @test isempty(ex.errors)
    # two half-volumes; the wall rebounds at its own tag
    @test sort(collect(keys(ex.model.volumes)))==[1,2]
    @test haskey(ex.model.surfaces,7)
    # the standalone `Boolean` term form takes the same operands — its
    # production carries no `tEND`, so a trailing `;` is the stray-token
    # syntax error upstream reports
    ex=_execute_geo_source(_BOX_WALL * """
        BooleanFragments{ Volume{1}; Delete; }{ Surface{7}; Delete; };
        """)
    @test ex.errors==["syntax error (;)"]
    @test sort(collect(keys(ex.model.volumes)))==[1,2]
    # tagged form with a multi-piece result — upstream `_multiBind` binds
    # the first top-dim piece at the tag (a half-box, six faces, mass 0.5),
    # reports `Msg::Error` on the second and drops the unbound remainder;
    # `booleanOperator` still returns true so no `Could not apply` follows
    # (verified live against Gmsh 4.15.2)
    ex=_execute_geo_source("""
        SetFactory("OpenCASCADE");
        Box(1) = {0,0,0, 1,1,1};
        Rectangle(7) = {-0.5,-0.5,0.5, 2,2};
        BooleanFragments(9) = { Volume{1}; Delete; }{ Surface{7}; Delete; };
        """)
    @test ex.errors==["Cannot bind multiple volumes to single tag 9"]
    @test sort(collect(keys(ex.model.volumes)))==[9]
    @test length(ex.model.surfaces)==6
end

# A unit box plus a `2×2` wall overhanging its footprint — the sheet's
# rim survives a `Surface - Volume` cut as the outside frame, and its
# interior patch is the `Volume ∩ Surface` section.
const _BOX_OVERHANG="""
    SetFactory("OpenCASCADE");
    Box(1) = {0,0,0, 1,1,1};
    Rectangle(7) = {-0.5,-0.5,0.5, 2,2};
"""

@testset "surface object operands" begin
    # sheet minus volume keeps the outside frame, rebound at its own tag
    ex=_execute_geo_source(_BOX_OVERHANG * """
        BooleanDifference{ Surface{7}; Delete; }{ Volume{1}; Delete; }
        """)
    @test isempty(ex.errors)
    @test isempty(ex.model.volumes)
    @test haskey(ex.model.surfaces,7)
    # volume ∩ sheet yields the section sheet
    ex=_execute_geo_source(_BOX_OVERHANG * """
        BooleanIntersection{ Volume{1}; Delete; }{ Surface{7}; Delete; }
        """)
    @test isempty(ex.errors)
    @test isempty(ex.model.volumes)
    @test haskey(ex.model.surfaces,7)
end

@testset "volume-only operands preserve retained shapes" begin
    ex=_execute_geo_source("""
        SetFactory("OpenCASCADE");
        Box(1) = {0,0,0, 1,1,1};
        Box(2) = {0.5,0,0, 1,1,1};
        BooleanUnion{ Volume{1}; Delete; }{ Volume{2}; Delete; }
        """)
    @test isempty(ex.errors)
    @test length(ex.model.volumes)==1
    # `Recursive Delete` is accepted and treated like `Delete` upstream
    ex=_execute_geo_source("""
        SetFactory("OpenCASCADE");
        Box(1) = {0,0,0, 1,1,1};
        Box(2) = {0.5,0,0, 1,1,1};
        BooleanUnion{ Volume{1}; Recursive Delete; }
                    { Volume{2}; Recursive Delete; }
        """)
    @test isempty(ex.errors)
    @test length(ex.model.volumes)==1
    # `Delete FExpr` gates: `Delete 0` keeps the object, `Delete 1`
    # removes the tool — the union rebinds at the post-removal maximum
    ex=_execute_geo_source("""
        SetFactory("OpenCASCADE");
        Box(1) = {0,0,0, 1,1,1};
        Box(2) = {0.5,0,0, 1,1,1};
        BooleanUnion{ Volume{1}; Delete 0; }{ Volume{2}; Delete 1; }
        """)
    @test isempty(ex.errors)
    @test sort(collect(keys(ex.model.volumes)))==[1,2]
    # Gmsh 4.15.2 retains the x=0 wall, including its orientation,
    # and numbers five new faces after the surviving maximum.
    m=ex.model
    @test m.surface_loops[only(m.volumes[1])]==[-1,2,-3,4,-5,6]
    sh=m.surface_loops[only(m.volumes[2])]
    @test -1 in sh
    @test sort(abs.(sh))==[1,7,8,9,10,11]
    @test (length(m.points),length(m.curves),length(m.surfaces))==(12,20,11)
    # Both retained end walls share their edges with the new side faces.
    ex=_execute_geo_source("""
        SetFactory("OpenCASCADE");
        Box(1) = {0,0,0, 1,1,1};
        Box(2) = {0.5,0,0, 1,1,1};
        BooleanUnion{ Volume{1}; }{ Volume{2}; }
        """)
    @test isempty(ex.errors)
    m=ex.model
    @test sort(collect(keys(m.volumes)))==[1,2,3]
    sh=m.surface_loops[only(m.volumes[3])]
    @test -1 in sh && 8 in sh
    @test sort(abs.(sh))==[1,8,13,14,15,16]
    @test (length(m.points),length(m.curves),length(m.surfaces))==(16,28,16)
    for sf in sh
        wire=m.loops[only(m.surfaces[abs(sf)])]
        edges=[c>0 ? m.curves[c] : reverse(m.curves[-c]) for c in wire]
        @test all(last(edges[i])==first(edges[mod1(i+1,length(edges))])
                  for i in eachindex(edges))
    end
    # disjoint difference honours the same flags
    ex=_execute_geo_source("""
        SetFactory("OpenCASCADE");
        Box(1) = {0,0,0, 1,1,1};
        Box(2) = {5,0,0, 1,1,1};
        BooleanDifference{ Volume{1}; Delete 0; }{ Volume{2}; Delete 1; }
        """)
    @test isempty(ex.errors)
    @test sort(collect(keys(ex.model.volumes)))==[1]
end

@testset "operand member forms" begin
    # `Line` is the upstream `tCurve` lexer alias — it resolves to a
    # dim-1 operand, which the bounded kernel then rejects atomically
    ex=_execute_geo_source("""
        SetFactory("OpenCASCADE");
        Box(1) = {0,0,0, 1,1,1};
        Point(13) = {0,0,0}; Point(14) = {1,0,0};
        Curve(13) = {13,14};
        BooleanUnion{ Line{13}; }{ Line{13}; }
        Point(30) = {2,0,0};
        """)
    @test any(err->occursin("dimension 1 are not yet supported",err),
              ex.errors)
    @test "Could not apply boolean operator" in ex.errors
    @test haskey(ex.model.points,30)
    # `GeoEntity{d}{tags}` clauses — dim-2 GeoEntity tool
    ex=_execute_geo_source(_BOX_WALL * """
        BooleanFragments{ Volume{1}; Delete; }{ GeoEntity{2}{7}; Delete; }
        """)
    @test isempty(ex.errors)
    @test sort(collect(keys(ex.model.volumes)))==[1,2]
    # `:` wildcard and `Physical` selectors resolve to operand entities —
    # the physical group member unions with the explicit tool volume
    ex=_execute_geo_source("""
        SetFactory("OpenCASCADE");
        Box(1) = {0,0,0, 1,1,1};
        Box(2) = {0.5,0,0, 1,1,1};
        Physical Volume(5) = {1};
        BooleanUnion{ Physical Volume{5}; Delete; }{ Volume{2}; Delete; }
        """)
    @test isempty(ex.errors)
    @test only(keys(ex.model.volumes))==1
    # With both operands deleted, numbering restarts at one.
    @test sort(abs.(ex.model.surface_loops[only(ex.model.volumes[1])]))==1:6
    ex=_execute_geo_source("""
        SetFactory("OpenCASCADE");
        Box(1) = {0,0,0, 1,1,1};
        Box(2) = {0.5,0,0, 1,1,1};
        BooleanUnion{ Volume{:}; Delete; }{ }
        """)
    @test isempty(ex.errors)
    @test length(ex.model.volumes)==1
    # an inline `Kind(tag) = ...` definition is a `Shape` member — its
    # side effect lands and the entity joins the operand list
    ex=_execute_geo_source("""
        SetFactory("OpenCASCADE");
        Box(1) = {0,0,0, 1,1,1};
        BooleanUnion{ Volume{1}; Point(9) = {9,9,9}; }{ }
        """)
    @test haskey(ex.model.points,9)
    @test any(err->occursin("dimension 0 are not yet supported",err),
              ex.errors)
    @test "Could not apply boolean operator" in ex.errors
end

@testset "operand-group grammar tail" begin
    # a `Delete` clause anywhere but the tail cannot be the BooleanOption
    ex=_execute_geo_source("""
        SetFactory("OpenCASCADE");
        Box(1) = {0,0,0, 1,1,1};
        BooleanUnion{ Volume{1}; Delete; Volume{1}; }{ Volume{1}; }
        Point(30) = {3,0,0};
        """)
    @test any(err->occursin("must close its",err),ex.errors)
    @test haskey(ex.model.points,30)
    # `Delete{..}` is the entity-delete action — not a BooleanOption
    ex=_execute_geo_source("""
        SetFactory("OpenCASCADE");
        Box(1) = {0,0,0, 1,1,1};
        BooleanUnion{ Volume{1}; }{ Volume{1}; Delete{1}; }
        """)
    @test any(err->occursin("malformed operand clause",err),ex.errors)
    # `;;`/leading `;` and a missing member `tEND` are syntax errors
    ex=_execute_geo_source("""
        SetFactory("OpenCASCADE");
        Box(1) = {0,0,0, 1,1,1};
        BooleanUnion{ Volume{1};; }{ Volume{1}; }
        """)
    @test "syntax error (;)" in ex.errors
    ex=_execute_geo_source("""
        SetFactory("OpenCASCADE");
        Box(1) = {0,0,0, 1,1,1};
        BooleanUnion{ Volume{1} }{ Volume{1}; }
        """)
    @test "syntax error (})" in ex.errors
    ex=_execute_geo_source("""
        SetFactory("OpenCASCADE");
        Box(1) = {0,0,0, 1,1,1};
        BooleanUnion{ Volume{1}; Delete }{ Volume{1}; }
        """)
    @test "syntax error (})" in ex.errors
    # a `Name{..}` transform/action is not a `ListOfShapes` member
    ex=_execute_geo_source("""
        SetFactory("OpenCASCADE");
        Box(1) = {0,0,0, 1,1,1};
        BooleanUnion{ Duplicata{ Volume{1}; }; }{ Volume{1}; }
        """)
    @test any(err->occursin("not a Boolean operand member",err),ex.errors)
end

@testset "operand application diagnostics" begin
    # tags that resolve to no live entity report the OCC lookup pair
    ex=_execute_geo_source("""
        SetFactory("OpenCASCADE");
        Box(1) = {0,0,0, 1,1,1};
        BooleanFragments{ Volume{1}; }{ Surface{9}; }
        Point(30) = {3,0,0};
        """)
    @test "Unknown OpenCASCADE entity of dimension 2 with tag 9" in
          ex.errors
    @test "Could not apply boolean operator" in ex.errors
    @test haskey(ex.model.points,30)
    # an empty object group is upstream's early `return true` no-op
    ex=_execute_geo_source("""
        SetFactory("OpenCASCADE");
        Box(1) = {0,0,0, 1,1,1};
        BooleanFragments{ }{ Volume{1}; }
        """)
    @test isempty(ex.errors)
    @test sort(collect(keys(ex.model.volumes)))==[1]
    # a lone operand maps to itself (A ∪ ∅, A \ ∅, fragments of one arg)
    ex=_execute_geo_source("""
        SetFactory("OpenCASCADE");
        Box(1) = {0,0,0, 1,1,1};
        BooleanUnion{ Volume{1}; }{ }
        """)
    @test isempty(ex.errors)
    @test sort(collect(keys(ex.model.volumes)))==[1]
end

@testset "built-in factory gating" begin
    # the bare `Boolean` term reports the OCC-kernel diagnostic…
    ex=_execute_geo_source("""
        Point(1)={0,0,0};
        BooleanUnion{Volume{1};}{Volume{1};};
        Point(2)={1,0,0};
        """)
    @test "Boolean operators only available with OpenCASCADE " *
          "geometry kernel" in ex.errors
    @test haskey(ex.model.points,2)
    # …while the tagged `BooleanShape` statement silently no-ops upstream
    ex=_execute_geo_source("""
        Point(1)={0,0,0};
        BooleanUnion(3) = {Volume{1};}{Volume{1};};
        Point(2)={1,0,0};
        """)
    @test isempty(ex.errors)
    @test isempty(ex.model.volumes)
    # operand `ListOfShapes` side effects still land before the gate —
    # the inline `Shape` definition executes either way upstream
    ex=_execute_geo_source("""
        BooleanUnion{ Point(7)={1,0,0}; }{ };
        """)
    @test haskey(ex.model.points,7)
    @test "Boolean operators only available with OpenCASCADE " *
          "geometry kernel" in ex.errors
end
