# `.geo` executor diagnostic/operand-resolution edge cases:
#
# * A degenerate `BooleanFragments` operand (a volume fragmented by its own
#   face) makes the bounded OCC engine raise `KeyError`. Upstream
#   `OCC_Internals::booleanOperator` turns every kernel failure into
#   `Msg::Error` + `false`, and the grammar reports the recoverable
#   `Could not apply boolean operator` — the exception must never escape
#   `execute_geo`, both messages must land in `errors`, and parsing must
#   continue. The engine-side root cause lives in ModelBoolean and is
#   tracked separately; this pins the executor's recoverability contract.
#
# * `Physical Kind(t) = {..}` members resolve against the synchronized
#   model. Upstream runs `OCC_Internals::synchronize` before the GEO
#   internals sync at every physical-resolution point, so a lazily bound
#   OCC kernel entity (an API-built model merged into `.geo`, before any
#   `.geo` OCC op materializes it) counts as an existing member — not a
#   warn-skipped unknown.
#
# * `Physical Kind(t) op {..}` inside a `BooleanX{..}{..}` operand group —
#   upstream's `tPhysical GeoEntity '(' PhysicalId ')' NumericAffectation
#   ListOfDouble tEND` Shape production: the declaration runs as a member
#   side effect and contributes no operand entities. It must not abort the
#   operand list with `syntax error (`.

using Test
using Tessella

function _execute_geo_source(source::AbstractString;_initial_model=nothing)
    dir=mktempdir()
    path=joinpath(dir,"script.geo")
    write(path,source)
    return execute_geo(path;_initial_model=_initial_model)
end

@testset "a box fragmented with its own face stays as it is" begin
    ex=_execute_geo_source("""
        SetFactory("OpenCASCADE");
        Box(1) = {0,0,0, 1,1,1};
        BooleanFragments(7) = { Volume{1}; Delete; }{ Surface{2}; Delete; };
        Point(99) = {9,9,9};
        """)
    # as in Gmsh 4.15.2, without a message
    @test isempty(ex.errors) && isempty(ex.warnings)
    @test (length(ex.model.surfaces),length(ex.model.volumes))==(6,1)
    @test haskey(ex.model.points,99)
end

@testset "physical declaration resolves OCC-bound members" begin
    # An OCC-built model merged into `.geo` carries lazily bound kernel
    # entities that no native record has materialized yet — upstream
    # materializes them at the sync that precedes physical resolution.
    m=Tessella.Model.GeoModel()
    Tessella.Model._model_occ_add_box!(m,0,0,0,1,1,1;tag=1)
    Tessella.Model._model_occ_add_box!(m,5,0,0,1,1,1;tag=2)
    @test haskey(m.occ_kernel.bindings,(3,1))
    @test haskey(m.occ_kernel.bindings,(3,2))
    @test isempty(m.volumes)
    ex=_execute_geo_source("""
        SetFactory("OpenCASCADE");
        Physical Volume(5) = {1,2};
        Physical Volume(9) = {77};
        """;_initial_model=m)
    @test ex.model.physical[(3,5)]==[1,2]
    # The bindings materialized through the sync — genuine entities, no
    # warn-skip; a truly unknown member still reports upstream's warning.
    @test haskey(ex.model.volumes,1) && haskey(ex.model.volumes,2)
    @test ex.warnings==["Skipping unknown volume 77 in physical volume 9"]
    @test isempty(ex.errors)
end

@testset "nested physical declaration inside a boolean operand group" begin
    # The declaration member runs as a side effect and contributes no
    # operand entities; with no `Delete` option the tool volume survives
    # so the declared group resolves at the sync — upstream emits no
    # diagnostic at all here.
    ex=_execute_geo_source("""
        SetFactory("OpenCASCADE");
        Box(1) = {0,0,0, 1,1,1};
        Box(2) = {0.5,0,0, 1,1,1};
        BooleanUnion(9) = { Volume{1}; }{ Physical Volume(5)={2}; Volume{2}; };
        Point(97) = {7,7,7};
        """)
    @test isempty(ex.errors)
    @test isempty(ex.warnings)
    @test ex.model.physical[(3,5)]==[2]
    @test haskey(ex.model.volumes,9)
    @test haskey(ex.model.points,97)
    # With `Delete` the operand list consumes tool volume 2 before the
    # physical view resolves — upstream reports the member skip the same
    # way (`Skipping unknown volume 2 in physical volume 5`).
    ex=_execute_geo_source("""
        SetFactory("OpenCASCADE");
        Box(1) = {0,0,0, 1,1,1};
        Box(2) = {0.5,0,0, 1,1,1};
        BooleanUnion(9) = { Volume{1}; Delete; }{ Physical Volume(5)={2}; Volume{2}; Delete; };
        Point(98) = {8,8,8};
        """)
    @test isempty(ex.errors)
    @test ex.warnings==["Skipping unknown volume 2 in physical volume 5"]
    @test haskey(ex.model.volumes,9)
    @test haskey(ex.model.points,98)
end

# OpenCASCADE makes a wire of a `Curve Loop` at once: it must close, and Points at the
# same place close it.
@testset "Curve Loop under OpenCASCADE" begin
    lines="SetFactory(\"OpenCASCADE\");Point(1)={0,0,0};Point(2)={1,0,0};Point(3)={1,1,0};Point(4)={0,1,0};Point(5)={0,0,0};" *
        "Line(1)={1,2};Line(2)={2,3};Line(3)={3,4};Line(4)={4,5};"
    for (curves,message) in (("1,7","Unknown OpenCASCADE curve with tag 7"),("1,2","Curve loop is not closed"),
                             ("1,3","Could not create wire"),("","Could not create wire"))
        ex=_execute_geo_source(lines*"Curve Loop(1)={$curves};Point(9)={9,9,9};")
        @test ex.errors==[message,"Could not add curve loop"]
        @test isempty(ex.model.loops) && haskey(ex.model.points,9)
    end
    ex=_execute_geo_source(lines*"Curve Loop(1)={1,2,3,4};Plane Surface(1)={1};b()=Boundary{Surface{1};};")
    @test isempty(ex.errors)
    @test ex.lists["b"]==[1,2,3,5]
end

@testset "Physical GeoEntity{dim} declarations" begin
    # Upstream's `GeoEntity` nonterminal admits the `tGeoEntity '{' FExpr '}'`
    # dim form beside the kind words, so `Physical GeoEntity{d}(t) = {..}`
    # parses both top-level and nested inside a boolean operand group. The
    # nested member still runs as a side-effect declaration and contributes
    # no operand entities.
    ex=_execute_geo_source("""
        SetFactory("OpenCASCADE");
        Box(1) = {0,0,0, 1,1,1};
        BooleanFragments{ Volume{1}; Delete; }
            { Physical GeoEntity{3}(77)={1}; Delete; }
        """)
    @test isempty(ex.errors)
    @test ex.warnings==["Boolean fragments skipped - too few arguments"]
    @test ex.model.physical[(3,77)]==[1]

    # Top-level create, compound modify, named form, and expression dims all
    # resolve through the same declaration path as the kind words.
    ex=_execute_geo_source("""
        Point(1) = {0,0,0};
        Point(2) = {1,0,0};
        Physical GeoEntity{0}(3) = {1};
        Physical GeoEntity{0}(3) += {2};
        Physical GeoEntity{0*3+0}(5) = {1};
        Physical GeoEntity{2}("wall", 6) = {9};
        """)
    @test isempty(ex.errors)
    @test ex.model.physical[(0,3)]==[1,2]
    @test ex.model.physical[(0,5)]==[1]
    # Unknown members warn-skip exactly like the kind-word form.
    @test ex.warnings==["Skipping unknown surface 9 in physical surface 6"]
    @test ex.model.physical_names[(2,6)]=="wall"

    # Dynamic dimensions produce a recoverable parser diagnostic. The
    # rejected group must not stop subsequent valid statements.
    bad=_execute_geo_source("""
        Point(1) = {0,0,0};
        Physical GeoEntity{4}(5) = {1};
        Physical Point(6) = {1};
        """)
    @test bad.errors==["Physical GeoEntity{4}: GeoEntity dim out of range [0,3]"]
    @test bad.model.physical==Dict((0,6)=>[1])
end
