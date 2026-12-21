module GeoPeriodicTest

using Test
using Tessella
using Tessella.MeshTypes: mesh_crc, validate, nnodes, ntris

function _periodic_geo_square(periodic_statement::AbstractString;
                              mesh_size=0.5)
    return """
        Point(1) = {0, 0, 0, $mesh_size};
        Point(2) = {1, 0, 0, $mesh_size};
        Point(3) = {1, 1, 0, $mesh_size};
        Point(4) = {0, 1, 0, $mesh_size};
        Line(1) = {1, 2};
        Line(2) = {2, 3};
        Line(3) = {3, 4};
        Line(4) = {4, 1};
        Curve Loop(1) = {1, 2, 3, 4};
        Plane Surface(1) = {1};
        $periodic_statement
        """
end

function _execute_geo_source(source::AbstractString;mesh_dim=0)
    return mktemp() do path,io
        write(io,source)
        close(io)
        execute_geo(path;mesh_dim=mesh_dim)
    end
end

function _geo_periodic_affine_point(affine,coordinates)
    x,y,z=coordinates
    return (
        affine[4]+muladd(affine[3],z,
                         muladd(affine[2],y,affine[1]*x)),
        affine[8]+muladd(affine[7],z,
                         muladd(affine[6],y,affine[5]*x)),
        affine[12]+muladd(affine[11],z,
                          muladd(affine[10],y,affine[9]*x)),
    )
end

function _periodic_geo_rotation()
    return """
        Point(1) = {2, 1, 0, 0.5};
        Point(2) = {3, 1, 0, 0.5};
        Point(3) = {1, 2, 0, 0.5};
        Point(4) = {1, 3, 0, 0.5};
        Line(1) = {1, 2};
        Line(2) = {2, 4};
        Line(3) = {3, 4};
        Line(4) = {3, 1};
        Curve Loop(1) = {1, 2, -3, 4};
        Plane Surface(1) = {1};
        axisZ = 2 * 0.5;
        centerX = Cos(0);
        centerY = Sqrt(1);
        quarterTurn = Pi / 2;
        Periodic Curve {3} = {1}
          Rotate {{Atan2(0, 1), Sin(0), axisZ},
                  {centerX, centerY, 0}, quarterTurn};
        """
end

function _periodic_geo_embedded_curves()
    return """
        Point(1) = {0, 0, 0, 0.5};
        Point(2) = {1, 0, 0, 0.5};
        Point(3) = {1, 1, 0, 0.5};
        Point(4) = {0, 1, 0, 0.5};
        Line(1) = {1, 2};
        Line(2) = {2, 3};
        Line(3) = {3, 4};
        Line(4) = {4, 1};
        Curve Loop(1) = {1, 2, 3, 4};
        Plane Surface(1) = {1};
        Point(5) = {0.25, 0.25, 0, 0.5};
        Point(6) = {0.75, 0.25, 0, 0.5};
        Point(7) = {0.25, 0.75, 0, 0.5};
        Point(8) = {0.75, 0.75, 0, 0.5};
        Point(9) = {0.5, 0.25, 0, 0.5};
        Line(5) = {5, 6};
        Line(6) = {7, 8};
        Point{9} In Surface{1};
        Line{5, 6} In Surface{1};
        Periodic Curve {6} = {5} Translate {0, 0.5, 0};
        """
end

function _periodic_geo_curve_graph(mode::Symbol;cycle::Bool=false)
    leaf_master=mode==:branch ? 30 : mode in (:chain,:expressions) ? 20 : throw(
        ArgumentError("unknown periodic graph mode $mode"))
    leaf_offset=mode==:branch ? 0.6 : 0.3
    cycle_statement=cycle ?
        "Periodic Curve {30} = {10} Translate {0, -0.6, 0};" : ""
    periodic_statements=if mode==:expressions
        """
        tagFraction = 9 / 10;
        slaveBegin = Sqrt(100) + tagFraction;
        slaveEnd = 4 * 5 + tagFraction;
        masterBegin = slaveEnd;
        masterEnd = 3 * 10 + tagFraction;
        curveStep = 20 / 2;
        verticalShift = 3 / 10;
        exactZero = Atan2(0, 1);
        Periodic Curve {slaveBegin:slaveEnd:curveStep} =
          {masterBegin:masterEnd:curveStep}
          Translate {exactZero, verticalShift, Sin(exactZero)};
        """
    else
        """
        Periodic Curve {20} = {30} Translate {0, 0.3, 0};
        Periodic Curve {10} = {$leaf_master} Translate {0, $leaf_offset, 0};
        """
    end
    return """
        Point(1) = {0, 0, 0, 0.4};
        Point(2) = {1, 0, 0, 0.4};
        Point(3) = {1, 1, 0, 0.4};
        Point(4) = {0, 1, 0, 0.4};
        Line(1) = {1, 2};
        Line(2) = {2, 3};
        Line(3) = {3, 4};
        Line(4) = {4, 1};
        Curve Loop(1) = {1, 2, 3, 4};
        Plane Surface(1) = {1};
        Point(101) = {0.2, 0.2, 0, 0.4};
        Point(102) = {0.8, 0.2, 0, 0.4};
        Point(103) = {0.2, 0.5, 0, 0.4};
        Point(104) = {0.8, 0.5, 0, 0.4};
        Point(105) = {0.2, 0.8, 0, 0.4};
        Point(106) = {0.8, 0.8, 0, 0.4};
        Point(107) = {0.425, 0.8, 0, 0.4};
        Line(30) = {101, 102};
        Line(20) = {103, 104};
        Line(10) = {106, 105};
        Point{107} In Surface{1};
        Line{30, 20, 10} In Surface{1};
        $periodic_statements
        $cycle_statement
        """
end

const _PERIODIC_SURFACE_VOLUME_GEO=normpath(joinpath(
    @__DIR__,"..","fixtures","periodic_surface_volume.geo"))

# Two unit squares stacked in z: surface 1 at z=0 with curves 1–4, surface 2
# at z=1 with curves 5–8 — the `Periodic Surface slave {curves} = master
# {curves}` edge-map fixture.
function _periodic_geo_two_squares(periodic_statement::AbstractString;
                                   mesh_size=0.5)
    return """
        Point(1) = {0, 0, 0, $mesh_size}; Point(2) = {1, 0, 0, $mesh_size};
        Point(3) = {1, 1, 0, $mesh_size}; Point(4) = {0, 1, 0, $mesh_size};
        Point(5) = {0, 0, 1, $mesh_size}; Point(6) = {1, 0, 1, $mesh_size};
        Point(7) = {1, 1, 1, $mesh_size}; Point(8) = {0, 1, 1, $mesh_size};
        Line(1) = {1, 2}; Line(2) = {2, 3}; Line(3) = {3, 4}; Line(4) = {4, 1};
        Line(5) = {5, 6}; Line(6) = {6, 7}; Line(7) = {7, 8}; Line(8) = {8, 5};
        Curve Loop(1) = {1, 2, 3, 4};
        Curve Loop(2) = {5, 6, 7, 8};
        Plane Surface(1) = {1};
        Plane Surface(2) = {2};
        $periodic_statement
        """
end

@testset "bounded .geo transform-free periodic curve execution" begin
    # `Periodic Curve {slave} = {master}` — upstream's orientation-only
    # relation: no affine is stored, signed tags carry the reversal and no
    # geometric endpoint check runs (`GEdge::setMeshMaster(source, ori)`).
    for (statement,reversed) in (
            ("Periodic Curve {2} = {4};",false),
            ("Periodic Curve {2} = {-4};",true),
            ("Periodic Curve {-2} = {4};",true),
            ("Periodic Curve {-2} = {-4};",false),
            ("Periodic Line {2} = {4};",false))
        built=_execute_geo_source(_periodic_geo_square(statement))
        constraint=only(model_periodic_constraints(built.model))
        @test constraint.dim==1
        @test (constraint.slave_entity,constraint.master_entity)==(2,4)
        @test constraint.affine===nothing
        @test constraint.reversed==reversed
    end

    # Orientation-only ignores geometry entirely — a longer slave curve is
    # accepted where an affine relation would drop on its endpoint check.
    mismatched=_execute_geo_source("""
        Point(1) = {0, 0, 0, 0.4};
        Point(2) = {1, 0, 0, 0.4};
        Point(3) = {3, 0, 1, 0.4};
        Point(4) = {0, 0, 1, 0.4};
        Line(1) = {1, 2};
        Line(2) = {4, 3};
        Periodic Curve {2} = {1};
        """)
    @test only(model_periodic_constraints(mismatched.model)).affine===nothing
    dropped=_execute_geo_source("""
        Point(1) = {0, 0, 0, 0.4};
        Point(2) = {1, 0, 0, 0.4};
        Point(3) = {3, 0, 1, 0.4};
        Point(4) = {0, 0, 1, 0.4};
        Line(1) = {1, 2};
        Line(2) = {4, 3};
        Periodic Curve {2} = {1} Translate {0, 0, 1};
        """)
    @test dropped.msg_error_count==0
    @test isempty(model_periodic_constraints(dropped.model))

    # Meshing: the slave inherits the master's parameter distribution and the
    # pairing is parameter-based — both transforms and orientation signs map
    # onto the same synchronized nodes.
    meshed=_execute_geo_source(
        _periodic_geo_square("Periodic Curve {2} = {4};");mesh_dim=2)
    @test validate(meshed.mesh).ok
    mapping=model_periodic_nodes(meshed.model,meshed.mesh,1,2)
    @test mapping.master_entity==4
    @test mapping.affine===nothing
    @test !isempty(mapping.slave_nodes)
    slave_coordinates=[Tuple(meshed.mesh.coords[:,node])
                       for node in mapping.slave_nodes]
    master_coordinates=[Tuple(meshed.mesh.coords[:,node])
                        for node in mapping.master_nodes]
    # Forward pairing: equal parameters — curve 2 ascends (2→3) while curve 4
    # descends (4→1), so t corresponds to opposite endpoints.
    for (slave,master) in zip(slave_coordinates,master_coordinates)
        @test slave[1]≈1.0 && master[1]≈0.0
        @test slave[2]+master[2]≈1.0 atol=1e-12
    end
    reversed=_execute_geo_source(
        _periodic_geo_square("Periodic Curve {2} = {-4};");mesh_dim=2)
    reversed_mapping=model_periodic_nodes(
        reversed.model,reversed.mesh,1,2)
    for (slave,master) in zip(
            (Tuple(reversed.mesh.coords[:,node])
             for node in reversed_mapping.slave_nodes),
            (Tuple(reversed.mesh.coords[:,node])
             for node in reversed_mapping.master_nodes))
        @test slave[2]≈master[2] atol=1e-12
    end

    # The zero-affine record round-trips through MSH4 exactly like Gmsh's own
    # transform-free output — vertex links carry no affine either.
    mixed=model_to_mixed(meshed.model,geo_entity_mesh(meshed,2,1),1)
    link_kinds=sort!([(link.dim,link.affine===nothing)
                      for link in mixed.periodic_links])
    @test link_kinds==[(0,true),(0,true),(1,true)]
    path=tempname()*".msh"
    Tessella.Elements.write_mixed_msh(path,mixed)
    back=Tessella.Elements.read_mixed_msh(path)
    @test sort!([(link.dim,link.affine===nothing,length(link.slave_nodes))
                 for link in back.periodic_links])==
          sort!([(link.dim,link.affine===nothing,length(link.slave_nodes))
                 for link in mixed.periodic_links])
    rm(path;force=true)
end

@testset "bounded .geo periodic surface edge-mapping execution" begin
    # `Periodic Surface j {slave curves} = k {master curves}` derives the
    # transform from the mapped boundary vertices (a translation or a
    # rotation about the mean-plane intersection) and then takes the
    # ordinary affine surface path.
    translated=_execute_geo_source(_periodic_geo_two_squares(
        "Periodic Surface 2 {5, 6, 7, 8} = 1 {1, 2, 3, 4};"))
    constraint=only(model_periodic_constraints(translated.model))
    @test constraint.dim==2
    @test (constraint.slave_entity,constraint.master_entity)==(2,1)
    @test constraint.affine==
          (1.0,0.0,0.0,0.0,
           0.0,1.0,0.0,0.0,
           0.0,0.0,1.0,1.0,
           0.0,0.0,0.0,1.0)

    # Signed curve entries flip the endpoint correspondence but still derive
    # the same translation.
    flipped=_execute_geo_source(_periodic_geo_two_squares(
        "Periodic Surface 2 {5, 6, 7, -8} = 1 {1, 2, 3, -4};"))
    @test only(model_periodic_constraints(flipped.model)).affine==
          constraint.affine

    # A rotation: the slave square is the master square turned 90° about the
    # x axis — the mean planes meet on that axis.
    rotated=_execute_geo_source("""
        Point(1) = {0, 0, 0, 0.5}; Point(2) = {1, 0, 0, 0.5};
        Point(3) = {1, 1, 0, 0.5}; Point(4) = {0, 1, 0, 0.5};
        Point(5) = {0, 0, 0, 0.5}; Point(6) = {1, 0, 0, 0.5};
        Point(7) = {1, 0, 1, 0.5}; Point(8) = {0, 0, 1, 0.5};
        Line(1) = {1, 2}; Line(2) = {2, 3}; Line(3) = {3, 4}; Line(4) = {4, 1};
        Line(5) = {5, 6}; Line(6) = {6, 7}; Line(7) = {7, 8}; Line(8) = {8, 5};
        Curve Loop(1) = {1, 2, 3, 4};
        Curve Loop(2) = {5, 6, 7, 8};
        Plane Surface(1) = {1};
        Plane Surface(2) = {2};
        Periodic Surface 2 {5, 6, 7, 8} = 1 {1, 2, 3, 4};
        """)
    affine=only(model_periodic_constraints(rotated.model)).affine
    @test affine!==nothing
    # The derived map must send every master vertex onto its slave image.
    model=rotated.model
    for (master_point,slave_point) in ((1,5),(2,6),(3,7),(4,8))
        expected=model.points[slave_point]
        @test all(isapprox.(collect(_geo_periodic_affine_point(
                affine,model.points[master_point]).-expected),0.0;atol=1e-12))
    end

    # A count mismatch is a `yymsg(0)` diagnostic — recorded on the run like
    # upstream's nonzero exit.
    mismatch=_execute_geo_source(_periodic_geo_two_squares(
        "Periodic Surface 2 {5, 6, 7, 8} = 1 {1, 2, 3};"))
    @test occursin("Wrong number of surface curves in periodicity " *
                   "constraint",join(mismatch.errors,"\n"))
    # `Msg::Error` diagnostics mark the run failed (msg_error_count) but the
    # parse completes and returns a model without the relation — upstream's
    # nonfatal `addPeriodicFace` contract. A matched-count declaration that
    # still leaves a boundary curve unmapped fails the same way.
    for (statement,needle) in (
            ("Periodic Surface 2 {5, 6, 7} = 1 {1, 2, 3};",
             "Could not find curve counterpart 8 in slave surface 1"),
            ("Periodic Surface 2 {5, 6, 7, 9} = 1 {1, 2, 3, 4};",
             "Could not find curve counterpart 8 in slave surface 1"),
            ("Periodic Surface 9 {5, 6, 7, 8} = 1 {1, 2, 3, 4};",
             "Could not find surface 9 or 1 for periodic copy"),
            ("Periodic Surface 2 {5, 6, 7, 8} = 9 {1, 2, 3, 4};",
             "Could not find surface 2 or 9 for periodic copy"))
        built=_execute_geo_source(_periodic_geo_two_squares(statement))
        @test built.msg_error_count>0
        @test isempty(model_periodic_constraints(built.model))
    end
    # A master counterpart that is not a curve dereferences the missing
    # edge outright upstream (Gmsh 4.15.2 segfaults on this input) — the
    # executor reports the failure as a diagnostic instead of crashing.
    bad_master=_execute_geo_source(_periodic_geo_two_squares(
        "Periodic Surface 2 {5, 6, 7, 8} = 1 {1, 2, 3, 9};"))
    @test !isempty(bad_master.errors)

    # `Periodic Surface 2 = 1` is a parse-level `syntax error (=)` upstream.
    bare=_execute_geo_source(_periodic_geo_two_squares(
        "Periodic Surface 2 = 1;"))
    @test occursin("syntax error (=)",join(bare.errors,"\n"))
end

@testset "bounded .geo periodic affine arity" begin
    affine12="{1,0,0,0, 0,1,0,0, 0,0,1,1}"
    affine16="{1,0,0,0, 0,1,0,0, 0,0,1,1, 0,0,0,1}"
    curve_geo="""
        Point(1) = {0,0,0,0.2}; Point(2) = {1,0,0,0.2};
        Point(3) = {0,0,1,0.2}; Point(4) = {1,0,1,0.2};
        Line(1) = {1,2}; Line(2) = {3,4};
        """
    # `Affine{16}` on matching endpoints stores the affine relation.
    stored=_execute_geo_source(
        curve_geo*"Periodic Curve {2} = {1} Affine $affine16;")
    @test only(model_periodic_constraints(stored.model)).affine!==nothing
    # `Affine{}` records the orientation-only relation, like an empty
    # `PeriodicTransform`.
    empty_list=_execute_geo_source(
        curve_geo*"Periodic Curve {2} = {1} Affine {};")
    @test only(model_periodic_constraints(empty_list.model)).affine===nothing
    # Curves with 12–15 or >16 entries: the endpoint check runs on the first
    # twelve entries; matching geometry then reports `GEntity::setMeshMaster`'s
    # exact-16 `Msg::Error` for the edge and each endpoint vertex — the
    # relation drops, the parse still completes.
    for statement in (
            "Periodic Curve {2} = {1} Affine $affine12;",
            "Periodic Curve {2} = {1} Affine " *
                "{1,0,0,0,0,1,0,0,0,0,1,1,0,0,0,1,9};")
        built=_execute_geo_source(curve_geo*statement)
        @test built.msg_error_count==3
        @test isempty(model_periodic_constraints(built.model))
    end
    # `Affine` with 1–11 entries is a `yymsg(0)` arity error — recorded on
    # the run (upstream still runs the orientation path behind it).
    thrown=_execute_geo_source(
        curve_geo*"Periodic Curve {2} = {1} Affine {1,0,0,0};")
    @test occursin("Affine transformation requires at least 12 entries " *
                   "(4 provided)",join(thrown.errors,"\n"))
    # A bare `Affine` keyword is a `syntax error (;)` upstream.
    thrown=_execute_geo_source(
        curve_geo*"Periodic Curve {2} = {1} Affine;")
    @test occursin("syntax error (;)",join(thrown.errors,"\n"))
    # Mismatched curve geometry is a silent `Msg::Info` drop upstream: the
    # parse succeeds, no relation records, nothing is marked failed.
    dropped=_execute_geo_source("""
        Point(1) = {0,0,0,0.2}; Point(2) = {1,0,0,0.2};
        Point(3) = {0,0,1,0.2}; Point(4) = {5,0,1,0.2};
        Line(1) = {1,2}; Line(2) = {3,4};
        Periodic Curve {2} = {1} Translate {0,0,1};
        """)
    @test dropped.msg_error_count==0
    @test isempty(model_periodic_constraints(dropped.model))
    # The strict public API still rejects the same geometry — `set_periodic!`
    # is a validator, the `.geo` path mirrors upstream's tolerant drop.
    strict_model=_execute_geo_source("""
        Point(1) = {0,0,0,0.2}; Point(2) = {1,0,0,0.2};
        Point(3) = {0,0,1,0.2}; Point(4) = {5,0,1,0.2};
        Line(1) = {1,2}; Line(2) = {3,4};
        """).model
    @test_throws ArgumentError set_periodic!(
        strict_model,1,[2],[1],
        (1.0,0.0,0.0,0.0, 0.0,1.0,0.0,0.0, 0.0,0.0,1.0,1.0, 0.0,0.0,0.0,1.0))
    # Surfaces need at least 12 entries and zero-pad to 16 — only the first
    # twelve are ever applied (`SPoint3::transform` reads a 3×4 map).
    for statement in (
            "Periodic Surface {2} = {1} Affine $affine12;",
            "Periodic Surface {2} = {1} Affine $affine16;",
            "Periodic Surface {2} = {1} Affine " *
                "{1,0,0,0,0,1,0,0,0,0,1,1,0,0,0,1,5,5,5,5};")
        built=_execute_geo_source(_periodic_geo_two_squares(statement))
        @test built.msg_error_count==0
        @test only(model_periodic_constraints(built.model)).affine!==nothing
    end
    # The parser's `transfo(16, 0)` copy stores the fourth row verbatim — a
    # 12-entry surface `Affine` keeps `(0, 0, 0, 0)`, matching the bytes
    # upstream writes to `$Periodic`.
    padded=_execute_geo_source(_periodic_geo_two_squares(
        "Periodic Surface {2} = {1} Affine $affine12;"))
    @test only(model_periodic_constraints(padded.model)).affine[13:16]==
          (0.0,0.0,0.0,0.0)
    for (statement,needle) in (
            ("Periodic Surface {2} = {1} Affine {1,0,0,0};","(4 provided)"),
            ("Periodic Surface {2} = {1};","(0 provided)"))
        thrown=_execute_geo_source(_periodic_geo_two_squares(statement))
        @test occursin("Affine transformation requires at least 12 entries " *
                       needle,join(thrown.errors,"\n"))
    end
end

@testset "bounded .geo periodic planar-surface execution" begin
    built=execute_geo(_PERIODIC_SURFACE_VOLUME_GEO)
    @test built.mesh===nothing
    @test [(constraint.dim,Int(constraint.slave_entity),
            Int(constraint.master_entity))
           for constraint in model_periodic_constraints(built.model)]==
          [(2,4,6),(2,5,3)]

    meshed=execute_geo(_PERIODIC_SURFACE_VOLUME_GEO;mesh_dim=3)
    @test meshed.mesh!==nothing
    @test validate(meshed.mesh).ok
    @test mesh_crc(meshed.mesh).sha==
          "b4e96a0132a70a9e5a040e9af064393f4f63793c5578b709753c7cad0da4f5de"
    # Surface 4 includes the embedded probe; Gmsh 4.15.2 also gives this
    # slave 21 nodes (4 corners + 8 curve nodes + 8 interior + the probe).
    # Surface 5 has no probe: `gmsh.model.mesh.getPeriodicNodes(2,5)`
    # returns 20 pairs on this fixture (same for the Rotate variant below).
    @test length(model_periodic_nodes(
        meshed.model,meshed.mesh,2,4).slave_nodes)==21
    @test length(model_periodic_nodes(
        meshed.model,meshed.mesh,2,5).slave_nodes)==20

    source=read(_PERIODIC_SURFACE_VOLUME_GEO,String)
    rotated=_execute_geo_source(replace(
        source,
        "Periodic Surface {4} = {6} Translate {1, 0, 0};"=>
        "Periodic Surface {4} = {6} " *
        "Rotate {{0, 0, 1}, {0.5, 0.5, 0}, Pi};");mesh_dim=3)
    @test validate(rotated.mesh).ok
    # Rotate-by-Pi rounding reaches the CDT predicates, so connectivity is
    # not rotation-invariant — upstream's rotated connectivity differs too.
    @test mesh_crc(rotated.mesh).sha==
          "9de4b67fe20eafaf3a7e8be4d770fac06613f3fc749962853b201b71f0240265"
    rotated_mapping=model_periodic_nodes(
        rotated.model,rotated.mesh,2,4)
    @test length(rotated_mapping.slave_nodes)==21
    for (slave,master) in zip(rotated_mapping.slave_nodes,
                              rotated_mapping.master_nodes)
        actual=Tuple(rotated.mesh.coords[:,slave])
        expected=_geo_periodic_affine_point(
            rotated_mapping.affine,Tuple(rotated.mesh.coords[:,master]))
        @test hypot((actual.-expected)...)<=1e-15
    end

    affine_source=replace(
        source,
        "Periodic Surface {4} = {6} Translate {1, 0, 0};"=>
        "Periodic Surface {4} = {6} Affine " *
        "{1,0,0,1, 0,1,0,0, 0,0,1,0};")
    affine_built=_execute_geo_source(affine_source)
    # The applied 3×4 map is identical — but upstream pads a 12-entry
    # `Affine` to row4 `(0,0,0,0)` while `Translate` derives `(0,0,0,1)`, so
    # the stored records legitimately differ in the fourth row.
    affine_constraint=first(model_periodic_constraints(affine_built.model))
    translate_constraint=first(model_periodic_constraints(meshed.model))
    @test affine_constraint.affine[1:12]==translate_constraint.affine[1:12]
    @test affine_constraint.affine[13:16]==(0.0,0.0,0.0,0.0)

    # `Periodic Volume`/`Periodic Point` are parse-level syntax errors
    # upstream — recoverable diagnostics, not rejections.
    vol_bad=_execute_geo_source(replace(
        source,"Periodic Surface {4}"=>"Periodic Volume {4}"))
    @test any(err->occursin("syntax error (Volume)",err),vol_bad.errors)
    pt_bad=_execute_geo_source(replace(
        source,"Periodic Surface {4}"=>"Periodic Point {4}"))
    @test any(err->occursin("syntax error (Point)",err),pt_bad.errors)
end

@testset "bounded .geo periodic straight-curve execution" begin
    translated=_execute_geo_source(
        _periodic_geo_square(
            "Periodic Line {2} = {4} Translate {1, 0, 0};");
        mesh_dim=2)
    @test translated.mesh!==nothing
    @test validate(translated.mesh).ok
    @test mesh_crc(translated.mesh).sha==
          "24267272c06e456695f3f7e19bcf9441e7b4c2701803d5da620a6db44961d6c0"
    translation_constraint=only(
        model_periodic_constraints(translated.model))
    @test translation_constraint.affine==
          (1.0,0.0,0.0,1.0,
           0.0,1.0,0.0,0.0,
           0.0,0.0,1.0,0.0,
           0.0,0.0,0.0,1.0)
    translation_mapping=model_periodic_nodes(
        translated.model,translated.mesh,1,2)
    # Upstream meshes this curve with one interior node (2 segments) — the
    # link carries the two endpoints plus that node.
    @test length(translation_mapping.slave_nodes)==3
    for (slave,master) in zip(translation_mapping.slave_nodes,
                              translation_mapping.master_nodes)
        @test Tuple(translated.mesh.coords[:,slave])==
              (translated.mesh.coords[1,master]+1,
               translated.mesh.coords[2,master],
               translated.mesh.coords[3,master])
    end

    affine=_execute_geo_source(_periodic_geo_square("""
        PeriodicAffineOne = Cos(0);
        affineZero = Atan2(0, 1);
        affineDx = Sqrt(4) / 2;
        Periodic Curve {2} = {4} Affine
          {PeriodicAffineOne,affineZero,affineZero,affineDx,
           affineZero,PeriodicAffineOne,affineZero,affineZero,
           affineZero,affineZero,PeriodicAffineOne,affineZero,
           affineZero,affineZero,affineZero,PeriodicAffineOne};
        """))
    @test only(model_periodic_constraints(affine.model)).affine==
          translation_constraint.affine

    rotated=_execute_geo_source(_periodic_geo_rotation();mesh_dim=2)
    @test validate(rotated.mesh).ok
    @test mesh_crc(rotated.mesh).sha==
          "ab5a66e328275954f83c15615db01314564db443d3468bb71d703ec76f9738f2"
    rotation_constraint=only(model_periodic_constraints(rotated.model))
    @test !rotation_constraint.reversed
    @test rotation_constraint.affine[2]≈-1.0 atol=1e-15
    @test rotation_constraint.affine[4]≈2.0 atol=1e-15
    @test rotation_constraint.affine[5]≈1.0 atol=1e-15
    rotation_mapping=model_periodic_nodes(rotated.model,rotated.mesh,1,3)
    @test length(rotation_mapping.slave_nodes)==3
    for (index,(slave,master)) in enumerate(zip(
            rotation_mapping.slave_nodes,rotation_mapping.master_nodes))
        actual=Tuple(rotated.mesh.coords[:,slave])
        expected=_geo_periodic_affine_point(
            rotation_constraint.affine,Tuple(rotated.mesh.coords[:,master]))
        # Interior nodes are affine(master) bitwise; endpoints keep the
        # slave vertex's own coordinates, so they agree to the transform's
        # rounding precision only (upstream keeps slave GVertex positions).
        if index==1 || index==length(rotation_mapping.slave_nodes)
            @test hypot((actual.-expected)...)<=1e-15
        else
            @test actual==expected
        end
    end

    embedded=_execute_geo_source(
        _periodic_geo_embedded_curves();mesh_dim=2)
    @test validate(embedded.mesh).ok
    @test mesh_crc(embedded.mesh).sha==
          "9ff058a9fcfbd4c92a6db823a2e3ed9a25fa7998526162d4f52407ed5acfb9ca"
    embedded_mapping=model_periodic_nodes(
        embedded.model,embedded.mesh,1,6)
    @test embedded_mapping.master_entity==5
    @test length(embedded_mapping.slave_nodes)==3
    for (slave,master) in zip(embedded_mapping.slave_nodes,
                              embedded_mapping.master_nodes)
        @test Tuple(embedded.mesh.coords[:,slave])==
              (embedded.mesh.coords[1,master],
               embedded.mesh.coords[2,master]+0.5,
               embedded.mesh.coords[3,master])
    end

    fractional=_execute_geo_source(_periodic_geo_square(
        "Periodic Curve {29 / 10} = {41 / 10} " *
        "Translate {Cos(0), Sin(0), Atan2(0, 1)};");mesh_dim=2)
    fractional_constraint=only(model_periodic_constraints(fractional.model))
    @test (fractional_constraint.slave_entity,
           fractional_constraint.master_entity)==(2,4)
    @test mesh_crc(fractional.mesh).sha==
          "24267272c06e456695f3f7e19bcf9441e7b4c2701803d5da620a6db44961d6c0"

    for (mode,masters,offsets) in (
            (:branch,Dict(10=>30,20=>30),Dict(10=>0.6,20=>0.3)),
            (:chain,Dict(10=>20,20=>30),Dict(10=>0.3,20=>0.3)),
            (:expressions,Dict(10=>20,20=>30),Dict(10=>0.3,20=>0.3)))
        graph=_execute_geo_source(
            _periodic_geo_curve_graph(mode);mesh_dim=2)
        @test validate(graph.mesh).ok
        # `:branch` routes both relations onto the same master — its node
        # numbering differs from `:chain`/`:expressions`, which build the
        # identical mesh.
        @test mesh_crc(graph.mesh).sha==Dict(
            :branch=>"f797a4d444df3ffbb5a8479edc9c76b9e5d370a1f768cab04670156adaa26571",
            :chain=>"e399fc843f7e6aeec88f2b817a77baf68b867d5224d802796bd88002606a1827",
            :expressions=>"e399fc843f7e6aeec88f2b817a77baf68b867d5224d802796bd88002606a1827")[mode]
        graph_constraints=model_periodic_constraints(graph.model)
        @test Int.(getproperty.(graph_constraints,:slave_entity))==[10,20]
        @test Int.(getproperty.(graph_constraints,:master_entity))==
              [masters[10],masters[20]]
        @test graph_constraints[1].reversed
        for slave_entity in (10,20)
            graph_mapping=model_periodic_nodes(
                graph.model,graph.mesh,1,slave_entity)
            @test graph_mapping.master_entity==masters[slave_entity]
            # Upstream stores three nodes per link (endpoints + one interior
            # node). The fourth node here is embedded point 107, which sits
            # exactly on curve 10's line: Tessella keeps it curve-classified
            # (upstream classifies it on the face only), and the converged
            # parameter sync propagates it through the periodic chain.
            @test length(graph_mapping.slave_nodes)==4
            for (slave,master) in zip(graph_mapping.slave_nodes,
                                      graph_mapping.master_nodes)
                @test Tuple(graph.mesh.coords[:,slave])==
                      (graph.mesh.coords[1,master],
                       graph.mesh.coords[2,master]+offsets[slave_entity],
                       graph.mesh.coords[3,master])
            end
        end
    end
    # A consistent cyclic declaration stores like upstream — `setMeshMaster`
    # has no cycle check — and all three relations serialize. Upstream's
    # deferred mesh copy starves the cycle members (empty link node lists);
    # Tessella's parameter sync converges on the cycle instead, so the links
    # carry real node pairs — a strict superset of upstream's output.
    cyclic=_execute_geo_source(
        _periodic_geo_curve_graph(:chain;cycle=true);mesh_dim=2)
    @test cyclic.msg_error_count==0
    @test validate(cyclic.mesh).ok
    @test mesh_crc(cyclic.mesh).sha==
          "449d138728bd570b1d6c53b3cd5066d29cc1a55f61ee10dcc310256af9b88507"
    cyclic_constraints=model_periodic_constraints(cyclic.model)
    @test Int.(getproperty.(cyclic_constraints,:slave_entity))==[10,20,30]
    @test Int.(getproperty.(cyclic_constraints,:master_entity))==[20,30,10]
    for (slave_entity,master_entity,offset) in
            ((10,20,0.3),(20,30,0.3),(30,10,-0.6))
        cyclic_mapping=model_periodic_nodes(
            cyclic.model,cyclic.mesh,1,slave_entity)
        @test cyclic_mapping.master_entity==master_entity
        # Like the `:chain` links above, the converged cycle carries the
        # fourth node — embedded point 107 propagates through every
        # relation.
        @test length(cyclic_mapping.slave_nodes)==4
        for (index,(slave,master)) in enumerate(zip(
                cyclic_mapping.slave_nodes,cyclic_mapping.master_nodes))
            actual=Tuple(cyclic.mesh.coords[:,slave])
            expected=(cyclic.mesh.coords[1,master],
                      cyclic.mesh.coords[2,master]+offset,
                      cyclic.mesh.coords[3,master])
            if index==1 || index==length(cyclic_mapping.slave_nodes)
                @test hypot((actual.-expected)...)<=1e-15
            else
                @test actual==expected
            end
        end
    end
    # All three stored relations serialize — including the cycle-closing edge —
    # plus their six endpoint links, matching upstream's nine `$Periodic`
    # records (upstream's starved curve links carry empty node lists; the
    # converged sync here populates them).
    cyclic_mixed=model_to_mixed(cyclic.model,
        geo_entity_mesh(cyclic,2,1),1)
    @test length(cyclic_mixed.periodic_links)==9
    cyclic_counts=Dict{Int,Int}()
    for link in cyclic_mixed.periodic_links
        cyclic_counts[link.dim]=get(cyclic_counts,link.dim,0)+1
    end
    @test cyclic_counts==Dict(0=>6,1=>3)
    cyclic_curve_masters=Dict{Int,Int}(
        Int(link.slave_entity)=>Int(link.master_entity)
        for link in cyclic_mixed.periodic_links if link.dim==1)
    @test cyclic_curve_masters==Dict(10=>20,20=>30,30=>10)
    cyclic_point_masters=Dict{Int,Int}(
        Int(link.slave_entity)=>Int(link.master_entity)
        for link in cyclic_mixed.periodic_links if link.dim==0)
    @test cyclic_point_masters==
          Dict(106=>104,105=>103,103=>101,104=>102,102=>106,101=>105)

    # Statement-level failures are `Error   :` diagnostics upstream — the
    # file runs to its end and carries them on `GeoExecution.errors`.
    invalid_statements=(
        "Periodic Curve {2} = {4} Translate {1,0};",
        "Periodic Curve {2} = {4} Affine {1,0,0,1};",
        "Periodic Curve {2} = {4} Rotate {{0,0,1},{0,0,0},missingAngle};",
        "Periodic Curve {2} = {4} Translate {NaN,0,0};",
        "Periodic Curve {2} = {4} Translate {1 / 0,0,0};",
        "Periodic Curve {unknownTag} = {4} Translate {1,0,0};",
        "Periodic Curve {2:4:0} = {4} Translate {1,0,0};",
        "Periodic Curve {2} = {4} Translate {Atan2(0),0,0};",
        "Periodic Curve {2} = {4} Mirror {1,0,0};",
        "Periodic Curve {2,} = {4} Translate {1,0,0};",
    )
    for statement in invalid_statements
        @test _execute_geo_source(
            _periodic_geo_square(statement)) isa
                Tessella.GeoExec.GeoExecution
    end
    for statement in (
            "Periodic Curve {unknownTag} = {4} Translate {1,0,0};",
            "Periodic Curve {2:4:0} = {4} Translate {1,0,0};")
        built=_execute_geo_source(_periodic_geo_square(statement))
        @test !isempty(built.errors)
    end
    # A list-expansion resource bound still rejects outright.
    @test_throws ArgumentError _execute_geo_source(_periodic_geo_square(
        "Periodic Curve {1:$(Tessella.IO._MAX_GEO_LIST_ITEMS+1)} = {4} Translate {1,0,0};"))
    # `Msg::Error` diagnostics mark the run failed but return the model —
    # upstream's nonfatal `addPeriodicEdge`/`addPeriodicFace` contract.
    for statement in (
            "Periodic Surface {1} = {1} Translate {1,0,0};",
            "dynamicTag = newl; Periodic Curve {dynamicTag} = {4} " *
                "Translate {1,0,0};")
        built=_execute_geo_source(_periodic_geo_square(statement))
        @test built.msg_error_count>0
        @test isempty(model_periodic_constraints(built.model))
    end
    # A 16-entry `Affine` with a junk homogeneous row is stored verbatim like
    # upstream's `GEntity::setMeshMaster` — only the first twelve entries are
    # applied, so the stored record and its `$Periodic` bytes match Gmsh's.
    junk_row=_execute_geo_source(_periodic_geo_square(
        "Periodic Curve {2} = {4} Affine " *
        "{1,0,0,1, 0,1,0,0, 0,0,1,0, 0,0,0,2};"))
    junk_constraint=only(model_periodic_constraints(junk_row.model))
    @test junk_constraint.affine[13:16]==(0.0,0.0,0.0,2.0)
    @test junk_constraint.reversed
    # A degenerate transform whose endpoints never match is a silent
    # `Msg::Info` drop upstream — no relation, no error.
    dropped=_execute_geo_source(_periodic_geo_square(
        "Periodic Curve {2} = {4} Rotate {{0,0,0},{0,0,0},1};"))
    @test dropped.msg_error_count==0
    @test isempty(model_periodic_constraints(dropped.model))
    # `newl`-name reuse is an upstream `syntax error` diagnostic (tag
    # allocator names are reserved tokens), not a rejection.
    newl_reuse=_execute_geo_source(_periodic_geo_square(
        "newl = 2; Periodic Curve {newl} = {4} Translate {1,0,0};"))
    @test newl_reuse isa Tessella.GeoExec.GeoExecution
    pi_error=_execute_geo_source(_periodic_geo_square(
        "Pi = 3; Periodic Curve {2} = {4} Translate {1,0,0};"))
    # `Pi` is `tPi` upstream — an affectation head rejects it at parse time.
    @test any(err->occursin("syntax error (Pi)",err),pi_error.errors)
end

function _periodic_geo_cube(offset::Int,shift::Float64)
    return """
        Point($(offset+1)) = {$shift, 0, 0, 1}; Point($(offset+2)) = {$(shift+1), 0, 0, 1};
        Point($(offset+3)) = {$(shift+1), 1, 0, 1}; Point($(offset+4)) = {$shift, 1, 0, 1};
        Point($(offset+5)) = {$shift, 0, 1, 1}; Point($(offset+6)) = {$(shift+1), 0, 1, 1};
        Point($(offset+7)) = {$(shift+1), 1, 1, 1}; Point($(offset+8)) = {$shift, 1, 1, 1};
        Line($(offset+1)) = {$(offset+1), $(offset+2)}; Line($(offset+2)) = {$(offset+2), $(offset+3)};
        Line($(offset+3)) = {$(offset+3), $(offset+4)}; Line($(offset+4)) = {$(offset+4), $(offset+1)};
        Line($(offset+5)) = {$(offset+5), $(offset+6)}; Line($(offset+6)) = {$(offset+6), $(offset+7)};
        Line($(offset+7)) = {$(offset+7), $(offset+8)}; Line($(offset+8)) = {$(offset+8), $(offset+5)};
        Line($(offset+9)) = {$(offset+1), $(offset+5)}; Line($(offset+10)) = {$(offset+2), $(offset+6)};
        Line($(offset+11)) = {$(offset+3), $(offset+7)}; Line($(offset+12)) = {$(offset+4), $(offset+8)};
        Curve Loop($(offset+1)) = {$(offset+1), $(offset+2), $(offset+3), $(offset+4)};
        Curve Loop($(offset+2)) = {$(offset+5), $(offset+6), $(offset+7), $(offset+8)};
        Curve Loop($(offset+3)) = {$(offset+1), $(offset+10), -$(offset+5), -$(offset+9)};
        Curve Loop($(offset+4)) = {$(offset+2), $(offset+11), -$(offset+6), -$(offset+10)};
        Curve Loop($(offset+5)) = {$(offset+3), $(offset+12), -$(offset+7), -$(offset+11)};
        Curve Loop($(offset+6)) = {$(offset+4), $(offset+9), -$(offset+8), -$(offset+12)};
        Plane Surface($(offset+1)) = {$(offset+1)}; Plane Surface($(offset+2)) = {$(offset+2)};
        Plane Surface($(offset+3)) = {$(offset+3)}; Plane Surface($(offset+4)) = {$(offset+4)};
        Plane Surface($(offset+5)) = {$(offset+5)}; Plane Surface($(offset+6)) = {$(offset+6)};
        Surface Loop($(offset+7)) = {$(offset+1), $(offset+2), $(offset+3),
                               $(offset+4), $(offset+5), $(offset+6)};
        """
end

@testset "bounded .geo periodic volume storage" begin
    # Gmsh 4.15.2 has no `Periodic Volume` `.geo` production — the statement
    # is a parse-level `syntax error (Volume)`. Tessella retains volume
    # periodicity as a model-level extension through `set_periodic!`.
    source=_periodic_geo_cube(0,0.0)*"\n"*_periodic_geo_cube(100,2.0)*"""
        Volume(1) = {7}; Volume(2) = {107};
        """
    built=_execute_geo_source(source)
    @test isempty(model_periodic_constraints(built.model))
    set_periodic!(built.model,3,[2],[1],
        (1.0,0.0,0.0,2.0, 0.0,1.0,0.0,0.0, 0.0,0.0,1.0,0.0, 0.0,0.0,0.0,1.0))
    constraint=only(model_periodic_constraints(built.model))
    @test constraint.dim==3
    @test constraint.slave_entity==2 && constraint.master_entity==1
    @test constraint.affine[4]==2.0

    for statement in (
            "Periodic Volume {2} = {1} Translate {2, 0, 0};",
            "Periodic Volume {2} = {1} " *
                "Affine {1,0,0,2, 0,1,0,0, 0,0,1,0, 0,0,0,1};",
            "Periodic Volume {2} = {9} Translate {2, 0, 0};",
            "Periodic Volume {9} = {1} Translate {2, 0, 0};",
            "Periodic Volume {2} = {2} Translate {2, 0, 0};")
        exec=_execute_geo_source(source*statement)
        @test any(err->occursin("syntax error (Volume)",err),exec.errors)
    end
    vol_exec=_execute_geo_source(
        _periodic_geo_square("Periodic Volume {1} = {1} Translate {1,0,0};"))
    @test any(err->occursin("syntax error (Volume)",err),vol_exec.errors)

    model_only=_execute_geo_source(source).model
    @test_throws ArgumentError set_periodic!(
        model_only,3,[2],[9],
        (1.0,0.0,0.0,2.0, 0.0,1.0,0.0,0.0, 0.0,0.0,1.0,0.0, 0.0,0.0,0.0,1.0))
    @test_throws ArgumentError set_periodic!(
        model_only,3,[9],[1],
        (1.0,0.0,0.0,2.0, 0.0,1.0,0.0,0.0, 0.0,0.0,1.0,0.0, 0.0,0.0,0.0,1.0))
    @test_throws ArgumentError set_periodic!(
        model_only,3,[2],[2],
        (1.0,0.0,0.0,2.0, 0.0,1.0,0.0,0.0, 0.0,0.0,1.0,0.0, 0.0,0.0,0.0,1.0))
    set_periodic!(model_only,3,[2],[1],
        (1.0,0.0,0.0,2.0, 0.0,1.0,0.0,0.0, 0.0,0.0,1.0,0.0, 0.0,0.0,0.0,1.0))
    # A cyclic relation stores like upstream — `setMeshMaster` has no cycle
    # check — and volume relations are mesh-inert, so nothing downstream
    # needs the acyclic guarantee.
    set_periodic!(model_only,3,[1],[2],
        (1.0,0.0,0.0,-2.0, 0.0,1.0,0.0,0.0, 0.0,0.0,1.0,0.0, 0.0,0.0,0.0,1.0))
    @test sort!(Int.(getproperty.(
        model_periodic_constraints(model_only),:slave_entity)))==[1,2]
    @test_throws ArgumentError set_periodic!(
        model_only,3,[1],[1],
        (1.0,0.0,0.0,0.0, 0.0,1.0,0.0,0.0, 0.0,0.0,1.0,0.0, 0.0,0.0,0.0,1.0))
end

@testset "cyclic periodic surface dependency" begin
    # Upstream stores the cycle — `GFace::setMeshMaster` has no cycle check —
    # and its deferred mesh copy starves both members forever. Tessella's
    # slave-copy path is recursive, so the cycle is detected in the ancestry
    # walk and reported explicitly instead of recursing.
    cyclic=_execute_geo_source(_periodic_geo_two_squares("""
        Periodic Surface 2 {5, 6, 7, 8} = 1 {1, 2, 3, 4};
        Periodic Surface 1 {1, 2, 3, 4} = 2 {5, 6, 7, 8};
        """))
    @test cyclic.msg_error_count==0
    surface_masters=Dict{Int,Int}(
        Int(constraint.slave_entity)=>Int(constraint.master_entity)
        for constraint in model_periodic_constraints(cyclic.model)
        if constraint.dim==2)
    @test surface_masters==Dict(1=>2,2=>1)
    cycle_error=try
        mesh_model_surface(cyclic.model,1)
        nothing
    catch err
        err
    end
    @test cycle_error isa ArgumentError
    @test occursin(
        "cyclic periodic dependency Surface[1] -> Surface[2] -> Surface[1]",
        sprint(showerror,cycle_error))
    other_error=try
        mesh_model_surface(cyclic.model,2)
        nothing
    catch err
        err
    end
    @test other_error isa ArgumentError
    @test occursin(
        "cyclic periodic dependency Surface[2] -> Surface[1] -> Surface[2]",
        sprint(showerror,other_error))
end

@testset "periodic surface induced-edge resolution" begin
    # `GFace::setMeshMaster(master, tfo)` resolves every slave boundary and
    # embedded edge to a master counterpart at declaration, disambiguating
    # shared endpoint signatures through the transformed curve midpoint —
    # the pairs surface as the induced `$Periodic` curve links.
    built=_execute_geo_source(_periodic_geo_two_squares(
        "Periodic Surface 2 {5, 6, 7, 8} = 1 {1, 2, 3, 4};"))
    @test built.msg_error_count==0
    constraint=only(model_periodic_constraints(built.model))
    @test constraint.dim==2
    _,pairs=Tessella.Model._model_periodic_surface_edge_map(
        built.model,2,1,constraint.affine,constraint.atol,"test")
    @test Dict(pairs)==Dict(5=>1,6=>2,7=>3,8=>4)

    # A slave surface meshes as a verbatim copy of its master — upstream's
    # meshGFace path meshes the master on demand, so the copy is exact even
    # when the master was never meshed directly.
    master_mesh=mesh_model_surface(built.model,1)
    slave_mesh=mesh_model_surface(built.model,2)
    @test slave_mesh.tris==master_mesh.tris
    @test slave_mesh.coords==master_mesh.coords .+ [0.0,0.0,1.0]

    # Embedded edges join the induced map: a matching embedded pair resolves
    # like a boundary edge, and an unbalanced embedding aborts the whole
    # relation with upstream's `Msg::Error` (the run is marked failed but
    # returns a model).
    matched=_execute_geo_source(_periodic_geo_two_squares("""
        Point(9) = {0.25, 0.5, 0, 0.5}; Point(10) = {0.75, 0.5, 0, 0.5};
        Point(11) = {0.25, 0.5, 1, 0.5}; Point(12) = {0.75, 0.5, 1, 0.5};
        Line(9) = {9, 10}; Line(10) = {11, 12};
        Line{9} In Surface{1}; Line{10} In Surface{2};
        Periodic Surface 2 {5, 6, 7, 8} = 1 {1, 2, 3, 4};
        """))
    @test matched.msg_error_count==0
    constraint=only(model_periodic_constraints(matched.model))
    _,pairs=Tessella.Model._model_periodic_surface_edge_map(
        matched.model,2,1,constraint.affine,constraint.atol,"test")
    @test Dict(pairs)[10]==9

    unbalanced=_execute_geo_source(_periodic_geo_two_squares("""
        Point(9) = {0.25, 0.5, 1, 0.5}; Point(10) = {0.75, 0.5, 1, 0.5};
        Line(9) = {9, 10};
        Line{9} In Surface{2};
        Periodic Surface 2 {5, 6, 7, 8} = 1 {1, 2, 3, 4};
        """))
    @test unbalanced.msg_error_count>0
    @test isempty(model_periodic_constraints(unbalanced.model))

    # Two embedded curves sharing one directed endpoint pair are ambiguous —
    # the transformed candidate midpoint decides (a straight chord and an
    # arc bulging away from the chord line resolve to their own kinds;
    # upstream's sampled bounding box fallback cannot separate them, so the
    # midpoint must hit first).
    ambiguous=_execute_geo_source("""
        Point(1) = {0, 0, 0, 0.5}; Point(2) = {1, 0, 0, 0.5};
        Point(3) = {1, 1, 0, 0.5}; Point(4) = {0, 1, 0, 0.5};
        Point(5) = {0, 0, 1, 0.5}; Point(6) = {1, 0, 1, 0.5};
        Point(7) = {1, 1, 1, 0.5}; Point(8) = {0, 1, 1, 0.5};
        Point(9) = {0, 0.5, 0, 0.5}; Point(10) = {1, 0.5, 0, 0.5};
        Point(11) = {0, 0.5, 1, 0.5}; Point(12) = {1, 0.5, 1, 0.5};
        Point(13) = {0.5, 0.7, 0, 0.5}; Point(14) = {0.5, 0.7, 1, 0.5};
        Line(1) = {1, 2}; Line(2) = {2, 3}; Line(3) = {3, 4};
        Line(4) = {4, 1};
        Line(5) = {5, 6}; Line(6) = {6, 7}; Line(7) = {7, 8};
        Line(8) = {8, 5};
        Line(9) = {9, 10}; Circle(10) = {9, 13, 10};
        Line(11) = {11, 12}; Circle(12) = {11, 14, 12};
        Curve Loop(1) = {1, 2, 3, 4}; Curve Loop(2) = {5, 6, 7, 8};
        Plane Surface(1) = {1}; Plane Surface(2) = {2};
        Line{9, 10} In Surface{1}; Line{11, 12} In Surface{2};
        Periodic Surface 2 {5, 6, 7, 8} = 1 {1, 2, 3, 4};
        """)
    @test ambiguous.msg_error_count==0
    constraint=only(model_periodic_constraints(ambiguous.model))
    _,pairs=Tessella.Model._model_periodic_surface_edge_map(
        ambiguous.model,2,1,constraint.affine,constraint.atol,"test")
    map=Dict(pairs)
    @test map[11]==9 && map[12]==10

    # A rotation-derived map resolves the same way: surface 2 is surface 1
    # turned a quarter turn about the x axis, so the arc midpoint still
    # identifies its counterpart.
    rotated=_execute_geo_source("""
        Point(1) = {0, 0, 0, 0.5}; Point(2) = {1, 0, 0, 0.5};
        Point(3) = {1, 1, 0, 0.5}; Point(4) = {0, 1, 0, 0.5};
        Point(5) = {0, 0, 0, 0.5}; Point(6) = {1, 0, 0, 0.5};
        Point(7) = {1, 0, 1, 0.5}; Point(8) = {0, 0, 1, 0.5};
        Point(9) = {0, 0.5, 0, 0.5}; Point(10) = {1, 0.5, 0, 0.5};
        Point(11) = {0, 0, 0.5, 0.5}; Point(12) = {1, 0, 0.5, 0.5};
        Point(13) = {0.5, 0.7, 0, 0.5}; Point(14) = {0.5, 0, 0.7, 0.5};
        Line(1) = {1, 2}; Line(2) = {2, 3}; Line(3) = {3, 4};
        Line(4) = {4, 1};
        Line(5) = {5, 6}; Line(6) = {6, 7}; Line(7) = {7, 8};
        Line(8) = {8, 5};
        Line(9) = {9, 10}; Circle(10) = {9, 13, 10};
        Line(11) = {11, 12}; Circle(12) = {11, 14, 12};
        Curve Loop(1) = {1, 2, 3, 4}; Curve Loop(2) = {5, 6, 7, 8};
        Plane Surface(1) = {1}; Plane Surface(2) = {2};
        Line{9, 10} In Surface{1}; Line{11, 12} In Surface{2};
        Periodic Surface 2 {5, 6, 7, 8} = 1 {1, 2, 3, 4};
        """)
    @test rotated.msg_error_count==0
    constraint=only(model_periodic_constraints(rotated.model))
    _,pairs=Tessella.Model._model_periodic_surface_edge_map(
        rotated.model,2,1,constraint.affine,constraint.atol,"test")
    map=Dict(pairs)
    @test map[11]==9 && map[12]==10
end

@testset "multi-surface periodic projection" begin
    # Two disjoint unit squares linked by a `Periodic Surface` edge map —
    # upstream writes nine links for this fixture (4 induced point pairs,
    # 4 induced curve pairs, and the surface map).
    function disjoint_pair(extra::AbstractString="")
        return """
            Point(1) = {0, 0, 0, 0.5};
            Point(2) = {1, 0, 0, 0.5};
            Point(3) = {1, 1, 0, 0.5};
            Point(4) = {0, 1, 0, 0.5};
            Line(1) = {1, 2}; Line(2) = {2, 3};
            Line(3) = {3, 4}; Line(4) = {4, 1};
            Curve Loop(1) = {1, 2, 3, 4};
            Plane Surface(1) = {1};
            Point(5) = {2, 0, 0, 0.5};
            Point(6) = {3, 0, 0, 0.5};
            Point(7) = {3, 1, 0, 0.5};
            Point(8) = {2, 1, 0, 0.5};
            Line(5) = {5, 6}; Line(6) = {6, 7};
            Line(7) = {7, 8}; Line(8) = {8, 5};
            Curve Loop(2) = {5, 6, 7, 8};
            Plane Surface(2) = {2};
            Periodic Surface 2 {5, 6, 7, 8} = 1 {1, 2, 3, 4};
            $extra
            """
    end
    execution=_execute_geo_source(disjoint_pair())
    @test execution.msg_error_count==0
    m=execution.model
    parts=[(tag,mesh_model_surface(m,tag)) for tag in (1,2)]
    mixed=model_to_mixed(m,parts)
    @test size(mixed.coords,2)==nnodes(parts[1][2])+nnodes(parts[2][2])
    @test length(mixed.periodic_links)==9
    counts=Dict{Int,Int}()
    for link in mixed.periodic_links
        counts[link.dim]=get(counts,link.dim,0)+1
        @test link.affine!==nothing && length(link.affine)==16
    end
    @test counts==Dict(0=>4,1=>4,2=>1)
    surface_link=only(link for link in mixed.periodic_links if link.dim==2)
    @test Int(surface_link.slave_entity)==2 &&
          Int(surface_link.master_entity)==1
    @test length(surface_link.slave_nodes)==nnodes(parts[2][2])
    @test length(Set(surface_link.slave_nodes))==nnodes(parts[2][2])
    curve_masters=Dict{Int,Int}(Int(link.slave_entity)=>Int(link.master_entity)
        for link in mixed.periodic_links if link.dim==1)
    @test curve_masters==Dict(5=>1,6=>2,7=>3,8=>4)
    point_masters=Dict{Int,Int}(Int(link.slave_entity)=>Int(link.master_entity)
        for link in mixed.periodic_links if link.dim==0)
    @test point_masters==Dict(5=>1,6=>2,7=>3,8=>4)

    # The serialized MSH4 reloads with the same nine links.
    roundtrip=mktemp() do path,io
        close(io)
        Tessella.Elements.write_mixed_msh(path,mixed)
        Tessella.Elements.read_mixed_msh(path)
    end
    @test length(roundtrip.periodic_links)==9
    @test Set((link.dim,Int(link.slave_entity),Int(link.master_entity))
              for link in roundtrip.periodic_links) ==
          Set((link.dim,Int(link.slave_entity),Int(link.master_entity))
              for link in mixed.periodic_links)

    # An explicit curve relation duplicating an induced pair folds into the
    # same link — one master per slave is preserved.
    duplicated=_execute_geo_source(disjoint_pair(
        "Periodic Curve {5} = {1} Translate {2, 0, 0};"))
    @test duplicated.msg_error_count==0
    dup_parts=[(tag,mesh_model_surface(duplicated.model,tag)) for tag in (1,2)]
    dup_mixed=model_to_mixed(duplicated.model,dup_parts)
    @test length(dup_mixed.periodic_links)==9

    # Rejections: partial coverage, duplicates, unknown or mis-shaped entries.
    @test_throws ArgumentError model_to_mixed(m,Tuple{Int,Mesh}[])
    @test_throws ArgumentError model_to_mixed(m,[parts[1]])
    @test_throws ArgumentError model_to_mixed(m,[parts[1],parts[1]])
    @test_throws ArgumentError model_to_mixed(m,[(99,parts[1][2])])
    @test_throws ArgumentError model_to_mixed(
        m,[(1,parts[1][2]),(2,parts[1][2])])
    @test_throws ArgumentError model_to_mixed(
        m,[(1,"not a mesh"),(2,parts[2][2])])

    # Adjacent coplanar squares share a boundary curve — the merge unifies
    # the shared nodes and emits each shared cell once.
    adjacent=_execute_geo_source("""
        Point(1) = {0, 0, 0, 0.5};
        Point(2) = {1, 0, 0, 0.5};
        Point(3) = {2, 0, 0, 0.5};
        Point(4) = {2, 1, 0, 0.5};
        Point(5) = {1, 1, 0, 0.5};
        Point(6) = {0, 1, 0, 0.5};
        Line(1) = {1, 2}; Line(2) = {2, 5}; Line(3) = {5, 6};
        Line(4) = {6, 1}; Line(5) = {2, 3}; Line(6) = {3, 4};
        Line(7) = {4, 5};
        Curve Loop(1) = {1, 2, 3, 4};
        Curve Loop(2) = {5, 6, 7, -2};
        Plane Surface(1) = {1};
        Plane Surface(2) = {2};
        """)
    am=adjacent.model
    aparts=[(tag,mesh_model_surface(am,tag)) for tag in (1,2)]
    amixed=model_to_mixed(am,aparts)
    @test isempty(amixed.periodic_links)
    @test size(amixed.coords,2)<sum(nnodes(p[2]) for p in aparts)
    tri_count=sum(block.msh==2 ? size(block.nodes,2) : 0
                  for block in amixed.blocks)
    @test tri_count==sum(ntris(p[2]) for p in aparts)
    point_count=sum(block.msh==15 ? size(block.nodes,2) : 0
                    for block in amixed.blocks)
    @test point_count==6
    seen_cells=Set{Tuple{Int,NTuple{4,Int32}}}()
    for block in amixed.blocks,column in axes(block.nodes,2)
        nodes=sort!(vec(Int32.(block.nodes[:,column])))
        key=(block.msh,ntuple(
            slot->slot<=length(nodes) ? nodes[slot] : Int32(0),4))
        @test key ∉ seen_cells
        push!(seen_cells,key)
    end
    # Shared curve 2 keeps curve-level ownership of its interior nodes in the
    # merged classification.
    data=amixed.entity_data
    @test any(owner->owner==(1,Int32(2)),data.node_entities)
end

@testset "periodic curved curve pairs" begin
    # `Periodic Curve{slave} = {master} Translate{...}` accepts non-`Line`
    # curves: the slave copies the master's stored parameters (upstream's
    # `copyMesh` bound-offset semantics) and emits `affine(master node)`
    # bitwise for shared boundary vertices.
    translated=_execute_geo_source("""
        Point(1) = {0, 0, 0, 1}; Point(2) = {1, 0, 0, 1};
        Point(3) = {0, 1, 0, 1};
        Point(4) = {0, 0, 1, 1}; Point(5) = {1, 0, 1, 1};
        Point(6) = {0, 1, 1, 1};
        Circle(1) = {2, 1, 3};
        Circle(2) = {5, 4, 6};
        Periodic Curve{2} = {1} Translate{0, 0, 1};
        Transfinite Curve{1, 2} = 4;
        Mesh 1;
        """;mesh_dim=0)
    @test validate(translated.mesh).ok
    @test nnodes(translated.mesh)==10
    model=translated.model
    @test model.curve_params[1]==model.curve_params[2]
    # The slave's interior nodes are the master's interior nodes translated —
    # bitwise, so sibling parts never crack the periodic boundary.
    master_mid=_geo_periodic_affine_point(
        model.periodic[(1,2)].affine,
        Tessella.Model._model_curve_point(
            model,1,model.curve_params[1][2],"test"))
    slave_mid=Tessella.Model._periodic_curve_point(
        model,2,model.curve_params[2][2],"test")
    @test slave_mid==master_mid
    @test isapprox(slave_mid[3],1.0;atol=1e-12)

    # Orientation-only form (no affine): the slave inherits the master's
    # discretization but evaluates on its own curve.
    oriented=_execute_geo_source("""
        Point(1) = {0, 0, 0, 1}; Point(2) = {1, 0, 0, 1};
        Point(3) = {0, 1, 0, 1};
        Point(4) = {0, 0, 1, 1}; Point(5) = {1, 0, 1, 1};
        Point(6) = {0, 1, 1, 1};
        Circle(1) = {2, 1, 3};
        Circle(2) = {5, 4, 6};
        Periodic Curve{2} = {1};
        Transfinite Curve{1, 2} = 4;
        Mesh 1;
        """;mesh_dim=0)
    @test validate(oriented.mesh).ok
    @test oriented.model.curve_params[2]==oriented.model.curve_params[1]

    # A reversed affine (x->-x reflection swaps the endpoint correspondence:
    # the mapped master start lands on the slave's END) mirrors the copied
    # parameters inside the slave's bounds.
    reflected=_execute_geo_source("""
        Point(1) = {0, 0, 0, 1}; Point(2) = {1, 0, 0, 1};
        Point(3) = {0, 1, 0, 1};
        Point(4) = {0, 1, 0, 1}; Point(5) = {-1, 0, 0, 1};
        Circle(1) = {2, 1, 3};
        Circle(2) = {4, 1, 5};
        Periodic Curve{2} = {1}
          Affine{-1, 0, 0, 0,
                 0, 1, 0, 0,
                 0, 0, 1, 0,
                 0, 0, 0, 1};
        Transfinite Curve{1, 2} = 4;
        Mesh 1;
        """;mesh_dim=0)
    @test validate(reflected.mesh).ok
    constraint=reflected.model.periodic[(1,2)]
    @test constraint.reversed
    expected=[-1.0,0.0,0.0]
    @test any(i->isapprox(reflected.mesh.coords[:,i],expected;atol=1e-9),
              axes(reflected.mesh.coords,2))
    # Gmsh 4.15.2's slave nodes: the reflected master nodes of its
    # integrated grading, about 1e-9 off the exact 30-degree points. (A
    # compiled run matches them to 1e-13; the interpreted suite's arc
    # integration lands 2e-11 away.)
    expected=[-0.8660254030604478,0.5000000012539889,0.0]
    @test any(i->isapprox(reflected.mesh.coords[:,i],expected;atol=1e-10),
              axes(reflected.mesh.coords,2))
    expected=[-0.49999999864257416,0.8660254045681488,0.0]
    @test any(i->isapprox(reflected.mesh.coords[:,i],expected;atol=1e-10),
              axes(reflected.mesh.coords,2))

    # A spline pair under a transfinite constraint: the slave inherits the
    # master's density-law parameters bitwise (upstream ignores the slave's
    # own law when it meshes "as a copy of" the master).
    splined=_execute_geo_source("""
        Point(1) = {0, 0, 0, 1}; Point(2) = {1, 0.1, 0, 1};
        Point(3) = {0.3, 0.45, 0, 1}; Point(4) = {0.7, 0.38, 0, 1};
        Point(5) = {0, 0, 1, 1}; Point(6) = {1, 0.1, 1, 1};
        Point(7) = {0.3, 0.45, 1, 1}; Point(8) = {0.7, 0.38, 1, 1};
        Spline(1) = {1, 3, 4, 2};
        Spline(2) = {5, 7, 8, 6};
        Periodic Curve{2} = {1} Translate{0, 0, 1};
        Transfinite Curve{1, 2} = 5 Using Progression 1.4;
        Mesh 1;
        """;mesh_dim=0)
    @test validate(splined.mesh).ok
    @test splined.model.curve_params[2]==splined.model.curve_params[1]
    @test length(splined.model.curve_params[1])==5

    # The node-correspondence API recovers both pairs on a transfinite strip
    # whose opposite sides are the periodic arcs. The slave's curve part must
    # emit the same `affine(master)` nodes the surface boundary writes — a
    # ulp off would leave unpaired near-duplicates and break the chain audit.
    stripped=_execute_geo_source("""
        Point(1) = {0, 0, 0, 0.5}; Point(2) = {4, 0, 0, 0.5};
        Point(3) = {2, -5, 0, 0.5};
        Circle(1) = {1, 3, 2};
        Point(4) = {0, 3, 0, 0.5}; Point(5) = {4, 3, 0, 0.5};
        Point(6) = {2, -2, 0, 0.5};
        Circle(2) = {4, 6, 5};
        Line(3) = {2, 5};
        Line(4) = {4, 1};
        Curve Loop(1) = {1, 3, -2, 4};
        Plane Surface(1) = {1};
        Periodic Curve{2} = {1} Translate{0, 3, 0};
        Transfinite Curve{1, 2} = 9;
        Transfinite Curve{3, 4} = 5;
        Transfinite Surface{1} = {1, 2, 5, 4};
        Mesh 2;
        """;mesh_dim=0)
    @test validate(stripped.mesh).ok
    mapping=model_periodic_nodes(stripped.model,stripped.mesh,1,2)
    @test mapping.master_entity==1
    @test length(mapping.slave_nodes)==length(mapping.master_nodes)==9
    for (slave,master) in zip(mapping.slave_nodes,mapping.master_nodes)
        @test Tuple(stripped.mesh.coords[:,slave])==
              (stripped.mesh.coords[1,master],
               stripped.mesh.coords[2,master]+3.0,
               stripped.mesh.coords[3,master])
    end
    # The merged mesh holds no near-duplicate nodes on the slave curve —
    # every interior node sits exactly on one of the seven interior
    # evaluations, and the two endpoint nodes carry the slave vertices' own
    # coordinates bitwise (upstream keeps slave GVertex positions).
    slave_coords=Set(
        Tessella.Model._periodic_curve_point(
            stripped.model,2,u,"test")
        for u in stripped.model.curve_params[2][2:end-1])
    interior_hits=count(
        node->any(c->Tuple(stripped.mesh.coords[:,node])==c,slave_coords),
        1:nnodes(stripped.mesh))
    @test interior_hits==7
    a,b=stripped.model.curves[2]
    @test any(node->Tuple(stripped.mesh.coords[:,node])==
                  stripped.model.points[a],1:nnodes(stripped.mesh))
    @test any(node->Tuple(stripped.mesh.coords[:,node])==
                  stripped.model.points[b],1:nnodes(stripped.mesh))
end

# The radial sides of a rotational sector share the rotation centre. Affine
# curve relations once required disjoint endpoints and rejected the sector;
# Gmsh 4.15.2 pairs the centre with itself and writes the dim-0 relation
# (0, 3 <- 2) and 11 node pairs (1 1, 3 2, then the interior nodes).
@testset "rotational sector with a shared rotation centre" begin
    A=Tessella.API
    path=joinpath(mktempdir(),"sector.geo")
    write(path,"""
        Point(1) = {0,0,0,0.1};
        Point(2) = {1,0,0,0.1};
        Point(3) = {0.5,0.8660254037844386,0,0.1};
        Line(1) = {1,2};
        Circle(2) = {2,1,3};
        Line(3) = {3,1};
        Curve Loop(1) = {1,2,3};
        Plane Surface(1) = {1};
        Periodic Curve {3} = {1} Rotate {{0,0,1},{0,0,0},Pi/3};
        """)
    A.initialize()
    try
        A.option("General.Terminal",0)
        A.open(path)
        A.mesh.generate(2)
        master,slaves,masters,affine=A.mesh.get_periodic_nodes(1,3)
        @test master==1
        @test length(slaves)==length(masters)==11
        @test (UInt64(1),UInt64(1)) in collect(zip(slaves,masters))
        @test (UInt64(3),UInt64(2)) in collect(zip(slaves,masters))
        point_master,point_slaves,point_masters,_=A.mesh.get_periodic_nodes(0,3)
        @test point_master==2 && point_slaves==[UInt64(3)] && point_masters==[UInt64(2)]
        tags,xyz,_=A.mesh.get_nodes()
        position=Dict(tag=>(xyz[3i-2],xyz[3i-1],xyz[3i]) for (i,tag) in enumerate(tags))
        # The slave nodes lie on the slave Line, an ulp off the rotated master.
        c,s=cos(pi/3),sin(pi/3)
        for (slave,source) in zip(slaves,masters)
            p=position[source];q=position[slave]
            @test hypot(c*p[1]-s*p[2]-q[1],s*p[1]+c*p[2]-q[2],q[3]-p[3])<1e-10
        end
    finally
        A.finalize()
    end
end

# A reversed relation between two closed Curves reversed the whole node list,
# pairing the master seam with the slave's last interior node, and generate(2)
# threw "parameters differ". Gmsh 4.15.2 pairs seam with seam and walks the
# rest backwards (90 degrees with 270 degrees here).
@testset "reversed periodic relation between closed curves" begin
    A=Tessella.API
    path=joinpath(mktempdir(),"closed.geo")
    write(path,"""
        SetFactory("OpenCASCADE");
        Point(1) = {0,0,0,0.2}; Point(2) = {4,0,0,0.2}; Point(3) = {4,2,0,0.2}; Point(4) = {0,2,0,0.2};
        Line(1) = {1,2}; Line(2) = {2,3}; Line(3) = {3,4}; Line(4) = {4,1};
        Circle(5) = {1,1,0,0.5};
        Circle(6) = {3,1,0,0.5};
        Curve Loop(1) = {1,2,3,4};
        Curve Loop(2) = {5};
        Curve Loop(3) = {6};
        Plane Surface(1) = {1,2,3};
        Periodic Curve{6} = {-5};
        """)
    A.initialize()
    try
        A.option("General.Terminal",0)
        A.open(path)
        A.mesh.generate(2)
        master,slaves,masters,_=A.mesh.get_periodic_nodes(1,6)
        @test master==5
        @test length(slaves)==length(masters)==8
        tags,xyz,_=A.mesh.get_nodes()
        position=Dict(tag=>(xyz[3i-2],xyz[3i-1]) for (i,tag) in enumerate(tags))
        for (slave,source) in zip(slaves,masters)
            p=position[source];q=position[slave]
            # (x,y) on the master circle about (1,1) pairs with its mirror
            # through the horizontal diameter on the slave circle about (3,1).
            @test isapprox(q[1]-3,p[1]-1;atol=1e-9)
            @test isapprox(q[2]-1,1-p[2];atol=1e-9)
        end
    finally
        A.finalize()
    end
end

# Periodic Surface{2}={1} induces 5<-1 although Curve 1 already has master 5:
# GFace::setMeshMaster keeps the declared direction (it skips a master curve
# whose own master is the slave), so Gmsh 4.15.2 reports Curve 5 as its own
# master and Curve 1 <- 5. Several face pairs in one declaration that induce
# the same curve relation replace it instead of failing as a second master.
@testset "induced curve relations follow GFace::setMeshMaster" begin
    A=Tessella.API
    path=joinpath(mktempdir(),"guard.geo")
    write(path,"""
        Point(1) = {0,0,0,0.5}; Point(2) = {1,0,0,0.5}; Point(3) = {1,1,0,0.5}; Point(4) = {0,1,0,0.5};
        Point(5) = {0,0,1,0.5}; Point(6) = {1,0,1,0.5}; Point(7) = {1,1,1,0.5}; Point(8) = {0,1,1,0.5};
        Line(1) = {1,2}; Line(2) = {2,3}; Line(3) = {3,4}; Line(4) = {4,1};
        Line(5) = {5,6}; Line(6) = {6,7}; Line(7) = {7,8}; Line(8) = {8,5};
        Curve Loop(1) = {1,2,3,4}; Plane Surface(1) = {1};
        Curve Loop(2) = {5,6,7,8}; Plane Surface(2) = {2};
        Periodic Curve{1} = {5} Translate{0,0,-1};
        Periodic Surface{2} = {1} Translate{0,0,1};
        """)
    A.initialize()
    try
        A.option("General.Terminal",0)
        A.open(path)
        @test A.mesh.get_periodic(1,[5])==[5]
        @test A.mesh.get_periodic(1,[1])==[5]
        @test A.mesh.get_periodic(1,[6,7,8])==[2,3,4]
    finally
        A.finalize()
    end
    M=Tessella.Model
    m=M.GeoModel()
    points=Dict{NTuple{3,Float64},Int}();lines=Dict{Tuple{Int,Int},Int}()
    point(p)=get!(()->M.add_point!(m,p...),points,p)
    line(a,b)=haskey(lines,(b,a)) ? -lines[(b,a)] : get!(()->M.add_line!(m,a,b),lines,(a,b))
    function square(x0,z)
        k=[point((x0,0.0,z)),point((x0+1,0.0,z)),point((x0+1,1.0,z)),point((x0,1.0,z))]
        M.add_plane_surface!(m,[M.add_curve_loop!(m,[line(k[i],k[mod1(i+1,4)]) for i in 1:4])])
    end
    bottom=(square(0.0,0.0),square(1.0,0.0));top=(square(0.0,1.0),square(1.0,1.0))
    shift=(1.0,0.0,0.0,0.0, 0.0,1.0,0.0,0.0, 0.0,0.0,1.0,1.0, 0.0,0.0,0.0,1.0)
    @test M.set_periodic!(m,2,collect(top),collect(bottom),shift)===nothing
    shared=abs(only(intersect(Set(abs.(m.loops[only(m.surfaces[top[1]])])),
                              Set(abs.(m.loops[only(m.surfaces[top[2]])])))))
    @test haskey(m.periodic,(1,shared))
end

# orientMeshGFace leaves a periodic slave's copied winding alone but applies
# its Reverse constraint; the slave copy ignored `Reverse Surface`. Gmsh 4.15.2
# reverses every slave cell, swapping its last two vertices.
@testset "Reverse Surface on a periodic slave" begin
    A=Tessella.API
    function slave_cells(reverse::Bool)
        path=joinpath(mktempdir(),"slave.geo")
        write(path,"""
            lc=0.2;
            Point(1)={0,0,0,lc}; Point(2)={1,0,0,lc}; Point(3)={1,1,0,lc}; Point(4)={0,1,0,lc};
            Point(5)={0,0,1,lc}; Point(6)={1,0,1,lc}; Point(7)={1,1,1,lc}; Point(8)={0,1,1,lc};
            Line(1)={1,2}; Line(2)={2,3}; Line(3)={3,4}; Line(4)={4,1};
            Line(5)={5,6}; Line(6)={6,7}; Line(7)={7,8}; Line(8)={8,5};
            Curve Loop(1)={1,2,3,4}; Plane Surface(1)={1};
            Curve Loop(2)={5,6,7,8}; Plane Surface(2)={2};
            Periodic Surface{2} = {1} Translate{0,0,1};
            $(reverse ? "Reverse Surface{2};" : "")
            """)
        A.initialize()
        try
            A.option("General.Terminal",0)
            A.open(path)
            A.mesh.generate(2)
            _,_,nodes=A.mesh.get_elements(2,2)
            return reshape(Int.(only(nodes)),3,:)
        finally
            A.finalize()
        end
    end
    plain=slave_cells(false);reversed=slave_cells(true)
    @test size(plain)==size(reversed)
    @test reversed==plain[[1,3,2],:]
end

# Fills a periodic parameter list one candidate at a time, as
# `_synchronize_periodic_parameters!` merges synced curve parameters.
function _periodic_parameter_fill!(values,n;tolerance=1e-12,bounds=(0.0,1.0))
    for k in 1:n
        Tessella.Model._insert_periodic_parameter!(
            values,mod(k*0.6180339887498949,1.0),tolerance,bounds)
    end
    return values
end

# `_synchronize_periodic_parameters!` merges every synced parameter through
# `_insert_periodic_parameter!`; a linear duplicate scan plus a full re-sort
# per insertion made 20000 parameters cost 2.9 s and 1.7 GB. The list stays
# sorted, so the candidate's slot and its two neighbours decide.
@testset "periodic parameter merge inserts into the sorted list" begin
    insert=Tessella.Model._insert_periodic_parameter!
    function reference!(values,value,tolerance,bounds)
        candidate=clamp(value,bounds[1],bounds[2])
        any(existing->abs(existing-candidate)<=tolerance,values) && return false
        push!(values,candidate);sort!(values)
        return true
    end
    for (tolerance,bounds) in ((0.0,(0.0,1.0)),(1e-9,(0.0,1.0)),
                               (0.01,(-2.0,3.5)),(0.3,(0.0,1.0)))
        fast=Float64[];slow=Float64[]
        for k in 1:400
            value=bounds[1]-0.25+mod(k*0.6180339887498949,1.0)*
                (bounds[2]-bounds[1]+0.5)
            if k%7==0 && !isempty(slow)
                value=slow[1+k%length(slow)]+(k%2==0 ? 0.4 : -0.6)*tolerance
            end
            k%11==0 && (value=-0.0)
            @test insert(fast,value,tolerance,bounds)==
                reference!(slow,value,tolerance,bounds)
        end
        @test isequal(fast,slow)
        @test issorted(fast)
    end
    @test length(_periodic_parameter_fill!(Float64[],5000))==5000
    # API coverage runs under --compile=min and counts interpreter allocations.
    # The normal package suite runs this file in its compiled regression group.
    if Base.JLOptions().compile_enabled!=3
        bytes=@allocated _periodic_parameter_fill!(Float64[],5000)
        @test bytes<2^20
    end
end

# A closed boundary curve's discretization ends on an interior node — its
# chain wraps back to the curve's single Point. The merged projection took
# that last entry as the curve's end Point, so the dim-0 link of a periodic
# disk paired two interior curve nodes. Gmsh 4.15.2 links Point 5 at (4,0,0)
# to Point 1 at (1,0,0).
@testset "merged projection links the Point of a closed periodic curve" begin
    built=_execute_geo_source("""
        Point(1)={1,0,0,0.3}; Point(2)={0,1,0,0.3}; Point(3)={-1,0,0,0.3}; Point(4)={0,-1,0,0.3};
        Spline(1)={1,2,3,4,1}; Curve Loop(1)={1}; Plane Surface(1)={1};
        Point(5)={4,0,0,0.3}; Point(6)={3,1,0,0.3}; Point(7)={2,0,0,0.3}; Point(8)={3,-1,0,0.3};
        Spline(2)={5,6,7,8,5}; Curve Loop(2)={2}; Plane Surface(2)={2};
        Periodic Surface {2} = {1} Translate {3,0,0};
        """)
    m=built.model
    mixed=model_to_mixed(m,[(t,mesh_model_surface(m,t)) for t in (1,2)])
    points=[link for link in mixed.periodic_links if link.dim==0]
    @test [(Int(l.slave_entity),Int(l.master_entity)) for l in points]==[(5,1)]
    link=only(points)
    slave=Int(only(link.slave_nodes));master=Int(only(link.master_nodes))
    @test mixed.coords[:,slave]==[4.0,0.0,0.0]
    @test mixed.coords[:,master]==[1.0,0.0,0.0]
    @test mixed.entity_data.node_entities[slave]==(0,Int32(5))
    @test mixed.entity_data.node_entities[master]==(0,Int32(1))
    curves=[link for link in mixed.periodic_links if link.dim==1]
    @test [(Int(l.slave_entity),Int(l.master_entity)) for l in curves]==[(2,1)]
    for (s,q) in zip(only(curves).slave_nodes,only(curves).master_nodes)
        @test mixed.coords[:,s]≈mixed.coords[:,q].+[3.0,0.0,0.0] atol=1e-12
    end
end

# The merged projection assembled its periodic surface maps from `mesh.tris`
# only, so a recombined (MixedMesh) part with a periodic relation threw a
# MethodError (`ntris(::MixedMesh)`). Gmsh 4.15.2 meshes these recombined
# squares with links 5<-1 6<-2 7<-3 8<-4 (points), 5<-1 6<-2 7<-3 8<-4
# (curves) and 2<-1 (surface).
@testset "merged projection of recombined periodic parts" begin
    built=_execute_geo_source("""
        Point(1)={0,0,0,0.3}; Point(2)={1,0,0,0.3}; Point(3)={1,1,0,0.3}; Point(4)={0,1,0,0.3};
        Point(5)={2,0,0,0.3}; Point(6)={3,0,0,0.3}; Point(7)={3,1,0,0.3}; Point(8)={2,1,0,0.3};
        Line(1)={1,2}; Line(2)={2,3}; Line(3)={3,4}; Line(4)={4,1};
        Line(5)={5,6}; Line(6)={6,7}; Line(7)={7,8}; Line(8)={8,5};
        Curve Loop(1)={1,2,3,4}; Plane Surface(1)={1};
        Curve Loop(2)={5,6,7,8}; Plane Surface(2)={2};
        Periodic Surface {2} = {1} Translate {2,0,0};
        Recombine Surface{1,2};
        """)
    m=built.model
    parts=[(t,mesh_model_surface(m,t)) for t in (1,2)]
    @test all(part->last(part) isa Tessella.Elements.MixedMesh,parts)
    mixed=model_to_mixed(m,parts)
    @test Tessella.validate(mixed).ok
    pairs(dim)=sort!([(Int(l.slave_entity),Int(l.master_entity))
                      for l in mixed.periodic_links if l.dim==dim])
    @test pairs(0)==[(5,1),(6,2),(7,3),(8,4)]
    @test pairs(1)==[(5,1),(6,2),(7,3),(8,4)]
    @test pairs(2)==[(2,1)]
    surface=only(l for l in mixed.periodic_links if l.dim==2)
    owned=count(owner->owner==(2,Int32(2)),mixed.entity_data.node_entities)
    @test length(surface.slave_nodes)>=owned>0
    for link in mixed.periodic_links, (s,q) in zip(link.slave_nodes,link.master_nodes)
        @test mixed.coords[:,s]≈mixed.coords[:,q].+[2.0,0.0,0.0] atol=1e-12
    end
end

# Facing of a surface mesh: counts of triangles winding +z and -z.
function _z_facing(mesh)
    cells=mesh isa Tessella.Mesh ? mesh.tris :
        only(block.nodes for block in mesh.blocks
             if block isa Tessella.Elements.ElementBlock && block.msh==2)
    up=down=0
    for cell in axes(cells,2)
        a,b,c=(mesh.coords[:,cells[k,cell]] for k in 1:3)
        z=(b[1]-a[1])*(c[2]-a[2])-(b[2]-a[2])*(c[1]-a[1])
        z>0 ? (up+=1) : (down+=1)
    end
    return up,down
end

# A periodic slave copies its master's cells: upstream copyMesh keeps their
# order, so a mirrored transform turns the copy against the slave's geometry,
# and orientMeshGFace leaves the slave's winding alone but applies each
# face's own Reverse after the copy — the master's Reverse does not reach the
# slave. The direct `mesh_model_surface` flipped mirrored copies and ignored
# both Reverse flags. Gmsh 4.15.2 facings (x-translation / x-mirror, with
# Reverse on the master, the slave, or both) are the table below.
@testset "direct periodic slave copies keep the master's cell order" begin
    function slave_facing(mirror,reverse_master,reverse_slave)
        affine=mirror ? "Affine {-1,0,0,3, 0,1,0,0, 0,0,1,0, 0,0,0,1}" :
                        "Translate {2,0,0}"
        built=_execute_geo_source("""
            Point(1)={0,0,0,0.3}; Point(2)={1,0,0,0.3}; Point(3)={1,1,0,0.3}; Point(4)={0,1,0,0.3};
            Point(5)={2,0,0,0.3}; Point(6)={3,0,0,0.3}; Point(7)={3,1,0,0.3}; Point(8)={2,1,0,0.3};
            Line(1)={1,2}; Line(2)={2,3}; Line(3)={3,4}; Line(4)={4,1};
            Line(5)={5,6}; Line(6)={6,7}; Line(7)={7,8}; Line(8)={8,5};
            Curve Loop(1)={1,2,3,4}; Plane Surface(1)={1};
            Curve Loop(2)={5,6,7,8}; Plane Surface(2)={2};
            Periodic Surface {2} = {1} $affine;
            $(reverse_master ? "Reverse Surface{1};" : "")
            $(reverse_slave ? "Reverse Surface{2};" : "")
            """)
        master=_z_facing(mesh_model_surface(built.model,1))
        slave=_z_facing(mesh_model_surface(built.model,2))
        return master,slave
    end
    for mirror in (false,true),reverse_master in (false,true),
            reverse_slave in (false,true)
        master,slave=slave_facing(mirror,reverse_master,reverse_slave)
        # Gmsh 4.15.2: the master faces +z unless reversed; the slave faces
        # +z iff exactly one of (mirror, slave Reverse) holds.
        @test (master[1]>0)==(master[2]==0)==!reverse_master
        @test (slave[1]>0)==(slave[2]==0)==!xor(mirror,reverse_slave)
        @test sum(slave)==sum(master)
    end
end

# Upstream sets a vertex's mesh master in every `GEdge::setMeshMaster` call
# on a curve it bounds, so the curve relation installed last on a vertex
# names its master. Tessella chose a spanning-forest parent instead: on an
# OCC box made periodic in x, y and z (in that order) Points 3..8 took
# 1,_,1,_,5,4 where Gmsh 4.15.2 gives 4,2,6,2,8,6. Gmsh's masters and the
# translation each vertex reports, per declaration order, are below.
@testset "periodic vertex masters follow the last curve relation" begin
    G=Tessella.gmsh
    gmsh=Dict(
        "xyz"=>([2,2,4,2,6,2,8,6],
                Dict(1=>(0,0,1),3=>(0,0,1),4=>(0,1,0),5=>(0,0,1),
                     6=>(1,0,0),7=>(0,0,1),8=>(0,1,0))),
        "yxz"=>([2,2,4,2,6,2,8,4],
                Dict(1=>(0,0,1),3=>(0,0,1),4=>(0,1,0),5=>(0,0,1),
                     6=>(1,0,0),7=>(0,0,1),8=>(1,0,0))),
        "zyx"=>([2,2,1,2,1,2,3,4],
                Dict(1=>(0,0,1),3=>(0,1,0),4=>(0,1,0),5=>(1,0,0),
                     6=>(1,0,0),7=>(1,0,0),8=>(1,0,0))))
    for (order,(masters,shifts)) in gmsh
        G.initialize()
        try
            G.option.set_number("General.Terminal",0)
            G.model.add("box");G.model.occ.add_box(0,0,0,1,1,1)
            G.model.occ.synchronize()
            face_at(axis,value)=first(t for (_,t) in G.model.get_entities(2)
                if abs(G.model.occ.get_center_of_mass(2,t)[axis]-value)<1e-9)
            for direction in order
                axis=findfirst(==(direction),"xyz")
                d=zeros(3);d[axis]=1
                G.model.mesh.set_periodic(2,[face_at(axis,1)],[face_at(axis,0)],
                    [1,0,0,d[1], 0,1,0,d[2], 0,0,1,d[3], 0,0,0,1])
            end
            @test G.model.mesh.get_periodic(0,collect(1:8))==masters
            G.option.set_number("Mesh.MeshSizeMax",0.5)
            G.model.mesh.generate(3)
            @test G.model.mesh.get_periodic(0,collect(1:8))==masters
            for point in 1:8
                link=G.model.mesh.get_periodic_nodes(0,point)
                @test link.master_entity==masters[point]
                if haskey(shifts,point)
                    @test Tuple(link.affine[[4,8,12]])==Float64.(shifts[point])
                    @test length(link.slave_nodes)==length(link.master_nodes)==1
                    @test first(G.model.mesh.get_node(only(link.slave_nodes)))≈
                          first(G.model.mesh.get_node(only(link.master_nodes))).+
                          collect(shifts[point])
                else
                    @test isempty(link.slave_nodes) && isempty(link.affine)
                end
            end
        finally
            G.finalize()
        end
    end
end

# A curve relation between curves of two different surfaces needs no partner
# on the surface being meshed: the 1-D producer copies the slave's
# discretization from its master, and a slave's nodes evaluate through it,
# exactly as for a relation a periodic surface induces. Meshing threw
# "relation has only one entity on Surface[1]" for a declared one, so
# `generate` failed where Gmsh 4.15.2 meshes: two OCC rectangles with
# `Periodic Curve {7} = {-1}` (Curve 7 <- 1, 8 node pairs, no affine, slave
# (3,1,0) paired with master (0,0,0)) and a cube with `Periodic Curve {3} =
# {1} Translate {0,1,0}` (Point 3 <- 2, Point 4 <- 1, Curve 3 <- 1; its
# surfaces mesh — the explicit-volume fill rejects independent curve
# relations separately).
@testset "a curve relation across surfaces meshes surface by surface" begin
    rectangles="""
        SetFactory("OpenCASCADE");
        Mesh.MeshSizeMax = 0.3;
        Rectangle(1) = {0,0,0,2,1};
        Rectangle(2) = {3,0,0,2,1};
        Periodic Curve {7} = {-1};
        """
    G=Tessella.gmsh
    path=joinpath(mktempdir(),"rectangles.geo");write(path,rectangles)
    G.initialize()
    try
        G.option.set_number("General.Terminal",0)
        G.open(path);G.model.mesh.generate(2)
        link=G.model.mesh.get_periodic_nodes(1,7)
        @test link.master_entity==1 && isempty(link.affine)
        @test length(link.slave_nodes)==length(link.master_nodes)==8
        for (s,q) in zip(link.slave_nodes,link.master_nodes)
            @test first(G.model.mesh.get_node(s))≈
                  first(G.model.mesh.get_node(q)).+[3.0,1.0,0.0] atol=1e-12
        end
    finally
        G.finalize()
    end
    built=_execute_geo_source(rectangles)
    first_part=mesh_model_surface(built.model,1)
    # The single-surface classified projection serializes the surface's
    # relations, so it still needs both curves.
    @test_throws ArgumentError model_to_mixed(built.model,first_part,1)
    mixed=model_to_mixed(built.model,[(1,first_part),
                                     (2,mesh_model_surface(built.model,2))])
    curve=only(l for l in mixed.periodic_links if l.dim==1)
    @test (Int(curve.slave_entity),Int(curve.master_entity))==(7,1)
    @test curve.affine===nothing
    @test length(curve.slave_nodes)==length(curve.master_nodes)>2
    for (s,q) in zip(curve.slave_nodes,curve.master_nodes)
        @test mixed.coords[:,s]≈mixed.coords[:,q].+[3.0,1.0,0.0] atol=1e-12
    end
    cube="""
        Point(1)={0,0,0,0.5}; Point(2)={1,0,0,0.5}; Point(3)={1,1,0,0.5}; Point(4)={0,1,0,0.5};
        Point(5)={0,0,1,0.5}; Point(6)={1,0,1,0.5}; Point(7)={1,1,1,0.5}; Point(8)={0,1,1,0.5};
        Line(1)={1,2}; Line(2)={2,3}; Line(3)={3,4}; Line(4)={4,1};
        Line(5)={5,6}; Line(6)={6,7}; Line(7)={7,8}; Line(8)={8,5};
        Line(9)={1,5}; Line(10)={2,6}; Line(11)={3,7}; Line(12)={4,8};
        Curve Loop(1)={1,2,3,4}; Plane Surface(1)={1};
        Curve Loop(2)={5,6,7,8}; Plane Surface(2)={2};
        Curve Loop(3)={1,10,-5,-9}; Plane Surface(3)={3};
        Curve Loop(4)={2,11,-6,-10}; Plane Surface(4)={4};
        Curve Loop(5)={3,12,-7,-11}; Plane Surface(5)={5};
        Curve Loop(6)={4,9,-8,-12}; Plane Surface(6)={6};
        Surface Loop(1)={1,2,3,4,5,6}; Volume(1)={1};
        Periodic Curve {3} = {1} Translate {0,1,0};
        """
    path=joinpath(mktempdir(),"cube.geo");write(path,cube)
    G.initialize()
    try
        G.option.set_number("General.Terminal",0)
        G.open(path);G.model.mesh.generate(2)
        @test G.model.mesh.get_periodic(1,[3])==[1]
        @test G.model.mesh.get_periodic(0,[3,4])==[2,1]
        link=G.model.mesh.get_periodic_nodes(1,3)
        @test !isempty(link.slave_nodes)
        # Within the relation's certified coordinate tolerance: the native
        # copy lands ~1e-12 off the exact translate here (Gmsh copies
        # bitwise) — a 1-D grading matter, not this projection's.
        for (s,q) in zip(link.slave_nodes,link.master_nodes)
            @test first(G.model.mesh.get_node(s))≈
                  first(G.model.mesh.get_node(q)).+[0.0,1.0,0.0] atol=1e-9
        end
    finally
        G.finalize()
    end
end

# Projections serialize each periodic slave entity's stored master. The merged
# surface projection appended every part's own links next to its own and
# resolved the masters of the surface-induced pairs through a spanning
# forest: a 2x2 tiling made periodic by three Surface relations threw
# "duplicate periodic slave entity (0, 2)". Masters are Gmsh 4.15.2's
# (getPeriodic after generate(2)).
@testset "merged projection serializes the stored periodic masters once" begin
    grid="""
        Point(1)={0,0,0,0.25}; Point(2)={1,0,0,0.25}; Point(3)={2,0,0,0.25};
        Point(4)={0,1,0,0.25}; Point(5)={1,1,0,0.25}; Point(6)={2,1,0,0.25};
        Point(7)={0,2,0,0.25}; Point(8)={1,2,0,0.25}; Point(9)={2,2,0,0.25};
        Line(1)={1,2}; Line(2)={2,3}; Line(3)={4,5}; Line(4)={5,6}; Line(5)={7,8}; Line(6)={8,9};
        Line(7)={1,4}; Line(8)={4,7}; Line(9)={2,5}; Line(10)={5,8}; Line(11)={3,6}; Line(12)={6,9};
        Curve Loop(1)={1,9,-3,-7}; Plane Surface(1)={1};
        Curve Loop(2)={2,11,-4,-9}; Plane Surface(2)={2};
        Curve Loop(3)={3,10,-5,-8}; Plane Surface(3)={3};
        Curve Loop(4)={4,12,-6,-10}; Plane Surface(4)={4};
        Periodic Surface {2} = {1} Translate {1,0,0};
        Periodic Surface {3} = {1} Translate {0,1,0};
        Periodic Surface {4} = {1} Translate {1,1,0};
        """
    model=_execute_geo_source(grid).model
    mixed=model_to_mixed(model,[(t,mesh_model_surface(model,t)) for t in 1:4])
    masters(mesh,d)=sort!([(Int(l.slave_entity),Int(l.master_entity))
                           for l in mesh.periodic_links if l.dim==d])
    @test masters(mixed,0)==[(2,1),(3,2),(4,1),(5,1),(6,2),(7,4),(8,4),(9,5)]
    @test masters(mixed,1)==[(2,1),(3,1),(4,1),(5,3),(6,3),(8,7),(9,7),
                             (10,7),(11,9),(12,9)]
    @test masters(mixed,2)==[(2,1),(3,1),(4,1)]
    # Every node pair is the link's translation of its master.
    for link in mixed.periodic_links
        @test !isempty(link.slave_nodes)
        a=link.affine
        for (s,q) in zip(link.slave_nodes,link.master_nodes)
            @test mixed.coords[:,s]≈mixed.coords[:,q].+[a[4],a[8],a[12]] atol=1e-9
        end
    end
end

# An explicit Volume refused a Curve relation no Surface induces ("supports
# planar periodic surfaces but not independent periodic curves"); the curve
# copy its boundary faces carry already enforces it. Gmsh 4.15.2 meshes the
# cube in 3-D (45 nodes) and serializes (0,3<-2), (0,4<-1), (1,3<-1).
@testset "a Volume carries an independent periodic Curve relation" begin
    cube="""
        Point(1)={0,0,0,0.5}; Point(2)={1,0,0,0.5}; Point(3)={1,1,0,0.5}; Point(4)={0,1,0,0.5};
        Point(5)={0,0,1,0.5}; Point(6)={1,0,1,0.5}; Point(7)={1,1,1,0.5}; Point(8)={0,1,1,0.5};
        Line(1)={1,2}; Line(2)={2,3}; Line(3)={3,4}; Line(4)={4,1};
        Line(5)={5,6}; Line(6)={6,7}; Line(7)={7,8}; Line(8)={8,5};
        Line(9)={1,5}; Line(10)={2,6}; Line(11)={3,7}; Line(12)={4,8};
        Curve Loop(1)={1,2,3,4}; Plane Surface(1)={1};
        Curve Loop(2)={5,6,7,8}; Plane Surface(2)={2};
        Curve Loop(3)={1,10,-5,-9}; Plane Surface(3)={3};
        Curve Loop(4)={2,11,-6,-10}; Plane Surface(4)={4};
        Curve Loop(5)={3,12,-7,-11}; Plane Surface(5)={5};
        Curve Loop(6)={4,9,-8,-12}; Plane Surface(6)={6};
        Surface Loop(1)={1,2,3,4,5,6}; Volume(1)={1};
        Periodic Curve {3} = {1} Translate {0,1,0};
        """
    model=_execute_geo_source(cube).model
    volume=model_to_mixed(model,mesh_model_volume(model,1),3,1)
    @test sort!([(l.dim,Int(l.slave_entity),Int(l.master_entity),length(l.slave_nodes))
                 for l in volume.periodic_links])==[(0,3,2,1),(0,4,1,1),(1,3,1,3)]
    path=joinpath(mktempdir(),"cube.geo");write(path,cube)
    G=Tessella.gmsh
    G.initialize()
    try
        G.option.set_number("General.Terminal",0)
        G.open(path);G.model.mesh.generate(3)
        @test length(G.model.mesh.get_nodes()[1])==45        # Gmsh 4.15.2
        @test G.model.mesh.get_periodic(1,[3])==[1]
        @test G.model.mesh.get_periodic(0,[3,4])==[2,1]
        @test length(G.model.mesh.get_periodic_nodes(1,3).slave_nodes)==3
    finally
        G.finalize()
    end
end

# Counts coordinate reads: the pairing of a periodic face's nodes searched
# along x only, so a face normal to x compared every master with every slave.
struct _CountedCoordinates <: AbstractMatrix{Float64}
    data::Matrix{Float64}
    reads::Base.RefValue{Int}
end
Base.size(c::_CountedCoordinates)=size(c.data)
Base.getindex(c::_CountedCoordinates,i::Int,j::Int)=(c.reads[]+=1;c.data[i,j])

@testset "periodic node pairing searches along the face, not its normal" begin
    n=2000
    for axis in 1:3
        coordinates=zeros(3,2n)
        for index in 1:n
            # a deterministic scatter over the face, no two points alike
            first_value=mod(index*0.6180339887498949,1.0)
            second_value=mod(index*0.4142135623730951,1.0)
            others=[k for k in 1:3 if k!=axis]
            coordinates[others[1],index]=first_value
            coordinates[others[2],index]=second_value
            coordinates[:,n+index]=coordinates[:,index]
            coordinates[axis,n+index]+=1.0
        end
        shift=ntuple(k->k==axis ? 1.0 : 0.0,3)
        affine=(1.0,0.0,0.0,shift[1],0.0,1.0,0.0,shift[2],
                0.0,0.0,1.0,shift[3],0.0,0.0,0.0,1.0)
        constraint=ModelPeriodicConstraint(2,Int32(2),Int32(1),affine,false,1e-12)
        mesh=(coords=_CountedCoordinates(coordinates,Ref(0)),)
        pairs=Tessella.Model._model_affine_node_pairs(GeoModel(),mesh,constraint,
            1:n,n+1:2n,"test")
        @test pairs.slave_nodes==pairs.master_nodes.+n
        @test mesh.coords.reads[]<=100n
    end
end

@testset "a direct Volume welds a periodic face to its slave Curves" begin
    # Gmsh 4.15.2: 45 nodes and 100 tetrahedra. The 1-D pass places the nodes
    # of a slave Curve at the inverse of the transformed master nodes, a
    # rounding away from the master's parameters; the copied face took the
    # transformed master coordinates and no longer met its neighbours.
    path=tempname()*".geo"
    write(path,"""
        Point(1)={0,0,0,0.5}; Point(2)={1,0,0,0.5}; Point(3)={1,1,0,0.5}; Point(4)={0,1,0,0.5};
        Point(5)={0,0,1,0.5}; Point(6)={1,0,1,0.5}; Point(7)={1,1,1,0.5}; Point(8)={0,1,1,0.5};
        Line(1)={1,2}; Line(2)={2,3}; Line(3)={3,4}; Line(4)={4,1};
        Line(5)={5,6}; Line(6)={6,7}; Line(7)={7,8}; Line(8)={8,5};
        Line(9)={1,5}; Line(10)={2,6}; Line(11)={3,7}; Line(12)={4,8};
        Curve Loop(1)={1,2,3,4}; Plane Surface(1)={1};
        Curve Loop(2)={5,6,7,8}; Plane Surface(2)={2};
        Curve Loop(3)={1,10,-5,-9}; Plane Surface(3)={3};
        Curve Loop(4)={2,11,-6,-10}; Plane Surface(4)={4};
        Curve Loop(5)={3,12,-7,-11}; Plane Surface(5)={5};
        Curve Loop(6)={4,9,-8,-12}; Plane Surface(6)={6};
        Surface Loop(1)={1,2,3,4,5,6}; Volume(1)={1};
        Periodic Surface {4} = {6} Translate {1,0,0};
        """)
    model=execute_geo(path).model
    volume=mesh_model_volume(model,1)
    @test nnodes(volume)==45
    @test size(volume.tets,2)==100
end

@testset "merged faces of a periodic shell share the slave Curves' nodes" begin
    # The faces around periodic Surface 4 carry the nodes of its Curves at the
    # Curves' own points, the copy at the transformed master nodes: the merge
    # kept both (47 nodes for this cube) and left the shell open along them.
    source="""
        Point(1)={0,0,0,0.5}; Point(2)={1,0,0,0.5}; Point(3)={1,1,0,0.5}; Point(4)={0,1,0,0.5};
        Point(5)={0,0,1,0.5}; Point(6)={1,0,1,0.5}; Point(7)={1,1,1,0.5}; Point(8)={0,1,1,0.5};
        Line(1)={1,2}; Line(2)={2,3}; Line(3)={3,4}; Line(4)={4,1};
        Line(5)={5,6}; Line(6)={6,7}; Line(7)={7,8}; Line(8)={8,5};
        Line(9)={1,5}; Line(10)={2,6}; Line(11)={3,7}; Line(12)={4,8};
        Curve Loop(1)={1,2,3,4}; Plane Surface(1)={1};
        Curve Loop(2)={5,6,7,8}; Plane Surface(2)={2};
        Curve Loop(3)={1,10,-5,-9}; Plane Surface(3)={3};
        Curve Loop(4)={2,11,-6,-10}; Plane Surface(4)={4};
        Curve Loop(5)={3,12,-7,-11}; Plane Surface(5)={5};
        Curve Loop(6)={4,9,-8,-12}; Plane Surface(6)={6};
        """
    for (periodic,order) in ("Periodic Surface {4} = {6} Translate {1,0,0};"=>1:6,
                             "Periodic Surface {4} = {6} Translate {1,0,0};"=>[4,3,5,2,1,6],
                             "Periodic Surface {2} = {1} Translate {0,0,1};"=>1:6)
        path=tempname()*".geo";write(path,source*periodic)
        model=execute_geo(path).model
        mixed=model_to_mixed(model,[(s,mesh_model_surface(model,s)) for s in order])
        @test validate(mixed).ok
        edges=Dict{NTuple{2,Int32},Int}()
        triangles=reduce(hcat,[b.nodes for b in mixed.blocks if b.msh==2])
        for column in axes(triangles,2), (a,b) in ((1,2),(2,3),(3,1))
            edge=minmax(triangles[a,column],triangles[b,column])
            edges[edge]=get(edges,edge,0)+1
        end
        @test nnodes(mixed)==44
        @test all(==(2),values(edges))
    end
end

@testset "the periodic faces of a shell mesh in any call order" begin
    # Meshing one of the two periodic faces of a fresh model first stopped
    # with "retained periodic master has ambiguous vertex identity": the
    # Curve pass reached a slave Curve before its master's stored nodes were
    # in the plan.
    source="""
        Point(1)={0,0,0,0.5}; Point(2)={1,0,0,0.5}; Point(3)={1,1,0,0.5}; Point(4)={0,1,0,0.5};
        Point(5)={0,0,1,0.5}; Point(6)={1,0,1,0.5}; Point(7)={1,1,1,0.5}; Point(8)={0,1,1,0.5};
        Line(1)={1,2}; Line(2)={2,3}; Line(3)={3,4}; Line(4)={4,1};
        Line(5)={5,6}; Line(6)={6,7}; Line(7)={7,8}; Line(8)={8,5};
        Line(9)={1,5}; Line(10)={2,6}; Line(11)={3,7}; Line(12)={4,8};
        Curve Loop(1)={1,2,3,4}; Plane Surface(1)={1};
        Curve Loop(2)={5,6,7,8}; Plane Surface(2)={2};
        Curve Loop(3)={1,10,-5,-9}; Plane Surface(3)={3};
        Curve Loop(4)={2,11,-6,-10}; Plane Surface(4)={4};
        Curve Loop(5)={3,12,-7,-11}; Plane Surface(5)={5};
        Curve Loop(6)={4,9,-8,-12}; Plane Surface(6)={6};
        Periodic Surface {4} = {6} Translate {1,0,0};
        """
    path=tempname()*".geo";write(path,source)
    for order in ([1,2,3,4,5,6],[4,3,5,2,1,6],[6,4,5,1,2,3],[5,4,3,6,2,1])
        model=execute_geo(path).model
        @test all(surface->ntris(mesh_model_surface(model,surface))==14,order)
    end
end

end
