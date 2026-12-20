# A STEP product assembly imported through the OpenCASCADE route places one
# solid per usage path, as Gmsh 4.15.2's STEP reader does. Tessella imported
# each part once at its own origin: examples/boolean/as1-tu-203.stp
# (step_assembly.geo) gave 5 volumes where Gmsh has 18 (84/126/53/5 entities
# against 236/354/160/18), so its -3 mesh had 8071 nodes instead of ~10700.
# Here the box fixture becomes a part used twice: translated by (5,0,0), and
# turned a quarter about z then moved to (0,3,1). Gmsh: 16/24/12/2 entities,
# bounding boxes [5,0,0,6,1,1] and [-1,3,1,0,4,2], names
# "Shapes/asm/BOX::1/<part>" and "Shapes/asm/BOX::2/<part>".
module ApiOccStepAssemblyTest
using Test, Tessella

const A = Tessella.API

@testset "STEP whole sphere bounded by one pole vertex" begin
    # Gmsh 4.15.2 with OCC 7.8 writes a single pole, without seam edges.
    source=replace(read(joinpath(@__DIR__,"..","fixtures","brep_occ_sphere.step"),String),
        "FACE_OUTER_BOUND('',#19,.T.)"=>"FACE_BOUND('',#19,.T.)",
        "EDGE_LOOP('',(#20,#49,#71,#72))"=>"VERTEX_LOOP('',#22)",
        "#25 = CARTESIAN_POINT('',(0.,0.,-2.5))"=>"#25 = CARTESIAN_POINT('',(2.,3.,1.5))",
        "#33 = CARTESIAN_POINT('',(0.,0.,0.))"=>"#33 = CARTESIAN_POINT('',(2.,3.,4.))")
    occ=A.model.occ
    A.initialize()
    try
        A.option("General.Terminal",0)
        mktempdir() do dir
            path=joinpath(dir,"pole.step")
            turned=replace(source,"(2.,3.,1.5)"=>"(2.,5.5,4.)",
                "#34 = DIRECTION('',(0.,0.,1.))"=>"#34 = DIRECTION('',(0.,1.,0.))",
                "SI_UNIT(.MILLI.,.METRE.)"=>"SI_UNIT(.CENTI.,.METRE.)")
            for (data,scale,axis) in ((source,1.,[0.,0.,1.]),(turned,10.,[0.,1.,0.]))
                A.clear()
                write(path,data)
                center=[2.,3.,4.].*scale
                radius=2.5scale
                mesh=import_step(path;fill=false)
                @test validate(mesh).ok
                @test all(p->sum(abs2,p-center)≈radius^2,eachcol(mesh.coords))
                shape=only(occ.import_shapes(path))
                occ.synchronize()
                @test shape==(3,1)
                @test occ.get_mass(shape...)≈4π*radius^3/3
                @test collect(occ.get_center_of_mass(shape...))≈center
                poles=[A.model.get_value(0,t,Float64[]) for (_,t) in A.model.get_entities(0)]
                @test length(poles)==2
                @test all(sign->any(p->p≈center+sign*radius*axis,poles),(-1,1))
            end
            before=occ.get_entities()
            for replacement in ("(2.,3.,1.5)"=>"(2.,3.,1.6)",
                                "(2.,3.,1.5)"=>"(2.,0.5,4.)",
                                "VERTEX_LOOP('',#22)"=>"VERTEX_LOOP('',#25)",
                                "VERTEX_LOOP('',#22)"=>"VERTEX_LOOP('',#9999)",
                                "VERTEX_LOOP('',#22)"=>"VERTEX_LOOP('',#22,#23)",
                                "SPHERICAL_SURFACE('',#32,2.5)"=>"SPHERICAL_SURFACE('',#32,-2.5)",
                                "('',(#18),#31,.T.)"=>"('',(#18,#18),#31,.T.)",
                                "CLOSED_SHELL('',(#17))"=>"CLOSED_SHELL('',(#17,#17))")
                broken=replace(source,replacement)
                @test broken!=source
                write(path,broken)
                @test_throws ArgumentError import_step(path;fill=false)
                @test_throws ArgumentError occ.import_shapes(path)
                @test occ.get_entities()==before
            end
        end
    finally
        A.finalize()
    end
end

@testset "OCC imports STEP model lengths in millimetres" begin
    fixtures=joinpath(@__DIR__,"..","fixtures")
    occ=A.model.occ
    A.initialize()
    try
        A.option("General.Terminal",0)
        for (name,side) in (("inch",25.4),("metre",1000.),("yard",914.4),
                            ("angular_prefix",1.),("uncertainty_alias",1.))
            box=only(occ.import_shapes(joinpath(fixtures,"brep_unit_$name.step")))
            occ.synchronize()
            @test collect(A.model.get_bounding_box(box...))≈[0,0,0,side,side,side]
            @test occ.get_mass(box...)≈side^3
        end
        mktempdir() do dir
            for (name,bounds,mass) in (("cylinder",[-10,-10,0,10,10,40],4000π),
                                       ("surface_sheet",[2.5,2.5,5,7.5,7.5,5],25.))
                path=joinpath(dir,"centimetres.step")
                source=read(joinpath(fixtures,"brep_occ_$name.step"),String)
                # The cylinder uses the default +z axis and an explicit X
                # direction. Dropping the empty axis slot turned it onto X.
                source=replace(source,"#38 = AXIS2_PLACEMENT_3D('',#12,#13,#14)"=>
                    "#38 = AXIS2_PLACEMENT_3D('',#12,\$,#14)")
                write(path,replace(source,"SI_UNIT(.MILLI.,.METRE.)"=>"SI_UNIT(.CENTI.,.METRE.)"))
                shape=only(occ.import_shapes(path))
                occ.synchronize()
                @test collect(A.model.get_bounding_box(shape...))≈bounds
                @test occ.get_mass(shape...)≈mass
            end
            # Lengths in centimetres and the semi-angle in milliradians.
            # The two radii should still be exactly 20 and 10 millimetres.
            path=joinpath(dir,"frustum.step")
            source=read(joinpath(fixtures,"brep_occ_frustum.step"),String)
            write(path,replace(source,
                "SI_UNIT(.MILLI.,.METRE.)"=>"SI_UNIT(.CENTI.,.METRE.)",
                "SI_UNIT(\$,.RADIAN.)"=>"SI_UNIT(.MILLI.,.RADIAN.)",
                "-0.32175055439664219"=>"-321.75055439664219"))
            shape=only(occ.import_shapes(path))
            occ.synchronize()
            faces=A.model.get_boundary([shape],false,false)
            cone=A._with_model(m->only(g for (_,tag) in faces
                for g in (m.surface_geometry[tag],) if g.occ===:cone))
            @test [cone.r1,cone.r2,cone.height]≈[20.,10.,30.]
        end
    finally
        A.finalize()
    end
end

@testset "OCC STEP assembly instances (Gmsh 4.15.2)" begin
    box = read(joinpath(@__DIR__, "..", "fixtures", "brep_occ_box.step"), String)
    extra = """
        #9001 = PRODUCT('asm','asm','',(#8));
        #9002 = PRODUCT_DEFINITION_FORMATION('','',#9001);
        #9003 = PRODUCT_DEFINITION('design','',#9002,#9);
        #9010 = CARTESIAN_POINT('',(0.,0.,0.));
        #9011 = DIRECTION('',(0.,0.,1.));
        #9012 = DIRECTION('',(1.,0.,0.));
        #9013 = AXIS2_PLACEMENT_3D('',#9010,#9011,#9012);
        #9014 = CARTESIAN_POINT('',(5.,0.,0.));
        #9015 = AXIS2_PLACEMENT_3D('',#9014,#9011,#9012);
        #9016 = CARTESIAN_POINT('',(0.,3.,1.));
        #9018 = DIRECTION('',(0.,1.,0.));
        #9017 = AXIS2_PLACEMENT_3D('',#9016,#9011,#9018);
        #9020 = SHAPE_REPRESENTATION('',(#9013,#9015,#9017),#345);
        #9030 = SHAPE_DEFINITION_REPRESENTATION(#9031,#9020);
        #9031 = PRODUCT_DEFINITION_SHAPE('','',#9003);
        #9021 = NEXT_ASSEMBLY_USAGE_OCCURRENCE('BOX::1','','BOX::1',#9003,#5,\$);
        #9022 = PRODUCT_DEFINITION_SHAPE('','',#9021);
        #9023 = ITEM_DEFINED_TRANSFORMATION('','',#11,#9015);
        #9024 = ( REPRESENTATION_RELATIONSHIP('','',#10,#9020) REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#9023) SHAPE_REPRESENTATION_RELATIONSHIP() );
        #9025 = CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#9024,#9022);
        #9041 = NEXT_ASSEMBLY_USAGE_OCCURRENCE('BOX::2','','BOX::2',#9003,#5,\$);
        #9042 = PRODUCT_DEFINITION_SHAPE('','',#9041);
        #9043 = ITEM_DEFINED_TRANSFORMATION('','',#11,#9017);
        #9044 = ( REPRESENTATION_RELATIONSHIP('','',#10,#9020) REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#9043) SHAPE_REPRESENTATION_RELATIONSHIP() );
        #9045 = CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#9044,#9042);
        """
    i = findlast("ENDSEC;", box)
    path = tempname() * ".step"
    write(path, box[1:first(i)-1] * extra * box[first(i):end])
    A.initialize()
    try
        A.option("General.Terminal", 0)
        A.merge(path)
        m = A.model
        @test [length(m.get_entities(d)) for d in 0:3] == [16, 24, 12, 2]
        @test collect(m.get_bounding_box(3, 1)) ≈ [5, 0, 0, 6, 1, 1] atol=1e-6
        @test collect(m.get_bounding_box(3, 2)) ≈ [-1, 3, 1, 0, 4, 2] atol=1e-6
        @test startswith(m.get_entity_name(3, 1), "Shapes/asm/BOX::1/")
        @test startswith(m.get_entity_name(3, 2), "Shapes/asm/BOX::2/")
        @test m.occ.get_mass(3, 2) ≈ 1 rtol=1e-12
        # Placement origins use their own representation's length unit.
        # The parent is in centimetres, the part is still in millimetres.
        # The two representations can also share an origin placement.
        extra=replace(extra,"(#9013,#9015,#9017),#345"=>
                      "(#11,#9013,#9015,#9017),#9051") * """
            #9051 = ( GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#9052)) REPRESENTATION_CONTEXT('parent','3D') );
            #9052 = ( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.CENTI.,.METRE.) );
            """
        write(path,box[1:first(i)-1]*extra*box[first(i):end])
        A.open(path)
        @test collect(m.get_bounding_box(3,1))≈[50,0,0,51,1,1] atol=1e-6
        @test collect(m.get_bounding_box(3,2))≈[-1,30,10,0,31,11] atol=1e-6
        before=m.occ.get_entities()
        for (reference,error) in (("#10,#10","cyclic STEP assembly"),
                                  ("#10,\$","lacks a representation"))
            damaged=replace(extra,"#10,#9020"=>reference)
            write(path,box[1:first(i)-1]*damaged*box[first(i):end])
            @test_throws error m.occ.import_shapes(path)
            @test m.occ.get_entities()==before
        end
        # A chain of twenty subassemblies with two uses per level would
        # materialize over two million occurrences from a small input.
        parent=9020
        for n in 1:20
            rep=10000+10n
            extra*="#$rep = SHAPE_REPRESENTATION('',(#9013,#9015),#9051);\n"
            extra*="#$(rep+1) = ( REPRESENTATION_RELATIONSHIP('','',#$parent,#$rep) REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#9023) SHAPE_REPRESENTATION_RELATIONSHIP() );\n"
            for j in (2,3)
                extra*="#$(rep+j) = CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#$(rep+1),#9022);\n"
            end
            parent=rep
        end
        write(path,box[1:first(i)-1]*extra*box[first(i):end])
        @test_throws "STEP assembly expansion" m.occ.import_shapes(path)
        @test m.occ.get_entities()==before
    finally
        A.finalize(); rm(path; force=true)
    end
end

end
