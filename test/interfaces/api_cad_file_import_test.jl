module CADFileImportChecks
using Test, Tessella
const A=Tessella.API
const M=Tessella.Model
const FIXTURES=joinpath(@__DIR__,"..","fixtures")

function native_model(path)
    model=GeoModel()
    M._model_occ_import_shapes(model,path)
    M._model_occ_synchronize!(model)
    return model
end

function state()
    return (models=A.model.list(),name=A.model.get_current(),file=A.model.get_file_name(),
        entities=A.model.get_entities(),nodes=A.mesh.get_nodes(),cells=A.mesh.get_elements(),
        views=A.view.get_tags(),fields=Dict(tag=>(spec.kind,copy(spec.options),copy(spec.order))
            for (tag,spec) in A.FIELD_SPECS[]),background=A.BACKGROUND_FIELD[],
        node_max=A.NODE_TAG_MAX[],cell_max=A.ELEMENT_TAG_MAX[],
        context=A.NATIVE_CONTEXT_LC[],forced=A.NATIVE_CONTEXT_FORCED_BBOX[])
end

function malformed_step(directory)
    source=read(joinpath(FIXTURES,"brep_occ_box.step"),String)
    position=findlast("ENDSEC;",source).start
    path=joinpath(directory,"partially valid.step")
    write(path,source[1:prevind(source,position)]*
        "\n#999999=MANIFOLD_SOLID_BREP('broken',#888888);\n"*source[position:end])
    return path
end

@testset "STEP and IGES open publish actual native CAD models" begin
    for name in ("brep_occ_box.step","brep_occ_box.igs")
        path=joinpath(FIXTURES,name)
        expected=native_model(path)
        A.initialize()
        try
            A.option("General.Terminal",0)
            A.model.get_current()
            initial=A.MODEL_SLOTS[A._current_slot_index_locked()]
            @test A.open(path)===nothing
            @test A.MODEL_SLOTS[A._current_slot_index_locked()]===initial
            @test length(A.model.list())==1
            @test A.model.get_current()==splitext(name)[1]
            @test A.model.get_file_name()==path
            @test A.model.get_entities()==M.model_entities(expected)
            @test collect(A.model.get_bounding_box(-1,-1))≈collect(M.model_bounding_box(expected,-1,-1))
            @test isempty(first(A.mesh.get_nodes()))
            @test all(A.model.get_type(d,t)!="Discrete surface" for (d,t) in A.model.get_entities(2))
            if endswith(name,".step")
                A.option("Mesh.Algorithm",6)
                A.option("Mesh.MeshSizeMin",.75);A.option("Mesh.MeshSizeMax",.75)
                A.mesh.generate(1)
                @test !isempty(first(A.mesh.get_nodes()))
                @test !isempty(first(A.mesh.get_elements(1)))
            end
            curve=first(A.model.get_entities(1))[2]
            lower,upper=A.model.get_parametrization_bounds(1,curve)
            parameter=(only(lower)+only(upper))/2
            value=A.model.get_value(1,curve,[parameter])
            bounds=collect(A.model.get_bounding_box(-1,-1))
            roots=A.model.get_entities(3)
            isempty(roots) && (roots=A.model.get_entities(2))
            A.model.occ.translate(roots,2.,3.,4.)
            A.model.occ.synchronize()
            # Gmsh 4.15.2 rebinds the faces of the IGES box one at a time:
            # their curves come back as 25-48, the first one first
            moved=first(A.model.get_entities(1))[2]
            @test moved==(endswith(name,".igs") ? 25 : curve)
            @test A.model.get_value(1,moved,[parameter])≈value+[2.,3.,4.]
            @test collect(A.model.get_bounding_box(-1,-1))≈bounds+[2.,3.,4.,2.,3.,4.] atol=1e-6
        finally
            A.finalize()
        end
    end
end

@testset "CAD merge retains the current mesh, fields and view owners" begin
    mktempdir() do directory
        broken=malformed_step(directory)
        for name in ("brep_occ_box.step","brep_occ_box.igs")
            A.initialize()
            try
                A.option("General.Terminal",0)
                A.model.add("kept CAD session");A.model.set_file_name("kept-associated.msh")
                A.model.add_discrete_entity(1,99)
                A.mesh.add_nodes(1,99,[501,502],[5.,0.,0.,6.,0.,0.])
                A.mesh.add_elements_by_type(99,1,[901],[501,502])
                held=A.view.add("retained source")
                A.view.add_model_data(held,0,"kept CAD session","NodeData",[501],[[7.25]])
                view=A.SESSION_VIEWS[held]
                slot=A.MODEL_SLOTS[A._current_slot_index_locked()]
                field=A.mesh.field.add("MathEval",701)
                A.mesh.field.set_string(field,"F","0.25")
                A.mesh.field.set_as_background_mesh(field)
                before=state();data=A.view.get_model_data(held,0)
                A.NATIVE_CONTEXT_FORCED_BBOX[]=true;A.NATIVE_CONTEXT_LC[]=123.
                @test A.merge(joinpath(FIXTURES,name))===nothing
                @test A.MODEL_SLOTS[A._current_slot_index_locked()]===slot
                @test A.model.get_current()==before.name && A.model.get_file_name()==before.file
                @test A.mesh.get_nodes()==before.nodes && A.mesh.get_elements()==before.cells
                @test A.SESSION_VIEWS[held]===view && A.view.get_model_data(held,0)==data
                @test all(context.model_slot===slot for context in values(view.model_contexts))
                @test A.mesh.field.get_string(field,"F")=="0.25" && A.BACKGROUND_FIELD[]==field
                @test !isempty(A.model.get_entities(2)) && (1,99) in A.model.get_entities(1)
                @test A.NATIVE_CONTEXT_FORCED_BBOX[] && A.NATIVE_CONTEXT_LC[]==123.
                before=state();model=A.CURRENT[]
                for endpoint in (A.open,A.merge)
                    @test_throws Exception endpoint(broken)
                    @test isequal(state(),before)
                    @test A.CURRENT[]===model && A.MODEL_SLOTS[A._current_slot_index_locked()]===slot
                    @test A.SESSION_VIEWS[held]===view && A.view.get_model_data(held,0)==data
                end
                @test A.open(joinpath(FIXTURES,name))===nothing
                @test length(A.model.list())==length(before.models)+1
                @test A.SESSION_VIEWS[held]===view && A.view.get_model_data(held,0)==data
                A.model.set_current(before.name)
                @test A.MODEL_SLOTS[A._current_slot_index_locked()]===slot
                @test A.mesh.get_nodes()==before.nodes && A.mesh.get_elements()==before.cells
            finally
                A.finalize()
            end
        end
    end
end

@testset "CAD suffix aliases and filenames are data" begin
    mktempdir() do directory
        for (name,suffix) in (("brep_occ_box.step",".STP"),("brep_occ_box.igs",".IGES"))
            path=joinpath(directory,"native shape 台灣"*suffix)
            cp(joinpath(FIXTURES,name),path)
            A.initialize()
            try
                A.option("General.Terminal",0)
                @test A.open(path)===nothing
                @test A.model.get_current()==splitext(basename(path))[1]
                @test !isempty(A.model.get_entities(2))
            finally
                A.finalize()
            end
        end
    end
end

# Gmsh 4.15.2 gives the same colors and names, but none to solids that share a product
@testset "names and colors of a STEP file" begin
    g = Tessella.gmsh; g.initialize(); g.option.setNumber("General.Terminal", 0); occ, m = g.model.occ, g.model
    path = tempname() * ".step"
    style(n, item, rgb) = """
        #$n=COLOUR_RGB('',$rgb);
        #$(n+1)=FILL_AREA_STYLE_COLOUR('',#$n);
        #$(n+2)=FILL_AREA_STYLE('',(#$(n+1)));
        #$(n+3)=SURFACE_STYLE_FILL_AREA(#$(n+2));
        #$(n+4)=SURFACE_SIDE_STYLE('',(#$(n+3)));
        #$(n+5)=SURFACE_STYLE_USAGE(.BOTH.,#$(n+4));
        #$(n+6)=PRESENTATION_STYLE_ASSIGNMENT((#$(n+5)));
        #$(n+7)=STYLED_ITEM('',(#$(n+6)),#$item);
        """
    function colored(boxes)
        g.clear(); for x in 1:boxes; occ.addBox(2x, 0, 0, 1, 1, 1); end
        occ.synchronize(); g.write(path)
        text = read(path, String)
        ids(kind) = [match[1] for match in eachmatch(Regex("#(\\d+) *= *$kind"), text)]
        styles = join(style(9000 + 10k, id, "1.,0.6,0.") for (k, id) in enumerate(ids("MANIFOLD_SOLID_BREP")))
        write(path, replace(text, "ENDSEC;\nEND" => styles * style(9900, first(ids("ADVANCED_FACE")), "0.,1.,0.") * "ENDSEC;\nEND"))
        g.clear()
    end
    color(e...) = Int.(m.getColor(e...))
    colored(1); occ.importShapes(path); occ.synchronize()
    @test m.getEntityName(3, 1) == "Shapes/Tessella" && color(3, 1) == (255, 153, 0, 255)
    @test [color(2, t) for t in 1:6] == [(0, 255, 0, 255); fill((255, 153, 0, 255), 5)]
    # a part keeps both when it is cut, and a copy gets them where the file had the part
    occ.fragment([(3, 1)], [(0, occ.addPoint(2.5, 0.5, 0.5))]); copy = occ.copy([(3, 1)])
    occ.translate(copy, 0, 0, 5); occ.synchronize()
    @test m.getEntityName(3, 1) == "Shapes/Tessella" && m.getEntityName(only(copy)...) == ""
    g.clear(); g.option.setNumber("Geometry.OCCImportLabels", 0); occ.importShapes(path); occ.synchronize()
    @test m.getEntityName(3, 1) == "" && color(2, 1) == color(0, 1)
    g.option.setNumber("Geometry.OCCImportLabels", 1)
    colored(2); occ.importShapes(path); occ.synchronize()
    @test [m.getEntityName(3, t) for t in 1:2] == ["", ""] && color(3, 2) == (255, 153, 0, 255)
    g.finalize(); rm(path)
end

# Gmsh 4.15.2 numbers curves and points in the order of the file and runs the boundary
# around the surface: turning the bound and the face over changes only the normal.
@testset "a STEP face that is turned over" begin
    g = Tessella.gmsh; g.initialize(); g.option.setNumber("General.Terminal", 0); occ, m = g.model.occ, g.model
    path = tempname() * ".step"
    occ.addRectangle(0, 0, 0, 2, 1); occ.synchronize(); g.write(path); text = read(path, String)
    turned(bound, face) = replace(text, r"(FACE_BOUND\('',#\d+,)\.T\." => SubstitutionString("\\1.$bound."),
        r"(ADVANCED_FACE\(.*,)\.T\.\)" => SubstitutionString("\\1.$face.)"))
    for (bound, face, normal, tags) in (('T', 'T', 1, 1:4), ('F', 'F', -1, 1:4))
        write(path, turned(bound, face)); g.clear(); occ.importShapes(path); occ.synchronize()
        @test m.getBoundary([(2, 1)]) == [(1, t) for t in tags] && m.getNormal(1, [0.5, 0.5]) ≈ [0, 0, normal]
        @test [m.getBoundary([(1, t)], false, false) for t in 1:4] == [[(0, t), (0, mod1(t + 1, 4))] for t in 1:4]
    end
    g.finalize(); rm(path)
end

# Gmsh 4.15.2 finds the same solids; the gaps change the volume by about 1e-5
@testset "imported faces are sewn: $name" for (name, build, count, volume) in (
        ("a cylinder", occ -> occ.addCylinder(0, 0, 0, 1, 1, 1, 0.5), [2, 3, 3, 1], pi / 4 * sqrt(3)),
        ("a drilled box", occ -> (occ.addBox(0, 0, 0, 1, 1, 1); occ.addCylinder(0.5, 0.5, -1, 0, 0, 3, 0.2);
            occ.cut([(3, 1)], [(3, 2)])), [10, 15, 7, 1], 1 - pi * 0.04)), gap in (0, 1e-5)
    g = Tessella.gmsh; g.initialize(); g.option.setNumber("General.Terminal", 0); occ = g.model.occ
    build(occ); path = tempname() * ".step"
    for (i, face) in enumerate(occ.getEntities(2))
        copy = occ.copy([face]); occ.translate(copy, gap * sin(i), gap * cos(3i), gap * sin(5i))
    end
    occ.remove([(3, 1)], true); occ.synchronize(); g.write(path); g.clear()
    occ.importShapes(path); @test isempty(occ.getEntities(3))
    g.clear(); g.option.setNumber("Geometry.OCCSewFaces", 1); g.option.setNumber("Geometry.OCCMakeSolids", 1)
    g.option.setNumber("Geometry.Tolerance", gap == 0 ? 1e-8 : 1e-3)
    @test occ.importShapes(path) == [(3, 1)]; occ.synchronize()
    @test [length(g.model.getEntities(d)) for d in 0:3] == count
    @test occ.getMass(3, 1) ≈ volume rtol = gap == 0 ? 1e-12 : 3e-5
    g.model.mesh.generate(3); @test !isempty(g.model.mesh.getElements(3)[2])
    g.finalize(); rm(path)
end

@testset "small curves and surfaces of a file are left out with $option" for option in ("OCCFixSmallEdges", "OCCFixSmallFaces")
    g = Tessella.gmsh; g.initialize(); g.option.setNumber("General.Terminal", 0); occ = g.model.occ
    p = [occ.addPoint(x, y, 0) for (x, y) in ((0, 0), (1, 0), (1, 1e-5), (1, 1), (0, 1))]
    occ.extrude([(2, occ.addPlaneSurface([occ.addCurveLoop([occ.addLine(p[i], p[mod1(i + 1, 5)]) for i in 1:5])]))], 0, 0, 1)
    occ.synchronize(); path = tempname() * ".step"; g.write(path)
    for (tolerance, count) in ((1e-8, [10, 15, 7, 1]), (1e-3, [8, 12, 6, 1]))
        g.clear(); g.option.setNumber("Geometry.$option", 1); g.option.setNumber("Geometry.Tolerance", tolerance)
        occ.importShapes(path); occ.synchronize()
        @test [length(g.model.getEntities(d)) for d in 0:3] == count
        @test occ.getMass(3, 1) ≈ 1 rtol = 1e-5
    end
    g.finalize(); rm(path)
end

# The numbers are Gmsh 4.15.2's: every shape gets a new one, also a healthy one.
@testset "HealShapes in a script" begin
    g = Tessella.gmsh; box(tag, x=0) = "Box($tag) = {$x, 0, 0, 1, 1, 1}; "
    halves = "Rectangle(4) = {0, 0, 0, 1, 1}; Rectangle(7) = {1, 0, 0, 1, 1}; "
    for (text, counts, bodies) in (
            (box(5) * "HealShapes;", [8, 12, 6, 1], [1]), (box(5) * "HealShapes; " * box(9, 3), [16, 24, 12, 2], [1, 9]),
            ("HealShapes; " * box(3), [8, 12, 6, 1], [3]),
            (box(5) * "HealShapes; " * box(9, 3) * "HealShapes; BooleanUnion{ Volume{1}; Delete; }{ Volume{2}; Delete; }", [16, 24, 12, 2], [1, 2]),
            ("Geometry.OCCSewFaces = 1; " * halves * "HealShapes;", [6, 7, 2, 0], Int[]),
            ("Sphere(5) = {0, 0, 0, 1}; HealShapes; Mesh.MeshSizeMax = 0.5; Mesh 3;", [2, 3, 1, 1], [1]))
        path = joinpath(mktempdir(), "heal.geo"); write(path, "SetFactory(\"OpenCASCADE\"); " * text)
        g.initialize(); g.option.setNumber("General.Terminal", 0); g.open(path)
        @test [length(g.model.getEntities(d)) for d in 0:3] == counts && last.(g.model.getEntities(3)) == bodies
        @test all(v -> g.model.occ.getMass(3, v) ≈ (startswith(text, "Sphere") ? 4π / 3 : 1), bodies)
        g.finalize()
    end
end
end
