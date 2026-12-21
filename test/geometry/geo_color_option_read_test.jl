# A color option may be assigned from another color option
# (`Geometry.Color.Surfaces = Geometry.Color.Points;` in tutorials/t3.geo);
# Gmsh 4.15.2 accepts it silently, Tessella reported "Unknown color".
using Test
using Tessella

@testset "geo color option read in ColorExpr" begin
    dir=mktempdir()
    path=joinpath(dir,"colors.geo")
    write(path,"""
        Geometry.Color.Points = {10,20,30};
        Geometry.Color.Surfaces = Geometry.Color.Points;
        Geometry.Color.Curves = Geometry.Color.Volumes;
        """)
    ex=execute_geo(path)
    @test isempty(ex.errors)
end

# `Show`/`Hide` with `{:}`/`{...}` or a (deprecated) string are
# `setVisibility(-1, ...)` in Gmsh's grammar: every entity, whatever the
# string. Tessella matched the string against entity names (so `Hide "*"`
# hid nothing) and rejected `{:}` as a syntax error; `Hide{...}` without a
# space lost its brace. Visibilities of Points 1-3 and Curves 1-2 are
# Gmsh 4.15.2's for the same scripts.
@testset "geo Show/Hide of every entity" begin
    dir=mktempdir()
    base="Point(1)={0,0,0,1}; Point(2)={1,0,0,1}; Point(3)={1,1,0,1};\n"*
         "Line(1)={1,2}; Line(2)={2,3};\n"
    api=Tessella.API
    for (tail,expected) in (
            ("Hide \"*\";\n",[0,0,0,0,0]),
            ("Hide {:}\nShow {Curve{1};}\n",[0,0,0,1,0]),
            ("Recursive Hide {Curve{1};}\nShow \"whatever\";\nHide{Point{3};}\n",
             [1,1,0,1,1]),
            ("Hide {...}\nShow{Point{1};}\n",[1,0,0,0,0]))
        path=joinpath(dir,"visibility.geo")
        write(path,base*tail)
        api.initialize()
        try
            api.option("General.Terminal",0)
            api.open(path)
            @test [api.model.get_visibility(d,t) for (d,t) in api.model.get_entities()]==
                  expected
        finally
            api.finalize()
        end
    end
end

# `Color X{...}` with a name outside the X11 table: Gmsh 4.15.2 reports the
# recoverable "Unknown color 'X'" and applies the table's terminating entry,
# opaque black, then continues. Names are case-sensitive (`red` is unknown).
@testset "geo Color with an unknown name" begin
    dir=mktempdir()
    path=joinpath(dir,"unknown_color.geo")
    write(path,"""
        Point(1)={0,0,0,0.5}; Point(2)={1,0,0,0.5}; Point(3)={1,1,0,0.5};
        Line(1)={1,2}; Line(2)={2,3}; Line(3)={3,1};
        Curve Loop(1)={1,2,3}; Plane Surface(1)={1};
        Color Foo{ Surface{1}; }
        Color red{ Curve{1}; }
        after = 1;
        """)
    ex=Tessella.GeoExec.execute_geo(path)
    @test "Unknown color 'Foo'" in ex.errors
    @test "Unknown color 'red'" in ex.errors
    @test ex.model.entity_colors[(2,1)]==(0,0,0,255)
    @test ex.model.entity_colors[(1,1)]==(0,0,0,255)
    @test ex.values["after"]==1.0
end

# `Color x.Color.y {...}` reads the option. An option that was never written
# went through an unimported table and stopped the run with an UndefVarError;
# Gmsh 4.15.2 reports an unknown one and uses its packed 0.
@testset "geo Color from a color option" begin
    dir=mktempdir()
    path=joinpath(dir,"option_color.geo")
    write(path,"""
        Point(1)={0,0,0,0.5}; Point(2)={1,0,0,0.5}; Line(1)={1,2};
        Geometry.Color.Points = {10,20,30};
        Color Geometry.Color.Points{ Point{1}; }
        Color Geometry.Color.Foo{ Point{2}; }
        Color Nothing.Color.Foo{ Curve{1}; }
        after = 1;
        """)
    ex=Tessella.GeoExec.execute_geo(path)
    @test ex.errors==["Unknown color option 'Geometry.Foo'",
        "Unknown color option category 'Nothing'"]
    @test ex.model.entity_colors[(0,1)]==(10,20,30,255)
    @test ex.model.entity_colors[(0,2)]==(0,0,0,0)
    @test ex.model.entity_colors[(1,1)]==(0,0,0,0)
    @test ex.values["after"]==1.0
end
