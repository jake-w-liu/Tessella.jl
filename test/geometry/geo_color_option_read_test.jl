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
