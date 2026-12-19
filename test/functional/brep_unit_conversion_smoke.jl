module BRepUnitConversionSmokeChecks
using Test, Tessella
let metre=import_step(joinpath(@__DIR__,"..","fixtures","brep_unit_metre.step");fill=false),
    inch=import_step(joinpath(@__DIR__,"..","fixtures","brep_unit_inch.step");fill=false)
    @test metre isa Tessella.Mesh && inch isa Tessella.Mesh &&
        validate(metre).ok && validate(inch).ok
    @test vec(maximum(metre.coords,dims=2))==[1000.,1000.,1000.] &&
        maximum(inch.coords)≈25.4
    @test_throws ArgumentError import_step(
        joinpath(@__DIR__,"..","fixtures","brep_unit_negative.step");fill=false)
end

# A conversion-based unit states its dimensions (`NAMED_UNIT(#dims)`, as
# CATIA, SolidWorks and OpenCASCADE write DEGREE and INCH), and a context may
# leave out an angle unit: both were refused ("assembly unit declaration is
# malformed", "assembly unit context is truncated"). Comments may stand
# wherever whitespace may (ISO 10303-21) and stopped the parser. Gmsh 4.15.2
# reads an inch box written in OpenCASCADE's own encoding as 25.4 mm (it
# leaves this fixture's box, in either encoding, unconverted at 1).
let src=read(joinpath(@__DIR__,"..","fixtures","brep_unit_inch.step"),String),
    old="#346 = ( LENGTH_UNIT() NAMED_UNIT(*) CONVERSION_BASED_UNIT('INCH',#900) );"
    function imported(text)
        path=tempname()*".step"
        write(path,text)
        try
            return import_step(path;fill=false)
        finally
            rm(path;force=true)
        end
    end
    dims(e)=replace(src,old=>replace(old,"NAMED_UNIT(*)"=>"NAMED_UNIT(#902)"),
                    "#901 ="=>"#902 = DIMENSIONAL_EXPONENTS($e);\n#901 =")
    @test occursin(old,src)
    @test maximum(imported(dims("1.,0.,0.,0.,0.,0.,0.")).coords)≈25.4
    # an inch with the dimensions of a plane angle is still malformed
    @test_throws ArgumentError imported(dims("0.,0.,0.,0.,0.,0.,0."))
    two=replace(src,"((#346,#347,#348))"=>"((#346,#347))")
    @test two!=src && maximum(imported(two).coords)≈25.4
    commented=replace(src,"DATA;"=>"DATA;\n/* a comment, then one in a list */",
                      "LENGTH_MEASURE(25.4)"=>"LENGTH_MEASURE(/* inch */ 25.4)")
    @test commented!=src && imported(commented).coords==imported(src).coords
    @test_throws ArgumentError imported(replace(src,"DATA;"=>"DATA;\n/* open"))
end
end
