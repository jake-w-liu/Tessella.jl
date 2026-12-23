module GeoOCCFragmentEnclosedSolidChecks
using Test,Tessella

# Fragments of a box, solids standing free inside it and a sheet: the wall of
# the cavity around an enclosed solid shares no edge with the box and became a
# solid of its own, so the pieces of the box summed to more than its volume and
# the operation was refused ("the pieces of Volume[1] measure 360 where it
# measured 336"). Tags and volumes are those of Gmsh 4.15.2.
@testset "fragments with a sheet and enclosed solids" begin
    box="a = newv; Box(a) = {-4,-3.5,-3,8,7,6};\nb = newv; Box(b) = {-2,-1.5,-1,4,3,1};\n"
    dir=mktempdir()
    function solids(body)
        path=joinpath(dir,"case.geo")
        write(path,"SetFactory(\"OpenCASCADE\");\n"*body)
        ex=execute_geo(path)
        @test isempty(ex.errors)
        kernel=ex.model.occ_kernel
        return sort([(Int(t),first(Tessella.Model._model_occ_solid_measure(kernel,id)))
                     for ((d,t),id) in kernel.bindings if d==3])
    end
    sheet(z)="s = news; Rectangle(s) = {-1.5,-0.5,$z,3,1};\n"
    fragments(names)="BooleanFragments{ Volume{$names}; Surface{s}; Delete; }{ }\n"
    same(actual,expected)=first.(actual)==first.(expected) &&
        all(isapprox.(last.(actual),last.(expected);rtol=1e-9))
    # the sheet lies on the enclosed box, floats beside it, or cuts through it
    @test same(solids(box*sheet(0)*fragments("a, b")),[(13,12.0),(14,324.0)])
    @test same(solids(box*sheet(2)*fragments("a, b")),[(13,12.0),(14,324.0)])
    @test same(solids(box*"s = news; Rectangle(s) = {-3,-0.5,-0.5,6,1};\n"*
        fragments("a, b")),[(13,12.0),(14,324.0)])
    # two cavities in one solid, and a solid inside an enclosed one
    @test same(solids(box*"c = newv; Box(c) = {-1,-1,1,1,1,1};\n"*sheet(2.5)*
        fragments("a, b, c")),[(13,12.0),(25,1.0),(26,323.0)])
    @test same(solids(box*"c = newv; Box(c) = {-1,-1,-0.75,1,1,0.5};\n"*sheet(2)*
        fragments("a, b, c")),[(25,0.5),(26,324.0),(27,11.5)])
end
end
