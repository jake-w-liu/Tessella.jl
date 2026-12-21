module OCCImportIncidenceChecks
using Test, Tessella
const A=Tessella.API
const FIXTURES=joinpath(@__DIR__,"..","fixtures")

@testset "OCC import returns lower topology occurrences when requested" begin
    # iges_occ_curves.igs: its 110 line and 100 arc are members of the 102
    # composite, so the roots are the 126 spline, the composite and the
    # free 116 point; Gmsh 4.15.2 with highestDimOnly=false returns 3 curves
    # and 7 point occurrences (their 6 ends and the free point).
    for (name,counts) in (("brep_occ_box.step",(48,24,6,1)),
                          ("brep_iges_msbo_tet.igs",(24,12,4,1)),
                          ("iges_occ_curves.igs",(7,3,0,0)))
        A.initialize()
        try
            A.option("General.Terminal",0)
            point=A.model.occ.add_point(-7.,-8.,-9.)
            previous=Set(A.model.occ.get_entities())
            out=A.model.occ.import_shapes(joinpath(FIXTURES,name);highestDimOnly=false)
            @test Tuple(count(dt->first(dt)==d,out) for d in 0:3)==counts
            @test issorted(first.(out);rev=true)
            @test !((0,point) in out)
            @test Set(out)==setdiff(Set(A.model.occ.get_entities()),previous)
            A.model.occ.synchronize()
            @test all(dt->dt in A.model.get_entities(),out)
        finally
            A.finalize()
        end
    end
end
end
