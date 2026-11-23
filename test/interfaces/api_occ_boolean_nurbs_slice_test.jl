module OCCBooleanNurbsSliceChecks
using Test,Tessella
const A=Tessella.API

# A solid of free-form faces cut by a plane (examples/boolean/slicer.geo).
# The loft's four side faces are untrimmed patches. Two faults this checks:
# a piece of such a face kept the record of the whole patch (no `trimmed`),
# so it measured the whole face and both slabs held it; and a ray met no
# tensor face, so the plane face's use in each slab was decided by its own
# plane alone. Gmsh 4.15.2: slabs 4.553514 and 9.846486 (exact: the loft is
# the quadratic sweep of squares 2, 3, 2 wide, cut at z = 0.7), 20 points,
# 12 surfaces, 2 volumes.
@testset "OCC fragment of a loft by a plane" begin
    A.initialize()
    try
        A.option("General.Terminal",0)
        occ=A.model.occ
        ws=Int[]
        for (z,s) in ((0.0,1.0),(1.0,1.5),(2.0,1.0))
            p=Int[occ.add_point(-s,-s,z),occ.add_point(s,-s,z),
                  occ.add_point(s,s,z),occ.add_point(-s,s,z)]
            l=Int[]
            for i in 1:4
                push!(l,occ.add_line(p[i],p[mod1(i+1,4)]))
            end
            push!(ws,occ.add_wire(l))
        end
        v=occ.add_thru_sections(ws)
        occ.synchronize()
        @test occ.get_mass(3,v[1][2])≈14.4 rtol=1e-12
        r=occ.add_rectangle(-3,-3,0.7,6,6)
        out,_=occ.fragment([(3,1)],[(2,r)])
        occ.synchronize()
        vols=A.model.get_entities(3)
        @test vols==[(3,1),(3,2)]
        @test occ.get_mass(3,1)≈4.553514 rtol=1e-9
        @test occ.get_mass(3,2)≈9.846486 rtol=1e-9
        @test length(A.model.get_entities(0))==20
        @test length(A.model.get_entities(2))==12
        # the cut face is the plane piece inside the loft
        areas=Float64[]
        for (_,t) in A.model.get_entities(2)
            push!(areas,occ.get_mass(2,t))
        end
        @test count(a->isapprox(a,8.4681;rtol=1e-9),areas)==1
    finally
        A.finalize()
    end
end

# examples/boolean/slicer.geo itself (the STEP part sliced by nine planes),
# where the Gmsh source tree is at hand and compiled: Gmsh 4.15.2 gives
# 122/238/130/14 entities and the slab volumes in z order.
const SLICER=joinpath(dirname(dirname(@__DIR__)),"reference","gmsh_quadtri",
    "gmsh-4.15.2-source","examples","boolean","slicer.geo")
@testset "slicer.geo" begin
  if Base.JLOptions().compile_enabled==1 && isfile(SLICER)
    A.initialize()
    try
        A.option("General.Terminal",0)
        A.open(SLICER)
        @test [length(A.model.get_entities(d)) for d in 0:3]==[122,238,130,14]
        occ=A.model.occ
        total=0.0
        for t in 1:14
            total+=occ.get_mass(3,t)
        end
        # the STEP part measures 18387.158943 (Gmsh's own integration
        # 18388.458, and 18384.4 summed over its slabs)
        @test total≈18387.158943 rtol=1e-8
        z=Float64[occ.get_center_of_mass(3,t)[3] for t in 1:14]
        @test issorted(round.(z;digits=1))
        # the cut faces are coplanar with their boundary (the section
        # curves are the planes' own lifts), so the model meshes
        A.mesh.generate(3)
        _,tets,_=A.mesh.get_elements(3)
        @test sum(length,tets)>0
    finally
        A.finalize()
    end
  end
end
end
