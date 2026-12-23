module TetgenBRRegionTest

using Test, Tessella

const API = Tessella.API

# Gmsh 4.15.2 runs part of TetGen on every Delaunay Region before refining it
# (meshGRegionBoundaryRecovery.cpp: reconstruct the tetrahedralization,
# recover the boundary, carve the exterior, recover Delaunayness, optimize).
# Mesh.Algorithm3D = 3 stops after that pass. The references are Gmsh's: node
# and tetrahedron counts, and a checksum of the tetrahedra in Gmsh's element
# order with their node tags in Gmsh's vertex order
# (sum over i of i*(a+7b+49c+343d) mod 1e9+7), so order and vertex order of
# the initial mesh, of the refinement (insertVerticesInRegion) and of the
# optimizer are all held to Gmsh's.
function mesh_checksum(build; initial=false)
    API.initialize()
    try
        API.option("General.Terminal", 0)
        build()
        if initial
            API.option("Mesh.Algorithm3D", 3)
            API.option("Mesh.Optimize", 0)
        end
        API.mesh.generate(3)
        tags = API.mesh.get_nodes()[1]
        types, _, nodes = API.mesh.get_elements(3)
        tets = Int[n for (t, ns) in zip(types, nodes) if t == 4 for n in ns]
        checksum = 0
        for i in 1:length(tets) ÷ 4
            a, b, c, d = tets[4i-3:4i]
            checksum = mod(checksum + i * (a + 7b + 49c + 343d), 1_000_000_007)
        end
        return (nodes=length(tags), tets=length(tets) ÷ 4, checksum=checksum)
    finally
        API.finalize()
    end
end

occ_box() = () -> begin
    API.model.occ.add_box(0, 0, 0, 1, 1, 1)
    API.model.occ.synchronize()
end

# The references are Gmsh's on x86-64. The surface mesh, the inserted points
# and the optimizer's quality comparisons come out of long floating-point
# chains that differ in the last bits on other architectures (AArch64 fuses
# multiply-adds), so there the counts are held to a band only.
function check_mesh(result, nodes, tets, checksum)
    if Sys.ARCH === :x86_64
        @test result == (nodes=nodes, tets=tets, checksum=checksum)
    else
        @test abs(result.nodes - nodes) <= max(3, nodes ÷ 50)
        @test abs(result.tets - tets) <= max(10, tets ÷ 25)
    end
end

@testset "TetGen/BR region pass and refinement in Gmsh's order" begin
    # Initial mesh: flips of dihedral angles above 179 degrees after the
    # exterior of the enclosing box is carved.
    check_mesh(mesh_checksum(occ_box(); initial=true), 272, 769, 993886645)
    # Refinement (breadth-first cavities, Gmsh's shell and cell order) and the
    # optimizer on that initial mesh.
    check_mesh(mesh_checksum(occ_box()), 339, 1125, 287225513)
end

# A triangular prism whose top is turned by `degrees` against its bottom, with the
# side diagonals that bend inwards (Schoenhardt's polyhedron). No tetrahedron on its
# six vertices avoids the outside, so it needs a vertex inside.
twisted_prism(degrees) = ([(round(cospi(2k/3 + t); digits=3), round(sinpi(2k/3 + t); digits=3), z)
                           for (z, t) in ((0.0, 0.0), (1.0, degrees/180)) for k in 0:2],
    NTuple{3,Int32}[(1,3,2), (4,5,6), (1,2,5), (1,5,4), (2,3,6), (2,6,5), (3,1,4), (3,4,6)])

@testset "Steiner points recover what flips cannot" begin
    BR = Tessella.Model.ModelNativeTetgenArena.BR
    Kernel = Tessella.Model.ModelNativeInitialTet
    key(row...) = Tuple(sort!(collect(Int32, row)))
    # The cells are positively oriented, their free faces are the facets, and the
    # pieces of the embedded segments are edges: a tetrahedralization of the body.
    function recovered(points, facets, segments=NTuple{2,Int32}[])
        kernel = Kernel.Kernel(points)
        Kernel.run!(kernel)
        r = BR.region(kernel, facets; segments)
        x = r.mesh.xyz
        @test all(c -> Tessella.Predicates.orient3(x[c[1]], x[c[2]], x[c[3]], x[c[4]]) < 0, r.cells)
        count = Dict{NTuple{3,Int32},Int}()
        for (a, b, c, d) in r.cells, f in (key(a,b,c), key(a,b,d), key(a,c,d), key(b,c,d))
            count[f] = get(count, f, 0) + 1
        end
        @test all(<=(2), values(count))
        @test Set(f for (f, n) in count if n == 1) == Set(key(f...) for f in facets)
        chains = r.cover === nothing ? [[s] for s in segments] : r.cover.segments
        edges = Set(key(c[i], c[j]) for c in r.cells for i in 1:3 for j in i+1:4)
        @test all(p -> key(p...) in edges, Iterators.flatten(chains))
        @test all(((c, s),) -> c[1][1] == s[1] && c[end][2] == s[2] &&
            all(i -> c[i][2] == c[i+1][1], 1:length(c)-1), zip(chains, segments))
        return r
    end
    for (degrees, scale, shift) in ((5, 1.0, 0.0), (30, 1e-9, 0.0), (30, 1e9, 0.0), (55, 1.0, 1e4))
        points, facets = twisted_prism(degrees)
        r = recovered([scale .* p .+ shift for p in points], facets)
        @test (length(r.cells), length(r.steiner)) == (8, 1)
    end
    # Embedded segments, one of which recovery has to divide.
    corners = [(x, y, z) for z in (-0.1, 1.1) for y in (-0.1, 1.1) for x in (-0.1, 1.1)]
    box = NTuple{3,Int32}[(1,4,2), (1,3,4), (5,6,8), (5,8,7), (1,2,6), (1,6,5),
                          (2,4,8), (2,8,6), (4,3,7), (4,7,8), (3,1,5), (3,5,7)]
    ends = [(0.8,1.0,0.5), (0.0,0.1,0.2), (0.8,0.9,0.6), (0.5,0.6,0.2),
            (0.6,0.4,0.6), (0.6,1.0,0.4), (0.5,0.6,0.9), (0.6,0.6,0.7)]
    r = recovered([corners; ends], box, NTuple{2,Int32}[(9,10), (11,12), (13,14), (15,16)])
    @test r.cover !== nothing && sum(length, r.cover.segments) == 5
    # The same Curves in a model need a vertex inside the volume. For the others
    # Gmsh 4.15.2 divides the first Curve; it numbers the new node last.
    curves(ends, lo, width) = () -> begin
        occ = API.model.occ
        occ.add_box(lo, lo, lo, width, width, width)
        tags = [occ.add_point(p...) for p in ends]
        lines = [occ.add_line(tags[i], tags[i+1]) for i in 1:2:length(tags)]
        occ.synchronize()
        API.mesh.embed(1, lines, 3, 1)
        API.option("Mesh.MeshSizeMin", 10); API.option("Mesh.MeshSizeMax", 10)
    end
    check_mesh(mesh_checksum(curves(ends, -0.1, 1.2); initial=true), 23, 85, 22399047)
    divided = mesh_checksum(curves([(0.9,0.4,0.1), (0.5,0.8,0.5), (0.8,0.6,0.7), (0.3,0.3,0.4),
        (0.5,0.9,0.3), (0.7,0.5,0.7), (0.5,0.4,0.4), (0.9,0.3,0.9)], 0, 1); initial=true)
    @test (divided.nodes, divided.tets) == (23, 76)
end

end
