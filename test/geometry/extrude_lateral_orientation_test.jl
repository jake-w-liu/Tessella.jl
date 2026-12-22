module ExtrudeLateralOrientationTest

using Test, Tessella

# Upstream `orientMeshGFace` orients every swept lateral surface mesh along the
# lateral surface's normal, (signed generatrix) × (sweep direction). For a
# counter-clockwise source loop that is outward, including generatrices used
# reversed (curve 2 below) and the triangulated laterals of an unrecombined
# sweep (whose constrained-diagonal triangles are created inward and flipped).
function lateral_normals_outward(recombine::Bool)
    path = joinpath(mktempdir(), "sweep.geo")
    write(path, """
        Point(1)={0,0,0,0.5}; Point(2)={1,0,0,0.5}; Point(3)={1,1,0,0.5}; Point(4)={0,1,0,0.5};
        Line(1)={1,2}; Line(2)={3,2}; Line(3)={3,4}; Line(4)={4,1};
        Curve Loop(1)={1,-2,3,4}; Plane Surface(1)={1};
        Transfinite Curve{1,2,3,4}=3; Transfinite Surface{1};
        $(recombine ? "Recombine Surface{1};" : "")
        Extrude {0,0,1} { Surface{1}; Layers{2}; $(recombine ? "Recombine;" : "") }
        """)
    A = Tessella.API
    A.initialize()
    try
        A.option("General.Terminal", 0)
        A.open(path)
        A.mesh.generate(3)
        tags, xyz, _ = A.mesh.get_nodes()
        at = Dict(t => (xyz[3i-2], xyz[3i-1], xyz[3i]) for (i, t) in enumerate(tags))
        outward = true
        for surface in (13, 17, 21, 25)
            types, _, nodes = A.mesh.get_elements(2, surface)
            for (type, conn) in zip(types, nodes)
                width = type == 3 ? 4 : 3
                for q in 1:width:length(conn)
                    a, b, c = at[conn[q]], at[conn[q+1]], at[conn[q+2]]
                    u = b .- a; v = c .- a
                    n = (u[2]*v[3] - u[3]*v[2], u[3]*v[1] - u[1]*v[3], u[1]*v[2] - u[2]*v[1])
                    centre = (a .+ b .+ c) ./ 3 .- (0.5, 0.5, 0.5)
                    sum(n .* centre) > 0 || (outward = false)
                end
            end
        end
        return outward
    finally
        A.finalize()
    end
end

@testset "swept lateral surfaces follow the lateral normal" begin
    @test lateral_normals_outward(true)
    @test lateral_normals_outward(false)
end

# Volumes swept in triangles from the side of another swept Volume. The first
# subdivision recuts that side, so the second one starts from the new
# triangles and its far side copies them. Gmsh 4.15.2 meshes these with the
# same counts, but its copied surface keeps the old diagonals (24 of 104
# faces of Volume 2 in the first script are not faces of a tetrahedron).
function chained_sweeps(statements)
    path = joinpath(mktempdir(), "chain.geo")
    write(path, """
        lc=0.3; Point(1)={0,0,0,lc}; Point(2)={1,0,0,lc}; Point(3)={1,1,0,lc}; Point(4)={0,1,0,lc};
        Line(1)={1,2}; Line(2)={2,3}; Line(3)={3,4}; Line(4)={4,1};
        Curve Loop(1)={1,2,3,4}; Plane Surface(1)={1};
        a()=Extrude{0,0,0.6}{Surface{1}; Layers{3};};
        $statements
        """)
    A = Tessella.API
    A.initialize()
    try
        A.option("General.Terminal", 0)
        A.open(path)
        A.mesh.generate(3)
        volume = 0.0; conforming = true; cells = 0
        tags, xyz, _ = A.mesh.get_nodes()
        at = Dict(t => (xyz[3i-2], xyz[3i-1], xyz[3i]) for (i, t) in enumerate(tags))
        for (_, region) in A.model.get_entities(3)
            types, elements, nodes = A.mesh.get_elements(3, region)
            faces = Dict{Vector{Int},Int}()
            for (type, list, n) in zip(types, elements, nodes)
                @test type in (4, 6)
                cells += length(list); width = type == 4 ? 4 : 6
                for i in 1:width:length(n)
                    v = Int.(n[i:i+width-1])
                    for f in (width == 4 ? ((1,2,3),(1,2,4),(1,3,4),(2,3,4)) :
                              ((1,2,3),(4,5,6),(1,2,5,4),(2,3,6,5),(1,3,6,4)))
                        key = sort(v[collect(f)]); faces[key] = get(faces, key, 0) + 1
                    end
                end
            end
            shell = Set{Vector{Int}}()
            for (_, surface) in A.model.get_boundary([(3, region)], false, false, false)
                types, _, nodes = A.mesh.get_elements(2, surface)
                for (type, n) in zip(types, nodes), i in 1:type+1:length(n)
                    push!(shell, sort(Int.(n[i:i+type])))
                end
            end
            conforming &= shell == Set(k for (k, count) in faces if count == 1)
        end
        volume = sum(sum(A.mesh.get_element_qualities(e, "volume"))
                     for e in A.mesh.get_elements(3)[2])
        return conforming, cells, volume
    finally
        A.finalize()
    end
end

@testset "Layers from the side of a swept Volume" begin
    side = "b()=Extrude{0.5,0,0}{Surface{a(3)}; Layers{2};};"
    for (statements, cells, volume) in (
            (side, 522, 0.9),
            (side * "c()=Extrude{0.5,0,0}{Surface{b(0)}; Layers{1};};", 594, 1.2),
            (side * "c()=Extrude{0,0.4,0}{Surface{b(3)}; Layers{2};};", 594, 1.02),
            (side * "c()=Extrude{0,0.5,0}{Surface{a(4)}; Layers{2};};" *
                    "d()=Extrude{0,0,0.5}{Surface{a(0)}; Layers{2};};", 918, 1.7),
            ("b()=Extrude{0.5,0,0}{Surface{a(3)}; Layers{2}; Recombine;};", 426, 0.9))
        conforming, n, v = chained_sweeps(statements)
        @test conforming
        @test n == cells
        @test v ≈ volume
    end
end

end # module
