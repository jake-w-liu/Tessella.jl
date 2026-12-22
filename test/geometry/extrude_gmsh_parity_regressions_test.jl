module ExtrudeGmshParityRegressionsTest

using Test
using Tessella

const _XA = Tessella.API

# Every facet is met by two cells, or by one and lies on a Surface.
function _xtest_closed_mesh()
    faces = Dict(4 => ((1, 2, 3), (1, 2, 4), (1, 3, 4), (2, 3, 4)),
        5 => ((1, 2, 3, 4), (5, 6, 7, 8), (1, 2, 6, 5), (2, 3, 7, 6), (3, 4, 8, 7), (4, 1, 5, 8)),
        6 => ((1, 2, 3), (4, 5, 6), (1, 2, 5, 4), (2, 3, 6, 5), (3, 1, 4, 6)),
        7 => ((1, 2, 3, 4), (1, 2, 5), (2, 3, 5), (3, 4, 5), (4, 1, 5)),
        2 => ((1, 2, 3),), 3 => ((1, 2, 3, 4),))
    width = Dict(2 => 3, 3 => 4, 4 => 4, 5 => 8, 6 => 6, 7 => 5)
    met = Dict(d => Dict{Tuple,Int}() for d in 2:3)
    for d in 2:3
        for (kind, ids, vertices) in zip(_XA.mesh.get_elements(d)...)
            @test all(>(0), _XA.mesh.get_element_qualities(ids, "minSJ"))
            for cell in eachcol(reshape(vertices, width[kind], :)), face in faces[kind]
                key = Tuple(sort(cell[collect(face)]))
                met[d][key] = get(met[d], key, 0) + 1
            end
        end
    end
    @test all(==(1), values(met[2])) && all(<=(2), values(met[3]))
    @test keys(met[2]) ⊆ keys(met[3])
    @test Set(f for (f, n) in met[3] if n == 1) ⊆ keys(met[2])
end

function _xgeo_mesh(source::AbstractString, dim::Int; closed::Bool=false)
    dir = mktempdir()
    path = joinpath(dir, "case.geo")
    write(path, source)
    _XA.initialize()
    try
        _XA.option("General.Terminal", 0)
        _XA.open(path)
        _XA.mesh.generate(dim)
        closed && _xtest_closed_mesh()
        counts = Dict{Int,Int}()
        for d in 0:dim
            types, tags, _ = _XA.mesh.get_elements(d)
            for (t, tg) in zip(types, tags)
                counts[t] = get(counts, t, 0) + length(tg)
            end
        end
        nt, _, _ = _XA.mesh.get_nodes()
        return (nodes=length(nt), counts=counts)
    finally
        _XA.finalize()
    end
end

const _XSQUARE = """
Point(1)={0,0,0,0.2}; Point(2)={1,0,0,0.2}; Point(3)={1,1,0,0.2}; Point(4)={0,1,0,0.2};
Line(1)={1,2}; Line(2)={2,3}; Line(3)={3,4}; Line(4)={4,1};
Curve Loop(1)={1,2,3,4}; Plane Surface(1)={1};
"""

@testset "extrusion Gmsh 4.15.2 parity regressions" begin
    # Boundary-layer extrusion of a recombined (quadrangle) source face used to
    # throw a MethodError in the quad normal helper. Gmsh 4.15.2: 144 nodes,
    # 110 quadrangles, 75 hexahedra.
    bl = _xgeo_mesh(_XSQUARE * """
        Recombine Surface{1};
        Transfinite Curve{1:4}=6; Transfinite Surface{1};
        e[] = Extrude { Surface{1}; Layers{{1,1,1},{0.01,0.03,0.07}}; Recombine; };
        """, 3)
    @test bl.nodes == 144
    @test bl.counts[3] == 110
    @test bl.counts[5] == 75

    # OCC-factory `.geo` translation extrusion with Layers used to throw a
    # MethodError (`_affine_translation` missing its caller argument).
    # Gmsh 4.15.2: 150 nodes, 112 quadrangles, 80 hexahedra.
    oc = _xgeo_mesh("""
        SetFactory("OpenCASCADE");
        Rectangle(1)={0,0,0,1,0.5};
        Transfinite Curve{:}=5; Transfinite Surface{1}; Recombine Surface{1};
        Extrude {0,0,0.7} { Surface{1}; Layers{{2,3},{0.4,1}}; Recombine; }
        """, 3)
    @test oc.nodes == 150
    @test oc.counts[3] == 112
    @test oc.counts[5] == 80

    # A chain of ordinary rotations closing a full turn onto its source face
    # must weld onto the source mesh (upstream `pos.find`) instead of
    # rejecting the closing level. Gmsh 4.15.2: 194 nodes, 171 quadrangles,
    # 108 hexahedra.
    rev = _xgeo_mesh("""
        Point(1)={1,0,0,0.2}; Point(2)={2,0,0,0.2}; Point(3)={2,0,1,0.2}; Point(4)={1,0,1,0.2};
        Line(1)={1,2}; Line(2)={2,3}; Line(3)={3,4}; Line(4)={4,1};
        Curve Loop(1)={1,2,3,4}; Plane Surface(1)={1};
        Transfinite Curve{1:4}=4; Transfinite Surface{1}; Recombine Surface{1};
        s1[] = Extrude {{0,0,1},{0,0,0},2*Pi/3} { Surface{1}; Layers{4}; Recombine; };
        s2[] = Extrude {{0,0,1},{0,0,0},2*Pi/3} { Surface{s1[0]}; Layers{4}; Recombine; };
        s3[] = Extrude {{0,0,1},{0,0,0},2*Pi/3} { Surface{s2[0]}; Layers{4}; Recombine; };
        """, 3)
    @test rev.nodes == 194
    @test rev.counts[3] == 171
    @test rev.counts[5] == 108
end

# Volumes swept in triangles from the side of another swept one. Subdividing
# the first recuts that side, so the second starts from the new triangles and
# its far side copies them. Counts are Gmsh 4.15.2's, whose far side keeps the
# old diagonals and does not fit its cells.
@testset "Layers from the side of a swept Volume: $cells cells" for (cells, nodes, sweeps) in (
        (522, 160, "b()=Extrude{0.5,0,0}{Surface{a(3)};Layers{2};};"),
        (594, 180, "b()=Extrude{0.5,0,0}{Surface{a(3)};Layers{2};};c()=Extrude{0.5,0,0}{Surface{b(0)};Layers{1};};"),
        (594, 184, "b()=Extrude{0.5,0,0}{Surface{a(3)};Layers{2};};c()=Extrude{0,0.4,0}{Surface{b(3)};Layers{2};};"),
        (918, 260, """b()=Extrude{0.5,0,0}{Surface{a(3)};Layers{2};};c()=Extrude{0,0.5,0}{Surface{a(4)};Layers{2};};
                      d()=Extrude{0,0,0.5}{Surface{a(0)};Layers{2};};"""),
        (426, 160, "b()=Extrude{0.5,0,0}{Surface{a(3)};Layers{2};Recombine;};"))
    mesh = _xgeo_mesh(replace(_XSQUARE, "0.2}" => "0.3}") * """
        a()=Extrude{0,0,0.6}{Surface{1};Layers{3};};
        $sweeps
        """, 3; closed=true)
    @test sum(get(mesh.counts, kind, 0) for kind in 4:7) == cells
    @test mesh.nodes == nodes
end

# Unit squares at the given lower left corners, equal edges sharing one Curve,
# each swept up by two recombined layers as its record says.
function _xsquares(corners, records)
    text = ""
    points = Dict{NTuple{2,Int},Int}()
    curves = Dict{NTuple{2,Int},Int}()
    for (k, (a, b)) in enumerate(corners)
        ring = map(((a, b), (a + 1, b), (a + 1, b + 1), (a, b + 1))) do p
            haskey(points, p) || (text *= "Point($(length(points) + 1))={$(p[1]),$(p[2]),0,1};")
            get!(points, p, length(points) + 1)
        end
        loop = map(1:4) do i
            from, to = ring[i], ring[mod1(i + 1, 4)]
            haskey(curves, (to, from)) && return -curves[(to, from)]
            text *= "Line($(length(curves) + 1))={$from,$to};"
            curves[(from, to)] = length(curves) + 1
        end
        text *= "Curve Loop($k)={$(join(loop, ","))};Plane Surface($k)={$k};\n"
    end
    text *= "Transfinite Curve{:}=2;Transfinite Surface{:};Recombine Surface{:};\n"
    kinds = (new="QuadTriNoNewVerts;", rec="QuadTriNoNewVerts RecombLaterals;", add="QuadTriAddVerts;", whole="")
    for (k, record) in enumerate(records)
        text *= "Extrude{0,0,1}{Surface{$k};Layers{2};Recombine;$(kinds[record])}\n"
    end
    path = joinpath(mktempdir(), "case.geo")
    write(path, text)
    return path
end

# QuadTriNoNewVerts beside Regions whose laterals stay in quadrangles, on unit
# squares with two layers. Nodes, and the vertices inside each Region: a
# NoNewVerts one has some only where Gmsh 4.15.2 has them (10 or more runs each).
@testset "a NoNewVerts sweep beside recombined ones: $name" for (name, corners, records, nodes, inner) in (
        ("one", ((0, 0), (1, 0)), (:new, :whole), 18, (0, 0)),
        ("one made first", ((0, 0), (1, 0)), (:whole, :new), 18, (0, 0)),
        ("one with AddVerts", ((0, 0), (1, 0)), (:new, :add), 20, (0, 2)),
        ("one with AddVerts made first", ((0, 0), (1, 0)), (:add, :new), 20, (2, 0)),
        ("whole laterals", ((0, 0), (1, 0)), (:rec, :whole), 19, (1, 0)),
        ("two opposite", ((0, 0), (1, 0), (2, 0)), (:whole, :new, :whole), 25, (0, 1, 0)),
        ("two opposite with AddVerts", ((0, 0), (1, 0), (2, 0)), (:add, :new, :add), 28, (2, 0, 2)),
        ("one of each", ((0, 0), (1, 0), (2, 0)), (:whole, :new, :add), 26, (0, 0, 2)),
        ("two adjacent", ((0, 0), (1, 0), (0, 1)), (:new, :whole, :whole), 24, (0, 0, 0)),
        ("a chain", ((0, 0), (1, 0), (2, 0)), (:new, :new, :whole), 25, (0, 1, 0)),
        ("a chain with AddVerts", ((0, 0), (1, 0), (2, 0)), (:new, :new, :add), 26, (0, 0, 2)),
        ("all four sides", ((1, 1), (0, 1), (2, 1), (1, 0), (1, 2)), (:new, :whole, :whole, :whole, :whole), 37, (1, 0, 0, 0, 0)),
        ("all four sides with AddVerts", ((1, 1), (0, 1), (2, 1), (1, 0), (1, 2)), (:new, :add, :add, :add, :add), 44, (0, 2, 2, 2, 2)))
    path = _xsquares(corners, records)
    _XA.initialize()
    try
        _XA.option("General.Terminal", 0)
        _XA.open(path)
        _XA.mesh.generate(3)
        @test length(_XA.mesh.get_nodes()[1]) == nodes
        @test Tuple(length(_XA.mesh.get_nodes(3, k)[1]) for k in eachindex(records)) == inner
        _xtest_closed_mesh()
    finally
        _XA.finalize()
    end
end

# Every Region and Surface was planned and classified on a full copy of the
# model and its mesh: 13 MiB a Region for 32 of them, 35 MiB for 96. In a ring
# of AddVerts Regions each shared lateral planned the whole group again.
@testset "the cost of a NoNewVerts Region does not grow with the model" for ring in (:whole, :add)
    function bytes_per_region(n)
        inside(c) = all(x -> 1 <= x <= n, c)
        corners = [(i, j) for j in 0:n+1 for i in 0:n+1 if i in 1:n || j in 1:n]
        sort!(corners; by=!inside, alg=MergeSort)
        _XA.initialize()
        try
            _XA.option("General.Terminal", 0)
            _XA.open(_xsquares(corners, [inside(c) ? :new : ring for c in corners]))
            _XA.mesh.generate(2)
            return (@allocated _XA.mesh.generate(3)) / length(corners)
        finally
            _XA.finalize()
        end
    end
    bytes_per_region(2)
    @test bytes_per_region(8) < 2 * bytes_per_region(4)
end

end # module
