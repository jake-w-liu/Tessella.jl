module GeoDiscreteParamT13Test

using Test, Tessella

const API = Tessella.API

# `CreateGeometry` on a classified STL-like surface ports Gmsh 4.15.2's
# discreteFace::createGeometry: the harmonic disk map of computeParametrization
# (mean-value weights, longest boundary loop on the unit circle), kept apart
# from the mesh with its own triangles, and the mean-plane coordinates of
# param::checkPlanar for a flat patch. generate(1) then deletes the patch's
# triangles (it is no longer fully discrete) and generate(2) meshes it on the
# stored parametrization, as tutorials/t13.geo does. Every expected value was
# read from the Gmsh 4.15.2 Python wheel.

function classified(kind)
    API.initialize()
    API.option("General.Terminal", 0)
    API.model.add_discrete_entity(2, 1)
    n = 4
    tags = Int[]; xyz = Float64[]
    for j in 0:n, i in 0:n
        if kind === :cylinder
            a = 0.5 * pi * i / n
            append!(xyz, (cos(a), sin(a), j / n))
        else
            append!(xyz, (i / n, j / n, 0.0))
        end
        push!(tags, 1 + i + (n + 1) * j)
    end
    conn = Int[]
    for j in 0:n-1, i in 0:n-1
        a = 1 + i + (n + 1) * j; b = a + 1; c = b + n + 1; d = a + n + 1
        append!(conn, (a, b, c, a, c, d))
    end
    API.mesh.add_nodes(2, 1, tags, xyz)
    API.mesh.add_elements(2, 1, [2], [collect(1:length(conn)÷3)], [conn])
    API.mesh.classify_surfaces(pi / 2, true, false, pi)
    API.mesh.create_geometry()
    return API.model.get_entities(2)[1][2]
end

function node_uv(s, node)
    coord, _ = API.mesh.get_node(node)
    return API.model.get_parametrization(2, s, coord)
end

counts() = [sum(length, API.mesh.get_elements(k)[2]; init=0) for k in 0:2]

@testset "a curved patch gets Gmsh's harmonic parametrization" begin
    try
        s = classified(:cylinder)
        @test API.model.get_entities() == [(0, 1), (1, 3), (2, 2)]
        lo, hi = API.model.get_parametrization_bounds(2, s)
        @test lo == [-1.0, -1.0] && hi == [1.0, 1.0]
        # computeParametrization's (u,v) at mesh nodes (PETSc LU in Gmsh,
        # dense LU here: equal to rounding).
        for (node, uv) in ((1, (1.0000000000000002, 0.0)),
                           (6, (0.9533321816523397, -0.3019234198037482)),
                           (13, (-2.3849088703857873e-17, -1.8188804982411413e-16)),
                           (25, (-1.0000000000000002, -3.865129321289331e-16)))
            @test isapprox(collect(node_uv(s, node)), collect(uv); atol=1e-13)
        end
        @test isapprox(API.model.get_value(2, s, [0.1, 0.2]),
            [0.6857706625742989, 0.7213631198593646, 0.3831629963822848]; atol=1e-12)
        @test isapprox(API.model.get_derivative(2, s, [0.1, 0.2]),
            [0.5561629376175452, -0.37161619411848734, -0.3310099195527826,
             -0.3847620618700165, 0.25708979042332863, -0.41868005831218424]; atol=1e-10)
        API.option("Mesh.MeshSizeMax", 0.25)
        API.mesh.generate(1)
        # The parametrized patch loses its 32 input triangles.
        @test counts() == [1, 52, 0]
        box = API.model.get_bounding_box(2, s)
        @test isapprox(collect(box), [6.123233995736766e-17, 0.0, 0.0, 1.0, 1.0, 1.0]; atol=1e-14)
        API.mesh.generate(2)
        # Gmsh: 242 nodes, 430 triangles (the patch's coordinates went
        # through cos/sin and an LU solve: exact on Windows x86-64 only).
        c = counts()
        @test c[1:2] == [1, 52]
        if Sys.iswindows() && Sys.ARCH === :x86_64
            @test c[3] == 430
        else
            @test abs(c[3] - 430) <= 22
        end
    finally
        API.finalize()
    end
end

@testset "a flat patch is meshed in its mean-plane coordinates" begin
    try
        s = classified(:plate)
        lo, hi = API.model.get_parametrization_bounds(2, s)
        @test isapprox(lo, [0.0, 0.0]; atol=1e-15) && isapprox(hi, [1.0, 1.0]; atol=1e-15)
        for (node, uv) in ((1, (0.0, 0.0)), (6, (0.25, 0.0)), (13, (0.5, 0.5)),
                           (25, (1.0, 1.0)))
            @test isapprox(collect(node_uv(s, node)), collect(uv); atol=1e-14)
        end
        @test isapprox(API.model.get_value(2, s, [0.1, 0.2]), [0.2, 0.1, 0.0]; atol=1e-14)
        API.option("Mesh.MeshSizeMax", 0.25)
        API.mesh.generate(1)
        @test counts() == [1, 40, 0]
        API.mesh.generate(2)
        # Gmsh: 143 nodes, 244 triangles; the curve nodes at exactly 0.1
        # (meshGEdge's arithmetic on discreteEdge::firstDer).
        c = counts()
        @test c[1:2] == [1, 40]
        if Sys.ARCH === :x86_64
            @test c[3] == 244
        else
            @test abs(c[3] - 244) <= 6
        end
        xyz = API.mesh.get_nodes(1, 3)[2]
        @test xyz[1:3] == [0.1, 0.0, 0.0]
    finally
        API.finalize()
    end
end

# `discreteFace::mesh` with Mesh.Algorithm=1, and the meshGFace switch to it
# when the Delaunay-family mesh of a parametrized patch fails isMeshValid
# (Mesh.AlgorithmSwitchOnFailure, 1 by default). Neither was ported: the
# algorithm was refused and the invalid patch kept.
@testset "MeshAdapt on parametrized discrete faces" begin
    M=Tessella.Model
    function patches(stl,h,algorithm,switch)
        path=joinpath(dirname(stl),"patches.geo")
        write(path,"""Merge "$(basename(stl))";
            ClassifySurfaces{40*Pi/180, 1, 1, Pi};
            CreateGeometry;
            Mesh.MeshSizeMin=$h; Mesh.MeshSizeMax=$h;
            Mesh.MeshSizeExtendFromBoundary=0;
            Mesh.Algorithm=$algorithm; Mesh.AlgorithmSwitchOnFailure=$switch;
            Mesh 2;
            """)
        API.initialize()
        try
            API.option("General.Terminal",0);API.open(path)
            tags,xyz,_=API.mesh.get_nodes()
            row=Dict(tag=>k for (k,tag) in enumerate(tags))
            coords=reshape(xyz,3,:)
            return map(API.model.get_entities(2)) do (_,tag)
                cells=reshape([Int32(row[n]) for n in API.mesh.get_elements(2,tag)[3][1]],3,:)
                used=sort!(unique(cells));local_row=Dict(r=>Int32(k) for (k,r) in enumerate(used))
                mesh=Tessella.Mesh(coords[:,used];tris=map(r->local_row[r],cells))
                P=M._discrete_face_param(API.CURRENT[],Int(tag))
                (size(cells,2),M._discrete_face_mesh_valid(P,mesh))
            end
        finally
            API.finalize()
        end
    end
    mktempdir() do directory
        # The unit octahedron subdivided three times onto the sphere.
        corners=[(1.,0.,0.),(-1.,0.,0.),(0.,1.,0.),(0.,-1.,0.),(0.,0.,1.),(0.,0.,-1.)]
        facets=[corners[[a,b,c]] for (a,b,c) in ((1,3,5),(3,2,5),(2,4,5),(4,1,5),
                                                  (3,1,6),(2,3,6),(4,2,6),(1,4,6))]
        middle(a,b)=(m=(a.+b)./2;m./sqrt(sum(abs2,m)))
        for _ in 1:3
            facets=[t for (a,b,c) in facets for (ab,bc,ca) in ((middle(a,b),middle(b,c),middle(c,a)),)
                    for t in ([a,ab,ca],[ab,b,bc],[ca,bc,c],[ab,bc,ca])]
        end
        sphere=joinpath(directory,"sphere.stl")
        open(sphere,"w") do io
            println(io,"solid s")
            for facet in facets
                println(io,"facet normal 0 0 0\nouter loop")
                foreach(p->println(io,"vertex ",join(p,' ')),facet)
                println(io,"endloop\nendfacet")
            end
            println(io,"endsolid s")
        end
        # Gmsh 4.15.2: 137 and 131 triangles on the two halves.
        halves=patches(sphere,0.35,1,1)
        @test length(halves)==2 && all(last,halves)
        @test all(half->abs(first(half)-134)<=10,halves)
        # A helical strip, narrower than the bulge of its curves over one element:
        # Algorithm 6 turns triangles over. Gmsh 4.15.2 has 9 triangles with it and
        # 11 after the switch, and 5 and 7 for the larger size.
        strip=joinpath(directory,"strip.stl")
        place(i,j)=(a=1.6pi*i/60;r=0.6+0.05j;(r*cos(a),r*sin(a),0.32i/60))
        open(strip,"w") do io
            println(io,"solid s")
            for i in 0:59, j in 0:3, facet in ((place(i,j),place(i+1,j),place(i+1,j+1)),
                                               (place(i,j),place(i+1,j+1),place(i,j+1)))
                println(io,"facet normal 0 0 0\nouter loop")
                foreach(p->println(io,"vertex ",join(p,' ')),facet)
                println(io,"endloop\nendfacet")
            end
            println(io,"endsolid s")
        end
        for (h,before,after) in ((0.7,9,11),(1.0,5,7))
            @test patches(strip,h,6,0)==[(before,false)]
            @test patches(strip,h,6,1)==[(after,true)]
        end
        # a valid patch keeps its algorithm
        @test patches(strip,0.3,6,1)==patches(strip,0.3,6,0)==[(29,true)]
    end
end

end # module
