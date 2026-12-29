# ── Stage-0 CRC suite: mesh container, topology, quality, checksum ──────────────
#
# Correctness  : geometry checked against independent oracles — Heron's-formula
#                area, a linear-solve (Cramer) circumcenter, analytic volumes,
#                hand-computed regular-tetrahedron dihedral/radius-edge, and Euler
#                characteristics of canonical complexes (single tet, unit cube).
# Robustness   : degenerate (flat/inverted) cells, empty meshes, isolated nodes.
# Completeness : validate() flags inverted/degenerate/non-manifold; mesh_crc is
#                deterministic, order-invariant, and mutation-sensitive.

using Test
using Tessella.MeshTypes

norm(v) = sqrt(sum(x^2 for x in v))

# ── independent oracles ─────────────────────────────────────────────────────────
heron(a, b, c) = begin
    A = norm(collect(b) .- collect(a)); B = norm(collect(c) .- collect(b)); C = norm(collect(a) .- collect(c))
    s = (A + B + C) / 2
    sqrt(max(s*(s-A)*(s-B)*(s-C), 0.0))
end

# Circumcenter by solving 2(v_j - v_1)·O = |v_j|²-|v_1|² with Cramer's rule.
function oracle_circumradius(a, b, c, d)
    v1 = collect(Float64, a); v2 = collect(Float64, b); v3 = collect(Float64, c); v4 = collect(Float64, d)
    A = [ (v2 .- v1)'; (v3 .- v1)'; (v4 .- v1)' ] .* 2
    rhs = [sum(v2.^2)-sum(v1.^2), sum(v3.^2)-sum(v1.^2), sum(v4.^2)-sum(v1.^2)]
    det(M) = M[1,1]*(M[2,2]*M[3,3]-M[2,3]*M[3,2]) -
             M[1,2]*(M[2,1]*M[3,3]-M[2,3]*M[3,1]) +
             M[1,3]*(M[2,1]*M[3,2]-M[2,2]*M[3,1])
    D = det(A)
    abs(D) < 1e-300 && return Inf
    cx = det([rhs A[:,2] A[:,3]]) / D
    cy = det([A[:,1] rhs A[:,3]]) / D
    cz = det([A[:,1] A[:,2] rhs]) / D
    return norm([cx,cy,cz] .- v1)
end

# Positively-oriented 6-tet Kuhn decomposition of the unit cube.
function cube_mesh()
    coords = Float64[0 1 1 0 0 1 1 0;   # x
                     0 0 1 1 0 0 1 1;   # y
                     0 0 0 0 1 1 1 1]   # z
    raw = [ (1,2,3,7), (1,2,6,7), (1,4,3,7), (1,4,8,7), (1,5,6,7), (1,5,8,7) ]
    tets = Matrix{Int32}(undef, 4, length(raw))
    for (k, t) in enumerate(raw)
        a = (coords[1,t[1]],coords[2,t[1]],coords[3,t[1]])
        b = (coords[1,t[2]],coords[2,t[2]],coords[3,t[2]])
        c = (coords[1,t[3]],coords[2,t[3]],coords[3,t[3]])
        d = (coords[1,t[4]],coords[2,t[4]],coords[3,t[4]])
        v = tet_signed_volume(a,b,c,d)
        tt = v < 0 ? (t[1],t[2],t[4],t[3]) : t   # flip to positive orientation
        tets[:,k] = Int32[tt...]
    end
    return Mesh(coords; tets=tets)
end

@noinline _node_allocated(mesh)=@allocated node(mesh,1)
@noinline _node2_allocated(mesh)=@allocated node2(mesh,1)

@testset "MeshTypes (Stage 0)" begin

    @testset "accessors + allocation-free node()" begin
        m = cube_mesh()
        @test nnodes(m) == 8
        @test ntets(m) == 6
        @test node(m, 7) == (1.0, 1.0, 1.0)
        @test node2(m, 3) == (1.0, 1.0)
        @test_throws BoundsError node(m, 0)
        @test_throws BoundsError node(m, nnodes(m)+1)
        @test_throws BoundsError node2(m, 0)
        @test_throws BoundsError node2(m, nnodes(m)+1)
        @test_throws ArgumentError node(m,true)
        @test_throws ArgumentError node2(m,true)
        @test node(m,big(7))==(1.0,1.0,1.0)
        @test_throws BoundsError node(m,big(typemax(Int))+1)
        node(m, 1); node2(m, 1)
        @test _node_allocated(m)==0
        @test _node2_allocated(m)==0
    end

    @testset "triangle_area vs Heron" begin
        for (a,b,c) in [ ((0,0,0),(3,0,0),(0,4,0)),        # 3-4-5 → area 6
                         ((0,0,0),(1,0,0),(0,1,0)),        # area 0.5
                         ((1,2,3),(4,0,1),(2,2,5)),
                         ((0,0,0),(2,0,0),(1,0,0)) ]       # degenerate → 0
            @test triangle_area(a,b,c) ≈ heron(a,b,c) atol=1e-12
        end
        @test triangle_area((0,0,0),(3,0,0),(0,4,0)) ≈ 6.0
        @test triangle_area((0,0,0),(2,0,0),(1,0,0)) == 0.0
    end

    @testset "tet volume analytic + sign" begin
        @test tet_volume((0,0,0),(1,0,0),(0,1,0),(0,0,1)) ≈ 1/6
        @test tet_signed_volume((0,0,0),(1,0,0),(0,1,0),(0,0,1)) ≈ 1/6   # positive
        @test tet_signed_volume((0,0,0),(1,0,0),(0,0,1),(0,1,0)) ≈ -1/6  # swapped → negative
        @test tet_signed_volume((0,0,0),(1,0,0),(2,0,0),(3,1,0)) == 0.0  # coplanar → 0
    end

    @testset "measure precision under cancellation and range loss" begin
        # The two products differ by 259, even though their Float64
        # approximations differ by 260. The sign alone is unambiguous.
        o=(0.,0.,0.)
        n=2.0^27
        a,b,c=(0.,0.,1.),(n+1,n,0.),(n+260,n+259,0.)
        @test triangle_area(o,b,c)==259/2
        @test tet_signed_volume(o,a,b,c)==259/6
        @test tet_signed_volume(o,a,c,b)==-259/6

        # The integer coordinates fit, but their products do not.
        k=Int32(65_537)
        z=Int32(0)
        @test triangle_area((z,z,z),(k,z,z),(z,k,z))==Float64(k)^2/2
        m=3_000_000
        @test tet_signed_volume((0,0,0),(m,0,0),(0,m,0),(0,0,m))==4.5e18
        # Rounding before subtracting these vertices would collapse an edge.
        offset=Int64(1)<<60
        @test triangle_area((offset,0,0),(offset+1,0,0),(offset,1,0))==0.5
        for side in (π, Base.MathConstants.e)
            @test triangle_area((0,0,0),(side,0,0),(0,1,0)) == Float64(side)/2
            @test triangle_area((offset,0,0),(offset+1,0,0),(offset,side,0)) == Float64(side)/2
            @test triangle_area((0,0,0),(side,0,0),(1,0,0)) == 0.0
        end
        # At this offset the first edge rounds to zero or to 256. The
        # second case still looks like a well-conditioned tetrahedron.
        for side in (1,300)
            shifted=((offset,0,0),(offset+side,0,0),(offset,side,0),(offset,0,side))
            @test tet_circumradius(shifted...) ≈ side*sqrt(3)/2
            @test tet_radius_edge(shifted...) ≈ sqrt(3)/2
            lo,hi=tet_dihedral_extrema(shifted...)
            @test lo ≈ atan(sqrt(2))
            @test hi ≈ pi/2
        end

        # y*z rounds to two subnormal units instead of one and a half.
        # Multiplying by x restores the scale but cannot restore the lost bit.
        x,y,z=2.0^537,2.0^-537,1.5*2.0^-537
        a,b,c=(x,0.,0.),(0.,y,0.),(0.,0.,z)
        @test tet_signed_volume(o,a,b,c)==tet_signed_volume(o,b,c,a)==2.0^-539
        # The center of this right tetrahedron is (1, 3/4, z)/2.
        @test tet_circumradius(o,(1.,0.,0.),(0.,0.75,0.),(0.,0.,nextfloat(0.)))==5/8
        # Lift one corner of a rectangle. The center is half the lifted
        # diagonal despite cancellation in its third coordinate.
        s,h=0.43,1e-18
        points=(o,(1.,0.,0.),(0.,s,0.),(1.,s,h))
        radius=hypot(1.,s,h)/2
        @test tet_circumradius(points...) ≈ radius
        @test tet_radius_edge(points...) ≈ radius/s

        # Translating all points by the far vertex rounds h-1 to -1.
        # The largest dihedral is on the short edge opposite that vertex.
        h=1e-17
        for tet in (((1.,0.,0.),o,(h,h,0.),(h,0.,h)),
                    (o,(h,0.,h),(1.,0.,0.),(h,h,0.)))
            lo,hi=tet_dihedral_extrema(tet...)
            @test lo ≈ pi/4
            @test hi ≈ acos(-sqrt(2/3))
        end
    end

    @testset "circumradius vs Cramer oracle + known values" begin
        @test tet_circumradius((0,0,0),(1,0,0),(0,1,0),(0,0,1)) ≈ sqrt(3)/2
        @test tet_circumradius((1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1)) ≈ sqrt(3)
        # random non-degenerate tets vs the linear-solve oracle
        st = UInt64(0x9E3779B97F4A7C15)
        nf() = (st ⊻= st<<13; st ⊻= st>>7; st ⊻= st<<17; (st>>11)/Float64(2^53) - 0.5)
        tested = 0
        for _ in 1:2000
            a=(nf(),nf(),nf()); b=(nf(),nf(),nf()); c=(nf(),nf(),nf()); d=(nf(),nf(),nf())
            abs(tet_signed_volume(a,b,c,d)) < 1e-3 && continue
            @test tet_circumradius(a,b,c,d) ≈ oracle_circumradius(a,b,c,d) rtol=1e-9
            tested += 1
        end
        @test tested > 500
    end

    @testset "regular-tet quality (hand values)" begin
        a,b,c,d = (1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1)
        mn, mx = tet_dihedral_extrema(a,b,c,d)
        @test mn ≈ acos(1/3) atol=1e-12        # all six dihedrals equal
        @test mx ≈ acos(1/3) atol=1e-12
        @test tet_radius_edge(a,b,c,d) ≈ sqrt(3)/(2*sqrt(2)) rtol=1e-12
        # right-corner tet has a π/2 dihedral present
        mn2, mx2 = tet_dihedral_extrema((0,0,0),(1,0,0),(0,1,0),(0,0,1))
        @test mn2 > 0 && mx2 < pi

        # Scale invariance must survive finite coordinates whose pairwise
        # differences overflow Float64 before normalization.
        scale=1e308
        huge=((scale,scale,scale),(scale,-scale,-scale),
              (-scale,scale,-scale),(-scale,-scale,scale))
        hmin,hmax=tet_dihedral_extrema(huge...)
        @test hmin≈acos(1/3) rtol=5e-15
        @test hmax≈acos(1/3) rtol=5e-15
        @test tet_circumradius(huge...)≈sqrt(3)*scale rtol=5e-15
        @test tet_radius_edge(huge...)≈sqrt(3)/(2*sqrt(2)) rtol=5e-15
        sliver=((0.0,0.0,0.0),(1.0,0.0,0.0),(0.0,1.0,0.0),(0.5,0.5,0.1))
        huge_sliver=ntuple(j->ntuple(i->scale*sliver[j][i],3),4)
        @test isinf(tet_circumradius(huge_sliver...))
        @test tet_radius_edge(huge_sliver...)≈tet_radius_edge(sliver...) rtol=5e-15
        @test tet_dihedral_extrema(huge_sliver...)[1]≈
              tet_dihedral_extrema(sliver...)[1] rtol=5e-15
        tiny_scale=1e-320
        tiny=((tiny_scale,tiny_scale,tiny_scale),(tiny_scale,-tiny_scale,-tiny_scale),
              (-tiny_scale,tiny_scale,-tiny_scale),(-tiny_scale,-tiny_scale,tiny_scale))
        tmin,tmax=tet_dihedral_extrema(tiny...)
        @test tmin≈acos(1/3) rtol=5e-4
        @test tmax≈acos(1/3) rtol=5e-4
        @test tet_circumradius(tiny...)≈sqrt(3)*tiny_scale rtol=5e-4
        @test tet_radius_edge(tiny...)≈sqrt(3)/(2*sqrt(2)) rtol=5e-4
        @test isnan(first(tet_dihedral_extrema((NaN,0,0),b,c,d)))
        @test tet_circumradius((NaN,0,0),b,c,d)==Inf
        @test isnan(tet_radius_edge((NaN,0,0),b,c,d))
        @test_throws ArgumentError tet_circumradius((0,0),b,c,d)
    end

    @testset "anisotropic tetrahedron quality" begin
        # A right tetrahedron's sphere center is the half-edge vector; its
        # smallest dihedral is the angle between z=0 and the opposite face.
        # Check every vertex ordering so the robust path cannot depend on the
        # right-angle vertex being the normalization anchor.
        for height in (1e-8,1e-100,1e-200,1e-310,nextfloat(0.0))
            points=((0.,0.,0.),(1.,0.,0.),(0.,1.,0.),(0.,0.,height))
            expected_radius=hypot(1.,1.,height)/2
            expected_angle=setprecision(BigFloat,256) do
                Float64(atan(sqrt(BigFloat(2))*BigFloat(height)))
            end
            for i in 1:4,j in 1:4,k in 1:4,l in 1:4
                length(Set((i,j,k,l)))==4 || continue
                ordered=(points[i],points[j],points[k],points[l])
                @test tet_circumradius(ordered...) ≈ expected_radius rtol=32eps(Float64)
                minimum_angle,maximum_angle=tet_dihedral_extrema(ordered...)
                @test minimum_angle ≈ expected_angle rtol=32eps(Float64) atol=nextfloat(0.)
                @test maximum_angle ≈ pi/2 rtol=8eps(Float64)
                expected_ratio=expected_radius/height
                @test tet_radius_edge(ordered...) ≈ expected_ratio rtol=32eps(Float64)
            end
        end
        unequal=((0.,0.,0.),(2.,0.,0.),(0.,3.,0.),(0.,0.,1e-200))
        @test tet_circumradius(unequal...) ≈ sqrt(13)/2 rtol=32eps(Float64)
        # The small axes disappear under a single global Float64 normalization.
        extreme=((0.,0.,0.),(1e308,0.,0.),(0.,1e-308,0.),(0.,0.,1e-308))
        @test tet_circumradius(extreme...) ≈ 5e307 rtol=8eps(Float64)
        extreme_min,extreme_max=tet_dihedral_extrema(extreme...)
        @test extreme_min ≈ pi/4 rtol=8eps(Float64)
        @test extreme_max ≈ pi/2 rtol=8eps(Float64)
        flat=((0.,0.,0.),(1.,0.,0.),(0.,1.,0.),(0.25,0.25,0.))
        @test tet_circumradius(flat...)==Inf
        @test tet_radius_edge(flat...)==Inf
        @test tet_dihedral_extrema(flat...)==(0.,Float64(pi))
        obtuse=((-1.,0.,0.),(1.,0.,0.),(0.,1.,0.),(0.,-1.,1.))
        obtuse_min,obtuse_max=tet_dihedral_extrema(obtuse...)
        @test obtuse_min ≈ pi/6 rtol=8eps(Float64)
        @test obtuse_max ≈ 3pi/4 rtol=8eps(Float64)
    end

    @testset "boundary extraction" begin
        # single tet: 4 boundary faces, manifold
        one = Mesh(Float64[0 1 0 0; 0 0 1 0; 0 0 0 1]; tets=reshape(Int32[1,2,3,4],4,1))
        bf, maxinc = boundary_faces(one.tets)
        @test length(bf) == 4
        @test maxinc == 1
        # unit cube: surface = 12 triangles, every internal face shared by 2 tets
        m = cube_mesh()
        bf2, maxinc2 = boundary_faces(m.tets)
        @test length(bf2) == 12
        @test maxinc2 == 2
        # triangle surface boundary edges: single triangle → 3 boundary edges
        tsurf = Mesh(Float64[0 1 0; 0 0 1; 0 0 0]; tris=reshape(Int32[1,2,3],3,1))
        be, _ = boundary_edges(tsurf.tris)
        @test length(be) == 3
        empty_tris=Matrix{Int32}(undef,3,0)
        empty_tets=Matrix{Int32}(undef,4,0)
        @test boundary_faces(empty_tets)==(NTuple{3,Int32}[],0)
        @test boundary_edges(empty_tris)==(NTuple{2,Int32}[],0)
        @test_throws ArgumentError boundary_faces(reshape(Int32[1,2,3],3,1))
        @test_throws ArgumentError boundary_edges(reshape(Int32[1,2],2,1))
        @test_throws ArgumentError boundary_faces(reshape(Int64[1,2,3,typemax(Int64)],4,1))
        @test_throws ArgumentError boundary_edges(reshape(Bool[true,true,true],3,1))
        @test_throws ArgumentError unique_edges(empty_tris,reshape(Int32[1,2,3],3,1))
        @test_throws ArgumentError unique_faces(reshape(Int32[1,2],2,1),empty_tets)
        @test_throws ArgumentError unique_edges(reshape(Int32[0,1,2],3,1),empty_tets)
    end

    @testset "Euler characteristic" begin
        one = Mesh(Float64[0 1 0 0; 0 0 1 0; 0 0 0 1]; tets=reshape(Int32[1,2,3,4],4,1))
        @test euler_characteristic(one) == 1     # ball
        @test boundary_euler(one) == 2           # boundary sphere
        m = cube_mesh()
        @test euler_characteristic(m) == 1       # cube ≅ ball
        @test boundary_euler(m) == 2             # cube surface ≅ sphere
        @test is_closed_manifold(m)
        # segment nodes are NOT counted in V (E carries no segment edges): a tet plus
        # a disjoint segment still reads χ=1, not 3 (regression).
        seg = Mesh(Float64[0 1 0 0 5 6; 0 0 1 0 0 0; 0 0 0 1 0 0];
                   tets=reshape(Int32[1,2,3,4],4,1), segs=reshape(Int32[5,6],2,1))
        @test euler_characteristic(seg) == 1
    end

    @testset "bounding_box / mesh_crc exclude unreferenced nodes" begin
        # node 5 is isolated far away; the contract is "over referenced nodes", and
        # the bbox feeds mesh_crc — a stray node must not enlarge either.
        m = Mesh(Float64[0 1 0 0 1000; 0 0 1 0 0; 0 0 0 1 0]; tets=reshape(Int32[1,2,3,4],4,1))
        lo, hi = bounding_box(m)
        @test lo == (0.0, 0.0, 0.0)
        @test hi == (1.0, 1.0, 1.0)                       # not (1000,1,1)
        @test mesh_crc(m).bbox == ((0.0,0.0,0.0),(1.0,1.0,1.0))
        # referenced segment nodes DO count toward the geometric bbox
        ms = Mesh(Float64[0 1 0 0 2; 0 0 1 0 3; 0 0 0 1 0];
                  tets=reshape(Int32[1,2,3,4],4,1), segs=reshape(Int32[1,5],2,1))
        @test bounding_box(ms)[2] == (2.0, 3.0, 1.0)
    end

    @testset "validate contract" begin
        m = cube_mesh()
        d = validate(m)
        @test d.ok
        @test isempty(d.messages)
        # inverted tet → flagged
        bad = Mesh(Float64[0 1 0 0; 0 0 1 0; 0 0 0 1]; tets=reshape(Int32[1,2,4,3],4,1))
        db = validate(bad)
        @test !db.ok
        @test any(occursin("negatively-oriented", s) for s in db.messages)
        # degenerate (flat) tet → flagged
        flat = Mesh(Float64[0 1 2 3; 0 0 0 1; 0 0 0 0]; tets=reshape(Int32[1,2,3,4],4,1))
        @test !validate(flat).ok
        # Direct Float64 products overflow on these finite, well-conditioned cells;
        # the exact-sign/scaled fallback must recover the representable measures.
        ta=(-1e308,0.,0.);tb=(1e308,0.,0.);tc=(0.,1e-308,0.)
        @test triangle_area(ta,tb,tc) ≈ 1.0 rtol=1e-14
        td=(0.,0.,1e-308)
        @test tet_volume(ta,tb,tc,td) ≈ 1e-308/3 rtol=1e-12
        ua=(0.,0.,0.);ub=(1e-200,0.,0.);uc=(0.,1e-200,0.);ud=(0.,0.,1e-200)
        @test triangle_area(ua,ub,uc)==nextfloat(0.0)
        @test tet_signed_volume(ua,ub,uc,ud)==nextfloat(0.0)

        # Three physical surfaces can share an edge at a material junction even
        # though their union is not a 2-manifold. Each tagged entity is manifold.
        Cj=Float64[0 1 0 0 0;0 0 1 0 -1;0 0 0 1 0]
        Tj=Int32[1 1 1;2 2 2;3 4 5]
        junction=Mesh(Cj;tris=Tj,tri_tag=Int32[1,2,3])
        @test !validate(junction).ok
        @test validate(junction;require_manifold_tris=false).ok
        mixed=Mesh(Cj;tets=reshape(Int32[1,2,3,4],4,1),tris=Tj,
                   tri_tag=Int32[1,2,3])
        @test validate(mixed).ok
        @test !validate(mixed;require_manifold_tris=true).ok
        same=Mesh(Cj;tris=Tj,tri_tag=Int32[1,1,1])
        @test !validate(same).ok
        duplicate=Mesh(Cj;tris=Int32[1 1;2 2;3 3],tri_tag=Int32[1,2])
        @test !validate(duplicate).ok
        @test any(occursin("duplicate triangle",s) for s in validate(duplicate).messages)
    end

    @testset "constructor rejects bad input" begin
        @test_throws ArgumentError Mesh(Float64[0 1; 0 0]; )                 # coords not 3×n
        @test_throws ArgumentError Mesh(Float64[0 1 0 0; 0 0 1 0; 0 0 0 1]; tets=reshape(Int32[1,2,3,9],4,1))  # id out of range
        @test_throws ArgumentError Mesh(Float64[0 1 0 0; 0 0 1 0; 0 0 0 1]; tris=reshape(Int32[1,2,3],3,1), tri_tag=Int32[1,2])  # tag mismatch
        @test_throws ArgumentError Mesh(fill(big(10)^1000,3,1))
        @test_throws ArgumentError Mesh(Float64[0 1;0 0;0 0];segs=reshape(Int32[1,2],2,1),seg_tag=Int64[typemax(Int64)])
        @test_throws ArgumentError Mesh(Float64[0 1;0 0;0 0];segs=reshape(Int32[1,2],2,1),seg_tag=Int32[-1])
        @test_throws ArgumentError Mesh(reshape(Bool[false,true,false],3,1))
        @test_throws ArgumentError Mesh(Float64[0;0;0;;];segs=reshape(Bool[true,true],2,1))
        @test_throws ArgumentError Mesh(Float64[0;0;0;;];seg_tag=Bool[])
        @test_throws ArgumentError Mesh(Float64[0 1;0 0;0 0];
                                        segs=reshape(Int32[1,2],2,1),seg_tag=Bool[true])
    end

    @testset "mutable storage is revalidated safely" begin
        bad_index=cube_mesh();bad_index.tets[1,1]=0
        diagnostic=validate(bad_index)
        @test !diagnostic.ok
        @test any(occursin("outside",message) for message in diagnostic.messages)
        @test !is_closed_manifold(bad_index)
        @test_throws ArgumentError bounding_box(bad_index)
        @test_throws ArgumentError euler_characteristic(bad_index)
        @test_throws ArgumentError boundary_euler(bad_index)
        @test_throws ArgumentError mesh_crc(bad_index)

        bad_tags=cube_mesh();bad_tags.tet_tag[1]=-1
        @test !validate(bad_tags).ok
        @test_throws ArgumentError mesh_crc(bad_tags)
        short_tags=cube_mesh();pop!(short_tags.tet_tag)
        @test !validate(short_tags).ok
        @test_throws ArgumentError mesh_crc(short_tags)

        source=["corrupt topology"]
        owned=MeshDiagnostic(false,source)
        source[1]="changed"
        @test owned.messages==["corrupt topology"]
        @test_throws ArgumentError MeshDiagnostic(true,["failure"])
        @test_throws ArgumentError MeshDiagnostic(false,String[])
        @test_throws ArgumentError MeshDiagnostic(false,[" "])
    end

    @testset "mesh_crc determinism + order-invariance + mutation-sensitivity" begin
        m = cube_mesh()
        crc1 = mesh_crc(m)
        crc2 = mesh_crc(cube_mesh())
        @test crc1.sha == crc2.sha
        @test crc1.sha=="7ea403054f05392f18b404a1f5f78b12d70d45d40c7b04ba8f8dc3e030d8f3f9"
        @test crc1.n_tets == 6 && crc1.n_nodes == 8
        @test crc1.n_boundary_faces == 12

        # permuting vertices within tets and reordering tets must NOT change the sha
        tets = copy(m.tets)
        perm = [3,1,2,4]                       # even perm keeps orientation class
        tets2 = tets[perm, [6,5,4,3,2,1]]      # reorder cells + permute within
        m2 = Mesh(m.coords; tets=tets2)
        @test mesh_crc(m2).sha == crc1.sha

        # changing one connectivity entry MUST change the sha (mutation sensitivity)
        tets3 = copy(m.tets); tets3[4, 1] = tets3[4,1] == 8 ? Int32(6) : Int32(8)
        m3 = Mesh(m.coords; tets=tets3)
        @test mesh_crc(m3).sha != crc1.sha

        # crc_string is printable
        @test occursin("tets=6", crc_string(crc1))
    end

    @testset "empty mesh is well-defined" begin
        e = Mesh(Matrix{Float64}(undef, 3, 0))
        @test nnodes(e) == 0 && ntets(e) == 0
        c = mesh_crc(e)
        @test c.n_tets == 0
        @test validate(e).ok           # vacuously valid; empty-region detection is caller's job
    end

    @testset "mesh_crc retains finite extreme radius-edge means" begin
        for heights in ((5e-309,5e-309,5e-309), (5e-309,6e-309,8e-309))
            coords=zeros(3,12)
            for (cell,height) in enumerate(heights)
                first=4cell-3;offset=3.0*(cell-1)
                coords[:,first].=(offset,0.0,0.0)
                coords[:,first+1].=(offset+1.0,0.0,0.0)
                coords[:,first+2].=(offset,1.0,0.0)
                coords[:,first+3].=(offset,0.0,height)
            end
            cells=reshape(Int32.(1:12),4,3)
            # The circumsphere of an axis tet has radius
            # sqrt(1+1+h^2)/2 and shortest edge h. High precision computes
            # its mean without the production quality or CRC routines.
            expected=setprecision(BigFloat,256) do
                ratios=[sqrt(2+BigFloat(h)^2)/(2BigFloat(h)) for h in heights]
                (Float64(minimum(ratios)),Float64(sum(ratios)/length(ratios)))
            end
            for order in ((1,2,3),(3,2,1),(2,1,3))
                mesh=Mesh(coords;tets=cells[:,collect(order)])
                @test validate(mesh).ok
                actual=mesh_crc(mesh).radius_edge
                @test all(isfinite,actual)
                @test actual[1]≈expected[1] rtol=8eps(Float64)
                @test actual[2]≈expected[2] rtol=8eps(Float64)
            end
            flat_coords=Float64[9 10 9 9;0 0 1 0;0 0 0 0]
            mixed=Mesh(hcat(coords,flat_coords);
                       tets=hcat(cells,Int32[13,14,15,16]))
            @test mesh_crc(mixed).radius_edge[2]==Inf
        end
        # Degenerate geometry still has an infinite quality ratio, including
        # when it follows finite ratios that overflow the running sum.
        coords=Float64[0 1 0 0;0 0 1 0;0 0 0 0]
        flat=Mesh(coords;tets=reshape(Int32[1,2,3,4],4,1))
        @test mesh_crc(flat).radius_edge==(Inf,Inf)
    end

    @testset "validate rejects duplicate / empty-boundary tet complexes" begin
        # Regression: two identical tets give every face incidence 2, so a manifold test
        # of "no face in >2 tets" alone wrongly accepted them (empty boundary, physically
        # impossible). validate now flags an empty boundary and duplicate canonical tets.
        C = Float64[0 1 0 0; 0 0 1 0; 0 0 0 1]
        dup = Mesh(C; tets=Int32[1 1; 2 2; 3 3; 4 4])   # two identical positively-oriented tets
        @test !validate(dup).ok
        @test !is_closed_manifold(dup)
        # a single (non-duplicated) tet with a real boundary is still valid — no false-reject
        single = Mesh(C; tets=reshape(Int32[1,2,3,4], 4, 1))
        @test validate(single).ok
    end


    @testset "vertex links reject lower-dimensional tet contacts" begin
        # Two otherwise-valid solids meeting only at a vertex or edge have face
        # incidence 1 everywhere, so the historical face-count audit accepted them.
        # Their shared-vertex links are disconnected and they are not 3-manifolds.
        Cv = Float64[0 1 0 0 -1 0 0; 0 0 1 0 0 -1 0; 0 0 0 1 0 0 -1]
        Tv = Int32[1 1; 2 6; 3 5; 4 7]  # both columns positively oriented, share node 1 only
        mv = Mesh(Cv; tets=Tv)
        @test !validate(mv).ok
        @test !is_closed_manifold(mv)

        Ce = Float64[0 1 0 0 0 0; 0 0 1 0 -1 0; 0 0 0 1 0 -1]
        Te = Int32[1 1; 2 2; 3 6; 4 5]  # positively oriented, share edge (1,2) only
        me = Mesh(Ce; tets=Te)
        @test !validate(me).ok
        @test !is_closed_manifold(me)

        # Disconnected components that do not touch are individually manifold and
        # remain a valid multi-solid mesh (the audit is local, not over-restrictive).
        Cd = Float64[0 1 0 0 3 4 3 3; 0 0 1 0 0 0 1 0; 0 0 0 1 0 0 0 1]
        md = Mesh(Cd; tets=Int32[1 5; 2 6; 3 7; 4 8])
        @test validate(md).ok
        @test is_closed_manifold(md)
    end

    @testset "validate rejects non-finite computed measures" begin
        # All coordinates are finite, but these geometric measures overflow Float64;
        # Inf must not pass the `v == 0` / `v < 0` tests vacuously.
        C = Float64[0 1e308 0 0; 0 0 1e308 0; 0 0 0 1e308]
        mt = Mesh(C; tets=reshape(Int32[1,2,3,4],4,1))
        @test !validate(mt).ok
        ms = Mesh(C[:,1:3]; tris=reshape(Int32[1,2,3],3,1))
        @test !validate(ms).ok
        ml = Mesh(Float64[-1e308 1e308; 0 0; 0 0]; segs=reshape(Int32[1,2],2,1))
        @test !validate(ml).ok
    end

    @testset "segment and triangle topology validation" begin
        Cseg = Float64[0 1 2; 0 0 0; 0 0 0]
        repeated = Mesh(Cseg; segs=reshape(Int32[1,1],2,1))
        @test !validate(repeated).ok
        coincident = Mesh(Float64[0 0; 0 0; 0 0]; segs=reshape(Int32[1,2],2,1))
        @test !validate(coincident).ok
        duplicate = Mesh(Cseg; segs=Int32[1 2; 2 1])
        @test !validate(duplicate).ok

        C = Float64[0 1 0 -1 0; 0 0 1 0 -1; 0 0 0 0 0]
        duptri = Mesh(C; tris=Int32[1 3; 2 2; 3 1])
        @test !validate(duptri).ok
        pinch = Mesh(C; tris=Int32[1 1; 2 4; 3 5])
        @test !validate(pinch).ok

        Cedge = Float64[0 1 0 0 0; 0 0 1 -1 0; 0 0 0 0 1]
        edge3 = Mesh(Cedge; tris=Int32[1 2 1; 2 1 2; 3 4 5])
        @test !validate(edge3).ok

        quad = Mesh(Float64[0 1 1 0; 0 0 1 1; 0 0 0 0];
                    tris=Int32[1 1; 2 3; 3 4])
        @test validate(quad).ok
        disjoint = Mesh(Float64[0 1 0 3 4 3; 0 0 1 0 0 1; 0 0 0 0 0 0];
                        tris=Int32[1 4; 2 5; 3 6])
        @test validate(disjoint).ok
    end

end
