using Test
using Random: MersenneTwister, randn
using Tessella
using Tessella.MeshTypes: ntris, triangle_area, tet_volume
using Tessella.Elements: validate, mixed_crc

function _bl_quad_area(mesh)
    area=0.0
    for block in mesh.blocks
        if block.msh==3
            for cell in axes(block.nodes,2)
                p1=ntuple(d->mesh.coords[d,block.nodes[1,cell]],3)
                p2=ntuple(d->mesh.coords[d,block.nodes[2,cell]],3)
                p3=ntuple(d->mesh.coords[d,block.nodes[3,cell]],3)
                p4=ntuple(d->mesh.coords[d,block.nodes[4,cell]],3)
                area+=triangle_area(p1,p2,p4)+triangle_area(p4,p2,p3)
            end
        elseif block.msh==2
            for cell in axes(block.nodes,2)
                p1=ntuple(d->mesh.coords[d,block.nodes[1,cell]],3)
                p2=ntuple(d->mesh.coords[d,block.nodes[2,cell]],3)
                p3=ntuple(d->mesh.coords[d,block.nodes[3,cell]],3)
                area+=triangle_area(p1,p2,p3)
            end
        end
    end
    return area
end

_bl_pt(m,i)=ntuple(d->m.coords[d,i],3)

function _bl_mixed_volumes(m)
    vp=vt=0.0
    for block in m.blocks
        if block.msh==6
            for c in axes(block.nodes,2)
                vp+=Tessella.BoundaryLayer._prism_volume6(m.coords,
                    ntuple(i->Int(block.nodes[i,c]),6))
            end
        elseif block.msh==4
            for c in axes(block.nodes,2)
                vt+=tet_volume(_bl_pt(m,block.nodes[1,c]),_bl_pt(m,block.nodes[2,c]),
                               _bl_pt(m,block.nodes[3,c]),_bl_pt(m,block.nodes[4,c]))
            end
        end
    end
    return vp,vt
end

# The six corner Jacobian determinants of every type-6 prism (Gmsh's
# MPrism orientation: the bottom triangle winds toward the top).
function _bl_prism_corner_dets(m)
    dets=Float64[]
    for block in m.blocks
        block.msh==6 || continue
        for c in axes(block.nodes,2)
            p(i)=_bl_pt(m,block.nodes[i,c])
            for (a,b,d) in ((1,2,3),(2,3,1),(3,1,2)), top in (false,true)
                o=top ? a+3 : a
                u=p(top ? b+3 : b).-p(o);v=p(top ? d+3 : d).-p(o);w=p(a+3).-p(a)
                push!(dets,u[1]*(v[2]*w[3]-v[3]*w[2])-u[2]*(v[1]*w[3]-v[3]*w[1])+
                           u[3]*(v[1]*w[2]-v[2]*w[1]))
            end
        end
    end
    return dets
end

function _bl_interface_faces(m,nt)
    prisms=only(b.nodes for b in m.blocks if b.msh==6)
    tets=only(b.nodes for b in m.blocks if b.msh==4)
    caps=Set(Tuple(sort(collect(f))) for f in eachcol(prisms[4:6,end-nt+1:end]))
    boundary=Set(Tuple(sort(collect(f))) for f in first(Tessella.MeshTypes.boundary_faces(tets)))
    return caps,boundary
end

@testset "prismatic boundary layer" begin
    # Unit square in z=0, two triangles.
    coords=Float64[0 1 1 0; 0 0 1 1; 0 0 0 0]
    tris=Int32[1 1; 2 3; 3 4]
    face=Mesh(coords; tris=tris)
    bl=mesh_boundary_layer(face; hwall=0.1, ratio=1.2, nlayers=2)
    @test validate(bl).ok
    @test mixed_crc(bl).sha=="f37a2141b37471b366cdbcaa5b1ede69c9088833b0f54e142aaa945e4ea23651"
    @test size(bl.coords,2)==4*3
    hexes=only(b for b in bl.blocks if b.msh==6)
    @test size(hexes.nodes,2)==ntris(face)*2
    # Independent volume: unit square area 1 times total height
    # H = hwall*((ratio^nl-1)/(ratio-1)) = 0.1*(1.44-1)/0.2 = 0.22
    H=0.1*(1.2^2-1)/(1.2-1)
    @test H≈0.22
    # Prism volume for a straight extrusion of a planar face is area * height.
    # Sample the first layer height hwall=0.1, area=1, two triangles → two prisms
    # of combined volume 0.1; second layer 0.12; total 0.22.
    zmax=maximum(bl.coords[3,:])
    @test zmax≈H atol=1e-12
    @test_throws ArgumentError mesh_boundary_layer(face; hwall=0.1, ratio=1.0, nlayers=1)
    @test_throws ArgumentError mesh_boundary_layer(face; hwall=-0.1, ratio=1.2, nlayers=1)
    @test_throws ArgumentError mesh_boundary_layer(face; hwall=true, ratio=1.2, nlayers=1)
    @test_throws ArgumentError mesh_boundary_layer(face; hwall=0.1, ratio=true, nlayers=1)
    @test_throws ArgumentError mesh_boundary_layer(face; hwall=0.1, ratio=1.2, nlayers=true)
    @test_throws ArgumentError mesh_boundary_layer(face; hwall=0.1, ratio=1.2,
                                                    nlayers=big(typemax(Int))+1)
    @test_throws ArgumentError mesh_boundary_layer(face; hwall=0.1, ratio=1.2,
                                                    nlayers=1, max_prisms=true)
    @test_throws ArgumentError mesh_boundary_layer(face; hwall=0.1, ratio=1.2,
                                                    nlayers=1, max_prisms=0)
    @test_throws ArgumentError mesh_boundary_layer(face; hwall=floatmax(Float64),
                                                    ratio=2.0, nlayers=2)
    @test_throws ArgumentError mesh_boundary_layer(face; hwall=0.1, ratio=1.2,
                                                    nlayers=typemax(Int),
                                                    max_prisms=typemax(Int))
    isolated=Mesh(hcat(coords,[2.0,2.0,0.0]);tris=tris)
    @test_throws ArgumentError mesh_boundary_layer(isolated;hwall=0.1,ratio=1.2,
                                                    nlayers=1)
    invalid=Mesh(coords;tris=reshape(Int32[1,1,2],3,1))
    @test !Tessella.MeshTypes.validate(invalid).ok
    @test_throws ArgumentError mesh_boundary_layer(invalid;hwall=0.1,ratio=1.2,
                                                   nlayers=1)
end

@testset "area-weighted boundary-layer normals" begin
    # At the shared edge the incident areas are 1/2 and 1, with unit normals
    # +z and +y. Their area-weighted direction is therefore (0,2,1)/√5.
    coords=Float64[0 1 0 0; 0 0 1 0; 0 0 0 2]
    tris=Int32[1 2; 2 1; 3 4]
    expected=Float64[0,2,1]/sqrt(5)
    hw=0.125
    for winding in (1,-1)
        faces=winding==1 ? tris : tris[[2,1,3],:]
        surface=Mesh(coords;tris=faces)
        saved=copy(surface.coords)
        layer=mesh_boundary_layer(surface;hwall=hw,ratio=1.5,nlayers=2)
        @test validate(layer).ok
        @test layer.coords[:,5]≈hw*winding*expected atol=8eps(Float64)
        @test layer.coords[:,9]≈2.5hw*winding*expected atol=8eps(Float64)
        @test surface.coords==saved
    end

    # Splitting the +y face across the edge opposite vertex 1 preserves the
    # total incident area vector there; area-squared weighting violates this.
    subdivided=Mesh(hcat(coords,(coords[:,2]+coords[:,4])/2);
                    tris=Int32[1 2 5; 2 1 1; 3 5 4])
    layer=mesh_boundary_layer(subdivided;hwall=hw,ratio=1.5,nlayers=1)
    @test validate(layer).ok
    @test layer.coords[:,6]≈hw*expected atol=8eps(Float64)

    # The filled path has its own normal accumulation. At corner 1 of this
    # 1×2×3 box, the incident x/y/z-normal triangle areas sum to 3,3,2.
    wall=Tessella.Geometry.box_surface(0.,1.,0.,2.,0.,3.)
    filled=mesh_boundary_layer_filled(wall;hwall=hw,ratio=1.5,nlayers=1)
    @test validate(filled).ok
    @test ==(_bl_interface_faces(filled,ntris(wall))...)
    @test filled.coords[:,9]≈hw*Float64[3,3,2]/sqrt(22) atol=8eps(Float64)
    prism_volume,tet_volume=_bl_mixed_volumes(filled)
    @test prism_volume>0 && tet_volume>0
    @test prism_volume+tet_volume≈6 rtol=1e-12
end

@testset "2-D boundary-layer quads" begin
    # Unit segment along x, left-normal +y. Area = length * H.
    coords=Float64[0 1; 0 0; 0 0]
    segs=Int32[1; 2;;]
    edge=Mesh(coords; segs=segs)
    hw=0.1; ra=1.2; nl=2
    H=hw*(ra^nl-1)/(ra-1)
    bl=mesh_boundary_layer_2d(edge; hwall=hw, ratio=ra, nlayers=nl)
    @test validate(bl).ok
    @test mixed_crc(bl).sha=="bb9e1fb9a0f0e56de42287ff3f85dd93ea3c7115cc9e51d05a6845d97ce8122b"
    quads=only(b for b in bl.blocks if b.msh==3)
    @test size(quads.nodes,2)==nl
    @test _bl_quad_area(bl)≈H atol=1e-12
    @test maximum(bl.coords[2,:])≈H atol=1e-12
    @test_throws ArgumentError mesh_boundary_layer_2d(edge; hwall=hw, ratio=1.0, nlayers=1)
    reversed=Mesh(coords;segs=Int32[2;1;;])
    reverse_bl=mesh_boundary_layer_2d(reversed;hwall=hw,ratio=ra,nlayers=1)
    @test minimum(reverse_bl.coords[2,:])≈-hw atol=1e-12
    @test maximum(reverse_bl.coords[2,:])==0.0
    @test_throws ArgumentError mesh_boundary_layer_2d(edge;hwall=true,ratio=ra,nlayers=1)
    @test_throws ArgumentError mesh_boundary_layer_2d(edge;hwall=hw,ratio=ra,nlayers=true)
    @test_throws ArgumentError mesh_boundary_layer_2d(edge;hwall=hw,ratio=ra,nlayers=1,
                                                      fan_elements=true)
    @test_throws ArgumentError mesh_boundary_layer_2d(edge;hwall=hw,ratio=ra,nlayers=1,
                                                      max_cells=true)
    @test_throws ArgumentError mesh_boundary_layer_2d(edge;hwall=hw,ratio=ra,nlayers=1,
                                                      max_cells=0)
    @test_throws ArgumentError mesh_boundary_layer_2d(edge;hwall=hw,ratio=ra,
                                                      nlayers=typemax(Int),
                                                      max_cells=typemax(Int))

    incoherent=Mesh(Float64[0 1 2;0 0 0;0 0 0];
                    segs=reshape(Int32[1,2,3,2],2,2))
    @test_throws ArgumentError mesh_boundary_layer_2d(incoherent;hwall=hw,ratio=ra,
                                                      nlayers=1)
    isolated=Mesh(Float64[0 1 2;0 0 0;0 0 0];segs=Int32[1;2;;])
    @test_throws ArgumentError mesh_boundary_layer_2d(isolated;hwall=hw,ratio=ra,
                                                      nlayers=1)
end

# The plane test admits the rounding of the coordinates themselves: a tilted
# segment at x=1e5 or 1e6 sits 4e-12 to 1.6e-11 off its plane, beyond the
# span-relative 1.8e-12 that was the whole tolerance.
@testset "2-D boundary layer on a tilted plane far from the origin" begin
    for x0 in (0.0,1e5,1e6)
        curve=Mesh([x0 x0+0.1;0 0;0 0.1];segs=Int32[1;2;;])
        bl=mesh_boundary_layer_2d(curve;hwall=0.01,ratio=1.2,nlayers=2,plane_normal=(1,0,-1))
        @test validate(bl).ok
        @test _bl_quad_area(bl)≈sqrt(0.02)*0.01*(1+1.2) rtol=1e-9
    end
end

@testset "2-D boundary layers on general planes" begin
    # An exact vertical-plane fixture supplies a stable CRC independent of the
    # floating rigid-motion oracle below. +x × +z points toward -y.
    vertical=Mesh(Float64[1 1;2 2;3 5];segs=Int32[1;2;;])
    vertical_bl=mesh_boundary_layer_2d(
        vertical;hwall=0.125,ratio=1.5,nlayers=2,plane_normal=(1,0,0))
    @test validate(vertical_bl).ok
    @test mixed_crc(vertical_bl).sha==
          "49e70bbffb8fd2121a526c35a5ca51ab87ea19790bd715d52a147a21535b3e19"
    @test vertical_bl.coords==Float64[
        1 1 1 1 1 1;
        2 2 1.875 1.875 1.6875 1.6875;
        3 5 3 5 3 5]
    @test _bl_quad_area(vertical_bl)==0.625
    @test vertical_bl.coords==mesh_boundary_layer_2d(
        vertical;hwall=0.125,ratio=1.5,nlayers=2,
        plane_normal=Float64[2,0,0]).coords
    @test vertical_bl.coords==mesh_boundary_layer_2d(
        vertical;hwall=0.125,ratio=1.5,nlayers=2,
        plane_normal=(floatmax(Float64),0,0)).coords
    opposite=mesh_boundary_layer_2d(
        vertical;hwall=0.125,ratio=1.5,nlayers=1,plane_normal=(-1,0,0))
    @test minimum(opposite.coords[2,:])==2.0
    @test maximum(opposite.coords[2,:])==2.125

    # Independent rigid-motion oracle: rotate and translate an x/y corner fan,
    # then require every output node and every connectivity record to transform
    # identically in a genuinely tilted plane.
    base_coords=Float64[0 1 1;0 0 1;0 0 0]
    segments=reshape(Int32[1,2,2,3],2,2)
    base_curve=Mesh(base_coords;segs=segments)
    base=mesh_boundary_layer_2d(
        base_curve;hwall=0.1,ratio=1.5,nlayers=2,
        fans=(2,),fan_elements=3)
    ex=(inv(sqrt(2.0)),inv(sqrt(2.0)),0.0)
    ey=(-inv(sqrt(6.0)),inv(sqrt(6.0)),2inv(sqrt(6.0)))
    normal=(ex[2]*ey[3]-ex[3]*ey[2],
            ex[3]*ey[1]-ex[1]*ey[3],
            ex[1]*ey[2]-ex[2]*ey[1])
    translation=(1.25,-2.5,3.75)
    rigid(point)=(translation[1]+point[1]*ex[1]+point[2]*ey[1],
                  translation[2]+point[1]*ex[2]+point[2]*ey[2],
                  translation[3]+point[1]*ex[3]+point[2]*ey[3])
    tilted_coords=Matrix{Float64}(undef,3,size(base_coords,2))
    for index in axes(base_coords,2)
        transformed=rigid((base_coords[1,index],base_coords[2,index],
                           base_coords[3,index]))
        tilted_coords[:,index].=transformed
    end
    tilted_curve=Mesh(tilted_coords;segs=segments)
    tilted=mesh_boundary_layer_2d(
        tilted_curve;hwall=0.1,ratio=1.5,nlayers=2,
        fans=(2,),fan_elements=3,plane_normal=normal)
    @test validate(tilted).ok
    @test [block.msh for block in tilted.blocks]==
          [block.msh for block in base.blocks]
    @test all(first.nodes==second.nodes
              for (first,second) in zip(tilted.blocks,base.blocks))
    @test all(first.tags==second.tags
              for (first,second) in zip(tilted.blocks,base.blocks))
    maximum_error=0.0
    for index in axes(base.coords,2)
        expected=rigid((base.coords[1,index],base.coords[2,index],
                        base.coords[3,index]))
        for coordinate in 1:3
            maximum_error=max(
                maximum_error,abs(tilted.coords[coordinate,index]-
                                  expected[coordinate]))
        end
    end
    @test maximum_error<=2eps(Float64)
    @test _bl_quad_area(tilted)≈_bl_quad_area(base) atol=64eps(Float64)
    @test maximum(abs(
        (tilted.coords[1,index]-translation[1])*normal[1]+
        (tilted.coords[2,index]-translation[2])*normal[2]+
        (tilted.coords[3,index]-translation[3])*normal[3])
        for index in axes(tilted.coords,2))<=64eps(Float64)

    rng=MersenneTwister(0x71a9)
    worst_scaled_error=0.0
    for _ in 1:128
        raw_normal=Tuple(randn(rng,3))
        raw_length=hypot(raw_normal...)
        random_normal=ntuple(i->raw_normal[i]/raw_length,3)
        reference=abs(random_normal[1])<0.8 ? (1.0,0.0,0.0) : (0.0,1.0,0.0)
        raw_ex=(reference[2]*random_normal[3]-reference[3]*random_normal[2],
                reference[3]*random_normal[1]-reference[1]*random_normal[3],
                reference[1]*random_normal[2]-reference[2]*random_normal[1])
        ex_length=hypot(raw_ex...)
        random_ex=ntuple(i->raw_ex[i]/ex_length,3)
        random_ey=(random_normal[2]*random_ex[3]-random_normal[3]*random_ex[2],
                   random_normal[3]*random_ex[1]-random_normal[1]*random_ex[3],
                   random_normal[1]*random_ex[2]-random_normal[2]*random_ex[1])
        random_origin=Tuple(10randn(rng,3))
        random_rigid(point)=(
            random_origin[1]+point[1]*random_ex[1]+point[2]*random_ey[1],
            random_origin[2]+point[1]*random_ex[2]+point[2]*random_ey[2],
            random_origin[3]+point[1]*random_ex[3]+point[2]*random_ey[3])
        random_coords=Matrix{Float64}(undef,3,size(base_coords,2))
        for index in axes(base_coords,2)
            transformed=random_rigid((base_coords[1,index],base_coords[2,index],0.0))
            random_coords[:,index].=transformed
        end
        random_mesh=mesh_boundary_layer_2d(
            Mesh(random_coords;segs=segments);
            hwall=0.1,ratio=1.5,nlayers=2,fans=(2,),fan_elements=3,
            plane_normal=random_normal)
        validate(random_mesh).ok || error("random general-plane mesh did not validate")
        all(first.nodes==second.nodes
            for (first,second) in zip(random_mesh.blocks,base.blocks)) ||
            error("random general-plane topology differs")
        for index in axes(base.coords,2)
            expected=random_rigid((base.coords[1,index],base.coords[2,index],0.0))
            tolerance=4096eps(Float64)*max(maximum(abs,expected),1.0)
            for coordinate in 1:3
                worst_scaled_error=max(
                    worst_scaled_error,
                    abs(random_mesh.coords[coordinate,index]-expected[coordinate])/
                    tolerance)
            end
        end
    end
    @test worst_scaled_error<=1.0

    @test_throws ArgumentError mesh_boundary_layer_2d(
        vertical;hwall=0.1,ratio=1.2,nlayers=1,plane_normal=nothing)
    @test_throws ArgumentError mesh_boundary_layer_2d(
        vertical;hwall=0.1,ratio=1.2,nlayers=1,plane_normal=(1,0))
    @test_throws ArgumentError mesh_boundary_layer_2d(
        vertical;hwall=0.1,ratio=1.2,nlayers=1,plane_normal=(1,true,0))
    @test_throws ArgumentError mesh_boundary_layer_2d(
        vertical;hwall=0.1,ratio=1.2,nlayers=1,plane_normal=(0,0,0))
    @test_throws ArgumentError mesh_boundary_layer_2d(
        vertical;hwall=0.1,ratio=1.2,nlayers=1,plane_normal=(Inf,0,0))
    off_plane=Mesh(Float64[1 1.01;2 2;3 5];segs=Int32[1;2;;])
    @test_throws ArgumentError mesh_boundary_layer_2d(
        off_plane;hwall=0.1,ratio=1.2,nlayers=1,plane_normal=(1,0,0))
    unrepresentable_offset=Mesh(
        Float64[1.0e300 1.0e300;1.0e300 1.0e300;0 1];segs=Int32[1;2;;])
    @test_throws ArgumentError mesh_boundary_layer_2d(
        unrepresentable_offset;hwall=0.1,ratio=1.2,nlayers=1,
        plane_normal=(1,0,0))
    # This sharp turn has positive total shoelace area in its first strip cell,
    # but one exact corner Jacobian is reversed; total area alone is insufficient.
    concave_strip=Mesh(
        Float64[0 1 -4.198852057097053;0 0 1.2553115770725105;0 0 0];
        segs=reshape(Int32[1,2,2,3],2,2))
    concave_error=try
        mesh_boundary_layer_2d(
            concave_strip;hwall=1.0,ratio=1.2,nlayers=1)
        nothing
    catch err
        err
    end
    @test concave_error isa ArgumentError
    @test occursin("corner Jacobian",sprint(showerror,concave_error))
end

@testset "2-D boundary-layer closed square" begin
    coords=Float64[0 1 1 0; 0 0 1 1; 0 0 0 0]
    segs=Int32[1 2 3 4; 2 3 4 1]
    square=Mesh(coords; segs=segs)
    hw=0.05; ra=1.4; nl=1
    H=hw*(ra^nl-1)/(ra-1)
    @test H==hw
    bl=mesh_boundary_layer_2d(square; hwall=hw, ratio=ra, nlayers=nl)
    @test validate(bl).ok
    quads=only(b for b in bl.blocks if b.msh==3)
    @test size(quads.nodes,2)==4
    # Vertex-normal extrusion: inner side 1-H√2, strip area 2√2 H - 2 H^2.
    expected=2*sqrt(2)*H - 2*H^2
    @test _bl_quad_area(bl)≈expected atol=1e-12
end

@testset "2-D boundary-layer corner fan" begin
    coords=Float64[0 1 1; 0 0 1; 0 0 0]
    segs=reshape(Int32[1,2,2,3],2,2)
    ell=Mesh(coords; segs=segs)
    hw=0.1; ra=1.5; nl=2; nfan=2
    H=hw*(ra^nl-1)/(ra-1)
    bl=mesh_boundary_layer_2d(ell; hwall=hw, ratio=ra, nlayers=nl, fans=(2,), fan_elements=nfan)
    @test validate(bl).ok
    tris=only(b for b in bl.blocks if b.msh==2)
    quads=only(b for b in bl.blocks if b.msh==3)
    @test size(tris.nodes,2)==nfan
    @test size(quads.nodes,2)==2*nl + nfan*(nl-1)
    # Two unit legs of height H plus a polygonal quarter-disk of radii
    # r_k = hwall*(ratio^k-1)/(ratio-1). Each of nfan equal wedges has
    # area 0.5*sin(π/(2 nfan))*(r_k^2 - r_{k-1}^2).
    α=π/(2*nfan)
    r0=0.0
    fan_area=0.0
    for k in 1:nl
        rk=hw*(ra^k-1)/(ra-1)
        fan_area+=nfan*0.5*sin(α)*(rk^2-r0^2)
        r0=rk
    end
    @test _bl_quad_area(bl)≈2*H + fan_area atol=1e-12
    @test_throws ArgumentError mesh_boundary_layer_2d(ell; hwall=hw, ratio=ra, nlayers=nl,
                                                     fans=(1,), fan_elements=nfan)
    @test_throws ArgumentError mesh_boundary_layer_2d(ell; hwall=hw, ratio=ra, nlayers=nl,
                                                     fans=(2,), fan_elements=1)
    @test_throws ArgumentError mesh_boundary_layer_2d(ell; hwall=hw, ratio=ra, nlayers=nl,
                                                     fans=(true,), fan_elements=nfan)
    @test_throws ArgumentError mesh_boundary_layer_2d(ell; hwall=hw, ratio=ra, nlayers=nl,
                                                     fans=(2.0,), fan_elements=nfan)
    @test_throws ArgumentError mesh_boundary_layer_2d(ell; hwall=hw, ratio=ra, nlayers=nl,
                                                     fans=(big(typemax(Int))+1,),
                                                     fan_elements=nfan)
end

@testset "filled prismatic boundary layer" begin
    # Unit cube wall: two inward layers leave a core that must close the volume.
    cube=Tessella.Geometry.box_surface(0.0,1.0,0.0,1.0,0.0,1.0)
    m=mesh_boundary_layer_filled(cube; hwall=0.1, ratio=1.2, nlayers=2)
    @test validate(m).ok
    nv=8
    prisms=only(b for b in m.blocks if b.msh==6)
    tets=only(b for b in m.blocks if b.msh==4)
    @test size(prisms.nodes,2)==ntris(cube)*2
    @test size(tets.nodes,2)>0
    vp,vt=_bl_mixed_volumes(m)
    @test vp+vt≈1.0 rtol=1e-12
    # Layers grow against an outward winding: the prisms were emitted with
    # every corner Jacobian negative. Both windings give right-handed prisms.
    @test all(>(0),_bl_prism_corner_dets(m))
    inward=Mesh(cube.coords;tris=cube.tris[[1,3,2],:])
    @test all(>(0),_bl_prism_corner_dets(
        mesh_boundary_layer_filled(inward; hwall=0.1, ratio=1.2, nlayers=2)))
    # Volumes are summed about a point of each surface: about the origin the
    # divergence terms grew as |x|^3 and broke the 1e-9 identities from an
    # offset of 300 (and the winding sign itself near 1e6).
    for offset in (1e3,1e6)
        shifted=Tessella.Geometry.box_surface(offset,offset+1,offset,offset+1,offset,offset+1)
        far=mesh_boundary_layer_filled(shifted; hwall=0.1, ratio=1.2, nlayers=2)
        @test validate(far).ok
        @test all(>(0),_bl_prism_corner_dets(far))
        @test sum(_bl_mixed_volumes(far))≈1.0 rtol=1e-9
    end
    # Interface conformity: every last-layer node is shared with the tet block.
    capids=Set(2nv+1:3nv)
    tetnodes=Set(Int(tets.nodes[i,c]) for c in axes(tets.nodes,2), i in 1:4)
    @test capids ⊆ tetnodes
    @test ==(_bl_interface_faces(m,ntris(cube))...)

    # Recovery feature tests must use cap identities after volume node sorting.
    cap=Mesh(m.coords[:,2nv+1:3nv];tris=cube.tris)
    core=Mesh(m.coords;tets=tets.nodes)
    permutation=reverse(1:size(core.coords,2))
    shuffled=Mesh(core.coords[:,permutation];tets=invperm(permutation)[core.tets])
    @test Tessella.BoundaryLayer._tet_edge_set(core,cap)==
          Tessella.BoundaryLayer._tet_edge_set(shuffled,cap)
    @test Tessella.BoundaryLayer._tet_face_set(core,cap)==
          Tessella.BoundaryLayer._tet_face_set(shuffled,cap)

    # A valid refined core has the same volume and cap area, but its boundary
    # midpoint nodes cannot meet the unchanged first-order prism caps.
    refined=Tessella.Refine.refine_uniform(core)
    cap_keys=Dict(Tuple(cap.coords[:,i])=>2nv+i for i in 1:nv)
    reason=Ref("")
    merged=Tessella.BoundaryLayer._merge_fill(refined,cap_keys,3nv,"test",reason)
    @test merged!==nothing
    wall_faces=[NTuple{3,Int}[Tuple(Int.(f)) for f in eachcol(cube.tris)]]
    rejected=Tessella.BoundaryLayer._assemble_and_certify(
        merged...,refined,m.coords[:,1:3nv],cap.coords,prisms.nodes,
        cube.tris,2nv,ntris(cube),10_000,wall_faces,[collect(1:ntris(cube))],
        Set{Int}(),[1.0],"test",reason)
    @test rejected===nothing
    @test reason[]=="core boundary does not match the prism cap facets"

    # A through-hole cap has no single interior kernel: the fallback must not
    # fill its hole with a convex fan when exact interface recovery fails.
    tunnel=Tessella.Geometry.box_tunnel_surface(0.,3.,0.,3.,0.,1.,1.,2.,1.,2.)
    facets=NTuple{3,Int32}[Tuple(f) for f in eachcol(tunnel.tris)]
    @test Tessella.Mesh3D._rb_fan_steiner(tunnel.coords[1,:],tunnel.coords[2,:],
                                      tunnel.coords[3,:],facets)===nothing

    # Annulus: outer solid wall + inner cavity wall.
    outer=Tessella.Geometry.sphere_surface((0.0,0.0,0.0),1.0)
    inner=Tessella.Geometry.sphere_surface((0.0,0.0,0.0),0.4)
    n1=size(outer.coords,2)
    shell=Mesh(hcat(outer.coords,inner.coords);
               tris=hcat(outer.tris, inner.tris .+ Int32(n1)))
    ann=mesh_boundary_layer_filled(shell; hwall=0.04, ratio=1.25, nlayers=2,
                                   cavities=(2,))
    @test validate(ann).ok
    _,at=_bl_mixed_volumes(ann)
    Vout=4/3*pi; Vin=4/3*pi*0.4^3
    # The vertex-normal offset eats more than an ideal offset, so the filled
    # core must sit strictly between zero and the analytic annulus volume.
    @test 0 < at < (Vout-Vin)
    # Wall nesting is classified with facet-relative ray thresholds: with the
    # absolute ones every facet of the 1e-7 annulus was skipped and the walls
    # were refused as approaching within the layer depth.
    tiny=1e-7
    small_shell=Mesh(tiny.*hcat(outer.coords,inner.coords);
                     tris=hcat(outer.tris, inner.tris .+ Int32(n1)))
    small_ann=mesh_boundary_layer_filled(small_shell; hwall=0.04tiny, ratio=1.25,
                                         nlayers=2, cavities=(2,))
    @test validate(small_ann).ok
    @test _bl_mixed_volumes(small_ann)[2]≈at*tiny^3 rtol=1e-6

    # Blockers: oversized layers fold the shell and violate its identity.
    @test_throws ErrorException mesh_boundary_layer_filled(cube; hwall=0.6,
                                                           ratio=1.05, nlayers=2)
    # Open surface has no enclosed interior to fill.
    open_sq=Mesh(Float64[0 1 1; 0 0 1; 0 0 0]; tris=[1 2 3]')
    @test_throws ArgumentError mesh_boundary_layer_filled(open_sq; hwall=0.1,
                                                          ratio=1.2, nlayers=2)
    # Cavity bookkeeping.
    @test_throws ArgumentError mesh_boundary_layer_filled(shell; hwall=0.04,
        ratio=1.25, nlayers=2, cavities=(1,2))
    @test_throws ArgumentError mesh_boundary_layer_filled(shell; hwall=0.04,
        ratio=1.25, nlayers=2, cavities=(5,))
    @test_throws ArgumentError mesh_boundary_layer_filled(shell; hwall=0.04,
        ratio=1.25, nlayers=2, cavities=(2,2))
    @test_throws ArgumentError mesh_boundary_layer_filled(cube;hwall=true,ratio=1.2,
                                                          nlayers=1)
    @test_throws ArgumentError mesh_boundary_layer_filled(cube;hwall=0.1,ratio=1.2,
                                                          nlayers=true)
    @test_throws ArgumentError mesh_boundary_layer_filled(cube;hwall=0.1,ratio=1.2,
                                                          nlayers=1,max_prisms=true)
    @test_throws ArgumentError mesh_boundary_layer_filled(cube;hwall=0.1,ratio=1.2,
                                                          nlayers=1,max_tets=true)
    @test_throws ArgumentError mesh_boundary_layer_filled(cube;hwall=0.1,ratio=1.2,
                                                          nlayers=1,cavities=(true,))
    @test_throws ArgumentError mesh_boundary_layer_filled(cube;hwall=0.1,ratio=1.2,
                                                          nlayers=1,
                                                          cavities=(big(typemax(Int))+1,))
end
