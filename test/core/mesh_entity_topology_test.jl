# SPDX-FileCopyrightText: 2026 Jake Liu
# SPDX-License-Identifier: MIT

using Test, Tessella
using Tessella.Elements: ElementBlock, MixedMesh, lagrange_nodes, msh_num_nodes
using Tessella.MeshTypes: unique_edges, unique_faces

const _TOPOLOGY=Tessella.MeshEntityTopology

_cells(mesh::Mesh)=[(1,mesh.segs),(2,mesh.tris),(4,mesh.tets)]
_cells(mesh::MixedMesh)=[(Int(block.msh),block.nodes) for block in mesh.blocks]
function _edges(mesh,topology=nothing)
    for (type,cells) in _cells(mesh)
        topology=_TOPOLOGY._mesh_edge_topology_for_cells(mesh,topology,cells,type)
    end
    return topology
end
function _faces(mesh,topology=nothing)
    for (type,cells) in _cells(mesh)
        type==1 && continue
        topology=_TOPOLOGY._mesh_face_topology_for_solin_cells(mesh,topology,cells,type)
    end
    return topology
end
_groups(nodes,n)=Set(Tuple(sort(Int32.(nodes[i:i+n-1]))) for i in 1:n:length(nodes))

@testset "edges and faces of every cell type" begin
    for (family,edges,triangles,quadrangles) in
            ((2,3,1,0),(3,4,0,1),(4,6,4,0),(5,12,0,6),(6,9,2,3),(7,8,4,1)), order in 1:2
        type=order==1 ? family : family+7
        mesh=MixedMesh(lagrange_nodes(type),
            [ElementBlock(type,reshape(Int32.(1:msh_num_nodes(type)),:,1))])
        edge_catalog,face_catalog=_edges(mesh),_faces(mesh)
        tags,nodes=_TOPOLOGY._mesh_all_edges(edge_catalog)
        @test tags==1:edges
        @test _TOPOLOGY._mesh_edges(edge_catalog,mesh,nodes)[1]==tags
        found=UInt64[]
        for (kind,count) in ((3,triangles),(4,quadrangles))
            tags,nodes=_TOPOLOGY._mesh_all_faces(face_catalog,kind)
            @test length(tags)==count
            @test _TOPOLOGY._mesh_faces(face_catalog,mesh,kind,nodes)==(tags,zeros(Int32,count))
            append!(found,tags)
        end
        @test sort(found)==1:triangles+quadrangles
        # A catalog that has everything is returned as it is.
        @test _edges(mesh,edge_catalog)===edge_catalog
        @test _faces(mesh,face_catalog)===face_catalog
    end
end

# Two tetrahedra with a common triangle, two boundary triangles and an
# unused node.
const _FIXTURE=Mesh(Float64[0 1 0 0 1 2;0 0 1 0 1 1;0 0 0 1 1 0];
    segs=Int32[1 3;2 1],tris=Int32[1 3;2 2;3 4],tets=Int32[1 1;2 3;3 2;4 5])

@testset "queries by nodes" begin
    edges,faces=_edges(_FIXTURE),_faces(_FIXTURE)
    @test _groups(_TOPOLOGY._mesh_all_edges(edges)[2],2)==
        Set(unique_edges(_FIXTURE.tris,_FIXTURE.tets))
    @test _groups(_TOPOLOGY._mesh_all_faces(faces,3)[2],3)==
        Set(unique_faces(_FIXTURE.tris,_FIXTURE.tets))
    tags,orientations=_TOPOLOGY._mesh_edges(edges,_FIXTURE,[1,2,2,1,1,5,5,1])
    @test tags[1]==tags[2]!=tags[3]==tags[4]
    @test orientations==[1,-1,1,-1]
    tags,_=_TOPOLOGY._mesh_faces(faces,_FIXTURE,3,[1,2,3,1,3,2,2,1,3,2,3,1,3,1,2,3,2,1])
    @test allequal(tags)
    # The results are copies.
    fill!(_TOPOLOGY._mesh_all_edges(edges)[1],99)
    @test _TOPOLOGY._mesh_all_edges(edges)[1]==1:9
    @test _TOPOLOGY._mesh_edges(nothing,_FIXTURE,UInt64[])==(UInt64[],Int32[])
    @test _TOPOLOGY._mesh_all_faces(nothing,3)==(UInt64[],UInt64[])
    for nodes in (1,[1],Any[true,2],Any[missing,2],Any[big(2)^70,2],[0,1],[1,7],[1,1],[4,5])
        @test_throws ArgumentError _TOPOLOGY._mesh_edges(edges,_FIXTURE,nodes)
    end
    for (kind,nodes) in ((true,Int[]),(big(2)^70,Int[]),(2,Int[]),(3,1),(3,[1,2]),
            (3,[1,1,2]),(3,[1,4,5]),(4,[1,2,3,4]))
        @test_throws ArgumentError _TOPOLOGY._mesh_faces(faces,_FIXTURE,kind,nodes)
    end
    @test_throws ArgumentError _edges(Mesh(zeros(3,1);segs=Int32[1;1;;]))
    @test_throws ArgumentError _faces(Mesh(zeros(3,2);tris=Int32[1;2;1;;]))
end

@testset "given edges and faces" begin
    add_edges(topology,tags,nodes)=_TOPOLOGY._mesh_add_edges(topology,_FIXTURE,tags,nodes)
    add_faces(topology,kind,tags,nodes)=
        _TOPOLOGY._mesh_add_faces(topology,_FIXTURE,kind,tags,nodes)
    # They keep their tags and node order; generated ones take other tags.
    edges=_edges(_FIXTURE,add_edges(nothing,[3,typemax(UInt64)],[5,6,5,2]))
    @test _TOPOLOGY._mesh_edges(edges,_FIXTURE,[5,6,2,5,5,2])==
        ([3,typemax(UInt64),typemax(UInt64)],[1,1,-1])
    @test allunique(_TOPOLOGY._mesh_all_edges(edges)[1])
    @test length(_TOPOLOGY._mesh_all_edges(edges)[1])==10
    faces=add_faces(add_faces(nothing,3,[100,300],[1,4,5,1,2,5]),4,[2],[1,2,4,6])
    faces=_faces(_FIXTURE,faces)
    @test _TOPOLOGY._mesh_faces(faces,_FIXTURE,3,[5,4,1,5,2,1])[1]==[100,300]
    @test _TOPOLOGY._mesh_faces(faces,_FIXTURE,4,[6,4,2,1])[1]==[2]
    tags=vcat((_TOPOLOGY._mesh_all_faces(faces,kind)[1] for kind in 3:4)...)
    @test allunique(tags) && length(tags)==9
    # The same edge or face again is no change.
    same=add_edges(edges,[3],[6,5])
    @test _TOPOLOGY._mesh_all_edges(same)==_TOPOLOGY._mesh_all_edges(edges)
    # Errors change nothing.
    before=_TOPOLOGY._mesh_all_edges(edges),_TOPOLOGY._mesh_all_faces(faces,3)
    for (tags,nodes) in ((1,[1,6]),([400],1),([400],[1]),(Any[true],[1,6]),
            (Any[missing],[1,6]),([0],[1,6]),([-1],[1,6]),(Any[big(2)^70],[1,6]),
            ([400],[1,7]),([400],[6,6]),([400],[5,6]),([3],[1,6]),([400,3],[1,6,3,6]))
        @test_throws ArgumentError add_edges(edges,tags,nodes)
    end
    for (kind,tags,nodes) in ((5,Int[],Int[]),(3,1,[1,2,6]),(3,[500],1),(3,[500],[1,2]),
            (3,Any[true],[1,2,6]),(3,[0],[1,2,6]),(3,[500],[1,2,7]),(3,[500],[1,1,6]),
            (3,[500],[1,4,5]),(4,[100],[1,2,3,6]),(3,[500,100],[1,2,6,2,4,6]))
        @test_throws ArgumentError add_faces(faces,kind,tags,nodes)
    end
    @test (_TOPOLOGY._mesh_all_edges(edges),_TOPOLOGY._mesh_all_faces(faces,3))==before
end
