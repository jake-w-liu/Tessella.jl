"""
Delaunay triangulations of points in the plane and in space, without a model. Points are
numbered from 1.
"""
module algorithm
import ...Mesh2D,...Mesh3D,...Hxt,...TetgenBR

function _points(coordinates,dim::Int,caller)
    values=Vector{Float64}(vec(collect(coordinates)))
    length(values)%dim==0 || throw(ArgumentError(
        "$caller: the number of coordinates must be a multiple of $dim"))
    all(isfinite,values) || throw(ArgumentError("$caller: coordinates must be finite"))
    return ntuple(k->values[k:dim:end],dim)
end

function _simplices(numbers,size::Int,count::Int,caller,what)
    values=vec(collect(numbers))
    length(values)%size==0 || throw(ArgumentError(
        "$caller: the number of points in $what must be a multiple of $size"))
    all(v->v isa Integer && !(v isa Bool) && 1<=v<=count,values) || throw(ArgumentError(
        "$caller: $what must name points in 1:$count"))
    return [ntuple(k->Int(values[size*(i-1)+k]),size) for i in 1:length(values)÷size]
end

# The first of the points at one place stands for all of them.
function _first_points(place)
    first_of=Dict{Int,Int}()
    for (point,unique) in enumerate(place)
        get!(first_of,Int(unique),point)
    end
    return first_of
end

"""
    triangulate(coordinates, edges=[]) -> triangles

Delaunay triangulation of the points `x1, y1, x2, y2, ...`. The result has the points of
the triangles one after the other, counterclockwise, and covers the convex hull. `edges`
are pairs of points that the triangulation connects. Points on one line give no triangles.
"""
function triangulate(coordinates,edges=Int[])
    caller="algorithm.triangulate"
    x,y=_points(coordinates,2,caller)
    pairs=_simplices(edges,2,length(x),caller,"edges")
    triangles=UInt[]
    length(x)<3 && return triangles
    first_of=_first_points(last(Mesh2D.dedup_points(x,y)))
    T=isempty(pairs) ? Mesh2D.delaunay2d(x,y) : Mesh2D.constrained_delaunay(x,y,pairs)
    for t in eachindex(T.alive)
        T.alive[t] && !Mesh2D._is_ghost_tri(T,t) || continue
        append!(triangles,(first_of[Int(Mesh2D._vert(T,t,k))] for k in 1:3))
    end
    return triangles
end

"""
    tetrahedralize(coordinates, triangles=[]) -> (tetrahedra, steiner)

Delaunay tetrahedralization of the points `x1, y1, z1, x2, ...`. `tetrahedra` has the
points of the tetrahedra, of positive volume, one after the other. They fill the convex
hull. `triangles` are triples of points that must be faces of it. Where that takes
additional points, `steiner` has their coordinates, and they are numbered after the given
ones. Points on one plane give no tetrahedra.
"""
function tetrahedralize(coordinates,triangles=Int[])
    caller="algorithm.tetrahedralize"
    x,y,z=_points(coordinates,3,caller)
    faces=_simplices(triangles,3,length(x),caller,"triangles")
    tetrahedra=UInt[]
    length(x)<4 && return tetrahedra,Float64[]
    ux,uy,uz,place=Mesh3D._dedup3(x,y,z)
    first_of=_first_points(place)
    if isempty(faces)
        T=Mesh3D.delaunay3d(x,y,z)
        for t in eachindex(T.alive)
            T.alive[t] && !Mesh3D._is_ghost_tet(T,t) || continue
            append!(tetrahedra,(first_of[Int(Mesh3D._vert(T,t,k))] for k in (1,2,4,3)))
        end
        return tetrahedra,Float64[]
    end
    n=length(ux);coord=zeros(4n)
    for i in 1:n
        coord[4i-3],coord[4i-2],coord[4i-1]=ux[i],uy[i],uz[i]
    end
    mesh=Hxt.Mesh(coord)
    info=[Hxt.NodeInfo(0,UInt32(i-1),Hxt.ST_TRYAGAIN) for i in 1:n]
    Hxt.delaunay3d!(mesh,Hxt.DelaunayOptions(Hxt.bbox(mesh),nothing,0,0,0.0,true,false),info,n,true)
    all(node->node.status==Hxt.ST_TRUE,info) || throw(ArgumentError(
        "$caller: a point could not be inserted"))
    rows=UInt32[place[v]-1 for face in faces for v in face]
    node,_,count,steiner=try
        TetgenBR.hxt_recovery(collect(zip(ux,uy,uz)),mesh.node,mesh.neigh,mesh.ntet,rows,
            zeros(UInt32,length(faces)),UInt32[],UInt32[])
    catch error
        error isa TetgenBR.Unsupported || rethrow()
        throw(ArgumentError("$caller: the triangles cannot be recovered: $(error.reason)"))
    end
    number(v)=v<n ? first_of[Int(v)+1] : length(x)+Int(v)-n+1
    for t in 0:count-1
        cell=ntuple(k->node[4t+k],4)
        typemax(UInt32) in cell || append!(tetrahedra,number.(cell))
    end
    return tetrahedra,Float64[c for point in steiner for c in point]
end

end # module algorithm
