# Gmsh 4.15.2's partition entities and partition topology, ported from
# src/mesh/meshPartition.cpp: createNewEntities, divideNonConnectedEntities,
# createPartitionTopology (with assignNewEntityBRep, getReferenceElement,
# assignPartitionBoundary, assignBrep), assignMeshVertices and the ghost cells
# of Graph::assignGhostCells.
#
# Entity tags, element numbers and node ownership follow Gmsh's construction
# order. Gmsh walks its boundary maps (std::unordered_map keyed by MEdge, MFace
# and MVertex*) in the iteration order of libstdc++'s hashtable, which decides
# the tags of interface entities and the numbers of their new elements; that
# order is reproduced by `_GPHashOrder` (GCC 11's prime rehash policy, the
# 32-bit `__prime_list` of the Windows build, FNV-1a hashes of MEdgeHash and
# MFaceHash, MVertexPtrHash = node number). On a build whose standard library
# differs (libc++ on macOS) Gmsh itself numbers these entities differently.
#
# Supported cells: points, lines, triangles, quadrangles, tetrahedra,
# hexahedra, prisms, pyramids and trihedra of any order.

const _GP_PRIMES=UInt64[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,103,109,
    113,127,137,139,149,157,167,179,193,199,211,227,241,257,277,293,313,337,359,383,409,439,467,503,541,577,
    619,661,709,761,823,887,953,1031,1109,1193,1289,1381,1493,1613,1741,1879,2029,2179,2357,2549,2753,2971,
    3209,3469,3739,4027,4349,4703,5087,5503,5953,6427,6949,7517,8123,8783,9497,10273,11113,12011,12983,14033,
    15173,16411,17749,19183,20753,22447,24281,26267,28411,30727,33223,35933,38873,42043,45481,49201,53201,
    57557,62233,67307,72817,78779,85229,92203,99733,107897,116731,126271,136607,147793,159871,172933,187091,
    202409,218971,236897,256279,277261,299951,324503,351061,379787,410857,444487,480881,520241,562841,608903,
    658753,712697,771049,834181,902483,976369,1056323,1142821,1236397,1337629,1447153,1565659,1693859,1832561,
    1982627,2144977,2320627,2510653,2716249,2938679,3179303,3439651,3721303,4026031,4355707,4712381,5098259,
    5515729,5967347,6456007,6984629,7556579,8175383,8844859,9569143,10352717,11200489,12117689,13109983,
    14183539,15345007,16601593,17961079,19431899,21023161,22744717,24607243,26622317,28802401,31160981,
    33712729,36473443,39460231,42691603,46187573,49969847,54061849,58488943,63278561,68460391,74066549,
    80131819,86693767,93793069,101473717,109783337,118773397,128499677,139022417,150406843,162723577,
    176048909,190465427,206062531,222936881,241193053,260944219,282312799,305431229,330442829,357502601,
    386778277,418451333,452718089,489790921,529899637,573292817,620239453,671030513,725980837,785430967,
    849749479,919334987,994618837,1076067617,1164186217,1259520799,1362662261,1474249943,1594975441,
    1725587117,1866894511,2019773507,2185171673,2364114217,2557710269,2767159799,2993761039,3238918481,
    3504151727,3791104843,4101556399,4294967291]
const _GP_FAST_BKT=(2,2,2,3,5,5,7,7,11,11,11,11,13,13)

# libstdc++ `_Prime_rehash_policy::_M_next_bkt` (max load factor 1).
function _gp_next_bkt(n::UInt64)
    n<UInt64(length(_GP_FAST_BKT)) && return n==0 ? (UInt64(1),UInt64(0)) :
        (UInt64(_GP_FAST_BKT[n+1]),UInt64(_GP_FAST_BKT[n+1]))
    last=length(_GP_PRIMES)-1      # lower_bound over [primes+6, last prime)
    i=searchsortedfirst(Base.view(_GP_PRIMES,7:last),n)+6
    i>=last+1 && return (_GP_PRIMES[end],typemax(UInt64))
    return (_GP_PRIMES[i],_GP_PRIMES[i])
end

# The iteration order of a libstdc++ unordered_map with unique keys: a single
# forward list threaded through buckets, a new key inserted at the front of
# its bucket (or of the whole list when the bucket is empty), rehashing by
# `_M_rehash_aux`.
mutable struct _GPHashOrder{K}
    keys::Vector{K}
    codes::Vector{UInt64}
    next::Vector{Int}                # 0 ends the list
    buckets::Vector{Int}             # -1 empty, 0 before-begin, else node
    head::Int
    next_resize::UInt64
    index::Dict{K,Int}
end
_GPHashOrder{K}() where {K}=_GPHashOrder{K}(K[],UInt64[],Int[],Int[-1],0,UInt64(0),Dict{K,Int}())

_gp_next_of(m::_GPHashOrder,p::Int)=p==0 ? m.head : m.next[p]
_gp_set_next!(m::_GPHashOrder,p::Int,v::Int)=(p==0 ? (m.head=v) : (m.next[p]=v);nothing)

function _gp_rehash!(m::_GPHashOrder,n::UInt64)
    buckets=fill(-1,Int(n))
    p=m.head;m.head=0;bbegin=0
    while p!=0
        nxt=m.next[p];bkt=Int(m.codes[p]%n)+1
        if buckets[bkt]==-1
            m.next[p]=m.head;m.head=p;buckets[bkt]=0
            m.next[p]!=0 && (buckets[bbegin]=p)
            bbegin=bkt
        else
            m.next[p]=_gp_next_of(m,buckets[bkt]);_gp_set_next!(m,buckets[bkt],p)
        end
        p=nxt
    end
    m.buckets=buckets
    return nothing
end

# `operator[]`: the node of `key`, inserted if absent.
function _gp_node!(m::_GPHashOrder{K},key::K,code::UInt64) where {K}
    found=get(m.index,key,0)
    found!=0 && return found
    nbkt=UInt64(length(m.buckets));nelt=UInt64(length(m.keys))
    if nelt+1>m.next_resize
        minb=Float64(max(nelt+1,m.next_resize==0 ? UInt64(11) : UInt64(0)))
        if minb>=nbkt
            target=max(UInt64(floor(minb))+1,nbkt*2)
            n,resize=_gp_next_bkt(target)
            m.next_resize=resize
            _gp_rehash!(m,n)
        else
            m.next_resize=nbkt
        end
    end
    push!(m.keys,key);push!(m.codes,code);push!(m.next,0)
    node=length(m.keys);m.index[key]=node
    n=UInt64(length(m.buckets));bkt=Int(code%n)+1
    if m.buckets[bkt]!=-1
        before=m.buckets[bkt]
        m.next[node]=_gp_next_of(m,before);_gp_set_next!(m,before,node)
    else
        m.next[node]=m.head;m.head=node
        if m.next[node]!=0
            m.buckets[Int(m.codes[m.next[node]]%n)+1]=node
        end
        m.buckets[bkt]=0
    end
    return node
end

function _gp_iteration(m::_GPHashOrder)
    order=Int[];p=m.head
    while p!=0;push!(order,p);p=m.next[p];end
    return order
end

# Gmsh's FNV-1a over the bytes of a size_t array (64-bit constants).
function _gp_fnv1a(values::NTuple{N,UInt64}) where {N}
    h=0xcbf29ce484222325
    for v in values,b in 0:7
        h=(h⊻((v>>(8b))&0xff))*0x00000100000001b3
    end
    return h
end

# ── cells ────────────────────────────────────────────────────────────────────
# Gmsh TYPE_* parents. The graph and the topology use the primary vertices;
# edges and faces are listed in the order of MElement::getEdge and getFace.
const _GP_FAMILY=Dict(:pnt=>0,:lin=>1,:tri=>2,:qua=>3,:tet=>4,:hex=>5,:pri=>6,:pyr=>7,:trih=>8)
const _GP_NPRIM=Dict(:pnt=>1,:lin=>2,:tri=>3,:qua=>4,:tet=>4,:hex=>8,:pri=>6,:pyr=>5,:trih=>4)
const _GP_EDGES=Dict{Symbol,Vector{NTuple{2,Int}}}(:pnt=>[],:lin=>[(1,2)],
    :tri=>[(1,2),(2,3),(3,1)],:qua=>[(1,2),(2,3),(3,4),(4,1)],
    :tet=>[(1,2),(2,3),(3,1),(4,1),(4,3),(4,2)],
    :hex=>[(1,2),(1,4),(1,5),(2,3),(2,6),(3,4),(3,7),(4,8),(5,6),(5,8),(6,7),(7,8)],
    :pri=>[(1,2),(1,3),(1,4),(2,3),(2,5),(3,6),(4,5),(4,6),(5,6)],
    :pyr=>[(1,2),(1,4),(1,5),(2,3),(2,5),(3,4),(3,5),(4,5)],
    :trih=>[(1,2),(2,3),(3,4),(4,1),(2,4)])
const _GP_FACES=Dict{Symbol,Vector{Vector{Int}}}(:pnt=>[],:lin=>[],:tri=>[[1,2,3]],:qua=>[[1,2,3,4]],
    :tet=>[[1,3,2],[1,2,4],[1,4,3],[4,2,3]],
    :hex=>[[1,4,3,2],[1,2,6,5],[1,5,8,4],[2,3,7,6],[3,4,8,7],[5,6,7,8]],
    :pri=>[[1,3,2],[4,5,6],[1,2,5,4],[1,4,6,3],[2,3,6,5]],
    :pyr=>[[1,2,5],[4,1,5],[2,3,5],[3,4,5],[1,4,3,2]],
    :trih=>[[1,2,3,4],[1,4,2],[2,4,3]])
_gp_dim(t::Symbol)=t===:pnt ? 0 : t===:lin ? 1 : (t===:tri || t===:qua) ? 2 : 3
# Element storage order inside one entity (GFace: triangles, quadrangles;
# GRegion: tetrahedra, hexahedra, prisms, pyramids, trihedra).
_gp_rank(t::Symbol)=t===:pri ? 3 : t===:pyr ? 4 : t===:trih ? 5 : (t===:qua || t===:hex) ? 2 : 1

# All nodes of each edge, or of each face, of an MSH type
# (`getEdgeVertices`, `getFaceVertices`), in the order of the tables above.
function _gp_edge_nodes(msh)
    spec=msh_spec(msh)
    spec.order<=1 && return [collect(edge) for edge in _GP_EDGES[spec.family]]
    return [collect(Int,pattern) for pattern in _native_cell_edge_patterns(spec)]
end
function _gp_face_nodes(msh)
    spec=msh_spec(msh);faces=_GP_FACES[spec.family]
    spec.order<=1 && return faces
    patterns=Dict(width=>collect(Vector{Int},(collect(Int,pattern)
        for pattern in _native_cell_face_patterns(spec,width,"API.mesh.partition")))
        for width in unique(length.(faces)))
    return [popfirst!(patterns[length(face)]) for face in faces]
end
# The facet type of a cell of type `of`: same order, by its node count.
function _gp_facet_msh(family::Symbol,nodes::Int,of::Int)
    family===:pnt && return 15
    order=msh_spec(of).order
    for (msh,spec) in Elements.MSH_CATALOG
        spec.family===family && spec.order==order && spec.nnodes==nodes && return Int(msh)
    end
    error("no $family element of order $order with $nodes nodes")
end

# The nodes of cell c are the rows `rows[start[c]:start[c+1]-1]`, primary
# vertices first.
struct _GPCells
    type::Vector{Symbol}
    msh::Vector{Int}
    start::Vector{Int}
    rows::Vector{Int}
    num::Vector{UInt64}             # element number
end
_GPCells()=_GPCells(Symbol[],Int[],[1],Int[],UInt64[])

mutable struct _GPEnt
    dim::Int
    tag::Int
    parent::Tuple{Int,Int}
    partitions::Vector{Int}
    partition::Bool
    cells::Vector{Int}
    bnd::Vector{Int}                # GFace l_edges / GRegion l_faces (tags)
    dirs::Vector{Int}
    v0::Int                          # GEdge begin / end vertex tags (0 none)
    v1::Int
    up::Vector{Int}                  # vertex edges / edge faces / face regions
    alive::Bool
end
_GPEnt(dim,tag,parent,partitions,partition)=_GPEnt(dim,tag,parent,partitions,partition,Int[],
    Int[],Int[],0,0,Int[],true)

struct _GPModel
    ents::Vector{Dict{Int,_GPEnt}}   # by dim+1
    cells::_GPCells
    owner::Vector{Tuple{Int,Int}}    # cell -> (dim, tag)
    vnum::Vector{UInt64}             # node row -> node number
    counter::Base.RefValue{UInt64}   # MElement global number
    place::Vector{Int}               # node row -> place in a list of `_gp_dual`, else 0
end

_gp_sorted(g::_GPModel,dim)=sort!([e for e in values(g.ents[dim+1]) if e.alive];by=e->e.tag)
_gp_maxtag(g::_GPModel,dim)=maximum((e.tag for e in values(g.ents[dim+1]) if e.alive);init=0)
function _gp_ordered(g::_GPModel,e::_GPEnt)
    rank=c->_gp_rank(g.cells.type[c])
    return issorted(e.cells;by=rank) ? e.cells : sort(e.cells;by=rank,alg=Base.Sort.MergeSort)
end
function _gp_add_cell!(g::_GPModel,e::_GPEnt,c::Int)
    push!(e.cells,c);g.owner[c]=(e.dim,e.tag);return nothing
end
function _gp_new_cell!(g::_GPModel,type::Symbol,rows::Vector{Int},reference::Int)
    cells=g.cells
    push!(cells.type,type)
    push!(cells.msh,_gp_facet_msh(type,length(rows),cells.msh[reference]))
    append!(cells.rows,rows);push!(cells.start,length(cells.rows)+1)
    g.counter[]+=1;push!(cells.num,g.counter[]);push!(g.owner,(-1,-1))
    return length(cells.type)
end
_gp_rows(g::_GPModel,c::Int)=@view g.cells.rows[g.cells.start[c]:g.cells.start[c+1]-1]
function _gp_prim(g::_GPModel,c::Int)
    first=g.cells.start[c]
    return @view g.cells.rows[first:first+_GP_NPRIM[g.cells.type[c]]-1]
end
function _gp_new_entity!(g::_GPModel,dim,tag,parent,partitions)
    e=_GPEnt(dim,tag,parent,partitions,true);g.ents[dim+1][tag]=e;return e
end
_gp_ent(g::_GPModel,key)=g.ents[key[1]+1][key[2]]

# Graph::createDualGraph over a list of cells (fillElementsToNodesMap order):
# neighbors share a facet. Those of the i-th cell are the positions
# `list[start[i]:start[i+1]-1]`.
struct _GPDual
    start::Vector{Int}
    list::Vector{Int32}
end
_gp_neighbors(dual::_GPDual,i::Int)=@view dual.list[dual.start[i]:dual.start[i+1]-1]

function _gp_dual(g::_GPModel,cells::Vector{Int})
    # The cells around the n-th node in use are `around[start[n]:start[n+1]-1]`.
    place=g.place;used=Int[];start=[1]
    for c in cells,row in _gp_prim(g,c)
        place[row]==0 && (push!(used,row);place[row]=length(used);push!(start,0))
        start[place[row]+1]+=1
    end
    for n in 2:length(start);start[n]+=start[n-1];end
    around=Vector{Int32}(undef,last(start)-1);free=copy(start)
    for (i,c) in enumerate(cells),row in _gp_prim(g,c)
        n=place[row];around[free[n]]=i;free[n]+=1
    end
    ne=length(cells);kind=Int[_GP_FAMILY[g.cells.type[c]] for c in cells]
    shared=zeros(Int8,ne);touching=Vector{Int32}(undef,ne)
    dual=_GPDual(Vector{Int}(undef,ne+1),Int32[]);dual.start[1]=1
    for i in 1:ne
        count=0
        for row in _gp_prim(g,cells[i])
            n=place[row]
            for p in start[n]:start[n+1]-1
                k=around[p];k==i && continue
                shared[k]==0 && (count+=1;touching[count]=k)
                shared[k]+=Int8(1)
            end
        end
        for p in 1:count
            k=touching[p]
            shared[k]>=_mg_common_nodes(kind[i],kind[k]) && push!(dual.list,k)
            shared[k]=0
        end
        dual.start[i+1]=length(dual.list)+1
    end
    for row in used;place[row]=0;end
    return dual
end

# For each cell of a graph, the lowest position among the cells of its entity
# that it is connected to.
function _gp_connected(g::_GPModel,cells::Vector{Int},dual::_GPDual)
    root=collect(eachindex(cells))
    function top(i)
        while root[i]!=i;root[i]=root[root[i]];i=root[i];end
        return i
    end
    for i in eachindex(cells),k in _gp_neighbors(dual,i)
        g.owner[cells[i]]==g.owner[cells[k]] || continue
        a=top(i);b=top(Int(k))
        a==b || (root[max(a,b)]=min(a,b))
    end
    connected=zeros(Int,length(g.cells.type))
    for i in eachindex(cells);connected[cells[i]]=top(i);end
    return connected
end

# fillConnectedElements: the connected parts of an entity, each by element
# number. Gmsh finds the part of the first cell, then the parts of several
# cells, then single cells.
function _gp_components(g::_GPModel,e::_GPEnt,connected::Vector{Int})
    slots=Dict{Int,Int}();components=Vector{Int}[]
    for c in _gp_ordered(g,e)
        slot=get!(slots,connected[c],length(components)+1)
        slot>length(components) && push!(components,Int[])
        push!(components[slot],c)
    end
    foreach(part->sort!(part;by=c->g.cells.num[c]),components)
    sort!(@view(components[2:end]);by=part->length(part)==1,alg=Base.Sort.MergeSort)
    return components
end

# divideNonConnectedEntities(model, dim, ...).
function _gp_divide!(g::_GPModel,dim::Int,connected::Vector{Int})
    if dim<0 || dim==0
        number=_gp_maxtag(g,0)
        for v in _gp_sorted(g,0)
            v.partition && length(v.cells)>1 || continue
            for c in copy(v.cells)
                pv=_gp_new_entity!(g,0,number+=1,v.parent,copy(v.partitions))
                _gp_add_cell!(g,pv,c)
                for etag in v.up
                    e=get(g.ents[2],etag,nothing);(e===nothing || !e.alive) && continue
                    if e.v0==v.tag;e.v0=pv.tag;_gp_push_up!(pv,etag);end
                    if e.v1==v.tag;e.v1=pv.tag;_gp_push_up!(pv,etag);end
                end
            end
            v.alive=false;empty!(v.cells)
        end
    end
    for d in (1,2,3)
        (dim<0 || dim==d) || continue
        number=_gp_maxtag(g,d)
        for e in _gp_sorted(g,d)
            e.partition && !allequal(connected[c] for c in e.cells) || continue
            components=_gp_components(g,e,connected)
            uppers=d<3 ? [u for u in e.up if haskey(g.ents[d+2],u) && g.ents[d+2][u].alive] : Int[]
            old=Int[]
            for u in uppers
                push!(old,_gp_del_bnd!(_gp_ent(g,(d+1,u)),e.tag))
            end
            for component in components
                pe=_gp_new_entity!(g,d,number+=1,e.parent,copy(e.partitions))
                for c in component;_gp_add_cell!(g,pe,c);end
                for (j,u) in enumerate(uppers)
                    up=_gp_ent(g,(d+1,u));push!(up.bnd,pe.tag);push!(up.dirs,old[j])
                    _gp_push_up!(pe,u)
                end
            end
            e.alive=false;empty!(e.cells)
        end
    end
    return nothing
end
_gp_push_up!(e::_GPEnt,u::Int)=(u in e.up || push!(e.up,u);nothing)
function _gp_del_bnd!(e::_GPEnt,tag::Int)
    i=findfirst(==(tag),e.bnd);i===nothing && return 0
    deleteat!(e.bnd,i);isempty(e.dirs) && return 0
    o=e.dirs[i];deleteat!(e.dirs,i);return o
end

# computeOrientation(reference, element): 1 when the element runs along its side
# of the reference, -1 against it. Gmsh compares the vertex lists as they are,
# so a facet with the same orientation that starts at another vertex gets -1;
# `literal` gives that value, which orders Gmsh's boundary lists.
function _gp_orientation(g::_GPModel,reference::Int,element::Int;literal::Bool=false)
    t=g.cells.type[element];ev=_gp_prim(g,element);rt=g.cells.type[reference]
    rv=_gp_prim(g,reference)
    if _gp_dim(t)==2
        key=sort(collect(ev))
        for f in _GP_FACES[rt]
            fv=[rv[k] for k in f]
            sort(fv)==key || continue
            literal && return fv==collect(ev) ? 1 : -1
            start=findfirst(==(ev[1]),fv)
            return fv[mod1(start+1,length(fv))]==ev[2] ? 1 : -1
        end
    elseif _gp_dim(t)==1
        key=minmax(ev[1],ev[2])
        for (a,b) in _GP_EDGES[rt]
            minmax(rv[a],rv[b])==key && return (rv[a],rv[b])==(ev[1],ev[2]) ? 1 : -1
        end
    elseif _gp_dim(t)==0
        rv[1]==ev[1] && return 1
        length(rv)>1 && rv[2]==ev[1] && return -1
    end
    return 0
end

# GFace::setEdge / GRegion::setFace / GEdge::setVertex, with the reverse link.
function _gp_set_bnd!(g::_GPModel,upper::_GPEnt,lower::_GPEnt,ori::Int)
    if upper.dim==1
        ori>0 ? (upper.v0=lower.tag) : ori<0 ? (upper.v1=lower.tag) : nothing
    else
        push!(upper.bnd,lower.tag);push!(upper.dirs,ori)
    end
    if upper.dim==3
        # GFace::addRegion keeps two regions.
        length(lower.up)<2 && !(upper.tag in lower.up) && push!(lower.up,upper.tag)
    else
        _gp_push_up!(lower,upper.tag)
    end
    return nothing
end

# getReferenceElement.
function _gp_reference(g::_GPModel,pairs::Vector{Tuple{Int,Vector{Int}}})
    minimum_size=minimum(length(p[2]) for p in pairs)
    candidates=[(p[1],copy(p[2])) for p in pairs if length(p[2])==minimum_size]
    if length(candidates)==length(pairs) && all(p->p[2]==candidates[1][2],candidates)
        return 0
    end
    while length(candidates)>1
        lowest=typemax(Int)
        for p in candidates
            isempty(p[2]) && return candidates[1][1]
            lowest=min(lowest,p[2][1])
        end
        kept=Tuple{Int,Vector{Int}}[]
        for p in candidates
            p[2][1]==lowest && (popfirst!(p[2]);push!(kept,p))
        end
        candidates=kept
    end
    return candidates[1][1]
end

# The sides of a cell that can lie on an interface of dimension 2, 1 or 0, and
# their keys in Gmsh's maps: the node numbers in increasing order.
_gp_sides(::Val{2},type)=_GP_FACES[type]
_gp_sides(::Val{1},type)=_GP_EDGES[type]
_gp_sides(::Val{0},type)=Base.OneTo(_GP_NPRIM[type])
function _gp_side_key(num,rows,side::Vector{Int})
    a,b=minmax(num[rows[side[1]]],num[rows[side[2]]]);c=num[rows[side[3]]]
    if length(side)==3
        b,c=minmax(b,c);a,b=minmax(a,b)
        return (a,b,c,UInt64(0))
    end
    c,d=minmax(c,num[rows[side[4]]]);a,c=minmax(a,c);b,d=minmax(b,d);b,c=minmax(b,c)
    return (a,b,c,d)
end
_gp_side_key(num,rows,side::NTuple{2,Int})=minmax(num[rows[side[1]]],num[rows[side[2]]])
_gp_side_key(num,rows,side::Int)=num[rows[side]]
_gp_side_hash(key::Tuple)=_gp_fnv1a(key)
_gp_side_hash(key::UInt64)=key           # MVertexPtrHash
_gp_side_type(side::Vector{Int})=length(side)==3 ? :tri : :qua
_gp_side_type(side::NTuple{2,Int})=:lin
_gp_side_type(side::Int)=:pnt
_gp_side_nodes(::Val{2},msh)=_gp_face_nodes(msh)
_gp_side_nodes(::Val{1},msh)=_gp_edge_nodes(msh)
_gp_side_nodes(::Val{0},msh)=[[i] for i in 1:_GP_NPRIM[msh_family(msh)]]

# One boundary level of createPartitionTopology: `boundary[i]` lists cells
# along the interfaces that belong to the partitions `parts[i]`.
function _gp_boundary_level!(g::_GPModel,level::Val{dim},boundary,parts) where {dim}
    map=_GPHashOrder{dim==2 ? NTuple{4,UInt64} : dim==1 ? NTuple{2,UInt64} : UInt64}()
    entries=Vector{Tuple{Int,Vector{Int}}}[]
    for (cells,partitions) in zip(boundary,parts),c in cells
        rows=_gp_prim(g,c)
        for side in _gp_sides(level,g.cells.type[c])
            key=_gp_side_key(g.vnum,rows,side)
            node=_gp_node!(map,key,_gp_side_hash(key))
            node>length(entries) && push!(entries,Tuple{Int,Vector{Int}}[])
            push!(entries[node],(c,partitions))
        end
    end
    # Read only for a side that is needed: an incomplete prism above order 2 has
    # no face with an element type, and Gmsh ends there too.
    side_nodes=Dict{Int,Any}()
    number=_gp_maxtag(g,dim)
    created=Dict{Tuple{Vector{Int},Tuple{Int,Int}},Int}()
    for node in _gp_iteration(map)
        pairs=entries[node]
        all(pair->pair[2]===pairs[1][2],pairs) && continue    # inside one part
        partitions=sort!(unique!(reduce(vcat,(p[2] for p in pairs);init=Int[])))
        length(partitions)<2 && continue
        reference=_gp_reference(g,pairs)
        reference==0 && continue
        refent=g.owner[reference]
        key=(partitions,refent)
        tag=get(created,key,0);fresh=tag==0
        if fresh
            tag=(number+=1);created[key]=tag
            _gp_new_entity!(g,dim,tag,_gp_ent(g,refent).parent,partitions)
        end
        pe=_gp_ent(g,(dim,tag))
        rows=_gp_rows(g,reference);sides=_gp_sides(level,g.cells.type[reference])
        i=findfirst(side->_gp_side_key(g.vnum,rows,side)==map.keys[node],sides)
        msh=g.cells.msh[reference]
        nodes=get!(()->_gp_side_nodes(level,msh),side_nodes,msh)
        _gp_add_cell!(g,pe,_gp_new_cell!(g,_gp_side_type(sides[i]),
            rows[nodes[i]],reference))
        if fresh
            first_ref=Dict{Tuple{Int,Int},Int}()
            for (element,_) in pairs
                haskey(first_ref,g.owner[element]) || (first_ref[g.owner[element]]=element)
            end
            for owner in sort!(collect(keys(first_ref)))
                upper=_gp_ent(g,owner)
                _gp_set_bnd!(g,upper,pe,_gp_orientation(g,first_ref[owner],pe.cells[1]))
            end
        end
    end
    return nothing
end

# The cells of dimension `dim` with a neighbor in another part, by part and
# element number.
function _gp_boundary_elements(g::_GPModel,cells::Vector{Int},dual::_GPDual,part::Vector{Int},
                               nparts::Int,dim::Int)
    lists=[Int[] for _ in 1:nparts]
    for i in eachindex(cells)
        _gp_dim(g.cells.type[cells[i]])==dim || continue
        any(k->part[k]!=part[i],_gp_neighbors(dual,i)) && push!(lists[part[i]],cells[i])
    end
    return [sort!(list;by=c->g.cells.num[c]) for list in lists]
end

# makeGraph(model, graph, selectDim) element order.
function _gp_graph_cells(g::_GPModel,dim::Int)
    cells=Int[]
    for e in _gp_sorted(g,dim);append!(cells,_gp_ordered(g,e));end
    return cells
end

function _gp_topology!(g::_GPModel,graph_cells::Vector{Int},graph::_GPDual,graph_part::Vector{Int},
                       nparts::Int,meshdim::Int)
    boundary=_gp_boundary_elements(g,graph_cells,graph,graph_part,nparts,meshdim)
    # assignNewEntityBRep over the full mesh graph.
    seen=Set{Tuple{Tuple{Int,Int},Tuple{Int,Int}}}()
    brep=Dict{Tuple{Int,Int},Vector{NTuple{4,Int}}}()
    for (i,c) in enumerate(graph_cells),k in _gp_neighbors(graph,i)
        other=graph_cells[k]
        _gp_dim(g.cells.type[c])==_gp_dim(g.cells.type[other])+1 || continue
        g1=g.owner[c];g2=g.owner[other]
        (g1,g2) in seen && continue
        push!(seen,(g1,g2))
        push!(get!(()->NTuple{4,Int}[],brep,g1),(_gp_orientation(g,c,other;literal=true),
            g2[1],g2[2],_gp_orientation(g,c,other)))
    end
    for g1 in sort!(collect(keys(brep)))
        for (_,d2,t2,ori) in sort!(unique(brep[g1]))
            _gp_set_bnd!(g,_gp_ent(g,g1),_gp_ent(g,(d2,t2)),ori)
        end
    end
    # The interfaces of each dimension come from the cells of the dimension
    # above that lie along them.
    parts=[[p] for p in 1:nparts]
    for dim in meshdim-1:-1:0
        _gp_boundary_level!(g,Val(dim),boundary,parts)
        dim==0 && (_gp_divide!(g,0,Int[]);break)
        cells=_gp_graph_cells(g,dim);dual=_gp_dual(g,cells)
        _gp_divide!(g,dim,_gp_connected(g,cells,dual))
        owners=[e for e in _gp_sorted(g,dim) if e.partition && !isempty(e.cells)]
        index=Dict(e.tag=>i for (i,e) in enumerate(owners))
        boundary=_gp_boundary_elements(g,cells,dual,[index[g.owner[c][2]] for c in cells],
            length(owners),dim)
        parts=[e.partitions for e in owners]
    end
    return nothing
end

# assignMeshVertices: each node belongs to the first entity (points, curves,
# surfaces, volumes; by tag; elements in storage order) that uses it.
function _gp_mesh_vertices(g::_GPModel)
    owner=fill((-1,-1),length(g.vnum));order=Int[]
    for dim in 0:3,e in _gp_sorted(g,dim),c in _gp_ordered(g,e),row in _gp_rows(g,c)
        owner[row]==(-1,-1) || continue
        owner[row]=(dim,e.tag);push!(order,row)
    end
    return owner,order
end

# Graph::assignGhostCells: each cell of the mesh dimension is a ghost cell of
# every other partition that one of its vertices touches. `cell => partitions`.
function _gp_ghosts(g::_GPModel,graph_cells::Vector{Int},graph_part::Vector{Int},meshdim::Int)
    # The partition around each vertex, 0 if there are `several`.
    single=zeros(Int,length(g.vnum));several=Dict{Int,Vector{Int}}()
    for (i,c) in enumerate(graph_cells),row in _gp_prim(g,c)
        single[row]==0 && (single[row]=graph_part[i])
        single[row]==graph_part[i] && continue
        around=get!(()->[single[row]],several,row)
        graph_part[i] in around || push!(around,graph_part[i])
    end
    for row in keys(several);single[row]=0;end
    ghosts=Dict{Int,Vector{Int}}()
    for (i,c) in enumerate(graph_cells)
        _gp_dim(g.cells.type[c])==meshdim || continue
        all(row->single[row]!=0,_gp_prim(g,c)) && continue
        partitions=Int[]
        for row in _gp_prim(g,c)
            single[row]==0 && union!(partitions,several[row])
        end
        ghosts[c]=sort!(filter!(!=(graph_part[i]),partitions))
    end
    return ghosts
end

# The bounding box of the nodes of some cells.
function _gp_bounds(g::_GPModel,coordinates,cells)
    isempty(cells) && return ntuple(_->0.0,6)
    low=(Inf,Inf,Inf);high=(-Inf,-Inf,-Inf)
    for c in cells,row in _gp_rows(g,c)
        point=(coordinates[1,row],coordinates[2,row],coordinates[3,row])
        low=min.(low,point);high=max.(high,point)
    end
    return (low...,high...)
end

function _gp_add_block!(cells::_GPCells,owner,part,msh,dim,block,owners,tags,assignment)
    type=msh_family(msh);total=length(owner)+size(block,2)
    foreach(list->sizehint!(list,total),(cells.type,cells.msh,cells.num,owner,part))
    sizehint!(cells.start,total+1);sizehint!(cells.rows,length(cells.rows)+length(block))
    for column in axes(block,2)
        push!(cells.type,type);push!(cells.msh,Int(msh));push!(cells.num,tags[column])
        for k in axes(block,1);push!(cells.rows,block[k,column]);end
        push!(cells.start,length(cells.rows)+1)
        push!(owner,(dim,Int(owners[column])));push!(part,Int(assignment[column]))
    end
    return nothing
end

# `split`: the parts are given for each cell. The partitioner of Gmsh has already put
# the cells on the boundary into the part of a cell that they bound; for given parts
# only the borders between the parts and the ghost cells follow that rule.
function _partition_gmsh_plan(model,cached,class,count,assignment,caller;topology::Bool,
                              ghosts::Bool=false,split::Bool=false)
    class!==nothing && class.public_tags!==nothing || throw(ArgumentError(
        "$caller: partitioning requires a mesh classified on the entities of the model"))
    _high_order_overlay(cached)===nothing || throw(ArgumentError(
        "$caller: partitioning requires the mesh with its high-order nodes"))
    cached isa MixedMesh && cached.partition_data!==nothing && throw(ArgumentError(
        "$caller: the mesh is already partitioned"))
    catalog=[row for row in _cache_catalog(cached,class) if !isempty(row[4])]
    all(row->msh_family(row[1])===:pnt || msh_spec(row[1]).order>0,catalog) || throw(ArgumentError(
        "$caller: elements of order 0 have no vertices that join them to others"))
    public=class.public_tags
    total=sum(size(row[4],2) for row in catalog;init=0)
    length(assignment)==total || throw(ArgumentError(
        "$caller: partition assignment rows do not align with the cell catalog"))
    for (_,record) in Model._discrete_mesh_records_model(model)
        all(uid->haskey(public.node_indices,uid),record.node_tags) &&
        all(uid->haskey(public.element_indices,uid),record.element_tags) || throw(ArgumentError(
            "$caller: partitioning cannot omit caller-owned records outside the cache"))
    end
    assembly=_Dim01Assembly(_Dim01Node[],_Dim01Cell[],Dict{UInt64,Int32}(),
        NODE_TAG_MAX[],ELEMENT_TAG_MAX[],typemax(Int32),typemax(Int32),caller)
    # Only discrete entities need the nodes and cells, for their boxes.
    isempty(model.discrete) ||
        _dim01_ingest!(assembly,model,cached,class;preserve_source_order=true)
    global_entities,_=_dim01_entities(model,model_entities(model),assembly,eachindex(assembly.nodes))
    # The Gmsh-side model: every entity with its cells in storage order.
    cells=_GPCells();owner=Tuple{Int,Int}[];part=Int[]
    for (msh,dim,offset,block,owners) in catalog
        range=offset+1:offset+size(block,2)
        _gp_add_block!(cells,owner,part,msh,dim,block,owners,@view(public.element_tags[range]),
            @view(assignment[range]))
    end
    g=_GPModel([Dict{Int,_GPEnt}() for _ in 1:4],cells,owner,copy(public.node_tags),
        Ref(max(maximum(cells.num;init=UInt64(0)),UInt64(ELEMENT_TAG_MAX[]))),
        zeros(Int,length(public.node_tags)))
    for (dim,tag) in model_entities(model)
        g.ents[dim+1][tag]=_GPEnt(dim,tag,(-1,-1),Int[],false)
    end
    for c in eachindex(owner)
        e=get(g.ents[owner[c][1]+1],owner[c][2],nothing)
        e===nothing && (e=g.ents[owner[c][1]+1][owner[c][2]]=_GPEnt(owner[c][1],owner[c][2],(-1,-1),Int[],false))
        push!(e.cells,c)
    end
    # makeGraph(model, graph, -1): regions, faces, curves, points.
    graph_cells=Int[]
    for dim in (3,2,1,0);append!(graph_cells,_gp_graph_cells(g,dim));end
    meshdim=maximum(_gp_dim(t) for t in cells.type)
    graph=_gp_dual(g,graph_cells)
    graph_part=part[graph_cells]
    split && _mg_correct_topology!(graph_part,Int[_gp_dim(cells.type[c]) for c in graph_cells],
        meshdim,j->@view(graph.list[graph.start[j]:graph.start[j+1]-1]))
    # createNewEntities.
    for dim in 0:3
        number=_gp_maxtag(g,dim)
        for e in _gp_sorted(g,dim)
            e.partition && continue
            children=Dict{Int,_GPEnt}()
            for c in _gp_ordered(g,e)
                p=part[c]
                child=get(children,p,nothing)
                child===nothing && (child=children[p]=_gp_new_entity!(g,dim,number+=1,(dim,e.tag),[p]))
                _gp_add_cell!(g,child,c)
            end
            empty!(e.cells)
        end
    end
    if topology
        _gp_divide!(g,-1,_gp_connected(g,graph_cells,graph))
        _gp_topology!(g,graph_cells,graph,graph_part,count,meshdim)
    end
    node_owner,node_order=_gp_mesh_vertices(g)
    ghost_cells=ghosts ? _gp_ghosts(g,graph_cells,graph_part,meshdim) : nothing
    return _partition_gmsh_publish(model,cached,class,count,g,node_owner,node_order,
        global_entities,ghost_cells,meshdim,caller)
end

function _partition_gmsh_publish(model,cached,class,count,g::_GPModel,node_owner,node_order,
                                 global_entities,ghost_cells,meshdim,caller)
    public=class.public_tags
    staged=Model._model_mesh_transaction_copy(model)
    # Nodes: Gmsh's getNodes order; nodes no entity uses keep their place
    # after them with their previous owner.
    used=falses(length(g.vnum));for row in node_order;used[row]=true;end
    rows=vcat(node_order,[row for row in eachindex(g.vnum) if !used[row]])
    inverse=zeros(Int32,length(rows));for (i,row) in enumerate(rows);inverse[row]=Int32(i);end
    coords=cached.coords[:,rows]
    node_entities=Tuple{Int,Int32}[used[row] ? (node_owner[row][1],Int32(node_owner[row][2])) :
        class.node_entities[row] for row in rows]
    # assignMeshVertices can move a surface vertex to an interface curve.
    # Keep both UVs on the vertex for getNode and unpartition, projecting
    # only the mesh metadata onto the current owner's dimension.
    parameters = class.node_parametric[rows]
    node_parametric = _dim01_projected_parameters(node_entities, parameters)
    # Partition entities, their physical groups (the parent's, Gmsh's
    # assignPhysicals without PartitionCreatePhysicals) and boundaries.
    part_entities=Dict{Tuple{Int,Int},Elements.MixedEntity}()
    for dim in 0:3,e in _gp_sorted(g,dim)
        e.partition || continue
        Model.add_discrete_entity!(staged,dim,e.tag)
        groups=e.parent[1]==dim ? _partition_join_groups!(staged,dim,e.tag,e.parent[2]) : Int32[]
        boundary=dim==1 ? Int32[t for t in (e.v0,-e.v1) if t!=0] :
            Int32[e.dirs[i]<0 ? -e.bnd[i] : e.bnd[i] for i in eachindex(e.bnd)
                  if (dim==0 ? false : get(g.ents[dim],e.bnd[i],nothing)!==nothing && g.ents[dim][e.bnd[i]].alive)]
        staged.discrete[(dim,e.tag)].boundary=Tuple{Int,Int}[(dim-1,Int(t)) for t in boundary]
        part_entities[(dim,e.tag)]=Elements.MixedEntity(dim,e.tag,_gp_bounds(g,cached.coords,e.cells);
            physical_tags=groups,boundaries=boundary,partitions=Int32.(e.partitions),
            parent=(e.parent[1],Int32(e.parent[2])))
    end
    for dim in 0:3
        staged.next_tag[dim+1]=max(staged.next_tag[dim+1],_gp_maxtag(g,dim))
    end
    # Blocks: one per Gmsh type, cells by entity then storage order.
    blocks=ElementBlock[];owners=Vector{Int32}[];uids=Vector{UInt64}[]
    # Source cells enter the graph in catalog order. Interface cells are
    # appended to that graph but can precede them in the published blocks.
    remap_data = cached isa MixedMesh && !isempty(cached.data_sections)
    cell_rows = remap_data || ghost_cells !== nothing ? zeros(Int32, length(public.element_tags)) : Int32[]
    offset = 0
    for msh in sort!(unique(g.cells.msh);by=msh->(_gp_dim(msh_family(msh)),_gp_rank(msh_family(msh)),msh))
        t=msh_family(msh);selected=Int[];selowner=Int32[]
        for e in _gp_sorted(g,_gp_dim(t)),c in _gp_ordered(g,e)
            g.cells.msh[c]==msh || continue
            push!(selected,c);push!(selowner,Int32(e.tag))
        end
        isempty(selected) && continue
        nodes=Matrix{Int32}(undef,msh_spec(msh).nnodes,length(selected))
        physical=Vector{Int32}(undef,length(selected))
        for (j,c) in enumerate(selected)
            c <= length(cell_rows) && (cell_rows[c] = offset + j)
            for (k,row) in enumerate(_gp_rows(g,c));nodes[k,j]=inverse[row];end
            entity=get(part_entities,(_gp_dim(t),Int(selowner[j])),nothing)
            physical[j]=entity===nothing || isempty(entity.physical_tags) ? Int32(0) :
                first(entity.physical_tags)
        end
        push!(blocks,ElementBlock(msh,nodes,physical));push!(owners,selowner)
        push!(uids,g.cells.num[selected])
        offset += length(selected)
    end
    # Graph::createGhostEntities: one entity per partition after every tag of
    # the mesh dimension. The ghost cells stay cells of their own partition.
    ghost_entities=Tuple{Int32,Int32}[];ghost_elements=Elements.MixedGhostElement[]
    if ghost_cells!==nothing
        for cell in sort!(collect(keys(ghost_cells));by=c->cell_rows[c])
            home=only(_gp_ent(g,g.owner[cell]).partitions)
            push!(ghost_elements,Elements.MixedGhostElement(cell_rows[cell],home,ghost_cells[cell]))
        end
        base=_gp_maxtag(g,meshdim)
        for part in 1:count
            tag=base+part;Model.add_discrete_entity!(staged,meshdim,tag)
            push!(ghost_entities,(Int32(tag),Int32(part)))
            global_entities[(meshdim,tag)]=Elements.MixedEntity(meshdim,tag,
                _gp_bounds(g,cached.coords,[cell for (cell,parts) in ghost_cells if part in parts]))
        end
        staged.next_tag[meshdim+1]=max(staged.next_tag[meshdim+1],base+count)
    end
    data=Elements._native_mixed_entity_data(global_entities;node_entities,node_parametric,
        external_node_tags=public.node_tags[rows],block_entities=owners,external_element_tags=uids)
    partition=Elements.MixedPartitionData(count;entities=part_entities,ghost_entities,ghost_elements)
    target=MixedMesh(coords,blocks;entity_data=data,elementary_entities=owners,
        physical_names=staged.physical_names,partition_data=partition,
        periodic_links=cached isa MixedMesh ? _mixed_remap_periodic_nodes(cached, inverse, caller) :
            Elements.MixedPeriodicLink[],
        ancillary_sections=cached isa MixedMesh ? cached.ancillary_sections : [],
        data_sections=remap_data ? _reclassify_remap_sections(cached, inverse, cell_rows, caller) :
            Elements.MshDataSection[])
    _geo_import_entity_receipts!(staged,target)
    identities=Dict(uid=>uid for uid in public.node_tags)
    declarations=union(Set(keys(global_entities)),Set(keys(part_entities)))
    _dim01_reconcile_records!(staged, declarations, target, identities; runtime_parameters=parameters)
    staged.meshing.mesh_authority=Model._model_mesh_authority(target,
        Model._model_partition_done(model.meshing.mesh_authority,part_entities);caller,
        private_rank=collect(UInt64,1:nnodes(target)))
    cell_map=Dict(uid=>uid for uid in public.element_tags)
    return (;model=staged,mesh=target,class=_import_classification(target, parameters, caller),
        authority=Set{Tuple{Int,Int32}}((dim,Int32(tag)) for (dim,tag) in declarations),
        max_node_tag=NODE_TAG_MAX[],max_element_tag=max(ELEMENT_TAG_MAX[],g.counter[]),
        node_tag_map=identities,element_tag_map=cell_map,visibility_tag_map=cell_map)
end
