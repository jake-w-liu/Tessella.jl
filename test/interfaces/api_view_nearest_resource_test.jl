module ViewNearestResourceChecks
using Test, Tessella, Random
const A=Tessella.API

# Every node of every record of list data `(type, nodes, components) => data`.
function all_nodes(blocks)
 nodes=NTuple{3,Float64}[]
 for (_,arity,components,data) in blocks,start in 0:(4arity-arity+arity*components):length(data)-1,node in 1:arity
  push!(nodes,ntuple(axis->data[start+(axis-1)*arity+node],3))
 end
 return nodes
end

@testset "Nearest view nodes are found without scanning the view" begin
 A.initialize()
 try
  A.option("General.Terminal",0)
  rng=MersenneTwister(718231)
  for run in 1:32
   # Random overlapping points, lines, triangles and tetrahedra.
   blocks=[(type,arity,components,reduce(vcat,[vcat(vec(permutedims(randn(rng,3).+
     .3 .*randn(rng,3,arity))),randn(rng,arity*components)) for _ in 1:rand(rng,1:9)]))
    for (type,arity,components) in (("SP",1,1),("VL",2,3),("ST",3,1),("TS",4,9))]
   v=A.view.add("random")
   for (type,arity,components,data) in blocks
    A.view.add_list_data(v,type,length(data)÷(3arity+arity*components),data)
   end
   nodes=all_nodes(blocks)
   for _ in 1:4
    point=Tuple(4 .*randn(rng,3));expected=minimum(node->hypot((point.-node)...),nodes)
    index=A._view_probe_index(A._session_view_data(v,"test"),0,"test")
    nearest,distance=A._view_probe_nearest(index,point)
    @test distance==expected
    @test nearest in nodes && hypot((point.-nearest)...)==expected
    values,reported=A.view.probe(v,point...)
    @test reported==(isempty(values) ? expected : 0.0)
   end
   A.view.remove(v)
  end
  # Nothing to search, and distances beyond the Float64 range.
  empty=A.view.add("empty")
  @test A.view.probe(empty,0.,0.,0.;distanceMax=-1.)==(Float64[],-1.)
  huge=floatmax(Float64);far=A.view.add("far")
  A.view.add_list_data(far,"SP",2,[-huge,-huge,0.,1.,-huge,0.,0.,2.])
  @test A.view.probe(far,huge,huge,0.;distanceMax=-1.)==([2.],Inf)
  A.view.remove(far)
  # The index of a large view is made once: a probe looks at few elements.
  if Base.JLOptions().compile_enabled!=3
   n=20_000;data=Vector{Float64}(undef,16n)
   for element in 0:n-1
    corner=(element%30,(element÷30)%30,element÷900)
    x=corner[1].+(0.,1.,0.,0.);y=corner[2].+(0.,0.,1.,0.);z=corner[3].+(0.,0.,0.,1.)
    data[16element+1:16element+16].=(x...,y...,z...,(x.+2 .*y.-z)...)
   end
   large=A.view.add("large");A.view.add_list_data(large,"SS",n,data)
   probe(k)=A.view.probe(large,k%30+.2,.3+k%7,.1+k%11)
   @test first(probe(5))≈[5.2+2*5.3-5.1]
   @test all(k->first(probe(k))≈[k%30+.2+2*(.3+k%7)-(.1+k%11)],1:200)
   sample()=(for k in 1:100;probe(k);end)
   sample();@test (@allocated sample())<100*20_000
  end
 finally
  A.finalize()
 end
end
end
