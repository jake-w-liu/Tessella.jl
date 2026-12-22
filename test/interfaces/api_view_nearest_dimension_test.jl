module ViewNearestDimensionChecks
using Test,Tessella
const A=Tessella.API
@testset "Nearest distance spans the view before dimension selection" begin
 A.initialize()
 try
  A.option("General.Terminal",0)
  v=A.view.add("global nearest")
  A.view.add_list_data(v,"SP",1,[0.,0.,0.,11.])
  A.view.add_list_data(v,"SL",1,[2.,3.,0.,0.,0.,0.,22.,33.])
  # Neither query is on a cell. The globally nearest node belongs to a
  # different dimension in half the cases: a farther selected cell cannot
  # replace that nearest node when applying the value search filter.
  for (x,owner,value) in ((1.8,1,22.),(.2,0,11.)),dim in (-1,0,1,2),radius in (0.,-1.,.5,2.)
   values,distance=A.view.probe(v,x,0.,0.;dim,distanceMax=radius)
   expected_distance=owner==1 ? 2.0-x : x
   @test distance==expected_distance
   available=(dim<0 || dim==owner) && radius!=0 &&
    (radius<0 || expected_distance<=radius)
   @test values==(available ? [value] : Float64[])
  end
  # Exact searches rank element families first; later records win a tie of
  # one family, also at the nearest node.
  tie=A.view.add("coincident nodes")
  A.view.add_list_data(tie,"SP",1,[1.,0.,0.,5.])
  A.view.add_list_data(tie,"SL",2,[1.,1.,0.,3.,0.,0.,6.,6., 1.,1.,0.,-3.,0.,0.,7.,7.])
  @test A.view.probe(tie,1.,0.,0.)==([7.],0.)
  @test A.view.probe(tie,1.,0.,0.;dim=0)==([5.],0.)
  @test A.view.probe(tie,.5,0.,0.;distanceMax=-1.)==([7.],.5)
  @test A.view.probe(tie,.5,0.,0.;distanceMax=-1.,dim=0)==([5.],.5)
  empty=A.view.add("empty nearest")
  @test A.view.probe(empty,1.,0.,0.;dim=2,distanceMax=-1.)==(Float64[],-1.)
  @test A.view.probe(v,1.8,0.,0.;dim=0,numComp=1)==(Float64[],-1.)
 finally
  A.finalize()
 end
end
end
