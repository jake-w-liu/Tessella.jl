module FiniteDifferenceRangeChecks
using Test,Tessella
const F=Tessella.SizeField

struct SampleField{T} <: F.AbstractField
    evaluate::T
end
F.field_value(field::SampleField,x,y,z)=field.evaluate(x,y,z)
query(field)=F.field_value(field,0.,0.,0.)
away_query(field)=F.field_value(field,.3,.4,.5)

@testset "Finite differences retain representable extreme-scale results" begin
    for value in (1e308,-1e308,1.,nextfloat(0.)), delta in (1e-200,1e-4,4.,1e200)
        field=SampleField((x,y,z)->value)
        @test query(F.MeanField(field;delta))==value
        @test query(F.GradientField(field;delta))==0.
        @test query(F.LaplacianField(field;delta))==0.
        @test query(F.MaxEigenHessianField(field;delta))==0.
    end
    # Each sample is represented exactly, including the change of one
    # ulp. Summing before subtracting the centre hid that change.
    d = 2.0^-26
    square = SampleField((x,y,z) -> 1 + x*x)
    tilted = SampleField((x,y,z) -> 1 + 0.5*x*(x+d))
    @test query(F.LaplacianField(square;delta=d)) == 2
    @test query(F.MaxEigenHessianField(tilted;delta=d)) == 1
    # The x component contributes a small difference to the divergence.
    # The y component is a constant unit vector at the two sample points.
    bowl = SampleField((x,y,z) -> y + x*x/2)
    @test query(F.CurvatureField(bowl;delta=2.0^-54)) == 1.0
    asymmetric = SampleField((x,y,z) -> x>0 ? 1e16 : x<0 ? 1.0 : y>0 ? -1e16 : 0.0)
    @test query(F.MeanField(asymmetric)) == 1/7

    # Intermediate differences and sums overflow, although the stencil divided
    # by its actual spacing is finite.
    linear=F.MathEvalField("5e307*x")
    quadratic=F.MathEvalField("1e307*(x^2+y^2+z^2)")
    @test query(F.GradientField(linear;kind=0,delta=4.))≈5e307
    @test query(F.GradientField(linear;kind=3,delta=4.))≈5e307
    @test query(F.LaplacianField(quadratic;delta=4.))≈6e307
    @test query(F.MaxEigenHessianField(quadratic;delta=4.))≈2e307
    for (delta,coefficient,expected) in ((1e-200,1e153,2e306),
                                       (1e-160,1e150,2e300),
                                       (1e200,1e-154,2e-308))
        scaled=SampleField((x,y,z)->(coefficient*x)^2)
        @test query(F.LaplacianField(scaled;delta))≈expected rtol=2e-15
        @test query(F.MaxEigenHessianField(scaled;delta))≈expected rtol=2e-15
    end

    calls=Ref(0)
    values=(1e308,1e308,-1e308,-1e308,1.,2.,4.)
    sampled=SampleField((x,y,z)->(calls[]+=1;values[calls[]]))
    @test query(F.MeanField(sampled))==1.
    @test calls[]==7

    # A monotone function of x+y+z has parallel planar level sets. Its unit
    # gradient remains representable when raw differences or their norm do not.
    planar=F.MathEvalField("1e308*tanh(x+y+z-2)")
    @test query(F.CurvatureField(planar;delta=4.))==0.

    mixed=F.MathEvalField("-1e308*x^2+1e308*x*y")
    expected=setprecision(BigFloat,256) do
        Float64((sqrt(BigFloat(2))-1)*BigFloat(1e308))
    end
    @test query(F.MaxEigenHessianField(mixed;delta=1.))≈expected rtol=2e-15
    concave=F.MathEvalField("-1e308*x^2-1e308*y^2+1e307*x*y")
    @test query(F.MaxEigenHessianField(concave;delta=1.))==0.

    # Real out-of-range derivatives still reject instead of returning a size.
    excessive=F.MathEvalField("1e308*(x^2+y^2+z^2)")
    @test_throws ArgumentError query(F.LaplacianField(excessive;delta=1.))
    @test_throws ArgumentError query(F.MaxEigenHessianField(excessive;delta=1.))

    if Base.JLOptions().opt_level>=1
        for field in (F.MeanField(F.ConstantSize(1e308)),
                      F.LaplacianField(F.ConstantSize(1e308)),
                      F.GradientField(F.MathEvalField("x+y+z")),
                      F.MaxEigenHessianField(F.MathEvalField("x^2+y^2+z^2")))
            query(field)
            @test @allocated(query(field))==0
        end
        hessian=F.MaxEigenHessianField(F.MathEvalField("x^2+y^2+z^2"))
        away_query(hessian)
        @test @allocated(away_query(hessian))==0
    end
end

# `BGM_MeshSize` reads the scalar operator of any background field. These
# roots reached the mesher as plain scalar fields and failed with a TypeError
# on its `size_field::Union{Nothing,AbstractSizeField}` keyword.
@testset "Operator fields are usable background fields" begin
    for field in (F.MeanField(F.ConstantSize(1.)),F.GradientField(F.MathEvalField("x")),
                  F.LonLatField(F.ConstantSize(1.)),
                  F.ParametricField(F.ConstantSize(1.);fx="x",fy="y",fz="z"))
        @test field isa F.AbstractSizeField
    end
    base="""
        Point(1)={0,0,0,0.25}; Point(2)={1,0,0,0.25}; Point(3)={1,1,0,0.25};
        Point(4)={0,1,0,0.25}; Point(5)={0.4,0.6,0,0.25};
        Line(1)={1,2}; Line(2)={2,3}; Line(3)={3,4}; Line(4)={4,1};
        Curve Loop(1)={1,2,3,4}; Plane Surface(1)={1}; Point{5} In Surface{1};
        """
    cases=(  # Gmsh 4.15.2 node and triangle counts
        ("Field[1]=MathEval; Field[1].F=\"0.03 + 0.2*x*x\"; Field[2]=Mean; " *
         "Field[2].InField=1; Field[2].Delta=0.05;",(451,829)),
        ("Field[1]=MathEval; Field[1].F=\"0.03 + 0.2*x*y\"; Field[2]=Octree; " *
         "Field[2].InField=1;",(464,842)),
        ("Field[1]=MathEval; Field[1].F=\"0.03 + 0.2*x\"; Field[2]=Param; " *
         "Field[2].InField=1; Field[2].FX=\"y\"; Field[2].FY=\"x\"; Field[2].FZ=\"0\";",(238,413)),
        ("Field[1]=MathEval; Field[1].F=\"0.03 + 0.2*x*x + 0.1*y\"; Field[2]=Gradient; " *
         "Field[2].InField=1; Field[2].Kind=3; Field[2].Delta=0.01;",(66,104)),
        ("Field[1]=MathEval; Field[1].F=\"0.03 + 0.05*Fabs(x)\"; Field[2]=LonLat; " *
         "Field[2].InField=1;",(416,752)))
    for (fields,expected) in cases
        path=joinpath(mktempdir(),"operator.geo")
        write(path,base*fields*"\nBackground Field=2;\n")
        mesh=execute_geo(path;mesh_dim=2).mesh
        counts=(size(mesh.coords,2),size(mesh.tris,2))
        Sys.iswindows() && Sys.ARCH === :x86_64 && @test counts==expected
        @test abs(counts[1]-expected[1])<=0.1*expected[1]
    end
end
end
