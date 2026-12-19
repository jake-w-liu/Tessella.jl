module BRepTorusSegmentSmokeChecks
using Test, Tessella
let surface=import_step(joinpath(@__DIR__,"..","fixtures","brep_occ_torus_segment.step");fill=false)
    @test surface isa Tessella.Mesh && validate(surface).ok
    @test size(surface.tris,2)>0
    @test vec(minimum(surface.coords,dims=2))≈[0.,0.,-1.] &&
          vec(maximum(surface.coords,dims=2))≈[4.,4.,1.]
end

# AXIS2_PLACEMENT_3D(name, location, axis, ref_direction): an axis left to
# its default (0,0,1) by `$` made the ref_direction the axis, and the torus
# came in turned 90°. A toroidal surface carrying a face (a trimmed sheet in
# an open shell) is no torus solid: it came back as the whole closed torus.
let src=read(joinpath(@__DIR__,"..","fixtures","brep_occ_torus.step"),String)
    function imported(text)
        path=tempname()*".step"
        write(path,text)
        try
            return import_step(path;fill=false)
        finally
            rm(path;force=true)
        end
    end
    old="#32 = AXIS2_PLACEMENT_3D('',#33,#34,#35);"
    @test occursin(old,src) && occursin("#34 = DIRECTION('',(0.,0.,1.));",src)
    bounds(m)=(vec(minimum(m.coords,dims=2)),vec(maximum(m.coords,dims=2)))
    @test bounds(imported(replace(src,old=>"#32 = AXIS2_PLACEMENT_3D('',#33,\$,#35);")))==
          bounds(imported(src))
    sheet="""ISO-10303-21;
        HEADER;
        ENDSEC;
        DATA;
        #1=CARTESIAN_POINT('',(0.,0.,0.));
        #2=DIRECTION('',(0.,0.,1.));
        #3=DIRECTION('',(1.,0.,0.));
        #4=AXIS2_PLACEMENT_3D('',#1,#2,#3);
        #5=TOROIDAL_SURFACE('',#4,2.,0.5);
        #6=ADVANCED_FACE('',(),#5,.T.);
        #7=OPEN_SHELL('',(#6));
        ENDSEC;
        END-ISO-10303-21;
        """
    @test_throws ArgumentError imported(sheet)
    @test imported(replace(sheet,"#6=ADVANCED_FACE('',(),#5,.T.);\n"=>"",
                           "#7=OPEN_SHELL('',(#6));\n"=>"")) isa Tessella.Mesh
end
end
