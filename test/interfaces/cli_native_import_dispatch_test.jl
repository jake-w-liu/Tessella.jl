module CLINativeImportDispatchChecks
using Test,Tessella
const A=Tessella.API
const C=Tessella.CLI
const E=Tessella.Elements

function check_solid(path,npoints,ntriangles,volume)
    shell=import_step(path;fill=false)
    @test Tessella.validate(shell).ok
    @test size(shell.coords,2)==npoints
    @test size(shell.tris,2)==ntriangles
    point(i)=Tuple(shell.coords[:,i])
    origin=point(1)
    enclosed=sum(Tessella.tet_signed_volume(origin,point(a),point(b),point(c))
                 for (a,b,c) in eachcol(shell.tris))
    @test enclosed≈volume rtol=1e-10
    return shell
end

# Independent line-level reader for Tessella's faceted STEP output. It does
# not use the package's STEP parser or importer, so writer and reader errors
# cannot cancel. Checks the faceted_brep_shape_representation rules (one
# FACE_OUTER_BOUND per face, PLANE with CARTESIAN_POINT location, plain
# CLOSED_SHELL), POLY_LOOP bounds, plane/loop agreement, outer and hole
# winding, and that each shell uses every edge once in each direction.
function step_faceted_audit(path)
    records=Dict{Int,Tuple{String,String}}()
    for line in eachline(path)
        m=match(r"^#(\d+) = ([A-Z_0-9]+)\((.*)\);$",line)
        m===nothing && continue
        records[parse(Int,m[1])]=(m[2],m[3])
    end
    kind(id)=records[id][1]
    refs(s)=[parse(Int,x.captures[1]) for x in eachmatch(r"#(\d+)",s)]
    function vec3(id)
        k,a=records[id]
        k in ("CARTESIAN_POINT","DIRECTION") || error("#$id is $k")
        v=parse.(Float64,split(match(r"\(([^()]*)\)\s*$",a)[1],','))
        length(v)==3 || error("#$id is not 3D")
        return (v[1],v[2],v[3])
    end
    sub(a,b)=(a[1]-b[1],a[2]-b[2],a[3]-b[3])
    dot(a,b)=a[1]*b[1]+a[2]*b[2]+a[3]*b[3]
    cross(a,b)=(a[2]*b[3]-a[3]*b[2],a[3]*b[1]-a[1]*b[3],a[1]*b[2]-a[2]*b[1])
    norm(a)=sqrt(dot(a,a))
    function newell(points,origin)
        n=(0.0,0.0,0.0)
        for i in eachindex(points)
            a=sub(points[i],origin);b=sub(points[mod1(i+1,length(points))],origin)
            n=n.+cross(a,b)
        end
        return n
    end
    representation=[id for (id,(k,_)) in records if k=="FACETED_BREP_SHAPE_REPRESENTATION"]
    length(representation)==1 || error("expected one FACETED_BREP_SHAPE_REPRESENTATION")
    items=refs(split(records[only(representation)][2],"),")[1])
    all(i->kind(i)=="FACETED_BREP",items) || error("representation items are not FACETED_BREP")
    solids=NamedTuple[]
    for item in items
        shell=last(refs(records[item][2]))
        kind(shell)=="CLOSED_SHELL" || error("FACETED_BREP outer is $(kind(shell))")
        faces=refs(records[shell][2])
        directed=Dict{Tuple{Int,Int},Int}()
        vertices=Set{Int}();loops=0;holes=0
        reference=nothing
        volume6=0.0;moment24=(0.0,0.0,0.0)
        lo=fill(Inf,3);hi=fill(-Inf,3)
        for face in faces
            kind(face)=="FACE_SURFACE" || error("#$face is $(kind(face))")
            args=records[face][2]
            endswith(args,",.T.") || error("FACE_SURFACE #$face same_sense is not .T.")
            ids=refs(args);plane=ids[end];bounds=ids[1:end-1]
            kind(plane)=="PLANE" || error("face geometry #$plane is $(kind(plane))")
            axis=only(refs(records[plane][2]))
            location,zdir,xdir=refs(records[axis][2])
            kind(location)=="CARTESIAN_POINT" || error("plane location is not a CARTESIAN_POINT")
            z=vec3(zdir);x=vec3(xdir)
            abs(norm(z)-1)<1e-12 && abs(norm(x)-1)<1e-12 && abs(dot(z,x))<1e-9 ||
                error("plane frame #$axis is not orthonormal")
            count(b->kind(b)=="FACE_OUTER_BOUND",bounds)==1 ||
                error("face #$face needs exactly one FACE_OUTER_BOUND")
            origin=vec3(location)
            outer_area=0.0;hole_areas=Float64[]
            for bound in bounds
                k=kind(bound)
                k in ("FACE_OUTER_BOUND","FACE_BOUND") || error("#$bound is $k")
                endswith(records[bound][2],",.T.") || error("bound #$bound orientation is not .T.")
                loop=only(refs(records[bound][2]))
                kind(loop)=="POLY_LOOP" || error("bound loop #$loop is $(kind(loop))")
                corners=refs(records[loop][2])
                length(corners)>=3 && allunique(corners) || error("POLY_LOOP #$loop is degenerate")
                loops+=1
                points=vec3.(corners)
                n=newell(points,origin)
                area=norm(n)/2
                extent=maximum(p->norm(sub(p,origin)),points)
                abs(abs(dot(n,z))-2area)<=1e-9*2area ||
                    error("POLY_LOOP #$loop is not parallel to its PLANE")
                all(p->abs(dot(sub(p,origin),z))<=1e-9*max(extent,eps()),points) ||
                    error("POLY_LOOP #$loop leaves its PLANE")
                if k=="FACE_OUTER_BOUND"
                    dot(n,z)>0 || error("outer POLY_LOOP #$loop winds against its PLANE")
                    outer_area=area
                else
                    dot(n,z)<0 || error("hole POLY_LOOP #$loop winds with its PLANE")
                    push!(hole_areas,area);holes+=1
                end
                for i in eachindex(corners)
                    edge=(corners[i],corners[mod1(i+1,length(corners))])
                    directed[edge]=get(directed,edge,0)+1
                end
                union!(vertices,corners)
                reference===nothing && (reference=points[1])
                for i in 2:length(points)-1
                    a=sub(points[1],reference);b=sub(points[i],reference);c=sub(points[i+1],reference)
                    v=dot(a,cross(b,c))
                    volume6+=v
                    moment24=moment24.+v.*(a.+b.+c)
                end
                for p in points, d in 1:3
                    lo[d]=min(lo[d],p[d]);hi[d]=max(hi[d],p[d])
                end
            end
            all(<(outer_area),hole_areas) || error("face #$face hole exceeds its outer bound")
        end
        all(==(1),values(directed)) && all(e->get(directed,reverse(e),0)==1,keys(directed)) ||
            error("shell #$shell does not use every edge once in each direction")
        edges=length(directed)÷2
        volume=volume6/6
        centroid=reference.+moment24./(4*volume6)
        push!(solids,(name=match(r"^'([^']*)'",records[item][2])[1],
            vertices=length(vertices),edges,faces=length(faces),loops,holes,
            genus=(2-(length(vertices)-edges+length(faces)-holes))÷2,
            volume,centroid,bbox=(Tuple(lo),Tuple(hi))))
    end
    return solids
end

# One faceted solid read back independently: counts are exact, measures
# carry a tolerance relative to the solid's own size.
function audit_solid(path;vertices,loops,holes=0,genus=0,volume,centroid)
    solid=only(step_faceted_audit(path))
    @test (solid.vertices,solid.loops,solid.holes,solid.genus)==
        (vertices,loops,holes,genus)
    @test solid.volume≈volume rtol=1e-10
    extent=cbrt(volume)
    @test all(isapprox.(solid.centroid,centroid;rtol=0,atol=1e-9*extent+4eps(maximum(abs,centroid))))
    return solid
end

# Run a failing export and require the destination bytes and directory
# listing to be unchanged: no partial file and no leftover temporary.
function preserves(f,directory,target)
    before=read(target);listing=readdir(directory)
    @test_throws ArgumentError f()
    @test read(target)==before
    @test readdir(directory)==listing
end

# A cube of the built-in kernel at (o,o,o), with a square bore if asked for.
function builtin_cube(o,side;bore=false)
    geo=A.model.geo
    square(a,s)=(p=[geo.add_point(a+x*s,a+y*s,o) for (x,y) in ((0,0),(1,0),(1,1),(0,1))];
        geo.add_curve_loop([geo.add_line(p[i],p[mod1(i+1,4)]) for i in 1:4]))
    loops=[square(o,side)];bore && push!(loops,square(o+side/4,side/2))
    geo.extrude([(2,geo.add_plane_surface(loops))],0,0,side)
    geo.synchronize()
end

# Solids of the built-in kernel are written as faceted STEP solids; those of
# OpenCASCADE are in api_cad_export_test.jl.
@testset "STEP geometry output from CLI, GEO and API" begin
    mktempdir() do directory
        source=joinpath(directory,"source.geo")
        dest=joinpath(directory,"unit.step")
        box="Point(1)={0,0,0};Point(2)={1,0,0};Point(3)={1,1,0};Point(4)={0,1,0};\n"*
            "Line(1)={1,2};Line(2)={2,3};Line(3)={3,4};Line(4)={4,1};\n"*
            "Curve Loop(1)={1,2,3,4};Plane Surface(1)={1};Extrude{0,0,1}{Surface{1};}\n"
        write(source,box)
        @test C.main([source,"-0","-o",dest])==dest
        check_solid(dest,8,12,1.0)
        records=values(Tessella.BRep.parse_step_entities(read(dest,String)))
        @test count(e->e.kind=="CARTESIAN_POINT",records)==8
        @test count(e->e.kind=="POLY_LOOP",records)==6
        @test count(e->e.kind=="FACETED_BREP",records)==1
        @test occursin("SI_UNIT(.MILLI.,.METRE.)",read(dest,String))
        audit_solid(dest;vertices=8,loops=6,volume=1.0,centroid=(0.5,0.5,0.5))
        stp=joinpath(directory,"source.stp")
        @test C.main(["-0",source,"-format","stp"])==stp
        check_solid(stp,8,12,1.0)
        audit_solid(stp;vertices=8,loops=6,volume=1.0,centroid=(0.5,0.5,0.5))
        # The format flag selects the payload over the output extension.
        named=joinpath(directory,"named.msh")
        @test C.main(["-0",source,"-format","step","-o",named])==named
        @test startswith(read(named,String),"ISO-10303-21;")
        # The output must not replace the input, also through another spelling.
        saved=read(source)
        for alias in (source,joinpath(directory,".","source.geo"))
            @test_throws ArgumentError C.main([source,"-0","-format","stp","-o",alias])
            @test read(source)==saved
        end
        # A relative GEO Save resolves against the script, not the caller.
        mkpath(joinpath(directory,"sub"))
        write(source,box*"Save \"sub/saved.STP\";\n")
        elsewhere=mkpath(joinpath(directory,"elsewhere"))
        cd(elsewhere) do
            @test isempty(execute_geo(source;mesh_dim=0).errors)
        end
        @test isempty(readdir(elsewhere))
        check_solid(joinpath(directory,"sub","saved.STP"),8,12,1.0)
        write(source,box)

        A.initialize()
        try
            builtin_cube(0.0,1.0;bore=true)
            @test A.write(dest)===nothing
            check_solid(dest,16,32,0.75)
            # Ten faces, two of them holed, around one open bore.
            solid=audit_solid(dest;vertices=16,loops=12,holes=2,genus=1,
                volume=0.75,centroid=(0.5,0.5,0.5))
            @test solid.faces==10
            # OpenCASCADE shapes have to be synchronized first.
            saved=read(dest)
            A.model.occ.add_sphere(5,0,0,0.4)
            @test_throws ArgumentError A.write(dest)
            @test read(dest)==saved
        finally
            A.finalize()
        end

        for (offset,side) in ((1.0e9,2.0),(0.0,1.0e-4))
            A.initialize()
            try
                builtin_cube(offset,side)
                A.option("Mesh.ScalingFactor",10)
                A.write(dest)
                shell=check_solid(dest,8,12,side^3)
                @test extrema(shell.coords)==(offset,offset+side)
                audit_solid(dest;vertices=8,loops=6,volume=side^3,
                    centroid=ntuple(_->offset+side/2,3))
            finally
                A.finalize()
            end
            # Exercise the editable solid path, including its plane fit,
            # and the measures of the reimported solid.
            A.initialize()
            try
                occ=A.model.occ
                @test only(occ.import_shapes(dest))==(3,1)
                @test occ.get_mass(3,1)≈side^3 rtol=1e-10
                @test all(isapprox.(occ.get_center_of_mass(3,1),offset+side/2;
                    rtol=0,atol=1e-9*side+4eps(offset+side)))
            finally
                A.finalize()
            end
        end

        # Several solids give one FACETED_BREP each and import as separate regions.
        A.initialize()
        try
            builtin_cube(0.0,1.0);builtin_cube(3.0,2.0)
            A.write(dest)
        finally
            A.finalize()
        end
        solids=step_faceted_audit(dest)
        @test [solid.name for solid in solids]==["Volume 1","Volume 2"]
        @test [solid.volume for solid in solids]≈[1.0,8.0] rtol=1e-12
        @test Tessella.validate(import_step(dest;fill=true)).ok
        A.initialize()
        try
            occ=A.model.occ
            @test occ.import_shapes(dest)==[(3,1),(3,2)]
            @test [occ.get_mass(3,1),occ.get_mass(3,2)]≈[1.0,8.0] rtol=1e-12
        finally
            A.finalize()
        end
    end
end

@testset "Failed STEP export preserves the destination" begin
    mktempdir() do directory
        target=joinpath(directory,"keep.step")
        write(target,"ORIGINAL\r\n")
        function export_model(build,path=target)
            A.initialize()
            try
                build()
                A.write(path)
            finally
                A.finalize()
            end
        end
        # A quarter of a cylinder in the built-in kernel, alone or after a cube
        # that is written before it fails.
        function wedge(x)
            geo=A.model.geo
            p=[geo.add_point(x+a,b,0) for (a,b) in ((0,0),(1,0),(0,1))]
            loop=geo.add_curve_loop([geo.add_line(p[1],p[2]),geo.add_circle_arc(p[2],p[1],p[3]),geo.add_line(p[3],p[1])])
            geo.extrude([(2,geo.add_plane_surface([loop]))],0,0,1);geo.synchronize()
        end
        for build in (()->wedge(0.0),()->(builtin_cube(0.0,1.0);wedge(5.0)))
            preserves(()->export_model(build),directory,target)
            message=try export_model(build);"" catch err;sprint(showerror,err) end
            @test occursin(r"is not (planar|straight)",message)
        end
        # A surface alone is no solid.
        preserves(directory,target) do
            export_model(()->(p=[A.model.geo.add_point(x,y,0) for (x,y) in ((0,0),(1,0),(0,1))];
                A.model.geo.add_plane_surface([A.model.geo.add_curve_loop([A.model.geo.add_line(p[i],p[mod1(i+1,3)]) for i in 1:3])]);
                A.model.geo.synchronize()))
        end
        stl=joinpath(directory,"triangle.stl")
        write(stl,"solid t\nfacet normal 0 0 1\nouter loop\nvertex 0 0 0\n"*
            "vertex 1 0 0\nvertex 0 1 0\nendloop\nendfacet\nendsolid t\n")
        preserves(directory,target) do
            export_model(()->A.merge(stl))
        end
        # An open GEO shell fails in its Save statement.
        geo=joinpath(directory,"open.geo")
        write(geo,"""
            Point(1)={0,0,0};Point(2)={1,0,0};Point(3)={0,1,0};Point(4)={0,0,1};
            Line(1)={1,2};Line(2)={2,3};Line(3)={3,1};Line(4)={1,4};Line(5)={2,4};Line(6)={3,4};
            Curve Loop(1)={1,2,3};Plane Surface(1)={1};
            Curve Loop(2)={1,5,-4};Plane Surface(2)={2};
            Curve Loop(3)={2,6,-5};Plane Surface(3)={3};
            Surface Loop(1)={1,2,3};Volume(1)={1};
            Save "keep.step";
            """)
        before=read(target)
        @test !isempty(execute_geo(geo;mesh_dim=0).errors)
        @test read(target)==before
        # Directory destinations and missing parents fail before writing.
        folder=mkpath(joinpath(directory,"folder.step"))
        box=()->builtin_cube(0.0,1.0)
        @test_throws ArgumentError export_model(box,folder)
        @test isdir(folder) && isempty(readdir(folder))
        @test_throws ArgumentError export_model(box,joinpath(directory,"missing","x.step"))
        @test sort(readdir(directory))==sort(["folder.step","keep.step","open.geo","triangle.stl"])
    end
end

@testset "CLI native CAD and mesh inputs use API import" begin
    mktempdir() do directory
        stl=joinpath(directory,"triangle.stl")
        write(stl,"solid triangle\nfacet normal 0 0 1\nouter loop\n"*
            "vertex 0 0 0\nvertex 1 0 0\nvertex 0 1 0\n"*
            "endloop\nendfacet\nendsolid triangle\n")
        vtk=joinpath(directory,"triangle.vtk")
        write(vtk,"# vtk DataFile Version 2.0\ntriangle\nASCII\n"*
            "DATASET UNSTRUCTURED_GRID\nPOINTS 3 double\n0 0 0\n1 0 0\n0 1 0\n"*
            "CELLS 1 4\n3 0 1 2\nCELL_TYPES 1\n5\n")
        for path in (stl,vtk)
            @test C.main([path,"-parse_and_exit"])==path
            output=joinpath(directory,basename(path)*".msh")
            @test C.main([path,"-save","-o",output])==output
            mesh=E.read_mixed_msh(output)
            @test Tessella.validate(mesh).ok
            @test size(mesh.coords,2)==3
            @test sum(size(block.nodes,2) for block in mesh.blocks if
                E.msh_dimension(Int(block.msh))==2)==1
            @test_throws ArgumentError C.main([path,"-string","n=7;"])
        end
        for fixture in ("brep_native_plane.brep","brep_contact_vertex.step",
                        "brep_iges_msbo_tet.igs")
            path=normpath(joinpath(@__DIR__,"..","fixtures",fixture))
            @test C.main([path,"-parse_and_exit"])==path
        end
        # Extensionless GEO sources retain their standalone execution path.
        path=joinpath(directory,"script")
        write(path,"Point(1)={0,0,0,1};\n")
        @test C.main([path,"-parse_and_exit"])==path
    end
end

@testset "CLI ONELAB requires an unowned session" begin
    mktempdir() do directory
        geo=joinpath(directory,"exit.geo")
        write(geo,"Exit;\n")
        for flags in (["-listen","127.0.0.1:0"],["-socket","127.0.0.1:99999"])
            A.initialize()
            try
                A.option("General.Terminal",0)
                A.model.add("caller")
                A.model.add_point(1.,0.,0.)
                A.mesh.generate(0)
                original=A.CURRENT[]
                cache=A.LAST_MESH[]
                failure=try C.main([geo;flags]);nothing catch err;err end
                @test failure isa ArgumentError && occursin("API session is open",sprint(showerror,failure))
                @test A.CURRENT[]===original && A.LAST_MESH[]===cache
            finally
                A.finalize()
            end
        end
    end
end

# The session commands reset the process-global API session. With a caller's
# session open they refuse before creating any output, and the caller keeps
# its models; without one they run as before.
@testset "session commands keep an open caller session" begin
    mktempdir() do directory
        geo=joinpath(directory,"box.geo")
        write(geo,"SetFactory(\"OpenCASCADE\");\nBox(1)={0,0,0,1,1,1};\nMesh.MeshSizeMax=.5;\n")
        output=joinpath(directory,"parts.msh");log=joinpath(directory,"run.log")
        A.initialize()
        try
            A.option("General.Terminal",0)
            A.option("Mesh.Algorithm3D",4)
            A.model.add("mine")
            A.model.occ.add_box(0,0,0,2,2,2)
            A.model.occ.synchronize()
            failure=try C.main([geo,"-3","-part","2","-o",output,"-log",log]);nothing catch err;err end
            @test failure isa ArgumentError &&
                occursin("API session is open",sprint(showerror,failure))
            @test !ispath(output) && !ispath(log)
            @test A.model.get_current()=="mine"
            @test A.model.get_entities(3)==[(3,1)]
            @test A.option("Mesh.Algorithm3D")==4
        finally
            A.finalize()
        end
        @test C.main([geo,"-3","-part","2","-o",output])==output
        @test isfile(output)
    end
end

end
