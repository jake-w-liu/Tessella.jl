module IoStlFrontendChecks
# Focused checks for the `.stl` session lifecycle, the versioned `.mshN`
# write aliases, `Extrude {shapes} Using Wire {expr}` (OCC pipe), and
# BoundaryLayer field resolution in `.geo` meshing.
using Test, Tessella
const A=Tessella.API

const _TRI_STL="""
solid tile
 facet normal 0 0 1
  outer loop
   vertex 0 0 0
   vertex 1 0 0
   vertex 0 1 0
  endloop
 endfacet
 facet normal 0 0 1
  outer loop
   vertex 1 0 0
   vertex 1 1 0
   vertex 0 1 0
  endloop
 endfacet
endsolid tile
"""

function _write_binary_stl(path)
    open(path,"w") do io
        write(io,zeros(UInt8,80))
        write(io,UInt32(1))
        for v in (0f0,0f0,1f0, 0f0,0f0,0f0, 1f0,0f0,0f0, 0f0,1f0,0f0)
            write(io,Float32(v))
        end
        write(io,UInt16(0))
    end
    return path
end

function _errtext(f)
    try
        f()
    catch err
        return sprint(showerror,err)
    end
    return ""
end

_geo_path(path)=replace(path,'\\'=>'/')

function _execute_geo_source(source::AbstractString;mesh_dim=0)
    return mktemp() do path,io
        write(io,source);close(io)
        execute_geo(path;mesh_dim=mesh_dim)
    end
end

function _geo_error(source::AbstractString;mesh_dim=0)
    try
        ex=_execute_geo_source(source;mesh_dim)
        # Recoverable `Error   :` diagnostics surface through
        # `exec.errors`, not a throw — re-materialize them so the
        # assertions below keep checking the upstream text.
        !isempty(ex.errors) ?
            ArgumentError(join(ex.errors,"\n")) : nothing
    catch err
        return err
    end
end

@testset ".stl session lifecycle (open/merge/write)" begin
    A.initialize()
    try
        dir=mktempdir()
        stl=joinpath(dir,"tile.stl");write(stl,_TRI_STL)
        A.open(stl)
        @test (2,1) in A.model.get_entities()
        @test A.model.get_type(2,1)=="Discrete surface"
        types,etags,ntags=A.mesh.get_elements()
        @test Set(types)==Set([2])
        @test length(reduce(vcat,etags;init=eltype(first(etags))[]))==2
        # Re-writing the session mesh emits ASCII STL facets.
        out=joinpath(dir,"copy.stl")
        A.write(out)
        @test isfile(out)
        text=read(out,String)
        @test occursin("solid",text) && occursin("endsolid",text)
        @test length(collect(eachmatch(r"facet normal",text)))==2
        # Merging the same STL lands on the lowest free discrete surface.
        A.merge(stl)
        @test (2,2) in A.model.get_entities()
        @test A.model.get_type(2,2)=="Discrete surface"
        types2,etags2,_=A.mesh.get_elements()
        @test length(reduce(vcat,etags2;init=eltype(first(etags2))[]))==4
        # Binary STL reads through the same channel.
        binary=_write_binary_stl(joinpath(dir,"one.stl"))
        A.merge(binary)
        @test (2,3) in A.model.get_entities()
        # Only explicit surface elements are exported. A volume without
        # surface elements yields a valid empty solid in both encodings.
        A.model.add("vol")
        A.model.add_discrete_entity(3,1)
        A.mesh.add_nodes(3,1,[1,2,3,4],[0.,0.,0., 1.,0.,0., 0.,1.,0., 0.,0.,1.])
        A.mesh.add_elements_by_type(1,4,[7],[1,2,3,4])
        empty_stl=joinpath(dir,"volume.stl")
        @test A.write(empty_stl) === nothing
        @test readlines(empty_stl)==["solid Created by Gmsh","endsolid Created by Gmsh"]
        A.option("Mesh.Binary",1)
        @test A.write(empty_stl) === nothing
        data=read(empty_stl)
        @test length(data)==84 && all(iszero,@view(data[81:84]))
    finally
        A.finalize()
    end
end

@testset "solids and repeated facets of STL files" begin
    # Expected values from Gmsh 4.15.2.
    facet(p...) = "facet normal 0 0 1\nouter loop\n"*join("vertex $(q[1]) $(q[2]) 0\n" for q in p)*"endloop\nendfacet\n"
    a,b,c,d,e = (0,0),(1,0),(0,1),(1,1),(2,0)
    parts = "solid  first part é \n"*facet(a,b,c)*"endsolid x\nsolid\n"*facet(b,d,c)*"endsolid\nsolid third\n"*facet(b,e,d)*"endsolid\n"
    repeated = "solid s0\n"*facet(a,b,c)*facet(b,d,c)*facet(a,b,c)*facet(c,b,a)*facet(a,b,b)*"endsolid s0\n"
    flat = "solid s0\n"*facet(a,b,c)*facet(a,b,(.5,1e-7))*facet(b,d,c)*"endsolid s0\n"
    surfaces() = [(tag,A.model.get_entity_name(2,tag),Int.(only(A.mesh.get_elements(2,tag)[3]))) for (_,tag) in A.model.get_entities(2)]
    three(tag,node) = [(tag+1," first part  ",node.+[1,2,3]),(tag+2,"",node.+[2,5,3]),(tag+3,"third",node.+[2,8,5])]
    mktempdir() do dir
        file(name,text) = (path=joinpath(dir,name);write(path,text);path)
        function read(f,options...)
            A.initialize()
            try
                A.option("General.Terminal",0);foreach(pair->A.option(pair...),options);f()
            finally
                A.finalize()
            end
        end
        path = file("n.stl",parts)
        read() do
            A.merge(path);@test surfaces() == three(0,0)
            A.merge(path);@test surfaces() == [three(0,0);three(3,9)]
            A.write(joinpath(dir,"b.stl"))
        end
        read(()->(A.open(path);@test surfaces() == three(0,0)))
        read(()->(A.open(file("n.geo","Merge \"n.stl\";\nMerge \"n.stl\";\n"));@test surfaces() == [three(0,0);three(3,9)]))
        # The numbers of its nodes follow the ones of the mesh.
        read() do
            A.open(file("m.geo","Point(1)={0,0,5,9};Point(2)={1,0,5,9};Line(1)={1,2};Mesh 1;\nMerge \"n.stl\";\n"))
            @test surfaces() == three(0,2) && A.mesh.get_max_node_tag() == 11
        end
        # A binary file with two solids.
        solid(name,p...) = [name*"\0"^(80-length(name));String(reinterpret(UInt8,UInt32[1]));
            String(reinterpret(UInt8,Float32[0,0,1,(x for q in p for x in (q...,0))...]));"\0\0"]
        binary = file("c.stl",join([solid("one",a,b,c);solid("two",b,d,c)]))
        read(()->(A.merge(binary);@test surfaces() == [(1,"one",[1,2,3]),(2,"two",[2,5,3])]))
        repeats = file("r.stl",repeated);flats = file("f.stl",flat)
        once = [1,2,3,2,5,3]
        for (value,nodes) in ((0,[once;1:3;3:-1:1]),(1,once),(2,once))
            read("Mesh.StlRemoveBadTriangles"=>value) do
                A.merge(repeats);@test surfaces() == [(1,"s0",nodes)]
            end
            read(()->(A.open(file("r.geo","Mesh.StlRemoveBadTriangles=$value;Merge \"r.stl\";\n"));@test surfaces() == [(1,"s0",nodes)]))
        end
        for (value,tolerance,nodes) in ((1,1e-3,[1,2,3,1,2,6,2,8,3]),(2,1e-8,[1,2,3,1,2,6,2,8,3]),(2,1e-3,[1,2,3,2,8,3]))
            read("Mesh.StlRemoveBadTriangles"=>value,"Geometry.Tolerance"=>tolerance) do
                A.merge(flats);@test surfaces() == [(1,"s0",nodes)]
            end
        end
    end
end

@testset ".mshN write aliases" begin
    A.initialize()
    try
        dir=mktempdir()
        stl=joinpath(dir,"tile.stl");write(stl,_TRI_STL)
        A.open(stl)
        for (ext,want) in (("msh2","2.2"),("msh22","2.2"),
                           ("msh4","4.1"),("msh41","4.1"),("msh","4.1"))
            path=joinpath(dir,"out.$ext")
            A.write(path)
            @test isfile(path)
            head=readlines(path)
            @test head[1]==raw"$MeshFormat"
            @test startswith(head[2],want)
        end
        for (ext,want) in (("msh1","\$NOD"),("msh3","\$MeshFormat\n3 0 8"),("msh40","\$MeshFormat\n4 0 8"))
            path=joinpath(dir,"out.$ext")
            A.write(path)
            @test startswith(read(path,String),want)
        end
    finally
        A.finalize()
    end
end

@testset "GEO Include/Merge/Save .stl and .mshN" begin
    dir=mktempdir()
    stl=joinpath(dir,"tile.stl");write(stl,_TRI_STL)
    out_stl=joinpath(dir,"saved.stl")
    out_msh=joinpath(dir,"saved.msh41")
    r=_execute_geo_source("""
        Merge "$(_geo_path(stl))";
        Save "$(_geo_path(out_stl))";
        Save "$(_geo_path(out_msh))";
        """)
    @test haskey(r.model.meshing.imported_entities,(2,1))
    @test r.model.meshing.imported_entities[(2,1)].kind=="Discrete surface"
    @test isfile(out_stl) && occursin("facet normal",read(out_stl,String))
    @test isfile(out_msh)
    head=readlines(out_msh)
    @test head[1]==raw"$MeshFormat" && startswith(head[2],"4.1")
    err=_geo_error("""
        Save "$(_geo_path(joinpath(dir,"bad.msh5")))";
        """)
    @test err isa ArgumentError
    @test occursin("Unknown output file format",sprint(showerror,err))
    @test !isfile(joinpath(dir,"bad.msh5"))
end

const _PIPE_SQUARE="""
Point(1) = {0,0,0,1};
Point(2) = {1,0,0,1};
Point(3) = {1,1,0,1};
Point(4) = {0,1,0,1};
Line(1) = {1,2};
Line(2) = {2,3};
Line(3) = {3,4};
Line(4) = {4,1};
Curve Loop(1) = {1,2,3,4};
Plane Surface(1) = {1};
Point(5) = {0.5,0.5,0,1};
Point(6) = {0.5,0.5,1,1};
Line(5) = {5,6};
Wire(2) = {5};
"""

@testset "OCC `Extrude {shapes} Using Wire {expr}`" begin
    err=_geo_error(_PIPE_SQUARE * """
        Extrude { Surface{1}; } Using Wire {2}
        """)
    @test err isa ArgumentError
    @test occursin("Pipe only available",sprint(showerror,err))

    r=_execute_geo_source("SetFactory(\"OpenCASCADE\");\n" * _PIPE_SQUARE * """
        v[] = Extrude { Surface{1}; } Using Wire {2};
        """)
    # The unit-square profile swept one unit up produces a cube volume plus
    # lateral faces, all published back into the GEO records.
    @test length(r.model.volumes)>=1
    @test length(r.model.surfaces)>=5
    vtags=Int.(r.lists["v"])
    @test any(t->haskey(r.model.volumes,t),vtags)

    # A `Curve{}` profile produces a piped surface rather than a solid.
    r2=_execute_geo_source("SetFactory(\"OpenCASCADE\");\n" * _PIPE_SQUARE * """
        s[] = Extrude { Curve{1}; } Using Wire {2};
        """)
    stags=Int.(r2.lists["s"])
    @test any(t->haskey(r2.model.surfaces,t),stags)
end

@testset "BoundaryLayer field resolution in .geo meshing" begin
    square="""
    Point(1) = {0,0,0,0.5};
    Point(2) = {1,0,0,0.5};
    Point(3) = {1,1,0,0.5};
    Point(4) = {0,1,0,0.5};
    Line(1) = {1,2};
    Line(2) = {2,3};
    Line(3) = {3,4};
    Line(4) = {4,1};
    Curve Loop(1) = {1,2,3,4};
    Plane Surface(1) = {1};
    """
    # A BoundaryLayer field used as `Background Field` resolves through the
    # model context (wall distance -> hwall/ratio/thickness/hfar growth) and
    # genuinely feeds the mesher: the curves grade to ~0.08 near the walls,
    # far denser than the 0.5 point lc.
    r=_execute_geo_source(square * """
        Field[1] = BoundaryLayer;
        Field[1].CurvesList = {1,2,3,4};
        Field[1].Size = 0.08;
        Field[1].Ratio = 1.4;
        Field[1].Thickness = 0.5;
        Field[1].SizeFar = 0.3;
        Background Field = 1;
        Mesh 1;
        """)
    @test r.mesh!==nothing && size(r.mesh.coords,2)>=20

    # `BoundaryLayer Field =` selects layer generation; without a layer
    # consumer the selection must reject loudly instead of meshing on.
    err=_geo_error(square * """
        Field[1] = BoundaryLayer;
        Field[1].CurvesList = {1,2,3,4};
        BoundaryLayer Field = 1;
        Mesh 2;
        """)
    @test err isa ArgumentError
    @test occursin("admits no layer row",sprint(showerror,err))

    err=_geo_error(square * """
        Field[1] = MathEval;
        Field[1].F = "0.2";
        BoundaryLayer Field = 1;
        Mesh 2;
        """)
    @test err isa ArgumentError
    @test occursin("not BoundaryLayer",sprint(showerror,err))

    err=_geo_error(square * """
        BoundaryLayer Field = 9;
        Mesh 2;
        """)
    @test err isa ArgumentError
    @test occursin("not declared",sprint(showerror,err))
end

end # module
