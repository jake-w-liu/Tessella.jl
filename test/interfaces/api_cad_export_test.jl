# SPDX-FileCopyrightText: 2026 Jake Liu
# SPDX-License-Identifier: MIT

# OpenCASCADE shapes written as BREP, XAO and STEP. Gmsh 4.15.2 reads these files
# with the same entities and measures.
module CadExportTest
using Test, Tessella

const gmsh = Tessella.gmsh

# name, shape, and the entities that a STEP file has when they are not the same:
# bodies in STEP do not share their parts.
const SHAPES = [
    ("part of a box with a hole", o->(o.addBox(0,0,0,1,1,1);o.addCylinder(.5,.5,-1,0,0,3,.3);o.cut([(3,1)],[(3,2)])), nothing),
    ("sphere in a box", o->(o.addBox(0,0,0,3,3,3);o.addSphere(1.5,1.5,1.5,1);o.cut([(3,1)],[(3,2)])), nothing),
    ("cone that narrows", o->o.addCone(0,0,0,0,1,2,1,.4), nothing),
    ("mirrored cone", o->(o.addCone(1,0,0,1,0,1,1,.4);o.mirror([(3,1)],1,1,0,0)), nothing),
    ("part of a torus", o->o.addTorus(0,0,0,2,.5,-1,1.2), nothing),
    ("balls on corners of a box", o->(o.addBox(0,0,0,1,1,1);o.addSphere(1,1,1,.4);o.addSphere(0,0,0,.3);o.fuse([(3,1)],[(3,2),(3,3)])), nothing),
    ("sector of a ball", o->o.addSphere(0,0,0,1,-1,-pi/2,pi/2,4.5), nothing),
    ("sector of a pointed cone", o->o.addCone(0,0,0,0,1,2,1,0,-1,4.5), nothing),
    ("extruded ellipse", o->(o.addDisk(0,0,0,2,1);o.extrude([(2,1)],0,0,1)), nothing),
    ("ring from a rectangle", o->(o.addRectangle(1,0,0,1,1,1);o.revolve([(2,1)],0,0,0,0,1,0,2pi)), [8,10,5,1]),
    ("scaled cylinder", o->(o.addCylinder(0,0,0,0,0,1,1);o.dilate([(3,1)],0,0,0,2,1,1)), nothing),
    ("crossing cylinders", o->(o.addCylinder(-1,0,0,2,0,0,.3);o.addCylinder(0,-1,0,0,2,0,.2);o.fuse([(3,1)],[(3,2)])), nothing),
    ("two boxes that overlap", o->(o.addBox(0,0,0,1,1,1);o.addBox(.5,.5,.5,1,1,1);o.fragment([(3,1)],[(3,2)])), [36,54,24,3]),
    # What lies inside a solid or a face follows in STEP as free entities.
    ("line, point and disk in a box", o->(o.addBox(0,0,0,1,1,1);l=o.addLine(o.addPoint(.2,.2,.2),o.addPoint(.4,.5,.6));
        q=o.addPoint(.8,.8,.2);d=o.addDisk(.6,.6,.5,.2,.1);o.fragment([(3,1)],[(1,l),(0,q),(2,d)])), nothing),
    ("line and point in a square", o->(o.addRectangle(0,0,0,1,1);l=o.addLine(o.addPoint(.2,.2,0),o.addPoint(.6,.5,0));
        q=o.addPoint(.8,.8,0);o.fragment([(2,1)],[(1,l),(0,q)])), nothing),
    ("line on a cylinder", o->(o.addCylinder(0,0,0,0,0,2,1);l=o.addLine(o.addPoint(0,1,.3),o.addPoint(0,1,1.2));
        o.fragment([(3,1)],[(1,l)])), nothing),
    ("sheet in a box", o->(o.addBox(0,0,0,1,1,1);o.addRectangle(.2,.2,.5,.5,.5);o.fragment([(3,1)],[(2,7)])), nothing),
    ("Bezier patch", o->o.addBezierSurface([o.addPoint(i,j,.3sin(i*j)) for j in 0:3 for i in 0:2],3), nothing),
    ("curves and a point", o->(p=[o.addPoint(x,y,z) for (x,y,z) in ((0,0,0),(1,1,0),(2,0,1),(3,1,1))];
        o.addSpline(p);o.addBezier(p);o.addLine(1,4);o.addEllipse(0,0,3,2,1,-1,1.,4.);o.addPoint(9,9,9)), [11,4,0,0]),
]

entities() = [length(gmsh.model.getEntities(d)) for d in 0:3]
embedded() = [sort(gmsh.model.mesh.getEmbedded(d,t)) for d in 2:3 for (_,t) in gmsh.model.getEntities(d)]
measure(d) = sum(gmsh.model.occ.getMass(d,last(e)) for e in gmsh.model.getEntities(d);init=0.0)
function session(f)
    gmsh.initialize(String[],false)
    try
        gmsh.option.setNumber("General.Terminal",0)
        f()
    finally
        gmsh.finalize()
    end
end
made(make) = (make(gmsh.model.occ);gmsh.model.occ.synchronize())

# Whether the edges of each solid are used once forwards and once backwards. The
# edge of a pole has one use.
function balanced(text::String,::Val{:brep})
    shapes = Tessella.Model._occ_brep_parse(text,"test").shapes
    uses = Dict{Int,Vector{Int}}()
    walk(ref,sign) = let s = shapes[ref.shape], sign = ref.orientation=='-' ? -sign : sign
        ref.orientation=='i' && return
        s.kind=="Ed" ? s.data.degenerate || push!(get!(()->Int[],uses,ref.shape),sign) :
            foreach(part->walk(part,sign),s.children)
    end
    foreach(s->s.kind=="So" && foreach(shell->walk(shell,1),s.children),shapes)
    return all(u->iszero(sum(u)),values(uses))
end
function balanced(text::String,::Val{:step})
    record = Dict(m[1]=>m[2] for m in eachmatch(r"#(\d+) = (.*);",text))
    numbers(s) = [m[1] for m in eachmatch(r"#(\d+)",s)]
    return all(values(record)) do body
        startswith(body,"CLOSED_SHELL") || return true
        uses = Dict{String,Int}()
        for face in numbers(body), bound in numbers(match(r"\(''\,\((.*?)\)",record[face])[1]),
                edge in numbers(record[only(numbers(record[bound]))])
            e = record[edge]
            uses[only(numbers(e))] = get(uses,only(numbers(e)),0)+(endswith(e,".T.)") ? 1 : -1)
        end
        all(iszero,values(uses))
    end
end

@testset "shapes come back from the file" begin
    mktempdir() do dir
        @testset "$name, .$extension" for (name,make,apart) in SHAPES, extension in ("brep","xao","step")
            file = joinpath(dir,"shape."*extension)
            session() do
                made(make)
                before = (entities(),[measure(d) for d in 1:3],length.(embedded()))
                gmsh.write(file)
                gmsh.open(file)
                extension=="step" && apart!==nothing || @test [measure(d) for d in 1:3] ≈ before[2] rtol=1e-7
                @test entities() == (extension=="step" && apart!==nothing ? apart : before[1])
                @test measure(3) ≈ before[2][3] rtol=1e-7
                extension=="step" || @test length.(embedded()) == before[3]
            end
            extension=="xao" || @test balanced(read(file,String),Val(Symbol(extension)))
        end
    end
end

@testset "formats and options" begin
    mktempdir() do dir
        session() do
            made(o->(o.addCylinder(0,0,0,0,0,2,.5);o.addBox(3,0,0,1,1,1)))
            file(name) = joinpath(dir,name)
            for (version,line) in ((1,"V1, (c) Matra-Datavision"),(2,"V2, (c) Matra-Datavision"),(3,"V3, (c) Open Cascade"),(0,"V3, (c) Open Cascade"))
                gmsh.option.setNumber("Geometry.OCCBrepFormatVersion",version)
                gmsh.write(file("a.brep"))
                @test readlines(file("a.brep"))[3] == "CASCADE Topology "*line
            end
            # Triangles that a CAD program stored with the shapes, with their
            # parameters, are passed over.
            text = replace(read(file("a.brep"),String),"\nTriangulations 0"=>"\nTriangulations 1\n3 1 1 0 0.1\n0 0 0 1 0 0 0 1 0\n0 0 1 0 0 1\n1 2 3")
            write(file("t.brep"),text)
            first_model = gmsh.model.getCurrent()
            gmsh.open(file("t.brep"))
            @test entities() == [10,15,9,2]
            gmsh.model.setCurrent(first_model)
            # Names, mesh sizes and groups.
            gmsh.model.setEntityName(3,2,"box <2>")
            gmsh.model.addPhysicalGroup(2,[1,3],7,"wall & floor")
            gmsh.model.addPhysicalGroup(3,[2],9)
            gmsh.model.occ.mesh.setSize([(0,1)],.125);gmsh.model.occ.synchronize()
            gmsh.write(file("a.xao"))
            # A hidden volume stays out, and so do its faces.
            gmsh.model.setVisibility([(3,1)],0,true)
            gmsh.option.setNumber("Geometry.OCCExportOnlyVisible",1)
            foreach(e->gmsh.write(file("b."*e)),("brep","step"))
            gmsh.open(file("a.xao"))
            @test gmsh.model.getEntityName(3,2) == "box <2>"
            @test gmsh.model.getPhysicalGroups() == [(2,7),(3,9)] && gmsh.model.getPhysicalName(2,7) == "wall & floor"
            @test [gmsh.model.getType(2,t) for t in gmsh.model.getEntitiesForPhysicalGroup(2,7)] == ["Cylinder","Plane"]
            @test length(collect(eachmatch(r"meshsize=\"0.125\"",read(file("a.xao"),String)))) == 1
            for e in ("brep","step")
                gmsh.open(file("b."*e))
                @test entities() == [8,12,6,1]
            end
            # The unrolled script of such a model loads an XAO file beside it.
            gmsh.model.add("ball");gmsh.model.occ.addSphere(0,0,0,1);gmsh.model.occ.synchronize()
            gmsh.model.addPhysicalGroup(3,[1],5,"ball")
            gmsh.model.mesh.field.add("MathEval",4);gmsh.model.mesh.field.setString(4,"F","0.5")
            gmsh.model.mesh.field.setAsBackgroundMesh(4)
            gmsh.write(file("s.geo_unrolled"))
            @test startswith(read(file("s.geo_unrolled"),String),"Merge \"s.geo_unrolled.xao\";\nField[4] = MathEval;")
            gmsh.open(file("s.geo_unrolled"))
            @test entities() == [2,3,1,1] && gmsh.model.getPhysicalName(3,5) == "ball" && gmsh.model.mesh.field.list() == [4]
            gmsh.model.add("empty")
            @test_throws "no OpenCASCADE geometry" gmsh.write(file("c.brep"))
        end
    end
end

end # module
