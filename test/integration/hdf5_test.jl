module HDF5MeshChecks
using Test, HDF5, Tessella
const T = Tessella.IO
const A = Tessella.API
const formats = (("med",T.read_med,T.write_med),("cgns",T.read_cgns,T.write_cgns))

function fixture()
    # Crossing the element block boundary must not split entity 7.
    xyz = [0. 1 0 0 0; 0 0 1 0 0; 0 0 0 1 -1]
    MixedMesh(xyz,[ElementBlock(4,reshape([1,2,3,4],4,1),[42]),
                   ElementBlock(2,reshape([1,2,3],3,1),[42]),
                   ElementBlock(4,reshape([1,3,2,5],4,1),[42])];
              elementary_entities=[[7],[11],[7]],
              physical_names=Dict((2,42)=>"wall plate",(3,42)=>"water"))
end

function check_mesh(m)
    @test m.coords == fixture().coords
    @test m.physical_names == fixture().physical_names
    @test Set(keys(m.entity_data.entities))==Set([(2,11),(3,7)])
    @test all(==(42),Iterators.flatten(b.tags for b in m.blocks))
    @test only(b.nodes for b in m.blocks if b.msh==4)==[1 1;2 3;3 2;4 5]
    @test only(b.nodes for b in m.blocks if b.msh==2)==reshape([1,2,3],3,1)
    @test validate(m).ok
end

@testset "Unstructured MED and CGNS" begin
    for (kind,reader,writer) in formats
        mktempdir() do dir
            p = joinpath(dir,"mesh.$kind")
            writer(p,fixture())
            check_mesh(reader(p))
            h5open(p,"r") do f
                if kind=="med"
                    mesh = f["ENS_MAA/Mesh"]
                    step = mesh[only(keys(mesh))]
                    @test read(step["MAI/TE4/NOD"]) == [1,1,3,2,2,3,4,5]
                    @test read(step["NOE/COO"]) == vec(permutedims(fixture().coords))
                else
                    @test size(f["Base/Mesh/ data"]) == (1,3)
                    @test vec(read(f["Base/Mesh/ data"])) == [5,2,0]
                    @test read(f["Base/Mesh/4_V_7/ElementConnectivity/ data"]) ==
                          [1,2,3,4,1,3,2,5]
                end
            end
            # Late failures after dataset creation must not alter a prior file.
            bad = fixture()
            bad.physical_names[2,42] = "x"^81
            before = read(p)
            @test_throws ArgumentError writer(p,bad)
            @test read(p)==before
            @test readdir(dir)==[basename(p)]
            A.initialize()
            try
                @test A.open(p)===nothing
                @test sort(A.model.get_entities())==[(2,11),(3,7)]
                @test sort(A.model.get_physical_groups())==[(2,42),(3,42)]
                @test A.model.get_physical_name(2,42)=="wall plate"
                @test length(A.mesh.get_nodes()[1])==5
                q = joinpath(dir,"api.$kind")
                @test A.write(q)===nothing
                out = reader(q)
                @test out.physical_names==fixture().physical_names
                @test validate(out).ok
                @test A.merge(q)===nothing
                @test length(unique(A.mesh.get_nodes()[1]))==10
                original = A.mesh.get_nodes()
                h5open(q,"r+") do f
                    if kind=="med"
                        mesh = f["ENS_MAA/Mesh"]
                        mesh[only(keys(mesh))]["MAI/TR3/NOD"][1] = Int32(12)
                    else
                        f["Base/Mesh/4_V_7/ElementConnectivity/ data"][1] = Int32(12)
                    end
                end
                @test_throws ArgumentError reader(q)
                @test_throws ArgumentError A.open(q)
                @test_throws ArgumentError A.merge(q)
                @test A.mesh.get_nodes()==original
            finally
                A.finalize()
            end
            out = joinpath(dir,"from CLI.msh")
            Tessella.CLI.main([p,"-save","-o",out])
            @test validate(read_mixed_msh(out)).ok
            dst = joinpath(dir,"roundtrip.$kind")
            Tessella.CLI.main([out,"-save","-o",dst,"-format",kind])
            @test reader(dst).physical_names==fixture().physical_names
            Tessella.CLI.main(["-convert",p])
            @test read_mixed_msh(p*"_new").physical_names==fixture().physical_names
        end
    end
end

@testset "MED and CGNS local high-order connectivity" begin
    mktempdir() do dir
        for (kind,reader,writer) in formats
            ks = kind=="med" ? (1,2,3,4,5,6,7,8,9,10,11,12,13,15,16,17,18,19) :
                (1,2,3,4,5,6,7,8,9,10,11,12,13,14,16,17,18,21,26,29,36)
            for k in ks
                n = Tessella.Elements.msh_num_nodes(k)
                xyz = zeros(3,n)
                xyz[1,:] .= 1:n
                mesh = MixedMesh(xyz,[ElementBlock(k,reshape(1:n,n,1),[11])])
                path = joinpath(dir,"higher.$kind")
                writer(path,mesh)
                actual = reader(path)
                @test actual.coords==mesh.coords
                @test only(actual.blocks).msh==k
                @test only(actual.blocks).nodes==only(mesh.blocks).nodes
            end
        end
    end
end

@testset "GEO save and merge with overlapping groups" begin
    mktempdir() do dir
        for (kind,reader,writer) in formats
            src = joinpath(dir,"a.geo")
            file = joinpath(dir,"unit.$kind")
            write(src,"""
                Point(1) = {0,0,0,0.3};
                Point(2) = {1,0,0,0.3};
                Line(7) = {1,2};
                Physical Curve("wire", 7) = {7};
                Physical Curve("feed", 11) = {7};
                Mesh 1;
                Save "unit.$kind";
                """)
            Tessella.CLI.main([src])
            m = reader(file)
            @test m.physical_names==Dict((1,7)=>"wire",(1,11)=>"feed")
            @test sort(m.entity_data.entities[(1,7)].physical_tags)==[7,11]
            for binary in (false,true)
                v2 = joinpath(dir,"wire-$kind-$binary.msh")
                write_mixed_msh(v2,m;version=2.2,binary)
                back = read_mixed_msh(v2)
                wire = only(b for b in m.blocks if b.msh==1)
                restored,owners = only((b,tags) for (b,tags) in
                    zip(back.blocks,back.elementary_entities) if b.msh==1)
                n = length(wire.tags)
                # The standalone MSH2 reader merges per-group copies and
                # records the complete membership on their owning curve.
                @test restored.tags==fill(7,n)
                @test owners==fill(7,n)
                @test restored.nodes==wire.nodes
                @test back.entity_data.entities[(1,7)].physical_tags==[7,11]
                @test validate(back).ok
            end
            merge = joinpath(dir,"merge.geo")
            write(merge,"Merge \"unit.$kind\"; Save \"unit.msh4\";")
            Tessella.CLI.main([merge])
            out = read_mixed_msh(joinpath(dir,"unit.msh4"))
            @test out.physical_names==m.physical_names
            @test size(out.coords)==size(m.coords)
        end
    end
end

@testset "Node groups, BC lists and failure boundaries" begin
    mktempdir() do dir
        for (kind,reader,writer) in formats
            path = joinpath(dir,"extras.$kind")
            base = fixture()
            orphan = MixedMesh(hcat(base.coords,zeros(3)),base.blocks)
            @test_throws ArgumentError writer(path,orphan)
            @test !ispath(path)
            points = MixedMesh(base.coords,
                [base.blocks; ElementBlock(15,[1 2],Int32[7,7])])
            writer(path,points)
            back = reader(path)
            @test length(filter(k->k[1]==0,keys(back.entity_data.entities)))==2
            @test validate(back).ok

            writer(path,base)
            h5open(path,"r+") do f
                if kind=="med"
                    @test read_attribute(f["INFOS_GENERALES"],"MAJ")==4
                    mesh = f["ENS_MAA/Mesh"]
                    step = mesh[only(keys(mesh))]
                    step["NOE/FAM"][1:2] = Int32[4,4]
                    fam = create_group(f,"FAS/Mesh/NOEUD/nodes")
                    write_attribute(fam,"NUM",Int32(4))
                    gro = create_group(fam,"GRO")
                    write_attribute(gro,"NBR",Int32(1))
                    Base.get_extension(Tessella,:TessellaHDF5Ext).med_family_names(gro,["ports"])
                else
                    bc = f["Base/Mesh/ZoneBC/V_7"]
                    HDF5.delete_object(bc,"PointRange")
                    pl = create_group(bc,"PointList")
                    pl[" data"] = Int64[2,1]
                end
            end
            if kind=="med"
                with_groups = reader(path)
                @test with_groups.physical_names[(0,1)]=="ports"
                @test only(b.nodes for b in with_groups.blocks if b.msh==15)==[1 2]
                @test validate(with_groups).ok
                check_mesh(reader(path;node_groups=false))
                A.initialize()
                try
                    A.open(path)
                    @test isempty(A.model.get_entities(0))
                    A.option("Mesh.MedImportGroupsOfNodes",1)
                    A.open(path)
                    @test length(A.model.get_entities(0))==2
                    @test A.model.get_physical_name(0,1)=="ports"
                finally
                    A.finalize()
                end
                h5open(path,"r+") do f
                    create_group(f,"CHA/temperature")
                end
            else
                check_mesh(reader(path))
                h5open(path,"r+") do f
                    flow = create_group(f,"Base/Mesh/Flow")
                    write_attribute(flow,"label","FlowSolution_t")
                end
            end
            @test_throws ArgumentError reader(path)
        end
    end
end

@testset "Families across sections and optional MED numbers" begin
    mktempdir() do dir
        points = MixedMesh([0. 1; 0 0; 0 0],[
            ElementBlock(1,reshape([1,2],2,1),[3]),
            ElementBlock(15,[1 2],[7,7])];
            elementary_entities=[[3],[1,2]],physical_names=Dict((0,7)=>""))
        for (kind,reader,writer) in formats
            path = joinpath(dir,"points.$kind")
            writer(path,points)
            if kind=="cgns"
                # Two separate NODE sections refer to the same family P_1.
                h5open(path,"r+") do f
                    f["Base/Mesh/ZoneBC/P_2/FamilyName/ data"][3] = Int8('1')
                end
            end
            back = reader(path)
            @test back.physical_names[(0,7)]=="Physical_7"
            @test count(k->k[1]==0,keys(back.entity_data.entities))==2
            @test validate(back).ok
        end
        path = joinpath(dir,"partial.med")
        T.write_med(path,fixture())
        h5open(path,"r+") do f
            mesh = f["ENS_MAA/Mesh"]
            tri = mesh[only(keys(mesh))]["MAI/TR3"]
            # The tetrahedra already use 1 and 3. A positional number for
            # the triangle would clash in either possible block order.
            HDF5.delete_object(tri,"NUM")
        end
        back = T.read_med(path)
        check_mesh(back)
        @test Dict(block.msh=>ids for (block,ids) in
            zip(back.blocks,back.entity_data.external_element_tags))==Dict(4=>[1,3],2=>[2])
    end
end

@testset "Unsupported MED and CGNS content is not dropped" begin
    hdf = Base.get_extension(Tessella,:TessellaHDF5Ext)
    node(f,parent,name,label) = hdf.ascii_attr(create_group(f[parent],name),"label",label,33)
    function step(f)
        mesh = f["ENS_MAA/Mesh"]
        return mesh[only(keys(mesh))]
    end
    profile(name) = f -> begin
        g = step(f)[name]
        HDF5.delete_attribute(g,"PFL")
        hdf.ascii_attr(g,"PFL","nodes_on_wall")
    end
    med = (
        "MED profiles" => profile("NOE"),
        "MED profiles" => profile("MAI/TE4"),
        "nodal connectivity" => f -> HDF5.delete_object(step(f),"MAI/TR3/NOD"),
        "No elements" => f -> HDF5.delete_object(step(f),"MAI"))
    zone = "Base/Mesh"
    cgns = (
        "DiscreteData" => f -> node(f,zone,"Data","DiscreteData_t"),
        "ZoneSubRegion" => f -> node(f,zone,"Region","ZoneSubRegion_t"),
        "ArbitraryGridMotion" => f -> node(f,zone,"Motion","ArbitraryGridMotion_t"),
        "RigidGridMotion" => f -> node(f,zone,"Motion","RigidGridMotion_t"),
        "boundary data" => f -> begin
            node(f,"$zone/ZoneBC/V_7","Values","BCDataSet_t")
            node(f,"$zone/ZoneBC/V_7/Values","Dirichlet","BCData_t")
        end)
    mktempdir() do dir
        for (kind,reader,writer) in formats, (message,mutate!) in (kind=="med" ? med : cgns)
            path = joinpath(dir,"unsupported.$kind")
            writer(path,fixture())
            h5open(mutate!,path,"r+")
            @test_throws message reader(path)
            # The failed read must release the file, also on Windows.
            rm(path)
        end
        # Boundary data sets without values only restate the BC type.
        path = joinpath(dir,"typed.cgns")
        write_cgns = formats[2][3]
        write_cgns(path,fixture())
        h5open(f -> node(f,"$zone/ZoneBC/V_7","Type","BCDataSet_t"),path,"r+")
        check_mesh(formats[2][2](path))
    end
end
end
