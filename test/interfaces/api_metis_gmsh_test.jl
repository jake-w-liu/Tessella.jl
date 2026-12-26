module APIMetisGmshTest
# Gmsh 4.15.2's default METIS recursive-bisection partition of a mesh
# (gmsh.model.mesh.partition(N), Mesh.PartitionCreateTopology=0), reproduced
# element by element by `_mg_gmsh_partition_assignment`. The meshes are Gmsh's own MSH4
# output: `t21s` is tutorial t21's two rectangles at MeshSize 0.2 (points,
# lines and triangles), `boxs` a unit OCC box at MeshSize 0.4 (all dimensions).
# Each expected string lists the 1-based partition of elements 1, 2, ... as
# Gmsh's Windows build reports them.
using Test, Tessella
const A=Tessella.API

const T21S_MSH = joinpath(@__DIR__, "..", "fixtures", "gmsh_4152_api_metis_t21s.msh")

const BOXS_MSH = joinpath(@__DIR__, "..", "fixtures", "gmsh_4152_api_metis_box.msh")

const EXPECTED=Dict(
    ("t21s",2)=>"1121221111111222221111111111122222222222211111111111211112111111211111211111111111122111111111121121211111122212222222212122222222122122222222221212222222222222121222212222222",
    ("t21s",3)=>"1231231112222233331111111122222223333333311111131112311112111111211121321111211121233111121121131231321112133223322233323222333333223223233223322323222332333323232332222332332",
    ("t21s",5)=>"5234115555222333344444445522111111111333344554445545355553445545354524434444354524233455455424545534454545413223111233223113133333211213213113112123221222312213212131121132212",
    ("boxs",2)=>"212121211222221121111122221221111112221112222211221122222211211112221222112211112222212111112211221122112121111112222121212211221111221211122221212111111111111111111111111111222222222222222222222222222121221121121211122122221122112221111221221212221221222111112122121111212121111222211211221222111221222121122111211122111112221222211221222211221111111111222111222222121122221122221111",
    ("boxs",3)=>"112321231111123321131222223221331111223332221111223311111233311131313122112233222222232333332233111122111112121112121121112233223333323233322233333311331133113333111333333331112222221122222122222222212321213123312113312323123322131313311133223212323123311331331121333331132321331222211232221221113223222312112313111322113311223122233221222212113333331133111111222223223322221333113311",
    ("boxs",4)=>"323241412333332232221144441441112213442213443322332233333322322223332344114411114444414111114411332244113231112214344241323322441122341422144432413222221111222111222221121212333344443334444344344343434141332242131321234133341133123331222341442414331341333122213244131122323241122444422411442443122341444231234122322234122113342344411341444311331122222211333222444444141133442233331111",
    ("boxs",8)=>"836471523888664463341177752551223318774426658833664488868644633338684877115522117775525212215721883377118381113317777371736644552244652544266564526433441122334212333442242413886677556867757876655556787251684364281831485266852266148681433852574715662871687143428357162243835471243755733721553758134672756461387234833467134218674855522671776611882244443311878333555555172266774466882211",
)

# Other settings of Gmsh's partitioner: k-way partitioning, random matching, a larger load
# imbalance, and weights, which count only when all of them are given.
const EXPECTED_SETTINGS=Dict(
    ("t21s",4,("Mesh.MetisAlgorithm"=>2,))=>"2231442222222333311111122222444444444333311221111212322223121212321221121121121221233111121121212231121211143333444433323443433333444243343443442423434434344343242434424433344",
    ("t21s",3,("Mesh.MetisEdgeMatching"=>1,))=>"3323113333332222222333333331111111111112222332323333233332233333232323222233233333322233322333323323233322312122111111111112121122111212212112113132121111211112313121131121211",
    ("t21s",5,("Mesh.MetisMaxLoadImbalance"=>30,))=>"3254113333222555544444444322111111111555544334443343533335443343534424434444434324255333433424353354534343415225111255225115155555211215215115112125221222512215212151121152212",
    ("boxs",4,("Mesh.MetisAlgorithm"=>2,"Mesh.MetisEdgeMatching"=>1,"Mesh.MetisMaxLoadImbalance"=>5,))=>"432143213444221223313344421123313334441112224433221143424222233344242344332211334444111331144413443344334343343334444343432211221121211111122211112133113311331331333111311131442244222224424442222222424123241321123433232122421122312243133411241434221443224323113124411313442143113412433414143424331241412123344332433124331134241422211243442233421111123333443333222241441122442122441133",
    ("boxs",3,("Mesh.PartitionLineWeight"=>1,"Mesh.PartitionTriWeight"=>2,"Mesh.PartitionQuadWeight"=>1,"Mesh.PartitionTetWeight"=>5,"Mesh.PartitionHexWeight"=>1,"Mesh.PartitionPrismWeight"=>1,"Mesh.PartitionPyramidWeight"=>1,))=>"113321221111133331331222222221221111123323321111333311111333331333313122112222222222222222222222111122111112121111111111113333222233322233333333333311331122313222111333332331113322221132221113322323232221313133232112313333122333131312311132213212333122331331321121232331333311231222213122221221113322223312311213111332113211323122222321223312112233331122111111322222223333113333112211"
)

function _partition_string(path,n)
    A.initialize()
    try
        A.open(path)
        class=A.LAST_MESH_CLASS[]
        parts=A._mg_gmsh_partition_assignment(A.LAST_MESH[],class,n)
        return join(parts[sortperm(class.public_tags.element_tags)])
    finally
        A.finalize()
    end
end

@testset "METIS recursive bisection matches Gmsh" begin
    # MSVCRT rand(): srand(1) gives 41, 18467, 6334.
    r=A._MGRand(UInt32(1))
    @test [A._mg_crand!(r) for _ in 1:3]==[41,18467,6334]
    for ((name,n),want) in sort!(collect(EXPECTED))
        path=name=="t21s" ? T21S_MSH : BOXS_MSH
        @test _partition_string(path,n)==want
    end
    for ((name,n,settings),want) in EXPECTED_SETTINGS
        A.initialize()
        try
            A.option("General.Terminal",0)
            A.open(name=="t21s" ? T21S_MSH : BOXS_MSH)
            A.option("Mesh.PartitionCreateTopology",0)
            foreach(((key,value),)->A.option(key,value),settings)
            A.mesh.partition(n)
            part=Dict{Int,Int}()
            for (dim,tag) in A.model.get_entities()
                own=A.model.get_partitions(dim,tag)
                foreach(tags->foreach(t->(part[Int(t)]=only(own)),tags),A.mesh.get_elements(dim,tag)[2])
            end
            @test join(part[t] for t in sort!(collect(keys(part))))==want
        finally
            A.finalize()
        end
    end
    # Graph-level entry point: 0-based parts over a 6x6 grid graph.
    nx=6; xadj=Int64[0]; adj=Int64[]
    for j in 0:nx-1, i in 0:nx-1
        for (di,dj) in ((-1,0),(1,0),(0,-1),(0,1))
            (0<=i+di<nx && 0<=j+dj<nx) && push!(adj,(j+dj)*nx+i+di)
        end
        push!(xadj,length(adj))
    end
    part=A._mg_part_graph_recursive(xadj,adj,ones(Int64,nx*nx),4)
    @test sort!(unique(part))==0:3
    @test all(count(==(p),part)==9 for p in 0:3)
end

# Slices cut the cells of each dimension by their centers, so a cell on the boundary can be
# in another part than the cell that it bounds. It then adds no ghost cells (Gmsh 4.15.2:
# 184 cells, 619 copies; Tessella had more).
@testset "SimplePartition" begin
    A.initialize()
    try
        A.option("General.Terminal",0)
        A.open(BOXS_MSH)
        A.option("Mesh.PartitionCreateGhostCells",1)
        A.plugin.set_number("SimplePartition","NumSlicesX",3)
        A.plugin.set_number("SimplePartition","NumSlicesY",2)
        A.plugin.run("SimplePartition")
        ghosts=A.LAST_MESH[].partition_data.ghost_elements
        @test length(ghosts)==184
        @test sum(ghost->length(ghost.ghost_partitions),ghosts)==619
        # The mean of the three equal coordinates of a second-order line on the side
        # x = 0.1 is rounded to a number above 0.1; the line is in the last slice.
        A.clear()
        A.model.occ.add_rectangle(-0.5,-0.5,0,0.6,0.6);A.model.occ.synchronize()
        A.option("Mesh.MeshSizeMax",0.2);A.option("Mesh.PartitionCreateGhostCells",0)
        A.mesh.generate(2);A.mesh.set_order(2)
        A.plugin.set_number("SimplePartition","NumSlicesX",2)
        A.plugin.set_number("SimplePartition","NumSlicesY",1)
        A.plugin.run("SimplePartition")
        @test A.model.get_number_of_partitions()==2
    finally
        A.finalize()
    end
end
end
