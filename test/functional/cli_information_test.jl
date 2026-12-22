import TOML

help=redirect_stdout(devnull) do
    Tessella.CLI.main(["-help"])
end
version=redirect_stdout(devnull) do
    Tessella.CLI.main(["--version"])
end
@test occursin("Usage: tessella",help) && occursin("-clscale",help)
@test version==string(Base.pkgversion(Tessella))

@testset "Tessella app exit status and argument forwarding" begin
    project=TOML.parsefile(joinpath(pkgdir(Tessella),"Project.toml"))
    @test haskey(project["apps"],"tessella")
    @test !Base.ispublic(Tessella,:main)
    mktempdir() do dir
        log=joinpath(dir,"app.log")
        open(log,"w") do io
            @test redirect_stdout(()->Tessella.main(["--version"]),io)==0
        end
        @test strip(read(log,String))==version
        open(log,"w") do io
            @test redirect_stderr(()->Tessella.main(String[]),io)!=0
        end
        @test occursin("missing input file",read(log,String))

        geo=joinpath(dir,"line input.geo")
        msh=joinpath(dir,"line output.msh")
        write(geo,"Point(1)={0,0,0,1}; Point(2)={1,0,0,1}; Line(1)={1,2};")
        @test Tessella.main(["-1",geo,"-o",msh,"-format","msh2","-nopopup"])==0
        @test startswith(replace(read(msh,String),"\r\n"=>"\n"),"\$MeshFormat\n2.2 ")
        @test any(block->block.msh==1,Tessella.read_mixed_msh(msh).blocks)
    end
end
