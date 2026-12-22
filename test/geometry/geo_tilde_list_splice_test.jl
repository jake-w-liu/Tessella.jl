# `l~{i}()` / `l~{i}[]` splice the list the `~{}`-suffixed name resolves to,
# as in examples/boolean/twist.geo (`Curve{l~{i-1}()}`). Gmsh 4.15.2 prints
# `n=4 3`, `m=5 7` for the equivalent Printf script.

@testset "geo tilde list splices" begin
    dir=mktempdir()
    path=joinpath(dir,"tilde.geo")
    write(path,"""
        l~{1}() = {1:4};
        i = 1;
        l~{i+1}() = {l~{i}(), 7};
        m[] = {l~{2}[]};
        """)
    ex=execute_geo(path)
    @test isempty(ex.errors)
    @test ex.lists["l_1"]==[1.0,2.0,3.0,4.0]
    @test ex.lists["l_2"]==[1.0,2.0,3.0,4.0,7.0]
    @test ex.lists["m"]==[1.0,2.0,3.0,4.0,7.0]
end

# Lists were limited to 65,536 entries and written-out ones to 64 KiB of
# text, so a group of 100,000 points stopped the script. Gmsh 4.15.2 reads
# every list below.
@testset "geo lists of a large model" begin
    mktempdir() do dir
        run(source)=(path=joinpath(dir,"list.geo");write(path,source);execute_geo(path))
        # more entries than the former limit, and more than 64 KiB of text
        n=70_000
        ex=run("""
            For i In {1:$n}
            Point(i)={i,0,0,1};
            EndFor
            all[]={1:$n};
            Physical Point(1)={1:$n};
            Physical Point(2)={$(join(1:n,","))};
            Physical Point(3)=all[];
            """)
        @test isempty(ex.errors)
        @test all(ex.model.physical[(0,k)]==1:n for k in 1:3)
        # The values and diagnostics of a written-out list are those of the
        # expression evaluator.
        ex=run("a[]={ 1, -2.5,+3e2 ,.5,1.,2E-1 };\nb[]={1,2 3};\nc[]={1,,2};\nd=1;")
        @test ex.lists["a"]==[1.0,-2.5,300.0,0.5,1.0,0.2]
        @test length(ex.errors)==2 && ex.values["d"]==1.0
        # A range names its length by its ends: an absurd one is refused
        # before anything is allocated.
        write(joinpath(dir,"list.geo"),"a[]={1:1e15};")
        execute() = try execute_geo(joinpath(dir,"list.geo")) catch err;err end
        execute()
        refused=@timed execute()
        @test refused.value isa ArgumentError
        @test occursin("expanded list exceeds",sprint(showerror,refused.value))
        @test refused.bytes<2^20
        # Appending keeps a list in place: four times the statements take
        # four times the memory, not sixteen.
        append(n)=(write(joinpath(dir,"list.geo"),
            "l[]={};\nFor i In {1:$n}\nl[]+=i;\nEndFor");execute())
        append(10)
        small=@timed append(5_000);large=@timed append(20_000)
        @test large.value.lists["l"]==1:20_000
        @test large.bytes<8*small.bytes
    end
end
