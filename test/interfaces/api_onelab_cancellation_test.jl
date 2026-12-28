module OnelabCancellationChecks
using Test,Tessella,Sockets
const A=Tessella.API
const SocketHandle=Sys.iswindows() ? Base.Libc.WindowsRawSocket : Base.RawFD

function relay_peer(directory)
    output=joinpath(directory,"separate client.txt")
    fixture=joinpath(@__DIR__,"..","fixtures","onelab_native_client.jl")
    quote_arg=Sys.iswindows() ? A._onelab_windows_quote : Base.shell_escape_posixly
    command=join(quote_arg.(String[Base.julia_cmd().exec[1],"--startup-file=no",
        "--compile=min","-O0",fixture,"relay",output])," ")
    return command
end

function connect_peer(runner)
    # The test process is the socket peer. Get the listening port as soon
    # as the job starts, without charging a second Julia startup against
    # the run deadline or racing a partial address file.
    ready() = lock(A._ONELAB_RUN_LOCK) do
        istaskdone(runner) || any(engine -> any(job -> job.reader !== nothing,
            engine.jobs), keys(A._ONELAB_ACTIVE_ENGINES))
    end
    timedwait(ready,15.;pollint=.01)==:ok || error("ONELAB listener failed to start")
    istaskdone(runner) && error("ONELAB exited before connecting: $(fetch(runner))")
    engine = lock(A._ONELAB_RUN_LOCK) do
        only(keys(A._ONELAB_ACTIVE_ENGINES))
    end
    host,port=getsockname(only(engine.jobs).listener)
    peer=connect(host,port)
    buffer=Ref{Cint}(4096)
    result=if Sys.iswindows()
        ccall((:setsockopt,"ws2_32"),Cint,
            (SocketHandle,Cint,Cint,Ref{Cint},Cint),fd(peer),0xffff,0x1002,buffer,4)
    else
        ccall(:setsockopt,Cint,(Base.RawFD,Cint,Cint,Ref{Cint},Cuint),fd(peer),
            Sys.islinux() ? 1 : 0xffff,Sys.islinux() ? 8 : 0x1002,buffer,4)
    end
    @test result==0
    for (kind,payload) in ((1,string(getpid())),(25,"1.3\0string"))
        write(peer,htol(Int32(kind)));write(peer,htol(Int32(ncodeunits(payload))))
        write(peer,payload);flush(peer)
    end
    return peer,engine
end

function pending_write(engine)
    Base.iolock_begin()
    try
        for job in engine.jobs
            socket=job.socket
            socket===nothing && continue
            socket.handle==C_NULL && continue
            queued=GC.@preserve socket ccall(:uv_stream_get_write_queue_size,
                Csize_t,(Ptr{Cvoid},),socket.handle)
            queued>0 && return true
        end
        return false
    finally
        Base.iolock_end()
    end
end

@testset "ONELAB cancellation with surviving socket peer" begin
    A.initialize();A.option("General.Terminal",0)
    try
        mktempdir() do directory
            for reset in (true,false)
                A.onelab.set_string("huge",[repeat("x",4*1024*1024)])
                command=relay_peer(directory)
                runner=@async try
                    A.onelab.run("separate client",command;
                        timeout=reset ? 30. : 15.,connect_timeout=10.)
                    nothing
                catch exception
                    exception
                end
                peer,engine=connect_peer(runner)
                @test only(engine.jobs).process !== nothing
                emergency_fired=Ref(false)
                emergency=nothing
                try
                    # Compiling the first reply and serializing the 4 MiB
                    # parameter can take seconds on a cold worker. Verify a
                    # blocked write before timing cancellation or arming the
                    # emergency close. Leave the server's watchdog untouched.
                    @test timedwait(()->pending_write(engine),12.;pollint=.01)==:ok
                    now=A._onelab_monotonic_time()
                    due=reset ? now : engine.deadline
                    @test due>=now
                    remaining=max(0.,due-now)
                    emergency=Timer(remaining+6.) do timer
                        emergency_fired[]=true
                        close(peer)
                    end
                    reset && A.initialize()
                    @test timedwait(()->istaskdone(runner),remaining+5.;pollint=.01)==:ok
                    elapsed=A._onelab_monotonic_time()-due
                    result=fetch(runner)
                    @test result isa ArgumentError
                    @test occursin(reset ? "cancelled" : "timed out",sprint(showerror,result))
                    @test 0.0 <= elapsed < (reset ? 4. : 1.)
                    @test !emergency_fired[]
                    @test isempty(A._ONELAB_ACTIVE_ENGINES)
                    @test all(job->job.process.closed && istaskdone(job.reader),engine.jobs)
                    @test all(job->!isopen(job.socket) && !isopen(job.listener),engine.jobs)
                finally
                    emergency===nothing || close(emergency)
                    isopen(peer) && close(peer)
                end
            end
        end
    finally
        A.finalize()
    end
end
end
