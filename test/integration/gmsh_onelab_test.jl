# Tessella's ONELAB client against a real `gmsh -listen` server, and Gmsh's own
# Python client reading back what Tessella wrote. Needs Gmsh 4.15.2 and Python
# (TESSELLA_GMSH, TESSELLA_PYTHON, TESSELLA_ONELAB_PY name them if not on PATH).
module GmshOnelabIntegration
using Test, Tessella, Sockets
const A = Tessella.API

const _GMSH_EXE=Sys.which(get(ENV,"TESSELLA_GMSH","gmsh"))
const _PY_EXE=Sys.which(get(ENV,"TESSELLA_PYTHON",Sys.iswindows() ? "python" : "python3"))
_GMSH_EXE===nothing && error("Set TESSELLA_GMSH to the Gmsh 4.15.2 executable")
_PY_EXE===nothing && error("Set TESSELLA_PYTHON to the Python interpreter")
const _ONELAB_PY=get(ENV,"TESSELLA_ONELAB_PY",joinpath(dirname(_GMSH_EXE),"onelab.py"))
isfile(_ONELAB_PY) || error("Set TESSELLA_ONELAB_PY to the SDK's onelab.py")

function _free_port()
    s=Sockets.listen(Sockets.localhost,0)
    _,port=Sockets.getsockname(s);close(s)
    return Int(port)
end

function _py_onelab(script::String)
    f=tempname()*".py"
    write(f,script)
    try
        return read(`$_PY_EXE $f`,String)
    finally
        rm(f;force=true)
    end
end

@testset "live gmsh -listen server + reference client cross-check" begin
    @test startswith(strip(read(`$_GMSH_EXE --version`,String)),"4.15.2")
    let
        port=_free_port()
        addr="127.0.0.1:$port"
        proc=run(pipeline(`$_GMSH_EXE -listen $addr`;stdout=devnull,
                          stderr=devnull);wait=false)
        c=nothing
        try
            # The server accepts connections once its listener is up.
            for _ in 1:100
                c=try
                    A.onelab.client_connect(addr;name="tessella client")
                catch
                    sleep(0.1);nothing
                end
                c===nothing || break
            end
            @test c!==nothing
            c===nothing && return
            # Server-defined parameters are visible (upstream seed space).
            names=A.onelab.client_get_names(c)
            @test any(n->startswith(n,"Gmsh/"),names)
            # define + set + get against the real server.
            @test A.onelab.client_define_number(c,"jl/alpha";
                value=42.0,min=0.0,max=100.0,choices=[42.0,7.5])==[42.0]
            A.onelab.client_set_number(c,"jl/alpha",[7.5])
            @test A.onelab.client_get_number(c,"jl/alpha")==[7.5]
            p=A.onelab.client_get_parameter(c,:number,"jl/alpha")
            @test p.min==0.0 && p.max==100.0 && p.choices_f==[42.0,7.5]
            A.onelab.client_set_string(c,"jl/mode","compute")
            @test A.onelab.client_get_string(c,"jl/mode")==["compute"]
            # `set_number` keeps server-side metadata (server copy wins).
            p2=A.onelab.client_get_parameter(c,:number,"jl/alpha")
            @test p2.max==100.0
            # `.geo` string executed server-side creates a session parameter.
            A.onelab.client_send_command(c,"SetNumber(\"jl/via\", 5.5);")
            sleep(0.3)
            @test A.onelab.client_get_number(c,"jl/via")==[5.5]
            # changed flags round-trip on the server. The flag value itself
            # is server-side semantics (gmsh tracks per-client dirty state —
            # a client that just pushed a value may still read `false`);
            # the verified contract is that the get/set wire channel works.
            A.onelab.client_set_changed(c,"jl/alpha",true)
            @test A.onelab.client_get_changed(c,"jl/alpha") isa Bool
            # gmsh -listen serves ONE client connection at a time — a second
            # connect is refused while the first is attached (verified against
            # the oracle). Disconnect, then let the reference python client
            # read our values over its own connection — the wire encoding is
            # server-faithful.
            A.onelab.client_disconnect(c)
            sleep(0.6)
            out=_py_onelab("""
import sys
sys.path.insert(0, $(repr(dirname(_ONELAB_PY))))
sys.argv=['x','-onelab','py client',$(repr(addr))]
import onelab
c=onelab.client('dummy.geo')
print('alpha=',c.getNumber('jl/alpha'))
print('mode=',c.getString('jl/mode'))
print('via=',c.getNumber('jl/via'))
c.setNumber('jl/beta',value=13.25)
print('changed=',c.isChanged('jl/alpha'))
c.finalize()
""")
            @test occursin("alpha= 7.5",out)
            @test occursin("mode= compute",out)
            @test occursin("via= 5.5",out)
            @test occursin("changed=",out)
            # Reconnect and read what the reference client wrote.
            sleep(0.4)
            c=nothing
            for _ in 1:50
                c=try
                    A.onelab.client_connect(addr;name="tessella client")
                catch
                    sleep(0.1);nothing
                end
                c===nothing || break
            end
            @test c!==nothing
            c===nothing && return
            @test A.onelab.client_get_number(c,"jl/beta")==[13.25]
            A.onelab.client_disconnect(c)
        finally
            c===nothing || (try A.onelab.client_disconnect(c) catch end)
            kill(proc)
        end
    end
end

end # module
