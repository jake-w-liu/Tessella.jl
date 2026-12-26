# MSH 1, 3 and 4.0. A file of these formats is rewritten as MSH 2.2 or 4.1 text and
# read by the parser of that format. Writing goes the other way: the text of a 2.2 or
# 4.1 file is rewritten. MSH 3 also has a binary form, and so has its reader.

_msh_old_error(what)=throw(ArgumentError("read_mixed_msh: malformed $what"))

# The version of a file of an old format, from its first section; `nothing` for a
# format that the parsers read as it is. The place in the stream does not change.
function _msh_old_version(io)
    mark=position(io)
    try
        head=""
        while isempty(head) && !eof(io)
            head=strip(readline(io))
        end
        startswith(head,"\$NO") && !startswith(head,"\$Nodes") && return 1.0
        head=="\$MeshFormat" || return nothing
        fields=split(readline(io))
        version=length(fields)==3 ? tryparse(Float64,fields[1]) : nothing
        version===nothing && return nothing
        return 3.0<=version<4.0 ? 3.0 : version==4.0 && fields[2]=="0" ? 4.0 : nothing
    finally
        seek(io,mark)
    end
end

function _msh_old_text(io,version)
    try
        return version==1.0 ? _msh1_to_22(io) : version==3.0 ? _msh3_to_41(io) : _msh40_to_41(io)
    catch err
        (err isa InterruptException || err isa ArgumentError) && rethrow()
        _msh_old_error("MSH $(version==4.0 ? "4.0" : Int(version)) file")
    end
end

function _msh1_to_22(io)
    out=IOBuffer()
    println(out,"\$MeshFormat\n2.2 0 8\n\$EndMeshFormat")
    names=Dict("\$NOD"=>"\$Nodes","\$NOE"=>"\$Nodes","\$ENDNOD"=>"\$EndNodes","\$ENDNOE"=>"\$EndNodes",
        "\$ELM"=>"\$Elements","\$ENDELM"=>"\$EndElements")
    while !eof(io)
        line=strip(readline(io))
        println(out,get(names,line,line))
        line=="\$ELM" || continue
        count=parse(Int,readline(io));println(out,count)
        for _ in 1:count
            # number, type, group, entity, number of nodes, nodes
            fields=split(readline(io))
            length(fields)==5+parse(Int,fields[5]) || _msh_old_error("MSH 1 element")
            println(out,fields[1]," ",fields[2]," 2 ",join(@view(fields[[3;4;6:end]]),' '))
        end
    end
    return take!(out)
end

# An entity of an old file: its number, boundary and groups.
const _MshOldEntity=@NamedTuple{tag::Int,bounds::Vector{Int},groups::Vector{Int}}

function _msh3_to_41(io)
    out=IOBuffer();later=IOBuffer()
    entities=[_MshOldEntity[] for _ in 0:3]
    tags=Int[];points=NTuple{3,Float64}[];owners=NTuple{2,Int}[];parameters=Vector{Float64}[]
    cells=Dict{NTuple{3,Int},Vector{Vector{Int}}}()      # (dimension, entity, type) => number and nodes
    binary=swap=false
    readline(io);header=split(readline(io));binary=header[2]=="1"
    if binary
        swap=read(io,Int32)!=1;readline(io)
    end
    println(out,"\$MeshFormat\n4.1 0 8")
    text=_MshTokenReader(io)
    int()=binary ? (value=read(io,Int32);Int(swap ? bswap(value) : value)) :
        _msh_int(_msh_token!(text,"MSH 3 file"),"MSH 3 file")
    float()=binary ? (value=read(io,Float64);swap ? bswap(value) : value) :
        _msh_float(_msh_token!(text,"MSH 3 file"),"MSH 3 file")
    list(count)=Int[int() for _ in 1:count]
    finish()=(line="";while !startswith(line,"\$End") && !eof(io);line=readline(io);end)
    parted=false
    while !eof(io)
        head=strip(readline(io))
        if head=="\$Entities"
            text=_MshTokenReader(io);ascii=binary;binary=false      # always text
            counts=list(4)
            for dim in 0:3, _ in 1:counts[dim+1]
                tag=int();bounds=dim==0 ? Int[] : list(int())
                push!(entities[dim+1],(;tag,bounds,groups=list(int())))
            end
            binary=ascii;finish()
        elseif head=="\$Nodes"
            count=parse(Int,readline(io));text=_MshTokenReader(io)
            for _ in 1:count
                push!(tags,int());push!(points,(float(),float(),float()))
                entity=int();dim=entity==0 ? -1 : int()
                push!(owners,(dim,entity))
                push!(parameters,dim<1 ? Float64[] : Float64[float() for _ in 1:dim])
            end
            finish()
        elseif head=="\$Elements"
            count=parse(Int,readline(io));text=_MshTokenReader(io)
            for _ in 1:count
                number,type,entity=int(),int(),int();data=list(int())
                width=msh_num_nodes(type)
                length(data)>=width || _msh_old_error("MSH 3 element")
                parted|=length(data)>width
                push!(get!(()->Vector{Int}[],cells,(msh_dimension(type),entity,type)),
                    pushfirst!(data[1:width],number))
            end
            finish()
        elseif head=="\$Periodic"
            println(later,head);_msh40_periodic(later,()->strip(readline(io)))
        elseif !isempty(head)
            sink=head in ("\$EndMeshFormat","\$PhysicalNames") ? out : later
            println(sink,head)
            startswith(head,"\$End") && continue
            binary && head!="\$PhysicalNames" && throw(ArgumentError(
                "read_mixed_msh: binary section $head of an MSH 3 file is not supported"))
            while !startswith(head,"\$End")
                head=readline(io);println(sink,head)
            end
        end
    end
    parted && @warn "The parts of the elements of an MSH 3 file are not read"
    return _msh41_text(out,later,entities,tags,points,owners,parameters,cells)
end

function _msh41_text(out,later,entities,tags,points,owners,parameters,cells)
    row=Dict(tag=>k for (k,tag) in enumerate(tags))
    keys_=sort!(collect(keys(cells)))
    boxes=Dict{NTuple{2,Int},NTuple{6,Float64}}()
    known=[Set(entity.tag for entity in list) for list in entities]
    for (dim,entity,type) in keys_
        entity in known[dim+1] || (push!(known[dim+1],entity);push!(entities[dim+1],(;tag=entity,bounds=Int[],groups=Int[])))
        for cell in cells[(dim,entity,type)], tag in @view cell[2:end]
            k=get(row,tag,0);k==0 && _msh_old_error("MSH file: element with unknown node $tag")
            p=points[k];box=get(boxes,(dim,entity),(p...,p...))
            boxes[(dim,entity)]=(min.(box[1:3],p)...,max.(box[4:6],p)...)
            # a node without entity goes to the first one of the lowest dimension
            (owners[k][1]<0 || isempty(parameters[k]) && (dim,entity)<owners[k] && owners[k][2]>0 &&
                owners[k][1]>dim) && (owners[k]=(dim,entity))
        end
    end
    println(out,"\$Entities\n",join(length.(entities),' '))
    for dim in 0:3, (;tag,bounds,groups) in sort!(entities[dim+1];by=entity->entity.tag)
        box=get(boxes,(dim,tag),ntuple(Returns(0.0),6))
        # the end of a curve has a minus in MSH 4
        dim==1 && length(bounds)==2 && (bounds=[bounds[1],-bounds[2]])
        print(out,tag," ",join(dim==0 ? box[1:3] : box,' ')," ",length(groups),(" $group" for group in groups)...)
        dim==0 || print(out," ",length(bounds),(" $bound" for bound in bounds)...)
        println(out)
    end
    println(out,"\$EndEntities")
    kept=sort!([k for k in eachindex(tags) if owners[k][1]>=0];by=k->(owners[k],isempty(parameters[k])),alg=MergeSort)
    body=IOBuffer();blocks=0;first=1
    while first<=length(kept)
        alike(k)=owners[k]==owners[kept[first]] && isempty(parameters[k])==isempty(parameters[kept[first]])
        last=something(findnext(k->!alike(k),kept,first),length(kept)+1)-1
        println(body,join(owners[kept[first]],' ')," ",isempty(parameters[kept[first]]) ? 0 : 1," ",last-first+1)
        foreach(k->println(body,tags[k]),@view kept[first:last])
        for k in @view kept[first:last]
            println(body,join(points[k],' '),(" $value" for value in parameters[k])...)
        end
        blocks+=1;first=last+1
    end
    range(values)=isempty(values) ? "0 0" : join(extrema(values),' ')
    println(out,"\$Nodes\n",blocks," ",length(kept)," ",range(tags[kept]));write(out,take!(body))
    numbers=[cell[1] for key in keys_ for cell in cells[key]]
    println(out,"\$EndNodes\n\$Elements\n",length(keys_)," ",length(numbers)," ",range(numbers))
    for key in keys_
        println(out,join(key,' ')," ",length(cells[key]))
        foreach(cell->println(out,join(cell,' ')),cells[key])
    end
    println(out,"\$EndElements");write(out,take!(later))
    return take!(out)
end

# Periodic relations of MSH 2 to 4.0 in the form of MSH 4.1.
function _msh40_periodic(out,line)
    links=parse(Int,line());println(out,links)
    for _ in 1:links
        println(out,line())
        next=line()
        if startswith(next,"Affine")
            values=split(next)[2:end]
            println(out,length(values)," ",join(values,' '));next=line()
        else
            println(out,0)
        end
        println(out,next)
        foreach(_->println(out,line()),1:parse(Int,next))
    end
    return nothing
end

function _msh40_to_41(io)
    out=IOBuffer();line()=eof(io) ? throw(ArgumentError("read_mixed_msh: truncated MSH 4.0 file")) : strip(readline(io))
    while !eof(io)
        head=line()
        if head=="\$MeshFormat"
            line();println(out,head,"\n4.1 0 8")
        elseif head in ("\$Entities","\$PartitionedEntities")
            println(out,head)
            if head=="\$PartitionedEntities"
                println(out,line());ghosts=parse(Int,line());println(out,ghosts)
                foreach(_->println(out,line()),1:ghosts)
            end
            counts=parse.(Int,split(line()));length(counts)==4 || _msh_old_error("MSH 4.0 Entities header")
            println(out,join(counts,' '))
            for dim in 0:3, _ in 1:counts[dim+1]
                fields=split(line())
                # The box of a Point has six numbers here, too: the last three repeat it.
                last=head=="\$Entities" ? 7 : 10+parse(Int,fields[4])
                dim==0 && length(fields)>=last && deleteat!(fields,last-2:last)
                println(out,join(fields,' '))
            end
        elseif head in ("\$Nodes","\$Elements")
            counts=parse.(Int,split(line()));length(counts)==2 || _msh_old_error("MSH 4.0 header of $(head[2:end])")
            body=IOBuffer();low=typemax(UInt64);high=UInt64(0)
            for _ in 1:counts[1]
                block=split(line());length(block)==4 || _msh_old_error("MSH 4.0 block header of $(head[2:end])")
                println(body,block[2]," ",block[1]," ",block[3]," ",block[4])
                number=parse(Int,block[4]);number>=0 || _msh_old_error("MSH 4.0 block header of $(head[2:end])")
                places=String[]
                for _ in 1:number
                    record=line();tag,rest=split(record,' ';limit=2)
                    label=parse(UInt64,tag);low=min(low,label);high=max(high,label)
                    head=="\$Nodes" ? (println(body,tag);push!(places,rest)) : println(body,record)
                end
                foreach(place->println(body,place),places)
            end
            println(out,head,"\n",counts[1]," ",counts[2]," ",counts[2]==0 ? 0 : low," ",high)
            write(out,take!(body))
        elseif head=="\$Periodic"
            println(out,head);_msh40_periodic(out,line)
        else
            println(out,head)
        end
    end
    return take!(out)
end

# ── writing ──────────────────────────────────────────────────────────────────

# Rewrite the MSH 2.2 file `source` as MSH 1, or the MSH 4.1 file as MSH 4.0 or 3.
function _write_old_msh(io,source,version::Float64,binary::Bool)
    open(source) do text
        version==1.0 ? _msh22_to_1(io,text) : version==4.0 ? _msh41_to_40(io,text) :
            _msh41_to_3(io,text,binary)
    end
    return nothing
end

function _msh22_to_1(io,text)
    skipped=("\$MeshFormat","\$PhysicalNames","\$Entities")
    while !eof(text)
        line=readline(text)
        if line in skipped
            while !startswith(line,"\$End");line=readline(text);end
        elseif line=="\$Elements"
            count=parse(Int,readline(text));println(io,"\$ELM\n",count)
            for _ in 1:count
                fields=split(readline(text));ntags=parse(Int,fields[3]);nodes=@view fields[4+ntags:end]
                println(io,join((fields[1],fields[2],fields[4],fields[5],length(nodes),nodes...),' '))
            end
        else
            println(io,get(("\$Nodes"=>"\$NOD","\$EndNodes"=>"\$ENDNOD","\$EndElements"=>"\$ENDELM") |> Dict,line,line))
        end
    end
    return nothing
end

function _msh40_from_periodic(io,line)
    links=parse(Int,line());println(io,links)
    for _ in 1:links
        println(io,line());affine=split(line())
        affine[1]=="0" || println(io,"Affine ",join(@view(affine[2:end]),' '))
        pairs=line();println(io,pairs)
        foreach(_->println(io,line()),1:parse(Int,pairs))
    end
    return nothing
end

function _msh41_to_40(io,text)
    line()=readline(text)
    while !eof(text)
        head=line()
        if head=="\$MeshFormat"
            line();println(io,head,"\n4 0 8")
        elseif head in ("\$Entities","\$PartitionedEntities")
            println(io,head)
            if head=="\$PartitionedEntities"
                println(io,line());ghosts=line();println(io,ghosts)
                foreach(_->println(io,line()),1:parse(Int,ghosts))
            end
            counts=parse.(Int,split(line()));println(io,join(counts,' '))
            for dim in 0:3, _ in 1:counts[dim+1]
                fields=split(line());last=head=="\$Entities" ? 4 : 7+parse(Int,fields[4])
                dim==0 && (fields=[fields[1:last];fields[last-2:last];fields[last+1:end]])
                println(io,join(fields,' '))
            end
        elseif head in ("\$Nodes","\$Elements")
            blocks,count=split(line());println(io,head,"\n",blocks," ",count)
            for _ in 1:parse(Int,blocks)
                dim,entity,kind,number=split(line());println(io,entity," ",dim," ",kind," ",number)
                n=parse(Int,number)
                tags=head=="\$Nodes" ? [line() for _ in 1:n] : nothing
                for k in 1:n
                    println(io,tags===nothing ? "" : tags[k]*" ",line())
                end
            end
        elseif head=="\$Periodic"
            println(io,head);_msh40_from_periodic(io,line)
        else
            println(io,head)
        end
    end
    return nothing
end

function _msh41_to_3(io,text,binary::Bool)
    line()=readline(text);numbers()=parse.(Int,split(line()))
    put(values...)=binary ? foreach(value->write(io,value isa Integer ? Int32(value) : value),values) :
        println(io,join(values,' '))
    entities=[String[] for _ in 0:3];partition=Dict{NTuple{2,Int},Int}()
    list(values)=join((length(values),values...),' ')*" "
    function entity!(dim,fields,box)
        groups=parse(Int,fields[box+1]);bounds=box+groups+2
        owned=dim==0 ? String[] : replace.(fields[bounds+1:end],(dim==1 ? "-" : " ")=>"")
        push!(entities[dim+1],fields[1]*" "*(dim==0 ? "" : list(owned))*list(fields[box+2:box+1+groups]))
    end
    while !eof(text)
        head=line()
        if head=="\$MeshFormat"
            line();println(io,head,"\n3 ",Int(binary)," 8")
            binary && (write(io,Int32(1));println(io))
        elseif head in ("\$Entities","\$PartitionedEntities")
            if head=="\$PartitionedEntities"
                line();foreach(_->line(),1:parse(Int,line()))
            end
            counts=numbers()
            for dim in 0:3, _ in 1:counts[dim+1]
                fields=split(line());parts=head=="\$Entities" ? 0 : parse(Int,fields[4])
                parts==1 && (partition[(dim,parse(Int,fields[1]))]=parse(Int,fields[5]))
                entity!(dim,fields,(head=="\$Entities" ? 1 : 4+parts)+(dim==0 ? 3 : 6))
            end
            line()
        elseif head=="\$Nodes"
            println(io,"\$Entities\n",join(length.(entities),' '))
            foreach(row->println(io,row),Iterators.flatten(entities));println(io,"\$EndEntities")
            blocks,count=numbers();println(io,head,"\n",count)
            for _ in 1:blocks
                dim,entity,parametric,n=numbers();tags=[parse(Int,line()) for _ in 1:n]
                for k in 1:n
                    values=parse.(Float64,split(line()));place=values[1:3]
                    parametric==0 ? put(tags[k],place...,0) : put(tags[k],place...,entity,dim,values[4:end]...)
                end
            end
            binary && println(io)
        elseif head=="\$Elements"
            blocks,count=numbers();println(io,head,"\n",count)
            records=Tuple{Int,Int,Vector{Int},Int}[]
            rank=Dict(:tet=>1,:hex=>2,:pri=>3,:pyr=>4,:trih=>5,:tri=>6,:qua=>7,:lin=>8,:pnt=>9)
            for _ in 1:blocks
                dim,entity,type,n=numbers();part=get(partition,(dim,entity),0)
                for _ in 1:n
                    push!(records,(type,entity,numbers(),part))
                end
            end
            for (type,entity,record,part) in sort!(records;by=r->get(rank,msh_family(r[1]),10),alg=MergeSort)
                nodes=@view record[2:end];data=part==0 ? nodes : [nodes;1;part]
                put(record[1],type,entity,length(data),data...)
            end
            binary && println(io)
        elseif head=="\$Periodic"
            println(io,head);_msh40_from_periodic(io,line)
        else
            println(io,head)
        end
    end
    return nothing
end

# The format that Gmsh writes for a value of `Mesh.MshFileVersion`.
function _msh_format(version::Float64,binary::Bool)
    version<3.0 && return version>1.0 || binary ? 2.2 : 1.0
    version<4.0 && return 3.0
    version<4.1 && return binary ? throw(ArgumentError(
        "write_mixed_msh: MSH 4.0 has only an ASCII form")) : 4.0
    version<5.0 && return 4.1
    throw(ArgumentError("write_mixed_msh: unknown MSH file version $version"))
end

# Write a file of an old format, or one for each part: `write_newer(version, path)`
# writes MSH 2.2 or 4.1, which is rewritten.
function _through_newer_msh(write_newer,path,format::Float64,binary::Bool)
    mktempdir() do dir
        write_newer(format==1.0 ? 2.2 : 4.1,joinpath(dir,basename(path)))
        for file in readdir(dir)
            _publish_mixed_msh(io->_write_old_msh(io,joinpath(dir,file),format,binary),
                joinpath(dirname(abspath(path)),file))
        end
    end
    return path
end
