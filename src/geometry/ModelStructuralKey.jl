# Value keys for memo tables whose keys hold closures.
#
# A B-rep shell's fitted pcurves carry closures (`lvl2d`) whose captures include
# `Core.Box`es and dictionaries; `isequal` compares those by identity, so a
# shell and its copy were never equal and every query of a Boolean piece with
# a fitted pcurve recomputed the sampling (0.3-0.4 s per Volume on a coaxial
# bend, once per `In BoundingBox` selection and once per generate). The key
# compares and hashes the shell by value, descending into closure captures
# and boxes; a cycle through a mutable object reads as equal on re-entry.
struct _StructuralKey
    value::Any
    hash::UInt
end
_StructuralKey(value)=_StructuralKey(value,
    _structural_hash(value,UInt(0x5d1e_b0d5),IdDict{Any,Nothing}()))
Base.hash(key::_StructuralKey,h::UInt)=hash(key.hash,h)
Base.isequal(a::_StructuralKey,b::_StructuralKey)=a.hash==b.hash &&
    _structural_isequal(a.value,b.value,IdDict{Any,Any}())

@inline _structural_leaf(x)=isbits(x) || x isa Symbol || x isa String

function _structural_hash(x,h::UInt,stack::IdDict{Any,Nothing})
    _structural_leaf(x) && return hash(x,h)
    T=typeof(x)
    h=hash(T,h)
    mutable=ismutable(x)
    if mutable
        haskey(stack,x) && return hash(:cycle,h)
        stack[x]=nothing
    end
    if x isa Array
        h=hash(size(x),h)
        if isbitstype(eltype(x))
            h=hash(x,h)
        else
            @inbounds for i in eachindex(x)
                h=isassigned(x,i) ? _structural_hash(x[i],h,stack) : hash(:undef,h)
            end
        end
    elseif x isa AbstractDict
        # Order-free: equal dictionaries may differ in slot layout.
        acc=UInt(0)
        for (k,v) in x
            acc+=_structural_hash(v,_structural_hash(k,UInt(0),stack),stack)
        end
        h=hash(acc,hash(length(x),h))
    elseif x isa Core.Box
        h=isdefined(x,:contents) ? _structural_hash(x.contents,h,stack) : hash(:undef,h)
    else
        for i in 1:nfields(x)
            h=isdefined(x,i) ? _structural_hash(getfield(x,i),h,stack) : hash(:undef,h)
        end
    end
    mutable && delete!(stack,x)
    return h
end

function _structural_isequal(a,b,stack::IdDict{Any,Any})
    typeof(a)===typeof(b) || return false
    _structural_leaf(a) && return isequal(a,b)
    a===b && return true
    mutable=ismutable(a)
    if mutable
        get(stack,a,nothing)===b && return true
        stack[a]=b
    end
    equal=if a isa Array
        size(a)==size(b) && (isbitstype(eltype(a)) ? isequal(a,b) :
            all(i->isassigned(a,i)==isassigned(b,i) &&
                (!isassigned(a,i) || _structural_isequal(a[i],b[i],stack)),
                eachindex(a)))
    elseif a isa AbstractDict
        # Keys are looked up with `isequal`: shell dictionaries are keyed by
        # entity tags.
        length(a)==length(b) && all(a) do (k,v)
            haskey(b,k) && _structural_isequal(v,b[k],stack)
        end
    elseif a isa Core.Box
        isdefined(a,:contents)==isdefined(b,:contents) &&
            (!isdefined(a,:contents) ||
             _structural_isequal(a.contents,b.contents,stack))
    else
        all(i->isdefined(a,i)==isdefined(b,i) &&
            (!isdefined(a,i) ||
             _structural_isequal(getfield(a,i),getfield(b,i),stack)),
            1:nfields(a))
    end
    mutable && delete!(stack,a)
    return equal
end
