"""
    GmshLibm

Transcendental functions resolved against the platform C math library — the
same `libm` OpenCASCADE and Gmsh binaries link against. Julia's `sin`, `cos`,
`atan`, `asin`, `acos`, `tan`, `atan2`, `exp`, `log`, `pow`, `sinh`, `cosh`,
`tanh` use openlibm-derived kernels that can differ from the system library by
one ulp on a substantial fraction of inputs (measured on this platform:
`atan2` ~34%, `tan` ~40%, `acos` ~18%, `sin`/`cos` ~4%). Every Gmsh- or
OCCT-emulating formula calls these shims so results stay bit-identical to a
`libgmsh` build on the same platform.

IEEE-exact operations (`sqrt`, `abs`, `fma`, `floor`, `ceil`, `trunc`, `rem`,
integer casts) are implementation-independent and are not shimmed. When no
system math library can be loaded the wrappers fall back to Julia's
implementations — still correctly rounded-grade math, only not guaranteed
bit-identical to a co-platform Gmsh binary.
"""
module GmshLibm

using Libdl

export _gm_sin, _gm_cos, _gm_tan, _gm_asin, _gm_acos, _gm_atan, _gm_atan2,
       _gm_sinh, _gm_cosh, _gm_tanh, _gm_exp, _gm_log, _gm_log10, _gm_pow,
       _gm_sincos,
       _gm87_sin, _gm87_cos, _gm87_exp, _gm87_log, _gm87_pow, _gm87_atan2,
       _gm87_sincos, _gm87_acos

function _gm_mathlib_handle()
    candidates = Sys.isapple()    ? ("libSystem.B.dylib", "libm.dylib") :
                 Sys.iswindows() ? ("msvcrt.dll", "ucrtbase.dll") :
                 ("libm.so.6", "libm.so", "libc.so.6", "libSystem.B.dylib")
    for name in candidates
        handle = Libdl.dlopen(name; throw_error=false)
        handle === nothing || return handle
    end
    return nothing
end

const _GM_LIBM_FUNS = (:sin, :cos, :tan, :asin, :acos, :atan, :atan2,
                       :sinh, :cosh, :tanh, :exp, :log, :log10, :pow)

# Entry-point addresses are process state, not constants: a precompile image
# that serialized them would call whatever occupied the recorded address after
# the next boot's ASLR shuffle (dlopen bases are per-boot on Windows). They
# live in `Ref` cells repopulated by `__init__` on every module load; the
# top-level population covers the precompiling process itself.
const _GM_LIBM = NamedTuple{_GM_LIBM_FUNS}(
    ntuple(_ -> Ref{Ptr{Cvoid}}(Ptr{Cvoid}(0)), length(_GM_LIBM_FUNS)))

# `sin`+`cos` of one operand fused by the C++ toolchain: clang emits
# `__sincos_stret` (macOS) and gcc emits `sincos` (glibc) when a translation
# unit calls both on the same argument. The fused sin can differ one ulp from
# standalone `sin`, so paired evaluations need the combined entry point.
const _GM_SINCOS_STRET = Ref{Ptr{Cvoid}}(Ptr{Cvoid}(0))
const _GM_SINCOS = Ref{Ptr{Cvoid}}(Ptr{Cvoid}(0))
const _GM_SINCOS_COMPILED = Ref(false)

function _gm_resolve_libm!()
    handle = _gm_mathlib_handle()
    for name in _GM_LIBM_FUNS
        _GM_LIBM[name][] = handle === nothing ? Ptr{Cvoid}(0) :
            something(Libdl.dlsym(handle, String(name);
                                throw_error=false), Ptr{Cvoid}(0))
    end
    _GM_SINCOS_STRET[] = (!Sys.isapple() || handle === nothing) ?
        Ptr{Cvoid}(0) :
        something(Libdl.dlsym(handle, "__sincos_stret"; throw_error=false),
                  Ptr{Cvoid}(0))
    _GM_SINCOS[] = (Sys.isapple() || Sys.iswindows() || handle === nothing) ?
        Ptr{Cvoid}(0) :
        something(Libdl.dlsym(handle, "sincos"; throw_error=false),
                  Ptr{Cvoid}(0))
    # A package image can be loaded by a process using --compile=min.
    _GM_SINCOS_COMPILED[] = Base.JLOptions().compile_enabled in (1, 2)
    return nothing
end

_gm_resolve_libm!()
__init__() = (_gm_resolve_libm!(); _x87_init_consts!())

# ---------------------------------------------------------------------------
# Windows: the shipped `gmsh.exe` is pure MinGW — its only CRT import is
# `msvcrt.dll`. The import table shows `acos, asin, atan, cosh, log10, sinh,
# tan, tanh` resolved from `msvcrt.dll`, while `sin, cos, exp, log, pow, atan2`
# are statically linked: mingwex's x87-FPU implementations. Those compute in
# 80-bit extended registers — a 64-bit significand — and trigonometric
# argument reduction uses the FPU's 66-bit π constant (0x3.243F6A8885A308D3),
# not msvcrt's algorithms. `pow` uses binary squaring for signed Int32
# integer exponents and the extended-register `y·log2(x)` chain otherwise.
#
# Native Windows x86_64 shims use balanced x87 instruction chains; other
# Windows architectures retain MPFR emulation. Transcendental
# instructions retain extended values while arithmetic observes the caller's
# control word. Hosted Gmsh DLLs inherit that word; the standalone executable
# starts with 64-bit arithmetic precision. A task-local CLI context selects
# that precision only during the non-yielding native scalar kernels, so file I/O
# and task scheduling cannot leak hardware state into another Julia task.
# ---------------------------------------------------------------------------

const _X87_LIM = 9.223372036854776e18    # 2^63 — FPU trig reduction range limit
const _X87_PI_HI = 3.141592653589793     # Float64(π_hw), top 53 bits
const _X87_PI_LO = 1.2246063538223773e-16 # π_hw − _X87_PI_HI (bits 54–66)

const _X87_PI_HW = Ref{BigFloat}()       # exact 66-bit hardware π
const _X87_LN2 = Ref{BigFloat}()         # FLDLN2 constant: round64(ln 2)
const _X87_L2E = Ref{BigFloat}()         # FLDL2E constant: round64(log₂ e)
const _X87_2PI_MANT = Ref{BigInt}()      # `fldpi`+`fadd` modulus, odd mantissa
const _X87_2PI_EXPO = Ref{Int}()         # ... times 2^this

# v = m·2^e with m an odd BigInt — exact decomposition of a dyadic value.
function _big_mant_exp(v::BigFloat)
    v == 0 && return (BigInt(0), 0)
    p = precision(v)
    e = exponent(v)                      # v ∈ [2^(e-1), 2^e)
    m = BigInt(ldexp(v, p - e))
    sh = trailing_zeros(m)
    return (m >> sh, e - p + sh)
end
function _f64_mant_exp(v::Float64)       # |v| = m·2^e, m odd BigInt
    f, e = frexp(v)                      # v = f·2^e, f ∈ [0.5,1)
    m = BigInt(ldexp(abs(f), 53))
    sh = trailing_zeros(m)
    return (m >> sh, e - 53 + sh)
end

function _x87_init_consts!()
    _X87_PI_HW[] = BigFloat(_X87_PI_HI; precision=256) +
                   BigFloat(_X87_PI_LO; precision=256)
    ln2 = log(BigFloat(2; precision=256))
    _X87_LN2[] = BigFloat(ln2; precision=64)
    _X87_L2E[] = BigFloat(BigFloat(1; precision=256) / ln2; precision=64)
    # `fldpi` loads π rounded to the 64-bit extended significand and the
    # fallback's `fadd %st(0)` doubles it exactly → M = 2·round64(π_hw).
    _X87_2PI_MANT[], _X87_2PI_EXPO[] =
        _big_mant_exp(2 * BigFloat(_X87_PI_HW[]; precision=64))
    return nothing
end

_x87_init_consts!()

@inline _x87b(x::Union{Float64,BigFloat}) = BigFloat(x; precision=256)
@inline _x87e(x::BigFloat) = BigFloat(x; precision=64)  # round to extended

# IEEE remainder `x − q·M` with q = round-to-nearest-even(x/M), computed
# exactly in BigInt arithmetic (x and M are both dyadic rationals) and
# rounded once to the 64-bit extended significand — the `fprem1` loop in
# mingw's `sinl_internal.S`/`cosl_internal.S` fallback for |x| ≥ 2^63.
function _x87_fprem1_2pi(x::Float64)
    mx, ex = _f64_mant_exp(x)
    mm, em = _X87_2PI_MANT[], _X87_2PI_EXPO[]
    if ex >= em
        num = mx << (ex - em); den = mm
    else
        num = mx; den = mm << (em - ex)
    end
    q0, rem = divrem(abs(num), den)
    c = cmp(2 * rem, den)
    q = (c > 0 || (c == 0 && isodd(q0))) ? q0 + 1 : q0
    rint = num - q * den                 # residue = rint · 2^min(ex,em)
    rexp = min(ex, em)
    prec = max(128, ndigits(abs(rint), base=2) + 66)
    r = ldexp(BigFloat(rint; precision=prec), rexp)
    return signbit(x) ? -_x87e(r) : _x87e(r)
end

# `fsin`/`fcos` on a 64-bit-extended argument: reduce mod the 66-bit π_hw,
# kernel-evaluate the residue at extended precision, apply the parity flip.
function _x87_trig(r::BigFloat)
    k = round(BigInt, _x87e(r / _X87_PI_HW[]))
    rr = _x87e(r - k * _X87_PI_HW[])
    rb = BigFloat(rr; precision=256)
    s = Float64(_x87e(sin(rb)))
    c = Float64(_x87e(cos(rb)))
    return isodd(k) ? (-s, -c) : (s, c)
end

# The `fsincos` instruction evaluated in software, for runs that cannot
# execute it (`llvmcall` needs the compiler, so `--compile=min` cannot). Above
# π/4 the FPU reduces by quadrants of its 66-bit π, so the zero of the cosine
# sits at π_hw/2 and not at π/2: `fcos` of the Float64 nearest π/2 is
# 6.1230317691118863e-17, where the exact cosine is 6.123233995736766e-17.
# Reducing by whole multiples of π_hw (`_x87_trig`) does not reproduce that.
#
# This evaluation is correctly rounded; the instruction is not. Against the
# instruction on one Intel x86_64 machine it agrees on every one of 32481
# arguments within 200 ulps of a multiple of π/2 and on 499986 of 500000
# others; in the 14 exceptions the exact value lies within 0.44 to 0.54 of an
# extended-precision ulp of a Float64 rounding tie, which is inside the
# instruction's own error, so no rounding rule reproduces them (directed
# rounding of the extended result disagrees about 250 times instead).
function _x87_fsincos_emulated(x::Float64)
    isfinite(x) && abs(x) < _X87_LIM || return (sin(x), cos(x))
    xb = BigFloat(x; precision=256)
    if abs(x) <= _X87_PI_HI/4
        return (Float64(_x87e(sin(xb))), Float64(_x87e(cos(xb))))
    end
    half = _X87_PI_HW[]/2
    quadrant = round(BigInt, xb/half)
    residue = xb - quadrant*half
    s = Float64(_x87e(sin(residue)))
    c = Float64(_x87e(cos(residue)))
    turn = mod(quadrant, 4)
    return turn == 0 ? (s, c) : turn == 1 ? (c, -s) : turn == 2 ? (-s, -c) : (-c, s)
end

function _win_sincos(x::Float64)
    if _win_x87_llvm()
        try
            return _win_x87_cli_call(_win_x87_sincos,x)
        catch err
            err isa InterruptException && rethrow()
            _win_x87_native_broken!()
        end
    end
    ax = abs(x)
    if ax < _X87_LIM
        ax <= _X87_PI_HI/2 && return (Float64(_x87e(sin(_x87b(x)))),
                                      Float64(_x87e(cos(_x87b(x)))))
        return _x87_trig(_x87b(x))
    end
    isnan(x) && return (x, x)
    isinf(x) && return ((x - x) / (x - x), (x - x) / (x - x))
    # |x| ≥ 2^63: the FPU range check fails and the assembly fallback
    # reduces by `fprem1` modulo `2·fldpi` before `fsin`/`fcos`.
    return _x87_trig(_x87_fprem1_2pi(x))
end

function _win_exp(x::Float64)
    (isnan(x) || x == Inf) && return x
    x == -Inf && return 0.0
    if _win_x87_llvm()
        try
            return _win_x87_cli_call(_win_x87_exp,x)
        catch err
            err isa InterruptException && rethrow()
            _win_x87_native_broken!()
        end
    end
    v = _x87e(_x87b(x) * _X87_L2E[])
    vf = Float64(v)
    abs(vf) >= _X87_LIM && return vf > 0 ? Inf : 0.0
    k = round(Int64, vf)
    f = _x87e(v - k)
    s = _x87e(exp2(BigFloat(f; precision=256)))
    return Float64(s * exp2(BigFloat(k; precision=256)))
end

function _win_log(x::Float64)
    isnan(x) && return x
    x < 0.0 && return NaN
    x == 0.0 && return -Inf
    x == Inf && return x
    if _win_x87_llvm()
        try
            return _win_x87_cli_call(_win_x87_log,x)
        catch err
            err isa InterruptException && rethrow()
            _win_x87_native_broken!()
        end
    end
    l2 = _x87e(log2(_x87b(x)))
    return Float64(_x87e(l2 * _X87_LN2[]))
end

# `Base.llvmcall` bodies cannot run under the interpreter (`--compile=min`,
# the suite's minimal-JIT gate): every attempted native call would raise
# "'llvmcall' requires the compiler". Probe the FPU control-word read once
# and cache the answer — native entry points then fall through to the
# extended-precision emulation path the non-Windows ports already use.
@static if Sys.iswindows() && Sys.ARCH === :x86_64
    const _WIN_X87_LLVM = Ref{Union{Nothing,Bool}}(nothing)
    function _win_x87_llvm()
        flag=_WIN_X87_LLVM[]
        flag===nothing || return flag
        ok=false
        try
            # The probe must exercise every kernel the flag admits: a
            # pkgimage can hold a native instance of one kernel (the
            # control-word read gets inlined into compiled callers) while a
            # sibling kernel exists only as source — under --compile=min the
            # cached one then runs and the uncached one throws
            # "'llvmcall' requires the compiler" past the flag check.
            _win_x87_cli_call(_win_x87_sincos,0.5)
            _win_x87_cli_call(_win_x87_exp,0.5)
            _win_x87_cli_call(_win_x87_log,1.5)
            _win_x87_atan2(0.5,1.0)
            _win_x87_sqrt(4.0)
            _win_x87_powlog(2.0,0.5)
            _with_win_cli_precision() do
                _win_x87_cli_call(_win_x87_sincos,0.5)
            end
            ok=true
        catch
            ok=false
        end
        _WIN_X87_LLVM[]=ok
        return ok
    end
    # The serialized pkgimage can restore a stale `true` flag or hold native
    # instances for only some kernels; a throwing native call then rescues
    # once per site, pins the flag false, and emulation serves the process.
    _win_x87_native_broken!()=(_WIN_X87_LLVM[]=false;nothing)
else
    _win_x87_llvm()=false
    _win_x87_native_broken!()=nothing
    # The native kernels have methods on 64-bit Windows only. Their callers ask
    # `_win_x87_llvm` first.
    function _win_x87_control_word end
    function _win_x87_set_control_word! end
    function _win_x87_exp end
    function _win_x87_sin end
    function _win_x87_cos end
    function _win_x87_log end
    function _win_x87_sincos end
    function _win_x87_atan2 end
    function _win_x87_sqrt end
    function _win_x87_powlog end
end
const _WIN_CLI_PRECISION_KEY = gensym(:TessellaCLIPrecision)

@static if Sys.iswindows() && Sys.ARCH === :x86_64
    @inline function _win_x87_control_word()
        Base.llvmcall(raw"""
            %word = alloca i16, align 2
            call void asm sideeffect "fnstcw ($0)", "r,~{memory}"(ptr %word)
            %result = load i16, ptr %word, align 2
            ret i16 %result
            """,UInt16,Tuple{})
    end

    @inline function _win_x87_set_control_word!(word::UInt16)
        Base.llvmcall(raw"""
            %slot = alloca i16, align 2
            store i16 %0, ptr %slot, align 2
            call void asm sideeffect "fldcw ($0)", "r,~{memory},~{fpsr}"(ptr %slot)
            ret void
            """,Cvoid,Tuple{UInt16},word)
    end

    # Native exp adapted from MinGW exp.def.h on 2026-10-09. Stack-local
    # buffers replace the original ABI return; all x87 operands are popped.
    # Pinned source: mingw-w64 commit2bcf06abc9ec5f8f73c743896b815a7a7654f9ae.
    # The split constants avoid loss in x*log2(e) in every caller precision mode.
    # /*
    #  This Software is provided under the Zope Public License (ZPL) Version 2.1.
    #
    #  Copyright (c) 2009, 2010 by the mingw-w64 project
    #
    #  See the AUTHORS file for the list of contributors to the mingw-w64 project.
    #
    #  This license has been certified as open source. It has also been designated
    #  as GPL compatible by the Free Software Foundation (FSF).
    #
    #  Redistribution and use in source and binary forms, with or without
    #  modification, are permitted provided that the following conditions are met:
    #
    #    1. Redistributions in source code must retain the accompanying copyright
    #       notice, this list of conditions, and the following disclaimer.
    #    2. Redistributions in binary form must reproduce the accompanying
    #       copyright notice, this list of conditions, and the following disclaimer
    #       in the documentation and/or other materials provided with the
    #       distribution.
    #    3. Names of the copyright holders must not be used to endorse or promote
    #       products derived from this software without prior written permission
    #       from the copyright holders.
    #    4. The right to distribute this software or to use it for any purpose does
    #       not give you the right to use Servicemarks (sm) or Trademarks (tm) of
    #       the copyright holders.  Use of them is covered by separate agreement
    #       with the copyright holders.
    #    5. If any files are modified, you must cause the modified files to carry
    #       prominent notices stating that you changed the files and the date of
    #       any change.
    #
    #  Disclaimer
    #
    #  THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS ``AS IS'' AND ANY EXPRESSED
    #  OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED WARRANTIES
    #  OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO
    #  EVENT SHALL THE COPYRIGHT HOLDERS BE LIABLE FOR ANY DIRECT, INDIRECT,
    #  INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT
    #  LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA,
    #  OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF
    #  LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING
    #  NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE,
    #  EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
    # */
    # The trig range-reduction policy uses public-domain sinl_internal.S and
    # cosl_internal.S from that source. Full supporting notices are retained in
    # LICENSES/NOTICES.md#mingw-w64. Log uses a guarded, stack-local
    # FYL2X/FYL2XP1 chain with FLDLN2, preserving the represented x-1 near unity.
    @inline function _win_x87_exp(x::Float64)
        isnan(x) && return x
        x==0.0 && return 1.
        x>7.09782712893383996843e2 && return Inf
        x< -7.45133219101941108420e2 && return 0.
        Base.llvmcall(raw"""
            %input = alloca double, align 8
            %out = alloca double, align 8
            %c0 = alloca double, align 8
            %c1 = alloca x86_fp80, align 16
            %cw = alloca [2 x i16], align 2
            %newcw = getelementptr [2 x i16], ptr %cw, i64 0, i64 1
            store double %0, ptr %input, align 8
            store double 1.44268798828125, ptr %c0, align 8
            store x86_fp80 0xK3FEDECA5705FC2EEFA20, ptr %c1, align 16
            call void asm sideeffect "fldl ($1); fldl2e; fmul %st(1), %st; fnstcw ($4); movzwl ($4), %eax; orb $$12, %ah; movw %ax, ($5); fldcw ($5); frndint; fld %st(1); frndint; fldcw ($4); fld %st(1); fldl ($2); fld %st(2); fmul %st(1), %st; fsubp %st, %st(2); fld %st(4); fsub %st(3), %st; fmulp %st, %st(1); faddp %st, %st(1); fldt ($3); fmul %st(4), %st; faddp %st, %st(1); f2xm1; fld1; faddp; fstp %st(1); fscale; fstp %st(1); fstp %st(1); fstpl ($0)", "r,r,r,r,r,r,~{rax},~{st},~{st(1)},~{st(2)},~{st(3)},~{st(4)},~{st(5)},~{memory},~{fpsr},~{flags}"(ptr %out,ptr %input,ptr %c0,ptr %c1,ptr %cw,ptr %newcw)
            %value = load double, ptr %out, align 8
            ret double %value
            """,Float64,Tuple{Float64},x)
    end

    @inline function _win_x87_sin(x::Float64)
        !isfinite(x) && return isnan(x) ? x : NaN
        Base.llvmcall(raw"""
            %input = alloca double, align 8
            %out = alloca double, align 8
            store double %0, ptr %input, align 8
            call void asm sideeffect "fldl ($1); fsin; fnstsw %ax; testl $$1024, %eax; jz 1f; fldpi; fadd %st(0); fxch %st(1); 0: fprem1; fnstsw %ax; testl $$1024, %eax; jnz 0b; fstp %st(1); fsin; 1: fstpl ($0)", "r,r,~{rax},~{st},~{st(1)},~{memory},~{fpsr},~{flags}"(ptr %out,ptr %input)
            %value = load double, ptr %out, align 8
            ret double %value
            """,Float64,Tuple{Float64},x)
    end

    @inline function _win_x87_cos(x::Float64)
        !isfinite(x) && return isnan(x) ? x : NaN
        Base.llvmcall(raw"""
            %input = alloca double, align 8
            %out = alloca double, align 8
            store double %0, ptr %input, align 8
            call void asm sideeffect "fldl ($1); fcos; fnstsw %ax; testl $$1024, %eax; jz 1f; fldpi; fadd %st(0); fxch %st(1); 0: fprem1; fnstsw %ax; testl $$1024, %eax; jnz 0b; fstp %st(1); fcos; 1: fstpl ($0)", "r,r,~{rax},~{st},~{st(1)},~{memory},~{fpsr},~{flags}"(ptr %out,ptr %input)
            %value = load double, ptr %out, align 8
            ret double %value
            """,Float64,Tuple{Float64},x)
    end

    @inline function _win_x87_log(x::Float64)
        Base.llvmcall(raw"""
            %input = alloca double, align 8
            %out = alloca double, align 8
            %limit = alloca double, align 8
            store double %0, ptr %input, align 8
            store double 0x3FD28F5C28F5C28F, ptr %limit, align 8
            call void asm sideeffect "fldln2; fldl ($1); fld1; fsubr %st(1), %st(0); fld %st(0); fabs; fldl ($2); fcomip %st(1), %st(0); fstp %st(0); jae 0f; fstp %st(0); fyl2x; jmp 1f; 0: fstp %st(1); fyl2xp1; 1: fstpl ($0)", "r,r,r,~{st},~{st(1)},~{st(2)},~{st(3)},~{st(4)},~{memory},~{dirflag},~{fpsr},~{flags}"(ptr %out,ptr %input,ptr %limit)
            %value = load double, ptr %out, align 8
            ret double %value
            """,Float64,Tuple{Float64},x)
    end

    @inline _win_x87_sincos(x::Float64)=(_win_x87_sin(x),_win_x87_cos(x))

    @inline function _win_x87_atan2(y::Float64,x::Float64)
        Base.llvmcall(raw"""
            %yp = alloca double, align 8
            %xp = alloca double, align 8
            %out = alloca double, align 8
            store double %0, ptr %yp, align 8
            store double %1, ptr %xp, align 8
            call void asm sideeffect "fldl ($1); fldl ($2); fpatan; fstpl ($0)", "r,r,r,~{st},~{st(1)},~{memory},~{fpsr}"(ptr %out, ptr %yp, ptr %xp)
            %answer = load double, ptr %out, align 8
            ret double %answer
            """,Float64,Tuple{Float64,Float64},y,x)
    end

    @inline function _win_x87_sqrt(x::Float64)
        Base.llvmcall(raw"""
            %input = alloca double, align 8
            %out = alloca double, align 8
            store double %0, ptr %input, align 8
            call void asm sideeffect "fldl ($1); fsqrt; fstpl ($0)", "r,r,~{st},~{memory},~{fpsr}"(ptr %out,ptr %input)
            %result = load double, ptr %out, align 8
            ret double %result
            """,Float64,Tuple{Float64},x)
    end

    # Independent native implementation of the log2l/exp2l instruction path.
    # Positive finite x and finite y are admitted by _win_pow. The logarithm
    # chooses FYL2XP1 for |x-1|<=0.29 in the caller's arithmetic precision;
    # otherwise it uses FYL2X. No extended intermediate is stored as Float64.
    # Only exponent truncation changes the control word, which is restored
    # before F2XM1/FSCALE. All x87 stack entries are popped before returning.
    @inline function _win_x87_powlog(x::Float64,y::Float64)
        Base.llvmcall(raw"""
            %xs = alloca double, align 8
            %ys = alloca double, align 8
            %out = alloca double, align 8
            %limit = alloca double, align 8
            %cw = alloca [2 x i16], align 2
            %cwnew = getelementptr [2 x i16], ptr %cw, i64 0, i64 1
            store double %0, ptr %xs, align 8
            store double %1, ptr %ys, align 8
            store double 0x3FD28F5C28F5C28F, ptr %limit, align 8
            call void asm sideeffect "fld1; fldl ($1); fld %st(0); fsub %st(2), %st(0); fld %st(0); fabs; fldl ($5); fcomip %st(1), %st(0); fstp %st(0); jae 0f; fstp %st(0); fyl2x; jmp 1f; 0: fstp %st(1); fyl2xp1; 1: fldl ($2); fmulp; fld %st(0); fnstcw ($3); movzwl ($3), %eax; orb $$12, %ah; movw %ax, ($4); fldcw ($4); frndint; fldcw ($3); fsubr %st(0), %st(1); fxch; f2xm1; fld1; faddp; fscale; fstp %st(1); fstpl ($0)", "r,r,r,r,r,r,~{rax},~{st},~{st(1)},~{st(2)},~{st(3)},~{st(4)},~{memory},~{dirflag},~{fpsr},~{flags}"(ptr %out,ptr %xs,ptr %ys,ptr %cw,ptr %cwnew,ptr %limit)
            %result = load double, ptr %out, align 8
            ret double %result
            """,Float64,Tuple{Float64,Float64},x,y)
    end
end

# How many calls of `_with_win_cli_precision` are under way. Without one, no task has the
# value, and each sine and cosine is spared the search in the task's storage, which took
# a fifth of the time of MeshAdapt on a sphere.
const _WIN_CLI_PRECISION_CALLS=Threads.Atomic{Int}(0)

@inline function _with_win_cli_precision(callback::F) where F
    @static if Sys.iswindows() && Sys.ARCH === :x86_64
        # Base restores the previous task-local value in finally, including
        # nested calls and exceptions. Hardware state is untouched here: the
        # callback may yield or migrate to a different OS thread during I/O.
        Threads.atomic_add!(_WIN_CLI_PRECISION_CALLS,1)
        try
            return task_local_storage(callback,_WIN_CLI_PRECISION_KEY,true)
        finally
            Threads.atomic_sub!(_WIN_CLI_PRECISION_CALLS,1)
        end
    else
        return callback()
    end
end

@inline function _win_cli_precision()
    _WIN_CLI_PRECISION_CALLS[]==0 && return false
    # Reading an absent key must not initialize a task's storage on a hot API
    # path. The task field is nothing until a task-local value has been set.
    storage=current_task().storage
    return storage!==nothing && get(storage,_WIN_CLI_PRECISION_KEY,false)===true
end

# A CLI kernel cannot allocate, yield, perform I/O or call user callbacks.
# The task-local selector may outlive scheduling; hardware is changed only
# around this bounded native call and is restored before returning to Julia.
@inline function _win_x87_cli_call(kernel::F,x::Float64) where F
    if _win_cli_precision()
        saved=_win_x87_control_word()
        _win_x87_set_control_word!((saved&UInt16(0xfcff))|UInt16(0x0300))
        try
            return kernel(x)
        finally
            _win_x87_set_control_word!(saved)
        end
    end
    return kernel(x)
end

function _win_powi_product(base::Float64,exponent::UInt32)
    result=isodd(exponent) ? base : 1.0
    exponent>>=1
    while true
        base*=base
        isodd(exponent) && (result*=base)
        exponent>>=1
        exponent==0 && return result
    end
end

function _win_powi(x::Float64,n::Int32)
    base=abs(x)
    # Widen before negation: typemin(Int32) belongs to the primary fast path.
    exponent=UInt32(n<0 ? -Int64(n) : n)
    result=exponent==0 ? 1.0 : exponent==1 ? base :
           _win_powi_product(base,exponent)
    if n<0
        # MinGW retries an overflowing reciprocal power with 1/base first.
        # This retains representable subnormals with the primary's rounding.
        result=isinf(result) && base>1.0 ?
            _win_powi_product(1.0/base,exponent) : 1.0/result
    end
    return signbit(x) && isodd(n) ? -result : result
end

@inline _win_pow_odd(y::Float64)=isinteger(y) &&
    abs(y)<9007199254740992.0 && isodd(Int64(y))

function _win_pow(x::Float64,y::Float64)
    !_win_x87_llvm() && return _gm_pow(x,y)
    try
        if _win_cli_precision()
            saved=_win_x87_control_word()
            _win_x87_set_control_word!((saved&0xfcff)|UInt16(0x0300))
            try
                # This kernel contains no Julia allocation, callbacks, or yielding
                # operations. Restore this OS thread before task scheduling resumes.
                return _win_pow_native(x,y)
            finally
                _win_x87_set_control_word!(saved)
            end
        end
        return _win_pow_native(x,y)
    catch err
        err isa InterruptException && rethrow()
        _win_x87_native_broken!()
        return _gm_pow(x,y)
    end
end

function _win_pow_native(x::Float64,y::Float64)
    (y==0.0 || x==1.0) && return 1.0
    isnan(x) && return x
    isnan(y) && return y
    if x==0.0
        magnitude=y<0.0 ? Inf : 0.0
        return signbit(x) && _win_pow_odd(y) ? -magnitude : magnitude
    end
    if isinf(y)
        abs(x)==1.0 && return 1.0
        return (abs(x)>1.0)==(y>0.0) ? Inf : 0.0
    end
    if isinf(x)
        magnitude=y>0.0 ? Inf : 0.0
        return signbit(x) && _win_pow_odd(y) ? -magnitude : magnitude
    end
    # MinGW's pow.def.h admits the complete signed Int32 range, inclusively.
    # Larger integral exponents use log2l/exp2l, whose rounding is observably
    # different from repeated Float64 squaring near one.
    isinteger(y) && typemin(Int32)<=y<=typemax(Int32) &&
        return _win_powi(x,Int32(y))
    x<0.0 && !isinteger(y) && return -NaN
    y==0.5 && return _win_x87_sqrt(x)
    magnitude=_win_x87_powlog(abs(x),y)
    return x<0.0 && _win_pow_odd(y) ? -magnitude : magnitude
end

function _win_atan2(y::Float64, x::Float64)
    (isnan(y) || isnan(x)) && return y + x
    # FPATAN has fixed internal precision; its Float64 store obeys caller RC.
    # It needs no CLI precision override and leaves the stack/control word intact.
    if _win_x87_llvm()
        try
            return _win_x87_atan2(y,x)
        catch err
            err isa InterruptException && rethrow()
            _win_x87_native_broken!()
        end
    end
    return Float64(_x87e(atan(_x87b(y), _x87b(x))))
end

@inline _gm_sin(x::Float64) = _GM_LIBM.sin[] == C_NULL ? sin(x) :
    ccall(_GM_LIBM.sin[], Float64, (Float64,), x)
@inline _gm_cos(x::Float64) = _GM_LIBM.cos[] == C_NULL ? cos(x) :
    ccall(_GM_LIBM.cos[], Float64, (Float64,), x)
@inline _gm_tan(x::Float64) = _GM_LIBM.tan[] == C_NULL ? tan(x) :
    ccall(_GM_LIBM.tan[], Float64, (Float64,), x)
@inline _gm_asin(x::Float64) = _GM_LIBM.asin[] == C_NULL ? asin(x) :
    ccall(_GM_LIBM.asin[], Float64, (Float64,), x)
@inline _gm_acos(x::Float64) = _GM_LIBM.acos[] == C_NULL ? acos(x) :
    ccall(_GM_LIBM.acos[], Float64, (Float64,), x)
@inline _gm_atan(x::Float64) = _GM_LIBM.atan[] == C_NULL ? atan(x) :
    ccall(_GM_LIBM.atan[], Float64, (Float64,), x)
@inline _gm_sinh(x::Float64) = _GM_LIBM.sinh[] == C_NULL ? sinh(x) :
    ccall(_GM_LIBM.sinh[], Float64, (Float64,), x)
@inline _gm_cosh(x::Float64) = _GM_LIBM.cosh[] == C_NULL ? cosh(x) :
    ccall(_GM_LIBM.cosh[], Float64, (Float64,), x)
@inline _gm_tanh(x::Float64) = _GM_LIBM.tanh[] == C_NULL ? tanh(x) :
    ccall(_GM_LIBM.tanh[], Float64, (Float64,), x)
@inline _gm_exp(x::Float64) = _GM_LIBM.exp[] == C_NULL ? exp(x) :
    ccall(_GM_LIBM.exp[], Float64, (Float64,), x)
@inline _gm_log(x::Float64) = _GM_LIBM.log[] == C_NULL ? log(x) :
    ccall(_GM_LIBM.log[], Float64, (Float64,), x)
@inline _gm_log10(x::Float64) = _GM_LIBM.log10[] == C_NULL ? log10(x) :
    ccall(_GM_LIBM.log10[], Float64, (Float64,), x)

@inline _gm_atan2(y::Float64, x::Float64) = _GM_LIBM.atan2[] == C_NULL ?
    atan(y, x) :
    ccall(_GM_LIBM.atan2[], Float64, (Float64, Float64), y, x)
@inline _gm_pow(x::Float64, y::Float64) = _GM_LIBM.pow[] == C_NULL ? x^y :
    ccall(_GM_LIBM.pow[], Float64, (Float64, Float64), x, y)

# At -O0 the two Ref arguments to sincos escape to the heap at each
# evaluation of a swept surface. Keep their storage local to the C call.
# Pass the resolved address at runtime so a package image never embeds it.
const _GM_SINCOS_IR = """
    %fn = inttoptr i$(Sys.WORD_SIZE) %0 to ptr
    %out = alloca [2 x double], align 8
    %cos = getelementptr [2 x double], ptr %out, i32 0, i32 1
    call void %fn(double %1, ptr %out, ptr %cos)
    %pair = load [2 x double], ptr %out, align 8
    ret [2 x double] %pair
"""

# Returns `(sin(x), cos(x))` through the toolchain's fused entry point —
# `__sincos_stret` on macOS (two-double register struct return), `sincos` on
# Linux (out-param form). Falls back to the separate shims, which in turn fall
# back to Julia's builtins when no system library resolves.
@inline function _gm_sincos(x::Float64)
    if _GM_SINCOS_STRET[] != C_NULL
        return ccall(_GM_SINCOS_STRET[], NTuple{2,Float64}, (Float64,), x)
    elseif _GM_SINCOS[] != C_NULL
        if _GM_SINCOS_COMPILED[]
            return Base.llvmcall(_GM_SINCOS_IR, NTuple{2,Float64},
                                 Tuple{UInt,Float64}, UInt(_GM_SINCOS[]), x)
        end
        # The interpreter cannot execute llvmcall.
        s = Ref{Float64}(); c = Ref{Float64}()
        ccall(_GM_SINCOS[], Cvoid, (Float64, Ptr{Float64}, Ptr{Float64}), x, s, c)
        return (s[], c[])
    end
    return (_gm_sin(x), _gm_cos(x))
end

# ---------------------------------------------------------------------------
# `_gm87_*` — the statically-linked mingwex x87 implementations. `.geo` FExpr
# evaluation mirrors code compiled inside `libgmsh` itself: on Windows that
# binary is pure MinGW, so expression-visible `Sin`/`Cos`/`Exp`/`Log`/`^`/
# `Atan2` values use native x87 kernels on Windows x86_64, with BigFloat
# emulation on other Windows architectures. On other operating systems,
# upstream links the platform `libm` dynamically, so the family
# aliases `_gm_*`. Built-in GEO rotation matrices also use the native
# scalar87 pair, as literal rotation controls distinguish its residual
# from system-libm. OCC rotation and other geometry-evaluation internals
# retain their independently captured system-libm resolution.
# ---------------------------------------------------------------------------
@inline function _gm87_sin(x::Float64)
    Sys.iswindows() || return _gm_sin(x)
    if _win_x87_llvm()
        try
            return _win_x87_cli_call(_win_x87_sin,x)
        catch err
            err isa InterruptException && rethrow()
            _win_x87_native_broken!()
        end
    end
    return _win_sincos(x)[1]
end
@inline function _gm87_cos(x::Float64)
    Sys.iswindows() || return _gm_cos(x)
    if _win_x87_llvm()
        try
            return _win_x87_cli_call(_win_x87_cos,x)
        catch err
            err isa InterruptException && rethrow()
            _win_x87_native_broken!()
        end
    end
    return _win_sincos(x)[2]
end
@inline _gm87_exp(x::Float64) = Sys.iswindows() ? _win_exp(x) : _gm_exp(x)
@inline _gm87_log(x::Float64) = Sys.iswindows() ? _win_log(x) : _gm_log(x)
@inline _gm87_pow(x::Float64, y::Float64) =
    Sys.iswindows() ? _win_pow(x, y) : _gm_pow(x, y)
@inline _gm87_atan2(y::Float64, x::Float64) =
    Sys.iswindows() ? _win_atan2(y, x) : _gm_atan2(y, x)
@inline _gm87_sincos(x::Float64) =
    Sys.iswindows() ? _win_sincos(x) : _gm_sincos(x)
# mingwex computes the arc cosine as `fpatan` of the root of 1-x^2 and x.
_gm87_acos(x::Float64) = !Sys.iswindows() ? _gm_acos(x) : abs(x)>1 ? NaN :
    let b=_x87b(x)
        Float64(_x87e(atan(_x87b(_x87e(sqrt(_x87b(_x87e(1-_x87e(b*b)))))),b)))
    end

# `sscanf("%lf")` / `fscanf("%lf")` as Gmsh 4.15.2's Windows build does it.
# That build (MinGW-w64, ANSI stdio) converts the decimal to the 80-bit long
# double and then rounds to double, so a decimal within half a long-double
# ulp of a halfway point between two doubles rounds twice: "-0.529113" reads
# as -0.5291129999999999. Measured with the Python wheel: the ASCII readers of
# MSH 2/4, STL, MESH, UNV and VTK read that way; `.geo`, `.pos` and free-field
# BDF numbers (atof/strtod) round correctly. Gmsh on Linux and macOS rounds
# correctly everywhere, which is `parse(Float64, s)`.
#
# Only a decimal whose exact distance from the correctly rounded double lies
# near half an ulp can differ; that is checked exactly in integers, and only
# such a decimal (or one too long for the check) is re-read at 64-bit
# precision.
const _GM_SCANF_DOUBLE_ROUNDING = Sys.iswindows()

_gm_scanf_double(s::AbstractString) = _gm_scanf_double(s, parse(Float64, s))

# The same, given `x = parse(Float64, s)` already read.
function _gm_scanf_double(s::AbstractString, x::Float64)
    (_GM_SCANF_DOUBLE_ROUNDING && isfinite(x) && x != 0) || return x
    fast = _gm_scanf_fast_far(s, x)
    fast === true && return x
    _gm_scanf_near_halfway(strip(s), x) || return x
    return Float64(setprecision(BigFloat, 64) do
        parse(BigFloat, s)
    end)
end

# The common case, decided in Float64: a plain decimal [sign]digits[.digits]
# with at most 18 significant digits and at most 22 after the point is
# N / 10^k with N = Nh + Nl (two exact doubles) and 10^k exact, so its
# distance from x in ulps comes out within far less than the 1/1024 margin
# through one error-free product. Returns `true` when that distance is
# clearly away from half an ulp (no double rounding possible), `nothing`
# when the token needs the exact test.
function _gm_scanf_fast_far(s::Union{String,SubString{String}}, x::Float64)
    n = ncodeunits(s); i = 1
    while i <= n && codeunit(s, i) in (0x20, 0x09); i += 1; end
    while n >= i && codeunit(s, n) in (0x20, 0x09, 0x0a, 0x0d); n -= 1; end
    i <= n || return nothing
    c = codeunit(s, i)
    (c == UInt8('-') || c == UInt8('+')) && (i += 1)
    N = 0; ndig = 0; k = 0; point = false
    while i <= n
        c = codeunit(s, i)
        if 0x30 <= c <= 0x39
            if N != 0 || c != 0x30
                ndig += 1
                ndig > 18 && return nothing
                N = 10N + Int(c - 0x30)
            end
            point && (k += 1)
        elseif c == UInt8('.') && !point
            point = true
        else
            return nothing          # exponents and anything else: exact test
        end
        i += 1
    end
    (k <= 22 && N != 0) || return nothing
    P = _GM_POW10[k + 1]
    ax = abs(x)
    (issubnormal(ax) || significand(ax) == 1.0) && return nothing  # binade edge
    hi = ax * P; lo = fma(ax, P, -hi)
    Nh = Float64(N); Nl = Float64(N - Int64(Nh))      # N = Nh + Nl exactly
    t = ((Nh - hi) + (Nl - lo)) / (P * eps(ax))
    return abs(abs(t) - 0.5) < 1 / 1024 ? nothing : true
end
_gm_scanf_fast_far(s::AbstractString, x::Float64) = nothing
const _GM_POW10 = ntuple(i -> 10.0^(i - 1), 23)

function _gm_scanf_near_halfway(s::AbstractString, x::Float64)
    # The decimal is N * 10^-k.
    N = Int128(0); ndig = 0; k = 0; point = false; i = firstindex(s)
    i <= lastindex(s) && (s[i] == '-' || s[i] == '+') && (i = nextind(s, i))
    while i <= lastindex(s)
        c = s[i]
        if '0' <= c <= '9'
            if N != 0 || c != '0'
                ndig += 1
                ndig > 36 && return true
                N = 10N + (c - '0')
            end
            point && (k += 1)
        elseif c == '.' && !point
            point = true
        elseif c == 'e' || c == 'E'
            e = tryparse(Int, SubString(s, nextind(s, i)))
            e === nothing && return true
            abs(e) > 400 && return true
            k -= e
            break
        else
            return false   # inf, nan, hex: no decimal rounding involved
        end
        i = nextind(s, i)
    end
    ax = abs(x)
    issubnormal(ax) && return true
    m = Int128(reinterpret(UInt64, ax) & 0x000fffffffffffff) | (Int128(1) << 52)
    e = exponent(ax) - 52          # ax = m * 2^e, ulp(ax) = 2^e
    e >= 0 && return true
    shift = -e
    # t = (decimal - ax) / ulp = R / P; near |t| = 1/2 the long double can
    # land on the halfway point. Just below a power of two the lower
    # neighbour is half an ulp away, so its halfway point is at t = -1/4.
    if k >= 0
        k > 21 && return true
        P = Int128(10)^k
        (ndigits(N; base=2) + shift > 126) && return true
        R = (N << shift) - m * P
    else
        ndig - k > 37 && return true
        V = N * Int128(10)^(-k)
        (ndigits(V; base=2) + shift > 126) && return true
        R = (V << shift) - m
        P = Int128(1)
    end
    m == (Int128(1) << 52) && R < 0 && return true
    return abs(2 * abs(R) - P) * 1024 < P
end

end # module GmshLibm
