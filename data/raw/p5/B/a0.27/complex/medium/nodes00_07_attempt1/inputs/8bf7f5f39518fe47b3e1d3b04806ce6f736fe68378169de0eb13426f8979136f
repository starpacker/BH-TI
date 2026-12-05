"""
High-precision arithmetic adapter for the complete MIT-licensed published EEE
source. Vendor bytes remain unchanged. Every scalar expression/term is kept;
only numeric conversion, scalar division, sqrt and pi arithmetic are promoted.
Derived from upstream5831ae75e20b31489ef2034c8bbb13a53c5d4a3d, with its LICENSE
retained under external/BlackHoleNonlinearities.jl/LICENSE.
"""
module P4PrecisionSource
# The generated coefficient function has60000+ assignments. Interpreting this
# namespace avoids pathological whole-function LLVM optimization (measured25GB).
# All arithmetic is still BigFloat; other solver modules retain normal JIT.
Base.Experimental.@compiler_options optimize=0 compile=min infer=false
using SHA
const SOURCE=joinpath(@__DIR__,"../../external/BlackHoleNonlinearities.jl/jl/generated/SourceEEE.jl")
const PIN="f3e87b816478b8a540a6caf3668fb827cd205917623ff62be4f462c409045327"
source_hash()=bytes2hex(sha256(read(SOURCE)))
source_hash()==PIN || error("published source bytes changed")
const COUNTS=Dict{Symbol,Int}()
mark(k)=(COUNTS[k]=get(COUNTS,k,0)+1)
# Generic fallback permits the same complete source to act on a formal jet ring.
_p4_div(a,b)=a/b
function _p4_div(a::Number,b::Number)
    if a isa Complex || b isa Complex
        return Complex{BigFloat}(a)/Complex{BigFloat}(b)
    end
    BigFloat(a)/BigFloat(b)
end
_p4_sqrt(x)=sqrt(BigFloat(x))
function promote_source(x)
    if x===:Float64
        mark(:float_conversion);return :BigFloat
    elseif x===:pi
        mark(:pi);return :(BigFloat(pi))
    elseif x isa AbstractFloat
        mark(:float_literal);return :(parse(BigFloat,$(string(x))))
    elseif x isa Expr
        args=Any[promote_source(a) for a in x.args]
        if x.head==:call && args[1]===:/
            mark(:scalar_division);args[1]=:_p4_div
        elseif x.head==:call && args[1]===:sqrt
            mark(:sqrt);args[1]=:_p4_sqrt
        end
        return Expr(x.head,args...)
    end
    x
end
# Parse the original module source, preserve all statements and unused closures,
# and evaluate into this isolated namespace. No finite source term is omitted.
module CompiledSource
# The radial source is much smaller than the coefficient generator. Native
# dispatch without inference avoids both interpreter overhead in quadrature
# and the huge monolithic BigFloat inference graph.
Base.Experimental.@compiler_options optimize=0 infer=false
const _p4_div=getfield(parentmodule(@__MODULE__),:_p4_div)
const _p4_sqrt=getfield(parentmodule(@__MODULE__),:_p4_sqrt)
end
const ORIGINAL_AST=Meta.parseall(read(SOURCE,String);filename=SOURCE)
const PROMOTED_AST=promote_source(ORIGINAL_AST)
for statement in PROMOTED_AST.args
    if statement isa Expr && statement.head==:function && statement.args[1] isa Expr && statement.args[1].args[1]===:source_eee
        Core.eval(CompiledSource,statement)
    else
        Core.eval(@__MODULE__,statement)
    end
end
const source_eee=CompiledSource.source_eee
provenance()=(source_sha256=source_hash(),upstream_commit="5831ae75e20b31489ef2034c8bbb13a53c5d4a3d",
              license="MIT",precision_bits=precision(BigFloat),rewrites=copy(COUNTS),
              scope="arithmetic promotion only; all original source terms preserved")
end
