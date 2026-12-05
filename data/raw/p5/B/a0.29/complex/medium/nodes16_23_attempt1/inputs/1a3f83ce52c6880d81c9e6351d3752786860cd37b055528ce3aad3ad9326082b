"""Complete bulk Einstein time-source operators, with pointwise coefficient setup.

All authenticated rational operators are retained, including the one retarded
output primitive and causal horizon-filter slots. This is a source evaluator,
not a PDE validation or a replacement by the finite incoming initial series.
"""
module P4CompleteTimeSource
using SHA
const PIN="f3e87b816478b8a540a6caf3668fb827cd205917623ff62be4f462c409045327"
function slot(basis,k,filter=0)
    basis in (0,1) && 0<=k<=6 && filter in (0,1) || throw(ArgumentError("unsupported complete-source parent slot"))
    1+14basis+7filter+k
end
struct Operator
    left::Int
    right::Int
    primitive::Int
    numerator::Vector{Rational{BigInt}}
    denominator::Vector{Rational{BigInt}}
end
struct Inventory
    domain::Symbol
    angles::NTuple{3,Int}
    operators::Vector{Operator}
    sha256::String
end
function rational(text)
    parts=split(text,'/');length(parts) in (1,2) || throw(ArgumentError("invalid exact source coefficient"))
    parse(BigInt,parts[1])//(length(parts)==1 ? BigInt(1) : parse(BigInt,parts[2]))
end
function load_inventory(path;expected_sha256)
    occursin(r"^[0-9a-f]{64}$",expected_sha256) && bytes2hex(sha256(read(path)))==expected_sha256 || throw(ArgumentError("complete bulk source hash mismatch"))
    lines=readlines(path);length(lines)>=3 || throw(ArgumentError("complete source inventory required"))
    m=split(lines[1],',');length(m)==6 && m[1]=="# BH_TI_COMPLETE_SOURCE" || throw(ArgumentError("bulk source provenance missing"))
    domain=Symbol(m[2]);domain in (:KS,:EXTERIOR) || throw(ArgumentError("unknown bulk source coordinates"))
    angles=Tuple(parse.(Int,m[3:5]));angles in ((2,2,4),(2,4,2),(4,2,2)) || throw(ArgumentError("unsupported EEE angular ordering"))
    vendor=joinpath(@__DIR__,"../../external/BlackHoleNonlinearities.jl/jl/generated/SourceEEE.jl")
    m[6]==PIN==bytes2hex(sha256(read(vendor))) || throw(ArgumentError("complete source vendor pin mismatch"))
    lines[2]=="basis1,basis2,parent1_order,parent2_order,horizon1,horizon2,primitive,numerator,denominator" || throw(ArgumentError("complete source header mismatch"))
    operators=Operator[]
    for line in lines[3:end]
        a=split(line,',');length(a)==9 || throw(ArgumentError("incomplete source operator"))
        b1,b2,p1,p2,h1,h2,c=parse.(Int,a[1:7]);c in (0,1) || throw(ArgumentError("unsupported output primitive"))
        if domain==:KS
            (b1==1 && h1!=0 || b2==1 && h2!=0) && throw(ArgumentError("unexpected filtered zeta"))
        else
            (h1!=0 || h2!=0 || (b1==1 && p1+1>5) || (b2==1 && p2+1>5)) && throw(ArgumentError("unsupported exterior derivative/auxiliary"))
        end
        push!(operators,Operator(slot(b1,p1+1,h1),slot(b2,p2+1,h2),c,rational.(split(a[8],';')),rational.(split(a[9],';'))))
    end
    expected=domain==:KS ? 115 : angles==(2,2,4) ? 49 : 54
    length(operators)==expected || throw(ArgumentError("complete bulk operator count mismatch"))
    Inventory(domain,angles,operators,expected_sha256)
end
function horner(coefficients,x)
    value=BigFloat(0)
    for c in coefficients;value=value*x+BigFloat(c);end
    value
end
struct SourceTable
    inventory::Inventory
    coordinates::Vector{Float64}
    angular_factor::Float64
    coefficients::Matrix{Float64}
    local_indices::Vector{Int}
    primitive_indices::Vector{Int}
end
function SourceTable(inventory::Inventory,coordinates;angular_factor)
    q=Float64.(coordinates)
    !isempty(q) && all(isfinite,q) && isfinite(angular_factor) && angular_factor!=0 || throw(ArgumentError("finite source grid and actual angular factor required"))
    (inventory.domain==:KS ? all(>(0),q) : all(x->0<=x<.5,q)) || throw(ArgumentError("source coordinates outside regular domain"))
    coefficients=zeros(Float64,length(q),length(inventory.operators))
    setprecision(BigFloat,256) do
        for (k,op) in enumerate(inventory.operators),j in eachindex(q)
            x=BigFloat(q[j]);den=horner(op.denominator,x);den!=0 || throw(ArgumentError("bulk source coefficient pole on grid"))
            value=Float64(BigFloat(angular_factor)*horner(op.numerator,x)/den)
            isfinite(value) || throw(ArgumentError("nonfinite bulk source coefficient"))
            coefficients[j,k]=value
        end
    end
    SourceTable(inventory,q,Float64(angular_factor),coefficients,findall(op->op.primitive==0,inventory.operators),findall(op->op.primitive==1,inventory.operators))
end
function evaluate!(c0,c1,table::SourceTable,left,right)
    N=length(table.coordinates)
    length(c0)==length(c1)==N && size(left)==size(right)==(N,28) || throw(ArgumentError("complete source field dimensions mismatch"))
    fill!(c0,0);fill!(c1,0)
    for (out,indices) in ((c0,table.local_indices),(c1,table.primitive_indices))
        for k in indices
            op=table.inventory.operators[k]
            @inbounds @simd for j in 1:N
                out[j]+=table.coefficients[j,k]*left[j,op.left]*right[j,op.right]
            end
        end
    end
    nothing
end
end
