"""All compiled incoming coefficients of the complete source, for INITIAL data only.

The finite hierarchy is not the bulk evolution source or a certified full-GR
corner. Physical parent jets are derived from one prescribed chi per parent;
there are no freely chosen jet/primitive fields.
"""
module P4IncomingInitialSource
using SHA,LinearAlgebra
include("p4_incoming_null_data.jl")
include("p4_incoming_particular.jl")
const D=P4IncomingNullData
const IP=P4IncomingParticular
struct Term
    power::Int
    primitive::Int
    radial1::Int
    jet1::Int
    radial2::Int
    jet2::Int
    coefficient::Float64
end
struct TermInventory <: AbstractVector{Term}
    terms::Vector{Term}
    angles::NTuple{3,Int}
    order::Int
    sha256::String
end
Base.size(x::TermInventory)=size(x.terms)
Base.getindex(x::TermInventory,i::Int)=x.terms[i]
function load_terms(path,N;expected_sha256)
    4<=N<=6 && occursin(r"^[0-9a-f]{64}$",expected_sha256) || throw(ArgumentError("authenticated registered initial inventory required"))
    bytes2hex(sha256(read(path)))==expected_sha256 || throw(ArgumentError("initial source inventory hash mismatch"))
    lines=readlines(path)
    length(lines)>=3 || throw(ArgumentError("missing complete initial inventory"))
    metadata=split(lines[1],',')
    length(metadata)==6 && metadata[1]=="# BH_TI_INCOMING_INITIAL_SOURCE" || throw(ArgumentError("missing initial source provenance"))
    parse(Int,metadata[2])==N || throw(ArgumentError("initial source hierarchy order mismatch"))
    angles=Tuple(parse.(Int,metadata[3:5]))
    angles in ((2,2,4),(2,4,2),(4,2,2)) || throw(ArgumentError("unregistered initial angular ordering"))
    vendor=joinpath(@__DIR__,"../../external/BlackHoleNonlinearities.jl/jl/generated/SourceEEE.jl")
    pin="f3e87b816478b8a540a6caf3668fb827cd205917623ff62be4f462c409045327"
    metadata[6]==pin==bytes2hex(sha256(read(vendor))) || throw(ArgumentError("actual source pin mismatch"))
    lines[2]=="power,primitive,radial1,jet1,radial2,jet2,numerator,denominator" || throw(ArgumentError("complete incoming source header mismatch"))
    terms=Term[]
    for line in lines[3:end]
        a=split(line,',');length(a)==8 || throw(ArgumentError("incomplete incoming source term"))
        indices=parse.(Int,a[1:6]);p,c,n,j,m,k=indices
        0<=p<N && c in (0,1) && 0<=n<N && 0<=m<N && 0<=j<=6 && 0<=k<=6 || throw(ArgumentError("source term outside registered initial jets"))
        coefficient=setprecision(BigFloat,256) do
            den=parse(BigFloat,a[8]);den!=0 || throw(ArgumentError("zero source denominator"))
            Float64(parse(BigFloat,a[7])/den)
        end
        isfinite(coefficient) || throw(ArgumentError("nonfinite source coefficient"))
        push!(terms,Term(p,c,n,j,m,k,coefficient))
    end
    isempty(terms) && throw(ArgumentError("no actual source terms supplied"))
    maximum(t.power for t in terms)==N-1 || throw(ArgumentError("incomplete initial hierarchy"))
    TermInventory(terms,angles,N,expected_sha256)
end
function jets(data::D.InitialData,v;maxjet=6)
    0<=maxjet<=6 || throw(ArgumentError("registered physical initial jets required"))
    J=zeros(ComplexF64,data.order+1,maxjet+1);J[:,1].=D.coefficients(data,v)[1]
    input=D.P4PacketProfile.chi_derivatives(data.packet,v,maxjet)
    for k in 1:maxjet
        J[:,k+1].=data.B*J[:,k];J[1,k+1]=input[k+1]
    end
    J
end
struct SourceModel{L,R}
    left::L
    right::R
    terms::TermInventory
    ell::Int
    order::Int
    angular_factor::Float64
    function SourceModel(left,right,terms,ell;angular_factor)
        angles=(left.packet.ell,right.packet.ell,ell)
        angles in ((2,2,4),(2,4,2),(4,2,2)) || throw(ArgumentError("audited EEE initial ordering required"))
        terms isa TermInventory && terms.angles==angles || throw(ArgumentError("initial source inventory angular mismatch"))
        N=left.order+1
        terms.order==N || throw(ArgumentError("initial source inventory/parent hierarchy mismatch"))
        right.order+1==N && ell<=N && 4<=N<=6 && left.packet.width==right.packet.width || throw(ArgumentError("matched complete incoming hierarchy required"))
        isfinite(angular_factor) && angular_factor!=0 || throw(ArgumentError("actual nonzero angular projection required"))
        all(t->max(t.radial1,t.radial2)<N && t.power<N,terms) || throw(ArgumentError("incompatible source truncation"))
        new{typeof(left),typeof(right)}(left,right,terms,ell,N,Float64(angular_factor))
    end
end
function (model::SourceModel)(v)
    J=jets(model.left,v);K=jets(model.right,v)
    c0=zeros(ComplexF64,model.order);c1=similar(c0);fill!(c1,0)
    for t in model.terms
        value=t.coefficient*J[t.radial1+1,t.jet1+1]*K[t.radial2+1,t.jet2+1]
        if t.primitive==0;c0[t.power+1]+=value;else;c1[t.power+1]+=value;end
    end
    model.angular_factor*c0,model.angular_factor*c1
end
function tail_jets(data::D.InitialData)
    N=data.order;out=zeros(ComplexF64,N+1,7,N+1)
    term=copy(data.table.values[end,:]);base=zeros(ComplexF64,N+1,N+1);base[:,1].=term
    for d in 1:N;term=(data.B*term)/d;base[:,d+1].=term;end
    for k in 0:6,d in 0:N-k
        out[:,k+1,d+1].=base[:,d+k+1]*(factorial(d+k)/factorial(d))
    end
    out
end
function tail_sources(model::SourceModel)
    J=tail_jets(model.left);K=tail_jets(model.right);degree=2(model.order-1)
    c0=zeros(ComplexF64,model.order,degree+1);c1=similar(c0);fill!(c1,0)
    for t in model.terms
        target=t.primitive==0 ? c0 : c1
        for j in 0:model.order-1,k in 0:model.order-1
            target[t.power+1,j+k+1]+=t.coefficient*J[t.radial1+1,t.jet1+1,j+1]*K[t.radial2+1,t.jet2+1,k+1]
        end
    end
    model.angular_factor*c0,model.angular_factor*c1
end
function particular(model::SourceModel;step=.025)
    c0,c1=tail_sources(model);width=model.left.packet.width
    IP.ParticularSeries(model,model.ell,model.order;vmin=-6width,vmax=6width,step=step,tail_c0=c0,tail_c1=c1)
end
end
