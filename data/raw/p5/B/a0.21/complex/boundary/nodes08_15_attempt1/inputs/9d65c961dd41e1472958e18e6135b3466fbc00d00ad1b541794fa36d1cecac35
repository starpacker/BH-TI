"""Source-derived high-precision leading memory for the FINITE incoming initializer.

The full local source and all remaining output primitives are retained.
This resolves prescribed-input arithmetic; it does not certify full GR corner
or precursor data, bulk second-order evolution or a physical packet gate.
"""
module P4IncomingMemory
using SHA
include("p4_incoming_initial_source.jl")
include("p4_highprecision_input_flux.jl")
const IS=P4IncomingInitialSource
const HF=P4HighPrecisionInputFlux
struct PrimitiveInventory
    angles::NTuple{3,Int}
    flux_coefficient::Float64
    terms::Vector{Tuple{Int,Int,Float64}}
    sha256::String
end
function rational64(n,d)
    setprecision(BigFloat,256) do
        denominator=parse(BigFloat,d);denominator!=0 || throw(ArgumentError("zero primitive coefficient denominator"))
        value=Float64(parse(BigFloat,n)/denominator)
        isfinite(value) || throw(ArgumentError("nonfinite primitive coefficient"))
        value
    end
end
function load_primitive(path;expected_sha256)
    occursin(r"^[0-9a-f]{64}$",expected_sha256) && bytes2hex(sha256(read(path)))==expected_sha256 || throw(ArgumentError("leading primitive inventory hash mismatch"))
    lines=readlines(path);length(lines)>=3 || throw(ArgumentError("complete leading primitive inventory required"))
    metadata=split(lines[1],',')
    length(metadata)==7 && metadata[1]=="# BH_TI_INCOMING_LEADING_PRIMITIVE" || throw(ArgumentError("leading primitive provenance missing"))
    angles=Tuple(parse.(Int,metadata[2:4]));angles in ((2,2,4),(2,4,2),(4,2,2)) || throw(ArgumentError("unaudited leading angular ordering"))
    pin="f3e87b816478b8a540a6caf3668fb827cd205917623ff62be4f462c409045327"
    vendor=joinpath(@__DIR__,"../../external/BlackHoleNonlinearities.jl/jl/generated/SourceEEE.jl")
    metadata[7]==pin==bytes2hex(sha256(read(vendor))) || throw(ArgumentError("leading primitive actual source pin mismatch"))
    lines[2]=="jet1,jet2,numerator,denominator" || throw(ArgumentError("leading primitive header mismatch"))
    c=rational64(metadata[5],metadata[6]);c==(angles==(2,2,4) ? 2/9 : 15) || throw(ArgumentError("actual leading flux coefficient mismatch"))
    terms=Tuple{Int,Int,Float64}[]
    for line in lines[3:end]
        a=split(line,',');length(a)==4 || throw(ArgumentError("incomplete leading primitive term"))
        j,k=parse.(Int,a[1:2]);0<=j<=5 && 0<=k<=5 || throw(ArgumentError("unsupported physical leading jets"))
        push!(terms,(j,k,rational64(a[3],a[4])))
    end
    isempty(terms) && throw(ArgumentError("complete local primitive required"))
    PrimitiveInventory(angles,c,terms,expected_sha256)
end
struct LeadingPrimitive{M}
    model::M
    inventory::PrimitiveInventory
    flux::HF.FluxTable
end
function LeadingPrimitive(model,inventory::PrimitiveInventory;flux_step=.05,bits=256,order=8)
    model.terms.angles==inventory.angles || throw(ArgumentError("leading primitive/source angular mismatch"))
    flux=HF.FluxTable(model.left.packet,model.right.packet;step=flux_step,bits=bits,order=order)
    LeadingPrimitive(model,inventory,flux)
end
function (p::LeadingPrimitive)(v::Real)
    isfinite(v) || throw(ArgumentError("finite source primitive clock required"))
    jmax=maximum(t[1] for t in p.inventory.terms);kmax=maximum(t[2] for t in p.inventory.terms)
    left=IS.D.P4PacketProfile.chi_derivatives(p.model.left.packet,v,jmax)
    right=IS.D.P4PacketProfile.chi_derivatives(p.model.right.packet,v,kmax)
    local_value=sum(c*left[j+1]*right[k+1] for (j,k,c) in p.inventory.terms)
    p.model.angular_factor*(p.inventory.flux_coefficient*HF.sample(p.flux,v)+local_value)
end
function derivative(p::LeadingPrimitive,v::Real)
    isfinite(v) || throw(ArgumentError("finite source primitive clock required"))
    order=max(2,1+maximum(max(j,k) for (j,k,c) in p.inventory.terms))
    left=IS.D.P4PacketProfile.chi_derivatives(p.model.left.packet,v,order)
    right=IS.D.P4PacketProfile.chi_derivatives(p.model.right.packet,v,order)
    local_derivative=sum(c*(left[j+2]*right[k+1]+left[j+1]*right[k+2]) for (j,k,c) in p.inventory.terms)
    p.model.angular_factor*(p.inventory.flux_coefficient*left[3]*right[3]+local_derivative)
end
function initialize(model,inventory::PrimitiveInventory;step=.025,bits=256,order=8)
    primitive=LeadingPrimitive(model,inventory;flux_step=step/2,bits=bits,order=order)
    c0,c1=IS.tail_sources(model);width=model.left.packet.width
    data=IS.IP.ParticularSeries(model,model.ell,model.order;vmin=-6width,vmax=6width,step=step,tail_c0=c0,tail_c1=c1,leading_primitive=primitive)
    (data=data,primitive=primitive)
end
end
