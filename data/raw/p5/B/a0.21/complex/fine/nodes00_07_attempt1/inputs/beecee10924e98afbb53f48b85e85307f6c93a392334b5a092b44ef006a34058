"""Registered finite incoming data for the complete coupled EEE evolution.

The source-derived memory and all polynomial tails are retained. Finite-order
initial data require order/slice controls; they are not exact GR corner data.
"""
module P4CoupledInitialData
include("p4_incoming_memory.jl")
const IM=P4IncomingMemory
const IS=IM.IS
const D=IS.D
const IP=IS.IP
const ROOT=normpath(joinpath(@__DIR__,"../.."))
const PAIRS=((2,3),(1,3),(1,2))
function rows(path)
    lines=readlines(joinpath(ROOT,path));header=split(lines[1],',')
    [Dict(zip(header,split(line,','))) for line in lines[2:end] if !isempty(line)]
end
function build(case;order=6,parent_step=.025,step=.05,bits=256)
    case in ("packet_T2_generic","packet_T1_cancellation") || throw(ArgumentError("unregistered physical packet"))
    order in 4:6 || throw(ArgumentError("registered finite initial order required"))
    inputs=sort(filter(r->r["case"]==case,rows("data/processed/p4/packet_input_parameters.csv"));by=r->parse(Int,r["slot"]))
    length(inputs)==3 && all(r->r["parity"]=="E",inputs) || throw(ArgumentError("three registered polar parents required"))
    ells=[parse(Int,r["ell"]) for r in inputs]
    ells==[2,2,4] || throw(ArgumentError("unaudited registered parent order"))
    parents=[D.InitialData(D.P4PacketProfile.InputPacket(parse(Int,r["ell"]),parse(Float64,r["omega"]),parse(Float64,r["A"]);width=parse(Float64,r["width"]));order=order-1,primitive_step=parent_step) for r in inputs]
    index=rows("data/raw/p4/incoming_memory_inventory_index.csv")
    pairs=rows("data/raw/p4/incoming_particular_probe_inputs.csv")
    children=Any[];primitives=Any[];angular=Float64[];sources=Any[]
    for k in 1:3
        i,j=PAIRS[k];angles=(ells[i],ells[j],ells[k])
        r=only(filter(r->parse(Int,r["initial_order"])==order && Tuple(parse.(Int,[r["ell1"],r["ell2"],r["ell_output"]]))==angles,index))
        p=only(filter(r->r["case"]==case && parse(Int,r["reference_slot"])==k,pairs))
        for (prefix,n) in (("left",i),("right",j))
            parse(Int,p[prefix*"_ell"])==ells[n] && parse(Float64,p[prefix*"_omega"])==parents[n].packet.omega && parse(Float64,p[prefix*"_A"])==parents[n].packet.A || throw(ArgumentError("registered pair does not match physical parents"))
        end
        alpha=parse(Float64,p["angular_factor"])
        terms=IS.load_terms(joinpath(ROOT,r["source_file"]),order;expected_sha256=r["source_sha256"])
        model=IS.SourceModel(parents[i],parents[j],terms,ells[k];angular_factor=alpha)
        primitive=IM.load_primitive(joinpath(ROOT,r["primitive_file"]);expected_sha256=r["primitive_sha256"])
        initial=IM.initialize(model,primitive;step,bits)
        push!(children,initial.data);push!(primitives,initial.primitive);push!(angular,alpha);push!(sources,r)
    end
    (case=case,order=order,ells=ells,parents=parents,children=children,primitives=primitives,angular_factors=angular,
     log_coefficients=vcat(zeros(ComplexF64,21),ComplexF64[c.log_coefficient for c in children]),source_inputs=sources,
     scope="FINITE_INCOMING_INITIAL_DATA_NOT_FULL_CORNER_CERTIFICATE")
end
function exterior(data,u,q,field,qR)
    1<=field<=24 && isfinite(u) && isfinite(q) && 0<=q<=qR<.5 || throw(ArgumentError("invalid coupled initial coordinate/field"))
    field>21 && return IP.field(data.children[field-21],u,q,qR)
    p=fld(field-1,7)+1;jet=mod(field-1,7);parent=data.parents[p]
    q==0 && return (phi=0im,regular_W=jet==0 ? parent.scri_W : 0im,log_coefficient=0im)
    v=u+2/q+4log((1-2q)/(2q));F=D.coefficients(parent,v)[1]
    input=D.P4PacketProfile.chi_derivatives(parent.packet,v,jet+1)
    for k in 1:jet
        F=parent.B*F;F[1]=input[k+1]
    end
    Fp=parent.B*F;Fp[1]=input[jet+2]
    phi=sum(F[n+1]*q^n for n in 0:parent.order)
    W=sum(n*F[n+1]*q^(n-1) for n in 1:parent.order)-2/(1-2q)*sum(Fp[n+1]*q^(n-2) for n in 0:parent.order)
    (phi=phi,regular_W=W,log_coefficient=0im)
end
function memory(data,u,q,k)
    k in 1:3 && isfinite(u) && isfinite(q) && 0<=q<.5 || throw(ArgumentError("invalid coupled initial source memory coordinate"))
    child=data.children[k];q==0 && return child.memory
    v=u+2/q+4log((1-2q)/(2q));y=IP.sample(child,v)
    sum(y[child.order+n]*q^(n-1) for n in 1:child.order)
end
end
