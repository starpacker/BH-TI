"""Physical S=X+Y input adapter for the unchanged complete-source evolution.

Duplicate formal axes (S,S,Z) measure Gamma[S,S,Z]=2 A3[S+Z].
All coherent cross terms and retarded primitive tails are retained.
"""
module P5CompositeInputs
const I=Main.P4CoupledInitialData
const D=I.D
const PP=D.P4PacketProfile
const HF=I.IM.HF
struct CompositePacket
    ell::Int
    width::Float64
    g::Float64
    components::Vector{PP.InputPacket}
    function CompositePacket(components)
        isempty(components) && error("nonempty incident sum required")
        p=first(components)
        all(q->q.ell==p.ell && q.width==p.width && q.g==p.g,components) || error("same angular incident mode and width required")
        new(p.ell,p.width,p.g,collect(components))
    end
end
function PP.chi_derivatives(p::CompositePacket,v::Real,order::Integer=6)
    sum(PP.chi_derivatives(q,v,order) for q in p.components)
end
struct BigComposite
    width::BigFloat
    components::Vector{HF.BigInput}
end
HF.BigInput(p::CompositePacket)=BigComposite(BigFloat(p.width),HF.BigInput.(p.components))
HF.chi_second(p::BigComposite,v::BigFloat)=sum(HF.chi_second(q,v) for q in p.components)
function D.InitialData(p::CompositePacket;order=3,primitive_step=.025)
    parts=[D.InitialData(q;order,primitive_step) for q in p.components]
    template=first(parts).table
    incoming(v)=begin y=PP.chi_derivatives(p,v,1);(y[1],y[2]) end
    values=sum(q.table.values for q in parts);derivatives=sum(q.table.derivatives for q in parts)
    table=D.PB.InputSeries(incoming,p.ell,order,template.vmin,template.vmax,template.step,values,derivatives)
    D.InitialData(p,table,first(parts).B,order,sum(q.scri_W for q in parts))
end
function build(case;input_path,order=6,parent_step=.025,step=.05,bits=256)
    case=="A07_full_parent_sum" || error("only frozen primary full-history PDE input authorized here")
    order in 4:6 || error("registered finite initial hierarchy")
    input=I.rows(input_path)
    length(input)==3 && [r["slot"] for r in input]==["X","Y","Z"] || error("three fixed compact components required")
    parts=[PP.InputPacket(parse(Int,r["ell"]),parse(Float64,r["omega"]),parse(Float64,r["A"]);width=parse(Float64,r["width"])) for r in input]
    [p.ell for p in parts]==[2,2,4] || error("fixed angular inputs required")
    S=CompositePacket(parts[1:2]);parent=D.InitialData(S;order=order-1,primitive_step=parent_step)
    parents=[parent,parent,D.InitialData(parts[3];order=order-1,primitive_step=parent_step)];ells=[2,2,4]
    index=I.rows("data/raw/p4/incoming_memory_inventory_index.csv")
    probes=I.rows("data/raw/p4/incoming_particular_probe_inputs.csv")
    children=Any[];primitives=Any[];angular=Float64[];sources=Any[]
    for k in 1:3
        i,j=I.PAIRS[k];angles=(ells[i],ells[j],ells[k])
        r=only(filter(r->parse(Int,r["initial_order"])==order && Tuple(parse.(Int,[r["ell1"],r["ell2"],r["ell_output"]]))==angles,index))
        # These are carrier-independent angular factors in the audited 224
        # physical-news convention. No original carrier checks are bypassed
        # in the original builder; this new type has its own explicit data.
        p=only(filter(r->r["case"]=="packet_T2_generic" && parse(Int,r["reference_slot"])==k,probes))
        Tuple(parse.(Int,[p["left_ell"],p["right_ell"],p["ell_output"]]))==angles || error("angular factor mismatch")
        alpha=parse(Float64,p["angular_factor"])
        terms=I.IS.load_terms(joinpath(I.ROOT,r["source_file"]),order;expected_sha256=r["source_sha256"])
        model=I.IS.SourceModel(parents[i],parents[j],terms,ells[k];angular_factor=alpha)
        primitive=I.IM.load_primitive(joinpath(I.ROOT,r["primitive_file"]);expected_sha256=r["primitive_sha256"])
        initial=I.IM.initialize(model,primitive;step,bits)
        push!(children,initial.data);push!(primitives,initial.primitive);push!(angular,alpha);push!(sources,r)
    end
    (case=case,order=order,ells=ells,parents=parents,children=children,primitives=primitives,angular_factors=angular,
     log_coefficients=vcat(zeros(ComplexF64,21),ComplexF64[c.log_coefficient for c in children]),source_inputs=sources,
     scope="PHYSICAL_S_PLUS_Z_VIA_DUPLICATE_FORMAL_S_AXES_RETAINS_FULL_SOURCE_MEMORY")
end
end
