# Finite INITIAL hierarchy qualification only: no GR packet/residue/P4.5 output.
include("p4_incoming_initial_source.jl")
include("p4_characteristic_exterior.jl")
using SHA,LinearAlgebra
const IS=P4IncomingInitialSource
const D=IS.D
const CE=P4CharacteristicExterior
rows=readlines("data/raw/p4/incoming_particular_probe_inputs.csv");names=split(rows[1],',')
out=open("data/raw/p4/incoming_particular_probe.csv","w")
println(out,"case,reference_slot,step,memory_re,memory_im,reference_memory,absolute_memory_error,log_A_re,log_A_im,leading_roundoff_defect,initial_constraint_N1600,regular_Z_scri_re,regular_Z_scri_im,elapsed_seconds")
for row in rows[2:end],h in (.1,.05)
    p=Dict(zip(names,split(row,',')));started=time()
    packet(side)=D.P4PacketProfile.InputPacket(parse(Int,p[side*"_ell"]),parse(Float64,p[side*"_omega"]),parse(Float64,p[side*"_A"]);width=parse(Float64,p["width"]))
    left=D.InitialData(packet("left");order=3,primitive_step=h/2);right=D.InitialData(packet("right");order=3,primitive_step=h/2)
    terms=IS.load_terms(p["inventory"],4;expected_sha256=p["inventory_sha256"])
    model=IS.SourceModel(left,right,terms,parse(Int,p["ell_output"]);angular_factor=parse(Float64,p["angular_factor"]))
    data=IS.particular(model;step=h)
    u0=-6left.packet.width-20-2*(200+2log(99));grid=CE.ExteriorGrid(.005,1600,data.ell)
    fields=[IS.IP.field(data,u0,q,.005) for q in grid.q];Z=[a.regular_W for a in fields];exact=[a.phi for a in fields];recovered=similar(exact)
    CE.recover!(recovered,Z,grid,exact[end];log_coefficient=data.log_coefficient)
    constraint=maximum(abs.(recovered-exact));limit=first(fields).regular_W
    err=setprecision(BigFloat,256) do
        abs(Complex{BigFloat}(data.memory)-parse(BigFloat,p["source_memory_reference"]))
    end
    println(out,join((p["case"],p["reference_slot"],h,real(data.memory),imag(data.memory),p["source_memory_reference"],err,real(data.log_coefficient),imag(data.log_coefficient),data.leading_roundoff_defect,constraint,real(limit),imag(limit),time()-started),','));flush(out)
    println("case=",p["case"]," ref=",p["reference_slot"]," h=",h," |memory_error|=",err," initial_constraint=",constraint);flush(stdout)
end
close(out)
