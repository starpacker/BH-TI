# Registered FINITE INITIAL diagnostic, never a bulk GR packet or residue.
include("p4_incoming_memory.jl")
include("p4_characteristic_exterior.jl")
using SHA,LinearAlgebra
const IM=P4IncomingMemory
const IS=IM.IS
const CE=P4CharacteristicExterior
function readcsv(path)
    lines=readlines(path);names=split(lines[1],',')
    [Dict(zip(names,split(line,','))) for line in lines[2:end]]
end
length(ARGS)==3 || throw(ArgumentError("index profile output_prefix required"))
index=parse(Int,ARGS[1]);label=ARGS[2];prefix=ARGS[3]
index in 1:6 || throw(ArgumentError("unregistered input pair"))
for suffix in ("_result.csv","_initial.csv","_metadata.txt","_polynomial.csv")
    ispath(prefix*suffix) && throw(ArgumentError("existing initial-data attempt must be preserved"))
end
pairs=readcsv("data/raw/p4/incoming_particular_probe_inputs.csv");p=pairs[index]
p["case"] in ("packet_T2_generic","packet_T1_cancellation") && parse(Int,p["reference_slot"]) in 1:3 || throw(ArgumentError("unregistered physical input"))
profile=only(filter(x->x["label"]==label,readcsv("data/raw/p4/incoming_memory_profiles.csv")))
step=parse(Float64,profile["step"]);parent_step=parse(Float64,profile["parent_step"]);bits=parse(Int,profile["bits"]);N=parse(Int,profile["initial_order"]);Ne=parse(Int,profile["exterior_intervals"]);margin=parse(Float64,profile["initial_margin"])
4<=N<=6 && bits>=192 && Ne in (1600,3200,6400) || throw(ArgumentError("unregistered initial profile"))
inventory=only(filter(x->parse(Int,x["initial_order"])==N && x["ell1"]==p["left_ell"] && x["ell2"]==p["right_ell"] && x["ell_output"]==p["ell_output"],readcsv("data/raw/p4/incoming_memory_inventory_index.csv")))
started=time();packet(side)=IS.D.P4PacketProfile.InputPacket(parse(Int,p[side*"_ell"]),parse(Float64,p[side*"_omega"]),parse(Float64,p[side*"_A"]);width=parse(Float64,p["width"]))
left=IS.D.InitialData(packet("left");order=N-1,primitive_step=parent_step);right=IS.D.InitialData(packet("right");order=N-1,primitive_step=parent_step)
terms=IS.load_terms(inventory["source_file"],N;expected_sha256=inventory["source_sha256"])
model=IS.SourceModel(left,right,terms,parse(Int,p["ell_output"]);angular_factor=parse(Float64,p["angular_factor"]))
leading=IM.load_primitive(inventory["primitive_file"];expected_sha256=inventory["primitive_sha256"])
result=IM.initialize(model,leading;step=step,bits=bits,order=8);data=result.data;primitive=result.primitive
R=200.;qR=1/R;u0=-6left.packet.width-margin-2*(R+2log(R/2-1));grid=CE.ExteriorGrid(qR,Ne,data.ell)
fields=[IS.IP.field(data,u0,q,qR) for q in grid.q];Z=[f.regular_W for f in fields];Phi=[f.phi for f in fields];recovered=similar(Phi)
CE.recover!(recovered,Z,grid,Phi[end];log_coefficient=data.log_coefficient)
constraint=maximum(abs.(Phi-recovered));peak=maximum(abs,Phi)
native=only(filter(x->x["case"]==p["case"] && x["reference_slot"]==p["reference_slot"],readcsv("data/raw/p4/highprecision_native_memory/moments.csv")))
error_native,error_ideal,goal=setprecision(BigFloat,384) do
    m=Complex{BigFloat}(data.memory);ref=parse(BigFloat,native["native_memory"])
    abs(m-ref),abs(m-parse(BigFloat,native["ideal_memory"])),big"1e-27"+8BigFloat(eps(Float64))*abs(ref)
end
all(isfinite,Z) && all(isfinite,Phi) && all(isfinite,recovered) || error("nonfinite initial field diagnostic")
open(prefix*"_initial.csv","w") do out
    println(out,"q,Phi_re,Phi_im,regular_Z_re,regular_Z_im,recovered_Phi_re,recovered_Phi_im,source_primitive_re,source_primitive_im")
    for (j,q) in enumerate(grid.q)
        source_primitive=if q==0;data.memory
        else
            v=u0+2/q+4log((1-2q)/(2q));states=IS.IP.sample(data,v)
            sum(states[N+n]*q^(n-1) for n in 1:N)
        end
        println(out,join((q,real(Phi[j]),imag(Phi[j]),real(Z[j]),imag(Z[j]),real(recovered[j]),imag(recovered[j]),real(source_primitive),imag(source_primitive)),','))
    end
end
open(prefix*"_polynomial.csv","w") do out
    println(out,"representation,component,power,re,im")
    for n in 1:size(data.absolute_Q,1),k in 1:size(data.absolute_Q,2)
        z=data.absolute_Q[n,k];println(out,join(("canonical_Q_absolute_v",n,k-1,real(z),imag(z)),','))
    end
    for n in 1:size(data.late_delta,1),k in 1:size(data.late_delta,2)
        z=data.late_delta[n,k];println(out,join(("integrated_QP_delta_v",n,k-1,real(z),imag(z)),','))
    end
end
open(prefix*"_result.csv","w") do out
    println(out,"index,case,reference_slot,profile,step,parent_step,bits,initial_order,exterior_intervals,initial_margin,u0,memory_re,memory_im,native_memory,ideal_memory,absolute_native_error,absolute_ideal_error,native_error_goal,native_goal_pass,log_A_re,log_A_im,leading_roundoff_defect,initial_constraint,initial_peak,regular_Z_scri_re,regular_Z_scri_im,flux_terminal_re,flux_terminal_im,elapsed_seconds")
    println(out,join((index,p["case"],p["reference_slot"],label,step,parent_step,bits,N,Ne,margin,u0,real(data.memory),imag(data.memory),native["native_memory"],native["ideal_memory"],error_native,error_ideal,goal,error_native<=goal,real(data.log_coefficient),imag(data.log_coefficient),data.leading_roundoff_defect,constraint,peak,real(Z[1]),imag(Z[1]),real(primitive.flux.values_big[end]),imag(primitive.flux.values_big[end]),time()-started),','))
end
open(prefix*"_metadata.txt","w") do out
    println(out,"status=EXECUTED_FINITE_INITIAL_HIERARCHY_NOT_BULK_GR_OR_CORNER_CERTIFICATE")
    println(out,"index=",index," case=",p["case"]," reference_slot=",p["reference_slot"]," profile=",label)
    println(out,"N=",N," step=",step," parent_step=",parent_step," bits=",bits," intervals=",Ne," margin=",margin)
    println(out,"primitive=exact_complete_source_flux_plus_local; every_RK_stage_constrained=true; endpoint_fit=false")
    println(out,"full_GR_corner_certified=false; quadratic_packet_evolved=false; P4_5_pass=false; rigorous_interval=false")
    println(out,"sample_uses_integrated_late_delta; field_uses_canonical_absolute_Q; coefficient_defect_is_not_field_bound")
    println(out,"source=",inventory["source_file"]," sha256=",inventory["source_sha256"])
    println(out,"primitive_inventory=",inventory["primitive_file"]," sha256=",inventory["primitive_sha256"])
    println(out,"native_goal_pass=",error_native<=goal," initial_constraint=",constraint)
end
println("index=",index," profile=",label," memory=",data.memory," native_error=",error_native," native_goal_pass=",error_native<=goal," initial_constraint=",constraint)
