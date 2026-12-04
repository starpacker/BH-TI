"""Registered linear physical packet worker; never a second-order benchmark."""
include("p4_linear_packet.jl")
using SHA
const LP=P4LinearPacket
function run(case,label,slot)
    case in ("packet_T2_generic","packet_T1_cancellation") || error("unregistered packet")
    1<=slot<=3 || error("unregistered slot")
    profiles=Dict("coarse"=>(1.5,200.,.5,.1,3,.025,400.),"medium"=>(1.5,200.,.25,.05,3,.025,400.),
      "fine"=>(1.5,200.,.125,.025,3,.025,400.),"boundary_outer"=>(1.5,400.,.125,.025,3,.025,400.),
      "boundary_inner"=>(1.25,200.,.125,.025,3,.025,400.),"order2"=>(1.5,200.,.125,.025,2,.025,400.),
      "order4"=>(1.5,200.,.125,.025,4,.025,400.),"primitive_fine"=>(1.5,200.,.125,.025,3,.0125,400.),
      "time_extended"=>(1.5,200.,.125,.025,3,.025,640.))
    haskey(profiles,label) || error("unregistered profile")
    root=normpath(joinpath(@__DIR__,"../.."));rows=readlines(joinpath(root,"data/processed/p4/packet_input_parameters.csv"))[2:end]
    row=only([split(row,',') for row in rows if split(row,',')[1]==case && parse(Int,split(row,',')[2])==slot])
    ell=parse(Int,row[4]);omega=parse(Float64,row[6]);width=parse(Float64,row[7]);A=parse(Float64,row[8])
    packet=LP.P4PacketProfile.InputPacket(ell,omega,A;width)
    inner,outer,dr,dt,order,input_step,u_stop=profiles[label]
    prefix=joinpath(root,"data/raw/p4/linear_packet_$(case)_slot$(slot)_$(label)")
    started=time();result=LP.evolve(packet;inner,outer,dr,dt,order,input_step,u_stop)
    open(prefix*"_wave.csv","w") do io
      println(io,"T,u,Gchi_re,Gchi_im,Gchiprime_re,Gchiprime_im")
      for (t,G,Gp) in zip(result.history.times,result.history.values,result.history.derivatives)
        println(io,join((t,t+result.retarded_offset,real(G[1]),imag(G[1]),real(Gp[1]),imag(Gp[1])),','))
      end
    end
    open(prefix*"_final.csv","w") do io
      println(io,"r,chi_re,chi_im,X_re,X_im,Y_re,Y_im")
      for (j,r) in enumerate(result.r)
        println(io,join((r,real(result.state[j,1]),imag(result.state[j,1]),real(result.state[j,2]),imag(result.state[j,2]),real(result.state[j,3]),imag(result.state[j,3])),','))
      end
    end
    open(prefix*"_metadata.txt","w") do io
      println(io,"status=EXECUTED_INDEPENDENT_LINEAR_PACKET_NOT_QUADRATIC_VALIDATION")
      println(io,"case=",case," slot=",slot," label=",label," ell=",ell," omega=",omega," A=",A," width=",width," g=",packet.g)
      println(io,"profile=",profiles[label]," steps=",result.steps," maximum_field=",result.maximum_field," elapsed_seconds=",time()-started)
      println(io,"coordinate=T=t+x-r physical_retarded_u=T+r-2x no_frequency_scattered_output_input=true")
      println(io,"finite_asymptotic_boundary=true causal_zero_past_primitives=true no_quadratic_source_evolved=true")
      for p in ("src/jl/p4_linear_packet.jl","src/jl/p4_linear_packet_run.jl","src/jl/p4_time_boundary.jl","src/jl/p4_packet_profile.jl","src/jl/p4_ks_evolution.jl","configs/validation.yaml","data/processed/p4/packet_input_parameters.csv")
       println(io,p," sha256=",bytes2hex(sha256(read(joinpath(root,p)))))
      end
    end
    println("completed ",case," slot",slot," ",label," steps=",result.steps," elapsed=",time()-started)
end
length(ARGS)==3 || error("usage: case profile slot")
run(ARGS[1],ARGS[2],parse(Int,ARGS[3]))
