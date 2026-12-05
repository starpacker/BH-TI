# Registered physical LINEAR probe of the matched complete exterior operator.
include("p4_matched_evolution.jl")
include("p4_incoming_null_data.jl")
using SHA
const M=P4MatchedEvolution
const D=P4IncomingNullData
function run(case,label,slot)
    (case,slot) in (("packet_T2_generic",3),("packet_T1_cancellation",1)) || error("unregistered matched linear probe")
    profiles=Dict("coarse"=>(1.5,200.,.5,1600,.1,4,.025,20.,400.),
                  "medium"=>(1.5,200.,.25,3200,.05,4,.025,20.,400.),
                  "fine"=>(1.5,200.,.125,6400,.025,4,.025,20.,400.),
                  "initial_order5"=>(1.5,200.,.125,6400,.025,5,.025,20.,400.),
                  "initial_order6"=>(1.5,200.,.125,6400,.025,6,.025,20.,400.),
                  "initial_margin60"=>(1.5,200.,.125,6400,.025,4,.025,60.,400.),
                  "primitive_half"=>(1.5,200.,.125,6400,.025,4,.0125,20.,400.),
                  "time_extended"=>(1.5,200.,.125,6400,.025,4,.025,20.,640.))
    haskey(profiles,label) || error("unregistered matched profile")
    root=normpath(joinpath(@__DIR__,"../.."));parameters="data/processed/p4/packet_input_parameters.csv"
    row=only([split(row,',') for row in readlines(joinpath(root,parameters))[2:end] if split(row,',')[1]==case && parse(Int,split(row,',')[2])==slot])
    ell=parse(Int,row[4]);omega=parse(Float64,row[6]);width=parse(Float64,row[7]);A=parse(Float64,row[8])
    packet=D.P4PacketProfile.InputPacket(ell,omega,A;width)
    inner,R,dr,Ne,dt,order,primitive_step,margin,ustop=profiles[label]
    t0=-R-6width-margin;u0=t0+M.offset(R);stop=ustop-M.offset(R)
    u0+2M.xcoord(R+3dr)<-6width || error("zero ghost seed is not justified by physical support")
    data=D.InitialData(packet;order,primitive_step)
    grid=M.CE.ExteriorGrid(1/R,Ne,ell)
    Winit=ComplexF64[];Phiinit=ComplexF64[]
    for q in grid.q
        phi,w=D.field(data,u0,q);push!(Phiinit,phi);push!(Winit,w)
    end
    recovered=similar(Winit);M.CE.recover!(recovered,Winit,grid,0im)
    initial_constraint=maximum(abs.(recovered-Phiinit))
    Wcallback(u,q)=Winit[round(Int,q/grid.dq)+1]
    started=time()
    result=M.evolve((T,r)->(0im,0im,0im),Wcallback,(u,r)->(0im,0im,0im),nothing,nothing,ell;
        inner,outer=R,dr,exterior_intervals=Ne,dt,tspan=(t0,stop),evidence_scope="INDEPENDENT_MATCHED_LINEAR_NOT_QUADRATIC")
    prefix=joinpath(root,"data/raw/p4/matched_packet_$(case)_slot$(slot)_$(label)")
    open(prefix*"_wave.csv","w") do io
        println(io,"T,u,Gchi_re,Gchi_im,Gchiprime_re,Gchiprime_im")
        for (t,G,Gp) in zip(result.times,result.G0,result.G0prime)
            println(io,join((t,t+result.retarded_offset,real(G),imag(G),real(Gp),imag(Gp)),','))
        end
    end
    open(prefix*"_initial.csv","w") do io
        println(io,"q,Phi_in_re,Phi_in_im,Z_re,Z_im,Phi_recovered_re,Phi_recovered_im")
        for j in eachindex(grid.q)
            println(io,join((grid.q[j],real(Phiinit[j]),imag(Phiinit[j]),real(Winit[j]),imag(Winit[j]),real(recovered[j]),imag(recovered[j])),','))
        end
    end
    open(prefix*"_exterior_final.csv","w") do io
        println(io,"q,Phi_re,Phi_im,Z_re,Z_im")
        for j in eachindex(result.q)
            println(io,join((result.q[j],real(result.exterior_Phi[j]),imag(result.exterior_Phi[j]),real(result.exterior_regular_W[j]),imag(result.exterior_regular_W[j])),','))
        end
    end
    open(prefix*"_metadata.txt","w") do io
        println(io,"status=EXECUTED_INDEPENDENT_MATCHED_LINEAR_NOT_QUADRATIC")
        println(io,"case=",case," slot=",slot," label=",label," ell=",ell," omega=",omega," A=",A," width=",width," g=",packet.g)
        println(io,"profile=",profiles[label]," steps=",result.steps," initial_constraint=",initial_constraint," maximum_field=",result.maximum_field," elapsed_seconds=",time()-started)
        println(io,"Julia=",VERSION," no_frequency_scattered_output_input=true no_quadratic_source_evolved=true")
        println(io,"physical_scri_endpoint_q=0 complete_linear_exterior=true finite_incoming_initial_series=true exact_full_GR_corner_data_claimed=false static_log_coefficient=0")
        for p in ("src/jl/p4_matched_evolution.jl","src/jl/p4_matched_packet_run.jl","src/jl/p4_incoming_null_data.jl","src/jl/p4_characteristic_exterior.jl","src/jl/p4_causal_ring.jl","src/jl/p4_ks_evolution.jl","src/jl/p4_time_boundary.jl","src/jl/p4_packet_profile.jl","configs/validation.yaml",parameters)
            println(io,p," sha256=",bytes2hex(sha256(read(joinpath(root,p)))))
        end
    end
    println("completed ",case," slot",slot," ",label," initial_constraint=",initial_constraint," steps=",result.steps," elapsed=",time()-started)
end
length(ARGS)==3 || error("usage: case profile slot")
run(ARGS[1],ARGS[2],parse(Int,ARGS[3]))
