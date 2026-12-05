# Actual complete real-frequency scattering; no contour/residue identity input.
using SHA
const VENDOR=normpath(joinpath(@__DIR__,"../../external/BlackHoleNonlinearities.jl"))
realpath(get(ENV,"BHN_ROOT",VENDOR))==realpath(VENDOR) || error("foreign vendor override")
include("p4_production.jl")
function p5_absorption(profile_path,prefix)
    lines=readlines(profile_path);length(lines)==2 || error("one registered profile required")
    p=Dict(zip(split(lines[1],','),split(lines[2],',')));protocol=p["protocol"]
    protocol in ("EEE","BBE","EBB","BEB") || error("even-l odd-axial parity zero is analytic, not a source solve")
    get(ENV,"P5_PREREGISTERED","")=="129dd04e8d224dac4bb8b8831b17540f6f5eeb02" || error("committed preregistration required")
    any(ispath(prefix*s) for s in ("_metadata.txt","_linear.csv","_cyclic.csv","_phases.csv")) && error("preserve earlier/partial output")
    a=parse(Float64,p["omega1"]);b=parse(Float64,p["omega2"]);ws=(a,b,-a-b);ells=(2,2,4);ms=(2,2,-4)
    modes=[(protocol[k],ells[k],ms[k],ws[k]) for k in 1:3]
    R=parse(Float64,p["radius"]);tol=parse(Float64,p["tolerance"]);oo=parse(Int,p["order"]);h=parse(Int,p["horizon_exponent"]);sh=parse(Int,p["source_horizon_exponent"])
    linearR=Dict{Tuple{Int,Char},ComplexF64}()
    open(prefix*"_linear.csv","w") do io
        println(io,"mode,ell,m,omega,parity,Ain_re,Ain_im,Aout_re,Aout_im,R_re,R_im,T,flux_balance_abs")
        for k in 1:3,parity in ('E','B')
            name=parity=='E' ? "even" : "odd"
            sol=linear_sol(ells[k],ws[k],name,h,R,"verne",tol,tol);ain,aout=extract_amps(sol,ws[k],R,name)
            refl=(parity=='E' ? 1 : -1)*aout/ain;trans=1/abs2(ain);linearR[(k,parity)]=refl
            println(io,join((k,ells[k],ms[k],ws[k],parity,real(ain),imag(ain),real(aout),imag(aout),real(refl),imag(refl),trans,abs(abs2(refl)+trans-1)),','));flush(io)
        end
    end
    Cs=ComplexF64[];Bs=ComplexF64[]
    open(prefix*"_cyclic.csv","w") do io
        println(io,"cyclic,i,j,omega_i,omega_j,omega_k,B_re,B_im,Rk_re,Rk_im,C_re,C_im,Qin_re,Qin_im,finite_raw_re,finite_raw_im,finite_corrected_re,finite_corrected_im,Wronskian_error,npanel")
        for k in 1:3
            ij=filter(!=(k),1:3);i,j=ij
            z=p4_scatter(modes[i],modes[j],ells[k],protocol[k];rmin=h,rmax=R,atol=tol,rtol=tol,quad_rmin=sh,quad_rtol=tol,oo,symmetry_factor=false,cfree=(c1m2=parse(Float64,p["c1m2"]),))
            C=-(-1)^ms[k]*z.R_at_negative_output*z.B;push!(Cs,C);push!(Bs,z.B);raw=z.raw
            println(io,join((k,i,j,ws[i],ws[j],ws[k],real(z.B),imag(z.B),real(z.R_at_negative_output),imag(z.R_at_negative_output),real(C),imag(C),real(raw.Qin),imag(raw.Qin),real(raw.total_raw),imag(raw.total_raw),real(raw.total),imag(raw.total),raw.wronskian_error,raw.npanel),','));flush(io)
            println("actual cyclic=",k," C=",C);flush(stdout)
        end
    end
    # Independent energy contraction of actual outgoing tone coefficients,
    # not a fit, phase template or a second Einstein solver/PDE.
    open(prefix*"_phases.csv","w") do io
        println(io,"phase_index,Phi,Kphase_re,Kphase_im,Gamma3_per_time_from_K,Gamma3_per_time_from_physical_contraction,absolute_difference")
        N=2048;period=200pi
        for phase in 0:15
            Phi=2pi*phase/16;phases=(0.,0.,Phi);mixed=0.
            for n in 0:N-1
                t=period*n/N;value=0im
                for k in 1:3
                    ij=filter(!=(k),1:3);i,j=ij
                    first=linearR[(k,protocol[k])]*exp(im*phases[k]-im*ws[k]*t)
                    second=2Bs[k]*exp(im*(phases[i]+phases[j])-im*(ws[i]+ws[j])*t)
                    value+=(-1)^ms[k]*first*second
                end
                mixed+=-real(value)/(8pi*N)
            end
            Kphase=sum(Cs)*exp(im*Phi);fromK=real(Kphase)/(4pi)
            println(io,join((phase,Phi,real(Kphase),imag(Kphase),fromK,mixed,abs(fromK-mixed)),','))
        end
    end
    open(prefix*"_metadata.txt","w") do io
        println(io,"status=ACTUAL_MONOCHROMATIC_FULL_CYCLIC_SCATTERING_NOT_FINITE_PACKET_OR_GATE_PASS")
        println(io,"pair=",p["pair"]," protocol=",protocol," preregistration=",ENV["P5_PREREGISTERED"]," profile=",p)
        println(io,"Gamma3_per_time=Re(K*exp(iPhi))/(4pi) for unit complex physical-news tone amplitudes plus exact real partners; not finite-energy A3")
        println(io,"independent_contraction=repeatedly_integrated_actual_linear_news_times_actual_mixed_second_order_news; same_field_equations_not_independent_PDE")
        println(io,"BBB=ANALYTIC_SELECTION_RULE_ZERO_NOT_EXECUTED_NONLINEAR_SOURCE; linear_B_fields_executed=true")
        println(io,"physical_incoming_map=-i*omega*g_l; physical_outgoing_B_map=+i*omega*g_l; no_fitted_factor=true")
        for file in readdir(joinpath(VENDOR,"jl/generated"));endswith(file,".jl") && println(io,file,"_sha256=",bytes2hex(sha256(read(joinpath(VENDOR,"jl/generated",file)))));end
        println(io,"Julia=",VERSION," complete_cyclic=true both_difference_feedbacks=true")
    end
end
abspath(PROGRAM_FILE)==abspath(@__FILE__) && p5_absorption(ARGS[1],ARGS[2])
