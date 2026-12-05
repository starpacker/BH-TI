# Independent full real-frequency cyclic contraction of registered inputs.
using SHA
const VENDOR=normpath(joinpath(@__DIR__,"../../external/BlackHoleNonlinearities.jl"))
realpath(get(ENV,"BHN_ROOT",VENDOR))==realpath(VENDOR) || error("registered FD worker rejects a foreign vendor override")
const ACTUAL_SOURCE_SHA=bytes2hex(sha256(read(joinpath(VENDOR,"jl/generated/SourceEEE.jl"))))
ACTUAL_SOURCE_SHA=="f3e87b816478b8a540a6caf3668fb827cd205917623ff62be4f462c409045327" || error("actual runtime EEE source pin mismatch")
println("runtime_vendor=",VENDOR," SourceEEE_sha256=",ACTUAL_SOURCE_SHA);flush(stdout)
include("p4_production.jl")
const ROOT=normpath(joinpath(@__DIR__,"../.."))
function csvrows(path)
    lines=readlines(joinpath(ROOT,path));header=split(lines[1],',')
    [Dict(zip(header,split(row,','))) for row in lines[2:end] if !isempty(row)]
end
function endpoint_options(p,enabled)
    enabled || return NamedTuple()
    h=parse(Int,p["horizon_exponent"]);s=parse(Int,p["source_cutoff_exponent"])
    0<s<=h || error("source cutoff must not require linear extrapolation")
    (rmin=h,quad_rmin=s)
end
quad_order(p)=parse(Int,p[haskey(p,"quad_order") ? "quad_order" : "asymptotic_order"])
function endpoint_metadata(io,p,enabled)
    enabled && println(io,"horizon_exponent=",p["horizon_exponent"]," source_cutoff_exponent=",p["source_cutoff_exponent"]," quad_order=",p["quad_order"])
end
function run(case,label,prefix;bounded=false,endpoint=false)
    bounded && endpoint && error("choose exactly one FD profile family")
    case in ("packet_T2_generic","packet_T1_cancellation") || error("unregistered FD packet")
    any(ispath(prefix*s) for s in ("_nodes.csv","_metadata.txt")) && error("preserve partial FD output")
    profile_file=endpoint ? "configs/p4_packet_endpoint_fd_profiles.csv" : (bounded ? "configs/p4_packet_bounded_fd_profiles.csv" : "configs/p4_packet_fd_profiles.csv")
    p=only(filter(x->x["label"]==label,csvrows(profile_file)))
    options=endpoint_options(p,endpoint)
    n=parse(Int,p["order"]);stem=bounded ? "fd_bounded_grid" : "fd_grid";grid="data/raw/p4/$(stem)_$(case)_n$(n).csv";rows=csvrows(grid)
    length(rows)==n*n && all(x->x["case"]==case && parse(Int,x["order"])==n,rows) || error("registered compact-input grid mismatch")
    started=time();println("full-source FD packet case=",case," profile=",label," nodes=",n*n);flush(stdout)
    cs=zeros(ComplexF64,3);maxW=0.;io=open(prefix*"_nodes.csv","w")
    println(io,"case,profile,order,i,j,omega1,omega2,omega3,weight_re,weight_im,C1_re,C1_im,C2_re,C2_im,C3_re,C3_im,K_re,K_im,B1_re,B1_im,B2_re,B2_im,B3_re,B3_im,W_error1,W_error2,W_error3,panels1,panels2,panels3")
    try
        for (index,r) in enumerate(rows)
            ws=parse.(Float64,[r["omega1"],r["omega2"],r["omega3"]]);weight=complex(parse(Float64,r["weight_re"]),parse(Float64,r["weight_im"]))
            z=p4_cyclic([( 'E',2,2,ws[1]),('E',2,2,ws[2]),('E',4,-4,ws[3])];rmax=parse(Float64,p["rmax"]),rtol=parse(Float64,p["rtol"]),atol=parse(Float64,p["atol"]),quad_rtol=parse(Float64,p["quad_rtol"]),oo=quad_order(p),options...)
            cs.+=weight.*z.C;errors=[x.raw.wronskian_error for x in z.channels];maxW=max(maxW,maximum(errors))
            values=Any[case,label,n,parse(Int,r["i"]),parse(Int,r["j"]),ws...,real(weight),imag(weight)]
            for v in (z.C...,z.K,(x.B for x in z.channels)...);push!(values,real(v),imag(v));end
            append!(values,errors);append!(values,[x.raw.npanel for x in z.channels]);println(io,join(values,','));flush(io)
            println("node=",index,"/",n*n," elapsed=",time()-started," K=",z.K);flush(stdout)
        end
    finally;close(io);end
    open(prefix*"_metadata.txt","w") do f
        scope=endpoint ? "INDEPENDENT_FULL_SOURCE_FD_ENDPOINT_PACKET_NOT_TAIL_CERTIFICATE" : (bounded ? "INDEPENDENT_FULL_SOURCE_FD_BOUNDED_PACKET_NOT_TAIL_CERTIFICATE" : "INDEPENDENT_FULL_SOURCE_FD_PACKET_QUADRATURE_NOT_TAIL_CERTIFICATE")
        println(f,"scope=",scope," case=",case," profile=",label)
        endpoint_metadata(f,p,endpoint)
        println(f,"Gamma3=",real(sum(cs))/(4pi)," weighted_C=",cs," max_W_error=",maxW)
        println(f,"nodes=",n*n," elapsed_seconds=",time()-started," Julia=",VERSION," grid_sha256=",bytes2hex(sha256(read(joinpath(ROOT,grid)))))
        println(f,"full_compact_input_spectra=true no_TD_scattered_input=true unsampled_soft_spectral_remainder_bound=NOT_ESTABLISHED")
    end
    println("completed FD ",case," ",label," Gamma3=",real(sum(cs))/(4pi));flush(stdout)
end
function run_children(case,label,prefix;endpoint=false)
    case in ("packet_T2_generic","packet_T1_cancellation") || error("unregistered FD child packet")
    any(ispath(prefix*s) for s in ("_nodes.csv","_coefficients.csv","_metadata.txt")) && error("preserve partial child output")
    profile_file=endpoint ? "configs/p4_packet_endpoint_fd_profiles.csv" : "configs/p4_packet_fd_profiles.csv"
    p=only(filter(x->x["label"]==label,csvrows(profile_file)))
    options=endpoint_options(p,endpoint)
    n=parse(Int,p["order"]);grid="data/raw/p4/fd_child_grid_$(case)_n$(n).csv";rows=csvrows(grid)
    length(rows)==9n && all(x->x["case"]==case && parse(Int,x["order"])==n,rows) || error("registered child input grid mismatch")
    coefficients=Dict{Tuple{Int,Float64},ComplexF64}();counts=Dict{Tuple{Int,Float64},Int}();frequencies=Dict{Tuple{Int,Float64},Float64}()
    started=time();println("full-source FD children case=",case," profile=",label," nodes=",9n);flush(stdout)
    maxW=0.;io=open(prefix*"_nodes.csv","w")
    println(io,"case,profile,order,reference_slot,offset,node,omega1,omega2,output_frequency,weight_re,weight_im,B_re,B_im,contribution_re,contribution_im,Qin_re,Qin_im,ain1_re,ain1_im,ain2_re,ain2_im,ain_output_re,ain_output_im,overlap_re,overlap_im,overlap_raw_re,overlap_raw_im,W_error,panels")
    try
        for (index,r) in enumerate(rows)
            k=parse(Int,r["reference_slot"]);offset=parse(Float64,r["offset"]);key=(k,offset)
            k in 1:3 && offset in (-1/64,0.,1/64) || error("unregistered child output coefficient")
            w1=parse(Float64,r["omega1"]);w2=parse(Float64,r["omega2"]);s=parse(Float64,r["output_frequency"])
            abs(w1+w2-s)<1e-14 || error("child frequency closure failed")
            l1,m1,l2,m2,L=parse.(Int,[r["ell1"],r["m1"],r["ell2"],r["m2"],r["ell_output"]])
            L==(2,2,4)[k] && m1+m2==-((2,2,-4)[k]) || error("child angular closure failed")
            z=p4_scatter(('E',l1,m1,w1),('E',l2,m2,w2),L,'E';rmax=parse(Float64,p["rmax"]),rtol=parse(Float64,p["rtol"]),atol=parse(Float64,p["atol"]),quad_rtol=parse(Float64,p["quad_rtol"]),oo=quad_order(p),options...)
            weight=complex(parse(Float64,r["weight_re"]),parse(Float64,r["weight_im"]));value=2weight*z.B
            coefficients[key]=get(coefficients,key,0im)+value;counts[key]=get(counts,key,0)+1;frequencies[key]=s
            raw=z.raw;maxW=max(maxW,raw.wronskian_error)
            values=Any[case,label,n,k,offset,parse(Int,r["node"]),w1,w2,s,real(weight),imag(weight)]
            for v in (z.B,value,raw.Qin,raw.ain1,raw.ain2,raw.ain_hom,raw.total,raw.total_raw);push!(values,real(v),imag(v));end
            push!(values,raw.wronskian_error,raw.npanel);println(io,join(values,','));flush(io)
            println("child_node=",index,"/",9n," elapsed=",time()-started);flush(stdout)
        end
    finally;close(io);end
    length(coefficients)==9 && all(==(n),Base.values(counts)) || error("incomplete child quadrature")
    open(prefix*"_coefficients.csv","w") do f
        println(f,"case,profile,order,reference_slot,offset,output_frequency,n2_hat_re,n2_hat_im")
        for key in sort(collect(keys(coefficients)))
            v=coefficients[key];println(f,join((case,label,n,key...,frequencies[key],real(v),imag(v)),','))
        end
    end
    open(prefix*"_metadata.txt","w") do f
        scope=endpoint ? "INDEPENDENT_FULL_SOURCE_FD_ENDPOINT_CHILD_COEFFICIENTS_NOT_TAIL_CERTIFICATE" : "INDEPENDENT_FULL_SOURCE_FD_CHILD_COEFFICIENTS_NOT_TAIL_CERTIFICATE"
        println(f,"scope=",scope," case=",case," profile=",label)
        endpoint_metadata(f,p,endpoint)
        println(f,"nodes=",9n," coefficients=9 max_W_error=",maxW," elapsed_seconds=",time()-started," Julia=",VERSION)
        println(f,"grid_sha256=",bytes2hex(sha256(read(joinpath(ROOT,grid)))))
        println(f,"mixed_news_equals_2B=true full_compact_input_spectra=true unsampled_remainder_bound=NOT_ESTABLISHED")
    end
    println("completed FD children ",case," ",label);flush(stdout)
end
length(ARGS) in (3,4) || error("usage: case profile output_prefix [children|bounded|endpoint|endpoint_children]")
if length(ARGS)==3
    run(ARGS...)
else
    if ARGS[4]=="children"
        run_children(ARGS[1:3]...)
    elseif ARGS[4]=="bounded"
        run(ARGS[1:3]...;bounded=true)
    elseif ARGS[4]=="endpoint"
        run(ARGS[1:3]...;endpoint=true)
    elseif ARGS[4]=="endpoint_children"
        run_children(ARGS[1:3]...;endpoint=true)
    else
        error("unknown FD comparison operation")
    end
end
