# Independent physical second-order evolution candidate, not gate PASS.
include(joinpath(ENV["P5_CORE_SNAPSHOT"],"src/jl/p4_coupled_time_evolution.jl"))
include(joinpath(ENV["P5_CORE_SNAPSHOT"],"src/jl/p4_coupled_initial_data.jl"))
include(ENV["P5_COMPOSITE_MODULE"])
using SHA,Serialization
const C=P4CoupledTimeEvolution
const I=P4CoupledInitialData
exclusive(path)=Base.Filesystem.open(path,Base.JL_O_WRONLY|Base.JL_O_CREAT|Base.JL_O_EXCL,0o600)
function exclusive(f::Function,path)
    io=exclusive(path)
    try;f(io);finally;close(io);end
end
function run(case,label,prefix,profile_file="DISABLED_REQUIRE_ARCHIVED_REGISTERED_PROFILE")
    case=="A07_full_parent_sum" || error("unregistered physical packet")
    suffixes=("_claim.json",".log","_wave.csv","_initial.csv","_final.bin","_metadata.txt","_resources.json")
    # The authenticated launcher owns claim/log; protect every native output too.
    any(ispath(prefix*s) for s in suffixes[3:6]) && error("refusing existing or partial native attempt")
    isabspath(profile_file) && isfile(profile_file) || error("unregistered profile inventory")
    parallel=true
    rows=I.rows(profile_file);p=only(filter(r->r["label"]==label,rows))
    parallel && Threads.nthreads()!=parse(Int,p["threads"]) && error("native thread count differs from registered profile")
    number(n)=parse(Float64,p[n]);integer(n)=parse(Int,p[n])
    inner=number("inner");R=number("outer");dr=number("dr");Ne=integer("exterior_intervals");dt=number("dt")
    started=time();println("initializing case=",case," profile=",label);flush(stdout)
    data=P5CompositeInputs.build(case;input_path=ENV["P5_INPUT_PARAMETERS"],order=integer("initial_order"),parent_step=number("parent_step"),step=number("initial_step"),bits=integer("bits"))
    width=only(unique(x.packet.width for x in data.parents));t0=-R-6width-number("initial_margin");u0=t0+C.M.offset(R);stop=number("u_stop")-C.M.offset(R)
    u0+2C.M.xcoord(R+3dr)<-6width || error("past zero ghost seed is not supported")
    r=collect(range(inner,R;length=round(Int,(R-inner)/dr)+1));grid=C.CE.ExteriorGrid(1/R,Ne,2)
    Z=zeros(ComplexF64,length(grid.q),24);Phi=similar(Z);recovered=similar(Z);mem=zeros(ComplexF64,length(grid.q),3)
    for f in 1:24,j in eachindex(grid.q)
        value=I.exterior(data,u0,grid.q[j],f,1/R);Z[j,f]=value.regular_W;Phi[j,f]=value.phi
    end
    for k in 1:3,j in eachindex(grid.q);mem[j,k]=I.memory(data,u0,grid.q[j],k);end
    ells=vcat(repeat(data.ells;inner=7),data.ells)
    for f in 1:24
        g=C.CE.ExteriorGrid(1/R,Ne,ells[f]);C.CE.recover!(view(recovered,:,f),view(Z,:,f),g,0im;log_coefficient=data.log_coefficients[f])
    end
    initial_constraint=maximum(abs.(recovered-Phi);dims=1)
    exclusive(prefix*"_initial.csv") do io
        println(io,"q,field,Phi_re,Phi_im,Z_re,Z_im,recovered_re,recovered_im,memory_re,memory_im")
        for f in 1:24,j in eachindex(grid.q)
            m=f<=21 ? 0im : mem[j,f-21]
            println(io,join((grid.q[j],f,real(Phi[j,f]),imag(Phi[j,f]),real(Z[j,f]),imag(Z[j,f]),real(recovered[j,f]),imag(recovered[j,f]),real(m),imag(m)),','))
        end
    end
    index=I.rows("data/raw/p4/complete_time_source_index.csv")
    function table(domain,k)
        i,j=C.PAIRS[k];angle=(data.ells[i],data.ells[j],data.ells[k])
        row=only(filter(x->x["domain"]==domain && Tuple(parse.(Int,[x["ell1"],x["ell2"],x["ell_output"]]))==angle,index))
        inventory=C.CS.load_inventory(joinpath(I.ROOT,row["file"]);expected_sha256=row["sha256"])
        C.CS.SourceTable(inventory,domain=="KS" ? r : grid.q;angular_factor=data.angular_factors[k])
    end
    tk=[table("KS",k) for k in 1:3];te=[table("EXTERIOR",k) for k in 1:3]
    println("complete source tables ready elapsed=",time()-started," initial_constraint=",initial_constraint);flush(stdout)
    waveio=exclusive(prefix*"_wave.csv")
    names=["T","u"]
    for kind in ("parent_news","child_news","child_Phi","parent_PiChi0"),k in 1:3,part in ("re","im");push!(names,"$(kind)_$(k)_$(part)");end
    println(waveio,join(names,','));flush(waveio)
    function sample(step,T,u,s,diagnostics)
        values=Float64[T,u]
        for key in (:parent_news,:child_news,:child_Phi,:parent_PiChi0),v in getproperty(s,key);push!(values,real(v),imag(v));end
        println(waveio,join(values,','))
        if step%500==0
            flush(waveio);println("step=",step," u=",u," elapsed=",time()-started," maxfield=",diagnostics.maximum_field[]," join=",diagnostics.source_join);flush(stdout)
        end
    end
    result=try
        C.evolve((T,r,f)->(0im,0im,0im),(u,q,f)->Z[round(Int,q/grid.dq)+1,f],(u,r,f)->(0im,0im,0im),data.ells;
            inner,outer=R,dr,exterior_intervals=Ne,dt,tspan=(t0,stop),log_coefficients=data.log_coefficients,
            initial_memory_exterior=(u,q,k)->mem[round(Int,q/grid.dq)+1,k],tables_K=tk,tables_E=te,on_sample=sample,parallel)
    finally
        close(waveio)
    end
    exclusive(prefix*"_final.bin") do io;serialize(io,result);end
    exclusive(prefix*"_metadata.txt") do io
        println(io,"scope=",result.scope," case=",case," profile=",label)
        println(io,"Threads=",Threads.nthreads()," parallel_fields=",parallel)
        println(io,"steps=",result.steps," elapsed_seconds=",time()-started," Julia=",VERSION," MPFR=",Base.MPFR.version())
        println(io,"initial_constraint=",initial_constraint," log_coefficients=",data.log_coefficients)
        for key in propertynames(result.diagnostics);println(io,key,"=",getproperty(result.diagnostics,key));end
        println(io,"no_frequency_scattered_output_input=true exact_corner_claimed=false no_gate_pass_claimed=true")
    end
    println("completed ",case," ",label," steps=",result.steps," elapsed=",time()-started);flush(stdout)
end
length(ARGS)==4 || error("usage: case profile output_prefix [registered_profile_inventory]")
run(ARGS...)
