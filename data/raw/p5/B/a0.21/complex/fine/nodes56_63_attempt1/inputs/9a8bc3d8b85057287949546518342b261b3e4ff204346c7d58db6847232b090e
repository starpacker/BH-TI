"""24-field matched time evolution with the COMPLETE quadratic EEE source.

Three parent primitives and their six constrained time jets are homogeneous
waves; three children and all causal source/filter histories evolve jointly.
Candidate physical evolution is not a P4.5 acceptance statement.
"""
module P4CoupledTimeEvolution
include("p4_matched_evolution.jl")
include("p4_complete_time_source.jl")
const M=P4MatchedEvolution
const KS=M.KS
const CE=M.CE
const CH=M.CH
const CS=P4CompleteTimeSource
field(parent,jet)=7(parent-1)+jet+1
const PAIRS=((2,3),(1,3),(1,2))
struct State
    wave::Array{ComplexF64,3}
    exterior::Matrix{ComplexF64}
    filter::Matrix{ComplexF64}
    zeta::Matrix{ComplexF64}
    memory_K::Matrix{ComplexF64}
    memory_E::Matrix{ComplexF64}
end
arrays(s::State)=(s.wave,s.exterior,s.filter,s.zeta,s.memory_K,s.memory_E)
blank(s::State)=State((similar(a) for a in arrays(s))...)
function foreach_field(fn,indices,parallel)
    if parallel && Threads.nthreads()>1
        Threads.@threads for k in eachindex(indices)
            fn(indices[k])
        end
    else
        for k in indices;fn(k);end
    end
    nothing
end
function stage!(out,base,k,h)
    for (d,a,b) in zip(arrays(out),arrays(base),arrays(k));@. d=a+h*b;end
end
function update!(base,k1,k2,k3,k4,h)
    for (a,b,c,d,e) in zip(arrays(base),arrays(k1),arrays(k2),arrays(k3),arrays(k4));@. a=a+(h/6)*(b+2c+2d+e);end
end
function evolve(initial_wave,initial_exterior,history_value,parent_ells;
                inner,outer,dr,exterior_intervals,dt,tspan,log_coefficients=zeros(ComplexF64,24),
                initial_memory_exterior=(u,q,k)->0im,tables_K=nothing,tables_E=nothing,
                physical_sources=true,forcing_KS=nothing,forcing_exterior=nothing,on_sample=nothing,parallel=false)
    length(parent_ells)==3 && all(l->l in (2,4),parent_ells) || throw(ArgumentError("three audited parent multipoles required"))
    length(log_coefficients)==24 && all(isfinite,log_coefficients) || throw(ArgumentError("all static source-derived counters required"))
    inner<2<outer && dr>0 && 0<dt<=.2dr || throw(ArgumentError("invalid coupled interior grid"))
    physical_sources && (!all(iszero,log_coefficients[1:21]) || forcing_KS!==nothing || forcing_exterior!==nothing) && throw(ArgumentError("physical parents have no free log/forcing data"))
    parallel isa Bool || throw(ArgumentError("parallel field execution must be explicitly boolean"))
    # Manufactured callbacks share scratch forcing arrays. Keep that branch
    # serial; the complete physical branch uses disjoint output columns.
    parallel=parallel && physical_sources
    N=round(Int,(outer-inner)/dr)+1;N>=8 && abs((N-1)*dr-(outer-inner))<1e-10 || throw(ArgumentError("inexact coupled endpoints"))
    t,stop=Float64.(tspan);stop>t || throw(ArgumentError("invalid coupled interval"))
    r=collect(range(Float64(inner),Float64(outer);length=N));g2=CE.ExteriorGrid(1/outer,exterior_intervals,2);g4=CE.ExteriorGrid(1/outer,exterior_intervals,4)
    q=g2.q;Q=length(q);ells=vcat(repeat(Int.(parent_ells);inner=7),Int.(parent_ells));grids=[l==2 ? g2 : g4 for l in ells]
    dt*maximum((1 .-2q).*q.^2/2)/g2.dq<=.5 || throw(ArgumentError("coupled exterior CFL exceeds validated domain"))
    A=ComplexF64.(log_coefficients);cR=(outer-2)/(outer+2);off=M.offset(outer);u0=t+off
    if physical_sources
        tables_K!==nothing && tables_E!==nothing && length(tables_K)==length(tables_E)==3 || throw(ArgumentError("complete coupled source tables missing"))
        for k in 1:3
            i,j=PAIRS[k];expected=(parent_ells[i],parent_ells[j],parent_ells[k])
            tables_K[k].inventory.domain==:KS && tables_E[k].inventory.domain==:EXTERIOR && tables_K[k].inventory.angles==tables_E[k].inventory.angles==expected || throw(ArgumentError("coupled source coordinates/angles mismatch"))
            tables_K[k].coordinates==r && tables_E[k].coordinates==q || throw(ArgumentError("coupled source tables on wrong grid"))
            tables_K[k].angular_factor==tables_E[k].angular_factor || throw(ArgumentError("coupled angular normalization mismatch"))
        end
    end
    state=State(zeros(ComplexF64,N,3,24),zeros(ComplexF64,Q,24),zeros(ComplexF64,N,21),zeros(ComplexF64,N,21),zeros(ComplexF64,N,3),zeros(ComplexF64,Q,3))
    for k in 1:24,j in 1:N;state.wave[j,:,k].=initial_wave(t,r[j],k);end
    for k in 1:24,j in 1:Q;state.exterior[j,k]=initial_exterior(u0,q[j],k);end
    for k in 1:3,j in 1:Q;state.memory_E[j,k]=initial_memory_exterior(u0,q[j],k);end
    physical_sources && any(state.memory_E[1,k]!=-A[21+k]/2 for k in 1:3) && throw(ArgumentError("initial source memory/counter mismatch"))
    rg=outer.+dr.*(1:3);qg=1 ./rg;delays=off.-M.offset.(rg)
    minimum(delays)>3dt || throw(ArgumentError("coupled ghost history lacks causal stage margin"))
    starts,weights=M.sampler(q,qg);capacity=ceil(Int,maximum(delays)/dt)+8;history=CH.History(216,capacity,u0-(capacity-1)*dt)
    record=zeros(ComplexF64,216);query=similar(record);px=zeros(ComplexF64,N+6,24);py=similar(px);Yr=zeros(ComplexF64,N,21)
    E=[prod((-a-j)/(k-j) for j in 0:5 if j!=k) for a in 1:3,k in 0:5]
    Phi=zeros(ComplexF64,Q,24);Pi=similar(Phi);accepted_dw=similar(Phi)
    parent_K=[zeros(ComplexF64,N,28) for k in 1:3];parent_E=[zeros(ComplexF64,Q,28) for k in 1:3]
    C0K=zeros(ComplexF64,N,3);C1K=similar(C0K);C0E=zeros(ComplexF64,Q,3);C1E=similar(C0E);fill!(C1K,0);fill!(C1E,0)
    SK=similar(C0K);SE=similar(C0E);zeroE=zeros(ComplexF64,Q);forceK=zeros(ComplexF64,N);forceE=copy(zeroE)
    diagnostics=(timejet_K=zeros(3,6),timejet_K_scale=zeros(3,6),timejet_E=zeros(3,6),timejet_E_scale=zeros(3,6),auxiliary=zeros(3,7),auxiliary_scale=zeros(3,7),source_join=zeros(3),source_join_scale=zeros(3),maximum_field=Ref(0.))
    function project!(s)
        for k in 1:24;s.wave[end,2,k]=-cR*s.exterior[end,k]/outer^2;end
    end
    function pad!(s,time)
        @views px[4:N+3,:].=s.wave[:,2,:];@views py[4:N+3,:].=s.wave[:,3,:]
        for k in 1:24,a in 1:3
            px[4-a,k]=sum(E[a,j]*s.wave[j,2,k] for j in 1:6);py[4-a,k]=sum(E[a,j]*s.wave[j,3,k] for j in 1:6)
        end
        for a in 1:3
            CH.sample!(query,history,time+off-delays[a])
            for k in 1:24;px[N+3+a,k]=query[9(k-1)+3a-1];py[N+3+a,k]=query[9(k-1)+3a];end
        end
    end
    function fill_exterior_parents!(s)
        for p in 1:3,k in 0:6
            f=field(p,k)
            @inbounds for j in 1:Q
                parent_E[p][j,CS.slot(0,k)]=Phi[j,f]
                k<6 && (parent_E[p][j,CS.slot(1,k)]=-q[j]^2*s.exterior[j,f]-Phi[j,field(p,k+1)]/(1-2q[j]))
            end
        end
    end
    function exterior_rhs!(dw,s,time)
        foreach_field(1:21,parallel) do f
            source=zeroE
            if forcing_exterior!==nothing
                for j in 1:Q;forceE[j]=forcing_exterior(time+off,q[j],f);end
                source=forceE
            end
            CE.rhs!(view(dw,:,f),view(s.exterior,:,f),view(Phi,:,f),grids[f],s.wave[end,1,f],source;log_coefficient=A[f])
        end
        if physical_sources
            fill_exterior_parents!(s)
            foreach_field(1:3,parallel) do k
                i,j=PAIRS[k];CS.evaluate!(view(C0E,:,k),view(C1E,:,k),tables_E[k],parent_E[i],parent_E[j])
            end
        else;fill!(C0E,0);fill!(C1E,0);end
        foreach_field(1:3,parallel) do k
            f=21+k;@views @. SE[:,k]=C0E[:,k]+s.memory_E[:,k]
            if forcing_exterior!==nothing
                for j in 1:Q;SE[j,k]+=forcing_exterior(time+off,q[j],f);end
            end
            CE.rhs!(view(dw,:,f),view(s.exterior,:,f),view(Phi,:,f),grids[f],s.wave[end,1,f],view(SE,:,k);log_coefficient=A[f])
        end
    end
    function rhs!(out,s,time,measure=false)
        project!(s);pad!(s,time)
        foreach_field(1:21,parallel) do f
            source=nothing
            if forcing_KS!==nothing
                for j in 1:N;forceK[j]=forcing_KS(time,r[j],f);end
                source=forceK
            end
            KS.grid_rhs!(view(out.wave,:,:,f),view(s.wave,:,:,f),r,dr,ells[f],view(px,:,f),view(py,:,f);source,Yr=view(Yr,:,f))
            for j in 1:N
                out.filter[j,f]=(s.wave[j,1,f]-s.filter[j,f])/4
                out.zeta[j,f]=KS.parent_G(s.wave[j,1,f],s.wave[j,3,f],Yr[j,f],r[j],ells[f])/2-s.zeta[j,f]/4
            end
        end
        exterior_rhs!(out.exterior,s,time)
        if physical_sources
            for p in 1:3,k in 0:6
                f=field(p,k)
                @inbounds for j in 1:N
                    parent_K[p][j,CS.slot(0,k)]=s.wave[j,1,f]
                    parent_K[p][j,CS.slot(0,k,1)]=s.filter[j,f]
                    parent_K[p][j,CS.slot(1,k)]=s.zeta[j,f]
                end
            end
            foreach_field(1:3,parallel) do k
                i,j=PAIRS[k];CS.evaluate!(view(C0K,:,k),view(C1K,:,k),tables_K[k],parent_K[i],parent_K[j])
            end
        else;fill!(C0K,0);fill!(C1K,0);end
        foreach_field(1:3,parallel) do k
            f=21+k;@views @. SK[:,k]=C0K[:,k]+s.memory_K[:,k]
            if forcing_KS!==nothing
                for j in 1:N;SK[j,k]+=forcing_KS(time,r[j],f);end
            end
            KS.grid_rhs!(view(out.wave,:,:,f),view(s.wave,:,:,f),r,dr,ells[f],view(px,:,f),view(py,:,f);source=view(SK,:,k))
        end
        out.memory_K.=C1K;out.memory_E.=C1E;out.wave[end,2,:].=0
        if measure && physical_sources
            for p in 1:3,k in 0:6
                f=field(p,k);UH=parent_ells[p]==2 ? 27/28 : 121/28
                for j in 1:N
                    defect=(1-2/r[j])*s.zeta[j,f]+s.wave[j,3,f]+2UH*s.filter[j,f]
                    scale=abs((1-2/r[j])*s.zeta[j,f])+abs(s.wave[j,3,f])+abs(2UH*s.filter[j,f])
                    diagnostics.auxiliary[p,k+1]=max(diagnostics.auxiliary[p,k+1],abs(defect));diagnostics.auxiliary_scale[p,k+1]=max(diagnostics.auxiliary_scale[p,k+1],scale)
                    if k<6
                        diagnostics.timejet_K[p,k+1]=max(diagnostics.timejet_K[p,k+1],abs(out.wave[j,1,f]-s.wave[j,1,field(p,k+1)]))
                        diagnostics.timejet_K_scale[p,k+1]=max(diagnostics.timejet_K_scale[p,k+1],abs(s.wave[j,1,field(p,k+1)]))
                    end
                end
            end
            for k in 1:3
                diagnostics.source_join[k]=max(diagnostics.source_join[k],abs(SK[end,k]-q[end]^2*SE[end,k]))
                diagnostics.source_join_scale[k]=max(diagnostics.source_join_scale[k],abs(SK[end,k]),abs(q[end]^2*SE[end,k]))
            end
        end
    end
    function accepted_fields!(s,time)
        project!(s);exterior_rhs!(accepted_dw,s,time)
        foreach_field(1:24,parallel) do f
            piR=(s.wave[end,2,f]+cR*s.wave[end,3,f])/(1+cR)
            CE.recover!(view(Pi,:,f),view(accepted_dw,:,f),grids[f],piR)
            for a in 1:3
                first_index=starts[a];phi=sum(weights[a,k]*Phi[first_index+k-1,f] for k in 1:6);pi=sum(weights[a,k]*Pi[first_index+k-1,f] for k in 1:6);Z=sum(weights[a,k]*s.exterior[first_index+k-1,f] for k in 1:6)
                c=(rg[a]-2)/(rg[a]+2);q2W=CE.physical_q2W(qg[a],1/outer,Z,A[f]);pos=9(f-1)+3a
                record[pos-2]=phi;record[pos-1]=-c*q2W;record[pos]=(1+1/c)*pi+q2W
            end
        end
        if physical_sources
            for p in 1:3,k in 0:5,j in 1:Q
                f=field(p,k);next=Phi[j,field(p,k+1)]
                diagnostics.timejet_E[p,k+1]=max(diagnostics.timejet_E[p,k+1],abs(Pi[j,f]-next));diagnostics.timejet_E_scale[p,k+1]=max(diagnostics.timejet_E_scale[p,k+1],abs(next))
            end
        end
        pn=ntuple(p->sqrt((parent_ells[p]-1)*parent_ells[p]*(parent_ells[p]+1)*(parent_ells[p]+2)/2)*Phi[1,field(p,2)],3)
        cn=ntuple(p->sqrt((parent_ells[p]-1)*parent_ells[p]*(parent_ells[p]+1)*(parent_ells[p]+2)/2)*Pi[1,21+p],3)
        cp=ntuple(p->Phi[1,21+p],3);pp=ntuple(p->Pi[1,field(p,0)],3)
        (parent_news=pn,child_news=cn,child_Phi=cp,parent_PiChi0=pp)
    end
    for k in capacity-1:-1:1
        u=u0-k*dt
        for f in 1:24,a in 1:3;record[9(f-1)+3a-2:9(f-1)+3a].=history_value(u,rg[a],f);end
        CH.record!(history,u,record)
    end
    first=accepted_fields!(state,t);CH.record!(history,u0,record)
    times=Float64[t];parent_news=[first.parent_news];child_news=[first.child_news];child_Phi=[first.child_Phi];parent_PiChi0=[first.parent_PiChi0]
    on_sample===nothing || on_sample(0,t,t+off,first,diagnostics)
    stage=blank(state);k1=blank(state);k2=blank(state);k3=blank(state);k4=blank(state);steps=0
    while t<stop
        h=min(Float64(dt),stop-t)
        rhs!(k1,state,t,true);stage!(stage,state,k1,h/2)
        rhs!(k2,stage,t+h/2);stage!(stage,state,k2,h/2)
        rhs!(k3,stage,t+h/2);stage!(stage,state,k3,h)
        rhs!(k4,stage,t+h);update!(state,k1,k2,k3,k4,h)
        t+=h;steps+=1;sample=accepted_fields!(state,t);CH.record!(history,t+off,record)
        push!(times,t);push!(parent_news,sample.parent_news);push!(child_news,sample.child_news);push!(child_Phi,sample.child_Phi);push!(parent_PiChi0,sample.parent_PiChi0)
        diagnostics.maximum_field[]=max(diagnostics.maximum_field[],maximum(abs,@view state.wave[:,1,:]))
        all(a->all(isfinite,a),arrays(state)) || error("nonfinite coupled wave/source state")
        on_sample===nothing || on_sample(steps,t,t+off,sample,diagnostics)
    end
    scope=physical_sources ? "COMPLETE_SECOND_ORDER_EEE_CANDIDATE_NOT_VALIDATED" : "MANUFACTURED_COUPLED_OPERATOR_NOT_GR_PACKET"
    (r=r,q=q,state=state,Phi=copy(Phi),time=t,steps=steps,times=times,parent_news=parent_news,child_news=child_news,child_Phi=child_Phi,parent_PiChi0=parent_PiChi0,diagnostics=diagnostics,scope=scope)
end
end
