# Full cyclic Einstein-source solver. Vendor bytes unchanged; PathB not imported.
include("p4_precision_source.jl")
include("p4_complex_fields.jl")
include("p4_laurent.jl")
include("p4_contour_schedule.jl")
using SHA
const CF=P4ComplexFields
const LS=P4Laurent
const CB=Complex{BigFloat}
function gauss_rule(n)
    nodes=BigFloat[];weights=BigFloat[]
    for j in 1:n
        x=cos(BigFloat(pi)*(BigFloat(j)-BigFloat(1)/4)/(BigFloat(n)+BigFloat(1)/2))
        derivative=zero(BigFloat)
        for iteration in 1:100
            p0=one(BigFloat);p1=x
            for k in 2:n;p0,p1=p1,((2k-1)*x*p1-(k-1)*p0)/k;end
            derivative=n*(x*p1-p0)/(x^2-1);dx=p1/derivative;x-=dx
            abs(dx)<16eps(BigFloat) && break
            iteration==100 && error("Legendre root not converged")
        end
        push!(nodes,x);push!(weights,2/((1-x^2)*derivative^2))
    end
    order=sortperm(nodes);nodes[order],weights[order]
end
function integrate_panels(fn,left,right,rule,panel)
    total=zero(CB);left=BigFloat(left);right=BigFloat(right);nodes,weights=rule
    while left<right
        endpoint=min(right,left+panel);mid=(left+endpoint)/2;half=(endpoint-left)/2
        for j in eachindex(nodes);total+=half*weights[j]*fn(mid+half*nodes[j]);end
        left=endpoint
    end
    total
end
atoh(l)=sqrt(BigFloat((l-1)*l*(l+1)*(l+2)))/2
function source_matrix(cf,angles,N)
    angles in ((2,2,4),(2,4,2),(4,2,2)) || error("no pinned raw-source infinity identity for these angular labels")
    P4PrecisionSource.source_hash()==P4PrecisionSource.PIN || error("source pin changed")
    LS.CAP[]=N+16;w=LS.Jet(Dict(1=>CB(1)));r=inv(w)
    raw=LS.Jet[];zero_error=zero(BigFloat)
    for (p1,d1,p2,d2) in ((1,0,1,0),(1,0,0,1),(0,1,1,0),(0,1,0,1))
        value=LS.cast(P4PrecisionSource.source_eee(cf,p1,d1,p2,d2,r))
        for (k,c) in value.terms
            k<2 && (zero_error=max(zero_error,abs(c)))
        end
        # Exact approved raw-basis identities prove all k<2 coefficients zero.
        # Their floating residual is retained as a diagnostic, not a proof.
        zero_error<BigFloat(10)^(-div(precision(BigFloat),4)) || error("arithmetic contradicts pinned exact source valuation")
        push!(raw,LS.Jet(Dict(k=>c for (k,c) in value.terms if k>=2),value.precision))
    end
    all(x->x.precision>N,raw) || error("insufficient tracked radial jet precision")
    raw,zero_error
end
function exterior_sectors(cf,angles,u,v,h1,h2,hout,N)
    raw,zerodefect=source_matrix(cf,angles,N);w=u+v;t=LS.Jet(Dict(1=>CB(1)));f=1-2t
    sectors=[]
    for so in (-1,1),s1 in (-1,1),s2 in (-1,1)
        p1=LS.polynomial(CF.outgoing_coeffs(s1*u,angles[1],N));p2=LS.polynomial(CF.outgoing_coeffs(s2*v,angles[2],N));po=LS.polynomial(CF.outgoing_coeffs(so*w,angles[3],N))
        derivative(p)=LS.Jet(Dict(k+1=>-k*c for (k,c) in p.terms if k!=0),min(p.precision+1,LS.INF))
        d1=derivative(p1)+s1*im*u*p1/f;d2=derivative(p2)+s2*im*v*p2/f
        src=raw[1]*p1*p2+raw[2]*p1*d2+raw[3]*d1*p2+raw[4]*d1*d2
        # Exact phase tags avoid a spurious near-zero tau from subtraction.
        tau=(so+s1)*u+(so+s2)*v
        binomial=CB[1]
        for k in 1:N;push!(binomial,binomial[end]*(2im*tau-k+1)/k*(-2));end
        jet=po*src/f*LS.Jet(Dict(k-1=>c for (k,c) in enumerate(binomial)),N+1)
        jet.precision>=N+1 || error("insufficient exterior expansion precision")
        weight=(so==1 ? hout.Aout : hout.Ain)*(s1==1 ? h1.Aout : h1.Ain)*(s2==1 ? h2.Aout : h2.Ain)
        push!(sectors,(signs=(so,s1,s2),tau=tau,weight=weight,coefficients=Dict(k=>c for (k,c) in jet.terms if 2<=k<=N)))
    end
    sectors,zerodefect
end
function kernel_point(io,tailio,node,s,spec,outcache;cfree_c1m2=0,scales=(CB(1),CB(1),CB(1)),swap_inputs=false)
    a=CB(parse(BigFloat,".25"));ws=(a,s-a,-s);ells=(2,2,4);ms=(2,2,-4)
    R=BigFloat(spec.R);T=BigFloat(spec.T);hom=Dict{Tuple{Int,CB},Any}();start=time()
    for (index,(l,z)) in enumerate(zip(ells,ws)),zz in (z,-z)
        get!(hom,CF.frequency_key(l,zz)) do
            h=CF.homogeneous(zz,l;R,T,order=spec.order,asymN=spec.asymN,horN=spec.horN,cache=outcache)
            scale=scales[index]
            if scale==1
                h
            else
                iszero(scale) && error("homogeneous scale must be nonzero")
                merge(h,(field=r->scale.*h.field(r),D=scale*h.D,Ain=scale*h.Ain,Aout=scale*h.Aout,
                         hor_max_final_term=abs(scale)*h.hor_max_final_term))
            end
        end
    end
    println("point ",node," canonical fields done, seconds=",time()-start);flush(stdout)
    rule=gauss_rule(spec.quad);epsh=parse(BigFloat,spec.epsh);panel=BigFloat(spec.panel)
    for k in 1:3
        ij=filter(!=(k),1:3);swap_inputs && reverse!(ij)
        i,j=ij;u=ws[i];v=ws[j];w=u+v;angles=(ells[i],ells[j],ells[k])
        iseven(sum(angles)) || error("forbidden EEE parity")
        abs(ms[i]+ms[j])<=ells[k] || error("invalid angular source projection")
        cf=iszero(cfree_c1m2) ? P4PrecisionSource.coefficients_eee(angles...,ms[i],ms[j],u,v) :
            P4PrecisionSource.coefficients_eee(angles...,ms[i],ms[j],u,v;c1m2=cfree_c1m2)
        h1=hom[CF.frequency_key(ells[i],u)];h2=hom[CF.frequency_key(ells[j],v)];hout=hom[CF.frequency_key(ells[k],w)]
        sgn=iseven(ms[i]+ms[j]) ? 1 : -1
        function horizon(logy)
            y=exp(logy);r=CB(2+y);f=y/r;n1,p1=h1.field(r);n2,p2=h2.field(r);no,_=hout.field(r)
            src=sgn*P4PrecisionSource.source_eee(cf,n1,(p1-im*u*n1)/f,n2,(p2-im*v*n2)/f,r)
            no*src*exp(-2im*w*CF.tortoise(r))*r
        end
        ih=integrate_panels(horizon,log(epsh),log(BigFloat(1)/8),rule,panel)
        small=horizon(log(epsh))/(1-4im*w)
        small_check=horizon(log(epsh/10))/(1-4im*w)
        endpoint_consistency=abs(small-exp((1-4im*w)*log(BigFloat(10)))*small_check)
        function radial(rx)
            r=CB(rx);f=1-2/r;n1,p1=h1.field(r);n2,p2=h2.field(r);no,_=hout.field(r)
            no*sgn*P4PrecisionSource.source_eee(cf,n1,(p1-im*u*n1)/f,n2,(p2-im*v*n2)/f,r)*exp(-2im*w*CF.tortoise(r))/f
        end
        integral=ih+small+integrate_panels(radial,BigFloat(17)/8,R,rule,panel)
        sectors,zerodefect=exterior_sectors(cf,angles,u,v,h1,h2,hout,spec.tailN)
        for sector in sectors
            so,s1,s2=sector.signs
            for n in 2:spec.tailN
                c=sgn*get(sector.coefficients,n,zero(CB))
                println(tailio,join((node,k,so,s1,s2,real(sector.tau),imag(sector.tau),real(sector.weight),imag(sector.weight),n,real(c),imag(c)),','))
            end
        end
        flush(tailio)
        href=hom[CF.frequency_key(ells[k],ws[k])]
        reflection=href.Aout/href.Ain
        factor=atoh(ells[k])/(atoh(ells[i])*atoh(ells[j]))
        Werror=maximum(abs(z.basis_W-2im*zz) for ((ll,zz),z) in hom)
        fieldterm=maximum(z.hor_max_final_term for z in values(hom))
        println(io,join((node,k,real(s),imag(s),real(u),imag(u),real(v),imag(v),real(w),imag(w),
            real(integral),imag(integral),real(small),imag(small),endpoint_consistency,
            real(hout.D),imag(hout.D),real(h1.Ain),imag(h1.Ain),real(h2.Ain),imag(h2.Ain),
            real(reflection),imag(reflection),factor,Werror,fieldterm,zerodefect,time()-start),','));flush(io)
        println("point ",node," cyclic ",k," finite=",integral," D=",hout.D," seconds=",time()-start);flush(stdout)
    end
end
function main(label;first_node=0,last_node=nothing)
    profiles=Dict("coarse"=>(bits=256,R=40,T=100,order=70,asymN=70,horN=260,tailN=16,quad=16,panel=2,epsh="1e-8",nodes=16),
                  "medium"=>(bits=384,R=60,T=120,order=75,asymN=80,horN=280,tailN=24,quad=24,panel=1,epsh="1e-10",nodes=32),
                  "fine"=>(bits=512,R=80,T=160,order=80,asymN=100,horN=320,tailN=32,quad=32,panel=1,epsh="1e-12",nodes=64),
                  "boundary"=>(bits=512,R=100,T=200,order=80,asymN=100,horN=320,tailN=32,quad=32,panel=1,epsh="1e-12",nodes=64))
    point_control=label in ("regulator","rescaling","exchange")
    spec=profiles[label in ("probe","real_T2") ? "coarse" : point_control ? "fine" : label]
    setprecision(BigFloat,spec.bits);q=CF.frozen_center();rho=parse(BigFloat,"5e-25");nodes=label in ("probe","real_T2") || point_control ? 1 : spec.nodes
    cfree_c1m2=label=="regulator" ? BigFloat(1) : 0
    scales=label=="rescaling" ? (CB(parse(BigFloat,"1.3"),parse(BigFloat,".2")),CB(parse(BigFloat,"-.7"),parse(BigFloat,".4")),CB(parse(BigFloat,".8"),parse(BigFloat,"-.3"))) : (CB(1),CB(1),CB(1))
    swap_inputs=label=="exchange"
    stop=last_node===nothing ? nodes : last_node
    window=P4ContourSchedule.node_window(nodes,first_node,stop)
    suffix=first_node==0 && stop==nodes ? "" : "_nodes$(first_node)_$(stop-1)"
    prefix=joinpath(@__DIR__,"../../data/raw/p4/complex_A_"*label*suffix);cache=Dict()
    open(prefix*"_metadata.txt","w") do meta
        println(meta,"status=NUMERICAL_COMPLETE_CYCLIC_EVALUATION_NOT_INTERVAL_CERTIFIED")
        println(meta,"source_sha256=",P4PrecisionSource.source_hash()," adapter_sha256=",bytes2hex(sha256(read(joinpath(@__DIR__,"p4_precision_source.jl")))))
        println(meta,"center=",q," contour_radius=",rho," a=.25 nodes=",nodes," spec=",spec)
        println(meta,"first_node=",first_node," stop_node_exclusive=",stop," global_node_count=",nodes)
        println(meta,"cfree_c1m2=",cfree_c1m2," homogeneous_scale_case=",label=="rescaling" ? "arbitrary_v1" : "unit"," parent_exchange=",swap_inputs)
        println(meta,"homogeneous_scales=",scales)
        println(meta,"arithmetic_provenance=",P4PrecisionSource.provenance())
        println(meta,"no_direct_residue_input=true no_target_identity_shortcut=true both_feedbacks=true all8_exterior_sectors=true")
    end
    open(prefix*"_channels.csv","w") do io
      open(prefix*"_tails.csv","w") do tailio
        println(io,"node,cyclic,s_re,s_im,u_re,u_im,v_re,v_im,w_re,w_im,finite_re,finite_im,horizon_leading_re,horizon_leading_im,horizon_consistency,D_re,D_im,Ain1_re,Ain1_im,Ain2_re,Ain2_im,R_re,R_im,atoh_ratio,Wronskian_error,field_final_term,structural_roundoff,seconds")
        println(tailio,"node,cyclic,signout,sign1,sign2,tau_re,tau_im,weight_re,weight_im,n,coefficient_re,coefficient_im")
        for j in window
            theta=2BigFloat(pi)*j/nodes;s=label=="real_T2" ? CB(parse(BigFloat,".6")) : q+rho*exp(im*theta)
            kernel_point(io,tailio,j,s,spec,cache;cfree_c1m2,scales,swap_inputs)
        end
      end
    end
end
abspath(PROGRAM_FILE)==abspath(@__FILE__) && main(ARGS[1];first_node=length(ARGS)>=2 ? parse(Int,ARGS[2]) : 0,last_node=length(ARGS)>=3 ? parse(Int,ARGS[3]) : nothing)
