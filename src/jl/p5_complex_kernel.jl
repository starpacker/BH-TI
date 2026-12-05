# Phase5 complete cyclic parameter extension, original Phase4 source unmodified.
# Numerical primitives and source/tail formulas reused unchanged; no PathB inputs.
include("p4_complex_kernel.jl")
include("p5_contour_geometry.jl")
function p5_kernel_point(io,tailio,node,s,spec,outcache,a;cfree_c1m2=0,scales=(CB(1),CB(1),CB(1)),swap_inputs=false)
    ws=(a,s-a,-s);ells=(2,2,4);ms=(2,2,-4)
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
        i,j,u,v,w=P5ContourGeometry.signed_channel(ws,k;exchange=swap_inputs)
        angles=(ells[i],ells[j],ells[k])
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
            real(reflection),imag(reflection),factor,Werror,fieldterm,zerodefect,abs(u+v-w),time()-start),','));flush(io)
        println("point ",node," cyclic ",k," finite=",integral," D=",hout.D," seconds=",time()-start);flush(stdout)
    end
end
function p5_main(a_label,label,profile_path,prefix,first_node,last_node)
    lines=readlines(profile_path);length(lines)==2 || error("exactly one registered worker profile required")
    row=Dict(zip(split(lines[1],','),split(lines[2],',')))
    spec=(bits=parse(Int,row["bits"]),R=parse(Int,row["R"]),T=parse(Int,row["T"]),order=parse(Int,row["order"]),asymN=parse(Int,row["asymN"]),horN=parse(Int,row["horN"]),tailN=parse(Int,row["tailN"]),quad=parse(Int,row["quad"]),panel=parse(Int,row["panel"]),epsh=row["epsh"],nodes=parse(Int,row["nodes"]))
    setprecision(BigFloat,spec.bits)
    a=CB(parse(BigFloat,a_label));a_label in ("0.21","0.23","0.25","0.27","0.29") || error("not frozen a")
    get(ENV,"P5_PREREGISTERED","")=="129dd04e8d224dac4bb8b8831b17540f6f5eeb02" || error("committed Phase5 authorization binding required")
    q=CF.frozen_center();rho=parse(BigFloat,"5e-25");window=P4ContourSchedule.node_window(spec.nodes,first_node,last_node)
    scales=ntuple(j->CB(parse(BigFloat,row["scale$(j)re"]),parse(BigFloat,row["scale$(j)im"])),3)
    cfree=parse(BigFloat,row["c1m2"]);swap=row["exchange"]=="true";cache=Dict()
    any(ispath(prefix*s) for s in ("_metadata.txt","_channels.csv","_tails.csv")) && error("preserve existing output including partial")
    open(prefix*"_metadata.txt","w") do meta
        println(meta,"status=NUMERICAL_COMPLETE_CYCLIC_EVALUATION_NOT_INTERVAL_CERTIFIED")
        println(meta,"source_sha256=",P4PrecisionSource.source_hash()," adapter_sha256=",bytes2hex(sha256(read(joinpath(@__DIR__,"p4_precision_source.jl")))))
        println(meta,"phase5_adapter_sha256=",bytes2hex(sha256(read(@__FILE__)))," preregistration=",ENV["P5_PREREGISTERED"])
        println(meta,"center=",q," contour_radius=",rho," a=",a_label," nodes=",spec.nodes," spec=",spec)
        println(meta,"first_node=",first_node," stop_node_exclusive=",last_node," global_node_count=",spec.nodes)
        println(meta,"cfree_c1m2=",cfree," homogeneous_scale_case=",label=="rescaling" ? "arbitrary_v1" : "unit"," parent_exchange=",swap)
        println(meta,"homogeneous_scales=",scales)
        println(meta,"arithmetic_provenance=",P4PrecisionSource.provenance())
        println(meta,"no_direct_residue_input=true no_target_identity_shortcut=true both_feedbacks=true all8_exterior_sectors=true")
    end
    open(prefix*"_channels.csv","w") do io
      open(prefix*"_tails.csv","w") do tailio
        println(io,"node,cyclic,s_re,s_im,u_re,u_im,v_re,v_im,w_re,w_im,finite_re,finite_im,horizon_leading_re,horizon_leading_im,horizon_consistency,D_re,D_im,Ain1_re,Ain1_im,Ain2_re,Ain2_im,R_re,R_im,atoh_ratio,Wronskian_error,field_final_term,structural_roundoff,frequency_closure_roundoff,seconds")
        println(tailio,"node,cyclic,signout,sign1,sign2,tau_re,tau_im,weight_re,weight_im,n,coefficient_re,coefficient_im")
        for j in window
            s=q+rho*exp(2im*BigFloat(pi)*j/spec.nodes)
            p5_kernel_point(io,tailio,j,s,spec,cache,a;cfree_c1m2=cfree,scales=scales,swap_inputs=swap)
        end
      end
    end
end
abspath(PROGRAM_FILE)==abspath(@__FILE__) && p5_main(ARGS[1],ARGS[2],ARGS[3],ARGS[4],parse(Int,ARGS[5]),parse(Int,ARGS[6]))
