"""Causal FINITE incoming particular series, including all supplied polynomial tails.

This is an initial-data hierarchy, not an exact full-GR corner solution.
The physical source callback and its late polynomial coefficients are inputs;
no nonlinear source term or output primitive may be silently omitted.
"""
module P4IncomingParticular
include("p4_time_boundary.jl")
const TB=P4TimeBoundary
using LinearAlgebra
struct ParticularSeries{F,G}
    source::F
    leading_primitive::G
    ell::Int
    order::Int
    vmin::Float64
    vmax::Float64
    step::Float64
    values::Matrix{ComplexF64}
    derivatives::Matrix{ComplexF64}
    A::Matrix{Float64}
    late_delta::Matrix{ComplexF64}
    absolute_Q::Matrix{ComplexF64}
    memory::ComplexF64
    log_coefficient::ComplexF64
    leading_roundoff_defect::Float64
end
function forcing(source,t,N)
    c0,c1=source(t)
    length(c0)==length(c1)==N && all(isfinite,c0) && all(isfinite,c1) || throw(ArgumentError("all finite initial source coefficients required"))
    vcat(ComplexF64[-c0[n]/(2n) for n in 1:N],ComplexF64.(c1))
end
function ParticularSeries(source,ell,N;vmin,vmax,step,tail_c0,tail_c1,leading_primitive=nothing)
    ell in (2,4) && ell<=N<=6 && 4<=N || throw(ArgumentError("complete even leading hierarchy of order4..6 required"))
    isfinite(vmin) && isfinite(vmax) && vmax>vmin && isfinite(step) && step>0 || throw(ArgumentError("finite causal initial table required"))
    size(tail_c0)==size(tail_c1) && size(tail_c0,1)==N && size(tail_c0,2)>=1 && all(isfinite,tail_c0) && all(isfinite,tail_c1) || throw(ArgumentError("complete late polynomial source data required"))
    count=round(Int,(vmax-vmin)/step)
    count>=1 && abs(count*step-(vmax-vmin))<1e-9 || throw(ArgumentError("initial time interval must match step"))
    A=zeros(Float64,2N,2N);A[1:N,1:N]=TB.recurrence(ell,N)[2:end,2:end]
    for n in 1:N;A[n,N+n]=-1/(2n);end
    A^(2N)==zeros(size(A)) || error("finite initial hierarchy is not nilpotent")
    degree=size(tail_c0,2)-1;force=zeros(ComplexF64,2N,degree+1)
    for n in 1:N;force[n,:].=-tail_c0[n,:]/(2n);force[N+n,:].=tail_c1[n,:];end
    endpoint=forcing(source,vmax,N)
    scale=max(norm(endpoint),norm(force[:,1]),floatmin(Float64))
    norm(endpoint-force[:,1])<=64eps(Float64)*scale || throw(ArgumentError("late source polynomial does not match its initial endpoint"))
    if leading_primitive!==nothing
        leading_primitive(vmin)==0 || throw(ArgumentError("leading output primitive must have its true zero past constant"))
        all(iszero,tail_c1[1,:]) || throw(ArgumentError("a compact-flux leading primitive must have constant future tail"))
    end
    values=zeros(ComplexF64,count+1,2N);derivatives=similar(values);y=zeros(ComplexF64,2N)
    function constrain(y,t)
        leading_primitive===nothing && return y
        value=leading_primitive(t)
        isfinite(value) || throw(ArgumentError("nonfinite source-derived leading primitive"))
        z=copy(y);z[N+1]=value;z
    end
    rhs(y,t)=A*constrain(y,t)+forcing(source,t,N)
    for j in 1:count+1
        t=vmin+(j-1)*step;y=constrain(y,t);values[j,:].=y;derivatives[j,:].=rhs(y,t)
        j==count+1 && break
        k1=rhs(y,t);k2=rhs(y+(step/2)*k1,t+step/2)
        k3=rhs(y+(step/2)*k2,t+step/2);k4=rhs(y+step*k3,t+step)
        y+=(step/6)*(k1+2k2+2k3+k4)
    end
    # Exact finite polynomial continuation of the supplied late source ODE.
    D=degree+2N;late=zeros(ComplexF64,2N,D+1);late[:,1].=y
    for d in 0:D-1
        late[:,d+2].=(A*late[:,d+1]+(d<=degree ? force[:,d+1] : zeros(ComplexF64,2N)))/(d+1)
    end
    absolute=zeros(ComplexF64,N,D+1)
    setprecision(BigFloat,256) do
        for n in 1:N,k in 0:D
            absolute[n,k+1]=ComplexF64(sum(Complex{BigFloat}(late[n,j+1])*binomial(j,k)*(-BigFloat(vmax))^(j-k) for j in k:D))
        end
    end
    memory=y[N+1];leading=zeros(ComplexF64,N);leading[1]=-memory/2;L=ell*(ell+1)
    for n in 2:N;leading[n]=((n-1)*n-L)/(2n*n)*leading[n-1];end
    defect=maximum(abs(absolute[n,n+1]-leading[n]) for n in 1:N)
    high=maximum(abs(absolute[n,k+1]) for n in 1:N for k in n+1:D)
    bound=4096eps(Float64)*max(norm(absolute),abs(memory),floatmin(Float64))
    max(defect,high)<=bound || throw(ArgumentError("source tail violates the finite leading-memory polynomial hierarchy"))
    # Canonical Legendre coefficients express the proved leading recurrence;
    # retain the measured rounding correction explicitly in the object.
    for n in 1:N
        absolute[n,n+1]=leading[n]
        absolute[n,n+2:end].=0
    end
    ParticularSeries(source,leading_primitive,ell,N,Float64(vmin),Float64(vmax),Float64(step),values,derivatives,A,late,absolute,memory,-2memory,Float64(max(defect,high)))
end
function sample(data::ParticularSeries,v::Real)
    isfinite(v) || throw(ArgumentError("finite incoming clock required"))
    v<data.vmin && return zeros(ComplexF64,2data.order)
    if v>data.vmax
        delta=v-data.vmax;y=copy(data.late_delta[:,end])
        for k in size(data.late_delta,2)-1:-1:1;y=y*delta+data.late_delta[:,k];end
        return y
    end
    clock=(v-data.vmin)/data.step;j=min(floor(Int,clock)+1,size(data.values,1)-1);z=clock-j+1
    y=ComplexF64[TB.hermite(data.values[j,n],data.values[j+1,n],data.derivatives[j,n],data.derivatives[j+1,n],data.step,z)[1] for n in 1:2data.order]
    if data.leading_primitive!==nothing
        value=data.leading_primitive(v);isfinite(value) || throw(ArgumentError("nonfinite source-derived leading primitive"))
        y[data.order+1]=value
    end
    y
end
function leading(data,x)
    M=data.memory
    if data.ell==2
        phi=M*(x/2+x*x/4);difference=M*x/2
    else
        phi=M*(x/2+9x*x/8+7x^3/8+7x^4/32)
        difference=M*(9x/4+21x*x/8+7x^3/8)
    end
    phi,M/2+difference,difference
end
function field(data::ParticularSeries,u::Real,q::Real,qR::Real)
    isfinite(u) && isfinite(q) && isfinite(qR) && 0<=q<=qR<.5 && qR>0 || throw(ArgumentError("regular initial compact exterior coordinates required"))
    A=data.log_coefficient;N=data.order
    if q==0
        b1=sum(data.absolute_Q[n,n]*2.0^(n-1) for n in 1:N)
        Z=data.memory/2*(u-4log(2)-4)+b1+A*log(qR)
        return (phi=0im,regular_W=Z,log_coefficient=A)
    end
    f=1-2q;v=u+2/q+4log(f/(2q))
    v<data.vmin && return (phi=0im,regular_W=-A*log(q/qR),log_coefficient=A)
    if v<=data.vmax
        y=sample(data,v);yp=data.A*y+forcing(data.source,v,N)
        phi=sum(y[n]*q^n for n in 1:N)
        W=sum(n*y[n]*q^(n-1) for n in 1:N)-2/f*sum(yp[n]*q^(n-2) for n in 1:N)
        return (phi=phi,regular_W=W-A*log(q/qR),log_coefficient=A)
    end
    # z=q*v=2+x. Factoring around z=2 preserves exact F_l(2)=0.
    # The log cancellation is analytic even when q is far below machine epsilon.
    x=q*(u+4log(f/(2q)));z=2+x
    phi,Fp,difference=leading(data,x)
    zp=u+4log(f/2)-4/f-4log(q)
    Z=Fp*(u+4log(f/2)-4/f)-4difference*log(q)+A*log(qR)
    for n in 1:N,k in 0:n-1
        c=data.absolute_Q[n,k+1];d=n-k
        phi+=c*q^d*z^k
        Z+=c*(d*q^(d-1)*z^k+(k==0 ? 0 : q^d*k*z^(k-1)*zp))
    end
    (phi=phi,regular_W=Z,log_coefficient=A)
end
end
