"""High-precision canonical E-sector fields for the complete cyclic solver.

Independently implemented Julia Taylor propagation. ODE/discretization errors
are numerical estimates unless separately enclosed; canonical sheets and exact
potentials are inherited physical inputs, not fitted boundary conditions.
"""
module P4ComplexFields
const CB=Complex{BigFloat}
cb(x)=CB(x)
# Signed zeros encode no physical distinction in a nonsoft frequency.
# Preserve every nonzero bit; never round nearby contour frequencies together.
frequency_key(ell,z)=(ell,CB(iszero(real(z)) ? zero(BigFloat) : real(z),
                           iszero(imag(z)) ? zero(BigFloat) : imag(z)))
function frozen_center()
    rows=readlines(joinpath(@__DIR__,"../../configs/p4_q4_binary.csv"))[2:end]
    x=[split(row,',') for row in rows]
    CB(BigFloat(parse(BigInt,x[1][1]))*BigFloat(2)^parse(Int,x[1][2]),
       BigFloat(parse(BigInt,x[2][1]))*BigFloat(2)^parse(Int,x[2][2]))
end
function tortoise(r)
    r+2log(r/2-1)
end
function potential_u(r,ell)
    L=BigFloat((ell-1)*(ell+2))/2
    2L^2*(2L+3)/(3*(L*r+3)^2)+2L/(3r^2)+2/r^3
end
function padd(a,b)
    out=zeros(CB,max(length(a),length(b)))
    for k in eachindex(a);out[k]+=a[k];end
    for k in eachindex(b);out[k]+=b[k];end
    out
end
function pmul(a,b)
    out=zeros(CB,length(a)+length(b)-1)
    for k in eachindex(a),j in eachindex(b);out[k+j-1]+=a[k]*b[j];end
    out
end
function horizon_coeffs(z,ell,N)
    L=BigFloat((ell-1)*(ell+2))/2;r=CB[2,1];r2=pmul(r,r);r3=pmul(r2,r)
    den=pmul(CB[2L+3,L],CB[2L+3,L])
    A=pmul(CB[0,1],pmul(r2,den));B=pmul(padd(CB[4,2],-2im*z .* r3),den)
    C=padd(-2L^2*(L+1) .* r3,padd(-6L^2 .* r2,CB[-36L-18,-18L]));c=CB[1]
    for n in 1:N
        value=zero(CB)
        for k in 2:length(A)-1
            j=n+1-k;j>=0 && (value+=A[k+1]*(n+1-k)*(n-k)*c[j+1])
        end
        for k in 1:length(B)-1
            j=n-k;j>=0 && (value+=B[k+1]*(n-k)*c[j+1])
        end
        for k in 0:length(C)-1
            j=n-1-k;j>=0 && (value+=C[k+1]*c[j+1])
        end
        push!(c,-value/(4*(2L+3)^2*n*(n-4im*z)))
    end
    c
end
function outgoing_coeffs(z,ell,N)
    L=BigFloat((ell-1)*(ell+2))/2;U=zeros(CB,N+2)
    for k in 0:N-1;U[k+3]=2*(2L+3)/3*(-1)^k*(k+1)*(3/L)^k;end
    U[3]+=2L/3;U[4]+=2;c=CB[1]
    for n in 1:N
        v=sum(U[k+1]*c[n+2-k] for k in 2:n+1)
        push!(c,(n*(n-1)*c[n]-(n>=2 ? 2n*(n-2)*c[n-1] : 0)-v)/(2im*z*n))
    end
    c
end
function polynomial(c,x)
    val=c[end]
    for k in length(c)-1:-1:1;val=val*x+c[k];end
    val
end
function horizon_initial(c,r)
    y=r-2;f=1-2/r
    CB[polynomial(c,y),f*polynomial(CB[k*c[k+1] for k in 1:length(c)-1],y)]
end
function outgoing_initial(c,r)
    w=1/r;f=1-2/r
    CB[polynomial(c,w),f*sum(-k*c[k+1]*w^(k+1) for k in 1:length(c)-1)]
end
function taylor_coefficients(y,r,z,sign,ell,N)
    L=BigFloat((ell-1)*(ell+2))/2
    aa=zeros(CB,N);uu=zeros(CB,N)
    ra=inv(r-2);rb=inv(r);rc=L/(L*r+3)
    qa=ra;qb=one(CB);qc=one(CB)
    for j in 0:N-1
        aa[j+1]=2qa+(j==0 ? 1 : 0)
        uu[j+1]=2L^2*(2L+3)/(3*(L*r+3)^2)*(j+1)*qc+
                2L/(3*r^2)*(j+1)*qb+(j+1)*(j+2)/r^3*qb
        qa*=-ra;qb*=-rb;qc*=-rc
    end
    n=zeros(CB,N+1);p=zeros(CB,N+1);n[1]=y[1];p[1]=y[2]
    factor=sign*2im*z
    for k in 0:N-1
        sn=zero(CB);sp=zero(CB)
        for j in 0:k
            sn+=aa[j+1]*p[k-j+1]
            sp+=uu[j+1]*n[k-j+1]+factor*aa[j+1]*p[k-j+1]
        end
        n[k+2]=sn/(k+1);p[k+2]=sp/(k+1)
    end
    n,p
end
struct TaylorPath
    origin::CB
    direction::CB
    starts::Vector{BigFloat}
    positions::Vector{CB}
    coefficients::Vector{Tuple{Vector{CB},Vector{CB}}}
    final::Vector{CB}
    max_final_term::BigFloat
end
function TaylorPath(y,r0,r1,z,sign,ell;order=70)
    r0=CB(r0);r1=CB(r1);length=abs(r1-r0)
    length>0 || error("zero-length propagation")
    direction=(r1-r0)/length;starts=BigFloat[];positions=CB[];pieces=Tuple{Vector{CB},Vector{CB}}[]
    t=zero(BigFloat);maxterm=zero(BigFloat);y=CB.(y)
    L=BigFloat((ell-1)*(ell+2))/2
    while t<length
        r=r0+direction*t
        radius=min(BigFloat(8),abs(r-2)/2,abs(r)/2,abs(L*r+3)/(2L))
        # Exact dyadic lengths along the real/vertical paths used here.
        h=min(BigFloat(2)^floor(Int,log2(radius/8)),length-t)
        n,p=taylor_coefficients(y,r,z,sign,ell,order)
        push!(starts,t);push!(positions,r);push!(pieces,(n,p))
        dr=direction*h;y=CB[polynomial(n,dr),polynomial(p,dr)]
        maxterm=max(maxterm,abs(n[end]*dr^order)+3abs(p[end]*dr^order));t+=h
    end
    TaylorPath(r0,direction,starts,positions,pieces,y,maxterm)
end
function (path::TaylorPath)(r)
    t=real((CB(r)-path.origin)/path.direction)
    k=clamp(searchsortedlast(path.starts,t),1,length(path.starts));dr=CB(r)-path.positions[k]
    n,p=path.coefficients[k]
    CB[polynomial(n,dr),polynomial(p,dr)]
end
struct HorizonField
    frequency::CB
    ell::Int
    coefficients::Vector{CB}
    real_path::TaylorPath
end
function (h::HorizonField)(r)
    real(r)<=BigFloat(17)/8 && iszero(imag(r)) ? horizon_initial(h.coefficients,CB(r)) : h.real_path(r)
end
function horizon_field(z,ell;R=BigFloat(3),order=70,horN=260)
    c=horizon_coeffs(z,ell,horN);r0=BigFloat(17)/8
    HorizonField(CB(z),ell,c,TaylorPath(horizon_initial(c,CB(r0)),CB(r0),CB(R),CB(z),1,ell;order))
end
function canonical_outgoing(z,ell;T=BigFloat(100),order=70,asymN=70)
    iszero(real(z)) && error("canonical vertical ray needs nonzero real frequency")
    top=CB(3,sign(real(z))*T);c=outgoing_coeffs(z,ell,asymN)
    path=TaylorPath(outgoing_initial(c,top),top,CB(3),CB(z),-1,ell;order)
    (state=path.final,steps=length(path.starts),max_final_term=path.max_final_term,
     initial_last_term=abs(c[end]/top^(length(c)-1)))
end
function homogeneous(z,ell;R=BigFloat(3),T=BigFloat(100),order=70,asymN=70,horN=260,cache=Dict())
    z=CB(z);h=horizon_field(z,ell;R,order,horN)
    getout(w)=get!(cache,(frequency_key(ell,w),T,order,asymN)) do
        canonical_outgoing(w,ell;T,order,asymN)
    end
    plus=getout(z);minus=getout(-z)
    n,p=h(CB(3));m,pm=plus.state;k,pk=minus.state
    D=n*pm-p*m+2im*z*n*m
    W=k*pm-pk*m+2im*z*k*m
    Ai=D/(2im*z);Ao=exp(-2im*z*tortoise(CB(3)))*(k*p-pk*n)/(2im*z)
    (field=h,D=D,Ain=Ai,Aout=Ao,basis_W=W,plus=plus,minus=minus,
     hor_steps=length(h.real_path.starts),hor_max_final_term=h.real_path.max_final_term)
end
end
