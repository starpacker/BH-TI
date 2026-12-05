"""Causal finite asymptotic series for prescribed inputs and linear radiation.

This is a finite boundary approximation, not an exact exterior solution. Mixed
nonlinear exterior forcing is not represented by the pure-sector recurrences.
"""
module P4TimeBoundary
function potential_coefficients(ell::Integer,N::Integer)
    ell in (2,4) && 2<=N<=8 || throw(ArgumentError("registered ell2/4 and order2..8 required"))
    L=(ell-1)*(ell+2)/2
    [2*(2L+3)/3*(-1)^(j-2)*(j-1)*(3/L)^(j-2)+(j==2 ? 2L/3 : 0)+(j==3 ? 2 : 0) for j in 2:N]
end
function recurrence(ell::Integer,N::Integer)
    1<=N<=6 || throw(ArgumentError("boundary order1..6 required"))
    U=potential_coefficients(ell,N+1);B=zeros(Float64,N+1,N+1)
    for n in 1:N
        B[n+1,n]+=(n-1)/2
        n>=2 && (B[n+1,n-1]-=(n-2))
        for j in 2:n+1;B[n+1,n+2-j]-=U[j-1]/(2n);end
    end
    B
end
struct InputSeries{F}
    incoming::F
    ell::Int
    N::Int
    vmin::Float64
    vmax::Float64
    step::Float64
    values::Matrix{ComplexF64}
    derivatives::Matrix{ComplexF64}
end
function InputSeries(incoming,ell,N;vmin,vmax,step)
    vmax>vmin && step>0 || throw(ArgumentError("invalid input series interval"))
    count=round(Int,(vmax-vmin)/step)
    abs(count*step-(vmax-vmin))<1e-9 || throw(ArgumentError("input interval must match step"))
    count>=1 || throw(ArgumentError("input interval too short"))
    B=recurrence(ell,N);values=zeros(ComplexF64,count+1,N+1);derivatives=similar(values)
    incoming(vmin)==(0,0) || throw(ArgumentError("zero-past input must start before support"))
    y=zeros(ComplexF64,N+1)
    function rhs(y,t)
        z=copy(y);z[1]=incoming(t)[1]
        out=B*z;out[1]=incoming(t)[2];out
    end
    for j in 1:count+1
        t=vmin+(j-1)*step;y[1]=incoming(t)[1]
        values[j,:].=y;derivatives[j,:].=rhs(y,t)
        j==count+1 && break
        k1=rhs(y,t);k2=rhs(y+(step/2)*k1,t+step/2)
        k3=rhs(y+(step/2)*k2,t+step/2);k4=rhs(y+step*k3,t+step)
        y+=(step/6)*(k1+2k2+2k3+k4)
    end
    InputSeries(incoming,Int(ell),Int(N),Float64(vmin),Float64(vmax),Float64(step),values,derivatives)
end
function hermite(y0,y1,d0,d1,h,z)
    val=(2z^3-3z^2+1)*y0+(z^3-2z^2+z)*h*d0+(-2z^3+3z^2)*y1+(z^3-z^2)*h*d1
    dot=((6z^2-6z)*y0+(3z^2-4z+1)*h*d0+(-6z^2+6z)*y1+(3z^2-2z)*h*d1)/h
    val,dot
end
function sample(table::InputSeries,v::Real)
    isfinite(v) || throw(ArgumentError("finite input sample required"))
    v<table.vmin && return (zeros(ComplexF64,table.N+1),zeros(ComplexF64,table.N+1))
    v<=table.vmax || throw(ArgumentError("input sample outside registered table"))
    q=(v-table.vmin)/table.step;j=min(floor(Int,q)+1,size(table.values,1)-1);z=q-(j-1)
    y=zeros(ComplexF64,table.N+1);d=similar(y)
    y[1],d[1]=table.incoming(v) # preserve the prescribed physical input exactly
    for n in 2:table.N+1
        y[n],d[n]=hermite(table.values[j,n],table.values[j+1,n],table.derivatives[j,n],table.derivatives[j+1,n],table.step,z)
    end
    y,d
end
function characteristics(r,F,Fp,G,Gp)
    r>2 && length(F)==length(Fp)==length(G)==length(Gp) || throw(ArgumentError("matched exterior series required"))
    f=1-2/r;c=(r-2)/(r+2);N=length(F)-1
    X=(1+c)*sum(Fp[n+1]/r^n for n in 0:N)-c*sum(n*(F[n+1]+G[n+1])/r^(n+1) for n in 1:N)
    Y=2/f*sum(Gp[n+1]/r^n for n in 0:N)+sum(n*(F[n+1]+G[n+1])/r^(n+1) for n in 1:N)
    X,Y
end
end
