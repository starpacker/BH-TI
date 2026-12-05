"""High-precision causal flux of prescribed compact INPUTS only.

MPFR Gauss quadrature is not an interval certificate or nonlinear GR output.
Native binary64 packet constants are converted exactly before arithmetic;
the compact C-infinity cutoff is retained, including its derivatives.
"""
module P4HighPrecisionInputFlux
struct BigInput
    ell::Int
    omega::BigFloat
    ratio::BigFloat
    width::BigFloat
end
function BigInput(packet)
    packet.ell in (2,4) && all(isfinite,(packet.omega,packet.A,packet.g,packet.width)) && packet.A>0 && packet.g>0 && packet.width>0 || throw(ArgumentError("finite registered physical input required"))
    BigInput(packet.ell,BigFloat(packet.omega),BigFloat(packet.A)/BigFloat(packet.g),BigFloat(packet.width))
end
function chi_second(p::BigInput,v::BigFloat)
    abs(v)>=6p.width && return complex(BigFloat(0),BigFloat(0))
    if abs(v)<=5p.width
        W=BigFloat(1);Wv=BigFloat(0);Wvv=BigFloat(0)
    else
        s=6-abs(v)/p.width;b=exp(-1/s);b1=exp(-1/(1-s));W=b/(b+b1)
        Lp=1/s^2+1/(1-s)^2;Lpp=-2/s^3+2/(1-s)^3
        Wv=-sign(v)/p.width*W*(1-W)*Lp
        Wvv=W*(1-W)*((1-2W)*Lp^2+Lpp)/p.width^2
    end
    a=complex(-v/p.width^2,-p.omega)
    -p.ratio*exp(complex(-v*v/(2p.width^2),-p.omega*v))*((a*a-1/p.width^2)*W+2a*Wv+Wvv)
end
function legendre(n,x)
    n==0 && return (one(x),zero(x))
    prev=one(x);current=x
    for k in 2:n;prev,current=current,((2k-1)*x*current-(k-1)*prev)/k;end
    current,n*(x*current-prev)/(x*x-1)
end
function gauss_rule(n::Integer)
    1<=n<=32 || throw(ArgumentError("registered Gauss order1..32 required"))
    nodes=BigFloat[];weights=BigFloat[];tolerance=BigFloat(2)^(-precision(BigFloat)+16)
    for k in 1:n
        x=cos(BigFloat(pi)*(BigFloat(k)-BigFloat(1)/4)/(BigFloat(n)+BigFloat(1)/2));converged=false
        for iteration in 1:64
            value,derivative=legendre(n,x);delta=value/derivative;x-=delta
            if abs(delta)<tolerance;converged=true;break;end
        end
        converged || throw(ArithmeticError("Gauss root did not converge"))
        _,derivative=legendre(n,x)
        push!(nodes,x);push!(weights,2/((1-x*x)*derivative^2))
    end
    nodes,weights
end
struct FluxTable
    vmin::Float64
    vmax::Float64
    step::Float64
    count::Int
    bits::Int
    order::Int
    values_big::Vector{Complex{BigFloat}}
    values::Vector{ComplexF64}
    derivatives::Vector{ComplexF64}
end
function FluxTable(left,right;step=.05,bits=256,order=8)
    bits isa Integer && bits>=128 && order in (8,12,16) || throw(ArgumentError("high precision input quadrature required"))
    left.width==right.width && isfinite(step) && step>0 || throw(ArgumentError("matching compact inputs and positive finite step required"))
    width=Float64(left.width);count=round(Int,12width/step)
    count>=1 && abs(count*step-12width)<1e-10*width || throw(ArgumentError("input flux interval must match step"))
    setprecision(BigFloat,bits) do
        a=BigInput(left);b=BigInput(right);nodes,weights=gauss_rule(order)
        start=-6a.width;h=12a.width/count;zero=complex(BigFloat(0),BigFloat(0))
        values=fill(zero,count+1);derivatives=zeros(ComplexF64,count+1)
        product(t)=chi_second(a,t)*chi_second(b,t)
        for j in 0:count
            t=start+j*h;derivatives[j+1]=ComplexF64(product(t))
            j==count && break
            middle=t+h/2
            integral=h/2*sum(weights[k]*product(middle+h/2*nodes[k]) for k in eachindex(nodes))
            values[j+2]=values[j+1]+integral
        end
        FluxTable(-6width,6width,Float64(12width/count),count,Int(bits),Int(order),values,ComplexF64.(values),derivatives)
    end
end
function sample_big_node(table::FluxTable,v::Real)
    isfinite(v) && table.vmin<=v<=table.vmax || throw(ArgumentError("finite flux node in compact interval required"))
    clock=(v-table.vmin)*table.count/(table.vmax-table.vmin);j=round(Int,clock)
    abs(clock-j)<=16eps(Float64)*max(1,abs(clock)) || throw(ArgumentError("high precision accessor requires an actual quadrature node"))
    table.values_big[j+1]
end
function sample(table::FluxTable,v::Real)
    isfinite(v) || throw(ArgumentError("finite causal input flux time required"))
    v<=table.vmin && return 0im
    v>=table.vmax && return table.values[end]
    clock=(v-table.vmin)*table.count/(table.vmax-table.vmin);nearest=round(Int,clock)
    abs(clock-nearest)<=16eps(Float64)*max(1,abs(clock)) && return table.values[nearest+1]
    j=floor(Int,clock)+1;z=clock-j+1;h=table.step
    (2z^3-3z^2+1)*table.values[j]+(z^3-2z^2+z)*h*table.derivatives[j]+(-2z^3+3z^2)*table.values[j+1]+(z^3-z^2)*h*table.derivatives[j+1]
end
end
