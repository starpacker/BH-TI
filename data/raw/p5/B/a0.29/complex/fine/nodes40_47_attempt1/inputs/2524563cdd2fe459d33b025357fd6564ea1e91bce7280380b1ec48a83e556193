"""Prescribed compact E-news inputs; not evolved or synthesized GR outputs."""
module P4PacketProfile
struct InputPacket
    ell::Int
    omega::Float64
    A::Float64
    width::Float64
    g::Float64
    function InputPacket(ell,omega,A;width=64.)
        ell in (2,4) && isfinite(omega) && isfinite(A) && A>0 && isfinite(width) && width>0 ||
            throw(ArgumentError("registered radiative E packet parameters required"))
        new(ell,Float64(omega),Float64(A),Float64(width),sqrt((ell-1)*ell*(ell+1)*(ell+2)/2))
    end
end

function exp_coefficients(a)
    out=zeros(ComplexF64,length(a));out[1]=exp(a[1])
    for n in 1:length(a)-1
        out[n+1]=sum(k*a[k+1]*out[n-k+1] for k in 1:n)/n
    end
    out
end

function bump_coefficients(s,ds,order)
    s<=1/700 && return zeros(ComplexF64,order+1)
    a=ComplexF64[-(-ds)^n/s^(n+1) for n in 0:order]
    exp_coefficients(a)
end

function window_coefficients(v,width,order)
    out=zeros(ComplexF64,order+1)
    abs(v)>=6width && return out
    if abs(v)<=5width
        out[1]=1;return out
    end
    s=6-abs(v)/width;ds=-sign(v)/width
    numerator=bump_coefficients(s,ds,order);denominator=numerator+bump_coefficients(1-s,-ds,order)
    for n in 0:order
        value=numerator[n+1]
        for k in 1:n;value-=denominator[k+1]*out[n-k+1];end
        out[n+1]=value/denominator[1]
    end
    out
end

function chi_derivatives(packet::InputPacket,v::Real,order::Integer=6)
    isfinite(v) && 0<=order<=8 || throw(ArgumentError("finite time and derivative order0..8 required"))
    abs(v)>=6packet.width && return zeros(ComplexF64,order+1)
    a=zeros(ComplexF64,order+1);a[1]=-v^2/(2packet.width^2)-im*packet.omega*v
    order>=1 && (a[2]=-v/packet.width^2-im*packet.omega)
    order>=2 && (a[3]=-1/(2packet.width^2))
    gaussian=exp_coefficients(a);window=window_coefficients(v,packet.width,order)
    ComplexF64[-packet.A/packet.g*factorial(n)*sum(gaussian[k+1]*window[n-k+1] for k in 0:n) for n in 0:order]
end
end
