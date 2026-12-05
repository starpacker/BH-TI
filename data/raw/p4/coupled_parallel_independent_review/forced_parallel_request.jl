using Test
include("/liuyutian/BH_TI/repo/src/jl/p4_coupled_time_evolution.jl")
const C=P4CoupledTimeEvolution
@testset "24-field matched operator manufacture, not physical GR" begin
    parents=[2,2,4];ells=vcat(repeat(parents;inner=7),parents);R=4.;qR=1/R
    A=zeros(ComplexF64,24);A[22:24]=[.01+.02im,-.02+.01im,.03-.01im]
    omega(k)=.3+.005k;amplitude(k)=.2+.013k+(.01k)*im
    P(q)=1+.2q+.3q*q;Pq(q)=.2+.6q;Pqq(q)=.6
    h(r)=-r-4log(r/2);hp(r)=-1-4/r;hpp(r)=4/r^2
    function exact(T,r,k)
        q=1/r;w=omega(k);e=amplitude(k)*exp(-im*w*(T+h(r)));phi=e*P(q);pi=-im*w*phi
        D=e*(-q*q*Pq(q)-im*w*hp(r)*P(q));c=(r-2)/(r+2)
        counter=A[k]*(qR-q+q*log(q/qR));qw=q*q*A[k]*log(q/qR)
        (phi+counter,pi+c*(D-qw),pi-(D-qw))
    end
    function SK(T,r,k)
        q=1/r;w=omega(k);e=amplitude(k)*exp(-im*w*(T+h(r)));phi=e*P(q);pi=-im*w*phi
        Ar=-q*q*Pq(q);Arr=2q^3*Pq(q)+q^4*Pqq(q);D=e*(Ar-im*w*hp(r)*P(q));DD=e*(Arr-2im*w*hp(r)*Ar-im*w*hpp(r)*P(q)-w*w*hp(r)^2*P(q))
        beta=2/r;f=1-beta;U=C.KS.potential_u(r,ells[k]);counter=A[k]*(qR-q+q*log(q/qR))
        (1+beta)*w*w*phi-2im*beta*w*D+f*DD+2D/r^2-2pi/r^2-U*phi+f*A[k]*q^3*(2log(q/qR)+1)-2A[k]*q^4*log(q/qR)-U*counter
    end
    function exterior(u,q,k)
        w=omega(k);f=1-2q;phase=f^(-4im*w);a=8im*w/f
        H=phase*P(q);Hq=phase*(Pq(q)+a*P(q));Hqq=phase*(Pqq(q)+2a*Pq(q)+(16im*w/f^2+a*a)*P(q));e=amplitude(k)*exp(-im*w*u)
        counter=C.CE.counter_profile(q,qR,A[k]);extra=(q==0 ? 0im : A[k]*(f*q+(2q-6q*q)*log(q/qR)))-C.CE.scaled_potential(q,ells[k])*counter
        (e*H+counter,e*Hq,e*(-2im*w*Hq+f*q*q*Hqq+(2q-6q*q)*Hq-C.CE.scaled_potential(q,ells[k])*H)+extra)
    end
    history(u,r,k)=exact(u-C.M.offset(r),r,k)
    errors=[]
    for (dr,Ne) in ((.125,40),(.0625,80),(.03125,160))
        out=C.evolve(exact,(u,q,k)->exterior(u,q,k)[2],history,parents;inner=1.5,outer=R,dr,exterior_intervals=Ne,dt=.2dr,tspan=(0.,2.),log_coefficients=A,physical_sources=false,parallel=true,forcing_KS=SK,forcing_exterior=(u,q,k)->exterior(u,q,k)[3])
        error=max(maximum(abs(out.state.wave[j,1,k]-exact(out.time,r,k)[1]) for (j,r) in enumerate(out.r) for k in 1:24),maximum(abs(out.Phi[j,k]-exterior(out.time+C.M.offset(R),q,k)[1]) for (j,q) in enumerate(out.q) for k in 1:24))
        push!(errors,error);println("dr=",dr," Ne=",Ne," all24_phi_error=",error)
        @test all(isfinite,out.state.wave) && all(isfinite,out.state.exterior)
        @test out.scope=="MANUFACTURED_COUPLED_OPERATOR_NOT_GR_PACKET"
        @test length(out.child_news)==out.steps+1
    end
    @test errors[end]<1e-6
    @test errors[1]/errors[2]>8
    @test errors[2]/errors[3]>8
end
