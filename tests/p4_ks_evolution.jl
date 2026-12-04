using Test
const implementation=joinpath(@__DIR__,"..","src","jl","p4_ks_evolution.jl")
@testset "KS source sign, characteristics and regular horizon" begin
    @test isfile(implementation)
    if isfile(implementation)
        include(implementation)
        K=P4KSEvolution
        setprecision(BigFloat,256)
        omega=parse(BigFloat,".43");F(r)=r^3+parse(BigFloat,".2")*im*r^2
        Fr(r)=3r^2+parse(BigFloat,".4")*im*r;Frr(r)=6r+parse(BigFloat,".4")*im
        for ell in (2,4), r in BigFloat.((1.75,2.,2.5,4.))
            T=.3;e=exp(-im*omega*T);phi=e*F(r);pi=-im*omega*phi;D=e*Fr(r)
            pir=-im*omega*D;pit=-omega^2*phi;Drr=e*Frr(r)
            beta=2/r;f=1-beta;fp=2/r^2;bp=-fp
            U=K.potential_u(r,ell);c=(r-2)/(r+2);cp=4/(r+2)^2
            source=-(1+beta)*pit+2beta*pir+f*Drr+fp*D+bp*pi-U*phi
            X=pi+c*D;Y=pi-D;Xr=pir+cp*D+c*Drr;Yr=pir-Drr
            got=K.local_rhs(phi,X,Y,Xr,Yr,r,ell,source)
            @test got[1]≈pi atol=2e-14
            @test got[2]≈pit+c*pir atol=5e-14
            @test got[3]≈pit-pir atol=5e-14
            g=K.parent_G(phi,Y,Yr,r,ell)
            gc=-Drr+2pir+(r+2)/(2r)*(D-pi)-pit+K.regular_c(r,ell)*phi
            # The reduction G=... uses the homogeneous parent equation.
            @test g≈gc-source/(1+beta) atol=5e-14
        end
        @test K.potential_u(2.,2)≈27/28
        @test K.potential_u(2.,4)≈121/28
        @test all(isfinite(K.regular_c(2.,ell)) for ell in (2,4))
        @test_throws ArgumentError K.potential_u(2.,3)
        @test_throws ArgumentError K.potential_u(0.,2)
    end
end
