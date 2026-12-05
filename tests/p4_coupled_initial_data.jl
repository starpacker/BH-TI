using Test
include("../src/jl/p4_coupled_initial_data.jl")
const I=P4CoupledInitialData
@testset "registered coupled initial data and constrained jets" begin
    data=I.build("packet_T2_generic";order=4,parent_step=.05,step=.1,bits=192)
    R=200.;qR=1/R;u0=-R-384-20+R-2*(R+2log(R/2-1))
    @test data.ells==[2,2,4]
    @test all(iszero,data.log_coefficients[1:21])
    for k in 1:3
        @test I.memory(data,u0,0.,k)==-data.log_coefficients[21+k]/2
        @test I.exterior(data,u0,qR,21+k,qR).phi==0
        @test I.memory(data,u0,qR,k)==0
    end
    @test any(abs(I.exterior(data,u0,.0024,k,qR).phi)>1e-9 for k in 1:24)
    for p in 1:3,k in 0:5
        f=7(p-1)+k+1;h=1e-4;q=.0024
        a=I.exterior(data,u0+h,q,f,qR).phi;b=I.exterior(data,u0-h,q,f,qR).phi
        next=I.exterior(data,u0,q,f+1,qR).phi
        @test abs((a-b)/(2h)-next)<2e-6*max(abs(next),1e-12)
    end
    for f in 1:24,q in (0.,.001,.005)
        x=I.exterior(data,u0,q,f,qR)
        @test isfinite(x.phi) && isfinite(x.regular_W)
    end
    @test_throws ArgumentError I.build("unregistered";order=4,parent_step=.05,step=.1,bits=192)
end
