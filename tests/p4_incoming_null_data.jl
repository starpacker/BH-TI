using Test
const target=joinpath(@__DIR__,"../src/jl/p4_incoming_null_data.jl")
@testset "causal incoming null data and nonzero soft primitives" begin
 @test isfile(target)
 if isfile(target)
  include(target);D=P4IncomingNullData
  # Zero-carrier manufactured input makes its nonzero primitive tail visible.
  packet=D.P4PacketProfile.InputPacket(2,0.,1.;width=2.)
  data=D.InitialData(packet;order=3,primitive_step=.002)
  F0,Fp0=D.coefficients(data,20.);F1,Fp1=D.coefficients(data,100.)
  @test F0[1]==F1[1]==0
  @test abs(F0[2])>1
  @test F0[2]≈F1[2] atol=1e-13
  @test abs(F0[3]-F1[3])>1
  phi0,W0=D.field(data,-80.,0.)
  @test phi0==0
  @test isfinite(W0) && abs(W0)>1
  errors=[]
  for q in (1e-5,1e-7,1e-9)
   phi,W=D.field(data,-80.,q)
   push!(errors,abs(W-W0))
   @test isfinite(phi) && isfinite(W)
  end
  @test errors[end]/abs(W0)<1e-6
  @test errors[1]>errors[2]>errors[3]
  q=.003;h=1e-8;u=-80.
  phi(z)=D.field(data,u,z)[1]
  derivative=(phi(q-2h)-8phi(q-h)+8phi(q+h)-phi(q+2h))/(12h)
  @test D.field(data,u,q)[2]≈derivative rtol=1e-7
  R=20.;xR=R+2log(R/2-1);u0=-6packet.width-20-2xR
  @test D.field(data,u0,1/R)==(0,0)
  @test_throws ArgumentError D.field(data,u0,-.01)
 end
end
