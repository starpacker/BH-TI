using Test
const target=joinpath(@__DIR__,"../src/jl/p4_packet_profile.jl")
@test isfile(target)
if isfile(target)
 include(target)
 @testset "Julia physical compact input jets vs independent Python fixture" begin
  for row in readlines(joinpath(@__DIR__,"../data/raw/p4/packet_profile_fixture.csv"))[2:end]
   parts=split(row,',');ell=parse(Int,parts[2]);omega=parse(Float64,parts[3]);width=parse(Float64,parts[4]);A=parse(Float64,parts[5]);g=parse(Float64,parts[6]);v=parse(Float64,parts[7]);order=parse(Int,parts[8]);expected=complex(parse(Float64,parts[9]),parse(Float64,parts[10]))
   packet=P4PacketProfile.InputPacket(ell,omega,A;width)
   @test abs(packet.g-g)<1e-14
   actual=P4PacketProfile.chi_derivatives(packet,v,6)[order+1]
   @test abs(actual-expected)<2e-12*abs(expected)+1e-18
  end
 end
end
