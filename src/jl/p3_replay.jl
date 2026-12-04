# Minimal physical-linear replay for Phase3 validation, not a nonlinear solver.
using Test
include(joinpath(@__DIR__,"../../external/BlackHoleNonlinearities.jl/jl/HomogeneousSolutions.jl"))
raw=readlines(joinpath(@__DIR__,"../../data/raw/p3/v8/linear_R4000.csv"))
@testset "actual Schwarzschild linear input data replay" begin
 for (l,w) in [(2,.252),(4,.4),(4,.5),(4,.6)]
  h=linear_sol(l,w,"even",5.0,4000.0,"verne",1e-11,1e-11)
  ai,ao=extract_amps(h,w,4000.0,"even");r=ao/ai
  row=only(filter(x->begin a=split(x,',');parse(Int,a[1])==l && abs(parse(Float64,a[2])-w)<1e-10 end,raw[2:end]))
  a=split(row,',');ref=complex(parse(Float64,a[3]),parse(Float64,a[4]))
  @test abs(r-ref)<1e-8
  @test abs(abs2(r)+abs2(1/ai)-1)<1e-7
  println("l=",l," w=",w," R=",r," replay error=",abs(r-ref))
 end
end
println("LINEAR DATA VERIFIED ONLY; strict RouteO membership and RouteR remain BLOCKED/CONDITIONAL.")
