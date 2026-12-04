using Test
const target=joinpath(@__DIR__,"../src/jl/p4_wave_evolution.jl")
@test isfile(target)
if isfile(target)
 include(target)
 @testset "tortoise geometry and exact polar potentials" begin
  @test isdefined(P4WaveEvolution,:tortoise_radius)
  @test isdefined(P4WaveEvolution,:zerilli_potential)
  if isdefined(P4WaveEvolution,:tortoise_radius) && isdefined(P4WaveEvolution,:zerilli_potential)
   for r in (2.00001,3.,6.,40.,4000.)
    x=r+2log(r/2-1)
    @test abs(P4WaveEvolution.tortoise_radius(x)-r)<1e-12*max(1,r)
    for l in (2,4)
     U=l==2 ? 56/(3*(2r+3)^2)+4/(3r^2)+2/r^3 : 126/(3r+1)^2+6/r^2+2/r^3
     @test abs(P4WaveEvolution.zerilli_potential(x,l)-(1-2/r)*U)<1e-12
    end
   end
  end
 end
 function incoming(v)
  abs(v)>=2 && return (0.0+0im,0.0+0im)
  d=1-(v/2)^2;value=exp(-1/d-2im*v)
  value,value*(-v/(2d^2)-2im)
 end
 @testset "independent characteristic transport, manufactured compact pulse" begin
  errors=Float64[]
  # Retain unresolved coarse levels; require the unchanged accuracy target
  # and convergence ratios only after this sharp C-infinity edge is resolved.
  for dx in (.2,.1,.05,.025,.0125)
   run=P4WaveEvolution.evolve_linear(-10.,10.,dx,incoming;potential=x->0.,tspan=(-14.,14.),saveat=[0.,14.],cfl=.2)
   expected=[incoming(x)[1] for x in run.x]
   push!(errors,maximum(abs.(run.snapshots[1].chi-expected)))
   @test maximum(abs.(run.snapshots[2].chi))<.003
   @test maximum(abs.(run.snapshots[1].Y))<1e-14
  end
  @test errors[end]<1e-4
  @test errors[end-2]/errors[end-1]>5
  @test errors[end-1]/errors[end]>5
  println("flat compact transport errors=",errors)
 end
end
