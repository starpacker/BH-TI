include(joinpath(@__DIR__,"../../external/BlackHoleNonlinearities.jl/jl/generated/SourceEEE.jl"))
cf=coefficients_eee(2,2,4,2,2,.25,.35)
open(joinpath(@__DIR__,"../../data/raw/p3/v9/source_fixture.csv"),"w") do io
 println(io,"r,re,im")
 for r in [2.01,3.0,8.0,30.0,100.0]
  z=source_eee(cf,1.2+.3im,-.4+.6im,.7-.2im,.1+.8im,r)
  println(io,join((r,real(z),imag(z)),','));flush(io)
 end
end
println("Complete pinned EEE source fixture saved; arbitrary independent parent values excite all bilinear structures.")
