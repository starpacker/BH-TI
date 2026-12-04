include("../src/jl/p2_triads.jl")
header=readline(joinpath(@__DIR__,"../data/raw/p2/v3/triads_R2000.csv"))
for (label,opts) in [("source4_all",(quad_rmin=4.0,)),("horizon6_only_all",(rmin=6.0,))]
 open(joinpath(@__DIR__,"../data/raw/p2/v3/triads_$label.csv"),"w") do io
  println(io,header)
  for (id,a,b) in triads
   runtriad(io,id,a,b;rmax=4000.0,opts...)
  end
 end
end
