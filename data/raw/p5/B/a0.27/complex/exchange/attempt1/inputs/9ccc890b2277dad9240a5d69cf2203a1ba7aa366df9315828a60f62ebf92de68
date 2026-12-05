include("p2_packet.jl")
for (label,opts) in [
 ("_R8000",(R=8000.0,)),
 ("_horizon",(rmin=6.0,quad_rmin=5.0,)),
 ("_tight",(rtol=1e-11,atol=1e-11,quad_rtol=1e-11,oo=12,)),
 ("_free",(cfree=(c1m2=1.0,),))]
 packet(5;label=label,opts...)
end
