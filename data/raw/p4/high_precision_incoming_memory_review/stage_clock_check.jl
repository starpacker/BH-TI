include("../../../..//src/jl/p4_highprecision_input_flux.jl")
include("../../../..//src/jl/p4_packet_profile.jl")
const HF=P4HighPrecisionInputFlux
const PP=P4PacketProfile
println("step,stage_count,fallback_count,latest_fallback_v,maximum_node_index_error,maximum_prefix_difference_from_nominal_node")
for h in (.1,.05,.025)
 # The T2 slot3 compact pair exercises the originally unresolved small memory.
 left=PP.InputPacket(2,.25,1.056076002197598;width=64.)
 right=PP.InputPacket(2,.35,.5403515079223777;width=64.)
 table=HF.FluxTable(left,right;step=h/2,bits=192,order=8)
 count=round(Int,768/h);fallback=0;last=-Inf;maxdistance=0.;maxdiff=0.;stages=0
 for j in 0:count-1
  t=-384+j*h
  for v in (t,t+h/2,t+h/2,t+h)
   clock=(v-table.vmin)*table.count/(table.vmax-table.vmin);nearest=round(Int,clock)
   distance=abs(clock-nearest);maxdistance=max(maxdistance,distance);stages+=1
   if distance>16eps(Float64)*max(1,abs(clock))
    fallback+=1;last=max(last,v)
    maxdiff=max(maxdiff,abs(HF.sample(table,v)-table.values[nearest+1]))
   end
  end
 end
 println(join((h,stages,fallback,last,maxdistance,maxdiff),','))
end
