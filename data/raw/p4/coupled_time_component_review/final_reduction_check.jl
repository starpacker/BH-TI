include("../../../../src/jl/p4_coupled_time_evolution.jl")
using Serialization
p=joinpath(@__DIR__,"../coupled_packet_T2_coarse_attempt1_final.bin")
result=open(deserialize,p);state=result.state.wave;r=result.r;dr=r[2]-r[1]
println("field,max_radial_reduction_defect,maximum_gradient_scale,relative_L2_defect")
for f in 1:24
 defects=ComplexF64[];scales=ComplexF64[];maximum_scale=0.
 for j in 4:length(r)-3
  derivative=(-state[j-3,1,f]+9state[j-2,1,f]-45state[j-1,1,f]+45state[j+1,1,f]-9state[j+2,1,f]+state[j+3,1,f])/(60dr)
  c=(r[j]-2)/(r[j]+2);D=(state[j,2,f]-state[j,3,f])/(1+c)
  push!(defects,derivative-D);push!(scales,D);maximum_scale=max(maximum_scale,abs(D),abs(derivative))
 end
 println(join((f,maximum(abs,defects),maximum_scale,sqrt(sum(abs2,defects))/max(sqrt(sum(abs2,scales)),floatmin(Float64))),','))
end
