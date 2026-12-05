# Read-only terminal comparison; run only after the real control completes.
include("../../../../src/jl/p4_coupled_time_evolution.jl")
using Serialization
const C=P4CoupledTimeEvolution
root=normpath(joinpath(@__DIR__,"../../../.."))
raw=joinpath(root,"data/raw/p4")
a=open(deserialize,joinpath(raw,"coupled_packet_T2_medium_attempt1_final.bin"))
b=open(deserialize,joinpath(raw,"coupled_packet_T2_threaded_medium_attempt1_final.bin"))
println("field,literal_bits_equal,maximum_absolute_difference")
function compare(name,x,y)
 same=size(x)==size(y) && reinterpret(UInt64,vec(x))==reinterpret(UInt64,vec(y))
 println(name,",",same,",",maximum(abs,x.-y));same || error("terminal numerical difference: "*name)
end
for (name,x,y) in zip(("wave","exterior","filter","zeta","memory_K","memory_E"),C.arrays(a.state),C.arrays(b.state));compare(name,x,y);end
compare("Phi",a.Phi,b.Phi);compare("times",a.times,b.times);compare("r",a.r,b.r);compare("q",a.q,b.q)
for name in (:parent_news,:child_news,:child_Phi,:parent_PiChi0)
 compare(string(name),collect(Iterators.flatten(getproperty(a,name))),collect(Iterators.flatten(getproperty(b,name))))
end
for name in propertynames(a.diagnostics)
 x=getproperty(a.diagnostics,name);y=getproperty(b.diagnostics,name)
 if x isa Ref;compare("diagnostics_"*string(name),[x[]],[y[]]);else;compare("diagnostics_"*string(name),x,y);end
end
