using Test
include("../src/jl/p4_complex_fields.jl")
const CF=P4ComplexFields
setprecision(BigFloat,256)
@testset "signed frequency cache preserves physical equality at zero" begin
    a=Complex{BigFloat}(big".25")
    s=Complex{BigFloat}(big".6")
    ws=(a,s-a,-s);ells=(2,2,4)
    key=isdefined(CF,:frequency_key) ? CF.frequency_key : (l,z)->(l,z)
    fields=Dict(key(l,zz)=>zz for (l,z) in zip(ells,ws) for zz in (z,-z))
    @test isequal(key(2,-a),key(2,Complex{BigFloat}(-big".25",big"0")))
    for k in 1:3
        ij=filter(!=(k),1:3)
        @test haskey(fields,key(ells[k],ws[ij[1]]+ws[ij[2]]))
    end
    @test key(2,a)!=key(2,a+big"1e-50")
end
