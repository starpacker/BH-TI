using Test
include("bhti_qfactor.jl")
@testset "clean physical replay" begin
 cs=ComplexF64[]
 ws=(.25,.35,-.6);ls=(2,2,4);ms=(2,2,-4)
 for k in 1:3
  i,j=filter(!=(k),1:3)
  z=_qfactor_signed("eee",(ls[i],ms[i],ws[i]),(ls[j],ms[j],ws[j]),ls[k];rmax=4000.0)
  R=conj(z.aout_hom/z.ain_hom)
  B=im*(ws[i]+ws[j])*z.Qin/(2sqrt(2)*ws[i]*ws[j])
  push!(cs,-R*B)
  @test z.wronskian_error<1e-7
 end
 println("C=",cs," K=",sum(cs))
 @test abs(sum(cs)-(0.062281688735962265+0.009984614511421408im))<1e-8
 @test_throws ArgumentError _qfactor_signed("ooo",(2,2,.25),(2,2,.35),4)
end
