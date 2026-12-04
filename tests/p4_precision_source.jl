using Test
const target=joinpath(@__DIR__,"../src/jl/p4_precision_source.jl")
@test isfile(target)
include(target)
using .P4PrecisionSource
setprecision(BigFloat,384)
parsec(a,b)=Complex{BigFloat}(parse(BigFloat,a),parse(BigFloat,b))
@testset "full pinned source precision, independent exact-angular Python fixture" begin
  rows=readlines(joinpath(@__DIR__,"../data/raw/p4/precision_source_fixture.csv"))
  for line in rows[2:end]
    x=split(line,',');l1,l2,l,m1,m2=parse.(Int,x[1:5])
    w1=parsec(x[6],x[7]);w2=parsec(x[8],x[9]);r=parsec(x[10],x[11])
    p1=parsec(x[12],x[13]);d1=parsec(x[14],x[15]);p2=parsec(x[16],x[17]);d2=parsec(x[18],x[19]);expected=parsec(x[20],x[21])
    cf=P4PrecisionSource.coefficients_eee(l1,l2,l,m1,m2,w1,w2)
    got=P4PrecisionSource.source_eee(cf,p1,d1,p2,d2,r)
    @test abs(got-expected)<=big"1e-75"*max(one(BigFloat),abs(expected))
  end
  @test P4PrecisionSource.source_hash()=="f3e87b816478b8a540a6caf3668fb827cd205917623ff62be4f462c409045327"
end
