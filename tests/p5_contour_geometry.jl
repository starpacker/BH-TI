using Test
include("../src/jl/p5_contour_geometry.jl")
using .P5ContourGeometry
@testset "Exact symbolic closure and field lookup on frozen contour" begin
    @testset "bits=$bits" for bits in (256,384,512,640)
        setprecision(BigFloat,bits) do
            z=readlines(joinpath(@__DIR__,"../configs/p4_q4_binary.csv"))[2:end]
            parts=[split(row,',') for row in z]
            q=Complex{BigFloat}((parse(BigFloat,p[1])*BigFloat(2)^parse(Int,p[2]) for p in parts)...)
            rho=parse(BigFloat,"5e-25")
            for label in (".21",".23",".25",".27",".29"),node in 0:63
                a=Complex{BigFloat}(parse(BigFloat,label));s=q+rho*exp(2im*BigFloat(pi)*node/64);ws=(a,s-a,-s)
                keys=Set((l,zz) for (l,z) in zip((2,2,4),ws) for zz in (z,-z))
                for k in 1:3,exchange in (false,true)
                    i,j,u,v,w=signed_channel(ws,k;exchange)
                    @test ( (2,2,4)[k],w) in keys
                    @test w == -ws[k]
                    @test u==ws[i] && v==ws[j]
                    @test abs(u+v-w)<=16eps(BigFloat)*max(1,abs(u),abs(v))
                end
            end
        end
    end
end
