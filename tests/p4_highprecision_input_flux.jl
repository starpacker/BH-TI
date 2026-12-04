using Test
include("../src/jl/p4_highprecision_input_flux.jl")
include("../src/jl/p4_packet_profile.jl")
const HF=P4HighPrecisionInputFlux
const PP=P4PacketProfile
@testset "high precision causal compact INPUT flux" begin
    setprecision(BigFloat,192) do
        nodes,weights=HF.gauss_rule(8)
        for n in 0:15
            actual=sum(weights[j]*nodes[j]^n for j in eachindex(nodes))
            target=isodd(n) ? BigFloat(0) : BigFloat(2)/(n+1)
            @test abs(actual-target)<big"1e-50"
        end
    end
    path=joinpath(@__DIR__,"../data/raw/p4/highprecision_input_flux_fixture/prefixes.csv")
    lines=readlines(path);names=split(lines[1],',');rows=[Dict(zip(names,split(line,','))) for line in lines[2:end]]
    for name in unique(row["name"] for row in rows)
        records=filter(row->row["name"]==name,rows);row=records[1]
        packet(s)=PP.InputPacket(parse(Int,row["ell"*s]),parse(Float64,row["omega"*s]),parse(Float64,row["A"*s]);width=parse(Float64,row["width"]))
        left=packet("1");right=packet("2");h=left.width==64 ? .1 : .01
        table=HF.FluxTable(left,right;step=h,bits=192,order=8)
        for row in records
            v=parse(Float64,row["v"]);expected=complex(parse(BigFloat,row["flux_re"]),parse(BigFloat,row["flux_im"]))
            actual=HF.sample_big_node(table,v)
            @test abs(actual-expected)<big"1e-27"
            @test abs(HF.sample(table,v)-ComplexF64(expected))<big"1e-27"+5eps(Float64)*abs(expected)
        end
        @test HF.sample(table,-7left.width)==0
        @test HF.sample(table,7left.width)==ComplexF64(table.values_big[end])
        @test abs(table.values_big[end])>0
        @test table.bits==192
        @test_throws ArgumentError HF.sample(table,Inf)
        @test_throws ArgumentError HF.sample_big_node(table,.012345)
        @test_throws ArgumentError HF.FluxTable(left,right;step=h,bits=64)
        # Independent numerical derivative of the prefix at a nonnode time.
        t=.12345;delta=1e-5
        derivative=(HF.sample(table,t+delta)-HF.sample(table,t-delta))/(2delta)
        actual=PP.chi_derivatives(left,t,2)[3]*PP.chi_derivatives(right,t,2)[3]
        @test abs(derivative-actual)<2e-6*max(abs(actual),1e-14)
    end
end
