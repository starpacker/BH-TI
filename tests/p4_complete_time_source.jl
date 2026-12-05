using Test,SHA
include("../src/jl/p4_complete_time_source.jl")
const CS=P4CompleteTimeSource
@testset "complete source runtime vs original Einstein evaluator" begin
    path=joinpath(@__DIR__,"../data/raw/p4/complete_time_source_fixture/values.csv")
    lines=readlines(path);names=split(lines[1],',');rows=[Dict(zip(names,split(line,','))) for line in lines[2:end]]
    for row in rows
        domain=Symbol(row["domain"]);coordinate=parse(Float64,row["coordinate"])
        inventory=CS.load_inventory(joinpath(@__DIR__,"..",row["inventory"]);expected_sha256=row["inventory_sha256"])
        @test inventory.domain==domain
        table=CS.SourceTable(inventory,[coordinate];angular_factor=parse(Float64,row["angular_factor"]))
        u=complex(parse(Float64,row["u_re"]),parse(Float64,row["u_im"]));v=complex(parse(Float64,row["v_re"]),parse(Float64,row["v_im"]))
        left=zeros(ComplexF64,1,28);right=copy(left)
        for (z,target,side) in ((u,left,"left"),(v,right,"right"))
            phi=complex(parse(Float64,row[side*"_phi_re"]),parse(Float64,row[side*"_phi_im"]))
            b=complex(parse(Float64,row[side*"_basis1_re"]),parse(Float64,row[side*"_basis1_im"]))
            for k in 0:6
                target[1,CS.slot(0,k,0)]=(-im*z)^(k-1)*phi
                target[1,CS.slot(0,k,1)]=(-im*z)^(k-1)*phi/(1-4im*z)
                target[1,CS.slot(1,k,0)]=(-im*z)^(k-1)*b
            end
        end
        c0=zeros(ComplexF64,1);c1=copy(c0);CS.evaluate!(c0,c1,table,left,right)
        actual=c0[1]+c1[1]/(-im*(u+v));expected=complex(parse(Float64,row["expected_re"]),parse(Float64,row["expected_im"]))
        @test abs(actual-expected)<1e-10*max(1,abs(expected))
        CS.evaluate!(c0,c1,table,(.3+.2im)*left,(-.7+.1im)*right)
        @test abs(c0[1]+c1[1]/(-im*(u+v))-(.3+.2im)*(-.7+.1im)*expected)<1e-10*max(1,abs(expected))
    end
    row=rows[1];inventory=CS.load_inventory(joinpath(@__DIR__,"..",row["inventory"]);expected_sha256=row["inventory_sha256"])
    @test_throws ArgumentError CS.load_inventory(joinpath(@__DIR__,"..",row["inventory"]);expected_sha256="0"^64)
    @test_throws ArgumentError CS.SourceTable(inventory,[NaN];angular_factor=1.)
    @test_throws ArgumentError CS.slot(0,7,0)
    @test_throws ArgumentError CS.slot(2,0,0)
    table=CS.SourceTable(inventory,[2.];angular_factor=1.)
    @test_throws ArgumentError CS.evaluate!(zeros(ComplexF64,1),zeros(ComplexF64,1),table,zeros(ComplexF64,1,27),zeros(ComplexF64,1,28))
end
