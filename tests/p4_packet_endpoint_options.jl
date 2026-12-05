using Test
# Evaluate the production option helpers without loading/evaluating a source job.
ast=Meta.parseall(read(joinpath(@__DIR__,"../src/jl/p4_packet_fd_run.jl"),String))
for expression in ast.args
    if expression isa Expr && expression.head==:function
        name=expression.args[1].args[1]
        name in (:endpoint_options,:endpoint_metadata) && eval(expression)
    elseif expression isa Expr && expression.head==:(=) && expression.args[1] isa Expr
        expression.args[1].args[1]==:quad_order && eval(expression)
    end
end
@testset "actual endpoint option helpers" begin
    legacy=Dict("asymptotic_order"=>"8")
    @test endpoint_options(legacy,false)==NamedTuple()
    @test quad_order(legacy)==8
    p=Dict("horizon_exponent"=>"5","source_cutoff_exponent"=>"4","quad_order"=>"8")
    @test endpoint_options(p,true)==(rmin=5,quad_rmin=4)
    @test quad_order(p)==8
    io=IOBuffer();endpoint_metadata(io,p,true)
    @test String(take!(io))=="horizon_exponent=5 source_cutoff_exponent=4 quad_order=8\n"
    endpoint_metadata(io,legacy,false);@test isempty(take!(io))
    p["source_cutoff_exponent"]="5";@test endpoint_options(p,true)==(rmin=5,quad_rmin=5)
    p["source_cutoff_exponent"]="6";@test_throws ErrorException endpoint_options(p,true)
    p["source_cutoff_exponent"]="0";@test_throws ErrorException endpoint_options(p,true)
end
