using Test,LinearAlgebra
include(joinpath(ENV["P5_CORE_SNAPSHOT"],"src/jl/p4_coupled_initial_data.jl"))
include(joinpath(@__DIR__,"../src/jl/p5_composite_initial.jl"))
const P=P5CompositeInputs
@testset "Input superposition only; no GR solution claim" begin
    a=P.PP.InputPacket(2,.25,.1;width=1.)
    b=P.PP.InputPacket(2,.35,.2;width=1.)
    s=P.CompositePacket([a,b])
    for v in [-6.,-5.1,-.5,0.,.3,5.1,6.],order in 0:6
        @test P.PP.chi_derivatives(s,v,order)==P.PP.chi_derivatives(a,v,order)+P.PP.chi_derivatives(b,v,order)
    end
    da=P.D.InitialData(a;order=3,primitive_step=.25)
    db=P.D.InitialData(b;order=3,primitive_step=.25)
    ds=P.D.InitialData(s;order=3,primitive_step=.25)
    for v in [-7.,-5.1,0.,2.13,6.,7.,12.]
        x=P.D.coefficients(ds,v)[1];y=P.D.coefficients(da,v)[1]+P.D.coefficients(db,v)[1]
        @test norm(x-y)<=1e-12*max(1,norm(y))
    end
    setprecision(BigFloat,192) do
        bs=P.HF.BigInput(s);ba=P.HF.BigInput(a);bb=P.HF.BigInput(b)
        for v in BigFloat.([-6.,-5.1,0.,2.,5.1,6.])
            @test P.HF.chi_second(bs,v)==P.HF.chi_second(ba,v)+P.HF.chi_second(bb,v)
        end
    end
    fs=P.HF.FluxTable(s,s;step=.5,bits=192,order=8)
    faa=P.HF.FluxTable(a,a;step=.5,bits=192,order=8)
    fab=P.HF.FluxTable(a,b;step=.5,bits=192,order=8)
    fbb=P.HF.FluxTable(b,b;step=.5,bits=192,order=8)
    @test norm(fs.values-faa.values-2fab.values-fbb.values)<1e-13
end
