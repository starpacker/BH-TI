include(joinpath(@__DIR__,"../src/jl/p4_production.jl"))
using Test
function integration(out)
  kw=(rmax=2000.,atol=1e-10,rtol=1e-10,quad_rtol=1e-10,oo=8,
      solver_lin="verne",solver_scd="verne",rmin=5.,quad_rmin=3.)
  open(out,"w") do io
    println(io,"case,cyclic,B_re,B_im,R_re,R_im,C_re,C_im,K_re,K_im,reality_absolute,reality_normalized")
    z=p4_cyclic((('E',2,2,.25),('E',2,2,.35),('E',4,-4,-.60));kw...)
    for k in 1:3
      d=z.channels[k]
      println(io,join(("T2_development",k,real(d.B),imag(d.B),real(d.R_at_negative_output),imag(d.R_at_negative_output),real(z.C[k]),imag(z.C[k]),real(z.K),imag(z.K),0,0),','));flush(io)
    end
    for (label,p1,l1,m1,w1,p2,l2,m2,w2,po,lo) in
        (("signed_eoo",'E',2,2,.25,'B',4,-4,-.60,'B',2),
         ("signed_eoe",'E',2,2,.25,'B',2,-2,.35,'E',3))
      f=p4_scatter((p1,l1,m1,w1),(p2,l2,m2,w2),lo,po;kw...)
      g=p4_scatter((p1,l1,-m1,-w1),(p2,l2,-m2,-w2),lo,po;kw...)
      # Three-index tensor harmonic signs: m_out=m1+m2, so net sign is1.
      err=abs(g.B-conj(f.B));normerr=err/max(1.,abs(f.B))
      println(io,join((label,0,real(f.B),imag(f.B),0,0,0,0,0,0,err,normerr),','));flush(io)
      @test normerr <= 1e-5
    end
    @test_throws ArgumentError p4_scatter(('B',2,2,.25),('B',2,2,.35),4,'B';kw...)
    # Guard test is not a numerical GR BBB experiment.
  end
end
integration(ARGS[1])
