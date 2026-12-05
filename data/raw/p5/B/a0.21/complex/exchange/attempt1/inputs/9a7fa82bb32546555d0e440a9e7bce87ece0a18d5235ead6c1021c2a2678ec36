"""Phase5 independent direct-GR parameter extension of approved Phase4 path.

Numerical run body derived verbatim from p4_direct_residue.run except parameter,
actual tail polynomial order, actual horizon start and truthful metadata. Shared
DOP853 integration primitives are imported unchanged. No PathA or K input.
See reports/phase_05/DIRECT_ADAPTER_PROVENANCE.md. All errors empirical.
"""
import argparse,json,time,hashlib,resource,sys,os,subprocess,traceback
from pathlib import Path
import mpmath as mp
from p4_direct_residue import Horizon,FieldPath,outgoing,determinant,integrate,outgoing_coefficients,asymptotic_state,physical_residue
from p3_v9_source import coefficients_eee,source_eee,source_sha256
from p5_campaign import ROOT,load_registration,frozen_parameter,direct_spec,claim_attempt


def prepare(root,preregistered,a,variant):
    config=load_registration(root,preregistered)
    return frozen_parameter(a,config),direct_spec(config,variant)


def run(a_label,spec):
    start=time.time();mp.mp.dps=spec['source_digits']
    cert=json.loads((ROOT/'data/raw/p3/v9/jost_certificate_final.json').read_text())
    coords=cert['center_binary'];q=mp.mpc(*(mp.mpf(int(c[0]))*mp.mpf(2)**int(c[1]) for c in coords))
    a=mp.mpf(a_label);b=q-a;T=spec['tail_start'];N=spec['asymptotic_order'];tol=float(spec['ode_tolerance']);quad=spec['quadrature_order'];panel=mp.mpf(spec['panel'])
    cf=coefficients_eee(2,2,4,2,2,a,b,backend=(mp.mpc,mp.sqrt,mp.pi,mp.j),**spec.get('cfree',{}))
    scales=[mp.mpc(*z) for z in spec.get('homogeneous_scales',[[1,0],[1,0],[1,0]])]
    ha=Horizon(a,2,tol,scale=scales[0]);hb=Horizon(b,2,tol,scale=scales[1]);hq=Horizon(q,4,tol,scale=scales[2]);oq=outgoing(q,4,T,N,tol)
    top=mp.mpc(3,T);na=FieldPath(a,2,1,3,top,ha(mp.mpf(3)),tol);nb=FieldPath(b,2,1,3,top,hb(mp.mpf(3)),tol)
    x3=3+2*mp.log(mp.mpf(1)/2);Aout=mp.exp(-2j*q*x3)*hq(mp.mpf(3))[0]/oq(mp.mpf(3))[0];C=1/Aout
    def horizon_integrand(logy):
        y=mp.exp(logy);r=2+y;f=y/r;n1,p1=ha(r);n2,p2=hb(r);nq,_=hq(r)
        x=r+2*mp.log(y/2)
        return C*nq*source_eee(cf,n1,(p1-1j*a*n1)/f,n2,(p2-1j*b*n2)/f,r)*mp.exp(-2j*q*x)*r
    eps=mp.mpf(spec['horizon_start']);split=mp.log(mp.mpf(spec['horizon_cutoff']))
    ih=integrate(horizon_integrand,mp.log(eps),split,quad,panel)+integrate(horizon_integrand,split,0,quad,panel)
    # Independent leading analytic EF coefficient; error is estimated, not certified.
    hsmall=horizon_integrand(mp.log(eps))/(1-4j*q)
    hsmall2=horizon_integrand(mp.log(eps/10))/(1-4j*q)
    # Both normalized leading coefficients should agree; retain their discrepancy.
    horizon_leading_consistency=abs(hsmall-(10**(1-4j*q))*hsmall2)
    def vertical(t):
        r=mp.mpc(3,t);f=1-2/r;n1,p1=na(r);n2,p2=nb(r);m,_=oq(r)
        return 1j*m*source_eee(cf,n1,(p1-1j*a*n1)/f,n2,(p2-1j*b*n2)/f,r)/f
    iv=integrate(vertical,0,T,quad,panel)
    # Independently evaluate the complete finite-polynomial source tail by
    # t=T/y quadrature, rather than reading the analytic interval tail result.
    tailN=spec['source_tail_order'];pa=outgoing_coefficients(-a,2,tailN);pb=outgoing_coefficients(-b,2,tailN);ps=outgoing_coefficients(q,4,tailN)
    ga=na(top)[0]/asymptotic_state(pa,top)[0];gb=nb(top)[0]/asymptotic_state(pb,top)[0]
    def transformed_tail(y):
        t=mp.mpf(T)/y;r=mp.mpc(3,t);f=1-2/r
        n1,p1=asymptotic_state(pa,r);n2,p2=asymptotic_state(pb,r);m,_=asymptotic_state(ps,r)
        return ga*gb*1j*m*source_eee(cf,n1,(p1-1j*a*n1)/f,n2,(p2-1j*b*n2)/f,r)/f*T/y**2
    tail=integrate(transformed_tail,0,1,max(quad,32),1)
    overlap=ih+hsmall+iv+tail
    ain=[]
    for z,h in [(a,ha),(b,hb)]:
        o=outgoing(z,2,T,N,tol);n,p=h(mp.mpf(3));m,pm=o(mp.mpf(3))
        ain.append((n*pm-p*m+2j*z*n*m)/(2j*z))
    derivative=[]
    for delta in (mp.mpf('.0001'),mp.mpf('.00003'),mp.mpf('.00001')):
        plus,_,_=determinant(q+delta,4,T,N,tol,scale=scales[2]);minus,_,_=determinant(q-delta,4,T,N,tol,scale=scales[2])
        derivative.append((plus-minus)/(2*delta))
    dprime=derivative[-1];B=physical_residue(overlap,Aout,dprime,ain[0],ain[1],a,b)
    pair=lambda z:[mp.nstr(mp.re(z),45),mp.nstr(mp.im(z),45)]
    result=dict(status='EXECUTED_DIRECT_GR_RESIDUE_ESTIMATED_ERRORS',spec=spec,a=a_label,q=pair(q),
        physical_B_residue=pair(B),full_source_overlap=pair(overlap/(scales[0]*scales[1])),raw_scaled_source_overlap=pair(overlap),homogeneous_scales=[pair(z) for z in scales],finite_horizon=pair(ih),horizon_leading_tail=pair(hsmall),horizon_leading_consistency=mp.nstr(horizon_leading_consistency,20),horizon_leading_start=spec['horizon_start'],horizon_leading_check=mp.nstr(eps/10,15),
        finite_vertical=pair(iv),infinity_tail=pair(tail),Aout_q=pair(Aout),parent_Ain=[pair(z) for z in ain],
        Dprime=pair(dprime),Dprime_step_variants=[pair(z) for z in derivative],
        phase3_source_sha256=source_sha256(),source_code_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        method='independent DOP853 fields, Gauss-Legendre full-source integration, numerical transformed infinity tail and direct physical master-news factors',
        error_status='estimated numerical uncertainties; interval certificate comparator is separately evaluated, never used as a target input',
        target_identity_used=False,elapsed_seconds=time.time()-start,peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        python=sys.version)
    return result


def main():
    p=argparse.ArgumentParser();p.add_argument('--a',required=True);p.add_argument('--variant',required=True);p.add_argument('--preregistered',required=True);p.add_argument('--outdir',required=True,type=Path);args=p.parse_args()
    a,spec=prepare(ROOT,args.preregistered,args.a,args.variant)
    if subprocess.check_output(['git','diff','HEAD','--','src','tests','configs'],cwd=ROOT):raise ValueError('commit executable changes before production')
    inputs=['configs/p5_preregister.yaml','configs/frozen_predictions.yaml','data/raw/p3/v9/jost_certificate_final.json']
    inputs += [str(f.relative_to(ROOT)) for f in sorted((ROOT/'src').glob('*.py'))]
    inputs += ['external/BlackHoleNonlinearities.jl/jl/generated/SourceEEE.jl']
    hashes={f:hashlib.sha256((ROOT/f).read_bytes()).hexdigest() for f in inputs}
    started=time.time();record=dict(status='RUNNING_NOT_VALIDATED',a=a,variant=args.variant,spec=spec,preregistration=args.preregistered,implementation_commit=subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip(),argv=sys.argv,input_sha256=hashes,started_unix=started,pid=os.getpid(),environment={k:os.environ.get(k) for k in ('PYTHONPATH','OPENBLAS_NUM_THREADS')})
    out=claim_attempt(args.outdir.resolve(),record);archive=out/'inputs';archive.mkdir()
    for f,h in hashes.items():
        target=archive/h
        if not target.exists():target.write_bytes((ROOT/f).read_bytes())
    code=1
    try:
        result=run(a,spec)
        with (out/'result.json').open('x') as f:json.dump(result,f,indent=2);f.write('\n')
        code=0
        print(json.dumps({'a':a,'variant':args.variant,'status':result['status'],'physical_B_residue':result['physical_B_residue'],'elapsed_seconds':result['elapsed_seconds']}),flush=True)
    except Exception:
        with (out/'failure.txt').open('x') as f:traceback.print_exc(file=f)
        raise
    finally:
        u=resource.getrusage(resource.RUSAGE_SELF)
        record.update(returncode=code,status='EXECUTED_NOT_VALIDATED' if code==0 else 'FAILED_PRESERVED',wall_seconds=time.time()-started,user_seconds=u.ru_utime,system_seconds=u.ru_stime,maxrss_KiB=u.ru_maxrss)
        with (out/'resources.json').open('x') as f:json.dump(record,f,indent=2);f.write('\n')

if __name__=='__main__':main()
