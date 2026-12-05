"""Convert exchange-summed upstream strain Q to physical STF-news B and full K."""
from pathlib import Path
import csv,json
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
def news_b(q,w1,w2):
    return 1j*(w1+w2)*q/(2*np.sqrt(2)*w1*w2)
def read_run(path):
    out={}
    for r in csv.DictReader(open(path)):
        z=lambda name:complex(float(r[name+'_re']),float(r[name+'_im']))
        q,R=z('Q'),z('R');b=news_b(q,float(r['w1']),float(r['w2']))
        r.update(Q=q,R=R,B=b,C=-(-1)**int(r['mout'])*R*b)
        out[(r['triad'],int(r['cyclic']))]=r
    return out
def validate_runs(runs):
    full=['R1000','R2000','R4000','R8000','tol_tight_all','horizon_all','order_all','free_all','verne_all','source4_all','horizon6_only_all']
    t2=['tol1.0e-9','tol1.0e-11','order6','order12','horizon4','horizon6','source_horizon4','source_horizon5','free1','bothverne']
    for label in full+t2:
        if label not in runs:raise ValueError(f'missing numerical direction {label}')
        ids=['T1','T2','T3','T4'] if label in full else ['T2']
        expected={(t,k) for t in ids for k in (1,2,3)}
        if set(runs[label])!=expected:raise ValueError(f'incomplete/extra records in {label}')
        for r in runs[label].values():
            for name in ['Q','R','B','C']:
                if not np.isfinite(r[name]):raise ValueError(f'non-finite {name} in {label}')

def main():
    raw=ROOT/'data/raw/p2/v3'
    runs={p.stem.removeprefix('triads_'):read_run(p) for p in sorted(raw.glob('triads_*.csv'))}
    validate_runs(runs)
    finest=runs['R4000'];data=[]
    literature=np.loadtxt(ROOT/'external/BlackHoleNonlinearities.jl/figures/data/unequal/eee_22x22_to44.dat')
    # External physical-reference uncertainty floor, propagated to every channel.
    bench_rel=max(float(x[4]) for x in literature if any(abs(x[0]-a)<1e-9 and abs(x[1]-b)<1e-9 for a,b in [(.15,.25),(.25,.35),(.35,.45),(.2,.5)]))
    td=raw/'td_benchmark_exact.csv'
    if not td.exists():raise ValueError('missing independent TD complex benchmark')
    tr=next(csv.DictReader(open(td)));bench_rel=max(bench_rel,2*float(tr['relative_error'])+float(tr['TD_relerr']))
    for tid in ['T1','T2','T3','T4']:
        keys=[(tid,k) for k in (1,2,3)]
        if not all(k in finest for k in keys):raise ValueError(f'missing primary triad {tid}')
        rows=[finest[k] for k in keys];cs=[r['C'] for r in rows]
        result={'triad':tid,'omega1':float(rows[2]['w1']),'omega2':float(rows[2]['w2']),'omega3':-float(rows[2]['w1'])-float(rows[2]['w2']),'parity':'EEE','classification':'COMPLETE_PUBLISHED_EINSTEIN_PHYSICAL_STF_NEWS'}
        for j,(key,r) in enumerate(zip(keys,rows),1):
            for name in ['Q','R','B','C']:
                z=r[name];result[f'{name}{j}_re']=z.real;result[f'{name}{j}_im']=z.imag
            # Conservative sum of independent envelopes, including boundary sequences.
            err={}
            for label,others in runs.items():
                if label=='R4000' or key not in others:continue
                err[label]=abs(others[key]['C']-r['C'])
            for lab,val in err.items():result[f'u_C{j}_{lab}']=val
            result[f'u_C{j}_envelope']=sum(err.values())
            # Keep the sum of all observed differences, intentionally including
            # correlated/repeated variations. This overcounts rather than using
            # cancellation or an assumed asymptotic order to shrink uncertainty.
            for name in ['Q','B','R']:
                result[f'u_{name}{j}']=sum(abs(other[key][name]-r[name]) for lab,other in runs.items() if lab!='R4000' and key in other)
            sys=bench_rel*abs(r['C'])
            exchange=3e-6*abs(r['C'])
            result[f'u_C{j}_reference']=sys
            result[f'u_C{j}_exchange']=exchange
            result[f'u_C{j}']=sum(err.values())+sys+exchange+1e-10*abs(r['C'])
            result[f'u_Q{j}']+=bench_rel*abs(r['Q'])
            result[f'u_B{j}']+=bench_rel*abs(r['B'])
        K=sum(cs)
        for name,val in [('K_re',K.real),('K_im',K.imag),('K_abs',abs(K)),('cancellation',abs(K)/sum(map(abs,cs))),('u_K_envelope',sum(result[f'u_C{j}_envelope'] for j in (1,2,3)))]:result[name]=val
        result['K_phase_rad']=float(np.angle(K))
        result['eta_feedback_to_target']=(abs(cs[0])+abs(cs[1]))/abs(cs[2])
        result['u_K']=sum(result[f'u_C{j}'] for j in (1,2,3))
        result['significance']=abs(K)/result['u_K']
        result['benchmark_relative_floor']=bench_rel
        result['significance_envelope']=abs(K)/result['u_K_envelope'] if result['u_K_envelope'] else float('nan')
        data.append(result)
    if data:
        fields=list(dict.fromkeys(k for r in data for k in r))
        with open(ROOT/'results/p2_triads_v3.csv','w') as f:
            w=csv.DictWriter(f,fieldnames=fields,lineterminator="\n");w.writeheader();w.writerows(data)
        (ROOT/'results/p2_triads.csv').write_bytes((ROOT/'results/p2_triads_v3.csv').read_bytes())
    benchmark=[]
    for label,run in runs.items():
        for (tid,k),r in run.items():
            if k!=3:continue
            a,b=float(r['w1']),float(r['w2'])
            sel=literature[(abs(literature[:,0]-a)<1e-9)&(abs(literature[:,1]-b)<1e-9)]
            if len(sel)!=1:raise ValueError(f'missing/ambiguous published benchmark {tid}')
            row=sel[0];qref=complex(row[2],row[3]);delta=abs(r['Q']-qref)
            benchmark.append(dict(run=label,triad=tid,Q_re=r['Q'].real,Q_im=r['Q'].imag,reference_re=qref.real,reference_im=qref.imag,relative_complex_error=delta/abs(qref),phase_error_rad=np.angle(r['Q']/qref),published_rel_error=row[4]))
    if benchmark:
        with open(ROOT/'results/benchmarks/p2v3_complex.csv','w') as f:
            w=csv.DictWriter(f,fieldnames=list(benchmark[0]),lineterminator="\n");w.writeheader();w.writerows(benchmark)
    print(json.dumps(data,indent=2))
if __name__=='__main__':main()
