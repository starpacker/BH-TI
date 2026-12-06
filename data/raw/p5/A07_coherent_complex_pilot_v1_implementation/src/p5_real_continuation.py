"""All five actual real-data continuation diagnostics. Not finite packets.

Same approved analytic bound and frozen domain; no complex nonlinear
answer, direct residue or fitted prior enters the real-data reconstruction.
"""
import argparse,csv,hashlib,json
from pathlib import Path
import mpmath as mp
from p5_campaign import ROOT,load_registration,exact_pole_center
from p4_real_continuation import validate_real_rows,rect_to_disk,blaschke,noisy_disk,cardinal_condition

def build():
    mp.mp.dps=120;c=load_registration(ROOT,'129dd04e8d224dac4bb8b8831b17540f6f5eeb02');rd=c['experiment_B']['real_data']
    cert=json.loads((ROOT/'data/raw/p3/v9/jost_certificate_final.json').read_text());q=exact_pole_center(cert);target=rect_to_disk(q)
    batch=ROOT/'data/raw/p5/B_real_batch_v1';resources=json.loads((batch/'resources.json').read_text())
    if any(r['returncode']!=0 for r in resources['workers']):raise ValueError('actual real campaign incomplete')
    z=lambda r,name:mp.mpc(r[name+'_re'],r[name+'_im']);text=lambda x:mp.nstr(x,45);pair=lambda x:[text(x.real),text(x.imag)]
    result=[];lineage=[]
    for param in c['experiment_B']['parameters']:
        a=param['a'];data={}
        for radius,tolerance,order in zip(rd['radius_profiles'],rd['tolerances'],rd['quad_orders']):
            directory=ROOT/f'data/raw/p5/B/a{a}/real/R{radius}/attempt1';claim=json.loads((directory/'claim.json').read_text())
            if claim['a']!=a or claim['radius']!=radius or claim['tolerance']!=tolerance or claim['quadrature_order']!=order:raise ValueError('unregistered actual real profile')
            if not (directory/'data_complete.txt').is_file():raise ValueError('partial actual real dataset')
            rows=list(csv.DictReader((directory/'data_kernel.csv').open()));channels=list(csv.DictReader((directory/'data_channels.csv').open()));validate_real_rows(rows,channels)
            data[radius]=rows;lineage.append(dict(directory=str(directory.relative_to(ROOT)),sha256={name:hashlib.sha256((directory/name).read_bytes()).hexdigest() for name in ['claim.json','data_kernel.csv','data_channels.csv','data_complete.txt']}))
        finest=data[8000];nodes=[rect_to_disk(mp.mpf(r['s'])) for r in finest];values=[z(r,'H') for r in finest];errors=[]
        for node,r in enumerate(finest):
            # Absolute cyclic/normalization changes are added before K
            # cancellation. These are empirical, not total data enclosures.
            error=mp.mpf(0)
            for left,right in [(2000,4000),(4000,8000)]:
                L,R=data[left][node],data[right][node]
                if L['s']!=r['s'] or R['s']!=r['s']:raise ValueError('different frozen sampling lattice')
                PL,PR=mp.mpf(L['P']),mp.mpf(R['P'])
                error+=sum(abs(PR)*abs(z(L,'C'+str(k))-z(R,'C'+str(k)))+abs(PL-PR)*abs(z(L,'C'+str(k))) for k in [1,2,3])
            errors.append(error)
        available=list(range(17));ordering=[]
        while available:
            j=min(available,key=lambda k:abs(blaschke(target,nodes[k]))) if not ordering else max(available,key=lambda k:mp.fprod(abs(blaschke(nodes[k],nodes[t])) for t in ordering))
            ordering.append(j);available.remove(j)
        cases=[]
        for count in rd['node_counts']:
            idx=ordering[:count];ns=[nodes[j] for j in idx];vs=[values[j] for j in idx];es=[errors[j] for j in idx]
            for M in rd['prior_M']:
                r=noisy_disk(ns,vs,es,target,mp.mpf(M));packed={k:pair(v) if k in ['center','exact_center'] else text(v) if isinstance(v,(mp.mpf,mp.mpc)) else v for k,v in r.items()}
                cases.append(dict(count=count,M=M,indices=idx,**packed))
        B,weights,boundary=cardinal_condition(nodes,target)
        gain=sum(abs(v) for v in weights)+abs(B)*sum(boundary)
        result.append(dict(a=a,role=param.get('role'),H_data=[pair(v) for v in values],empirical_H_hierarchy_errors=[text(e) for e in errors],data_error_scope='Only observed radial/tolerance/quadrature cyclic and P sensitivities; unisolated source arithmetic, physical measurement and finite-packet errors remain additional. These are not certified total errors.',cases=cases,full_grid_blaschke_modulus=text(abs(B)),full_grid_noise_bound_gain=text(gain),zero_noise_remainder_at_smallest_M=text(2*mp.mpf(rd['prior_M'][0])*abs(B)),max_abs_H_data=text(max(map(abs,values))),finite_packet_measurement=False,residue_reconstruction_accepted=False))
    return dict(status='ACTUAL_FIVE_PARAMETER_REAL_STATIONARY_DIAGNOSTICS_NO_FINITE_PACKET_INVERSION',rows=result,lineage=lineage,retained_old_assessment='data/raw/p4/real_continuation_assessment.json',prior_scope='Independently declared conditional M only; no certified uniform GR inverse-class norm. Nominal incompatibility is not physical class exclusion.',scope='H(q) conditional continuation diagnostics from real stationary full-source data; not a successful physical residue measurement',source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),complex_nonlinear_data_input=False,direct_residue_input=False,physical_information_loss_proved=False,Route_O='BLOCKED',P5_4_gate_awarded=False)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--out',type=Path,required=True);a=p.parse_args();r=build()
    with a.out.open('x') as f:json.dump(r,f,indent=2);f.write('\n')
    for row in r['rows']:print(row['a'],row['full_grid_noise_bound_gain'],[case['status'] for case in row['cases']])
