"""Full cyclic data validation/assembly for Phase5. No direct-residue input.

Numerical geometry/Green/tail factors inherited from approved Phase4; new
parameter and node-window checks bind actual worker records. These checks do
not certify the solution error. Positive uncertainty ledger is separate.
"""
import argparse,csv,hashlib,json,re
from pathlib import Path
from collections import defaultdict
import mpmath as mp
from p4_tail_moments import tail_moment
from p4_complex_absorption import contour_residue,pair,SOURCE_PIN
from p5_campaign import ROOT,load_registration,complex_spec,frozen_parameter


def validate_geometry(a_label,spec,first,stop,rows,tails):

    """Fail closed on the physical labels, frozen geometry and sector inventory.

    This validates numerical provenance, not the accuracy of the GR solution.
    """
    nodes,degree=spec['nodes'],spec['tailN'];tol=mp.mpf('1e-65')
    for row in rows+tails:
        if any(not mp.isfinite(mp.mpf(value)) for value in row.values()):
            raise ValueError('nonfinite raw solver value')
    for row in rows:
        if not 0<=mp.mpf(row['Wronskian_error'])<=mp.mpf('1e-12'):
            raise ValueError('failed Wronskian consistency screen')
        if any(mp.mpf(row[name])<0 for name in ('field_final_term','structural_roundoff','horizon_consistency')):
            raise ValueError('negative numerical diagnostic')
    z=lambda r,a,b:mp.mpc(r[a],r[b])
    binary=list(csv.DictReader((ROOT/'configs/p4_q4_binary.csv').read_text().splitlines()))
    # Config fields are intentionally read positionally, matching the pinned
    # Julia loader, rather than converting the exact center through Float64.
    parts=[list(r.values()) for r in binary]
    center=mp.mpc(*(mp.mpf(int(r[0]))*mp.power(2,int(r[1])) for r in parts))
    expected={(j,k) for j in range(first,stop) for k in (1,2,3)}
    keys=[(int(r['node']),int(r['cyclic'])) for r in rows]
    if len(keys)!=len(expected) or set(keys)!=expected:raise ValueError('incomplete/duplicate cyclic grid')
    bykey=dict(zip(keys,rows));a=mp.mpf(a_label)
    for (node,k),r in bykey.items():
        s=z(r,'s_re','s_im')
        wanted=center+mp.mpf('5e-25')*mp.exp(2j*mp.pi*node/nodes)
        if not mp.isfinite(s) or abs(s-wanted)>tol:raise ValueError('frozen contour/frequency mismatch')
        ws=(a,s-a,-s);ij=[j for j in range(3) if j!=k-1]
        if spec['exchange']:ij.reverse()
        u=z(r,'u_re','u_im');v=z(r,'v_re','v_im');w=z(r,'w_re','w_im')
        if max(abs(u-ws[ij[0]]),abs(v-ws[ij[1]]),abs(w+ws[k-1]),abs(u+v-w))>tol:
            raise ValueError('incorrect signed cyclic frequency')
        ells=(2,2,4);atoh=lambda l:mp.sqrt((l-1)*l*(l+1)*(l+2))/2
        factor=atoh(ells[k-1])/(atoh(ells[ij[0]])*atoh(ells[ij[1]]))
        if abs(mp.mpf(r['atoh_ratio'])-factor)>tol:raise ValueError('physical strain normalization mismatch')
    seen=set()
    for t in tails:
        key=int(t['node']),int(t['cyclic']);signs=tuple(int(t[s]) for s in ('signout','sign1','sign2'));n=int(t['n'])
        token=(*key,*signs,n)
        if key not in bykey or signs not in {(a,b,c) for a in (-1,1) for b in (-1,1) for c in (-1,1)} or not 2<=n<=degree or token in seen:
            raise ValueError('unexpected/duplicate exterior tail row')
        seen.add(token);r=bykey[key];u=z(r,'u_re','u_im');v=z(r,'v_re','v_im')
        tau=(signs[0]+signs[1])*u+(signs[0]+signs[2])*v
        if abs(z(t,'tau_re','tau_im')-tau)>tol:raise ValueError('incorrect exterior signed phase')
    if len(seen)!=(stop-first)*3*8*(degree-1):raise ValueError('incomplete exterior tail inventory')



def assemble_values(rows,tails,spec):
    grouped=defaultdict(list)
    for row in tails:grouped[int(row['node']),int(row['cyclic'])].append(row)
    results=[];moment_cache={}
    for row in rows:
        node=int(row['node']);k=int(row['cyclic']);ts=grouped[node,k]
        signs={tuple(int(t[s]) for s in ('signout','sign1','sign2')) for t in ts}
        if signs!={(a,b,c) for a in (-1,1) for b in (-1,1) for c in (-1,1)}:raise ValueError('missing actual exterior sign sector')
        z=lambda d,re,im:mp.mpc(d[re],d[im])
        tail=mp.mpc(0);sectors=defaultdict(lambda:mp.mpc(0))
        for t in ts:
            tau=z(t,'tau_re','tau_im');n=int(t['n']);R=spec['R']
            key=(tau,n,R)
            if key not in moment_cache:moment_cache[key]=tail_moment(tau,n,R)
            value=z(t,'weight_re','weight_im')*z(t,'coefficient_re','coefficient_im')*moment_cache[key]
            tail+=value;sectors[str(tuple(int(t[s]) for s in ('signout','sign1','sign2')))]+=value
        finite=z(row,'finite_re','finite_im');integral=finite+tail
        u=z(row,'u_re','u_im');v=z(row,'v_re','v_im');w=z(row,'w_re','w_im')
        D=z(row,'D_re','D_im');ai1=z(row,'Ain1_re','Ain1_im');ai2=z(row,'Ain2_re','Ain2_im');Rref=z(row,'R_re','R_im')
        if abs(u+v-w)>mp.mpf('1e-65') or any(x==0 for x in (D,ai1,ai2,u,v,w)):raise ValueError('invalid actual signed channel/divisor')
        Q=mp.mpf(row['atoh_ratio'])*integral/(D*ai1*ai2)
        B=1j*w*Q/(2*mp.sqrt(2)*u*v);C=-Rref*B
        results.append(dict(node=node,cyclic=k,s=pair(z(row,'s_re','s_im')),u=pair(u),v=pair(v),w=pair(w),
                            Q=pair(Q),B=pair(B),R=pair(Rref),C=pair(C),
                            finite_integral=pair(finite),infinity_integral=pair(tail),complete_integral=pair(integral),
                            exterior_sectors={key:pair(value) for key,value in sectors.items()},
                            Wronskian_error=row['Wronskian_error'],field_final_term=row['field_final_term'],structural_roundoff=row['structural_roundoff'],horizon_consistency=row['horizon_consistency']))
    points=[]
    for node in sorted({r['node'] for r in results}):
        rr=sorted((r for r in results if r['node']==node),key=lambda r:r['cyclic'])
        if [r['cyclic'] for r in rr]!=[1,2,3]:raise ValueError('missing/duplicate actual cyclic contribution')
        C=[mp.mpc(*r['C']) for r in rr];points.append(dict(node=node,s=rr[0]['s'],C=[pair(z) for z in C],K=pair(sum(C))))
    return results,points


def load_attempt(directory):
    directory=Path(directory)
    resource_path=directory/'resources.json'
    if not resource_path.is_file():raise ValueError('attempt lacks terminal resource evidence; do not use running/partial data')
    resource=json.loads(resource_path.read_text())
    if resource.get('returncode')!=0:raise ValueError('failed attempt remains preserved, not accepted as contour data')
    claim=json.loads((directory/'claim.json').read_text())
    config=load_registration(ROOT,claim['preregistration']);a=frozen_parameter(claim['a'],config);spec=complex_spec(config,claim['profile'])
    if claim['spec']!=spec or resource['input_sha256']!=claim['input_sha256']:raise ValueError('worker profile or dependency binding mismatch')
    for name,h in claim['input_sha256'].items():
        path=directory/'inputs'/h
        if not path.is_file() or hashlib.sha256(path.read_bytes()).hexdigest()!=h:raise ValueError('missing/corrupt immutable source archive: '+name)
    metadata=(directory/'data_metadata.txt').read_text()
    def capture(pattern):
        match=re.search(pattern,metadata)
        if not match:raise ValueError('missing worker provenance metadata: '+pattern)
        return match[1]
    if capture(r'\ba=([^\s]+)')!=a:raise ValueError('actual worker a mismatch')
    if capture(r'\bpreregistration=([0-9a-f]+)')!=claim['preregistration']:raise ValueError('registration metadata mismatch')
    if capture(r'\bsource_sha256=([0-9a-f]{64})')!=SOURCE_PIN:raise ValueError('complete source pin mismatch')
    if capture(r'\bphase5_adapter_sha256=([0-9a-f]{64})')!=claim['input_sha256']['src/jl/p5_complex_kernel.jl']:raise ValueError('actual worker adapter not archived version')
    if capture(r'\badapter_sha256=([0-9a-f]{64})')!=claim['input_sha256']['src/jl/p4_precision_source.jl']:raise ValueError('source arithmetic adapter mismatch')
    for flag in ['no_direct_residue_input','no_target_identity_shortcut','both_feedbacks','all8_exterior_sectors']:
        if capture(r'\b'+flag+r'=(true|false)')!='true':raise ValueError('incomplete physical/independence provenance')
    if abs(mp.mpf(capture(r'\bcontour_radius=([^\s]+)'))-mp.mpf('5e-25'))>mp.mpf('1e-65'):raise ValueError('changed contour radius')
    for key in ['bits','R','T','order','asymN','horN','tailN','quad','panel']:
        if int(capture(r'\b'+key+r' = (\d+)'))!=spec[key]:raise ValueError('actual numerical profile mismatch: '+key)
    if mp.mpf(capture(r'\bepsh = "([^"]+)"'))!=mp.mpf(spec['epsh']):raise ValueError('actual horizon endpoint mismatch')
    if int(capture(r'\bnodes=(\d+)'))!=spec['nodes'] or int(capture(r'first_node=(\d+)'))!=claim['first'] or int(capture(r'stop_node_exclusive=(\d+)'))!=claim['stop']:raise ValueError('actual node window mismatch')
    profile=list(csv.DictReader((directory/'profile.csv').read_text().splitlines()))
    if len(profile)!=1:raise ValueError('worker profile inventory mismatch')
    row=profile[0]
    for j,(real,imag) in enumerate(spec['scales'],1):
        if mp.mpf(row[f'scale{j}re'])!=mp.mpf(real) or mp.mpf(row[f'scale{j}im'])!=mp.mpf(imag):raise ValueError('rescaling control not executed as declared')
    if mp.mpf(row['c1m2'])!=spec['c1m2'] or row['exchange']!=str(spec['exchange']).lower():raise ValueError('regulator/exchange controls differ')
    rows=list(csv.DictReader((directory/'data_channels.csv').read_text().splitlines()));tails=list(csv.DictReader((directory/'data_tails.csv').read_text().splitlines()))
    validate_geometry(a,spec,claim['first'],claim['stop'],rows,tails)
    return claim,rows,tails


def evaluate_attempt(directory):
    directory=Path(directory)
    with mp.workdps(150):
        claim,rows,tails=load_attempt(directory);channels,points=assemble_values(rows,tails,claim['spec'])
        out=dict(status='EXECUTED_COMPLETE_CYCLIC_DATA_NO_TOTAL_ERROR_CERTIFICATE',a=claim['a'],profile=claim['profile'],preregistration=claim['preregistration'],first=claim['first'],stop=claim['stop'],points=points,channels=channels,target_identity_used_to_build_K=False,direct_gravitational_residue_input=False,error_status='pending positive hierarchy/endpoint/tail/precision ledger; no interval total error claimed',input_sha256={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in [directory/'claim.json',directory/'resources.json',directory/'data_metadata.txt',directory/'data_channels.csv',directory/'data_tails.csv']})
        if claim['profile'] in ('coarse','medium','fine','boundary') and claim['first']==0 and claim['stop']==claim['spec']['nodes']:
            out['residue_K']=pair(contour_residue([mp.mpc(*p['K']) for p in points],'5e-25'))
            out['residue_C']=[pair(contour_residue([mp.mpc(*p['C'][k]) for p in points],'5e-25')) for k in range(3)]
            out['scope']='complete prescribed contour, empirically evaluated'
        else:out['scope']='partial contour or single-node control; not a complete contour residue'
    with (directory/'evaluated.json').open('x') as f:json.dump(out,f,indent=2);f.write('\n')
    return out


SCIENCE_KEYS=[
 'src/jl/p5_complex_kernel.jl','src/jl/p5_contour_geometry.jl',
 'src/jl/p4_complex_kernel.jl','src/jl/p4_complex_fields.jl',
 'src/jl/p4_precision_source.jl','src/jl/p4_laurent.jl',
 'src/jl/p4_contour_schedule.jl','configs/p4_q4_binary.csv',
 'external/BlackHoleNonlinearities.jl/jl/generated/SourceEEE.jl']


def merge_payloads(payloads,science_keys=SCIENCE_KEYS):
    if not payloads:raise ValueError('no actual completed parts')
    base=payloads[0][0]
    if base['profile'] not in ('coarse','medium','fine','boundary'):raise ValueError('point controls are not contour datasets')
    rows=[];tails=[]
    with mp.workdps(150):
        for claim,r,t in payloads:
            if any(claim.get(k)!=base.get(k) for k in ('a','profile','spec','preregistration')):raise ValueError('different parameter/profile/registration')
            if any(claim['input_sha256'].get(k)!=base['input_sha256'].get(k) or k not in claim['input_sha256'] for k in science_keys):raise ValueError('different scientific executable/dependency versions')
            validate_geometry(claim['a'],claim['spec'],claim['first'],claim['stop'],r,t)
            rows.extend(r);tails.extend(t)
        rows.sort(key=lambda r:(int(r['node']),int(r['cyclic'])))
        tails.sort(key=lambda r:tuple(int(r[k]) for k in ('node','cyclic','signout','sign1','sign2','n')))
        validate_geometry(base['a'],base['spec'],0,base['spec']['nodes'],rows,tails)
    merged=dict(base,first=0,stop=base['spec']['nodes'])
    return merged,rows,tails


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('attempt',type=Path);args=p.parse_args();result=evaluate_attempt(args.attempt)
    print(json.dumps({k:result[k] for k in ('a','profile','status','scope')}))
