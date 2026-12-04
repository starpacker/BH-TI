"""Actual complete cyclic kernel and oriented contour recovery for PathA.

Inputs are independent Julia full-source Green calculations and all eight
exterior sectors. A direct gravitational residue is never used to build K.
Numerical finite-field/tail/quadrature errors are estimates, not interval bounds.
"""
import argparse,csv,json,hashlib,re
from pathlib import Path
from collections import defaultdict
import mpmath as mp
from p4_tail_moments import tail_moment
ROOT=Path(__file__).resolve().parents[1]
SOURCE_PIN='f3e87b816478b8a540a6caf3668fb827cd205917623ff62be4f462c409045327'


def validate_metadata(label,metadata):
    profiles={'real_T2':(1,256,40,100,16),'probe':(1,256,40,100,16),
              'coarse':(16,256,40,100,16),'medium':(32,384,60,120,24),'fine':(64,512,80,160,32),
              'boundary':(64,512,100,200,32),'regulator':(1,512,80,160,32),'rescaling':(1,512,80,160,32),'exchange':(1,512,80,160,32)}
    if label not in profiles:raise ValueError('unregistered development label')
    nodes,bits,R,T,tailN=profiles[label]
    def capture(pattern):
        found=re.search(pattern,metadata)
        if not found:raise ValueError('missing production provenance metadata')
        return found.group(1)
    source=capture(r'^source_sha256=([0-9a-f]{64})\b') if metadata.startswith('source_sha256=') else capture(r'\nsource_sha256=([0-9a-f]{64})\b')
    vendor=ROOT/'external/BlackHoleNonlinearities.jl/jl/generated/SourceEEE.jl'
    if source!=SOURCE_PIN or hashlib.sha256(vendor.read_bytes()).hexdigest()!=source:
        raise ValueError('complete source provenance mismatch')
    adapter=capture(r'\badapter_sha256=([0-9a-f]{64})\b')
    if adapter!=hashlib.sha256((ROOT/'src/jl/p4_precision_source.jl').read_bytes()).hexdigest():
        raise ValueError('precision adapter provenance mismatch')
    for flag in ('no_direct_residue_input','no_target_identity_shortcut','both_feedbacks','all8_exterior_sectors'):
        if not re.search(r'\b'+flag+r'=true\b',metadata):raise ValueError('incomplete independent-kernel provenance')
    if 'status=NUMERICAL_COMPLETE_CYCLIC_EVALUATION_NOT_INTERVAL_CERTIFIED' not in metadata:
        raise ValueError('unexpected calculation status metadata')
    if int(capture(r'\bnodes=(\d+)\b'))!=nodes or capture(r'\ba=([^\s]+)')!='.25':
        raise ValueError('unregistered development geometry metadata')
    radius=mp.mpf(capture(r'\bcontour_radius=([^\s]+)'))
    if not mp.isfinite(radius) or abs(radius-mp.mpf('5e-25'))>mp.mpf('1e-65'):
        raise ValueError('frozen contour metadata mismatch')
    for name,expected in (('bits',bits),('R',R),('T',T),('tailN',tailN)):
        if int(capture(r'\b'+name+r' = (\d+)\b'))!=expected:
            raise ValueError('registered numerical profile metadata mismatch')
    extra=(70,70,260,16,2,'1e-8') if bits==256 else (75,80,280,24,1,'1e-10') if bits==384 else (80,100,320,32,1,'1e-12')
    for name,expected in zip(('order','asymN','horN','quad','panel'),extra[:5]):
        if int(capture(r'\b'+name+r' = (\d+)\b'))!=expected:
            raise ValueError('registered numerical profile metadata mismatch')
    if mp.mpf(capture(r'\bepsh = "([^"]+)"'))!=mp.mpf(extra[5]):
        raise ValueError('registered horizon cutoff metadata mismatch')
    if label in ('regulator','rescaling','exchange','boundary'):
        if mp.mpf(capture(r'\bcfree_c1m2=([^\s]+)'))!=(1 if label=='regulator' else 0):
            raise ValueError('regulator control intent metadata mismatch')
        wanted='arbitrary_v1' if label=='rescaling' else 'unit'
        if capture(r'\bhomogeneous_scale_case=([^\s]+)')!=wanted:
            raise ValueError('homogeneous control intent metadata mismatch')
        if capture(r'\bparent_exchange=([^\s]+)')!=('true' if label=='exchange' else 'false'):
            raise ValueError('exchange control intent metadata mismatch')
        values=capture(r'\bhomogeneous_scales=\(([^\n)]+)\)').split(',')
        number=r'[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?'
        expected=(mp.mpc('1.3','.2'),mp.mpc('-.7','.4'),mp.mpc('.8','-.3')) if label=='rescaling' else (mp.mpc(1),)*3
        if len(values)!=3:raise ValueError('homogeneous scale inventory mismatch')
        for value,wanted in zip(values,expected):
            match=re.fullmatch(r'\s*('+number+r')\s*([+-])\s*('+number+r')im\s*',value)
            if not match:raise ValueError('invalid homogeneous scale metadata')
            actual=mp.mpc(match[1],mp.mpf(match[3])*(1 if match[2]=='+' else -1))
            if not mp.isfinite(actual) or abs(actual-wanted)>mp.mpf('1e-65'):
                raise ValueError('homogeneous scale values mismatch')
    return dict(source_sha256=source,adapter_sha256=adapter)


def validate_raw_geometry(label,rows,tails):
    """Fail closed on the physical labels, frozen geometry and sector inventory.

    This validates numerical provenance, not the accuracy of the GR solution.
    """
    profiles={'real_T2':(1,16),'probe':(1,16),'coarse':(16,16),'medium':(32,24),'fine':(64,32),'boundary':(64,32),'regulator':(1,32),'rescaling':(1,32),'exchange':(1,32)}
    if label not in profiles:raise ValueError('unregistered development label')
    nodes,degree=profiles[label];tol=mp.mpf('1e-65')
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
    expected={(j,k) for j in range(nodes) for k in (1,2,3)}
    keys=[(int(r['node']),int(r['cyclic'])) for r in rows]
    if len(keys)!=len(expected) or set(keys)!=expected:raise ValueError('incomplete/duplicate cyclic grid')
    bykey=dict(zip(keys,rows));a=mp.mpf('.25')
    for (node,k),r in bykey.items():
        s=z(r,'s_re','s_im')
        wanted=mp.mpc('.6') if label=='real_T2' else center+mp.mpf('5e-25')*mp.exp(2j*mp.pi*node/nodes)
        if not mp.isfinite(s) or abs(s-wanted)>tol:raise ValueError('frozen contour/frequency mismatch')
        ws=(a,s-a,-s);ij=[j for j in range(3) if j!=k-1]
        if label=='exchange':ij.reverse()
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
    if len(seen)!=nodes*3*8*(degree-1):raise ValueError('incomplete exterior tail inventory')


def contour_residue(values,radius):
    if len(values)<3:raise ValueError('at least3 contour values required')
    return mp.mpf(radius)*sum(v*mp.exp(2j*mp.pi*k/len(values)) for k,v in enumerate(values))/len(values)


def pair(z):return [mp.nstr(mp.re(z),70),mp.nstr(mp.im(z),70)]


def evaluate(label):
    mp.mp.dps=150
    prefix=ROOT/f'data/raw/p4/complex_A_{label}'
    channel_path=Path(str(prefix)+'_channels.csv');tail_path=Path(str(prefix)+'_tails.csv')
    metadata_path=Path(str(prefix)+'_metadata.txt')
    provenance=validate_metadata(label,metadata_path.read_text())
    rows=list(csv.DictReader(channel_path.read_text().splitlines()));tails=list(csv.DictReader(tail_path.read_text().splitlines()))
    validate_raw_geometry(label,rows,tails)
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
            tau=z(t,'tau_re','tau_im');n=int(t['n']);R=40 if label in ('coarse','probe','real_T2') else 60 if label=='medium' else 100 if label=='boundary' else 80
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
    out=dict(status='EXECUTED_COMPLETE_COMPLEX_CYCLIC_KERNEL',label=label,points=points,channels=results,
             source_sha256=provenance['source_sha256'],provenance=provenance,
             target_identity_used_to_build_K=False,direct_gravitational_residue_input=False,
             error_status='numerical estimates pending hierarchy/error-ledger validation; no interval certification claimed',
             input_sha256={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in (channel_path,tail_path,metadata_path)})
    if label=='real_T2':
        ref=next(r for r in csv.DictReader((ROOT/'results/p2_triads_v3.csv').read_text().splitlines()) if r['triad']=='T2');comparison=[]
        for k,z in enumerate(points[0]['C'],1):
            value=mp.mpc(*z);reference=mp.mpc(ref[f'C{k}_re'],ref[f'C{k}_im']);u=mp.mpf(ref[f'u_C{k}'])
            comparison.append(dict(cyclic=k,absolute_difference=mp.nstr(abs(value-reference),30),approved_uncertainty=str(u),within_approved_uncertainty=abs(value-reference)<=u))
        out['real_regression']=comparison;out['real_regression_pass']=all(x['within_approved_uncertainty'] for x in comparison)
    elif label in ('coarse','medium','fine','boundary'):
        N=len(points)
        if N!=dict(coarse=16,medium=32,fine=64,boundary=64)[label]:raise ValueError('incomplete prescribed contour grid')
        rho=mp.mpf('5e-25');resK=contour_residue([mp.mpc(*p['K']) for p in points],rho)
        resC=[contour_residue([mp.mpc(*p['C'][k]) for p in points],rho) for k in range(3)]
        out.update(contour_radius='5e-25',residue_K=pair(resK),residue_C=[pair(z) for z in resC],node_count=N)
    else:out['scope']='single full-kernel probe only, not a contour-residue validation'
    (ROOT/f'data/raw/p4/complex_A_{label}_evaluated.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(dict(status=out['status'],label=label,points=[dict(node=p['node'],K=p['K']) for p in points],
                         real_regression=out.get('real_regression'),residue_K=out.get('residue_K')),indent=2));return out


def main():
    p=argparse.ArgumentParser();p.add_argument('label',choices=['real_T2','probe','coarse','medium','fine','boundary','regulator','rescaling','exchange']);args=p.parse_args();evaluate(args.label)
if __name__=='__main__':main()
