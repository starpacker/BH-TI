"""Independent Pick, conformal, canonical-data and physical-factor audits.

Only algebra and already recorded data are evaluated; no Einstein-source solve.
"""
import csv,json,sys,hashlib
from pathlib import Path
import mpmath as mp
import p4_real_continuation as p
root=Path(__file__).resolve().parents[4];out=Path(__file__).resolve().parent
mp.mp.dps=120
read=lambda f:list(csv.DictReader(f.open()))
checks=[];data={};channeldata={};hashes={}
for variant in ('R2000','R4000'):
    raw=root/f'data/raw/p4/real_kernel_{variant}.csv'
    ep=root/f'data/raw/p4/real_kernel_{variant}_endpoints.csv'
    ch=root/f'data/raw/p4/real_kernel_channels_{variant}.csv'
    ech=root/f'data/raw/p4/real_kernel_channels_{variant}_endpoints.csv'
    old=read(raw);ends=read(ep)
    rows=sorted([r for r in old if int(r['node']) not in (0,16)]+ends,key=lambda r:int(r['node']))
    channels=sorted([r for r in read(ch) if int(r['node']) not in (0,16)]+read(ech),key=lambda r:(int(r['node']),int(r['cyclic'])))
    p.validate_real_rows(rows,channels)
    canonical=root/f'data/processed/p4/real_kernel_{variant}_canonical.csv'
    assert rows==read(canonical)
    for path in (raw,ep,ch,ech,canonical):hashes[str(path.relative_to(root))]=hashlib.sha256(path.read_bytes()).hexdigest()
    maxb=maxr=mp.mpf(0)
    for c in channels:
        w1,w2=mp.mpf(c['w1']),mp.mpf(c['w2']);s=mp.mpf(c['s']);k=int(c['cyclic'])
        expectedws=[(s-mp.mpf('.25'),-s),(mp.mpf('.25'),-s),(mp.mpf('.25'),s-mp.mpf('.25'))][k-1]
        assert max(abs(w1-expectedws[0]),abs(w2-expectedws[1]))<mp.mpf('2e-16')
        z=lambda re,im:mp.mpc(c[re],c[im])
        B=1j*(w1+w2)*z('Q_re','Q_im')/(2*mp.sqrt(2)*w1*w2)
        R=mp.conj(z('aouth_re','aouth_im')/z('ainh_re','ainh_im'))
        maxb=max(maxb,abs(B-z('B_re','B_im')));maxr=max(maxr,abs(R-z('R_re','R_im')))
    assert maxb<mp.mpf('1e-14') and maxr<mp.mpf('1e-14')
    assert any(mp.mpf(r['s'])>mp.mpf('.818') for r in old)
    assert mp.mpf(rows[0]['s'])==mp.mpf('.800') and mp.mpf(rows[-1]['s'])==mp.mpf('.818')
    data[variant]=rows;channeldata[variant]=channels
    checks.append({'variant':variant,'canonical_exact_row_lineage':True,'raw_to_physical_B_max':mp.nstr(maxb,30),'raw_to_physical_R_max':mp.nstr(maxr,30)})

def pick_disk(nodes,values,t,M):
    vals=[v/M for v in values]
    P=mp.matrix([[(1-vals[i]*mp.conj(vals[j]))/(1-nodes[i]*mp.conj(nodes[j])) for j in range(len(nodes))] for i in range(len(nodes))])
    u=mp.matrix([1/(1-z*mp.conj(t)) for z in nodes]);v=mp.matrix([vv/(1-z*mp.conj(t)) for z,vv in zip(nodes,vals)])
    S=P**-1;d=(v.H*S*u)[0];a=1/(1-abs(t)**2)+(v.H*S*v)[0];c=1/(1-abs(t)**2)-(u.H*S*u)[0]
    return M*mp.conj(d)/a,M*mp.sqrt((c+abs(d)**2/a)/a)

nodes=[mp.mpc('-.3','.1'),mp.mpc('0','-.2'),mp.mpc('.4','.15')];t=mp.mpc('.2','.1')
fn=lambda z:(mp.mpf('.2')+mp.mpf('.1')*z)/(1+mp.mpf('.05')*z)
sch=p.schur_disk(nodes,[fn(z) for z in nodes],t,mp.mpf(1));pc,pr=pick_disk(nodes,[fn(z) for z in nodes],t,mp.mpf(1))
assert abs(sch['center']-pc)<mp.mpf('1e-95') and abs(sch['radius']-pr)<mp.mpf('1e-95')

nome=mp.exp(-2*mp.pi*mp.mpf('.135')/mp.mpf('.06'));k=(mp.jtheta(2,0,nome)/mp.jtheta(3,0,nome))**2
assert abs(mp.ellipk(1-k*k)/mp.ellipk(k*k)-mp.mpf('4.5'))<mp.mpf('1e-100')
boundary=[]
for z in [mp.mpc('.78','-.05'),mp.mpc('.84','-.05'),mp.mpc('.81','-.115'),mp.mpc('.80','.02')]:
    err=abs(abs(p.rect_to_disk(z))-1);assert err<mp.mpf('1e-95');boundary.append(mp.nstr(err,20))

assessment=json.loads((root/'data/raw/p4/real_continuation_assessment.json').read_text())
pole=json.loads((root/'data/raw/p3/v9/jost_certificate_final.json').read_text())
q=mp.mpc(*(mp.mpf(int(c[0]))*mp.mpf(2)**int(c[1]) for c in pole['center_binary']))
zs=[p.rect_to_disk(mp.mpc(r['s'])) for r in data['R4000']];target=p.rect_to_disk(q)
ordering=assessment['node_order'];last=[zs[j] for j in ordering]
B,card,sup=p.cardinal_condition(last,target)
assert abs(abs(B)-mp.mpf(assessment['cases'][-1]['blaschke_modulus']))<mp.mpf('1e-34')
assert abs(sum(abs(c) for c in card)-mp.mpf(assessment['cases'][-1]['cardinal_target_l1']))<mp.mpf('1e-22')
assert all(c['status'].startswith('UNRESOLVED') for c in assessment['cases'])
allcase=[]
for case in assessment['cases']:
    idx=case['indices'];v=[mp.mpc(data['R4000'][j]['H_re'],data['R4000'][j]['H_im']) for j in idx]
    r=p.noisy_disk([zs[j] for j in idx],v,[mp.mpf(assessment['estimated_data_errors'][j]) for j in idx],target,mp.mpf(case['M']))
    assert r['status']==case['status'];allcase.append({'count':case['count'],'M':case['M'],'status':r['status']})

try:
    invalid=p.noisy_disk([mp.mpc(0)],[mp.mpc(0)],[-1],mp.mpc('.2'),1)
    invalid_result={'accepted':True,'radius':str(invalid['radius']),'status':invalid['status']}
except ValueError as e:invalid_result={'accepted':False,'reason':str(e)}
result={'lineage_and_physical_factors':checks,'pick_schur_center_difference':mp.nstr(abs(sch['center']-pc),30),'pick_schur_radius_difference':mp.nstr(abs(sch['radius']-pr),30),'boundary_modulus_errors':boundary,'full_blaschke_modulus':mp.nstr(abs(B),40),'cardinal_target_l1':mp.nstr(sum(abs(c) for c in card),40),'recomputed_case_statuses':allcase,'invalid_negative_error_api_check':invalid_result,'input_hashes':hashes,'python':sys.version,'mpmath':mp.__version__,'code_sha256':hashlib.sha256(Path(p.__file__).read_bytes()).hexdigest()}
(out/'math_checks.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
