"""Bounded-analytic continuation assessment using actual complete real K data.

The norm M is a declared independent hypothesis, never fitted to a target.
Exact Pick/Schur disks and a conservative analytic noise bound are provided.
Conformal/numerical arithmetic is high-precision estimated evaluation, not an
interval certificate. Physical finite-packet errors remain separate inputs.
"""
import json,csv,hashlib
from pathlib import Path
import mpmath as mp
import yaml
ROOT=Path(__file__).resolve().parents[1]


def rect_to_disk(z):
    # Jacobi sn maps (-K,K)x(0,K') conformally to the upper half-plane.
    # DLMF22.18(ii). mpmath uses parameter m=k^2, not modulus k.
    x0=mp.mpf('.78');x1=mp.mpf('.84');y0=mp.mpf('-.115');y1=mp.mpf('.02')
    width=x1-x0;height=y1-y0
    nome=mp.exp(-2*mp.pi*height/width)
    k=(mp.jtheta(2,0,nome)/mp.jtheta(3,0,nome))**2;m=k*k;K=mp.ellipk(m)
    u=2*K*(z-x0-1j*y0)/width-K
    t=mp.ellipfun('sn',u,m)
    return (t-1j)/(t+1j)


def blaschke(z,node):
    return (z-node)/(1-mp.conj(node)*z)


def schur_disk(nodes,values,target,M):
    M=mp.mpf(M)
    if M<=0 or len(nodes)!=len(values) or not nodes or len(set(nodes))!=len(nodes):raise ValueError('distinct nodes, matched values, positive prior required')
    if any(abs(z)>=1 for z in nodes+[target]):raise ValueError('all conformal points must lie inside the disk')
    z=list(nodes);w=[mp.mpc(v)/M for v in values];matrix=mp.eye(2);parameters=[]
    while z:
        alpha=w[0];node=z[0]
        if abs(alpha)==1:
            if any(v!=alpha for v in w[1:]):raise ValueError('incompatible boundary-extremal nominal data')
            A,B,C,D=matrix[0,0],matrix[0,1],matrix[1,0],matrix[1,1]
            value=M*(A*alpha+B)/(C*alpha+D)
            return dict(center=value,radius=mp.mpf(0),central_interpolant=value,parameters=parameters+[alpha],max_parameter=mp.mpf(1))
        if abs(alpha)>1:raise ValueError('nominal data incompatible with declared bounded analytic prior at current precision')
        b=blaschke(target,node)
        matrix=matrix*mp.matrix([[b,alpha],[mp.conj(alpha)*b,1]])
        scale=max(abs(x) for x in matrix);matrix=matrix/scale
        w=[(wj-alpha)/(1-mp.conj(alpha)*wj)/blaschke(zj,node) for zj,wj in zip(z[1:],w[1:])]
        parameters.append(alpha);z=z[1:]
    A,B,C,D=matrix[0,0],matrix[0,1],matrix[1,0],matrix[1,1]
    den=abs(D)**2-abs(C)**2
    if den<=0:raise ValueError('unresolved Schur disk denominator')
    center=M*(B*mp.conj(D)-A*mp.conj(C))/den
    radius=M*abs(A*D-B*C)/den
    return dict(center=center,radius=radius,central_interpolant=M*B/D,
                parameters=parameters,max_parameter=max(abs(x) for x in parameters))


def cardinal_condition(nodes,target):
    Btarget=mp.fprod(blaschke(target,z) for z in nodes)
    evaluations=[];supnorms=[]
    for j,z in enumerate(nodes):
        derivative=mp.fprod(blaschke(z,zz) for k,zz in enumerate(nodes) if k!=j)/(1-abs(z)**2)
        evaluations.append(Btarget/(derivative*(target-z)))
        supnorms.append(1/(abs(derivative)*(1-abs(z))))
    return Btarget,evaluations,supnorms


def noisy_disk(nodes,data,errors,target,M):
    if not nodes or len(nodes)!=len(data) or len(nodes)!=len(errors) or len(set(nodes))!=len(nodes):
        raise ValueError('distinct nodes and matched data/error arrays required')
    if not mp.isfinite(M) or M<=0 or any(not mp.isfinite(e) or e<0 for e in errors):
        raise ValueError('positive finite prior and nonnegative finite noise bounds required')
    if any(not mp.isfinite(z) or abs(z)>=1 for z in nodes+[target]) or any(not mp.isfinite(z) for z in data):
        raise ValueError('finite data and interior disk coordinates required')
    B,cardinal,supnorms=cardinal_condition(nodes,target)
    try:exact=schur_disk(nodes,data,target,M)
    except ValueError as e:
        return dict(status='UNRESOLVED_NOMINAL_DATA_PRIOR_COMPATIBILITY',center=mp.mpc(0),radius=mp.mpf(M),
                    reason=str(e),blaschke_modulus=abs(B),cardinal_target_l1=sum(abs(x) for x in cardinal),cardinal_boundary_l1=sum(supnorms))
    noise_eval=sum(mp.mpf(e)*abs(l) for e,l in zip(errors,cardinal))
    noise_boundary=sum(mp.mpf(e)*l for e,l in zip(errors,supnorms))
    # For any true |H|<=M and an exact bounded nominal interpolant H0,
    # subtract its data-error Lagrange interpolant. The remainder has all
    # node zeros and sup <=2M+noise_boundary, so Schwarz/Blaschke applies.
    center=exact['central_interpolant']
    radius=noise_eval+abs(B)*(2*mp.mpf(M)+noise_boundary)
    status='CONDITIONAL_CONTROLLED_NOISE_DISK'
    if radius>=mp.mpf(M)+abs(center):center=mp.mpc(0);radius=mp.mpf(M);status='UNRESOLVED_AT_DECLARED_PRIOR_SCALE'
    return dict(status=status,center=center,radius=radius,exact_center=exact['center'],exact_radius=exact['radius'],
                blaschke_modulus=abs(B),cardinal_target_l1=sum(abs(x) for x in cardinal),cardinal_boundary_l1=sum(supnorms),
                propagated_noise_at_target=noise_eval,propagated_noise_boundary=noise_boundary)


def validate_real_rows(rows,channels):
    if len(rows)!=17 or [int(r['node']) for r in rows]!=list(range(17)):
        raise ValueError('missing, duplicate or unordered frozen real sample rows')
    if any(not mp.mpf('.800')<=mp.mpf(r['s'])<=mp.mpf('.818') for r in rows):
        raise ValueError('real sample outside frozen interval')
    if len(channels)!=51 or len({(int(c['node']),int(c['cyclic'])) for c in channels})!=51:
        raise ValueError('missing or duplicate actual cyclic channel records')
    grouped={(int(c['node']),int(c['cyclic'])):c for c in channels}
    for r in rows:
        j=int(r['node']);s=mp.mpf(r['s']);cs=[];P=mp.mpf(1)
        for k in (1,2,3):
            c=grouped[j,k]
            if c['s']!=r['s']:raise ValueError('cyclic frequency does not match sample')
            z=lambda re,im:mp.mpc(c[re],c[im])
            B=z('B_re','B_im');R=z('R_re','R_im');C=-R*B
            stored=mp.mpc(r[f'C{k}_re'],r[f'C{k}_im'])
            if abs(C-stored)>mp.mpf('1e-11')*max(1,abs(stored)):raise ValueError('cyclic term disagrees with physical R/B')
            if abs(mp.mpf(c['wronskian_error']))>mp.mpf('1e-6'):raise ValueError('unresolved real-channel Wronskian')
            P*=abs(z('ainh_re','ainh_im'))**2;cs.append(stored)
        K=mp.mpc(r['K_re'],r['K_im']);H=mp.mpc(r['H_re'],r['H_im'])
        if abs(K-sum(cs))>mp.mpf('1e-11')*max(1,abs(K)):raise ValueError('missing cyclic contribution in K')
        if abs(P-mp.mpf(r['P']))>mp.mpf('1e-10')*max(1,P):raise ValueError('incorrect real pole-clearing divisor')
        if abs(H-P*K)>mp.mpf('1e-10')*max(1,abs(H)):raise ValueError('incorrect pole-cleared real data')


def canonical_real_data(variant):
    raw=ROOT/'data/raw/p4'
    original=list(csv.DictReader((raw/f'real_kernel_{variant}.csv').open()))
    endpoints=list(csv.DictReader((raw/f'real_kernel_{variant}_endpoints.csv').open()))
    if {int(r['node']) for r in endpoints}!={0,16}:raise ValueError('missing independently rerun frozen endpoints')
    rows=sorted([r for r in original if int(r['node']) not in (0,16)]+endpoints,key=lambda r:int(r['node']))
    channels=list(csv.DictReader((raw/f'real_kernel_channels_{variant}.csv').open()))
    ec=list(csv.DictReader((raw/f'real_kernel_channels_{variant}_endpoints.csv').open()))
    channels=sorted([r for r in channels if int(r['node']) not in (0,16)]+ec,key=lambda r:(int(r['node']),int(r['cyclic'])))
    validate_real_rows(rows,channels)
    processed=ROOT/'data/processed/p4';processed.mkdir(parents=True,exist_ok=True)
    with (processed/f'real_kernel_{variant}_canonical.csv').open('w') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n');writer.writeheader();writer.writerows(rows)
    return rows


def _pair(z):return [mp.nstr(mp.re(z),40),mp.nstr(mp.im(z),40)]


def main():
    mp.mp.dps=120
    cfg=yaml.safe_load((ROOT/'configs/validation.yaml').read_text())['real_reconstruction_development_v1']
    records={v:canonical_real_data(v) for v in ('R2000','R4000')}
    if any(len(rows)!=cfg['nodes'] for rows in records.values()):raise ValueError('missing actual real-kernel samples')
    fine=records['R4000'];coarse=records['R2000']
    if any(r['node']!=c['node'] or r['s']!=c['s'] for r,c in zip(fine,coarse)):raise ValueError('sampling nodes differ')
    node=[rect_to_disk(mp.mpc(r['s'])) for r in fine]
    data=[mp.mpc(r['H_re'],r['H_im']) for r in fine]
    errors=[]
    for r,c,h in zip(fine,coarse,data):
        # Existing approved empirical reference floor is retained; source
        # comparison is conservative, not a rigorous data-noise certificate.
        sumC=sum(abs(mp.mpc(r[f'C{k}_re'],r[f'C{k}_im'])) for k in (1,2,3))
        errors.append(abs(h-mp.mpc(c['H_re'],c['H_im']))+mp.mpf('.0006831431')*mp.mpf(r['P'])*sumC)
    roundoff_floor=mp.mpf(0)
    for variant in ('R2000','R4000'):
        old=list(csv.DictReader((ROOT/f'data/raw/p4/real_kernel_{variant}.csv').read_text().splitlines()))
        fixed=list(csv.DictReader((ROOT/f'data/raw/p4/real_kernel_{variant}_endpoints.csv').read_text().splitlines()))
        for r in fixed:
            original=old[int(r['node'])]
            roundoff_floor=max(roundoff_floor,abs(mp.mpc(r['H_re'],r['H_im'])-mp.mpc(original['H_re'],original['H_im'])))
    # Conservatively transfer observed endpoint frequency-rounding sensitivity
    # across this development band; this is an empirical numerical floor.
    errors=[e+roundoff_floor for e in errors]
    cert=json.loads((ROOT/'data/raw/p3/v9/jost_certificate_final.json').read_text());q=mp.mpc(*(mp.mpf(int(c[0]))*mp.mpf(2)**int(c[1]) for c in cert['center_binary']));target=rect_to_disk(q)
    # Deterministic greedy disk separation; no direct residue used to tune order.
    available=list(range(len(node)));ordering=[]
    while available:
        if not ordering:j=min(available,key=lambda k:abs(blaschke(target,node[k])))
        else:j=max(available,key=lambda k:mp.fprod(abs(blaschke(node[k],node[t])) for t in ordering))
        ordering.append(j);available.remove(j)
    cases=[]
    for count in (1,3,5,9,17):
      idx=ordering[:count];zs=[node[j] for j in idx];ds=[data[j] for j in idx];es=[errors[j] for j in idx]
      for M in cfg['analytic_prior_M_sensitivity']:
        result=noisy_disk(zs,ds,es,target,mp.mpf(M));packed={k:(_pair(v) if k in ('center','exact_center') else mp.nstr(v,35) if isinstance(v,(mp.mpf,mp.mpc)) else v) for k,v in result.items()}
        cases.append(dict(count=count,M=M,indices=idx,**packed))
    # Zero-data bounded-analytic diagnostic is not a physical response class or
    # an information-loss theorem. It measures limitation of this norm prior.
    best=min(abs(blaschke(target,z)) for z in node)
    necessary=mp.ceil(mp.log(mp.mpf('1e-4'))/mp.log(best))
    out=dict(status='EXECUTED_ACTUAL_REAL_DATA_CONTINUATION_ASSESSMENT',source_code_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),a='0.25',sample_count=17,
        data_source='actual complete Einstein-source cyclic kernels on real I; not finite-packet absorption observations',
        source_interval=cfg['interval'],q=_pair(q),target_disk_coordinate=_pair(target),node_order=ordering,
        nominal_H=[_pair(x) for x in data],estimated_data_errors=[mp.nstr(x,30) for x in errors],
        cases=cases,best_sample_pseudohyperbolic_distance=mp.nstr(best,30),
        best_sample_repetition_count_for_zero_data_blaschke_1e_minus4=str(necessary),
        prior_status='declared sensitivity hypotheses; no independently certified uniform GR analytic norm supplied',
        observed_endpoint_roundoff_sensitivity=mp.nstr(roundoff_floor,30),
        numerical_status='120-digit conformal/Schur arithmetic, not interval-certified continuation; empirical source errors',
        physical_constraint_status='bounded-analytic diagnostics do not assert physical GR nonuniqueness or reopen RouteO',
        heldout_nonlinear_targets_evaluated=False,direct_residue_input=False,
        proof='theory/phase4/REAL_DATA_CONTINUATION.md',
        input_sha256={v:hashlib.sha256((ROOT/f'data/processed/p4/real_kernel_{v}_canonical.csv').read_bytes()).hexdigest() for v in records},
        input_grid_repair='Original out-of-band rounded upper endpoint retained, reexecuted explicit endpoint rows selected; original interior data retained; physical frozen interval unchanged')
    (ROOT/'data/raw/p4/real_continuation_assessment.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
if __name__=='__main__':main()
