"""Validate actual B packet core contractions without inventing missing errors."""
import argparse,csv,hashlib,json,re
from fractions import Fraction as F
from pathlib import Path
import mpmath as mp
from flint import arb,ctx
from p5_campaign import ROOT,load_registration
from p5_reflection_jobs import CORE_SHA
from p5_B_finite_packets import packet_profile,PREREG
from p5_finite_packet_normalization import compact_overlap


def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def read(p):return json.loads(Path(p).read_text())
def csv_rows(p):
    with Path(p).open() as h:return list(csv.DictReader(h))


def analyze_case(directory):
    mp.mp.dps=90;ctx.prec=384;directory=Path(directory);c=load_registration(ROOT,PREREG);claim=read(directory/'claim.json');binding=read(directory/'input_sha256.json')
    if claim['preregistration']!=PREREG or claim['native_core_commit']!=CORE_SHA or claim['kind']!='XYZ':raise ValueError('wrong source or measurement type')
    if claim['profile']!=packet_profile(c,claim['profile']['name']):raise ValueError('unregistered native B profile')
    source=ROOT/claim['node_source']
    if digest(source)!=claim['node_source_sha256'] or csv_rows(source)[claim['node_index']]['s']!=claim['s']:raise ValueError('frozen real-node lattice changed')
    for name in ['grid','profile']:
        if digest(directory/(name+'.csv'))!=binding[name]:raise ValueError('physical packet grid/profile changed')
    grid=csv_rows(directory/'grid.csv');data=csv_rows(directory/'data_nodes.csv');N=claim['order']**2
    if len(grid)!=N or len(data)!=N:raise ValueError('truncated actual finite packet output')
    if 'ACTUAL_COMPLETE_EEE_COMPACT_INPUT_FD_NOT_PDE_OR_ALL_FREQUENCY_CERTIFICATE' not in (directory/'data_complete.txt').read_text():raise ValueError('nonterminal actual case')
    terms=[mp.mpc(0) for _ in range(3)];mass=mp.mpf(0);peak=mp.mpf(0)
    z=lambda row,key:mp.mpc(row[key+'_re'],row[key+'_im']);pack=lambda x:[mp.nstr(x.real,60),mp.nstr(x.imag,60)]
    for index,(g,row) in enumerate(zip(grid,data)):
        if int(row['index'])!=index or any(float(g[k])!=float(row[k]) for k in g):raise ValueError('native row differs from requested physical node')
        if any(not mp.isfinite(mp.mpf(v)) for v in row.values()):raise ValueError('nonfinite physical source data')
        values=[z(row,'C'+str(k)) for k in [1,2,3]]
        if abs(sum(values)-z(row,'K'))>mp.mpf('1e-12')*max(sum(map(abs,values)),mp.mpf('1e-40')):raise ValueError('incomplete cyclic kernel')
        for k in range(3):
            value=z(row,'weight')*values[k]/(4*mp.pi);terms[k]+=value;mass+=abs(value)
        peak=max(peak,*(mp.mpf(row['W'+str(k)]) for k in [1,2,3]))
    native=mp.mpf(re.search(r'Gamma3=([^\s]+)',(directory/'data_complete.txt').read_text())[1]);u=mp.mpf(2)**-53;operations=16*N+64;gamma=operations*u/(1-operations*u);arithmetic=gamma*mass+64*N*mp.mpf(2)**-1074
    if abs(native-sum(terms).real)>arithmetic:raise ValueError('native contraction fails independent high-precision replay')
    a=F(claim['a']);s=F(claim['s']);Z,normalization=compact_overlap([a,s-a,-s],claim['width']);q=F(str(Z.mid().fmpq()));zmid=mp.mpf(q.numerator)/q.denominator;nominal=4*mp.pi*sum(terms)/zmid
    names=['claim.json','input_sha256.json','grid.csv','profile.csv','data_nodes.csv','data_complete.txt']
    return dict(a=claim['a'],s=claim['s'],node_index=claim['node_index'],width=claim['width'],held_out=claim['held_out'],profile=claim['profile']['name'],nodes=N,
        status='ACTUAL_FULL_CYCLIC_FINITE_PACKET_PARENT_CORE_NOT_POINTWISE_KERNEL',physical_cyclic_core_Gamma=[pack(t) for t in terms],complex_Gamma_core=pack(sum(terms)),
        normalized_nominal_core_band_average=pack(nominal),normalization=normalization,maximum_wronskian_diagnostic=mp.nstr(peak,45),
        conditional_summation_consistency_bound=mp.nstr(arithmetic,60),absolute_native_replay_gap=mp.nstr(abs(native-sum(terms).real),60),
        total_absolute_measurement_error=None,missing_error_components=['full-source complement outside the numerical parent core','source/field/quadrature/precision absolute error','native input carrier/Fourier quadrature propagation','full-history phase/eight-sign polarization and acquisition controls','transverse-u and s localization before pointwise data transfer'],
        pointwise_K_certified=False,physical_residue_reconstruction_certified=False,complex_nonlinear_data_input=False,direct_residue_input=False,scientific_gate_awarded=False,
        lineage=dict(directory=str(directory),sha256={n:digest(directory/n) for n in names}))


def snapshot(base,out):
    base=Path(base).resolve();claim=read(base/'claim.json');complete=sorted(base.glob('cases/*/data_complete.txt'));rows=[analyze_case(p.parent) for p in complete]
    result=dict(status='PARTIAL_ACTUAL_REGISTERED_B_FINITE_PACKET_CORE_DATA',requested_cases=len(claim['jobs']),completed_cases_in_snapshot=len(rows),all_completed_cases_in_snapshot=True,rows=rows,batch_claim_sha256=digest(base/'claim.json'),
        entire_batch_terminal=(base/'resources.json').exists(),complete_finite_band_error_transfer=False,scientific_gate_awarded=False,analysis_sha256=digest(__file__))
    with Path(out).open('x') as h:json.dump(result,h,indent=2);h.write('\n')
    print(json.dumps(dict(completed=len(rows),requested=len(claim['jobs']),scientific_gate_awarded=False)))


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--base',required=True,type=Path);p.add_argument('--out',required=True,type=Path);a=p.parse_args();snapshot(a.base,a.out)
