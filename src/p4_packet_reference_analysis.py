"""Authenticated FD packet references and absolute-phase TD Fourier checks.

These records do not award a physical gate: discretization, boundaries,
initial data and unsampled remainders need their independent error ledger.
"""
import argparse,csv,hashlib,io,json,subprocess
from pathlib import Path
import numpy as np
from scipy.integrate import simpson
from p4_packet_fd_jobs import ROOT,PROFILE,PREREGISTERED,CHILD_PREREGISTERED,BOUNDED_PROFILE,BOUNDED_PREREGISTERED,ENDPOINT_PROFILE,ENDPOINT_PREREGISTERED,inputs
PIN='f3e87b816478b8a540a6caf3668fb827cd205917623ff62be4f462c409045327'
def pair(z):return [float(z.real),float(z.imag)]
def zrow(r,name):return complex(float(r[name+'_re']),float(r[name+'_im']))
def close(a,b,scale=None):
    scale=max(abs(a),abs(b),np.finfo(float).tiny) if scale is None else max(scale,np.finfo(float).tiny)
    return abs(a-b)<=128*np.finfo(float).eps*scale
def _records(path):
    with Path(path).open() as f:return list(csv.DictReader(f))
def fourier_coefficients(u,news,targets):
    u=np.asarray(u,float);news=np.asarray(news,complex)
    if u.ndim!=1 or len(u)<3 or news.shape!=(len(u),3) or not np.isfinite(u).all() or not np.isfinite(news).all() or not (np.diff(u)>0).all():raise ValueError('finite complete signed waveform required')
    result=[]
    for target in targets:
        k=int(target['reference_slot']);s=float(target['output_frequency']);offset=float(target['offset'])
        if k not in (1,2,3) or not np.isfinite([s,offset]).all():raise ValueError('finite registered output coefficient required')
        value=simpson(news[:,k-1]*np.exp(1j*s*u),x=u)
        result.append(dict(reference_slot=k,offset=offset,output_frequency=s,n2_hat=pair(value)))
    return result
def analyze_fd(prefix):
    prefix=Path(prefix);b=str(prefix);res=json.loads(Path(b+'_resources.json').read_text());claim=json.loads(Path(b+'_claim.json').read_text())
    if res.get('returncode')!=0:raise ValueError('partial or failed FD attempt cannot be admitted')
    for key in ('command','preregistration','input_sha256','archived_inputs','runtime_environment'):
        if key not in res or res[key]!=claim.get(key):raise ValueError('complete FD launch/resource provenance required')
    cmd=res['command'];children=len(cmd)==8 and cmd[7] in ('children','endpoint_children');bounded=len(cmd)==8 and cmd[7]=='bounded';endpoint=len(cmd)==8 and cmd[7] in ('endpoint','endpoint_children')
    if len(cmd) not in (7,8) or (len(cmd)==8 and not (children or bounded or endpoint)) or cmd[:4]!=['/liuyutian/BH_TI/tools/julia-1.12.4/bin/julia','--startup-file=no','--project=external/BlackHoleNonlinearities.jl','src/jl/p4_packet_fd_run.jl'] or Path(cmd[6]).name!=prefix.name:raise ValueError('registered FD command required')
    case,label=cmd[4:6]
    if case not in ('packet_T2_generic','packet_T1_cancellation'):raise ValueError('registered physical packet required')
    registered=ENDPOINT_PREREGISTERED if endpoint else (BOUNDED_PREREGISTERED if bounded else (CHILD_PREREGISTERED if children else PREREGISTERED))
    if res['preregistration']!=registered:raise ValueError('unknown FD preregistration')
    profile_file=ENDPOINT_PROFILE if endpoint else (BOUNDED_PROFILE if bounded else PROFILE)
    fixed=subprocess.check_output(['git','show',registered+':'+profile_file],cwd=ROOT)
    profiles={r['label']:r for r in csv.DictReader(io.StringIO(fixed.decode()))}
    if label not in profiles:raise ValueError('unregistered FD profile')
    n=int(profiles[label]['order']);stem='fd_bounded_grid' if bounded else ('fd_child_grid' if children else 'fd_grid');grid=f'data/raw/p4/{stem}_{case}_n{n}.csv'
    job=dict(grid=grid,profile_file=profile_file);expected=set(inputs(job))
    if set(res['input_sha256'])!=expected or set(res['archived_inputs'])!=expected:raise ValueError('complete FD scientific input map required')
    if res['input_sha256'][profile_file]!=hashlib.sha256(fixed).hexdigest():raise ValueError('FD profile bytes changed')
    for name,digest in res['input_sha256'].items():
        archive=Path(res['archived_inputs'][name])
        if archive.parent.name!='packet_fd_source_versions' or archive.name!=digest+Path(name).suffix:raise ValueError('FD archive content address mismatch')
        archive=ROOT/'data/raw/p4/packet_fd_source_versions'/archive.name
        if hashlib.sha256(archive.read_bytes()).hexdigest()!=digest:raise ValueError('FD scientific input archive mismatch')
    if res['input_sha256']['external/BlackHoleNonlinearities.jl/jl/generated/SourceEEE.jl']!=PIN:raise ValueError('full Einstein source pin mismatch')
    env=res['runtime_environment']
    if env.get('JULIA_NUM_THREADS')!='1' or env.get('OPENBLAS_NUM_THREADS')!='1' or Path(env.get('BHN_ROOT','')).parts[-2:]!=('external','BlackHoleNonlinearities.jl'):raise ValueError('pinned FD runtime environment required')
    first=Path(b+'.log').read_text().splitlines()[0]
    if first!=f"runtime_vendor={env['BHN_ROOT']} SourceEEE_sha256={PIN}":raise ValueError('actual runtime vendor/source attestation missing')
    metadata=Path(b+'_metadata.txt').read_text();scope=('INDEPENDENT_FULL_SOURCE_FD_ENDPOINT_CHILD_COEFFICIENTS_NOT_TAIL_CERTIFICATE' if children else 'INDEPENDENT_FULL_SOURCE_FD_ENDPOINT_PACKET_NOT_TAIL_CERTIFICATE') if endpoint else ('INDEPENDENT_FULL_SOURCE_FD_BOUNDED_PACKET_NOT_TAIL_CERTIFICATE' if bounded else ('INDEPENDENT_FULL_SOURCE_FD_CHILD_COEFFICIENTS_NOT_TAIL_CERTIFICATE' if children else 'INDEPENDENT_FULL_SOURCE_FD_PACKET_QUADRATURE_NOT_TAIL_CERTIFICATE'))
    if 'scope='+scope not in metadata:raise ValueError('FD operation metadata mismatch')
    if endpoint:
        p=profiles[label]
        if not 0<int(p['source_cutoff_exponent'])<=int(p['horizon_exponent']):raise ValueError('source cutoff must not require linear extrapolation')
        if f"horizon_exponent={p['horizon_exponent']} source_cutoff_exponent={p['source_cutoff_exponent']} quad_order={p['quad_order']}" not in metadata:raise ValueError('FD endpoint metadata mismatch')
    frozen=subprocess.check_output(['git','show',registered+':'+grid],cwd=ROOT)
    if hashlib.sha256(frozen).hexdigest()!=res['input_sha256'][grid]:raise ValueError('FD input grid differs from preregistration')
    expected_rows=list(csv.DictReader(io.StringIO(frozen.decode())));rows=_records(b+'_nodes.csv')
    if len(rows)!=len(expected_rows) or len(rows)!=(9*n if children else n*n):raise ValueError('incomplete FD node history')
    cs=np.zeros(3,complex);coeff={};frequencies={};maxW=0.
    common=('reference_slot','offset','node','omega1','omega2','output_frequency','weight_re','weight_im') if children else ('i','j','omega1','omega2','omega3','weight_re','weight_im')
    for row,source in zip(rows,expected_rows):
        if row['case']!=case or row['profile']!=label or int(row['order'])!=n:raise ValueError('FD row identity mismatch')
        if not np.isfinite([float(v) for k,v in row.items() if k not in ('case','profile')]).all():raise ValueError('nonfinite FD node or diagnostic')
        if any(float(row[k])!=float(source[k]) for k in common):raise ValueError('FD node/grid mismatch')
        w=zrow(row,'weight')
        if children:
            B=zrow(row,'B');value=zrow(row,'contribution');Q=zrow(row,'Qin');s=float(row['output_frequency'])
            if not close(value,2*w*B) or not close(B,1j*s*Q/(2*np.sqrt(2)*float(row['omega1'])*float(row['omega2']))):raise ValueError('mixed child source/news normalization mismatch')
            key=(int(row['reference_slot']),float(row['offset']));coeff[key]=coeff.get(key,0j)+value;frequencies[key]=s;maxW=max(maxW,float(row['W_error']))
        else:
            C=np.array([zrow(row,'C'+str(k)) for k in (1,2,3)])
            if not close(zrow(row,'K'),sum(C),float(sum(abs(C)))):raise ValueError('complete cyclic kernel does not equal three channels')
            cs+=w*C;maxW=max(maxW,*(float(row['W_error'+str(k)]) for k in (1,2,3)))
    result=dict(scope=scope,case=case,profile=label,order=n,nodes=len(rows),max_W_error=maxW,source_sha256=PIN,unsampled_soft_spectral_bound='NOT_ESTABLISHED',analysis_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
    suffixes=['_nodes.csv','_metadata.txt','_claim.json','_resources.json','.log']
    if children:
        saved=_records(b+'_coefficients.csv')
        if len(saved)!=9 or len(coeff)!=9:raise ValueError('incomplete physical child coefficients')
        records=[];seen=set()
        for row in saved:
            key=(int(row['reference_slot']),float(row['offset']));v=zrow(row,'n2_hat')
            if row['case']!=case or row['profile']!=label or int(row['order'])!=n or key not in coeff or key in seen or float(row['output_frequency'])!=frequencies[key] or not np.isfinite(v) or not close(v,coeff[key]):raise ValueError('saved child coefficient differs from full-source node sum')
            seen.add(key);records.append(dict(reference_slot=key[0],offset=key[1],output_frequency=frequencies[key],n2_hat=pair(coeff[key])))
        result['coefficients']=records;suffixes.append('_coefficients.csv')
    else:
        gamma=float(np.real(sum(cs))/(4*np.pi));line=next(x for x in metadata.splitlines() if x.startswith('Gamma3='));saved=float(line.split()[0].split('=',1)[1])
        if not np.isfinite(saved) or not close(gamma,saved,float(sum(abs(cs)))/(4*np.pi)):raise ValueError('saved cubic contraction differs from complete cyclic quadrature')
        result.update(gamma3=gamma,weighted_C=[pair(z) for z in cs],expected_TD_channel_integrals=[pair(-2*z) for z in cs])
    result['data_sha256']={s:hashlib.sha256(Path(b+s).read_bytes()).hexdigest() for s in suffixes}
    return result
def compare(td_prefix,fd_child_prefix,fd_cyclic_prefix):
    from p4_coupled_packet_analysis import analyze
    td=analyze(td_prefix);child=analyze_fd(fd_child_prefix);cyclic=analyze_fd(fd_cyclic_prefix)
    tdres=json.loads(Path(str(td_prefix)+'_resources.json').read_text())
    childres=json.loads(Path(str(fd_child_prefix)+'_resources.json').read_text());cyclicres=json.loads(Path(str(fd_cyclic_prefix)+'_resources.json').read_text())
    parameter_file='data/processed/p4/packet_input_parameters.csv'
    if child['case']!=cyclic['case'] or tdres['command'][3]!=child['case'] or any(r['input_sha256'][parameter_file]!=tdres['input_sha256'][parameter_file] for r in (childres,cyclicres)):raise ValueError('matched physical packet references required')
    rows=_records(str(td_prefix)+'_wave.csv');u=np.array([float(r['u']) for r in rows]);news=np.array([[zrow(r,'child_news_'+str(k)) for k in (1,2,3)] for r in rows])
    values=fourier_coefficients(u,news,child['coefficients']);comparison=[]
    for a,b in zip(values,child['coefficients']):
        z=complex(*a['n2_hat']);ref=complex(*b['n2_hat']);error=abs(z-ref)
        comparison.append(dict(**a,FD_n2_hat=b['n2_hat'],absolute_error=float(error),relative_complex_error=float(error/max(abs(ref),np.finfo(float).tiny)),phase_error_rad=float(np.angle(z/ref)) if abs(ref)>0 else None))
    return dict(scope='INDEPENDENT_PHYSICAL_CANDIDATE_COMPARISON_NOT_GATE_PASS',td_prefix=str(td_prefix),FD_child_prefix=str(fd_child_prefix),FD_cyclic_prefix=str(fd_cyclic_prefix),gamma_TD=td['gamma3'],gamma_FD=cyclic['gamma3'],gamma_relative_difference=abs(td['gamma3']-cyclic['gamma3'])/max(abs(cyclic['gamma3']),np.finfo(float).tiny),coefficients=comparison,errors_outstanding='Initial/slice/boundary/time/source/cancellation and all-frequency remainder ledger; estimated errors are not certificates')
def main():
    p=argparse.ArgumentParser();p.add_argument('prefix',type=Path);p.add_argument('--out',type=Path,required=True);p.add_argument('--td',type=Path);p.add_argument('--cyclic',type=Path);a=p.parse_args()
    if a.td is not None and a.cyclic is None:raise ValueError('a matched cyclic reference is required with TD comparison')
    result=compare(a.td,a.prefix,a.cyclic) if a.td is not None else analyze_fd(a.prefix)
    with a.out.open('x') as f:json.dump(result,f,indent=2)
    print(json.dumps(result,indent=2))
if __name__=='__main__':main()
