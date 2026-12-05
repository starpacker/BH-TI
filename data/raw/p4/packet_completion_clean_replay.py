"""Read-only clean-checkout replay of this Phase4 progress component.

Usage: python THIS_SCRIPT CLEAN_ROOT NEW_EXTERNAL_OUTPUT
No live PDE prefix is used, overwritten, or restarted.
"""
from pathlib import Path
import hashlib,json,os,resource,subprocess,sys,time
ROOT=Path(sys.argv[1]).resolve();OUT=Path(sys.argv[2]).resolve();OUT.mkdir(exist_ok=False)
env=dict(os.environ,OPENBLAS_NUM_THREADS='1',PYTHONPATH='/liuyutian/BH_TI/tools/python-phase4:'+str(ROOT/'src'))
commands=[];started=time.monotonic()
def run(label,args):
    command=[sys.executable,*args]
    with (OUT/(label+'.log')).open('x') as log:p=subprocess.run(command,cwd=ROOT,env=env,stdout=log,stderr=subprocess.STDOUT)
    commands.append(dict(label=label,argv=command,returncode=p.returncode))
    if p.returncode:raise RuntimeError(label)
def redirect_replay(label,script,filename):
    source=ROOT/script;target=source.parent/filename;dest=OUT/(label+'.json')
    # Redirect the sole exclusive output open; all input reads and code stay intact.
    run(label,['-c',f'from pathlib import Path; from unittest.mock import patch; import runpy; original=Path.open; target=Path({str(target)!r}); dest=Path({str(dest)!r}); redirect=lambda self,*a,**k: original(dest if self==target else self,*a,**k);\nwith patch.object(Path,"open",redirect): runpy.run_path({str(source)!r},run_name="__main__")'])
    assert json.loads(dest.read_text())==json.loads(target.read_text()),label
inventory=json.loads((ROOT/'reports/phase_04/evidence_sha256.json').read_text())['files']
for p,h in inventory.items():
    assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h['sha256'],p
baseline=json.loads((ROOT/'reports/phase_04/approved_baseline_sha256.json').read_text())
for p,h in baseline.get('files',baseline).items():
    assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==(h['sha256'] if isinstance(h,dict) else h),p
for label,script in [('bounded_tests','tests/test_p4_bounded_packet.py'),('endpoint_tests','tests/test_p4_packet_endpoint.py'),('legacy_jobs','tests/test_p4_packet_fd_jobs.py'),('legacy_admission','tests/test_p4_packet_reference_analysis.py')]:run(label,[script])
run('actual_FD_admissions',['-c','''from pathlib import Path
import json
from p4_packet_reference_analysis import analyze_fd
records=list(Path('data/raw/p4').glob('packet_fd_endpoint_*_analysis.json'))+list(Path('data/raw/p4').glob('packet_fd_bounded_*_analysis.json'))
assert len(records)==18,len(records)
for path in records:
    prefix=Path(str(path)[:-len('_analysis.json')]);actual=analyze_fd(prefix);saved=json.loads(path.read_text())
    actual.pop('analysis_sha256');saved.pop('analysis_sha256')
    assert actual==saved,path
print('PASS18 complete physical FD admissions')'''])
redirect_replay('TD_control_coefficients','data/raw/p4/coupled_packet_control_coefficients/reproduce.py','coefficients.json')
redirect_replay('packet_data_requirements','data/raw/p4/packet_data_requirements/reproduce.py','assessment.json')
folder='data/raw/p4/input_fourier_envelope/'
run('derivatives',[folder+'derivative_bounds.py','--out',str(OUT/'derivatives')])
assert json.loads((OUT/'derivatives/derivatives.json').read_text())==json.loads((ROOT/folder/'attempt3/derivatives.json').read_text())
run('Fourier',[folder+'fourier_envelope.py','--derivatives',str(OUT/'derivatives/derivatives.json'),'--out',str(OUT/'Fourier')])
assert json.loads((OUT/'Fourier/fourier.json').read_text())==json.loads((ROOT/folder/'fourier_attempt2/fourier.json').read_text())
run('Gamma_complement',[folder+'spectral_complement_bound.py','--out',str(OUT/'Gamma')])
assert json.loads((OUT/'Gamma/spectral_complement.json').read_text())==json.loads((ROOT/folder/'complement_attempt1/spectral_complement.json').read_text())
run('child_complement',[folder+'child_spectral_complement_bound.py','--out',str(OUT/'child')])
a=json.loads((OUT/'child/child_complement.json').read_text());b=json.loads((ROOT/folder/'child_complement_attempt1/child_complement.json').read_text())
a.pop('elapsed');b.pop('elapsed');assert a==b
assert not subprocess.check_output(['git','status','--porcelain'],cwd=ROOT).strip()
usage=resource.getrusage(resource.RUSAGE_CHILDREN)
result=dict(status='CLEAN_PROGRESS_REPLAY_PASS_NOT_FINAL_PHASE4_GATE',commit=subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip(),inventory_files=len(inventory),protected_files=len(baseline.get('files',baseline)),commands=commands,wall_seconds=time.monotonic()-started,child_maxrss_KiB=usage.ru_maxrss,child_user_seconds=usage.ru_utime,scope='18 physicalFD admissions,22 completed TD coefficient sets,4 exact certificate replays,conditional data geometry and18 Python tests; no live refined64 inputs, new GR source run, second independent interval algorithm or full Phase4 completion.')
(OUT/'result.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2),flush=True)
