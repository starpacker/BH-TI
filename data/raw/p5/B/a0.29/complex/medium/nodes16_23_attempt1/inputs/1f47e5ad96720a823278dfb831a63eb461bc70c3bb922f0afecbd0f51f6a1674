"""Clean Phase4 reproduction from archived raw numerical/proof inputs.

Outputs go to a new external directory. This reexecutes analysis and proof
algorithms, not multi-hour source evolutions or Phase5 held-out experiments.
"""
import argparse,json,os,platform,resource,shutil,subprocess,sys,time
from contextlib import contextmanager
from pathlib import Path
from unittest.mock import patch

ROOT=Path(__file__).resolve().parents[1]

def prepare_output(out,root=ROOT):
    out=Path(out).resolve();root=Path(root).resolve()
    if out.exists():raise FileExistsError('preserve previous reproduction evidence')
    if out.is_relative_to(root):raise ValueError('use a new external reproduction directory')
    out.mkdir(parents=True,exist_ok=False)
    return out

@contextmanager
def redirect_outputs(mapping):
    """Redirect only declared Path writes of the existing analysis programs.

    Reads retain their immutable archived inputs. This is an output adapter,
    not an I/O sandbox. A final clean-tree check detects unintended writes.
    """
    targets={Path(source).resolve():Path(target).resolve() for source,target in mapping.items()}
    if any(s==t or t.exists() for s,t in targets.items()):raise FileExistsError('exclusive distinct generated outputs required')
    original=Path.open
    def opened(path,mode='r',*args,**kwargs):
        if any(c in mode for c in 'wax+'):
            target=targets.get(path.resolve())
            if target is None:raise ValueError('undeclared analyzer output: '+str(path))
            if mode not in ('w','wb','x','xb'):raise ValueError('append/read-write replay output is unsupported')
            target.parent.mkdir(parents=True,exist_ok=True)
            return original(target,mode.replace('w','x'),*args,**kwargs)
        return original(path,mode,*args,**kwargs)
    with patch.object(Path,'open',opened):yield

def main():
    parser=argparse.ArgumentParser();parser.add_argument('--out',required=True,type=Path);parser.add_argument('--julia',default=shutil.which('julia'));args=parser.parse_args()
    if not args.julia or not Path(args.julia).is_file():raise ValueError('provide the installed pinned Julia binary with --julia')
    if subprocess.check_output(['git','status','--porcelain'],cwd=ROOT).strip():raise ValueError('clean checkout required, including completed raw input records')
    from p4_packet_error_ledger import Snapshot,require_completion
    for short in ('T2','T1'):require_completion(ROOT/'data/raw/p4'/f'coupled_packet_{short}_refined64_attempt1')
    snapshot=Snapshot();out=prepare_output(args.out);commands=[];generated=[];start=time.monotonic()
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',PYTHONDONTWRITEBYTECODE='1',PYTHONPATH=os.environ.get('PYTHONPATH','')+os.pathsep+str(ROOT/'src'))
    def run(label,arguments,python=True):
        command=([sys.executable]+arguments) if python else arguments
        tick=time.monotonic()
        with (out/(label+'.log')).open('x') as log:process=subprocess.run(command,cwd=ROOT,env=env,stdout=log,stderr=subprocess.STDOUT)
        commands.append(dict(label=label,command=command,returncode=process.returncode,wall_seconds=time.monotonic()-tick))
        (out/'commands.json').write_text(json.dumps(commands,indent=2)+'\n')
        if process.returncode:raise RuntimeError('reproduction stage failed: '+label)
    def analyzer(label,script,outputs,argv=()):
        mapping={str(ROOT/name):str(out/'generated'/name) for name in outputs}
        code=f'from pathlib import Path; import runpy,sys; from p4_reproduction import redirect_outputs; sys.argv={[script,*argv]!r};\nwith redirect_outputs({mapping!r}): runpy.run_path({str(ROOT/script)!r},run_name="__main__")'
        run(label,['-c',code])
        for name in outputs:
            path=out/'generated'/name
            if path.suffix=='.json' and json.loads(path.read_text())!=json.loads((ROOT/name).read_text()):raise ValueError('recomputed table differs from pinned result: '+name)
            generated.append(name)
    run('software',['-c','import sys,platform,numpy,scipy,sympy,mpmath,flint; print(sys.version); print(platform.platform()); print({"numpy":numpy.__version__,"scipy":scipy.__version__,"sympy":sympy.__version__,"mpmath":mpmath.__version__,"python_flint":flint.__version__,"FLINT":flint.__FLINT_VERSION__})'])
    run('Julia_software',[args.julia,'--startup-file=no','-e','println("Julia=",VERSION," MPFR=",Base.MPFR.version()," default_BigFloat_bits=",precision(BigFloat))'],python=False)
    run('all_Python_tests',['-m','unittest','discover','-s','tests','-p','test_*.py','-v'])
    analyzer('linear_benchmarks','src/p4_linear_analyze.py',['results/benchmarks/linear_validation.json','results/benchmarks/linear_error_envelope.csv'],['--root',str(ROOT)])
    analyzer('nonlinear_benchmarks','src/p4_benchmark_analyze.py',['results/benchmarks/nonlinear_validation.json'])
    analyzer('direct_gravitational_benchmarks','src/p4_direct_analyze.py',['results/benchmarks/direct_residue_validation.json'])
    for label in ('coarse','medium','fine','boundary'):
        analyzer('complete_complex_'+label,'src/p4_complex_absorption.py',[f'data/raw/p4/complex_A_{label}_evaluated.json'],[label])
    analyzer('complex_controls','src/p4_complex_controls.py',['data/raw/p4/complex_controls_comparison.json'])
    run('selected_pole',['src/p3_v9_jost_certificate.py','--center','data/raw/p3/v9/jost_certificate_final.json','--out',str(out/'selected_pole.json')])
    run('actual_conditioning',['src/p4_conditioning.py',str(out/'actual_conditioning.json')])
    run('full_source_overlap_interval',['src/p4_overlap_tail.py',str(out/'full_source_overlap_interval.json')])
    run('direct_physical_residue_interval',['-c',f'from p4_direct_certificate import certify; certify(out={str(out/"direct_physical_residue_interval.json")!r})'])
    folder='data/raw/p4/input_fourier_envelope/'
    run('compact_derivatives',[folder+'derivative_bounds.py','--out',str(out/'compact_derivatives')])
    run('compact_Fourier',[folder+'fourier_envelope.py','--derivatives',str(out/'compact_derivatives/derivatives.json'),'--out',str(out/'compact_Fourier')])
    run('Gamma_spectral_complements',[folder+'spectral_complement_bound.py','--out',str(out/'Gamma_complements')])
    run('child_spectral_complements',[folder+'child_spectral_complement_bound.py','--out',str(out/'child_complements')])
    for case in ('T2','T1'):
        destination=out/('packet_'+case+'.json')
        run('physical_packet_'+case,['src/p4_packet_error_ledger.py',case,'--out',str(destination)])
        result=json.loads(destination.read_text())
        if not result['numerical_comparison_pass'] or not result['numerical_refinement_pass']:raise ValueError('actual packet numerical criteria failed: '+case)
    run('residue_error_ledger',['src/p4_residue_error_ledger.py','--out',str(out/'residue_error_ledger.json')])
    residue=json.loads((out/'residue_error_ledger.json').read_text())
    if not residue['finest_two_numerical_pass'] or not residue['A_B_combined_error_consistency']:raise ValueError('residue comparison/refinement failed')
    if subprocess.check_output(['git','status','--porcelain'],cwd=ROOT).strip():raise ValueError('reproduction changed the checked input tree')
    usage=resource.getrusage(resource.RUSAGE_CHILDREN)
    result=dict(status='CLEAN_PRODUCTION_ANALYSIS_AND_PROOF_REPLAY_PASS_NOT_PI_APPROVAL',commit=subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip(),
        platform=platform.platform(),python=sys.version,published_inventory_sha256=snapshot.inventory_sha256,generated_benchmark_tables=generated,commands=commands,
        wall_seconds=time.monotonic()-start,child_maxrss_KiB=usage.ru_maxrss,child_user_seconds=usage.ru_utime,
        inputs_unchanged=True,heldout_evaluated=False,new_native_GR_source_jobs=False,
        scope='Regenerated benchmark/complex tables from pinned raw outputs, complete mathematical certificate algorithms and independently evolved packet/FD comparisons. Multi-hour GR source evolutions are archived inputs, not rerun here. Same proof algorithms, not an independent interval integrator.')
    (out/'result.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2),flush=True)

if __name__=='__main__':main()
