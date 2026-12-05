"""Twelve preregistered physical endpoint controls; preserve every attempt."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import json,os,subprocess,sys,time
ROOT=Path(__file__).resolve().parents[4]
OUT=Path(__file__).resolve().parent
def run(job):
    case,label,children=job
    short='T2' if case=='packet_T2_generic' else 'T1'
    prefix=ROOT/'data/raw/p4'/f'packet_fd_endpoint_{"children_" if children else ""}{short}_{label}_attempt1'
    cmd=[sys.executable,'src/p4_packet_fd_jobs.py',case,label,'--endpoint','--out',str(prefix)]
    if children:cmd.append('--children')
    with (OUT/(prefix.name+'_driver.log')).open('x') as log:
        start=time.monotonic();p=subprocess.run(cmd,cwd=ROOT,stdout=log,stderr=subprocess.STDOUT)
    result=dict(case=case,label=label,children=children,prefix=str(prefix),returncode=p.returncode,wall_seconds=time.monotonic()-start)
    print(json.dumps(result),flush=True)
    if p.returncode:raise RuntimeError(result)
    return result
if __name__=='__main__':
    jobs=[(case,label,children) for label in ('source4','source5','linear6') for children in (False,True) for case in ('packet_T2_generic','packet_T1_cancellation')]
    with ThreadPoolExecutor(max_workers=4) as pool:results=list(pool.map(run,jobs))
    with (OUT/'resources.json').open('x') as f:json.dump(dict(jobs=results,max_native_threads=4,preregistration='25647898f95130e30e9ae9b7b3a005dec5526f38'),f,indent=2)
