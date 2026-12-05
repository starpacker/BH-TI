"""Execute the existing registered n9 child radius/tolerance controls.

Profiles, grids, cases and operation were frozen in0754b7d before any
child source calls. No numerical parameter is chosen from a new outcome.
"""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import json,subprocess,sys,time
ROOT=Path(__file__).resolve().parents[4];OUT=Path(__file__).resolve().parent
def run(job):
    case,profile=job;short='T2' if case=='packet_T2_generic' else 'T1'
    prefix=ROOT/'data/raw/p4'/f'packet_fd_children_{short}_{profile}_attempt1'
    command=[sys.executable,'src/p4_packet_fd_jobs.py',case,profile,'--children','--out',str(prefix)]
    start=time.monotonic()
    with (OUT/(prefix.name+'_driver.log')).open('x') as log:p=subprocess.run(command,cwd=ROOT,stdout=log,stderr=subprocess.STDOUT)
    result=dict(command=command,returncode=p.returncode,wall_seconds=time.monotonic()-start)
    print(json.dumps(result),flush=True)
    if p.returncode:raise RuntimeError(result)
    return result
if __name__=='__main__':
    jobs=[(case,profile) for profile in ('boundary','precision') for case in ('packet_T2_generic','packet_T1_cancellation')]
    with ThreadPoolExecutor(max_workers=4) as pool:results=list(pool.map(run,jobs))
    with (OUT/'resources.json').open('x') as f:json.dump(results,f,indent=2)
