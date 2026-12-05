"""All Python regressions after endpoint extension, with real resources."""
from pathlib import Path
import json,os,resource,subprocess,sys,time
ROOT=Path(__file__).resolve().parents[3]
prefix=ROOT/'data/raw/p4/packet_endpoint_all_python_tests'
command=[sys.executable,'-m','unittest','discover','-s','tests','-p','test_*.py','-v']
start=time.monotonic()
with Path(str(prefix)+'.log').open('x') as log:
    p=subprocess.run(command,cwd=ROOT,stdout=log,stderr=subprocess.STDOUT)
usage=resource.getrusage(resource.RUSAGE_CHILDREN)
result=dict(command=command,returncode=p.returncode,wall_seconds=time.monotonic()-start,child_maxrss_KiB=usage.ru_maxrss,child_user_seconds=usage.ru_utime,PYTHONPATH=os.environ.get('PYTHONPATH'))
with Path(str(prefix)+'_resources.json').open('x') as f:json.dump(result,f,indent=2)
print(json.dumps(result),flush=True)
sys.exit(p.returncode)
