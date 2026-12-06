"""Preserve failed auxiliary disk; retry same real box with eta/scale6."""
import json,hashlib,subprocess,sys,time
from pathlib import Path
from p5_campaign import ROOT
from p5_frequency_profile_campaign import request_is_covered
base=ROOT/'data/raw/p5/D2_N42_tight_core_campaign_v1';setup=Path(__file__).parent;manifest=json.loads((base/'manifest.json').read_text());requests={r['id']:r for r in manifest['profiles']}
resource_path=base/'profile_resources.json';original=json.loads(resource_path.read_text());ledger=json.loads(resource_path.read_text())
source=(ROOT/'src/p5_frequency_profiles.py').read_text()
if source.count('eta=8*s')!=1:raise ValueError('unexpected canonical builder')
source=source.replace('eta=8*s','eta=6*s')
source=source.replace("'src/p5_frequency_profiles.py'","'data/raw/p5/D2_N42_tight_core_campaign_v1_setup/profile_builder_eta6.py'")
producer=setup/'profile_builder_eta6.py';producer.write_text(source);repairs=[]
for i,entry in enumerate(original['results']):
    if entry['returncode']==0:continue
    req=requests[entry['id']];parent=(ROOT/entry['directory']).parent;directory=parent/'attempt2';log=parent/'attempt2.log'
    command=[sys.executable,str(producer),'--center',req['center'],'--scale',req['scale'],'--ell',str(req['ell']),'--degree',str(req['degree']),'--radius',str(req['radius']),'--outdir',str(directory)]
    start=time.monotonic()
    with log.open('x') as h:subprocess.run(command,cwd=ROOT,stdout=h,stderr=subprocess.STDOUT,check=True)
    path=directory/'profile.json';record=json.loads(path.read_text())
    if not request_is_covered(record,req):raise ValueError('retry changed certified real frequency domain')
    new=dict(id=entry['id'],directory=str(directory.relative_to(ROOT)),returncode=0,elapsed_seconds=time.monotonic()-start,log=str(log.relative_to(ROOT)),profile_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),retry_scope='Same real request. Auxiliary complex eta/scale reduced8to6; contour decay and every field error re-certified. Original failed attempt preserved.')
    ledger['results'][i]=new;repairs.append(dict(original_entry=entry,new_entry=new,producer_sha256=hashlib.sha256(source.encode()).hexdigest()))
ledger['status']='TERMINAL_PROFILES_WITH_VERIFIED_AUXILIARY_DISK_RETRY';ledger['parent_profile_resources_sha256']=hashlib.sha256(resource_path.read_bytes()).hexdigest();ledger['verified_repairs']=repairs
repaired=base/'profile_resources_repaired_v1.json';repaired.write_text(json.dumps(ledger,indent=2)+'\n')
s=(setup/'private_pairing_aggregate.py').read_text();s=s.replace("'data/raw/p5/D2_N42_tight_core_campaign_v1_setup/private_pairing_aggregate.py'","'data/raw/p5/D2_N42_tight_core_campaign_v1_setup/private_pairing_aggregate_v2.py'");s=s.replace("base/'profile_resources.json'","base/'profile_resources_repaired_v1.json'")
p=setup/'private_pairing_aggregate_v2.py';p.write_text(s)
subprocess.run([sys.executable,str(p),'--base',str(base),'--outdir',str(ROOT/'data/raw/p5/D2_N42_other_pairing_tight_bounds_v2'),'--workers','16'],check=True)
