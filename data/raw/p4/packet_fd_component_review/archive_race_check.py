"""Deterministic review-owned demonstration of exists/write/read publication race."""
from pathlib import Path
import hashlib,json,threading
out=Path(__file__).resolve().parent;target=out/'race_fixture_source.bin';data=b'complete authenticated scientific source\n'*100
published=threading.Event();release=threading.Event()
def writer():
 with target.open('wb') as f:
  f.write(data[:1]);f.flush();published.set();release.wait();f.write(data[1:]);f.flush()
thread=threading.Thread(target=writer);thread.start();published.wait()
# Exact competing launcher decision: existing path is treated as published.
observed_exists=target.exists();digest=hashlib.sha256(target.read_bytes()).hexdigest();expected=hashlib.sha256(data).hexdigest()
release.set();thread.join()
result=dict(existing_partial_path_observed=observed_exists,competing_reader_hash_mismatch=digest!=expected,final_file_hash_correct=hashlib.sha256(target.read_bytes()).hexdigest()==expected,scope='Review-owned deterministic partial-publication schedule; no FD process or archive modified')
(out/'archive_race_check.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
