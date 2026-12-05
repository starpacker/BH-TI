"""Generate/check the complete committed Phase3 evidence inventory."""
import hashlib
import json
from pathlib import Path
import subprocess
import sys

R = Path(__file__).resolve().parents[1]
PATH = R/'reports/phase_03/evidence_sha256.json'
EXCLUDE = {'reports/phase_03/evidence_sha256.json', 'reports/phase_03/ARTIFACTS.md'}
if '--check' in sys.argv:
    manifest = json.loads(PATH.read_text())
    assert manifest['revision'] == 9
    for name, expected in manifest['files'].items():
        assert hashlib.sha256((R/name).read_bytes()).hexdigest() == expected, name
    print('PASS: all '+str(len(manifest['files']))+' inventoried files match their SHA256.')
else:
    names = subprocess.check_output(['git','-C',str(R),'ls-files','--cached','--others','--exclude-standard','-z']).decode().split('\0')
    files = {name:hashlib.sha256((R/name).read_bytes()).hexdigest()
             for name in sorted(set(names)) if name and name not in EXCLUDE and (R/name).is_file()}
    PATH.write_text(json.dumps(dict(revision=9,algorithm='sha256',
        exclusions=sorted(EXCLUDE),files=files),indent=2)+'\n')
    print('Inventoried '+str(len(files))+' files; excludes self and explanatory ARTIFACTS manifest.')
