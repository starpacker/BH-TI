"""One registered forward campaign; waits do not consume numerical slots."""
import hashlib
import json
import os
from pathlib import Path
import subprocess
import time

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
PLAN = json.loads((HERE/'plan.json').read_text())


def active(fragment):
    for process in Path('/proc').iterdir():
        if not process.name.isdigit() or int(process.name) == os.getpid():
            continue
        try:
            command = (process/'cmdline').read_bytes().replace(b'\0', b' ').decode()
            if fragment in command and 'python - <<' not in command:
                return True
        except (FileNotFoundError, PermissionError, ProcessLookupError):
            pass
    return False


def unchanged(names):
    for name in names:
        if hashlib.sha256((ROOT/name).read_bytes()).hexdigest() != PLAN['source_sha256'][name]:
            raise ValueError('queued numerical input changed; no execution: '+name)


def run(command, index):
    before = time.monotonic()
    with (HERE/f'command{index:02d}.log').open('x') as log:
        child = subprocess.Popen(command, cwd=ROOT, env=dict(os.environ,
            PYTHONPATH='/liuyutian/BH_TI/tools/python-phase4:'+str(ROOT/'src'),
            OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1'), stdout=log, stderr=subprocess.STDOUT)
        (HERE/f'command{index:02d}_pid.json').write_text(json.dumps(dict(pid=child.pid, command=command))+'\n')
        code = child.wait()
    (HERE/f'command{index:02d}_terminal.json').write_text(json.dumps(dict(
        command=command, returncode=code, wall_seconds=time.monotonic()-before,
        scientific_gate_awarded=False))+'\n')
    print('terminal', index, code, flush=True)
    return code


def main():
    # Native processes inherit these full command fragments. Waiting for all
    # copies also covers workers that could outlive a controller exception.
    while active('A07_coherent_complex_v1_implementation/src/p5_A07_coherent_core.py'):
        time.sleep(30)
    unchanged([name for name in PLAN['source_sha256'] if 'composite' not in name])
    codes = [run(PLAN['commands'][0], 0)]
    # A failed certificate is retained and does not erase an independent
    # registered D1 calculation. It never awards a gate automatically.
    while active('B_finite_coarse_v1/inputs/'):
        time.sleep(30)
    unchanged([name for name in PLAN['source_sha256'] if 'A07_' not in name])
    for index, command in enumerate(PLAN['commands'][1:], 1):
        code = run(command, index)
        codes.append(code)
        if code:
            break
    with (HERE/'terminal.json').open('x') as handle:
        json.dump(dict(returncodes=codes, complete=len(codes)==len(PLAN['commands']),
                       scientific_gate_awarded=False), handle, indent=2)
    return int(any(codes))


if __name__ == '__main__':
    with (HERE/'started.json').open('x') as handle:
        json.dump(dict(pid=os.getpid(), plan_sha256=hashlib.sha256((HERE/'plan.json').read_bytes()).hexdigest(),
                       started_unix=time.time()), handle)
    raise SystemExit(main())
