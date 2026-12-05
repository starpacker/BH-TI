"""Phase5 registration bindings and exclusive attempts; no scattering identity."""
import hashlib,json,subprocess
from decimal import Decimal,InvalidOperation
from pathlib import Path
import yaml

ROOT=Path(__file__).resolve().parents[1]


def load_registration(root,commit):
    root=Path(root)
    try:
        sha=subprocess.check_output(['git','-C',str(root),'rev-parse','--verify',commit+'^{commit}'],stderr=subprocess.DEVNULL,text=True).strip()
        subprocess.run(['git','-C',str(root),'merge-base','--is-ancestor',sha,'HEAD'],check=True,stderr=subprocess.DEVNULL)
        raw=subprocess.check_output(['git','-C',str(root),'show',sha+':configs/p5_preregister.yaml'],stderr=subprocess.DEVNULL)
    except (subprocess.CalledProcessError,TypeError) as e:raise ValueError('preregistration must be a committed ancestor') from e
    if raw!=(root/'configs/p5_preregister.yaml').read_bytes():raise ValueError('preregistration differs from committed bytes')
    config=yaml.safe_load(raw)
    if hashlib.sha256((root/'configs/frozen_predictions.yaml').read_bytes()).hexdigest()!=config['frozen_prediction_sha256']:
        raise ValueError('immutable frozen prediction changed')
    return config


def frozen_parameter(a,config):
    try:value=Decimal(str(a))
    except InvalidOperation as e:raise ValueError('invalid frozen parameter') from e
    allowed={Decimal(p['a']):p['a'] for p in config['experiment_B']['parameters']}
    if not value.is_finite() or value not in allowed:raise ValueError('not one of five preregistered parameters')
    return allowed[value]


def claim_attempt(directory,record):
    directory=Path(directory);directory.mkdir(parents=True,exist_ok=False)
    with (directory/'claim.json').open('x') as f:json.dump(record,f,indent=2);f.write('\n')
    return directory


def exact_pole_center(certificate):
    import mpmath as mp
    coords=certificate.get('center_binary')
    if not isinstance(coords,list) or len(coords)!=2 or any(not isinstance(c,list) or len(c)!=2 for c in coords):raise ValueError('exact binary pole coordinates required')
    return mp.mpc(*(mp.mpf(int(c[0]))*mp.mpf(2)**int(c[1]) for c in coords))


def direct_spec(config,label):
    import copy
    b=config['experiment_B'];profiles={s['name']:s for s in b['path_B_profiles']};controls=b['path_B_controls']
    s=copy.deepcopy(profiles[label] if label in profiles else profiles['fine'])
    s.update(source_tail_order=controls['source_tail_base_order'],horizon_start=controls['horizon_base_start'])
    if label in profiles:return s
    if label=='regulator':s['cfree']={'c1m2':controls['regulator_c1m2']}
    elif label=='rescaling':s['homogeneous_scales']=controls['scales']
    elif label=='precision':s['source_digits']=controls['source_digits']
    elif label in ['tail'+str(n) for n in controls['source_tail_polynomial_orders']]:s['source_tail_order']=int(label[4:])
    elif label in ['horizon'+x for x in controls['horizon_leading_starts']]:s['horizon_start']=label[7:]
    else:raise ValueError('unregistered direct-path variant')
    s['name']=label;return s


def complex_spec(config,label):
    import copy
    b=config['experiment_B'];profiles=b['path_A_profiles'];control=b['path_A_controls']
    s=copy.deepcopy(profiles[label] if label in profiles else profiles['fine'])
    s.update(c1m2=0,exchange=False,scales=[['1','0']]*3)
    if label in profiles:return s
    s['nodes']=1
    if label=='regulator':s['c1m2']=control['regulator_c1m2']
    elif label=='rescaling':s['scales']=control['scales']
    elif label=='exchange':s['exchange']=True
    elif label=='precision':s['bits']=control['precision_bits']
    else:raise ValueError('unregistered complex profile; contour cannot be changed')
    return s
