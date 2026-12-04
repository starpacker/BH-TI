"""External complex benchmarks and empirical refinement envelopes."""
import json,csv,cmath,math
from pathlib import Path
import yaml
ROOT=Path(__file__).resolve().parents[1]


def compare(value,reference,magnitude_limit=.01,phase_limit=.02):
    if not all(math.isfinite(z) for z in (value.real,value.imag,reference.real,reference.imag)) or reference==0:
        raise ValueError('resolved nonzero reference and finite values required')
    mag=abs(abs(value)-abs(reference))/abs(reference)
    phase=abs(cmath.phase(value/reference))
    return dict(magnitude_relative=mag,phase_radians=phase,normalized_complex_discrepancy=abs(value-reference)/abs(reference),
                magnitude_pass=mag<=magnitude_limit,phase_pass=phase<=phase_limit,complex_pass=mag<=magnitude_limit and phase<=phase_limit)


def validate_benchmark_rows(rows,contract):
    expected={c['id']:c for c in contract['cases']}
    if len(rows)!=len(expected) or len({r['id'] for r in rows})!=len(rows):
        raise ValueError('missing or duplicate benchmark cases')
    if {r['id'] for r in rows}!=set(expected):raise ValueError('unregistered benchmark')
    for r in rows:
        if r['sector']!=expected[r['id']]['sector'] or float(r['omega'])!=float(contract['fixed_parent_frequency']):
            raise ValueError('wrong benchmark sector or frequency')
        names=('Q_kernel_re','Q_kernel_im','Q_comparison_re','Q_comparison_im','wronskian_error')
        if any(not math.isfinite(float(r[k])) for k in names):raise ValueError('nonfinite benchmark')
        q=complex(float(r['Q_kernel_re']),float(r['Q_kernel_im']))
        z=complex(float(r['Q_comparison_re']),float(r['Q_comparison_im']))
        if abs(z-q/2)>1e-13*max(1,abs(q)):raise ValueError('wrong preregistered half-kernel convention')
        if abs(float(r['wronskian_error']))>1e-6:raise ValueError('unresolved Green Wronskian normalization')
    return {r['id']:r for r in rows}


def validate_td_rows(rows,frequencies):
    if len(rows)!=len(frequencies):raise ValueError('missing TD reference rows')
    if [float(r['omega']) for r in rows]!=list(frequencies):raise ValueError('TD row frequency/order mismatch')
    for r in rows:
        if any(not math.isfinite(float(r[k])) for k in ('Q_re','Q_im','wronskian_error')):
            raise ValueError('nonfinite TD comparison diagnostics')
        if abs(float(r['wronskian_error']))>1e-6:raise ValueError('unresolved TD-reference Green normalization')


def main():
    config=yaml.safe_load((ROOT/'configs/validation.yaml').read_text())
    b=config['benchmark_runs_v1'];runs={}
    for v in b['hierarchy']:
        runs[v['name']]=validate_benchmark_rows(list(csv.DictReader((ROOT/f"data/raw/p4/benchmarks_{v['name']}.csv").open())),b)
        if set(runs[v['name']])!={c['id'] for c in b['cases']}:raise ValueError('missing benchmark cases')
    results=[]
    z=lambda r:complex(float(r['Q_comparison_re']),float(r['Q_comparison_im']))
    for c in b['cases']:
        case=c['id'];ref=complex(*c['reference']);f=z(runs['fine'][case])
        u=sum(abs(z(rows[case])-f) for k,rows in runs.items() if k!='fine')
        results.append(dict(id=case,reference=[ref.real,ref.imag],computed=[f.real,f.imag],comparison=compare(f,ref),
            variants={label:compare(z(rows[case]),ref) for label,rows in runs.items()},
            finest_two_relative=abs(f-z(runs['medium'][case]))/abs(f),uQ_estimated=u,
            uncertainty='sum of absolute complex variations; not rigorous and no universal model error inferred'))
    tdconfig=config['phase_sensitive_td_benchmark_v1'];reference=[]
    for line in (ROOT/tdconfig['reference']).read_text().splitlines():
        if line.strip() and not line.startswith('#'):reference.append([float(x) for x in line.split()])
    tdrows=list(csv.DictReader((ROOT/'data/raw/p4/td_reference.csv').open()))
    validate_td_rows(tdrows,tdconfig['frequencies'])
    td=[]
    for row,index in zip(tdrows,tdconfig['row_indices']):
        w,re,im,relerr=reference[index]
        if float(row['omega'])!=w:raise ValueError('TD frequency mismatch')
        val=complex(float(row['Q_re']),float(row['Q_im']));ref=complex(re,im)
        td.append(dict(omega=w,comparison=compare(val,ref),computed=[val.real,val.imag],reference=[re,im],
                       reference_relative_window_spread=relerr,
                       independent_method='published monochromatic TD evolution; one grid, not convergence-certified',
                       scope='phase-sensitive comparison only; cannot satisfy P4.5 finite packets'))
    out=dict(status='EXECUTED_EXTERNAL_BENCHMARK_COMPARISON',second_order=results,independent_td=td,
        P4_3_numerical_comparisons_pass=all(r['comparison']['complex_pass'] for r in results+td),
        P4_4_this_benchmark_subset_pass=all(r['finest_two_relative']<=.01 for r in results),
        P4_5='NOT_SATISFIED_BY_MONOCHROMATIC_REFERENCE')
    (ROOT/'results/benchmarks/nonlinear_validation.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2))
if __name__=='__main__':main()
