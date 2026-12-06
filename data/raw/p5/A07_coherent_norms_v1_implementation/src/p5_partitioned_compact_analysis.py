"""Actual three-chart compact contraction with strict spectral complements.

Input Fourier/cutoff arithmetic is enclosed at the saved numerical nodes.
Saved native GR values and continuum quadrature still require their separate
solver/error ledger. No source response is set to zero on a skipped row.
"""
import argparse,csv,hashlib,json,subprocess
from functools import lru_cache
from pathlib import Path
import numpy as np
from flint import acb,arb,ctx
from p5_campaign import ROOT,load_registration
from p5_reference_charts import carriers
from p5_certified_packet_weights import binary,input_fourier,partition
from p5_input_bounds import normalization_interval
from p5_reflection_jobs import CORE_SHA


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


@lru_cache(None)
def norm(carrier,width):return normalization_interval(binary(carrier),arb(width))


@lru_cache(None)
def news(carrier,width,frequency):
    w=arb(width);f=binary(frequency);o=binary(carrier)
    return norm(carrier,width)*f*f*w*input_fourier(w*(f-o))


def read_native(directory):
    claim=json.loads((directory/'claim.json').read_text())
    if claim['native_core_commit']!=CORE_SHA:raise ValueError('wrong complete physical source core')
    binding=json.loads((directory/'input_sha256.json').read_text())
    for name in ['grid.csv','profile.csv','partition_manifest.csv']:
        path=directory/name
        key=name if name in binding else Path(name).stem
        if path.exists() and key in binding and sha(path)!=binding[key]:raise ValueError('native input binding changed')
    rows=list(csv.DictReader((directory/'data_nodes.csv').open()))
    grid=list(csv.DictReader((directory/'grid.csv').open()))
    if len(rows)!=len(grid):raise ValueError('incomplete physical operator grid')
    result={}
    for row,g in zip(rows,grid):
        if int(row['index'])!=int(g['index']) or any(float(row[k])!=float(v) for k,v in g.items()):raise ValueError('native rows differ from claimed input grid')
        k=int(row['index'])
        if k in result:raise ValueError('duplicate operator node')
        result[k]=row
    if not (directory/'data_complete.txt').is_file():raise ValueError('native operation not terminal')
    names=['claim.json','grid.csv','data_nodes.csv','data_complete.txt','input_sha256.json']
    if (directory/'partition_manifest.csv').exists():names.append('partition_manifest.csv')
    return result,dict(directory=str(directory.relative_to(ROOT)),sha256={p:sha(directory/p) for p in names})


def integrate(nodes,fields,centers,width,outer,chart,swap=False):
    total=[acb(0)]*3;nonzero=0
    for node in nodes:
        k=int(node['index']);freq=[float(node['omega'+str(j)]) for j in [1,2,3]]
        if swap:freq=[freq[1],freq[0],freq[2]]
        cut=partition(list(map(binary,freq)),list(map(binary,centers)),arb(width),outer)[chart]
        if k not in fields:
            if not cut.is_zero():raise ValueError('uncomputed GR row has nonzero proved integration weight')
            continue
        if cut.is_zero():continue
        nonzero+=1;weight=binary(float(node['measure']))*cut
        for f,o in zip(freq,centers):weight*=news(o,width,f)
        weight/=4*arb.pi();row=fields[k]
        order=[2,1,3] if swap else [1,2,3]
        values=[acb(binary(float(row[f'C{j}_re'])),binary(float(row[f'C{j}_im']))) for j in order]
        for j in range(3):total[j]+=weight*values[j]
    return total,nonzero


def build():
    ctx.prec=256;c=load_registration(ROOT,'129dd04e8d224dac4bb8b8831b17540f6f5eeb02')
    phasefile='configs/p5_A_frozen_phases_v1.json'
    if (ROOT/phasefile).read_bytes()!=subprocess.check_output(['git','show','14335ba:'+phasefile],cwd=ROOT):raise ValueError('registered frozen phase changed')
    batch=ROOT/'data/raw/p5/A_reference_chart_batch_v1/resources.json';resources=json.loads(batch.read_text())
    if len(resources['workers'])!=4 or any(x['returncode']!=0 for x in resources['workers']):raise ValueError('supplemental native grid not complete')
    pairs={r['id']:r for r in c['experiment_A']['pairs']};result=[];lineage=[]
    labels=[('coarse',24,6,5,'A_smooth_partition_core5_v1'),('medium',32,7,6,'A_smooth_partition_core6_v1'),('fine',48,8,7,'A_smooth_partition_core7_v1')]
    for witness in c['experiment_A']['witnesses']:
        pair=witness['pair'];width=witness['width'];par=pairs[pair];a=float(par['omega1']);b=float(par['omega2']);levels={}
        for label,n,outer,inner,complement in labels:
            ref={}
            for anchor in ['A','B']:
                path=ROOT/f'data/raw/p5/A_reference_charts/{pair}/{label}/{anchor}/attempt1'
                ref[anchor],record=read_native(path);lineage.append(record)
                ref[anchor+'nodes']=list(csv.DictReader((path/'partition_manifest.csv').open()))
            certpath=ROOT/f'data/raw/p5/{complement}/complements.json';cert=json.loads(certpath.read_text())
            if cert['reproducer_sha256']!=sha(ROOT/'src/p5_compact_complement.py'):raise ValueError('spectral bound version differs; use its archived executed source')
            lineage.append(dict(path=str(certpath.relative_to(ROOT)),sha256=sha(certpath)))
            terms={};bound=arb(0);full=[acb(0)]*3
            x,q=np.polynomial.legendre.leggauss(n);measure=(outer/width)**2*np.outer(q,q)/(2*np.pi)**2
            for kind,factor in [('XYZ',arb(1)),('XXZ',arb(1)/2),('YYZ',arb(1)/2)]:
                centers=carriers(a,b,kind);path=ROOT/f'data/raw/p5/A_finite/{pair}/{label}/{kind}/attempt1'
                native,record=read_native(path);lineage.append(record)
                if len(native)!=n*n:raise ValueError('main core missing rows')
                nodes=[]
                for index in range(n*n):
                    i,j=divmod(index,n);row=native[index]
                    nodes.append({k:row[k] for k in ['index','omega1','omega2','omega3']}|dict(measure=float(measure[i,j])))
                main,count=integrate(nodes,native,centers,width,outer,0)
                uses=([('B',1,False),('A',2,True)] if kind=='XYZ' else
                      [('A',1,False),('A',2,True)] if kind=='XXZ' else [('B',1,False),('B',2,True)])
                charts=[dict(chart='12',weighted_C=list(map(str,main)),nonzero_nodes=count)]
                total=main[:]
                for anchor,chart,swap in uses:
                    value,count=integrate(ref[anchor+'nodes'],ref[anchor],centers,width,outer,chart,swap)
                    charts.append(dict(chart='23' if chart==1 else '31',anchor=anchor,parent_exchange=swap,weighted_C=list(map(str,value)),nonzero_nodes=count))
                    total=[u+v for u,v in zip(total,value)]
                certificate=next(r for r in cert['records'] if r['pair']==pair and r['kind']==kind)
                extra=certificate['prospective_reference_chart_complement']
                if extra['pair_core_sigma']!=inner:raise ValueError('outer numerical core is not the certified inner core')
                u=arb(extra['total_complement_bound']);bound+=factor*u
                terms[kind]=dict(charts=charts,partitioned_complex_Gamma=str(sum(total,acb(0))),rigorous_spectral_complement_upper=str(u))
                full=[z+factor*y for z,y in zip(full,total)]
            levels[label]=dict(terms=terms,full_complex_A3_coefficient=str(sum(full,acb(0))),
                frozen_phase0_A3=str(sum(full,acb(0)).real),full_cyclic_coefficients=list(map(str,full)),
                rigorous_full_history_spectral_complement_upper=str(bound.upper()),
                arithmetic_scope='Arb input/partition weights on saved binary numerical nodes/measures and saved native GR values. This is not a GR solver or continuum quadrature enclosure.')
            print(json.dumps(dict(pair=pair,level=label,A3=levels[label]['frozen_phase0_A3'],spectral_tail=levels[label]['rigorous_full_history_spectral_complement_upper'])),flush=True)
        result.append(dict(pair=pair,width=width,levels=levels))
    return dict(status='ACTUAL_PARTITIONED_CONTRACTIONS_WITH_RIGOROUS_SPECTRAL_COMPONENT_NOT_TOTAL_ERROR',rows=result,lineage=lineage,
        batch_resources_sha256=sha(batch),phase_freeze_sha256=sha(ROOT/phasefile),
        dependency_sha256={p:sha(ROOT/p) for p in ['src/p5_certified_packet_weights.py','src/p5_input_bounds.py','src/p5_reference_charts.py']},
        analysis_sha256=sha(Path(__file__)),scientific_gate_awarded=False,
        source_error_scope='All cyclic and repeated-parent terms included. Native source/resolution/boundary errors and continuum frequency quadrature errors remain separate, empirical or unresolved.')


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--out',required=True,type=Path);a=p.parse_args();r=build()
    with a.out.open('x') as f:json.dump(r,f,indent=2);f.write('\n')
