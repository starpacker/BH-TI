"""All-time L2 error for a full output waveform on a specified parent core.

This is not a test-wave projection error, and not a whole-spectrum gate.
Uncomputed cells receive complete source bounds, never a zero response.
"""
import argparse,hashlib,json,math
from fractions import Fraction as F
from pathlib import Path
from flint import arb,acb,acb_poly,ctx,fmpq
from p5_campaign import ROOT
from p5_frequency_taylor_model import TM
from p5_output_core_campaign import cell_geometry,read,digest
from p5_packet_input_models import packet_news_model
from p5_taylor_signed_tail import real_frequency_box


def rational(x):
    a,b=arb(x).man_exp();return F(int(a))*F(2)**int(b)


def overlap_error_squared(rows):
    """Exact integral of the SQUARE of the summed positive convolution error.

    Each row bounds a density by error on a real parent rectangle(u,v).
    Fourier factors are deliberately applied only by the caller.
    """
    events={}
    for r in rows:
        if r['error'] is None:raise ValueError('unknown waveform errors cannot be zeroed')
        e=F(r['error']);u0,u1=map(F,r['u']);v0,v1=map(F,r['v'])
        if e<0 or not u1>u0 or not v1>v0:raise ValueError('invalid certified rectangle or error')
        for point,change in [(u0+v0,e),(u1+v0,-e),(u0+v1,-e),(u1+v1,e)]:events[point]=events.get(point,F(0))+change
    value=F(0);slope=F(0);total=F(0);previous=None
    for point,change in sorted(events.items()):
        if previous is not None:
            length=point-previous;right=value+slope*length
            if value<0 or right<0:raise ArithmeticError('positive error envelope lost')
            total+=length*(value*value+value*right+right*right)/3;value=right
        slope+=change;previous=point
    if value or slope:raise ArithmeticError('incomplete convolution support')
    return total


def deserialize_model(record):
    coefficients=[acb(0)]*(TM.DEGREE*TM.STRIDE+TM.DEGREE+1)
    if record['degree']!=TM.DEGREE:raise ValueError('wrong model degree')
    for row in record['coefficients']:
        p,q=row['powers']
        if min(p,q)<0 or p+q>TM.DEGREE:raise ValueError('invalid frequency polynomial')
        coefficients[(p+q)*TM.STRIDE+p]=acb(arb(row['real']),arb(row['imag']))
    return TM.from_poly(acb_poly(coefficients),arb(record['remainder_modulus_upper']).upper())


def global_B_bound(frequencies):
    """Direct pointwise R-free source majorant on a nonsoft core cell."""
    import p5_d2_cross_coefficient_bounds as cross
    from p5_compact_complement import old
    P,_=cross.polynomial([2,4,4],[2,-4,2]);boxes=[real_frequency_box(w) for w in frequencies]
    lowers=[b.real.abs_lower() for b in boxes]
    if any(not v>0 for v in lowers):raise ValueError('this source fallback does not certify soft output waveforms')
    Q=[F(old.quantize_upper(abs(b.real).upper(),40),2**40) for b in boxes]
    polynomial=sum((v*Q[0]**p*Q[1]**q*Q[2]**r for (p,q,r),v in P.items()),F(0))
    gprod=math.prod(old.GLOW[l] for l in [2,4,4]);denominator=math.prod(l*l for l in lowers)
    return (16*arb.pi()**3*old.ball(polynomial/gprod)/denominator).upper()


def find_actual_cell(row,libraries):
    key=(row['j'],row['k']);name=f"{row['j']+20:02d}_{row['k']+20:02d}.json"
    for library in libraries:
        if key not in library['selected']:continue
        path=library['directory']/'cells'/name
        if path.exists():
            try:record=read(path)
            except json.JSONDecodeError:continue
            if record['status']=='RIGOROUS_ACTUAL_SINGLE_OUTPUT_PAIRING_CELL':return record,path,library
    return None,None,None


def certify(selection,complex_cells,outdir):
    ctx.prec=384;selection=Path(selection).resolve();complex_cells=[Path(p).resolve() for p in (complex_cells if isinstance(complex_cells,(list,tuple)) else [complex_cells])];outdir=Path(outdir).resolve();outdir.mkdir(parents=True,exist_ok=False)
    s=read(selection)
    if s['total_cells']!=1681:raise ValueError('wrong core source selection')
    if {(r['j'],r['k']) for r in s['rows']}!={(j,k) for j in range(-20,21) for k in range(-20,21)} or len(s['rows'])!=1681:raise ValueError('core coverage gap/duplicate')
    rows=[];lineage=[];computed=0;libraries=[];base_rows={(r['j'],r['k']):r for r in s['rows']}
    for directory in complex_cells:
        claim=read(directory/'claim.json');own_path=Path(claim['selection_path']);own=read(own_path)
        if digest(own_path)!=claim['selection_sha256']:raise ValueError('model library selection changed')
        if len(own['rows'])!=1681:raise ValueError('model library physical core differs')
        for row in own['rows']:
            original=base_rows.get((row['j'],row['k']))
            if original is None or {k:v for k,v in row.items() if k!='selected'}!={k:v for k,v in original.items() if k!='selected'}:raise ValueError('model library changed a physical cell/source bound')
        snapshot=directory.parent/(directory.name+'_implementation');source_hashes=read(snapshot/'source_sha256.json')
        for source,sha in source_hashes.items():
            if digest(snapshot/'src'/source)!=sha:raise ValueError('executed complex implementation changed')
        if libraries and claim['degree']!=libraries[0]['degree']:raise ValueError('different model degrees require explicit re-encoding')
        libraries.append(dict(directory=directory,sources=source_hashes,degree=claim['degree'],selected={(r['j'],r['k']) for r in own['rows'] if r['selected']}))
    TM.DEGREE=libraries[0]['degree'];TM.STRIDE=2*TM.DEGREE+1
    for row in s['rows']:
        j,k=row['j'],row['k'];fs,hx,hy=cell_geometry(j,k);weight=TM(1)
        for f,c,index in zip(fs[:2],['.15','-.50'],[j,k]):weight*=packet_news_model(f,c,96,index)
        actual,path,library=find_actual_cell(row,libraries)
        if actual and actual['status']=='RIGOROUS_ACTUAL_SINGLE_OUTPUT_PAIRING_CELL':
            meta=actual['kernel']
            if (actual['j'],actual['k'])!=(j,k) or meta['physical_quantity']!='single_B' or meta['response_target']!=2:raise ValueError('wrong physical cell')
            if [r['path'] for r in meta['profile_lineage']]!=row['paths'] or [r['sha256'] for r in meta['profile_lineage']]!=row['kernel']['profile_sha256']:raise ValueError('wrong canonical field lineage')
            if meta['implementation_sha256']!=library['sources']['p5_taylor_packet_kernel.py']:raise ValueError('wrong actual source model')
            G=deserialize_model(meta['B'])*weight
            coefficient_radius=sum(((c.real.rad()**2+c.imag.rad()**2).sqrt() for c in G.poly),arb(0))
            error=(G.error+coefficient_radius).upper();computed+=1;scope='Actual complete-source frequency model relative to its midpoint polynomial'
            lineage.append(dict(path=str(path.relative_to(ROOT)),sha256=digest(path)))
        else:
            bound=global_B_bound(fs) if not row.get('selectable',True) else arb(next(c for c in row['kernel']['channels'] if c['target']==2)['C_modulus_upper']).upper()
            error=(bound*weight.abs_bound()).upper();scope='Complete actual source bound for uncomputed cell; nominal approximation only is zero'
        boxes=[real_frequency_box(w).real for w in fs[:2]]
        rows.append(dict(j=j,k=k,u=list(map(str,[rational(boxes[0].lower()),rational(boxes[0].upper())])),v=list(map(str,[rational(boxes[1].lower()),rational(boxes[1].upper())])),error=str(rational(error)),scope=scope))
    squared=overlap_error_squared(rows);bound=(arb(fmpq(squared.numerator,squared.denominator))/(2*arb.pi())**3).sqrt().upper()
    result=dict(status='RIGOROUS_ALL_TIME_L2_ERROR_COMPONENT_FOR_MAIN_PARENT_CORE_ONLY',complex_single_B_time_L2_error_upper=bound.str(100,more=True),physical_real_pair_single_B_time_L2_error_upper=(arb(2).sqrt()*bound).upper().str(100,more=True),
        exact_squared_convolution_error_integral=str(squared),computed_cells=computed,total_cells=1681,rows=rows,actual_complex_cell_hashes=lineage,selection_sha256=digest(selection),source_snapshot_hashes=[dict(directory=str(lib['directory']),files=lib['sources']) for lib in libraries],implementation_sha256=digest(__file__),
        observable='Entire time waveform of the single phase-independent V1a B component with parents in the intended exact8sigma rectangle; not a fixed-q projection.',
        remaining='Outside-parent-core waveform L2 error, other interactions,44mode, exact-phase propagation, numerical confirmation and full P5.7 comparison remain required. A pairing tail bound is not a waveform L2 tail bound.',
        whole_physical_waveform_error_certified=False,scientific_gate_awarded=False)
    (outdir/'executed_source.py').write_bytes(Path(__file__).read_bytes());(outdir/'certificate.json').write_text(json.dumps(result,indent=2)+'\n');print(result['status'],computed,bound,flush=True)
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--selection',required=True,type=Path);p.add_argument('--complex-cells',required=True,type=Path,nargs='+');p.add_argument('--outdir',required=True,type=Path);a=p.parse_args();certify(a.selection,a.complex_cells,a.outdir)
