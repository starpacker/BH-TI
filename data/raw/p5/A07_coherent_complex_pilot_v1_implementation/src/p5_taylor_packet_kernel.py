"""Complete real-frequency physical kernels retaining parameter correlations."""
import hashlib,time
from collections import OrderedDict
from pathlib import Path
from flint import acb,arb,ctx
from p5_frequency_taylor_model import TM
from p5_packet_kernel_boxes import load_profile
from p5_taylor_signed_tail import tail_taylor,real_frequency_box
from p5_raw_source_matrix import RawSourceMatrix
from p5_regular_source_matrix import RegularSourceMatrix
from p5_frequency_profiles import near_horizon
from p5_frequency_scattering import analytic_remainder
from p5_horizon_gauss_models import horizon_taylor
from p3_v9_source import source_sha256,PINNED_SHA256
import p3_v9_jost_certificate as j


def field_model(field,parameter):
    result=TM(0)
    for coefficient in reversed(field['_coefficients']):result=result*parameter+coefficient
    error=analytic_remainder(field['_bound'],len(field['_coefficients'])-1,parameter.abs_bound()/field['_radius'])
    return result.with_error(error)


_FIELD_CACHE=OrderedDict()

def exact_parameter_key(parameter):
    def ball_key(x):return (tuple(map(int,x.mid().man_exp())),tuple(map(int,x.rad().man_exp())))
    return (TM.DEGREE,TM.STRIDE,ctx.prec,tuple((ball_key(c.real),ball_key(c.imag)) for c in parameter.poly),ball_key(parameter.error))


def prepared_node_models(path,record,parameter):
    key=(str(path),exact_parameter_key(parameter))
    if key in _FIELD_CACHE:
        value=_FIELD_CACHE.pop(key);_FIELD_CACHE[key]=value;return value
    value=[[(field_model(n['n'],parameter),field_model(n['psi'],parameter)) for n in p['nodes']] for p in record['panels']]
    _FIELD_CACHE[key]=value
    if len(_FIELD_CACHE)>64:_FIELD_CACHE.popitem(last=False)
    return value


def serialize_model(model):
    return dict(degree=TM.DEGREE,remainder_modulus_upper=str(model.error),
        coefficients=[dict(powers=[k%TM.STRIDE,k//TM.STRIDE-k%TM.STRIDE],real=c.real.str(40,more=True),imag=c.imag.str(40,more=True))
            for k,c in enumerate(model.poly) if not c.is_zero()])


def physical_channel(overlap,pref,reflection=None):
    """Construct B directly; absorption additionally multiplies by -R.

    No division by R is used, including at physical reflection zeros.
    """
    response=pref*overlap
    return response if reflection is None else -reflection*response


def kernel_taylor(paths,frequencies,ells,ms,response_target=None):
    if response_target is not None and response_target not in (0,1,2):
        raise ValueError('response target must be one physical slot0/1/2')
    targets=(0,1,2) if response_target is None else (response_target,)
    ctx.prec=384;start=time.monotonic();fs=list(frequencies)
    if source_sha256()!=PINNED_SHA256:raise ValueError('published complete source changed')
    records=[load_profile(str(p)) for p in paths];boxes=[real_frequency_box(f) for f in fs];parameters=[]
    for record,w,ell in zip(records,boxes,ells):
        if record['ell']!=ell or not abs(w.real-record['_center']).upper()<record['_scale']:
            raise ValueError('physical frequency square not inside exact canonical field domain')
    for record,w in zip(records,fs):parameters.append((w-record['_center'])/record['_scale'])
    if any(arb(r['horizon_endpoint'])!=arb(17)/8 for r in records):raise ValueError('horizon charts do not join finite body at 17/8')
    R=records[0]['exterior_radius'];gauss=records[0]['gauss_order'];count=len(records[0]['panels'])
    if any(r['exterior_radius']!=R or r['gauss_order']!=gauss or len(r['panels'])!=count for r in records):raise ValueError('canonical Gauss geometries differ')
    reflections=[field_model(r['master_reflection'],t) for r,t in zip(records,parameters)]
    tail,tail_metadata=tail_taylor(fs,ells,ms,reflections,radius=R,targets=targets)
    horizon,horizon_metadata=horizon_taylor(paths,fs,ells,ms,targets=targets)
    # Each one-dimensional frequency model is shared by every cyclic term.
    # All subsequent multiplication uses the SAME two real parameters.
    prepared=[prepared_node_models(path,record,t) for path,record,t in zip(paths,records,parameters)]
    node_models=[]
    for panel_index in range(count):
        panels=[r['panels'][panel_index] for r in records]
        if any((p['left'],p['right'])!=(panels[0]['left'],panels[0]['right']) for p in panels):raise ValueError('Gauss partitions differ')
        models=[]
        for node_index in range(gauss):
            nodes=[p['nodes'][node_index] for p in panels]
            if any(n['r']!=nodes[0]['r'] or n['weight']!=nodes[0]['weight'] for n in nodes):raise ValueError('Gauss nodes differ')
            models.append([p[panel_index][node_index] for p in prepared])
        node_models.append(models)
    total=TM(0);channels=[];gs=[arb(12 if ell==2 else 180).sqrt() for ell in ells]
    for position,target in enumerate(targets):
        i,jj=[s for s in range(3) if s!=target];angles=tuple(ells[s] for s in [i,jj,target]);magnetic=(ms[i],ms[jj])
        matrix=RawSourceMatrix(angles,magnetic,fs[i],fs[jj],convert=TM)
        scalar=RawSourceMatrix(angles,magnetic,boxes[i],boxes[jj])
        finite=TM(0);qerror=arb(0)
        for panel_index in range(count):
            panels=[r['panels'][panel_index] for r in records];panel=panels[0]
            left=arb(panel['left']);right=arb(panel['right']);h=right-left;Rg=arb(panel['radial_analytic_radius'])
            rr=acb(arb(left+h/2,Rg),arb(0,Rg));x=rr+2*(rr/2-1).log()
            bounds=[[arb(p['normalized_n_cauchy_modulus']).upper(),arb(p['normalized_psi_cauchy_modulus']).upper()] for p in panels]
            M=arb(0)
            for (basis,_,_),entry in zip(scalar.rows,scalar.entries_z(1/rr)):
                M+=j.az(entry)*bounds[i][basis[0]]*bounds[jj][basis[1]]*bounds[target][0]
            M*=j.az((2*acb(0,1)*boxes[target]*x).exp());ratio=h/(2*Rg)
            if not 0<ratio<1:raise ValueError('Gauss analytic disk does not certify the physical segment')
            qerror+=2*h*M*ratio**(2*gauss)/(1-ratio)
            for node_index,models in enumerate(node_models[panel_index]):
                node=panel['nodes'][node_index];r=arb(node['r']);weight=arb(node['weight']);x=r+2*(r/2-1).log()
                source=matrix.source(*models[i],*models[jj],r)
                phase=(2*acb(0,1)*fs[target]*x).exp()
                finite+=weight*models[target][0].conjugate()*source*phase
        pref=gs[target]/(4*fs[i]*fs[jj]*gs[i]*gs[jj])
        C=physical_channel(finite+tail[position]+horizon[position],pref,
            reflections[target] if response_target is None else None)
        pref_upper=gs[target]/(4*boxes[i].abs_lower()*boxes[jj].abs_lower()*gs[i]*gs[jj])
        C=C.with_error(j.up(pref_upper*qerror));total+=C
        channels.append(dict(target=target,**{'C' if response_target is None else 'B':serialize_model(C)},finite_overlap_model_error=str(finite.error),
            horizon_metadata=horizon_metadata[position],finite_gauss_positive_error=str(j.up(qerror)),
            tail_metadata=tail_metadata[position]))
    metadata=dict(status='ACTUAL_COMPLETE_PHYSICAL_KERNEL_TAYLOR_MODEL_NOT_PACKET_COEFFICIENT' if response_target is None else 'ACTUAL_SINGLE_OUTPUT_FULL_SOURCE_B_TAYLOR_MODEL_NOT_PACKET_COEFFICIENT',frequency_Taylor_degree=TM.DEGREE,
        physical_quantity='cyclic_K' if response_target is None else 'single_B',response_target=response_target,
        **{'K' if response_target is None else 'B':serialize_model(total)},channels=channels,profile_lineage=[dict(path=str(p),sha256=r['_sha256']) for p,r in zip(paths,records)],
        implementation_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),bits=ctx.prec,elapsed_seconds=time.monotonic()-start,
        scope='Original two real frequency parameters shared across all source, field, phase, normalization, cyclic and endpoint terms; every Taylor truncation is charged.',
        D2_coefficient_certified=False,scientific_gate_awarded=False)
    return total,metadata
