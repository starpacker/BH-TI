"""Positive full-source spectral complements for the six frozen A contractions.

Generalizes only the prescribed carriers/width in the approved 224/242/422
forward majorant. Not an inverse analytic-norm prior or total solver error.
"""
import argparse,hashlib,importlib.util,json,math,time
from pathlib import Path
from fractions import Fraction as F
from flint import arb,ctx,fmpz_poly
from p5_campaign import ROOT,load_registration
from p5_input_bounds import normalization_interval

path=ROOT/'data/raw/p4/input_fourier_envelope/spectral_complement_bound.py'
spec=importlib.util.spec_from_file_location('approved_spectral_majorant',path);old=importlib.util.module_from_spec(spec);spec.loader.exec_module(old)

def far_bound(poly,carriers,width,chi,M,T):
    T=F(T);delta=width*abs(sum(carriers));assert T>6*delta
    a=max(map(abs,carriers))+abs(sum(carriers));b=F(2,width);grouped={}
    for powers,c in poly.items():grouped[sum(powers)]=grouped.get(sum(powers),F(0))+c
    result=F(0);choices=[]
    for degree,c in sorted(grouped.items()):
        candidates=[]
        for p in range(13):
            for q in range(13):
                if p+q<=degree+2:continue
                value=M[p]*M[q]*3**q*sum((F(math.comb(degree,h))*a**(degree-h)*b**h*T**(h+2-p-q)/(p+q-h-2) for h in range(degree+1)),F(0))
                candidates.append((value,p,q))
        value,p,q=min(candidates);result+=c*value;choices.append(dict(degree=degree,p=p,q=q))
    return 8*M[0]*chi*result,choices

def upper_rational(x):
    a,b=x.upper().man_exp();return F(int(a))*F(2)**int(b)

def build(directory,reference_charts=False,reference_core=8,parent_window_union=False):
    if reference_charts and parent_window_union:raise ValueError('distinct numerical domain bounds')
    ctx.prec=256;start=time.monotonic();c=load_registration(ROOT,'129dd04e8d224dac4bb8b8831b17540f6f5eeb02')
    baseline=json.loads((ROOT/'reports/phase_05/approved_baseline_sha256.json').read_text())['files']
    fpath=ROOT/'data/raw/p4/input_fourier_envelope/fourier_attempt2/fourier.json';dpath=ROOT/'data/raw/p4/input_fourier_envelope/attempt3/derivatives.json'
    for p in [path,fpath,dpath]:
        if hashlib.sha256(p.read_bytes()).hexdigest()!=baseline[str(p.relative_to(ROOT))]:raise ValueError('approved forward bound input changed')
    fd=json.loads(fpath.read_text());ds=json.loads(dpath.read_text());assert fd['derivatives_sha256']==hashlib.sha256(dpath.read_bytes()).hexdigest()
    M=[r['strict_integer_bound'] for r in ds['bounds']];Fbits=128;Qbits=40
    B=[old.quantize_upper(arb(r['Fourier_modulus_ball_upper']),Fbits) for r in fd['records']]
    poly,source_hashes=old.polynomial();step=arb.pi()/8;H=step/2;pairs={p['id']:p for p in c['experiment_A']['pairs']};records=[]
    directory=Path(directory);directory.mkdir(parents=True,exist_ok=False)
    for witness in c['experiment_A']['witnesses']:
        par=pairs[witness['pair']];a=float(par['omega1']);b=float(par['omega2']);width=witness['width']
        for kind,centers in [('XYZ',[a,b,-a-b]),('XXZ',[a,a,-a-b]),('YYZ',[b,b,-a-b])]:
            carriers=list(map(F,centers));delta=width*sum(carriers)
            nearest=int((old.ball(delta)/step+arb(1)/2).floor().unique_fmpz())
            assert abs(old.ball(delta)-nearest*step)<H
            J=(len(B)-3-abs(nearest))//2;indices=list(range(-J,J+1));qindices=list(range(-2*J,2*J+1))
            radius=(arb(J)+arb(1)/2)*step;T=int(radius.lower().floor().unique_fmpz());assert T>6*width*abs(sum(carriers))
            chi=F(width)
            for ell,omega in zip([2,2,4],centers):
                g=old.GLOW[ell];assert old.ball(g*g)<(12 if ell==2 else 180)
                chi*=upper_rational(normalization_interval(abs(omega),width))/g
            B1=[B[abs(j)] for j in indices]
            # tau3=-(tau1+tau2)-delta. Its two-cell sum uncertainty is
            # +/-step; the nearest-center residual is <step/2. Three
            # adjacent certified Fourier cells therefore cover it exactly.
            B3=[max(B[abs(q+nearest+d)] for d in [-1,0,1]) for q in qindices]
            qs=[]
            for slot in [0,1]:qs.append([old.quantize_upper(abs(old.ball(carriers[slot])+j*step/width)+H/width,Qbits) for j in indices])
            qs.append([old.quantize_upper(abs(-old.ball(carriers[0])-old.ball(carriers[1])-q*step/width)+step/width,Qbits) for q in qindices])
            powers=[[[v**p for v in values] for p in range(12)] for values in qs]
            A=[[bb*v for bb,v in zip(B1,powers[0][p])] for p in range(12)]
            C=[[bb*v for bb,v in zip(B1,powers[1][p])] for p in range(12)]
            D=[[bb*v for bb,v in zip(B3,powers[2][p])] for p in range(12)]
            inside={}
            for band in sorted({6,7,8,reference_core}):
                n=0
                while (arb(n+1)+arb(1)/2)*step<=band:n+=1
                assert (arb(n)+arb(1)/2)*step<=band<(arb(n+1)+arb(1)/2)*step
                inside[band]=n
            sums={band:F(0) for band in inside};convolutions={};union_sum=F(0)
            if reference_charts:
                core_n=inside[reference_core];soft=arb(1)/100
                safe=[]
                for slot in [0,1]:safe.append([abs(old.ball(carriers[slot])+j*step/width)-H/width>soft for j in indices])
                coreA=[[v if abs(j)<=core_n else 0 for j,v in zip(indices,row)] for row in A]
                coreC=[[v if abs(j)<=core_n else 0 for j,v in zip(indices,row)] for row in C]
                extraA=[[v if abs(j)>core_n and keep else 0 for j,v,keep in zip(indices,row,safe[0])] for row in A]
                extraC=[[v if abs(j)>core_n and keep else 0 for j,v,keep in zip(indices,row,safe[1])] for row in C]
                refcore=[abs(q*step+old.ball(delta))+step<=reference_core for q in qindices]
                union_convolutions={}
            if parent_window_union:
                masks=[]
                for slot in [0,1]:
                    offsets=[old.ball(width*(carriers[slot]-F(anchor))) for anchor in [a,b]]
                    masks.append([any(abs(offset+j*step)+H<=reference_core for offset in offsets) for j in indices])
                parentA=[[v if keep else 0 for v,keep in zip(row,masks[0])] for row in A]
                parentC=[[v if keep else 0 for v,keep in zip(row,masks[1])] for row in C]
                union_convolutions={}
            for (p,q,r),coefficient in sorted(poly.items()):
                if (p,q) not in convolutions:convolutions[p,q]=list(fmpz_poly(A[p])*fmpz_poly(C[q]))
                total=int(sum(x*y for x,y in zip(convolutions[p,q],D[r])))
                for band,n in inside.items():
                    core=old.weighted_convolution(A[p][J-n:J+n+1],C[q][J-n:J+n+1],D[r][2*J-2*n:2*J+2*n+1])
                    outside=total-core;assert outside>=0
                    sums[band]+=coefficient*F(outside,2**(3*Fbits+Qbits*(p+q+r)))
                if reference_charts:
                    if (p,q) not in union_convolutions:
                        union_convolutions[p,q]=list(fmpz_poly(extraA[p])*fmpz_poly(coreC[q])+fmpz_poly(coreA[p])*fmpz_poly(extraC[q]))
                    correction=int(sum(x*y for x,y,keep in zip(union_convolutions[p,q],D[r],refcore) if keep))
                    n=core_n;core=old.weighted_convolution(A[p][J-n:J+n+1],C[q][J-n:J+n+1],D[r][2*J-2*n:2*J+2*n+1])
                    outside=total-core-correction;assert outside>=0
                    union_sum+=coefficient*F(outside,2**(3*Fbits+Qbits*(p+q+r)))
                if parent_window_union:
                    if (p,q) not in union_convolutions:union_convolutions[p,q]=list(fmpz_poly(parentA[p])*fmpz_poly(parentC[q]))
                    covered=int(sum(x*y for x,y in zip(union_convolutions[p,q],D[r])))
                    outside=total-covered;assert outside>=0
                    union_sum+=coefficient*F(outside,2**(3*Fbits+Qbits*(p+q+r)))
            far,choices=far_bound(poly,carriers,width,chi,M,T);bounds=[]
            for band,value in sums.items():
                finite=old.ball(chi*value)*step**2;bounds.append(dict(band_sigma=band,finite_box_bound=str(finite.upper()),far_bound=str(old.ball(far).upper()),total_complement_bound=str((finite+old.ball(far)).upper())))
            row=dict(pair=witness['pair'],kind=kind,width=width,native_carriers=centers,dimensionless_carrier_mismatch=str(delta),nearest_Fourier_shift=nearest,finite_box_index=J,far_start=T,far_choices=choices,bounds=bounds)
            if reference_charts:
                finite=old.ball(chi*union_sum)*step**2
                row['prospective_reference_chart_complement']=dict(status='BOUND_FOR_EXTENDED_NUMERICAL_DOMAIN_NOT_YET_EVALUATED',pair_core_sigma=reference_core,pair_cores=f'union of all three pair-cores |tau_i|,|tau_j|<={reference_core}',soft_cutoff='1/100 for the otherwise unconstrained parent; excluded strip remains in this positive bound',finite_bound=str(finite.upper()),far_bound=str(old.ball(far).upper()),total_complement_bound=str((finite+old.ball(far)).upper()),supplemental_GR_integrals_computed=False)
            if parent_window_union:
                finite=old.ball(chi*union_sum)*step**2
                row['prospective_parent_window_union_complement']=dict(status='BOUND_FOR_REWEIGHTED_NATIVE_OPERATOR_GRID_NOT_YET_ASSEMBLED',parent_inner_core_sigma=reference_core,parent_windows='Each physical parent frequency belongs to either inner window around frozen a or b; four Cartesian products. Native XYZ,XXZ,YYZ kernels plus exact parent exchange supply the grids.',finite_bound=str(finite.upper()),far_bound=str(old.ball(far).upper()),total_complement_bound=str((finite+old.ball(far)).upper()),reweighted_GR_integrals_computed=False)
            records.append(row);(directory/f"{witness['pair']}_{kind}.json").write_text(json.dumps(row,indent=2)+'\n');print(json.dumps(dict(pair=witness['pair'],kind=kind,bounds=bounds,elapsed_seconds=time.monotonic()-start)),flush=True)
    return dict(status='POSITIVE_SPECIFIC_INPUT_SOURCE_COMPLEMENTS_NOT_TOTAL_ERROR',physical_scope='Same fixed angular 224/242/422 complete-source forward majorant under original physical H1/past-data hypotheses. New compact widths and repeated carriers do not define a new inverse response class.',records=records,source_sha256=source_hashes,dependency_sha256={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in [path,fpath,dpath,ROOT/'src/p5_input_bounds.py']},reproducer_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),elapsed_seconds=time.monotonic()-start)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--outdir',type=Path,required=True);p.add_argument('--reference-charts',action='store_true');p.add_argument('--reference-core',type=int,choices=[5,6,7,8],default=8);p.add_argument('--parent-window-union',action='store_true');a=p.parse_args();r=build(a.outdir,a.reference_charts,a.reference_core,a.parent_window_union)
    with (a.outdir/'complements.json').open('x') as f:json.dump(r,f,indent=2);f.write('\n')
