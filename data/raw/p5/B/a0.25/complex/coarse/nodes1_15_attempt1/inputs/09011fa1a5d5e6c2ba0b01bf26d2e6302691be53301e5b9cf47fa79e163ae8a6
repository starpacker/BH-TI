"""Independent finite-band mixed contraction and conservative error propagation."""
from pathlib import Path
import csv,json
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
def main():
    triad=next(r for r in csv.DictReader(open(ROOT/'results/p2_triads_v3.csv')) if r['triad']=='T2')
    levels=[]
    raw=ROOT/'data/raw/p2/v3'
    coarse=np.genfromtxt(raw/'packet_n5.csv',delimiter=',',names=True)
    # Independent sensitivity runs use the same 25 nonzero packet nodes.
    # Charge the maximum across nodes for each channel, summed across directions.
    sensitivity=np.zeros(3)
    checks={}
    for label in ['R8000','horizon','tight','free']:
        a=np.genfromtxt(raw/f'packet_{label}_n5.csv',delimiter=',',names=True)
        if len(a)!=25:raise RuntimeError(f'incomplete sensitivity {label}')
        ds=[max(abs((a[f'C{k}_re']+1j*a[f'C{k}_im'])-(coarse[f'C{k}_re']+1j*coarse[f'C{k}_im']))) for k in (1,2,3)]
        checks[label]=ds;sensitivity+=ds
    # Keep at least the center's complete envelope, and independently measured
    # band sensitivity + physical reference/exchange floor.  No reduction for
    # correlations, angular or frequency cancellation.
    bandu=[]
    for k in (1,2,3):
        ref=(float(triad['benchmark_relative_floor'])+3e-6+1e-10)*max(abs(coarse[f'C{k}_re']+1j*coarse[f'C{k}_im']))
        bandu.append(max(float(triad[f'u_C{k}']),sensitivity[k-1]+ref))
    for n in (5,9,13):
        p=ROOT/f'data/raw/p2/v3/packet_n{n}.csv'
        a=np.genfromtxt(p,names=True,delimiter=',')
        if len(a)!=n*n:raise RuntimeError(f'incomplete packet {n}')
        c=[a[f'C{k}_re']+1j*a[f'C{k}_im'] for k in (1,2,3)]
        weights=a['weight'];K=a['K_re']+1j*a['K_im'];direct=a['direct_re']+1j*a['direct_im']
        # Both signs of the real packet; Gamma3=-4 times mixed inner products.
        factor=1/(4*np.pi)
        by_kernel=factor*sum(weights*K.real)
        by_direct=-factor*sum(weights*direct.real)
        scale=sum(weights*sum(abs(x) for x in c))
        # Absolute sampled band envelope; all unsampled-frequency assumptions
        # are stated explicitly in the report and tested by band node density.
        channel_unc=sum(bandu)
        u_solver=channel_unc*sum(weights)*factor
        variation=max(abs(K-complex(float(triad['K_re']),float(triad['K_im']))))
        levels.append(dict(n=n,Gamma_kernel=by_kernel,Gamma_direct=by_direct,contraction_defect=abs(by_kernel-by_direct),u_solver=u_solver,weight_mass=sum(weights),max_K_variation=variation,integrated_abs_cyclic=scale*factor))
    final=levels[-1]
    # Do not reduce the coarse/fine observed spread using a guessed order.
    u_quad=max(abs(final['Gamma_direct']-x['Gamma_direct']) for x in levels[:-1])
    final.update(u_quadrature=u_quad,u_total=final['u_solver']+u_quad,significance=abs(final['Gamma_direct'])/(final['u_solver']+u_quad))
    # Independent output-grid parent convolutions: these are newly solved Q/R,
    # on each leg's own (contracted frequency, parent frequency) coordinates.
    direct_levels=[]
    for n in (5,9,13):
        a=np.genfromtxt(raw/f'packet_direct_n{n}.csv',delimiter=',',names=True)
        if len(a)!=3*n*n:raise RuntimeError(f'incomplete independent contraction {n}')
        legs=[-sum(a['weight'][a['leg']==k]*a['contraction_re'][a['leg']==k])/(4*np.pi) for k in (1,2,3)]
        direct_levels.append(dict(n=n,legs=legs,total=sum(legs)))
    a=np.genfromtxt(raw/'packet_direct_leg3_n17.csv',delimiter=',',names=True)
    if len(a)!=17*17 or set(a['leg'])!={3}:raise RuntimeError('incomplete refined convolution')
    leg3=-sum(a['weight']*a['contraction_re'])/(4*np.pi)
    finest_legs=direct_levels[-1]['legs'][:2]+[leg3]
    du=[]
    for k in (0,1):
        du.append(max(abs(finest_legs[k]-x['legs'][k]) for x in direct_levels[:-1]))
    # Leg3 order5 was underresolved and led to an actual resolution increase.
    # Keep its failure, use the three finer levels 9/13/17 for uncertainty.
    du.append(max(abs(leg3-x['legs'][2]) for x in direct_levels[1:]))
    dtotal=sum(finest_legs);u_direct_quad=sum(du)
    u_direct_solver=final['u_solver']
    independent=dict(levels=direct_levels,refined_leg3_n17=leg3,
      Gamma=dtotal,u_quadrature_by_leg=du,u_quadrature=u_direct_quad,
      u_solver=u_direct_solver,u_total=u_direct_quad+u_direct_solver,
      significance=abs(dtotal)/(u_direct_quad+u_direct_solver),
      difference_from_K=abs(dtotal-final['Gamma_kernel']),
      combined_comparison_uncertainty=u_direct_quad+u_direct_solver+final['u_total'],
      note='Independent parent convolutions at each reflected output grid; order5 leg3 retained as underresolved, decisive leg3 levels9/13/17.')
    if independent['difference_from_K']>independent['combined_comparison_uncertainty']:
        raise ValueError('independent contraction disagrees beyond combined uncertainty')
    report=dict(triad='T2',parent_halfwidth=.003,reference_halfwidth=.006,levels=levels,independent_contraction=independent,solver_sensitivity_maxima=checks,channel_uncertainty_envelope=bandu,
      domain='C-infinity compact frequency packets, conjugate modes included; Schwartz time profiles',
      interpretation='Physical GR finite-band cubic mixed contraction, independently assembled output-grid parent convolutions, no nonlinear time evolution.',
      uncertainty_limit='Conservative sampled band envelope from four independent solver variations on 25 nodes, retaining the center budget if larger. Not a certified uniform analytic bound between nodes.')
    (ROOT/'results/p2_packet_v3.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2))
if __name__=='__main__':main()
