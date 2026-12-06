"""Actual five-point comparisons and conditional real-data limitations.

Interim scientific evidence figure; absolute errors remain empirical.
"""
import csv,hashlib,json,sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from audit_panel_alignment import require_matplotlib_panel_alignment
ROOT=Path(__file__).resolve().parents[3];out=Path(__file__).parent
read=lambda p:json.loads(Path(p).read_text())
rows=[];bindings={}
continuation=ROOT/'results/phase05/B_real_continuation_v1.json';real=read(continuation);bindings[str(continuation.relative_to(ROOT))]=hashlib.sha256(continuation.read_bytes()).hexdigest()
for a in ['021','023','025','027','029']:
 path=ROOT/f'results/phase05/B_a{a}_comparison_v1.json';r=read(path);bindings[str(path.relative_to(ROOT))]=hashlib.sha256(path.read_bytes()).hexdigest();rd=next(x for x in real['rows'] if x['a']==r['a'])
 assert r['combined_error_consistent'] and not r['P5_4_gate_awarded']
 assert all(not x.get('residue_reconstruction_accepted',False) for x in [rd])
 rows.append(dict(a=float(r['a']),held_out=r['role']=='held_out',A_re=float(r['Path_A_ResB'][0]),A_im=float(r['Path_A_ResB'][1]),B_re=float(r['Path_B_ResB'][0]),B_im=float(r['Path_B_ResB'][1]),uA=float(r['Path_A_absolute_u']),uB=float(r['Path_B_absolute_u']),discrepancy=float(r['absolute_complex_discrepancy']),conditional_prior_remainder=float(rd['zero_noise_remainder_at_smallest_M']),conditional_noise_term=float(rd['full_grid_noise_bound_gain'])*max(map(float,rd['empirical_H_hierarchy_errors'])),noise_gain=float(rd['full_grid_noise_bound_gain'])))
with (out/'source_data.csv').open('w',newline='') as h:w=csv.DictWriter(h,fieldnames=list(rows[0]),lineterminator='\n');w.writeheader();w.writerows(rows)
plt.rcParams.update({'font.family':'sans-serif','font.sans-serif':['DejaVu Sans'],'font.size':7.5,'axes.labelsize':7.5,'xtick.labelsize':8,'ytick.labelsize':8,'legend.fontsize':6.5,'axes.linewidth':.6,'lines.linewidth':1,'pdf.fonttype':42,'svg.fonttype':'none','savefig.dpi':300})
fig,axes=plt.subplots(1,3,figsize=(180/25.4,78/25.4));fig.subplots_adjust(left=.09,right=.98,bottom=.23,top=.80,wspace=.62)
blue='#236A99';orange='#C46B35';grey='#555555';a=np.array([r['a'] for r in rows]);ticks=[f"{r['a']:.2f}"+('*' if r['held_out'] else '') for r in rows]
ax=axes[0]
for method,color,mark in [('A',blue,'o'),('B',orange,'x')]:
 ax.errorbar([r[method+'_re'] for r in rows],[r[method+'_im'] for r in rows],xerr=[r['u'+method] for r in rows],yerr=[r['u'+method] for r in rows],fmt=mark,color=color,ms=4,mfc='none',capsize=2,label='Contour' if method=='A' else 'Direct GR')
for index,r in enumerate(rows):ax.annotate(f"{r['a']:.2f}"+('*' if r['held_out'] else ''),(r['B_re'],r['B_im']),xytext=[(5,5),(7,-12),(-25,-12),(5,-12),(5,5)][index],textcoords='offset points',fontsize=6.5)
ax.set_xlabel('Real residue');ax.set_ylabel('Imaginary residue');ax.ticklabel_format(style='sci',scilimits=(0,0),axis='both');ax.legend(loc='lower left',frameon=False);ax.margins(.32)
ax=axes[1]
ax.semilogy(a,[r['discrepancy'] for r in rows],'o',color=blue,label='Complex discrepancy',ms=4)
ax.semilogy(a,[r['uA']+r['uB'] for r in rows],'s',color=grey,label='Combined empirical u',ms=3.5)
ax.set_ylabel('Absolute residue scale');ax.set_xlabel('Frozen parameter a');ax.set_xticks(a,ticks);ax.set_ylim(1e-10,1e-6);ax.legend(loc='upper left',frameon=False)
ax=axes[2]
ax.semilogy(a,[r['conditional_prior_remainder'] for r in rows],'s',color=grey,label='Prior remainder',ms=3.5)
ax.semilogy(a,[r['conditional_noise_term'] for r in rows],'o',color=orange,label='Empirical noise term',ms=4)
ax.set_ylabel('Conditional H-error terms');ax.set_xlabel('Frozen parameter a');ax.set_xticks(a,ticks);ax.set_ylim(10,1e14);ax.legend(loc='center left',frameon=False)
for letter,ax in zip('abc',axes):
 ax.spines[['top','right']].set_visible(False);ax.tick_params(direction='out',length=3,width=.6)
 ax.annotate(letter,(0,1),xycoords='axes fraction',xytext=(-24,9),textcoords='offset points',weight='bold',fontsize=9)
fig.text(.09,.95,'Complex-path consistency and unresolved physical inversion',fontsize=9,va='top')
fig.text(.09,.06,'* Held out. Absolute uncertainties are empirical estimates; full Phase 5 acceptance remains pending.',fontsize=6.5)
fig.canvas.draw();require_matplotlib_panel_alignment(fig,json_out=out/'alignment.json',overlay_svg=out/'alignment.svg',tolerance_pt=1.5,require_panel_labels=True,strict=True)
fig.savefig(out/'figure3.pdf')
fig.savefig(out/'figure3.svg')
fig.savefig(out/'figure3.png',dpi=600)
plt.close(fig)
(out/'provenance.json').write_text(json.dumps(dict(status='INTERIM_ACTUAL_DATA_FIGURE_NOT_FINAL_GATE_APPROVAL',sources_sha256=bindings,plot_source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),synthetic_data=False,excluded_parameters=[],full_error_model_review_complete=False,physical_finite_packet_reconstruction_completed=False),indent=2)+'\n')
