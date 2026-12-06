"""Bind completed comparisons and PDE/FD diagnostics without awarding gates."""
import argparse
import hashlib
import json
import math
from pathlib import Path
from p5_campaign import ROOT


def build():
    lineage = []

    def read(name, source=None):
        p = ROOT/name
        result = json.loads(p.read_text())
        if source is not None:
            expected = hashlib.sha256((ROOT/source).read_bytes()).hexdigest()
            if result['analysis_sha256'] != expected:
                raise ValueError('executed analysis source differs')
        lineage.append(dict(path=name, sha256=hashlib.sha256(p.read_bytes()).hexdigest()))
        return result

    B = []
    for a in ['021', '023', '025', '027', '029']:
        r = read(f'results/phase05/B_a{a}_comparison_v1.json', 'src/p5_residue_comparison.py')
        if r['P5_4_gate_awarded'] or r['finite_band_physical_reconstruction_completed']:
            raise ValueError('complex access cannot replace physical-data evidence')
        B.append({k:r[k] for k in ['a','role','Path_A_ResB','Path_B_ResB',
            'Path_A_absolute_u','Path_B_absolute_u','relative_complex_discrepancy',
            'complex_numerical_criteria_met','combined_error_consistent',
            'discriminant_zero_consistent']})
    FD = read('results/phase05/A_compact_core_hierarchy_v1.json')
    PDE = []
    for level in ['coarse','medium']:
        r = read(f'results/phase05/A_full_history_PDE_{level}_v1.json',
                 'src/p5_composite_pde_analysis.py')
        f = next(row for row in FD['rows'] if row['pair']=='A07')
        fd = float(f['levels'][level]['actual_A3_at_frozen_phase'])
        I3 = r['formal_complex_channel_integrals'][2][0]
        T3 = r['physical_A3_channel_contributions'][2][0]
        if not math.isclose(-I3/(16*math.pi),T3,rel_tol=1e-14):
            raise ValueError('formal-slot to physical-channel factor differs')
        PDE.append(dict(level=level, physical_full_A3=r['physical_full_A3'],
            parent_core_FD_full_A3=fd,
            relative_PDE_FD_discrepancy=abs(r['physical_full_A3']-fd)/abs(fd),
            measured_child44_window_pair_L2=r['restricted_D1_child44_real_pair_L2'],
            measured_finite_window_overlap_modulus=abs(I3),
            C3_only_physical_A3_contribution=T3,
            scope='Observed values, NOT certified lower bounds: finite-window and solver errors remain unclosed. The overlap lower inequality applies to the exact fields.'))
    return dict(status='COMPLETED_EVIDENCE_DIAGNOSTICS_NOT_GATE_ACCEPTANCE',
        B_five_complex_comparisons=B,A_primary_PDE_FD=PDE,
        B_real_data_reconstruction_accepted=False,D2_witness_accepted=False,
        scientific_gate_awarded=False,lineage=lineage,
        source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--out',required=True,type=Path)
    a=p.parse_args();r=build()
    with a.out.open('x') as f:json.dump(r,f,indent=2);f.write('\n')
    print(json.dumps(dict(B_complex_rows=len(r['B_five_complex_comparisons']),
        all_B_complex_numerical_criteria=all(x['complex_numerical_criteria_met'] for x in r['B_five_complex_comparisons']),
        PDE_levels=len(r['A_primary_PDE_FD']),scientific_gate_awarded=False)))
