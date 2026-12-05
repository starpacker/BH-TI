import hashlib,json,math,tempfile,unittest
from pathlib import Path
from unittest.mock import patch
import p4_packet_error_ledger as ledger
import numpy as np
from p4_packet_error_ledger import channel_error,assess_observable,require_completion,child_core_coordinate,CompactInputEnvelope,fd_reference,ROOT,upper_float

class PacketErrorLedgerTests(unittest.TestCase):
    def test_pure_imaginary_opposing_changes_cannot_cancel_uncertainty(self):
        # The real cubic change is zero; the independent channel changes are not.
        delta=[8j*math.pi,-8j*math.pi,0]
        self.assertEqual(np.real(sum(delta)),0)
        self.assertAlmostEqual(channel_error(delta,[0,0,0],td=True),2)
        self.assertAlmostEqual(channel_error(delta,[0,0,0],td=False),4)
        for bad in ([0,1],[0,0,float('nan')],[0,0,float('inf')]):
            with self.assertRaises(ValueError):channel_error(bad,[0,0,0],td=True)

    def test_unresolved_cancellation_control_keeps_original_absolute_scale(self):
        result=assess_observable('T1','gamma',3.68e-6,3.65e-6,2e-6,2.5e-5,2.47e-6)
        self.assertFalse(result['resolved'])
        self.assertEqual(result['scale'],1)
        self.assertEqual(result['scale_kind'],'FROZEN_NEAR_ZERO_CONTROL')
        self.assertTrue(result['refinement_pass'])
        self.assertTrue(result['comparison_pass'])
        self.assertGreater(result['relative_refinement_diagnostic'],.3)
        self.assertFalse(result['physical_nonzero_claim'])

    def test_generic_or_child_cannot_pass_by_inflating_uncertainty(self):
        for case,kind in [('T2','gamma'),('T1','child'),('T2','child')]:
            result=assess_observable(case,kind,1e-6,1e-6,1.,1.,1e-6)
            self.assertFalse(result['resolved'])
            self.assertFalse(result['comparison_pass'])
        for error in (-1,float('nan'),float('inf')):
            with self.assertRaises(ValueError):assess_observable('T2','gamma',1,1,error,0,1)
        with self.assertRaises(ValueError):assess_observable('held_out','gamma',1,1,0,0,1)

    def test_combined_consistency_and_original_relative_limits_both_required(self):
        # Within2%, but outside combined errors: an independent discrepancy remains.
        result=assess_observable('T2','gamma',1.01,1.,.001,.001,1.009)
        self.assertTrue(result['threshold_pass']);self.assertFalse(result['combined_error_consistency'])
        self.assertFalse(result['comparison_pass'])
        # Within a large honest error estimate, but misses2%: still fails.
        result=assess_observable('T2','gamma',1.03,1.,.1,.1,1.029)
        self.assertTrue(result['combined_error_consistency']);self.assertFalse(result['threshold_pass'])
        self.assertFalse(result['comparison_pass'])

    def test_no_partial_waveform_is_read_without_completed_resources(self):
        with tempfile.TemporaryDirectory() as directory:
            prefix=Path(directory)/'partial'
            Path(str(prefix)+'_wave.csv').write_text('partial physical output')
            with self.assertRaisesRegex(ValueError,'completed resources'):require_completion(prefix)

    def test_slot2_complement_uses_exchanged_first_parent3(self):
        carriers=[.25,.35,-.6];s=-.35+1/64
        row=dict(reference_slot='2',omega1=str(.25+8.2/64),omega2=str(s-(.25+8.2/64)))
        self.assertAlmostEqual(child_core_coordinate(row,carriers),-7.2)
        row=dict(reference_slot='2',omega1=str(.25-7.2/64),omega2=str(s-(.25-7.2/64)))
        self.assertAlmostEqual(child_core_coordinate(row,carriers),8.2)

    def test_compact_fourier_tail_is_not_silently_replaced_by_gaussian(self):
        from flint import arb
        envelope=CompactInputEnvelope()
        value=envelope.transform(.25+8/64,.25)
        # Independently integrated compact transition probe is about-2e-8.
        self.assertTrue(abs(value)>arb('1e-9'))
        self.assertTrue(abs(value)<arb('1e-7'))
        self.assertFalse(value.contains((2*arb.pi()).sqrt()*arb(-32).exp()))

    def test_input_weight_bound_reaches_each_complex_channel_not_only_gamma(self):
        result=fd_reference('T2')
        audit=json.loads((ROOT/'data/raw/p4/input_fourier_envelope/weight_audit_attempt1/weight_audit.json').read_text())
        record=next(r for r in audit['records'] if r['case']=='T2' and r['profile']=='band_fine')
        expected=[upper_float(x) for x in record['channel_weight_error_bounds']]
        actual=result['weighted_C_error_components']['input_weight_at_fixed_numeric_rule']
        self.assertTrue(all(a>=e for a,e in zip(actual,expected)))
        total=np.sum(list(result['weighted_C_error_components'].values()),axis=0)
        self.assertTrue(np.array_equal(total,result['weighted_C_core_absolute_errors']))

    def test_rebuilt_inventory_cannot_authorize_changed_frozen_prediction(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);files={}
            for name,data in [('configs/validation.yaml',b'fixed'),('data/processed/p4/packet_input_parameters.csv',b'fixed'),('configs/frozen_predictions.yaml',b'changed')]:
                path=root/name;path.parent.mkdir(parents=True,exist_ok=True);path.write_bytes(data)
                files[name]={'sha256':hashlib.sha256(data).hexdigest(),'bytes':len(data)}
            folder=root/'reports/phase_04';folder.mkdir(parents=True)
            (folder/'evidence_sha256.json').write_text(json.dumps({'files':files}))
            (folder/'approved_baseline_sha256.json').write_text(json.dumps({'files':{'configs/frozen_predictions.yaml':hashlib.sha256(b'approved').hexdigest()}}))
            with patch.object(ledger,'ROOT',root):
                with self.assertRaisesRegex(ValueError,'approved baseline'):ledger.Snapshot()

if __name__=='__main__':unittest.main()
