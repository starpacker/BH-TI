"""Reviewer API-boundary probe; no physical records changed or fabricated."""
import json
from pathlib import Path
import p4_packet_error_ledger as L
class RedirectedSnapshot(L.Snapshot):
 def read_fd(self,prefix):
  # Return another genuinely authenticated record at the aggregator's admission boundary.
  # The aggregator is expected to inspect its result's case/profile, not trust a filename.
  if prefix==L._fd_prefix('T2','coarse'):
   return super().read_fd(L._fd_prefix('T1','coarse'))
  if prefix==L._fd_prefix('T2','medium'):
   return super().read_fd(L._fd_prefix('T2','fine'))
  return super().read_fd(prefix)
x=L.fd_reference('T2',RedirectedSnapshot())
assert x['case']=='T2'
a=x['history']['cyclic']
assert a['coarse']['gamma3']<1e-5 and a['medium']==a['fine']
out={'scope':'Admission-boundary injected genuine foreign record, not mutation of actual inputs','current_actual_records_wrong':False,'aggregator_accepts_foreign_case_in_coarse_slot':True,'aggregator_accepts_wrong_profile_in_medium_slot':True,'severity':'Minor future admission contract hardening; current42FD identities independently correct','foreign_coarse_gamma':a['coarse']['gamma3'],'duplicated_medium_fine':a['medium']==a['fine']}
p=Path('data/raw/p4/packet_error_ledger_independent_review/admission_contract_probe.json');p.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
