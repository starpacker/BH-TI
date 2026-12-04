# Independent linear qualification review: author disposition

Important finding repaired: the analysis now requires exactly the seven
registered source-input and archive-map entries, valid SHA256 digests,
matching archived bytes, and the exact registered Julia worker command
including case/profile/slot. Empty maps and a wrong command are rejected
before a physical record is admitted. The actual45 datasets already met
these stronger checks in the independent review; none was changed.

The related physical metadata gap is also repaired: width/g are checked,
registered parameters are read from each worker's authenticated archived
input table, width64 is enforced for this registered study, and the actual
width is passed to the independent input transform. Four adversarial
subcases (empty maps, wrong command, width mismatch, g mismatch) first
failed, then passed; all4 analysis tests pass. The full regression is
recorded in linear_packet_full_python_suite.log/resources.json.

The exact pre-fix analyzer is archived in the independent-review directory
as reviewed_analysis_before_fix.py. Its SHA256 matches the review snapshot
c2e01009209fb4b62efa7ed859315d0f6885f8a9eff6c42aaf139534fc1b670b.
The independent report/script/checks remain their original historical
finding, not a second review of the repair. The original review script's
malicious fixture is expected to be rejected by the current analyzer; use
the archived analyzer to reproduce the historical acceptance. Existing
fixture links are repository-relative for clean-checkout portability.

The complete45 records were reanalyzed under the stronger current guard.
Their carrier values remain unchanged. This fixes admission/provenance,
not a hidden physical discrepancy, and awards no P4.5/full-waveform gate.
