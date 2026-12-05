# Phase4 complete evidence index

The final validated scientific snapshot is e48dfedb59117f1d109bb1e65491ca7f6857f3d1. The final metadata/evidence package preserves its scientific source and inputs. Completion is effective on the independently verified atomic branch/tag handoff described in REMOTE_VERIFICATION.md.

| Requirement | Authoritative evidence |
|---|---|
| Authority/preservation | PI_AUTHORIZATION.md; approved_baseline_sha256.json(508files); pre_final_preservation.json(31oldrefs); global evidence_sha256.json |
| Production/source/news | PRODUCTION_INTERFACE.md; literature/solver_provenance.md; theory/phase4/PHYSICAL_NORMALIZATION.md and TD_PACKET_CONTRACTION_NORMALIZATION.md; source/compiler/initial scoped reviews |
| P4.2 linear | results/benchmarks/linear_validation.json and linear_error_envelope.csv;480actual rows in data/raw/p4/linear_*.csv |
| P4.3 nonlinear/independent phase | results/benchmarks/nonlinear_validation.json; three published allowed-parity cases plus two independent monochromatic TD references |
| Complex/independent residues | COMPLEX_CERTIFICATION.md; INDEPENDENT_PATHS.md; RESIDUE_ERROR_LEDGER.md and independent review; actual_conditioning/direct_residue_certificate/complex_A_* raw records |
| Conditioning/real-data limitations | CONDITIONING.md; PACKET_DATA_REQUIREMENTS.md and executable assessment; all15 practical real-data cases remain unresolved |
| Independent physical packets | TIME_DOMAIN.md; results/benchmarks/packet_validation.json;24native coupled_packet profiles; packet_error_ledger/T1_attempt1.json and T2_attempt1.json; final actual-data review |
| All errors/memory/tails | ERROR_BUDGET.md; full-source/compact-input/real-transfer proofs and exact certificate scripts; bounded/input/endpoint/child-boundary controls and reviews; no omitted source or memory |
| P4.6 symmetries/selection | Physical tensor/news, signed/cyclic/exchange/causal boundary tests; actual controls; analytic BBB distinction, no hard-coded numerical GR zero |
| P4.7 clean reproduction | src/p4_reproduction.py; REPRODUCTION_GUIDE.md; data/raw/p4/final_clean_replay/result.json, commands.json, all22stage logs,145tests,9generatedtables and certificate/packet/residue outputs; final independent runtime review |
| Resources | RESOURCE_USAGE.md; final_selected_resource_summary.json(66actual selected jobs); per-job resources/source archives; final replay resources |
| Final handoff | REPORT.md; EXECUTIVE_SUMMARY_ZH.md; PHASE5_READINESS.md; COMPLETION_AUDIT.md; gates.json; REMOTE_VERIFICATION.md; verified phase-04-review-v1 |

The global inventory includes sizes and SHA256, excluding itself. Raw source/input archives preserve native bytes. Verbatim final replay outputs have a separate archive_sha256.json. Historical failures, withdrawn approximations/invalid prototypes, interrupted calculations and earlier review tags remain preserved. Historical pending labels inside original raw outputs describe their generation time, not current gate status.

Native evolutions are independent PDE solutions, not inverse transforms of FD output. Numerical totals remain empirical; identified interval components retain narrower hypotheses. T1/real-data recovery limitations and deferred Minor hardening items are explicit. This checkpoint is not PI approval or Phase5 authorization. Dependencies/licence remain the vendored MIT upstream and pinned Python/Julia manifests; no external credentials or messages are involved.
