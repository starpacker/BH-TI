# Phase3 revision9 artifact index

Scientific gates P3.1–P3.5 pass for the selected-residue Route R under the
original Phase1 hypotheses. Publication state is separately in gates.json.
Earlier v7/v8 reports/predictions and all immutable tags are preserved.

| Deliverable | Evidence |
|---|---|
| Main theorem / inverse problem | theory/IDENTIFIABILITY.tex |
| Complete forward proof | theory/research_v9/ROUTE_R_FORWARD_THEOREM.md |
| Physical source class | theory/research_v9/PHYSICAL_CLASS_NOTE.md |
| GR graph/causal membership | theory/research_v9/GRAPH_MEMBERSHIP_PROOF.md |
| Data / packets / stability | theory/research_v9/DATA_TO_RESIDUE.md |
| Actual source / physical sheet | theory/ANALYTIC_STRUCTURE.md; research_v9/SOURCE_CONTINUATION_NOTE.md, SOURCE_INFINITY_PROOF.md, SOURCE_HORIZON_PROOF.md, SOURCE_EXCHANGE_PROOF.md |
| Lemma ledger / falsifiers | theory/PROOF_DEPENDENCIES.md; COUNTEREXAMPLES.md |
| Preserved accepted blindness | theory/BLINDNESS.tex, BLINDNESS_DOMAIN_V8.md; v8 source/data/logs |
| Frozen physical prediction | configs/frozen_predictions.yaml; frozen_prediction_v9.sha256 |
| Literature / limitations | literature/phase3_novelty_audit.md; research_v9/NOVELTY_AUDIT_ADDITIONS.md |
| Independent referee | theory/research_v9/INDEPENDENT_REVIEW.md; data/raw/p3/v9/independent_review/ |

## Executable mathematical certificates

- src/p3_v9_jost_certificate.py: actual l4 paired-sheet determinant,
  convergent Frobenius majorant, finite outgoing residual Volterra tail,
  validated Taylor propagation, derivative and Rouché certificate.
- src/p3_v9_parent_certificate.py and --five: actual l2 exclusion at
  every specified a; separate T80/T100 test. src/p3_v9_local_domain.py:
  larger common disk, contour and divisor conditioning arithmetic.
- src/p3_v9_source.py: complete immutable Julia expression evaluator with
  exact angular radicals; independent Julia fixture in
  src/jl/p3_v9_source_fixture.jl and data/raw/p3/v9/source_fixture.csv.
- src/p3_v9_source_structure.py: every source divisor/free-regulator
  dependency. src/p3_v9_tail_identity.py: twelve sign tails, twelve raw
  infinity bases, three horizon matrices and two regulator-exchange
  comparisons; src/p3_v9_bare_exchange.py: eight literal bare exchanges.
- src/p3_v9_overlap.py: validated finite contour, convergent horizon tail
  and full nonzero combination. src/p3_v9_tail_bound.py: actual-field
  absolute infinity bound with rational jets/Cauchy remainders.
- tests/test_p3_v9_*.py: source/fixture, interval denominator, Jost,
  parent, Frobenius, canonical Wronskian, Laurent and exact-algebra checks.

Raw source identity JSONLs/logs are under theory/research_v9; raw ball
certificates and actual logs are under data/raw/p3/v9. Count unique
angular/sign/basis cases because exact replay records append. Optional
/tmp exact coefficient caches are not proof inputs and regenerate from
the pinned source. requirements-phase3-v9.txt pins the extra runtime.

The exact upstream SourceEEE.jl SHA is
f3e87b816478b8a540a6caf3668fb827cd205917623ff62be4f462c409045327.
All approved Phase2 source/data and PROJECT.md remain unchanged.

## Independent evidence and reproduction

The independent_review directory contains fresh full finite/endpoints,
root and parent/source results, real logs, argv/environment, software
versions, input hashes and reproduce.py. The reviewer re-executed the
published validated algorithms; the result is not falsely presented as
an independent mathematical integrator implementation. The complete
nonzero lower modulus is .554819282399175794 after all endpoint errors.

REPRODUCE.md and theory/research_v9/SOURCE_REPRODUCTION.md give commands.
Historical Phase2 production commands are not part of the Phase3 replay.
The current replay uses only limited mathematical certificates and tests.
Final local/clean-remote logs, hashes and the immutable branch/tag check
are recorded before handoff. evidence_sha256.json indexes all proof,
code/config and raw evidence except itself and its explanatory manifest;
it avoids recursive self-hashes. The final full SHA is supplied outside
the commit, because a commit cannot contain its own hash.
