# Complex-frequency certification — current scope

Latest numerical update: all16/32/64 complete cyclic contours are executed.
Fine reconstruction differs from independent DOP853 by7.24506e-9 relative;
medium/fine change is5.22103e-12, and the fine numerical point lies in the
separate certified direct interval. This is not a certified PathA enclosure.
The original fine process stopped after40 complete nodes; all files/code
were preserved and the remaining24 were executed in disjoint8-node chunks.
The assembler validates original hashes, identical integration body, source
versions, terminal resource records and all192 channels/47616 tail rows.
All64 boundary nodes at R100/T200 are now executed. Their residue differs from fine R80/T160 by9.35214e-15 relative. Single-node complete-source regulator, arbitrary complex homogeneous-scale and parent-exchange controls are also executed; see complex_controls_comparison.json. These empirical comparisons are not interval enclosures.

PASS for the specifically listed linear calculations; NOT_COMPLETE for production nonlinear continuation.

1. Selected simple l4 pole reproduced at the exact approved binary center with radius1e-25,512-bit validated propagation and strict Rouché. Raw: data/raw/p4/jost_certificate_replay.json.
2. All approved source identities, five linear-parent certificates, local radius8e-25 domain, source and endpoint proofs are byte-preserved, not reinterpreted as fresh production residue runs. Baseline inventory reports/phase_04/approved_baseline_sha256.json.
3. Actual R4(-q), incoming/outgoing amplitudes, infinity-basis Wronskian and D4'(q) enclosed directly. Raw: data/raw/p4/actual_conditioning.json. Extension proof theory/phase4/COMPLEX_LINEAR_EXTENSION.md.
4. Initial independent review reruns the Jost and conditioning calculations, checks the tensor/news crosswalk, coefficient extraction and chamber bounds; exact evidence paths appear in INITIAL_INDEPENDENT_REVIEW.md when finalized. This is a separately executed replay of the validated algorithm, not a second numerical integrator or an independent nonlinear residue path.

New completed endpoint/direct-reference evidence: src/p4_overlap_tail.py rigorously encloses the entire actual source overlap with relative rectangle radius<1.71e-10. src/p4_direct_certificate.py supplies the independently normalized physical residue with relative rectangle radius<1.588e-8. Separate complex DOP853 fields/source integration at3 refinements plus T80/120, regulator and complex homogeneous-scale controls agree with that reference under stated estimated errors. See TAIL_INDEPENDENT_REVIEW.md and DIRECT_RESIDUE_INDEPENDENT_REVIEW.md.

Complete cyclic PathA is now implemented and executed on the frozen16-node coarse contour, including actual parent/output fields, both feedbacks and all8 exterior sectors. Real T2 regression passes approved uncertainties. Its coarse reconstruction differs from the separate DOP853 direct reference by1.87962e-6 relative; this is not a hierarchy or interval PASS. Details and preserved failures are in theory/phase4/COMPLEX_CYCLIC_IMPLEMENTATION.md. The32/64-node hierarchy is complete; the independent boundary calculation is also complete.

Pending: a full absolute uncertainty ledger and final scoped independent review of the completed controls; the hierarchy and boundary/control executions are complete. The approved holomorphy theorem cannot substitute for executing these calculations. Reflection nonvanishing alone cannot satisfy production readiness.
