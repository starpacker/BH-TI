# Review snapshot and verified repair

The independent report/checks.json record the pre-fix analyzer's acceptance
of incomplete provenance. reviewed_analysis_before_fix.py is that EXACT
reviewed version (hash in reviewed_inputs.json), preserved for historical
reproduction. review_checks.py is the independent original script, unchanged.
The current production analyzer intentionally rejects its malicious fixture.

To replay the original review from repository root without using current
analyzer behavior, load the archived module under p4_linear_packet_analysis,
set its ROOT to the repository root, install it in sys.modules, then run
review_checks.py with runpy.run_path. This original script writes its review
artifacts; preserve a copy first if independently annotating them. Its
fixture links are already repository-relative in the committed tree.

The repair is checked independently of that historical acceptance by
`PYTHONPATH=src python3 tests/test_p4_linear_packet_analysis.py` and the
RED/GREEN logs linear_packet_review_fix_red/green.log. Current45 physical
records have also been reanalyzed by src/p4_linear_packet_analysis.py.
LINEAR_PACKET_REVIEW_RESPONSE.md explains the author disposition. No
second author-controlled report is presented as a second independent review.
