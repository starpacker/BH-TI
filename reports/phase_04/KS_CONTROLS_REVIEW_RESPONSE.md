# Scoped review disposition

The independent review found no critical/important scoped source or data
defect and one metadata robustness weakness: the rescaling-case name was
validated, but the numeric homogeneous_scales line could be corrupted.
This did not affect the executed data: independent raw D/Ain and integral
scaling checks already verified their actual numerical values.

The weakness is repaired. A new test first demonstrated acceptance of
incorrect/NaN scales; both are now rejected. The parser authenticates all
three registered complex scale values, with finite numeric fields and the
same precision budget as the physical metadata. Actual boundary/regulator/
rescaling/exchange metadata pass the stricter check.14 complex tests pass;
full current Python regression passes81/81, recorded in post_review_full_python_suite.log. Raw physics data are
unchanged. The independent review describes its pre-fix snapshot and is
preserved as written; this response records the author's verified fix.

The new local/grid KS manufactured checks remain distinct from an actual
physical packet. No physical acceptance gate is promoted by this review.

Author reproduction fix: the review replay tree initially used absolute
workspace symlinks. They are now repository-relative, and the replay
script creates relative links. The independently authored original script
is preserved as original_review_checks_absolute_links.py; hashes and
lineage are in portable_replay_correction.json. Physical inputs/results
are unchanged. The portable replay command has been rerun separately.
