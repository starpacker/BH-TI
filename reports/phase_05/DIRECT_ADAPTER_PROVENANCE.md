# Phase5 direct-path extension provenance

Approved original: src/p4_direct_residue.py, SHA256 f12895e53cd1c78c12520250548030564bd25f93452ceb2f79bb406c46828f76. Original remains byte-identical.

New src/p5_direct_residue.py imports its numerical DOP853/horizon/outgoing/quadrature/physical-residue primitives unchanged. Its run body preserves the full source, independent determinant derivative, physical extraction and transformed-tail calculation. Explicit changes:

- preregistration-bound a parameter replaces literal .25, while original Phase4 guard remains untouched;
- source-tail polynomial order is now independently variable (original10);
- horizon leading start is now independently variable (original1e-8), including truthful metadata;
- result reports actual a, actual control spec and new adapter SHA;
- exclusive output attempt, source/config archive and terminal resource/failure record, never overwrite.

No PathA values, cyclic kernel or target identity are imported or used. No upstream source modifications. Field arithmetic remains SciPy binary64, source mpmath precision is separately reported, all estimated errors remain empirical. A nonheldout regression must precede heldout production. Same direct algorithm as Phase4 is reuse of a validated independent path, not a third independent solver or new certificate.
