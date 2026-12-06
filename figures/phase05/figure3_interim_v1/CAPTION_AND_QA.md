# Figure3 interim evidence and QA

The independent complete-cyclic contour and direct gravitational residue
calculations are numerically consistent at all five frozen parameters.
This is separate from successful physical real-data inversion.

(a) Actual complex target residues from both paths. Absolute empirical
uncertainties are smaller than the plotted markers. Labels identify all
frozen a values; stars mark the three preregistered held-outs.
(b) Absolute COMPLEX discrepancy and positive combined empirical absolute
uncertainty uA+uB. No statistical confidence interval, fitted curve or
independent random-error model is used.
(c) The actual17-node stationary real-data conditional continuation
terms2M|B| at declared M=100 and G max(e_H) from the observed hierarchy.
These are terms of the current sufficient estimate, not a lower bound on
optimal inverse error. Nominal prior incompatibility, unisolated errors
and the finite-band component remain unresolved in the source ledgers.

Five deterministic parameter cases are shown without exclusions. The source
CSV and provenance hashes bind the actual comparison and real-data ledgers.
No synthetic curves, complex data substituted for real measurements, or
physical inversion claims appear. Full Phase5 error review remains pending;
this is an interim figure, not the final accepted manuscript figure.

Python/matplotlib generates editable PDF/SVG and a600dpi PNG preview at
180x78mm. The source audit has no failure; its PNG-without-TIFF warning is
intentional because the authoritative quantitative exports are vector
PDF/SVG and the PNG is a preview. Panel alignment passes the1.5pt gate.
PDF minimum glyph size is5.6pt. Rendered collision audit has0fail/0warn.
All panels were visually inspected; adjacent labels in(a) were separated
and the layout was re-rendered and re-audited. No image crops or intensity
changes are used. The contained fill overlays reported by the geometry
checker correspond to intended plotted markers/legend regions.

Reproduce:

    OPENBLAS_NUM_THREADS=1 python figures/phase05/figure3_interim_v1/plot.py

The alignment helper is bundled beside the plotting script. It measures
the rendered geometry and does not alter the scientific data.
