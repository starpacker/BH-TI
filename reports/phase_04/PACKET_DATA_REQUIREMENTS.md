# Real-data residue recovery: quantitative finite-packet costs

The current implementation does not establish practical residue recovery
from real absorption data. This is an executed conditioning assessment,
not physical information loss. It does not change the frozen real
interval, complex contour, response class or prediction.

`data/raw/p4/packet_data_requirements/reproduce.py` independently recomputes
the existing17-node conformal/cardinal geometry at120 decimal digits and
checks it against the saved continuation assessment. Its output is an
estimated high-precision diagnostic, not interval arithmetic.

For the particular conservative bound already used, a uniform node error
epsilon_H contributes at most

    S epsilon_H + 2 M |B(q)|,
    S=sum|L_j(q)|+|B(q)| sum||L_j||boundary.

The17-node values give |B(q)|=.8356180211 and S=1.372597520125e13.
Even with zero noise the displayed remainder is167.1236 at M=100.
The actual largest estimated data error is.0609426. A proposed absolute
H(q) error budget.01, split evenly between noise and prior remainder,
would require epsilon_H<=3.64273e-16 and M<=.00299180 in this bound;
budget1e-4 would require epsilon_H<=3.64273e-18 and M<=2.99180e-5.
These M values cannot describe the measured H values of order10–27.
Thus this sufficient bound with these17 nodes cannot deliver those
budgets, even before packet errors. These are not necessary costs of all
possible reconstruction algorithms or a new impossibility theorem.
Nominal interpolant/prior compatibility must also hold; it currently fails
at17 nodes for the declared priors. More arithmetic precision alone does
not repair incompatible/noisy source data or the analytic prior gap.

The current compact packets have width sigma=64. Their two-parent
8/sigma frequency core permits output deviations as large as16/sigma=.25,
whereas frozen I=[.800,.818] is only.018 wide. At the illustrative center
Re(q), the geometric sufficient condition for that symmetric core to fit
I is sigma>=1813.73. The corresponding compact-input duration is
12 sigma>=21764.7 M. Requiring disjoint such cores at the closest sampled
node separation would give sigma>185043, merely an optional geometric
diagnostic: nonoverlap is not required for identifiability. No symmetric
nonzero-width core fits at an endpoint of I. Actual compact-time spectra
have leakage outside every finite core; these numbers do not eliminate it.

Under the frozen local analytic packet bound, epsilon_K<=4 M_K delta/r,
take delta=8/sigma and |P|<=Pstar on the measurement band. Reserving a
node-error allowance epsilon_H for bandwidth alone requires the sufficient
condition

    sigma >= 32 Pstar M_K/(r epsilon_H),

plus separately controlled out-of-core leakage, time cutoff, DC,
normalization, source and measurement errors. Neither M_K nor the global
unknown-class M has been independently supplied. The known-GR fixed-input
forward spectral envelopes do not supply these inverse-class priors.
The script records the resulting conditional coefficients rather than
inventing a usable numerical norm bound.

Registered J=g chi'' is exactly zero-DC with compact chi, so its finite
time support does not require fitting or subtracting a measured DC term.
Changing sigma in a future registered protocol preserves that property.
For a different truncated history the frozen cutoff/DC-correction
seminorm error remains mandatory. The current17 monochromatic kernel
samples are not relabelled finite-packet absorption observations.

Direct complex-contour evaluation remains a distinct numerical access
path. Its successful agreement with direct gravitational residues does
not remove these real-data limitations. No held-out nonlinear residue was
evaluated for this assessment.
