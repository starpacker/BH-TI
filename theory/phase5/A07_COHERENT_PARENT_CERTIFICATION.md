# Direct certification of the complete coherent-parent cubic functional

This is an exact reduction for the unchanged A07,width64 target, and also
applies to the registered AH2 input. It is not a new input selection or
a numerical certificate. Computation of the resulting integral remains
required before a further witness is accepted.

Let X,Y be the two prescribed real ell2,m=+/-2 physical-news histories,
Z the prescribed ell4,m=+/-4 reference, and P=X+Y. Angular selection
allows only the magnetic combinations(2,2,-4) and its reality partner.
Consequently the symmetric polarized cubic functional satisfies

    A3[P+Z]=Gamma3[P,P,Z]/2
           =Gamma3[X,Y,Z]+Gamma3[X,X,Z]/2+Gamma3[Y,Y,Z]/2.      (1)

All terms with other signed angular sums vanish by their exact projection,
not by frequency-band separation. In particular(1) retains the repeated
parents even when their spectra overlap. It holds for the full compact
inputs, including soft leakage, repeated histories and noncompact Fourier
tails under the original physical pairing hypotheses.

Using the existing native complex phase-coefficient convention, write

    G=1/2 integral_R² K(u,v,-u-v)
          [Ja_hat(u)+Jb_hat(u)] [Ja_hat(v)+Jb_hat(v)]
                 Jc_hat(-u-v) du dv/(16 pi³).                 (2)

The physical coefficient at reference phasePhi is Re(exp(iPhi)G).
This is exactly the old G=GammaXYZ+(GammaXXZ+GammaYYZ)/2 normalization.
The source K contains all three complex cyclic contributions; neither
feedback is removed. Formula(2) does not evaluate a second-order channel
alone and identify it with total absorption.

Because the two parent slots have the same angular label and parity, the
exchange-summed Einstein source and complete cyclic construction give
K(u,v,-u-v)=K(v,u,-u-v). Their incident factors in(2) are also identical.
With the **same** one-dimensional partition on both axes, off-diagonal
rectangles can therefore be computed once with weight1, and diagonal
squares retain weight1/2. This follows from the full-plane exchange
identity; discarding half a diagonal square would require its own exact
triangular integration and is not allowed by this rule.

The previously certified normalized Gauss fields depend on frequency and
ell, independently of the packet carrier used to weight them. Existing
ell2 canonical profiles from both D2 triads may be reused wherever their
exact frequency domains cover an A07 cell. The same is true for ell4
target profiles. Their original source/profile hashes, normalization,
radial partitions, horizon and infinity bounds remain mandatory.
When a target closure interval crosses profile boundaries, subdivision
must preserve a disjoint full partition. An unavailable field interval
retains the full physical source bound; it cannot become a zero response.

For a changed carrier weight on an existing physical kernel model, choose
the actual nearest Fourier-table center for each packet factor. The
approved whole-real-axis Taylor remainder

    |remainder|<=M0 (6|tau-tau_center|)^N/N!

is valid even if the offset crosses a Fourier table cell. It is not valid
to reuse an old packet's integrated Gamma value or its packet-specific
remainder as the new coherent integral. The saved kernel polynomial and
its full remainder can be reweighted; the old final integral cannot.

An initial expanded-parent numerical core is the union of the two own
carrier windows on each parent axis. At the eight-sigma width used for
A07 this is[.125,.475]²; all other physical frequencies remain in a
positive complement. The existing new numerical-domain complement run
`A_parent_window_complements_v2` gives, in its native binary-input
convention, XYZ<=2.499492e-6, XXZ<=7.642172e-7 andYYZ<=1.987947e-7,
so the weighted full-history complement is<=2.981e-6. These bounds do
not certify the integral inside the expanded domain. Their input decimal/
binary convention must also be matched or its displacement rigorously
charged before transfer to the exact prescribed input.

This computation ordering retains the original physical field equation,
zero-past conditions, physical-news normalization, both signed reality
partners and frozen phase. It introduces no prior, cutoff, replacement
witness, all-order entropy claim or information-loss conclusion.

## Frozen numerical field requests

`data/raw/p5/A07_coherent_gauss_v1/manifest.json` now fixes a common
frequency lattice with computational midpoint.30 and width64,
step pi/(8*64), parent indices-29..29. The resulting square strictly
contains[.125,.475]². The117target requests with indices-58..58 and
twice the parent half-cell width cover the entire exact closure w=-u-v.
There are59ell2 and117ell4 profiles,176in total. The unchanged physical
carriers remain .25/.35/-.60 and the frozen phase remains0.

The midpoint.30 is a grid coordinate, never a replacement physical
carrier. The manifest deliberately uses separate fields for numerical
anchors and physical packet carriers, and does not provide the old
single-packet `carriers` key. The old final-Gamma packet integrator cannot
silently consume it as a different physical triad. A coherent input-weight
adapter and positive full-source complements remain necessary.
