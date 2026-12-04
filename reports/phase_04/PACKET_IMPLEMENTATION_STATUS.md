# Independent packet path: linear carriers executed, quadratic gate incomplete

45 independent linear KS evolutions now cover five distinct parents of the
two registered cases, at3 resolutions and6 separate controls. Their fine
carrier discrepancies are<=1.0973e-5 and medium/fine changes<=3.3961e-4.
This is actual physical linear evolution, not FFT output synthesis. It is
not a whole-band waveform norm or quadratic GR packet benchmark. Detailed
method, numerical results, scope and reproduction: LINEAR_PACKET_VALIDATION.md.

The exact full nonlinear source is available in both horizon-regular KS
form (115operators/channel) and complete characteristic exterior form
(49/54/54operators). All exterior coefficients S/(f*q^2) are exactly finite
at q=0; no source term was dropped. The coordinate/matching identities and
complete coefficient conversions are executed symbolic checks, not PDE
source runs. See CHARACTERISTIC_EXTERIOR_PLAN.md under theory/phase4/.

Next: implement matched characteristic exterior and physical scri news,
validate its initial incoming data and causal soft constants, evolve fixed
parent time jets and all complete quadratic sources, then compare both
original finite packets and cubic contractions with independent frequency
references. The existing pure-sector linear boundary is insufficient for
nonlinear mixed sectors. P4.5 remains NOT_RUN. Frozen predictions and all
approved science remain unchanged; no held-out nonlinear target orPhase5.
