# Phase 2 feasibility assessment — physical GR revision

Only Phase 2 feasibility is assessed here. No Phase 3 theorem is claimed. The earlier unsupported source and its QNM-dominance argument are preserved in `reports/phase_02/history/FEASIBILITY_approximate.md`, classified UNVALIDATED_APPROXIMATE_SOURCE_PROBE.

## 1. What the actual data test

The complete published second-order Einstein source is used in all three cyclic channels at T1–T4. `results/p2_triads_v3.csv` contains physical STF-news B, C1–C3, K and cancellation/error data. T1 has cancellation at the sub-percent level; it must not be used to infer a structural zero. Other triads exhibit more readily resolved complete sums. These are finite real-frequency tests of a continuum kernel, not a theorem or proof of identifiability.

## 2. Candidate Route R: local isolation of an oriented retarded pole

**CONJECTURE, conditional analytic route, not established.** Fix ω1=a away from zero, let s=ω1+ω2, and continue ω2=s−a. Select the fundamental l=4 Schwarzschild retarded QNM s=q4 in the lower half-plane, away from the zero-frequency branch cut, l=2 parent poles, mirrored poles and regulator singularities. Write the exact physical C3(s)=g3(s)/(s−q4)+h3(s). If g3(q4)≠0 and C1,C2 are holomorphic and bounded in a puncture-free disk about q4, then

    |(C1+C2)/C3| ≤ M |s−q4| / (|g3(q4)|−L |s−q4|)

for independently bounded M,L on a smaller disk. Require known R4(−q4) to be finite and nonzero, with an explicit lower bound to control division. Then Res B3=−Res K/R4(−q4) for the even-m channel, with conditioning proportional to 1/|R4(−q4)|. Thus the resonant part of C3 is locally recoverable from K to a controlled relative error tending to zero, and Res K=Res C3. The target is initially the resonant part of the physical quadratic response; this does not reconstruct its arbitrary holomorphic part, and does not yet prove recovery on a real frequency band. Exact real-band data may determine an analytic continuation only under the stated analytic class; noisy continuation can be severely ill-conditioned. Extending this to an acceptable full Route R theorem remains a Phase 3 question for the PI.

**Non-singleton model class and derivation route.** Candidate responses have the known complex Schwarzschild linear R and Jost functions and the displayed channel denominators, but allow distinct analytic source-overlap numerators/residues and bounded holomorphic remainders obeying the GR angular selection, exchange and signed-reality relations. For example a nonzero analytic target-numerator deformation with its exchanged/reality partners is a distinct class member; changing a permitted holomorphic remainder also gives distinct members. The class fixes a neighborhood with no extra singularities and declared finite overlap/remainder bounds. Such members are not claimed to be alternative vacuum-GR solutions. Actual complete Einstein scattering is the distinguished physical member; proving it satisfies the analytic/boundedness assumptions remains open. This avoids the vacuous singleton inverse problem of holding the full Einstein source fixed and calling its unique solution a reconstructed operator. Local meromorphic continuation of renormalized radial integrals is required for the GR member. Start from the factorized homogeneous amplitude denominators retained in the raw data. Establish a local Fredholm/Jost continuation and bounds on the source overlap; identify the QNM residue through the l=4 Green-function pole. Bound the l=2 feedback channels on the same disk. The needed residue, disk radius, M,L and tail continuation are unknown; numerical real-axis dominance supplies none of those bounds.

## 3. Shared poles: why the unrestricted resonance claim fails

The three upstream Q coefficients contain parent-normalization denominators as well as output Green denominators. Suppressing numerators, the products have the following Jost factors, where A_l(z)=ain_l(z):

- C3: A2(a) A2(s−a) A4(s) A4(−s).
- C1: A2(s−a) A4(−s) A2(−a) A2(a).
- C2: A2(a) A4(−s) A2(a−s) A2(s−a).

The final factors arise from R at the contracted frequency; the other factors arise from Q. Therefore the A4(−s) poles are shared by **all three terms**, and the l=2 contracted poles can also be shared with parent normalization. A pole observed in a plotted response does not by itself isolate one channel. The specifically oriented A4(s) retarded-output pole is not forced by these explicit factors into C1,C2. This is only a candidate isolation mechanism: the continued source integrals or regularization could still develop a coincident singularity or cancel the proposed residue. Nothing in these denominator expressions establishes residue nonvanishing or rules out those possibilities.

## 4. Concrete falsification route

Before any theorem, use the *continued* full source (not a positive-frequency conjugation shortcut) to compute all three Laurent residues at the chosen q4, repeat with a second regularization, and verify that the feedback residues vanish while the target does not. Prove or refute the required holomorphy and uniform tail bounds analytically. A coincident feedback residue, a zero target residue, an unavoidable intervening cut/pole, failure of the bound, or absence of a controlled path relevant to physical scattering invalidates this candidate. Then seek a genuinely Schwarzschild-constrained Route O or return to the PI; do not replace the target with a generic algebraic rank claim.

The actual full-product contamination η=(|C1|+|C2|)/|C3| is approximately 0.99757,0.91286,0.78799,0.38263 at T1–T4 respectively. None of these points isolates C3 to 10%. The real-frequency T1–T4 data are preliminary motivation: the cancellation changes strongly across bands and the sum channel is not uniformly isolated. Their role is to justify studying the pole mechanism, not to validate the complex-domain assumptions. This Phase 2 deliverable explicitly leaves these tests and any full theorem unexecuted.

## 5. Exact derivative blindness remains response-level

For smooth decaying physical tensor modes X=RJ, choose an SO(3)-invariant symmetric cubic tensor functional C and its associated bilinear angular map Qang. Set δB=λ M ∂u Qang(X,X). Then ⟨X,δB⟩ is the time integral of (2/3)λM ∂u C(X,X,X), hence zero when both endpoints decay. The nonzero waveform change, symmetry and frequency cancellation are checked by `tests/verify_phase1_algebra.py`. On compact nonzero signed-frequency supports its derivative factor obeys reality, and it changes no zero-frequency memory integral. λ supplies the chosen coefficient units and M∂u is dimensionless. This algebra does not construct another vacuum-GR solution. Causal support relative to retarded/advanced scattering times requires separate analysis; there is no claimed causal local metric theory behind the deformation. Label: RESPONSE_LEVEL_NOT_GR.

The separately labeled near-zero-output run stores Q and diagnoses numerical conditioning/tail sensitivity only; it is not evidence about a full-product asymptotic limit.
