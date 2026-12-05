# Independent review: real-frequency finite-packet reference component

Date: 2026-12-05. Reviewed the untracked feature snapshot at HEAD/preregistration `de98fb7e379e32d4083805509981221a07c25654`, including the input frequency-grid builder, launcher, native FD worker and unchanged approved real-frequency production adapter. The PI authorization remains Phase4 only. This is a distinct review; the coupled-TD clock repair and earlier incoming-memory minors were not re-reviewed. No author source, existing output or live job was changed/restarted; no agent was spawned. Fresh evidence is under `data/raw/p4/packet_fd_component_review/`.

## Prioritized findings

**Important 1 — ambient BHN_ROOT can bypass the archived scientific source.** The unchanged `bhti_qfactor.jl` selects its actual vendor tree with `get(ENV,"BHN_ROOT",default)`. The new launcher inherits the ambient environment while archiving only the default `external/BlackHoleNonlinearities.jl` tree. Therefore the recorded source archive does not establish which QFactor/source bytes were executed when an override is present.

An isolated review-only Julia process included `p4_production.jl` with BHN_ROOT pointing at a review-owned stub tree; it loaded the stub QFactor and printed `REVIEW_VENDOR_OVERRIDE_LOADED=true`. This is an include-path test, not a fake physical evaluation. Evidence: `override_include.log` and `override_vendor/jl/QFactor.jl`. Pin/clear the override for these registered jobs, or explicitly authenticate the actual selected tree and record it. Preserve original attempts and use new attempts if runtime provenance needs re-establishment.

The current reviewer environment has BHN_ROOT unset. The author's native-only live-process observation also records it unset for the running T1 medium/fine workers. That supports those observations, but cannot retroactively attest the launch environment of already terminated coarse workers. No evidence was found that an actual present worker used a different vendor; the defect is the missing enforced dependency selection.

**Important 2 — archive publication is not atomic across concurrent launchers.** The launcher uses `if not target.exists(): target.write_bytes(data)` followed by a hash read. A second launcher can observe the created path before the first write is complete and fail its hash check. The author observed T2 medium/fine launcher sessions terminate with `FD archive hash mismatch` before creating claim/log/native outputs while other FD launchers were active. These are startup failures, not physical solver results.

A deterministic review-owned partial-publication schedule reproduces exactly this existence/read hazard: an existing partial path is visible to a competing reader, its hash mismatches, and the final file becomes correct after the original writer completes. Evidence: `archive_race_check.py`, JSON and log. Publish complete content atomically, for example through a unique temporary file followed by an atomic no-clobber publication, and verify any winner's immutable bytes. Preserve the observed startup failure records even though they precede native claims/resources. No original shared archive was modified by this review.

**Critical mathematical/source-normalization defect:** none identified. The 2D and 1D integration measures, mixed response factor and cyclic normalization are consistent with the stated physical conventions. Existing coarse discrepancies and unbounded remainders prevent physical acceptance, as described below.

## Input spectra and integration geometry

The grid uses the original two compact incoming packets, with native A,g,width and signed carrier constants. `news_spectrum` integrates the actual compact C-infinity-windowed primitive and retains its exact external omega² factor. It does not replace the physical input by an unwindowed Gaussian. Setting p.A and p.g from the registered table avoids fitting an input normalization to scattered data.

For delta1=(h1+h2/sqrt3)/sigma, delta2=(-h1+h2/sqrt3)/sigma and delta3=-delta1-delta2, independent algebra gives

`abs det(d(omega1,omega2)/d(h1,h2))=2/(sqrt3 sigma²)`

and the Gaussian-envelope exponent `sigma²(delta1²+delta2²+delta3²)/2=h1²+h2²`. Thus the Hermite weight compensation exp(h1²+h2²), Jacobian and Fourier measure /(2pi)² are correct. These equations explain an efficient mesh; the implemented integrand still contains all three full compact spectra.

All eight frozen input grids—both packets and n=5,9,13,17—were regenerated independently from the current builder and matched the preregistered files node-by-node, including weights. Their bytes match the preregistration commit. An independent direct time-product calculation also checks the constant-kernel Fourier convolution normalization. That check tests input spectra, measure and coordinate mapping; it does not validate a rapidly varying physical K or its unsampled tails.

For child output s=-omega_k+offset, the mesh sets delta_i=offset/2+h/sigma and delta_j=offset/2-h/sigma. The product Gaussian exponent is h²+sigma² offset²/4, and `domega/(2pi)=dh/(2pi sigma)`. The weight in child_grid is therefore correct. The mixed physical child is `2 integral B Ji Jj domega/(2pi)`, so the explicit factor2 in the constant-kernel check is required. Fresh independent checks cover both packets, every child and all three offsets.

The child-grid API currently prepares comparison INPUT weights only. There is no implemented physical child-scattering runner or resulting set of complex child Fourier coefficients in this component. A constant-kernel test is not evidence that those physical waveform comparisons were executed.

## Complete cyclic source and physical normalization

The native worker invokes the approved `p4_cyclic` implementation for each actual signed triad, retaining each C_k and B_k before summation. The two difference-frequency feedbacks and direct sum channel remain present. The angular labels m=(2,2,-4) close; each output has -m_k, with the even-m reality factor already present in C_k. There is no extra Gaunt multiplication in the packet quadrature.

For real frequencies, the production adapter computes the reflection factor at the negative output by conjugation of the physical real-frequency reflection. This use of signed reality is appropriate on the real axis and is not an unjustified off-axis conjugation. It converts the unchanged exchange-summed source coefficient to the approved symmetric B. The worker's contraction uses K=sum(C_k), not a rearrangement of a target residue theorem.

With mixed TD child n2_ij=2B(Ji,Jj), the real tensor partners and energy cross term give the fixed TD factor `-1/(8pi) Re integral sum n1_k n2_ij`. Substitution of C_k=-R_k B_ij produces `1/(4pi) Re integral K Jhat1 Jhat2 Jhat3 domega1 domega2/(2pi)²`. The FD worker implements exactly that latter factor; no additional mixed factor belongs in Gamma. The separate child coefficient calculation needs2B, as above. No fitted amplitude or phase is justified by the present discrepancies.

The approved real-frequency solver and full source are reused unchanged. Their earlier validation is shared scientific infrastructure, not newly reproduced by the six new Python tests. Runtime provenance must still close the BHN_ROOT gap. No TD scattered waveform supplies the FD response, and no FD scattered waveform supplies the coupled PDE initial data.

## Coarse actual outputs and comparison limits

Both coarse FD attempts are terminal0 and contain all25 frozen nodes and all three cyclic channels. Independent read-only reconstruction verifies finite numerical fields, grid coordinates/weights, node coverage, C1+C2+C3=K, every archived input digest, and the weighted physical Gamma. The values are

| Case | FD coarse Gamma3 |
|---|---:|
| T2 generic | 1.3995298557761417e-4 |
| T1 cancellation | 3.68145821929045e-6 |

Maximum recorded output Wronskian diagnostics are 1.50e-10 and6.29e-11 respectively. They check a homogeneous consistency relation, not the full source/tail quadrature error.

The supplied TD coarse values, about8.37259e-5 and−3.39015e-5, do not agree with these FD coarse values; T1 has opposite sign. Later cross-level proximity, including the author's reported T2 TD medium value, cannot establish acceptance without the respective finest-level and independent-control/error evidence. No physical failure should be hidden by changing a normalization that is already fixed algebraically.

The two coarse archives are internally consistent with their recorded source bytes, subject to the launch-environment limitation above. Their numerical reconstruction is not a retroactive proof that ambient vendor selection was pinned. Running medium/fine jobs were not restarted, and their partial outputs are not treated as completed reference evidence here. The reported pre-native T2 medium/fine launch failures must remain distinguishable from successful physical evaluations.

## Soft/tail and preregistration boundaries

All current Hermite nodes avoid exact soft divisors. That does not control the omitted near-soft sectors, opposite-sign regions or the full non-Gaussian spectral tails of compact inputs. Hermite refinements can supply empirical convergence observations; they cannot by themselves bound those remainders or justify any needed soft/retarded limiting prescription. A constant-kernel check cannot establish the physical kernel's growth, conditioning or cancellation behavior in unsampled regions.

The real solver's finite radial endpoint/oscillatory-tail extrapolation, source horizon cutoff, ODE/quadrature tolerance, input Fourier accuracy, arithmetic, physical normalization and cancellation all need their separate error ledger. Recorded per-node W errors do not replace this ledger. The actual input-transform implementation here uses order1024; the original registered 256/512/1024 transform study remains a separate obligation where applicable.

The older `configs/validation.yaml` stationary reference specifies pair orders24/32/48, bounded-band widths and other controls. The new Hermite5/9/13/17 candidate is an additional method with a new frozen mesh; it does not silently execute, replace or award those older controls. The original physical input,2%/combined-error and near-zero absolute criteria remain binding. Any change to a required acceptance criterion must follow the existing PI process; no such relaxation is inferred from this component review.

## Fresh verification and evidence

`PYTHONPATH=/liuyutian/BH_TI/tools/python-phase4:src python3 -m unittest discover -s tests -p 'test_p4_packet_f*.py'` passed6/6 tests in .608s. These cover both 2D constant-kernel packet checks, the child measure/mixed factor, frozen labels/orders, partial-output refusal and source/grid preregistration admission.

The independent `review_checks.py` verifies the exact Jacobian/exponent identities, all eight preregistered grids, both packets'1D convolution measures, and both complete coarse source/archive/node/contraction datasets. Results are `checks.json` and `review_checks.log`; reviewed file hashes are in `reviewed_inputs.json`. The isolated Julia override include probe used `--startup-file=no --project=external/BlackHoleNonlinearities.jl` with the specified depot and wrote only reviewer-owned evidence. The archive race demonstration similarly uses only a reviewer-owned file and thread schedule.

No expensive physical FD response was rerun, no completed or live author data were changed, and no held-out nonlinear residue or Phase5 work was evaluated.

## Narrow allowed conclusion

The input mesh, Fourier measures, complete cyclic assembly and physical factors are consistent. The two coarse FD quadratures are reproducible from their stored nodes and remain candidate numerical outputs. The launcher needs enforced vendor selection and atomic archive publication before its provenance/reliability claim is complete.

Physical child Fourier references, the remaining quadrature/radial/source/precision controls, explicit unsampled soft/tail bounds or honest unresolved status, and independent finest-level TD/FD comparisons with propagated errors remain outstanding. This component does not establish P4.5 or overall Phase4 production readiness.
