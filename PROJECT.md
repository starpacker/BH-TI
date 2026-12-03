# Breaking Black Hole Absorption Degeneracies through Nonlinear Gravitational Scattering

**Stage-gated research protocol | Target: Physical Review Letters | Version 1.1 | 2026-12-04**

## 0. Authority and execution contract

This file is the research specification, not a claim that the proposed results already exist. The human principal investigator (PI) controls scientific scope and phase authorization. The agent is responsible for derivation, implementation, evidence preservation and critical review.

**On first receiving this file, execute Phase 1 only.** Read the entire specification for context, but do not execute later phases, build their production solvers, or silently expand scope. At the end of each phase, publish the required GitHub review checkpoint, deliver its report and stop (see Section 0.3). Only an explicit PI instruction such as `APPROVE PHASE 1; EXECUTE PHASE 2` authorizes the next phase. A failed gate requires repair within the authorized phase or a written change request; it does not authorize progression. No self-approval, retrospective threshold relaxation, or substitution of an easier scientific objective is allowed.

### 0.1 Evidence and status rules

- Every numbered gate is mandatory unless the PI explicitly approves a versioned amendment. `PASS` means all specified evidence exists and meets the criterion. `FAIL` means contradictory evidence or missed threshold. `BLOCKED` means required evidence cannot yet be obtained. `NOT_RUN` means unattempted. A conjecture is not a pass. A conditional derivation may pass a gate only if that gate explicitly permits a conditional result and its conditions are stated.
- Distinguish `KNOWN` (literature result), `DERIVED` (complete derivation in this project), `NUMERICALLY_SUPPORTED`, `CONJECTURE`, and `REFUTED`. Never call numerical evidence a mathematical proof.
- A legitimate negative result is scientific progress, but does not automatically meet the positive publication gates. Do not replace a failed theorem with a generic no-go statement, a symmetry zero, or a toy calculation.
- Every claim in reports must point to a proof section, source equation, raw data file, or reproducible command. Passing unit tests is not a physical benchmark. Literature values are not new simulations. An output computed by imposing a claimed identity cannot independently validate that identity.
- Keep raw complex amplitudes, conventions, parameters, convergence runs, failed runs, logs and code revision IDs. No cherry-picking: retain the entire preregistered sweep, including zeros and cancellations. Report absolute errors near zeros. Never invent data, citations, code availability or completed work.
- Work locally in the new workspace; do not delete unrelated files, publish outside the GitHub checkpoint protocol in Section 0.3, submit a manuscript, or incur paid compute without PI authorization. Use small CPU jobs first; request permission before substantial downloads, full numerical relativity, or a budget expansion. Record CPU/GPU hours, RAM, wall time and dependencies.

### 0.2 Repository and reporting contract

```text
PROJECT.md                  # immutable baseline; amendments separately approved
STATUS.md                   # current phase, gate states, blockers
DECISIONS.md                # assumptions, scope changes, PI authorizations
literature/                 # source ledger, novelty audit, equation provenance
theory/                     # proofs and convention ledger
src/                        # versioned scientific implementation
tests/                      # unit, integration, physical regression tests
configs/                    # preregistered runs, tolerances, seeds
data/raw/                   # machine-readable original outputs
data/processed/             # derived results, traceable to raw outputs
results/                    # tables, figures, error budgets
reports/phase_01/ ...       # phase reports and gate evidence
paper/                      # manuscript, supplement, bibliography
review/                     # independent critiques and responses
REPRODUCE.md                # clean-environment commands
```

Each phase report must contain: (1) executive verdict; (2) exact authorized scope; (3) completed derivations/results; (4) gate table `ID | status | evidence path | measured value / proof | criterion`; (5) all failed attempts and uncertainties; (6) strongest counterargument; (7) resource usage and commit/hash; (8) requested PI decision. Provide a short Chinese executive summary and a detailed English technical report. Save as `reports/phase_NN/REPORT.md` and machine-readable `gates.json`. End with `STOPPED — awaiting PI authorization`. Do not label a phase complete when any mandatory gate is not PASS.

### 0.3 Mandatory GitHub checkpoints and external review (all seven phases)

The canonical research repository is **https://github.com/starpacker/BH-TI** (`https://github.com/starpacker/BH-TI.git`). The PI requires every phase's code and necessary evidence to be uploaded here before the phase handoff. This is an additional mandatory administrative acceptance gate for each phase, not a replacement for any scientific gate. The repository was verified as public with default branch `main` when this amendment was prepared; recheck access and visibility before uploading. The PI authorizes phase checkpoints to this repository, not publication elsewhere or journal submission. Flag sensitive material or third-party redistribution restrictions before upload; do not upload credentials, tokens, private material, or unlicensed third-party files.

**At the beginning of each authorized phase:**

- Inspect the workspace, repository remote, current branch, remote history and working-tree status. Confirm the remote points to `starpacker/BH-TI`; do not silently replace an unrelated remote or overwrite existing work. If the repository is empty, initialize it with the approved `PROJECT.md` and baseline status files. Otherwise preserve history and start from the exact PI-approved previous checkpoint (or PI-approved baseline for Phase 1).
- Use a dedicated phase branch, e.g. `research/phase-01`, `research/phase-02`, through `research/phase-07`. Revisions use the same branch with new commits or an explicitly named revision branch. Never force-push, rewrite approved history, move published checkpoint tags, or merge into the default branch without explicit PI approval. Record the starting commit and protocol version in `STATUS.md`.
- If GitHub authentication, access, or repository initialization is blocked, report the exact blocker; do not invent a remote commit or ask the PI to disclose credentials in chat.

**At every phase handoff, including FAIL or BLOCKED outcomes:**

1. Save the entire authorized phase's scientific evidence: derivations, literature and equation provenance, source code and tests (if applicable), configurations, raw and processed results, failed runs and counterexamples, convergence/error analyses, figures, logs, dependencies and reproducible commands. Include `PROJECT.md`, `STATUS.md`, `DECISIONS.md`, `REPRODUCE.md`, and `reports/phase_NN/REPORT.md` plus `gates.json`. For analytical phases, do not fabricate code or data merely to fill directories; mark nonapplicable categories explicitly.
2. Create `reports/phase_NN/ARTIFACTS.md` listing each scientific gate and its exact evidence paths, plus any external data/code dependencies, licenses, access requirements, sizes and SHA-256 checksums for externally stored artifacts. Use Git LFS or a PI-approved durable artifact store for oversized files; verify that reviewers can actually obtain them. A pointer, local absolute path, screenshot, or summary alone is not a substitute for required raw evidence. If essential evidence is inaccessible, the checkpoint is BLOCKED.
3. Review staged changes and commit all required evidence, using a descriptive message such as `Phase 01: first-principles derivations and gate evidence`. Do not commit secrets or unrelated files. Push the phase branch to the canonical remote. Publish a unique checkpoint tag such as `phase-01-review-v1` (increment revision number on resubmission); never reuse or move a tag. A draft pull request targeting the default branch is optional and must not be merged by the agent without PI approval.
4. Verify remote persistence independently of the push exit code: compare `git rev-parse HEAD` with `git ls-remote origin refs/heads/research/phase-01` (substitute the actual branch and phase), and resolve the remote checkpoint tag to the same commit (dereference annotated tags). Verify the required report, gate ledger, manifest and representative proof/code/data files at the pinned remote commit. Check that no required evidence remains untracked or only local; record verification commands and outcomes in the handoff message. If feasible, replay the documented commands from a clean checkout of that commit. Never describe an unverified push as successful.
5. In the final Chinese executive summary and technical handoff, provide the repository URL, branch, full commit SHA, checkpoint tag, immutable commit URL (`https://github.com/starpacker/BH-TI/commit/<SHA>`), pinned report URL (`https://github.com/starpacker/BH-TI/blob/<SHA>/reports/phase_NN/REPORT.md`), pinned gate ledger and artifact manifest URLs, and any PR URL if created. Use the actual SHA and phase number, not placeholders. Include scientific gate verdicts, remote verification result, replay outcome, unresolved issues and requested PI decision. The final commit SHA is reported after committing; do not attempt to embed a commit's own SHA inside itself. Reports may record the underlying computational revision or parent SHA separately.

**Additional acceptance gate `P<N>.GH` (N = 1 through 7):** PASS only when all applicable required evidence is remotely accessible at the verified immutable checkpoint, the branch and tag resolve to the intended commit at handoff, and the PI receives all pinned links and a reproducibility/evidence manifest. Local commits, an unverified push, mutable branch-only links, or missing essential artifacts are insufficient. This gate is separate from scientific success: publishing a failed experiment does not make its scientific gate PASS. If publication fails, mark the GitHub gate BLOCKED in the handoff and stop; if a remote checkpoint is available for a scientifically failed phase, publish it and report the scientific failure honestly.

**Review and progression:** After publication and reporting, stop with `STOPPED — awaiting PI authorization`. The PI may send the pinned commit and report to an external reviewer (including ChatGPT). Only the PI may approve the phase and authorize the next one; a successful push, tag, PR, CI check or agent self-review does not constitute approval. Record the PI's decision and exact approved SHA in `DECISIONS.md` when resuming. A revision after review requires a new verified checkpoint and new pinned links. The next phase must inherit the approved scientific evidence without silently changing it. No phase can be declared complete while its GitHub gate or any scientific gate is not PASS.

## 1. Scientific mission and publication contract

Determine which gravitational information becomes accessible beyond linear black hole absorption, and which remains inaccessible under complete cubic absorption measurements. The physical anchor is the Chandrasekhar relation between axial and polar Schwarzschild perturbations, not generic nonlinear optics or tensor dimension counting.

Three indispensable research pillars:

1. **GR-specific degeneracy breaking:** demonstrate equal quadratic absorption and different cubic absorption for flux-matched polar/axial finite-energy inputs, using the full Einstein quadratic source and all cyclic contributions.
2. **Continuous-frequency identifiability:** establish a nontrivial Schwarzschild-specific reconstruction result with controlled error, or a genuinely Schwarzschild-specific obstruction to reconstruction, under a precisely defined nontrivial candidate class. A generic projection kernel or a numerical heatmap alone is insufficient.
3. **Information loss:** prove an exact, basis-independent continuous response-level blindness mechanism; establish the limits of its physical interpretation; demonstrate distinct pure-GR input histories with equal low-order absorption and different physical nonlinear outgoing responses, beyond trivial spacetime symmetries.

The strongest claim is not that two different Einstein laws exist. Fixed GR and fixed scattering data determine a unique response if the scattering problem is well posed. Operator identifiability is conditional on a specified class of unknown responses. Input identifiability concerns different histories in the same GR. Never conflate the two.

The paper concerns classical scattering information, not quantum unitarity or the information paradox. Through cubic order entropy is proportional to total absorbed energy. Do not market it as an independent entropy observable. A PRL-ready manuscript is the target; editorial acceptance cannot be guaranteed. If only the parity witness and standard projection algebra succeed, recommend a narrower paper, not a PRL success declaration.

## 2. Physical specification and notation (baseline to audit in Phase 1)

Use G=c=hbar=k_B=1; M=1 numerically. Four-dimensional asymptotically flat vacuum GR, initially stationary Schwarzschild in its rest frame, small smooth finite-energy gravitational-wave packets, no free radiation emerging from the past horizon, final single stationary Kerr remnant in its rest frame. Restrict to perturbative solutions with sufficient decay, regular horizon and controlled asymptotic charges. Do not assert a global nonlinear scattering existence theorem without evidence.

Specify incoming physical Bondi news on past null infinity in a fixed asymptotic frame, `N_in=epsilon J` exactly, with no independent higher-order incoming radiative data. Specify charge/constraint data, matching at spatial infinity, possible memory, and residual BMS freedom. No arbitrary independent homogeneous second-order radiation. Define the outgoing Bondi frame and how it is matched across runs; use one convention throughout. Use real tensor fields or enforce exact harmonic reality conditions. Define Fourier signs, spherical/tensor harmonic normalization, time origins, polar E/axial B labels (p=+1/-1), and negative-frequency conventions. Work in a real linear space of smooth decaying news with sufficient derivatives; finite L2 norm alone does not guarantee derivative-based constructions are defined.

No-factorial expansion:

$$N_{out}[\epsilon J]=\epsilon RJ+\epsilon^2 B(J,J)+O(\epsilon^3),$$

where R is linear reflection, B is symmetric bilinear second-order physical news response (not a gauge-dependent master variable). Set

$$\langle X,Y\rangle_{rad}=\frac{1}{32\pi}\int X_{AB}Y^{AB}\,du\,d\Omega.$$

Use the equivalent conjugate pairing only with explicit real-field reconstruction and normalization. Define $\mathcal A=E_{in}-E_{out}$ in the initial rest frame and $\mathcal S=(A_f-A_i)/4$. With no O(epsilon) charge changes, verify

$$\mathcal A_2=\|J\|^2-\|RJ\|^2,\quad \mathcal A_3=-2\langle RJ,B(J,J)\rangle_{rad},$$
$$\mathscr S_2=8\pi M\mathcal A_2,\quad \mathscr S_3=8\pi M\mathcal A_3.$$

The quartic endpoint relation to verify is

$$\mathscr S_4=8\pi M\mathcal A_4+4\pi\mathcal A_2^2-\pi|\mathbf j_2|^2/M^2-4\pi|\mathbf P_2|^2,$$

where j_2 is intrinsic remnant spin and P_2 is remnant momentum in the initial rest frame. Distinguish spin from angular momentum about an arbitrary origin. Do not calculate A_4 from second-order news alone; third-order news contributes. Four is the first possible order of departures from the universal linear proportionality, not an assertion of independent entropy information given all final charges.

Define mixed derivative $\Gamma_3=D^3\mathcal A[0]$. Then

$$\Gamma_3[X,Y,Z]=-4(\langle RX,B(Y,Z)\rangle+\langle RY,B(X,Z)\rangle+\langle RZ,B(X,Y)\rangle).$$

The eight-sign polarization estimator is

$$\widehat\Gamma_3=(8\epsilon^3)^{-1}\sum_{s_i=\pm1}s_1s_2s_3\mathcal A[\epsilon\sum_i s_iJ_i].$$

It equals Gamma_3 + O(epsilon^2) for sufficient smoothness and full finite-amplitude response. Applying it to a truncated polynomial checks algebra only; it does NOT validate the physical amplitude expansion.

## 3. Phase 1 — First-principles foundations and originality audit

**Authorized initial phase. No production simulations.** Objective: deliver an independently inspectable derivation and a precise novelty/falsifiability contract before expensive work.

### Tasks

1. **Literature audit.** Start with the sources at the end of this document. Retrieve primary text, latest version and relevant equations; search backward/forward citations and arXiv/APS/INSPIRE or equivalent. Search nonlinear absorption, cubic energy flux, second-order scattering, nonlinear Chandrasekhar transformations, axial/polar duality, gravitational memory, nonlinear tidal response, phaseless inverse scattering, nonlinear Volterra identifiability, energy-preserving nonlinear response. Record search terms/date, sources, exact equation/section pointers, overlaps and differences. Pay particular attention to the 2026 scattering paper's corrected metric reconstruction and time-domain validation. Verify code/data availability; never assume it. Assess whether the proposed parity defect is already explicit or an immediate consequence of published full cyclic coefficients. Record the closest competing claim for each pillar. No claim of exhaustive proof of novelty from search alone.
2. **Scattering protocol.** Define admissible data space, physical frames, units, expansion coefficients, boundary conditions, remnant charges, and perturbative regularity assumptions. Address memory/soft modes, matching at spatial infinity and whether incoming news uniquely fixes necessary nonradiative data. Explicitly state what is fixed rather than solved.
3. **Global derivation.** Derive the Bondi balance and Kerr endpoint relations in Section 2 from stated assumptions, including recoil, spin, normalization, and factors of 2. Derive polarization formula and give a complete signed-frequency/tensor harmonic formula for the cyclic kernel, with all conjugations and Wigner signs. Define the kernel so that integrating it reproduces Gamma_3 for arbitrary real smooth input. Verify against a direct time-domain algebraic expansion (not a GR numerical claim).
4. **Horizon derivation.** Start from $\partial_v\theta=\kappa\theta-\theta^2/2-\sigma_{AB}\sigma^{AB}$ and $\partial_v dA=\theta dA$. Establish theta=O(epsilon^2) using the final boundary condition. For variable nonaffinity derive the exact integrated relation $\int\kappa\theta dA dv=\int(\sigma^2-\theta^2/2)dA dv$ when endpoint terms vanish. Either justify a smooth constant-kappa_0 parameterization with correct boundary behavior, or keep all kappa_1, area, inverse metric and generator identification terms explicitly. Prove equality of the complete integrated cubic expression with the global endpoint result under the stated hypotheses. Do not equate individual gauge-dependent terms. No numerical horizon reconstruction required. Explicitly distinguish formal perturbation assumptions from rigorous nonlinear existence.
5. **Chandrasekhar baseline.** Derive the axial/polar transmission probability equality using the Darboux relation and physical flux normalization, including asymptotic W values and exceptional frequencies. Define the flux-preserving pairing D (fix relative phases explicitly; distinguish it from a unique nonlinear duality map). Define defect $\mathfrak D_3[J]=\mathcal A_3[J]-\mathcal A_3[DJ]$. Prove all-odd-order vanishing for parity-odd inputs (even-l axial sector), not arbitrary axial data. Derive general selection rule $(-1)^{\ell_1+\ell_2+\ell_3}p_1p_2p_3=1$ plus triangle, m, exchange and reality constraints.
6. **Initial information framework.** Derive Q=I-R†R and the cubic symmetrized contraction. State operator equivalence with fixed R and input equivalence as separate definitions. Prove the abstract finite-dimensional rank formula if useful, in supplement only. Specify response class for the proposed derivative blindness construction; list physical constraints still unproven. Draft candidate theorem statements with assumptions, quantifiers and disproof conditions. No assertion that GR realizes alternative response maps.

### Deliverables

`literature/novelty_audit.md`, `literature/sources.csv`, `literature/equation_crosswalk.md`, `theory/CONVENTIONS.md`, `theory/SCATTERING_PROTOCOL.md`, `theory/BONDI_DERIVATION.tex`, `theory/HORIZON_DERIVATION.tex`, `theory/CYCLIC_KERNEL.tex`, `theory/DUALITY.tex`, `theory/CLAIM_LEDGER.md`, `reports/phase_01/REPORT.md`.

### Mandatory gates

| ID | PASS criterion |
|---|---|
| P1.1 | Primary-source audit with equation-level comparisons for all three pillars; no unresolved known direct duplication of the proposed combined contribution; limitations and searches logged. |
| P1.2 | Fully specified physical data/charge/frame conventions; all remaining regularity hypotheses explicitly stated. No undefined gauge-dependent observable or uncontrolled free incoming mode. |
| P1.3 | Complete derivation of A2, A3, S2, S3, S4 with factors, recoil and intrinsic spin; independent symbolic or hand-checked algebra. |
| P1.4 | Horizon/global cubic equality derived conditionally on explicit justified perturbative hypotheses; no dropped O(epsilon^3) boundary or geometric term. If constant nonaffinity is not justified, use variable nonaffinity. |
| P1.5 | Full signed-frequency cyclic kernel with all three feedback terms and selection rules; direct polarization consistency check. |
| P1.6 | Physical flux-normalized linear duality proven; restricted all-odd-order zero theorem proven; polar nonzero explicitly labeled open. |
| P1.7 | Claim ledger identifies what would falsify every pillar; exact distinction between GR histories, response-level alternatives and alternative theories. |

**Stop after Phase 1.** Do not claim numerical feasibility or original GR nonzero cubic response at this point. Ask PI to authorize Phase 2 only if all P1 gates pass.

## 4. Phase 2 — Minimal falsification and feasibility probe

Objective: determine whether the full GR cubic signal survives cyclic cancellation, and whether a credible black-hole-specific inverse problem exists. Use published coefficients if all conventions and channels are available; otherwise implement only the minimal targeted solver necessary. No broad parameter sweep yet.

### Tasks

- Preregister at least three nonzero positive frequency pairs (e.g. Mω1, Mω2 = 0.15,0.25; 0.25,0.35; 0.35,0.45), with sum-frequency output. Check near-zero difference frequencies separately; avoid exact zero initially. Use (2,2)+(2,2)↔(4,4), EEE first. The two feedback terms must use the correct conjugate modes and difference-frequency inputs, not additional copies of the sum-frequency term.
- Obtain complex R and all complex B coefficients for every cyclic pairing in one physical news normalization. If using literature data, label them literature-derived and verify phase conventions; do not pretend a plot of absolute amplitudes is enough. Resolve source regularization and metric-to-news terms before interpreting a sign or phase.
- Compute full K, three separate terms, cancellation ratio |K|/sum|C|, uncertainty and phase. Evaluate parity-forbidden BBB as a control; a zero enforced analytically is not an independent numerical check. Independently evaluate the cubic mixed term by direct contraction on a smooth finite wave packet or narrow-band controlled convolution.
- Investigate low-frequency, unequal-frequency, barrier and pole structure for full products R*B, not transmission probability alone. Specify at least one concrete candidate asymptotic theorem, required coefficients and possible counterexamples. Preliminary numerical dominance is not the theorem.
- Check the derivative dark-response proof on smooth decaying physical tensor modes and a nonzero explicit triad. Check regularity, units, reality, symmetry, memory integral, and whether causality relative to the chosen scattering times is meaningful. Classify it as a response-level construction, not a GR solution.

### Gates

| ID | PASS criterion |
|---|---|
| P2.1 | All three cyclic terms available for >=3 preregistered EEE triads, with reproducible complex values and an error budget; no missing feedback terms or untracked normalizations. |
| P2.2 | At least one full K is nonzero by >10 times combined estimated absolute numerical/data uncertainty, corroborated by a finite-packet contraction with uncertainty control. If uncertainty cannot be assessed, BLOCKED. |
| P2.3 | At least one concrete Schwarzschild-specific continuous-frequency theorem candidate has a derivation route, explicit model class, and falsifier; preliminary evidence supports pursuing it. A generic rank claim cannot pass. |
| P2.4 | Nonzero derivative blindness example verified analytically on stated domain; limitations on physical realization and causal scattering stated. |
| P2.5 | Minimal solver/data provenance and costs documented; realistic route to full benchmarks identified. |

Deliver `configs/p2_preregister.yaml`, `data/raw/p2/`, `results/p2_triads.csv`, `theory/FEASIBILITY.md`, report. If full K cancels in tested cases, do not claim universal cancellation; report, investigate within budget, and request scope decision. Stop and wait.

## 5. Phase 3 — Continuous-frequency identifiability and blindness theorems

This is the decisive theoretical phase. Numerical plots cannot substitute for a proof. Work with continuum frequency kernels and physical observables, not arbitrary vector-space dimensions.

### 5.1 Define the inverse problem precisely

Specify whether R (including phase) is known from GR, known only in modulus, or independently measured. Primary route assumes known complex R and states this prior. Absorption alone generally gives |R|, not its phase; reconstruction of B rather than R*B requires this prior and control of small |R|. Specify admissible kernel regularity, covariance, signed-frequency reality, exchange, scattering causality, analyticity if used, and any asymptotic assumptions. A class consisting of the unique GR response is not a nontrivial inverse problem. A class of phenomenological kernels is not a class of consistent alternative gravity theories.

Use the complete cyclic expression from P1. For a target channel C3, define eta=(|C1|+|C2|)/|C3| when C3≠0. If eta<1 then relative complex error is bounded by eta and phase error by arcsin eta. These elementary inequalities are supporting tools only.

### 5.2 Required black-hole-specific theorem (choose one route, PI must approve material change)

**Route R: controlled channel reconstruction.** Derive from RW/Zerilli and full second-order Einstein sources an explicit low-frequency or other controlled limit with leading nonzero target coefficient and bounded contamination. Give parameter domain, scaling and error constant or a rigorously controlled asymptotic remainder. Derive how dividing by R affects conditioning. A useful target is eta→0 in a physically accessible limit, or an exact residue separation with a stated analytic class. Merely finding eta<0.1 numerically is not a theorem. Include all cyclic terms, memory/soft-frequency effects and regularization terms. Show the reconstruction bound applies to finite packets with controlled bandwidth error.

**Route O: specific obstruction.** Prove an exact non-identifiability result surviving a specified nontrivial physically constrained continuum class including Schwarzschild frequency/asymptotic/analytic information, with explicit two distinct admissible responses or an equivalent constructive obstruction. Show why the obstruction is tied to the actual black-hole scattering structure, rather than the generic fact that one complex sum cannot determine three complex numbers. Identify precisely which constraints are preserved and which are not. Do not count the derivative construction alone as this route. Do not claim physically distinct GR solutions for the same initial data.

For either route, investigate QNM poles carefully: distinguish poles in input frequencies, output frequency, reflected conjugate factors and driven sum-frequency features. Prove analytic continuation and domain before using residues or dispersion relations. Do not assume a QQNM sum is an independent pole. A proof may instead avoid complex continuation entirely.

### 5.3 Continuous blindness theorem

Let X=RJ and C be a real invariant symmetric trilinear form on angular tensor modes, Q defined by (X,Q(Y,Z))_Ω=C(X,Y,Z). Use smooth decaying inputs in a domain where products and derivatives are integrable. Consider

$$\delta B(J,J)=\lambda M\partial_u Q(X,X).$$

Prove $(X,\partial_uQ(X,X))_Ω=(2/3)\partial_u C(X,X,X)$, so its integrated contraction is zero. Prove the polarized version for all admissible triples. In frequency space explicitly exhibit cancellation proportional to ω1+ω2+ω3. Construct nonzero C using an invariant 2,2,4 angular coupling in a real tensor basis. Show delta B is not identically zero and has no added integrated news memory for decaying X. State whether the map changes physical waveform in fixed Bondi frame; exclude pure allowed BMS transformations for the example if claiming waveform observability. Check causal support relative to R; do not automatically equate retarded-time locality with bulk causality. Check compatibility with leading low-frequency constraints; do not assert preservation of all GR soft identities or exact nonlinear energy positivity. This theorem is only through cubic order.

As a stronger optional result, classify a larger family of total-derivative or skew-adjoint deformations. Use quotient spaces/kernel membership, not arbitrary pseudoinverse projections or percentage information loss.

### Gates

| ID | PASS criterion |
|---|---|
| P3.1 | Inverse problem has explicit nontrivial domain, priors, observables, equivalence, and distinguishable operator/input questions. |
| P3.2 | Complete proof of Route R or Route O, with actual Schwarzschild equations/analytic structure essential to the result; proof is not generic projection algebra. Every unproven lemma blocks this gate. |
| P3.3 | Exact continuum blindness proof, nonzero example, all claimed invariances and domain/boundary assumptions checked; physical limitations explicit. |
| P3.4 | Counterexample search addresses cancellation, zeros of R, soft limits, shared poles, and candidate-class restriction; failed conjectures recorded. |
| P3.5 | A quantitative prediction or exact discriminant derived BEFORE full numerical runs, frozen in a versioned file for Phase 5. |

Deliver `theory/IDENTIFIABILITY.tex`, `theory/BLINDNESS.tex`, `theory/COUNTEREXAMPLES.md`, `configs/frozen_predictions.yaml`, report. If P3.2 fails, do not proceed to PRL-scale computation; request PI decision. Stop and wait.

## 6. Phase 4 — Production GR solver and independent validation

Objective: obtain a reliable complex second-order scattering response, not merely a program capable of plotting curves. Prefer a verified existing implementation if available under suitable licensing. Otherwise implement the minimum RW/Zerilli system needed for the frozen theorem and experiments. The numerical primary observable is the Bondi news at future null infinity; full numerical horizon reconstruction is explicitly out of scope.

### Tasks

1. Implement first-order RW/Zerilli equations with the exact potentials and asymptotic incoming/outgoing boundary conditions. Record tortoise coordinate and phase conventions. Extract complex reflection and transmission in unit physical news flux. Validate flux conservation and Chandrasekhar pairing at all selected frequencies, with separate absolute tolerances for small transmission.
2. Implement second-order Einstein sources for all required parity and angular combinations, including both sum and difference frequencies. Document source provenance equation by equation. Include quadratic metric reconstruction, regularization and the correction to physical Bondi news; a second-order master variable is not automatically news. Use a consistent gauge, no independent incoming second-order news, and regular future horizon boundary conditions. Handle low-frequency/memory behavior and demonstrate why excluded exact-zero frequencies do not contaminate the packet results.
3. Implement complex scattering amplitudes with independently testable channel labels, permutations, reality and normalization. Verify all three cyclic contributions with nonzero signed frequencies. Save per-channel values before summation.
4. Implement a selected time-domain wave-packet validation path using the same physical Einstein sources but an independently evolved radial/time discretization and independently evaluated energy contraction. A Fourier transform of the production frequency solution is useful for packet synthesis, but does not count as independent time evolution. Alternatively use an independently validated full-GR code if PI approves the cost; do not silently substitute the same solver twice.
5. Establish error control: radial discretization, boundary location/asymptotic expansion order, frequency quadrature, truncation, precision, time window, and cancellation amplification. Use at least three systematically refined resolutions and a separate boundary/tail study. Propagate absolute complex amplitude uncertainties to K using a conservative sum of error bounds; distinguish rigorous bounds from empirical convergence estimates. Report uncertainties in the underlying amplitudes as well as the small residual.
6. Reproduce published linear and second-order benchmarks, including at least one complex amplitude or phase-sensitive waveform comparison in a matched convention. If published data expose only magnitudes, reproduce those and add a genuinely independent phase-sensitive comparison. Do not compare different normalizations using an arbitrary fitted factor. Retain literature digitization uncertainties and original sources.

### Numerical acceptance definitions (freeze before production runs)

For a complex reference value z and estimate z_h, define the normalized absolute discrepancy as |z_h-z|/s, where s is a preregistered physically relevant nonzero amplitude scale. For nonzero resolved values, report relative discrepancy as well. For a cancellation-sensitive result K, use the raw combined absolute uncertainty u_K from all constituent terms and packet/boundary errors, not a relative tolerance based on K alone. Use the same scales across comparable runs. Choose scales using benchmarks or independently specified unit-flux normalization, never from the magnitude of an unexpected forbidden signal. Record the chosen numerical method, precision, grid hierarchy and thresholds in `configs/validation.yaml` before executing production experiments.

| ID | PASS criterion |
|---|---|
| P4.1 | Exact equations and physical news map have source provenance and independent convention review. No toy sources, missing cyclic terms or arbitrary fit factors. |
| P4.2 | Across >=12 preregistered frequencies spanning the production band for l=2,4 and both parities: unit-flux balance absolute residual <=1e-6; E/B transmission probability relative mismatch <=1e-4 wherever probability >=1e-6, absolute mismatch <=1e-10 otherwise. |
| P4.3 | >=3 published second-order benchmark cases in at least two allowed parity combinations reproduced within 1% in resolved magnitude or within documented reference uncertainty if larger (latter must be flagged and approved before gate PASS); complex phase-sensitive independent comparison required, <=0.02 rad for resolved amplitudes or equivalent normalized waveform error <=2%. |
| P4.4 | At least three resolution levels plus boundary/tail refinement show stable convergence; finest two levels change each resolved key coefficient by <=1%, and combined error estimate reported. No apparent convergence created by using identical cached inputs. |
| P4.5 | At least two finite-packet cases (one generic allowed, one cancellation-sensitive or symmetry control) validated with independent time evolution or approved independent full-GR implementation; resolved cubic response agrees within 2% and combined estimated errors; near-zero case uses frozen absolute scale. |
| P4.6 | All cyclic terms, complex reality, angular selection, exchange and incoming boundary conditions have explicit tests; forbidden physical output coefficient is zero analytically or has normalized numerical leakage <=1e-3, with the distinction recorded. |
| P4.7 | A clean reproduction command generates benchmark tables from raw inputs and logs software versions, run IDs, resource use and code hashes. |

Deliver `src/`, `tests/`, `configs/validation.yaml`, `literature/solver_provenance.md`, `results/benchmarks/`, `reports/phase_04/REPORT.md`, and `REPRODUCE.md`. If a benchmark is unavailable, mark BLOCKED, seek an independent reference, and obtain PI approval for any changed criterion. Stop and wait.

## 7. Phase 5 — Decisive pure-GR experiments

Objective: test the frozen theory with evidence that can withstand an adversarial GR and inverse-problem referee. All physical numerical witnesses must come from unmodified Einstein equations. Synthetic dark-response transformations are labeled separately and cannot satisfy any pure-GR gate.

### 7.1 Preregistration

Before production calculations, commit `configs/p5_preregister.yaml`: pulse shapes, angular content, frequency grids, phase grids, exact input normalization, two or more bandwidths, solver precision, exclusions, error scales, primary metrics, symmetry quotient test, frozen theorem predictions and held-out frequencies. Suggested initial band Mω in [0.05,1] for input, ensure solver covers all resulting signed output frequencies. Use at least 3x3 valid positive-frequency pairs for the primary triad and >=16 phase points for phase scans; add >=3 held-out pairs selected before the main sweep. Change frequency limits only on physical/numerical grounds with explicit justification and PI approval if it alters a gate. Save the entire sweep. Prefer smooth compact-support frequency envelopes away from singular boundaries when compatible with the physical data domain; demonstrate time decay and packet normalization.

### Experiment A — Breaking Chandrasekhar absorption degeneracy

- Construct flux-matched EEE and BBB protocols with l=2,m=±2 parents and l=4,m=±4 reference, imposing tensor reality. Choose disjoint frequency supports or orthogonal input components to avoid phase-dependent quadratic cross terms. For two distinct parent bands with identical angular labels, explicitly control overlap. Use matched physical incoming news, not equal master-variable amplitudes.
- Compute A2, A3 and all cyclic contributions for every pair, and scan a closure phase Phi. Verify full cubic coefficient against the independent mixed contraction. Include allowed BBE, EBB, BEB combinations and forbidden odd-axial combinations for this even-l triad. Distinguish exact parity zeros from numerical cancellations. If a phase fit is used, compare against the direct unfit coefficients; do not impose a nonzero sine wave.
- Show a pair of actual smooth finite packets with equal A2 and different A3; provide numerical equality within specified errors together with analytic equality via flux matching. Prove they cannot be related by a background isometry or residual frame redundancy. Their difference should not arise from different incoming energy or spectra.
- Report the actual duality defect, its units, phase dependence, frequency dependence, uncertainty and normalized scale. Use a second bandwidth and a held-out frequency pair to confirm that the witness is not an artifact of a single monochromatic point.

### Experiment B — Black-hole-specific frequency identifiability

- Apply the exact theorem obtained in Phase 3. For Route R, compute each cyclic term and compare K-based reconstruction with independently evaluated target channel; report eta, actual complex error, phase error and division-by-R conditioning. Test at >=5 parameter values approaching the predicted controlled limit (or at >=5 independently specified points in the exact reconstruction domain), with at least 3 held-out parameter values. Test the finite-bandwidth extension, not only idealized delta functions. If an asymptotic power law is predicted, demonstrate numerical convergence toward it within error; do not infer the theorem from a fitted slope.
- For Route O, construct the two admissible continuum responses or the explicit obstruction proved in Phase 3. Evaluate on held-out triads; show they preserve the stated Schwarzschild-specific constraints and are distinct where predicted. Numerical illustration cannot replace the analytic obstruction. Separately compute actual GR kernels in the relevant frequency domain to demonstrate why the obstruction is physically relevant; do not describe the alternative responses as new GR solutions.
- Report cancellation regions, near-zero target amplitudes and regions where inference is unstable. Do not discard failed reconstruction points. If the data refute the frozen theorem assumptions or prediction, return to the PI with a failed gate, not a rewritten theorem after seeing results.

### Experiment C — Exact continuous dark response (response-level, not a new theory)

- Use the invariant C and Q from Phase 3, applied to physical linear reflected news. For at least 6 deterministic diverse smooth packets (including multiple modes, phases, bandwidths and one held-out case), compute the nonzero change in second-order news and its contraction with linear news. Test both time-domain total derivative and signed-frequency cyclic cancellation.
- Independently evaluate the nonzero waveform change and null cubic contraction rather than constructing a zero by subtraction of the measured projection. Compare the finest two resolutions. Provide analytic proof as the universal result; finite examples only validate implementation.
- Label every output `RESPONSE_LEVEL_NOT_GR`. Do not treat any dark response as a solution to an unknown modified-gravity action. Check the fixed-frame waveform interpretation and residual gauge caveat from Phase 3.

### Experiment D — Persistent observational degeneracy inside pure GR

**D1: restricted controls.** Use only m=±2 parents, show the rotation by π/2 maps J to −J and hence all odd absorption coefficients vanish. Compute a resolved nonzero second-order (4,4) outgoing news mode. Add an independent l=4,m=±4 reference with phase control and measure the complete cubic response; do not attribute its full value exclusively to the (4,4) mode unless Phase 3 permits channel isolation. This demonstrates restricted blindness and recovery of an aggregate response, not structural operator non-identifiability.

**D2: non-symmetry input degeneracy.** Construct at least two independent closure phases using orthogonal bands/triads (e.g. two distinct parent/reference band families, accounting for cross-triad couplings). Verify independent phases remain after quotienting by global time shifts, O(3) and any residual allowed frame transformations. Use identical input spectra and total incoming energy for all phase choices. Compute F(Phi1,Phi2)=A3. Establish a regular point or alternative rigorous degeneracy argument. At a regular point the implicit function theorem produces a local equal-A3 curve; provide explicit admissible inputs along it. Use independent invariant signatures (e.g. rotationally invariant bispectra of input modes or multiple closure phases with proof of invariance) to exclude mere coordinate-related solutions. For finite-band packets, a time shift changes the whole spectral phase; do not assume monochromatic phase arguments suffice.

Choose two distinct histories from the curve, freeze them, and rerun at higher resolution. Show same A2 and same A3 within propagated error, and demonstrate a resolved difference in **physical second-order outgoing news**, not only the different linear input/output. Compare in matched frames and use a stated gauge-invariant or frame-fixed observable. Equality of perturbative coefficients does not imply equality of the full finite-amplitude entropy or all higher orders. Do not claim that these witnesses establish nonuniqueness of the fixed-GR response operator.

### Mandatory gates

| ID | PASS criterion |
|---|---|
| P5.1 | Experiment A has >=9 valid frequency pairs and full phase scans for primary E/B comparison, complete complex cyclic terms, matched A2 within analytic proof and numerical tolerance P4.2; all preregistered runs retained. |
| P5.2 | At least two distinct finite-packet GR witnesses, including a held-out frequency and a second bandwidth, show E/B A3 difference >10 u_diff; BBB exact symmetry zero; no unequal-input-power explanation or missing cyclic term. |
| P5.3 | Phase-sensitive nonzero cubic response resolved at >10 u_K; complete cubic contraction and phase/polarization extraction agree within combined uncertainty. The independent evolution check from P4.5 covers a primary witness. |
| P5.4 | Phase 3 Route R or O prediction survives its preregistered tests, including held-out points, quantitative error bounds or exact obstruction; no replacement with an empirical heatmap. |
| P5.5 | Experiment C exhibits nonzero waveform change >10 times its estimated error, and cubic change consistent with zero and <=1e-3 of the frozen nonzero cubic scale on every test; continuum proof supplied. |
| P5.6 | D1 demonstrates a resolved nonzero physical GR second-order mode (>10 times error) in the analytically zero odd-response protocol, and nonzero aggregate cubic response upon adding a reference. |
| P5.7 | D2 gives two frozen non-symmetry-related histories with analytically matched A2; numerical A3 difference <= combined uncertainty and <=1e-3 of the frozen nonzero cubic scale; existence of equal-A3 histories justified analytically by regularity/implicit-function or stronger argument, not numerical rounding. Second-order physical waveform difference >10 times combined waveform uncertainty. |
| P5.8 | Three-resolution and boundary/tail checks pass for all central results; full raw data and negative outcomes retained; claims and uncertainty model independently reviewed. |

Here u_diff and u_K denote conservative combined estimated absolute uncertainties, not statistical standard errors unless a valid statistical model exists. If uncertainty is unknown, the >10u criterion cannot be marked PASS. A perturbative solver evaluated at several epsilon values only confirms bookkeeping; do not present epsilon^3 scaling of an explicitly truncated polynomial as independent finite-amplitude GR validation. If independent nonlinear evolution is performed, preregister at least five amplitudes and show odd differences converge to the cubic prediction; otherwise explicitly label cubic-order extraction as a perturbative result.

Deliver `data/raw/p5/`, `data/processed/p5/`, `results/experiment_A/` through `experiment_D/`, `results/UNCERTAINTY.md`, `results/FROZEN_WITNESSES.md`, all scripts/configs, report. Stop and wait.

## 8. Phase 6 — Adversarial scientific audit

Objective: independently try to invalidate the paper's central scientific contribution before drafting publication claims. No new large experiments or scope changes without authorization.

### Tasks

- Refresh the literature audit through the current execution date. Compare exact proposed results to new and closest existing papers. Check whether full cyclic absorption defect is already known, whether the continuous theorem merely follows from prior nonlinear scattering results, and whether the blindness construction is standard in nonlinear system identification. Identify what remains genuinely novel after subtracting known ingredients.
- Perform three separate technical reviews (GR perturbation, inverse problems, PRL editor). Prefer independent agents or human reviewers with fresh context and access to frozen evidence; if unavailable, perform explicit adversarial self-review and label it as such, never fabricate independent reviews. Each review must independently test the evidence rather than paraphrase the proposal.
- Audit the derivations and reproduce key values from a clean checkout. Recalculate normalizations, signed-frequency indices, two difference-frequency feedbacks, constraints, gauge and BMS issues, boundary flux, error propagation, and the three core gate outcomes. Look for counterexamples, hidden assumptions, and numerical cancellation artifacts.
- Test whether the candidate response class is physically meaningful and whether the claimed black-hole-specific theorem genuinely uses GR scattering structure. Verify no response-level example is presented as a new gravity law. Check that exact kernel membership is not confused with norm-dependent decomposition or input degeneracy.
- Produce a claim/evidence matrix for every planned abstract and conclusion sentence. For each, list precise assumptions, proof/data, known antecedents, uncertainty and defensible novelty.

### Gates

| ID | PASS criterion |
|---|---|
| P6.1 | Updated primary-source novelty audit finds a defensible new contribution not reducible to existing full nonlinear scattering calculations plus a textbook identity; closest objections explicitly answered. This is evidence-based assessment, not a guarantee of priority. |
| P6.2 | No unresolved fatal or major GR, gauge, scattering-boundary, inverse-problem or numerical-validity objection. All critiques and revisions preserved. |
| P6.3 | Clean replay reproduces at least one primary parity/phase witness, one frequency theorem test and one D2 witness within their frozen tolerances, including raw complex coefficients. |
| P6.4 | All P1–P5 mandatory gates remain valid after review; any invalidated gate is reopened rather than hidden. |
| P6.5 | Explicit PRL significance assessment: identify the single strongest black-hole-specific physical theorem and its evidence, why a general absorption analogy is insufficient to derive it, and why it matters beyond the selected numerical triad. PI must approve this assessment before publication phase. |

Deliver `review/gr_referee.md`, `review/inverse_referee.md`, `review/prl_editor.md`, `review/response.md`, `review/claim_evidence_matrix.csv`, refreshed novelty audit and replay logs, report. Stop and wait.

## 9. Phase 7 — PRL manuscript and reproducibility package

Objective: deliver a submission-ready manuscript backed by all prior scientific gates. Do not submit automatically. Verify current APS PRL formatting/length and supplemental-material policies from official sources at execution time; do not rely on an obsolete four-page rule.

### Manuscript design

Provisional title: **Breaking Black Hole Absorption Degeneracies through Nonlinear Gravitational Scattering**. Change only if final results demand greater precision. Abstract and conclusion must use actual established results, not the prospective claims in this specification.

Main text: (i) physical problem and closest prior work; (ii) flux-normalized Chandrasekhar degeneracy and the complete cubic observable; (iii) actual GR degeneracy-breaking witness; (iv) the black-hole-specific continuous-frequency theorem with its physical consequence; (v) exact response-level information loss and the pure-GR witnesses, with limitations. Keep generic Gram algebra and rank counting in supplement. Explicitly distinguish stationary-state entropy from independent energy information, and mention quartic corrections as a boundary of the interpretation rather than a novelty claim.

Suggested figures, using only actual results:

1. Flux-matched E/B A2 and phase-resolved full cubic defect, uncertainty and parity control.
2. Continuous-frequency theorem: predicted versus measured reconstruction or obstruction, all cyclic terms, conditioning and held-out validation.
3. Exact response-level cancellation with distinct physical news, labeled as not a separate gravity theory.
4. Pure-GR equal-low-order absorption histories and distinct nonlinear waveforms, including restricted-control example if space permits.

Combine panels or move secondary figures to supplement to meet PRL format. Do not add decorative diagrams that replace evidence. Label units, normalization, uncertainties, inputs and run IDs. Include analytic assumptions, full source conventions, regularization, proof details, additional channels and failed limits in supplement. Include data/code availability statement and reproducibility instructions; check third-party code/data licenses. Do not invent authors, affiliations, funding or competing interests.

### Gates

| ID | PASS criterion |
|---|---|
| P7.1 | Main manuscript and supplement compile successfully using current accepted PRL format; references resolve; official length/format compliance documented. |
| P7.2 | Every major abstract/conclusion claim mapped to valid evidence, with no speculative result presented as established. All three scientific pillars pass independently. |
| P7.3 | All figures regenerated from raw/processed scientific data by documented scripts; no illustrative curves presented as results. Tables and captions match conventions and uncertainties. |
| P7.4 | Clean-environment reproduction verified; dependencies pinned, raw data and code revisions archived, resource requirements explicit. |
| P7.5 | Final referee response closes every major objection and PI receives manuscript, supplement, source, evidence ledger, cover-letter draft and submission checklist. No automatic journal submission. |

Deliver `paper/main.tex`, `paper/main.pdf`, `paper/supplement.tex`, `paper/supplement.pdf`, `paper/references.bib`, `paper/figures/`, `paper/cover_letter.md`, `paper/SUBMISSION_CHECKLIST.md`, final `REPRODUCE.md` and report. Stop. PI alone authorizes submission.

## 10. Final acceptance matrix — no compensating successes

The final verdict is `PRL_TARGET_MET` only if every mandatory scientific gate and all seven GitHub checkpoint gates (`P1.GH`–`P7.GH`) are PASS, all PI approvals exist, and the following cross-phase scientific requirements are simultaneously true. Otherwise report `NOT_MET` with the exact blocking gates. There is no weighted score and no partial credit that changes the verdict.

| Requirement | Required evidence | Explicitly not sufficient |
|---|---|---|
| Originality | P1.1 + P6.1 and claim-level comparison | Keyword search, new name for known absorption |
| First principles | P1.2–P1.6, controlled assumptions and exact cyclic formula | Gauge-dependent shear term alone, ignoring recoil or feedback |
| GR degeneracy breaking | P2.2 + P5.1–P5.3, real finite-packet witnesses | Nonzero QQNM amplitude, allowed parity, toy system |
| Black-hole-specific inverse theorem | P3.2 + P3.5 + P5.4 | Generic Gram/rank/null-space results, empirical dominance, derivative identity alone |
| Exact continuous blindness | P3.3 + P5.5 | Finite numerical null singular values, arbitrary metric-dependent percentages |
| Pure-GR observational loss | P5.6 + P5.7 | Alternative phenomenological kernel, trivial rotations, different linear waveform only |
| Numerical reliability | P4.1–P4.7 + P5.8 + P6.3 | Code runs, passing software tests, synthetic amplitude scaling |
| Publication readiness | P6.2–P6.5 + P7.1–P7.5 | Manuscript length, attractive figures, simulated referee praise |

The PI may authorize a revised research objective after a genuine falsification. Such a change creates a new version of this protocol; it does not retrospectively pass the original goal. The project can produce a valuable PRD paper or negative result even if the PRL target is not met. Never promise journal acceptance.

## 11. Initial source anchors (not an exhaustive novelty audit)

- S. Chandrasekhar, *The Mathematical Theory of Black Holes*, Oxford University Press (1983). Obtain the relevant RW/Zerilli transformation and flux conventions from a verified source.
- P. Bourg et al., *Quadratic Quasinormal Mode Dependence on Linear Mode Parity*, PRL 134, 061401 (2025), https://doi.org/10.1103/PhysRevLett.134.061401 . Known parity dependence of quadratic ringdown modes; not by itself a full cubic absorption result.
- B. Bucciotti et al., *Second-order scattering response of a Schwarzschild black hole*, arXiv:2609.20934, https://arxiv.org/abs/2609.20934 . Start with latest version; v2 dated 2026-10-05 reports corrected metric reconstruction and time-domain validation. Directly relevant nonlinear scattering benchmark; verify signed-frequency coverage and physical news conversion. Availability of reusable complex coefficient data/code is not established by this specification.
- S. Hollands, R. M. Wald, V. G. Zhang, *Entropy of dynamical black holes*, PRD 110, 024070 (2024), https://doi.org/10.1103/PhysRevD.110.024070 . Distinguish dynamical entropy definitions from endpoint area entropy.

Read primary papers before using equations. Audit further work on nonlinear gravitational-wave scattering, second-order gauge invariants and regularization, memory and soft constraints, flux balance, inverse scattering, and nonlinear system identification. Record current versions, URLs, equation numbers and relevance. Do not cite this project document as external evidence.

## 12. Human launch prompt

Copy this file to the root of a fresh workspace. Give the agent the following instruction:

> Read PROJECT.md completely and execute Phase 1 only. Treat its mandatory gates as the binding acceptance contract. Establish the first-principles derivations and originality audit with explicit evidence, not promises. Save all required deliverables, update STATUS.md, publish and verify the mandatory GitHub checkpoint in starpacker/BH-TI under Section 0.3, provide the full commit SHA and pinned evidence links, report every gate and unresolved issue, then stop and await my authorization. Do not execute Phase 2 or revise acceptance criteria without my explicit approval.

After reviewing a phase, use `APPROVE PHASE N; EXECUTE PHASE N+1` only if all gates are met. If repairs are required, use `REVISE PHASE N: [specific gate and issue]; DO NOT ADVANCE`.
