# Independent packet path — implementation evidence, not P4.5 acceptance

Two physical cases and all grid/boundary/time/frequency studies were
preregistered in configs/validation.yaml and committed at6f21e2e before
their GR evolution. The cases reuse generic T2 and cancellation-sensitive
T1 real frequencies, not Phase5 held-out nonlinear residues.

The compact Gaussian/window input builder now uses analytic derivative
jets through order6. It fixes n=g_l chi_tt and zero past primitives, with
unit norm for each real STF mode and its reality partner. Independent
high-precision differentiation, signed reality and input Fourier checks
pass. Actual input validation gives norm errors below1.0e-14 and numerical
DC residual below2.3e-15; the input Fourier transform has exact omega² DC.
Only prescribed inputs are Fourier transformed; no scattered output is
synthesized as a purported PDE evolution.

The independent characteristic/RK4 scaffold passes17 tortoise/potential
checks and13 manufactured compact-pulse checks. Initial spacings .2,.1,.05
did not resolve the steep C-infinity edge; their failed checks are retained.
Further refinement to .025 and .0125 reduces the maximum field error to
2.563e-4 and2.840e-5, preserving the original1e-4 finest accuracy target.
The coarse outputs remain in the final log; no physical gate threshold
was changed. This is a numerical-method test at zero potential, not GR.

Outstanding before any P4.5 claim: actual coupled linear/second-order GR
evolution with the exact source, correct horizon impedance/forcing, finite
outer incoming particular solution, physical asymptotic news, complete
independent packet frequency reference and energy contraction, and all
preregistered refinements. The source compiler and transport scaffold have
not yet been joined into a validated physical evolution.

Runtime note: a continuation environment lost the temporary python-flint
and PyYAML installation. The known failing-environment test run was stopped,
its log retained, and pinned0.9.0/6.0.4 dependencies restored. The subsequent
full Python suite passes76/76. Dependencies now also reside outside Git at
/liuyutian/BH_TI/tools/python-phase4; optional exact coefficient caches are
regenerable and source-hash checked. Neither is a new physical proof input.
