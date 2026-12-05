# Stable real-frequency enclosures without discarding uncertainty

Status: analytic error bounds for the actual Schwarzschild radial problem.
No extra physical prior or response-class restriction is introduced.

## 1. Physical oscillator energy removes artificial radial growth

For a fixed real nonzero omega, the canonical master equation is
h_xx+(omega^2-V)h=0, with dx=dr/f and V=f U. Put mu=|omega| and
Y=(h,h_x/mu). Its first-order matrix is

    A = [[0,mu],[-mu+V/mu,0]].

The Hermitian part has eigenvalues plus/minus V/(2mu). Therefore the
Euclidean norm, also for complex solutions, satisfies

    ||Y(x2)|| <= exp(integral_path |V|/(2mu) dx) ||Y(x1)||.

For the real Schwarzschild exterior U>=0, the multiplier in either radial
direction is exp(integral U/(2mu) |dr|). This is an error-propagation bound
on the fixed linear equation, not a norm prior on unknown nonlinear responses.

For an EF-stripped state h=exp(-sigma i omega x)n, p=f n_r,

    ||delta Y|| = sqrt(|delta n|^2
                       +|delta p/mu-sigma i sign(omega)delta n|^2).

Thus a scalar energy error E implies |delta n|<=E and
|delta p|<=sqrt(2)mu E<=2mu E. Conversely known component error bounds
e_n,e_p imply E<=2e_n+e_p/mu. All these estimates are uniform on a real
frequency box using its positive minimum mu and maximum |omega|.

When the Taylor remainder is already bounded in |delta n|+3|delta p| by e,
its energy contribution is at most (2+1/(3mu))e. Rounding balls are charged
as2 rad(n)+rad(p)/mu, with rad the sum of rectangular real/imaginary radii.
Error growth over a real step of length h uses exp(h U_max/(2mu)). U_max
is evaluated at the smaller endpoint using the actual decreasing positive
Zerilli U. In contrast a component l1 estimate includes an artificial
exp(r/3) far-field factor even for a free oscillatory wave.

Dense evaluation on a complex radial disk still uses the original analytic
Taylor/Cauchy matrix bound. Its initial weighted error is bounded by
(1+6|omega|)E; real-axis energy damping is not incorrectly extended to the
complex disk. This distinction is enforced in the refined quadrature.

## 2. Independent parameter-radius bounds for signed infinity moments

Define psi(r)=r+2log(r/2) and
I_n(tau,R)=integral_R^infinity r^(-n)exp(i tau psi(r)) dr.
For a real box tau=t+[-delta,delta] separated from zero, evaluate I_n at
the point midpoint t, then add a real-parameter Lipschitz error. The exact
moment recurrence remains valid, but a parameter-radius propagated through
many recurrence steps can be arbitrarily overestimated and must not be
mistaken for physical uncertainty amplification.

For n>=3, differentiation is absolutely integrable and gives

    |d I_n/d tau| <= R^(2-n)/(n-2)
           +2 R^(1-n)[log(R/2)/(n-1)+1/(n-1)^2].       (1)

For n=2, the derivative is conditionally convergent away from tau=0.
Let b(r)=psi(r)/[r(r+2)]. Integration by parts gives

    I_2'(tau) = -b(R)exp(i tau psi(R))/tau
                         -(1/tau)integral_R^infinity b'(r)exp(i tau psi(r))dr.

For R>=4, psi>=r and b'<0: indeed
b'=1/r^2-psi(r)(2r+2)/[r^2(r+2)^2]<0 follows from
r^2-2r-4>0. Also b(infinity)=0. Hence, uniformly on the real box,

    |I_2'| <= 2 psi(R)/[min|tau| R(R+2)].               (2)

Uniform convergence after this integration by parts justifies the real
derivative on compact intervals avoiding zero. The mean-value integral
along the real parameter segment now gives
|I_n(tau)-I_n(t)|<=delta times the relevant bound in(1)or(2).
Add this radius independently at EACH degree after the point moments are
computed. It is not propagated as an independent seed error through later
recurrence steps. Numerical rounding of the point recurrence still remains
in its interval evaluation and must be evaluated at adequate precision.

At exactly zero phase use the exact elementary integral. If a nonzero-width
box crosses zero, the full absolute integral bound remains available; (2)
cannot be used with a vanished lower frequency. Exact zero sectors are
identified from the signed-frequency algebra, not floating cancellation.

## 3. Scope in the current computation

These estimates address two actually observed overestimates: canonical
low-frequency Jost amplitudes and feedback finite-source integrals broadened
by component-norm propagation; high-degree signed moments broadened by
interval parameter dependency. The old attempted enclosures are retained.
No original data, frequency-box radius, source, horizon boundary condition,
phase, physical class or acceptance threshold is narrowed to obtain a
nonzero result. Complete packet certification remains a separate task after
the physical point-kernel and spectral-complement bounds are usable.
