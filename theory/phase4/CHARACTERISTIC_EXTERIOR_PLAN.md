# Candidate exact characteristic exterior for the independent nonlinear packets

Status: derived implementation route, not an executed exterior solver or
physical second-order benchmark. The 45 existing runs qualify only linear
carriers with finite asymptotic boundaries. Their boundary is not sufficient
for a claim about complete nonlinear exterior mixed sectors.

## Coordinates, regular equation and matched worldtube

Keep the validated ingoing KS interior up to r=R. On the exterior use the
outgoing null coordinate u=t-x and compact radial q=1/r, 0<=q<=1/R.
Write W=partial_q Phi at fixed u and U_l=V_l/f. Direct transformation of
(d_x^2-d_t^2-V)Phi=S gives the regular first-order equation

    W_u=-(f q^2/2) W_q-(q-3q^2)W
          +(U_l/(2q^2))Phi+S/(2f q^2), f=1-2q.       (1)

Recover the actual master from its interior trace, not from an arbitrary
independent boundary response:

    Phi(q,u)=Phi_R(u)-integral_q^(1/R) W(z,u) dz,
    G0(u)=Phi_R(u)-integral_0^(1/R) W(z,u) dz.          (2)

At q=0 the limits U_l/q^2 -> l(l+1) and S/(f q^2) -> S2 give
W_u(0)=l(l+1)G0/2+S2/2. This reproduces the actual outgoing asymptotic
recurrence. The transport speed dq/du=f q^2/2 vanishes at scri; no extra
incoming boundary waveform is prescribed there.

At the worldtube u=T+R-2x(R), du=dT. The coordinate identity is

    W_R=-R^2 X_KS/c_R,  X_KS=-c_R W_R/R^2,
    c_R=(R-2)/(R+2).                                 (3)

Thus the exterior evolved W supplies the incoming KS characteristic X;
the interior evolved master supplies Phi_R in (2). The interior outgoing
Y is not arbitrarily set to zero. The traces must be checked for numerical
consistency. The physical leading E-news is obtained directly by

    n_quad=g_L [Pi_R-integral_0^(1/R) W_u dq],          (4)

for a directly evolved second-order master; for a first-order chi primitive
its additional time derivative gives n_linear=g_l G0,chi''.

## Complete physical source, including mixed sectors

For a separated parent, at fixed Schwarzschild t the radial derivative is

    partial_r|t Phi = -q^2 W - Phi_u/f.               (5)

The original raw bilinear source matrix is exactly O(q^2), proved by the
approved full-source identities. Dividing every complete matrix entry by
f q^2 therefore gives coefficients regular at q=0 on the exterior. Use the
full rational time-source compiler and the exact relation (5); do not
replace source entries by their leading infinity coefficient at finite q.
Incoming/outgoing products and all soft primitives are retained pointwise.
The nonlinear mixed exterior contribution then appears in (1) itself,
rather than an invalid pure-incoming/pure-outgoing primitive assignment.

At fixed r, partial_u=partial_T=partial_t. Output soft primitives therefore
remain causal O_u=product with prescribed past constants. Initial values
on the initial outgoing null slice must include the actual incoming past
history; arbitrarily zeroing them when the incoming pulse has already
passed a distant radius is not valid.

Higher parent time derivatives may be evolved as homogeneous linear jets:
chi_k=partial_t^k chi, k=0..6. Stationarity makes each obey the same linear
parent equation with incoming data equal to the ANALYTIC k-th derivative
of the ONE prescribed chi. These are constrained auxiliary jets, not
independent physical inputs or extra admissible responses. This avoids
repeated high spatial differentiation of numerical fields. Causal filter
and jet consistency must be monitored and converged independently.

## Initial slice, analytic incoming subtraction and mandatory errors

A finite outgoing initial slice contains the prescribed incoming pulse in
the exterior. Near scri it is inefficient to resolve the incoming carrier
in uniform q. A possible remedy is an analytic incoming asymptotic
subtraction: Phi=Phi_in,N+deltaPhi and evolve the EXACT residual forcing
-L Phi_in,N. For a quadratic incoming particular subtraction, retain the
EXACT difference S_full-L Phi_incoming,N. This is algebraic subtraction,
not removal of the residual source or a new physical response class.

Finite-order initial data still approximate the true incoming scattering
solution. An admissible implementation must bound/measure its residual,
initial outgoing precursor and past soft constants, vary initial slice,
series order and radial resolution, and retain all failures. No full GR
initial-data assertion follows from writing this subtraction. All
coefficients/derivatives must be evaluated regularly at q=0. Threshold
and primitive tails cannot be silently reset or filtered away.

For interior ghost points r>R at fixed T, the matching exterior u is EARLIER
than u_R. Store a short accepted exterior history and interpolate at this
actual u; registered CFL can keep it behind the latest accepted step.
A full current-step exterior field must not be sampled at the wrong null
time. Exterior worldtube outflow differences likewise need a validated
one-sided/matched stencil; the PDE is not validated by formal identities.

Before any physical nonlinear run: implement and manufacture-test (1)-(5),
validate the linear parent/physical scri extraction against existing data,
prove/source-check complete regular coefficients and all auxiliary past
constants, register the coupled numerical hierarchy and initial/boundary
studies, then execute both original nonlinear packets with their independent
frequency references. Original acceptance gates and frozen targets remain
unchanged. This plan supplies no P4.5 PASS or production-ready claim.

## Executed algebraic preparation

`python3 src/p4_characteristic_identity.py` directly squares the original
Schwarzschild coordinate derivative and verifies the full transformed
operator, worldtube characteristic and fixed-t source derivative. Actual
results are characteristic_identities.json/log.

`python3 src/p4_characteristic_source.py` authenticates the full published
source and existing exact time-source inventory/compiler, then converts
EVERY49/54/54 rational operator coefficient to S/(f*q^2). Exact rational
identity checks pass for each, and every coefficient has a finite q=0
limit with original radial decay>=2. No leading-only source replaces a
finite-q coefficient. Results: characteristic_source_operators.json/log.
This is an artifact-level exact conversion of the already validated full
inventory, not a newly independent derivation of Einstein's source, an
exterior evolution, or a bound on unknown initial-slice errors.
