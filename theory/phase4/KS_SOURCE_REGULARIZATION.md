# Exact horizon-regular form of the complete EEE source

Scope: an on-shell algebraic transformation for the independent time-domain
implementation. This is neither a new admissible response family nor a GR
packet benchmark. All three full source orderings 224,242,422 are retained.
The pinned source is the same 60624-assignment published Einstein expression.

## Coordinate and source conventions

Set M=1, f=1-2/r, beta=2/r and T=t+x-r. For a pulled-back master Phi,

    partial_t=partial_T,
    partial_r|t=partial_r|T+(beta/f) partial_T.

Writing U_l=V_l/f, the exact Schwarzschild homogeneous parent equation is

    -(1+beta) Phi_TT+2 beta Phi_Tr+f Phi_rr
      +f' Phi_r+beta' Phi_T-U_l Phi=0.                 (1)

The sourced equation has S_K=S_full/f on its right hand side. Thus the
acceleration source has sign -S_K/(1+beta); changing coordinates does not
change this sign or the physical Bondi extraction. Incoming and outgoing
null labels are respectively v=T+r and u=T+r-2x(r), not T-r.

## A causal on-shell basis

Let UH_l=U_l(2), equal to 27/28 for l2 and 121/28 for l4, and

    a=(r+2)/(2r), c_l=(U_l-UH_l)/f,
    G_l[Phi]=-Phi_rr+2 Phi_Tr+a(Phi_r-Phi_T)-Phi_TT+c_l Phi.

The apparent quotient in c_l has a removable singularity at r=2; its
rationally cancelled expression must be evaluated there. Rearranging (1),
without any approximation, gives

    (1/2+2 partial_T)(Phi_r-Phi_T)-UH_l Phi = f G_l[Phi]. (2)

Define J=(1+4 partial_T)^(-1) as the retarded convolution with
(1/4)exp(-T/4)Theta(T), and zeta=2J G_l[Phi]. Then

    Phi_r=Phi_T+2 UH_l J Phi+f zeta.                 (3)

All filters have zero past constants. Equation (3) follows from (2) because
the retarded homogeneous constant is zero. The inverse is analytic in the
upper frequency half-plane; its pole at -i/4 is an auxiliary realization,
not a new physical degree of freedom or asserted physical resonance. The
construction will monitor the constraint in (3); zeta is not free data.

A useful first-spatial-derivative realization follows on setting
c=(r-2)/(r+2), Y=Phi_T-Phi_r:

    G_l=(1+c) partial_r Y - (r+4)/(2(r+2)) Y
          +[(U_l-UH_l)/f+U_l/(1+beta)] Phi.         (4)

Equations (2) and (4) can be verified directly by eliminating Phi_TT with
(1). No near-horizon mask, truncated source or weakened physical boundary
condition is used.

## Exact full-source transformation

Let M be the original complete bilinear coefficient matrix in
(phi,partial_r|t phi). At frequencies u,v, set kappa_1=-2iu/(r-2),
kappa_2=-2iv/(r-2). After coordinate pullback and division by f, the
matrix E in (Phi,Phi_r) is

    E00=(M00+kappa_2 M01+kappa_1 M10+kappa_1 kappa_2 M11)/f,
    E01=(M01+kappa_1 M11)/f, E10=(M10+kappa_2 M11)/f,
    E11=M11/f.

With A1=-iu+2 UH_l1/(1-4iu) and A2=-iv+2 UH_l2/(1-4iv), substitution
of (3) yields the matrix T in (Phi,zeta):

    T00=E00+A2 E01+A1 E10+A1 A2 E11,
    T01=f(E01+A1 E11), T10=f(E10+A2 E11), T11=f^2 E11.

The compiler reconstructs M from the full exact radial time-source
operators. Exact algebra over Q(i,sqrt(angular constants))(u,v,r) checks
that every denominator power of r-2 cancels in every entry of T for all
three physical angular orderings. It never discards a nonzero remainder.
Real coefficients, all soft parent/output primitives and the complete
angular factor are preserved. The angular factor is factored once by the
time compiler and restored separately for the physical magnetic labels.

The checks compare the transformed source to the original full evaluator
at arbitrary on-shell parent jets, 90-digit complex frequencies, and radii
1.8,2.125,3,5. The interior radius is a regular algebraic/coordinate test,
not evidence about independently specified interior physical data. Exact
regularity at r=2 is checked symbolically; no numerical division by f there
is used. These tests do not substitute for a physical evolution.

## Reproduction and remaining obligations

    PYTHONPATH=/liuyutian/BH_TI/tools/python-phase4:src python3 tests/test_p4_ks_source.py
    PYTHONPATH=/liuyutian/BH_TI/tools/python-phase4:src python3 src/p4_ks_source.py --out data/raw/p4/ks_source_operators.json

Actual results: data/raw/p4/ks_source_green.log and ks_source_operators.log;
operator inventory, source and implementation hashes: ks_source_operators.json.
The original failed module-availability test is retained in ks_source_red.log.

Remaining: independently check the algebra/causal realization, implement
and validate KS transport and the auxiliary constraints, supply physical
incoming/outgoing asymptotics and source particular solutions, evolve both
registered packets, and execute all temporal/spatial/boundary/extraction
refinements. P4.5 remains NOT_RUN until those physical comparisons exist.
