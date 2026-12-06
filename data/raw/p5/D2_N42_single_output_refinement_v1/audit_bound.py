def bound_case(ells,ms,carrier_strings,width,old,fd,ds,polynomial_override=None,inner_union=None):
    centers=list(map(F,carrier_strings));delta=width*sum(centers);step=arb.pi()/8;H=step/2
    M=[r['strict_integer_bound'] for r in ds['bounds']]
    nearest=int((old.ball(delta)/step+arb(1)/2).floor().unique_fmpz())
    if not abs(old.ball(delta)-nearest*step)<H:raise ArithmeticError('Fourier shift cell not certified')
    B=[old.quantize_upper(arb(r['Fourier_modulus_ball_upper']),128) for r in fd['records']]
    J=(len(B)-3-abs(nearest))//2
    while int(((arb(J)+arb(1)/2)*step).lower().floor().unique_fmpz())<=6*abs(delta):J+=32
    need=2*J+abs(nearest)+2
    old_length=len(B)
    for index in range(len(B),need):
        lo=(arb(index)-arb(1)/2)*step
        envelope=min(arb(v)/lo**k for k,v in enumerate(M))
        B.append(old.quantize_upper(envelope,128))
    indices=list(range(-J,J+1));qindices=list(range(-2*J,2*J+1));Qbits=40
    f1=[B[abs(j)] for j in indices]
    f3=[max(B[abs(q+nearest+d)] for d in [-1,0,1]) for q in qindices]
    freq=[[old.quantize_upper(abs(old.ball(centers[s])+j*step/width)+H/width,Qbits) for j in indices] for s in [0,1]]
    freq.append([old.quantize_upper(abs(-old.ball(centers[0])-old.ball(centers[1])-q*step/width)+step/width,Qbits) for q in qindices])
    powers=[[[v**n for v in values] for n in range(12)] for values in freq]
    A=[[b*v for b,v in zip(f1,powers[0][n])] for n in range(12)]
    C=[[b*v for b,v in zip(f1,powers[1][n])] for n in range(12)]
    D=[[b*v for b,v in zip(f3,powers[2][n])] for n in range(12)]
    if inner_union is not None:
        core=[abs(j*step)+H<=inner_union for j in indices]
        safe=[[abs(old.ball(centers[s])+j*step/width)-H/width>arb(1)/100 for j in indices] for s in [0,1]]
        safe3=[abs(-old.ball(centers[0])-old.ball(centers[1])-q*step/width)-step/width>arb(1)/100 for q in qindices]
        core3=[abs(q*step+old.ball(delta))+step<=inner_union for q in qindices]
        Ac=[[v if yes and ss else 0 for v,yes,ss in zip(row,core,safe[0])] for row in A]
        Cc=[[v if yes and ss else 0 for v,yes,ss in zip(row,core,safe[1])] for row in C]
        Ae=[[v if not yes and ss else 0 for v,yes,ss in zip(row,core,safe[0])] for row in A]
        Ce=[[v if not yes and ss else 0 for v,yes,ss in zip(row,core,safe[1])] for row in C]
        covered_cache={}
    P,lineage=polynomial(ells,ms) if polynomial_override is None else (polynomial_override,[])
    sums={};total=F(0);removed_total=F(0)
    for (p,q,r),coefficient in sorted(P.items()):
        if (p,q) not in sums:sums[p,q]=list(fmpz_poly(A[p])*fmpz_poly(C[q]))
        value=int(sum(x*y for x,y in zip(sums[p,q],D[r])))
        if inner_union is not None:
            if (p,q) not in covered_cache:
                cc=list(fmpz_poly(Ac[p])*fmpz_poly(Cc[q]))
                extra=list(fmpz_poly(Ae[p])*fmpz_poly(Cc[q])+fmpz_poly(Ac[p])*fmpz_poly(Ce[q]))
                covered_cache[p,q]=(cc,extra)
            cc,extra=covered_cache[p,q]
            covered=int(sum(x*y for x,y,s in zip(cc,D[r],safe3) if s))
            covered+=int(sum(x*y for x,y,s,c in zip(extra,D[r],safe3,core3) if s and c))
            removed_total+=coefficient*F(covered,2**(384+Qbits*(p+q+r)))
            value-=covered
            if value<0:raise ArithmeticError('overlapping or invalid inner-core coverage')
        total+=coefficient*F(value,2**(384+Qbits*(p+q+r)))
    chi=F(width)
    for ell,omega in zip(ells,carrier_strings):chi*=upper_rational(normalization_interval(omega,width))/old.GLOW[ell]
    T=int(((arb(J)+arb(1)/2)*step).lower().floor().unique_fmpz())
    far,choices=far_bound(P,centers,width,chi,M,T)
    finite=old.ball(chi*total)*step**2;complete=(finite+old.ball(far)).upper()
    return dict(removed_coefficient_of_step_squared=str(chi*removed_total),ells=ells,magnetic=ms,exact_decimal_carriers=carrier_strings,width=width,
        Gamma_complex_phase_modulus_bound=str(complete),finite_box_bound=str(finite.upper()),far_bound=str(old.ball(far).upper()),
        source_lineage=lineage,monomials=len(P),degree=max(map(sum,P)),dimensionless_mismatch=str(delta),
        nearest_Fourier_shift=nearest,finite_box_index=J,far_start=T,far_choices=choices,
        original_Fourier_cells=old_length,extended_cells=len(B)-old_length,
        inner_union=inner_union,soft_exclusion='All three physical frequencies must exceed1/100 on each subtracted cell; all other cells remain charged',
        extension='Certified derivative L1 envelopes min_k M_k/|tau|^k; entire cells, upward quantization. No missing far Fourier cells assigned zero.',
        input_arithmetic_scope='Exact registered decimal carrier/continuum normalization. Any native floating input comparison requires its separate rounding bound.')
