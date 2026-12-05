"""Validated frequency Taylor fields on fixed real radial intervals.

No inverse scattering amplitude is continued unless its computed range
excludes zero. Canonical outgoing data use a decaying exterior contour;
real-frequency conjugation is represented by conjugating Taylor coefficients.
See FREQUENCY_TAYLOR_CERTIFICATION.md for every remainder and norm.
"""
from flint import acb,arb,acb_series,ctx
import p3_v9_jost_certificate as j
from p3_v9_overlap import polynomial
from p5_exact_jost_asymptotic import exact_polynomials,evaluate

I=acb(0,1)


def noise(e):return acb(arb(0,j.up(e)),arb(0,j.up(e)))


def polynomial_disk_modulus(poly,center,radius):
    # Translate before taking absolute values. Evaluating a wide rectangular
    # Y box through the original coefficients destroys their cancellations.
    shifted=[]
    for coefficient in reversed(poly):
        shifted=[(shifted[k]*center if k<len(shifted) else acb(0))+
                 (shifted[k-1] if k else acb(coefficient)) for k in range(len(shifted)+1)]
    return j.up(sum((j.az(a)*radius**k for k,a in enumerate(shifted)),arb(0)))


def outgoing_disk(center,eta,ell,radius=80,order=40):
    center=arb(center);eta=arb(eta);R=arb(radius);mu=abs(center).lower()-eta
    if not R>3 or not eta>0 or not mu/arb(2).sqrt()>eta*(1/arb(2).sqrt()+2/(R-2)):
        raise ValueError('exterior contour does not certify decay on this disk')
    L=arb((ell-1)*(ell+2))/2
    polys,residual=exact_polynomials(ell,order);Y=1/(2*I*center)
    Yradius=j.up(eta/(2*abs(center).lower()*mu))
    modulus=lambda p:polynomial_disk_modulus(p,Y,Yradius)
    JE=arb(2).sqrt()*sum((modulus(p)*R**(1-n)/(L**2*(n-1))
        for n,p in enumerate(residual) if p),arb(0))
    JV=arb(2).sqrt()*((2*(2*L+3)/3+2*L/3)/R+1/R**2)
    en=j.up((JV/mu).exp()*JE/mu);ep=j.up(JE+JV*en)
    a=[modulus(p) for p in polys]
    bn=sum((v/R**n for n,v in enumerate(a)),arb(0))+en
    bp=(1-2/R)*sum((n*v/R**(n+1) for n,v in enumerate(a)),arb(0))+ep
    return dict(error_n=en,error_p=ep,bound_n=j.up(bn),bound_p=j.up(bp),
        potential_integral_bound=j.up(JV),residual_integral=j.up(JE),
        contour='R+exp(sign(center)*i*pi/4)*s, s>=0')


def horizon_coefficients(w,ell,order):
    """The exact published canonical Frobenius recurrence, generic scalars."""
    L=arb((ell-1)*(ell+2))/2
    rr=[acb(2),acb(1)];r2=j.polymul(rr,rr);r3=j.polymul(r2,rr)
    den=j.polymul([2*L+3,L],[2*L+3,L])
    A=j.polymul([acb(0),acb(1)],j.polymul(r2,den))
    B=j.polymul(j.polyadd([acb(4),acb(2)],[-2*I*w*v for v in r3]),den)
    C=j.polyadd([-2*L**2*(L+1)*v for v in r3],j.polyadd([-6*L**2*v for v in r2],[-36*L-18,-18*L]))
    c=[w*0+1]
    for n in range(1,order+1):
        v=sum((A[k]*(n+1-k)*(n-k)*c[n+1-k] for k in range(2,len(A)) if n+1-k>=0),w*0)
        v+=sum((B[k]*(n-k)*c[n-k] for k in range(1,len(B)) if n-k>=0),w*0)
        v+=sum((C[k]*c[n-1-k] for k in range(len(C)) if n-1-k>=0),w*0)
        c.append(-v/(4*(2*L+3)**2*n*(n-4*I*w)))
    return c,A,B,C


def horizon_disk(center,eta,ell,order=160,epsilon=arb(1)/8):
    center=arb(center);eta=arb(eta);eps=arb(epsilon);R=arb(1)/4
    if not 0<eta<arb(1)/4 or not 0<eps<R:raise ValueError('invalid analytic horizon disk')
    w=acb(arb(center.mid(),j.up(eta+center.rad())),arb(0,eta))
    c,A,B,C=horizon_coefficients(w,ell,order);L=arb((ell-1)*(ell+2))/2
    major=sum((j.az(A[k])*R**(k-1) for k in range(2,len(A))),arb(0))
    major+=sum((j.az(B[k])*R**k for k in range(1,len(B))),arb(0))/(order+1)
    major+=sum((j.az(C[k])*R**(k+1) for k in range(len(C))),arb(0))/(order+1)**2
    lower=4*(2*L+3)**2*(1-4*eta/(order+1))
    if not major<lower:raise ArithmeticError('complex horizon Frobenius induction failed')
    Cmax=max(j.az(a)*R**n for n,a in enumerate(c));ratio=eps/R
    en=j.up(Cmax*ratio**(order+1)/(1-ratio))
    ep=j.up(eps/(2+eps)*Cmax/R*ratio**order*((order+1)-order*ratio)/(1-ratio)**2)
    bn=j.up(sum((j.az(a)*eps**n for n,a in enumerate(c)),arb(0))+en)
    bp=j.up(eps/(2+eps)*sum((n*j.az(a)*eps**(n-1) for n,a in enumerate(c) if n),arb(0))+ep)
    return dict(error_n=en,error_p=ep,bound_n=bn,bound_p=bp,Cmax=Cmax,majorant=major,lower=lower)


def _series_evaluate(poly,x):
    value=acb_series([0])
    for c in reversed(poly):value=value*x+acb_series([acb(c)])
    return value


class FrequencyState:
    def __init__(self,center,scale,ell,degree,eta,sign,r,state,errors,bound):
        self.center=arb(center);self.scale=arb(scale);self.eta=arb(eta);self.ell=ell
        self.degree=degree;self.sign=sign;self.r=arb(r);self.state=state
        self.mu=abs(self.center).lower();self.rho=self.eta/(2*self.scale)
        if not self.rho>1 or not self.eta<self.mu:raise ValueError('frequency disk must separate zero and cover the real interval')
        self.error=j.up(errors);self.bound=j.up(bound);self.steps=0

    @classmethod
    def incoming(cls,center,scale,ell,degree=24,eta=None,order=160):
        ctx.cap=degree+1;center=arb(center);scale=arb(scale);eta=arb(eta) if eta is not None else 8*scale
        disk=horizon_disk(center,eta,ell,order);w=acb_series([acb(center),acb(scale)])
        cs,_,_,_=horizon_coefficients(w,ell,order);eps=arb(1)/8;rho=eta/(2*scale);mu=abs(center).lower()
        n=cs[-1];p=cs[-1]*0
        for k in range(order-1,-1,-1):n=n*eps+cs[k]
        for k in range(order,0,-1):p=p*eps+k*cs[k]
        p/=17
        state=[n,p];error=arb(0)
        for k in range(degree+1):
            en=disk['error_n']*(scale/eta)**k;ep=disk['error_p']*(scale/eta)**k
            error+=rho**k*(2*(en+j.rounding(n[k]))+(ep+j.rounding(p[k]))/mu)
        state=[acb_series([j.mid(a[k]) for k in range(degree+1)]) for a in state]
        bound=2*disk['bound_n']+disk['bound_p']/mu
        return cls(center,scale,ell,degree,eta,1,arb(17)/8,state,error,bound)

    @classmethod
    def outgoing(cls,center,scale,ell,degree=24,eta=None,order=40,radius=80):
        ctx.cap=degree+1;center=arb(center);scale=arb(scale);eta=arb(eta) if eta is not None else 8*scale
        disk=outgoing_disk(center,eta,ell,radius,order);w=acb_series([acb(center),acb(scale)])
        Y=1/(2*I*w);polys,_=exact_polynomials(ell,order);a=[_series_evaluate(p,Y) for p in polys];R=arb(radius)
        n=sum((v/R**k for k,v in enumerate(a)),acb_series([0]))
        p=(1-2/R)*sum((-k*v/R**(k+1) for k,v in enumerate(a)),acb_series([0]))
        rho=eta/(2*scale);mu=abs(center).lower();error=arb(0)
        for k in range(degree+1):
            en=disk['error_n']*(scale/eta)**k;ep=disk['error_p']*(scale/eta)**k
            error+=rho**k*(2*(en+j.rounding(n[k]))+(ep+j.rounding(p[k]))/mu)
        state=[acb_series([j.mid(s[k]) for k in range(degree+1)]) for s in [n,p]]
        bound=2*disk['bound_n']+disk['bound_p']/mu
        return cls(center,scale,ell,degree,eta,-1,R,state,error,bound)

    def advance(self,end,radial_order=48,max_step='0.25',max_radius='2',observer=None):
        ctx.cap=self.degree+1;end=arb(end);L=arb((self.ell-1)*(self.ell+2))/2
        w=self.sign*acb_series([acb(self.center),acb(self.scale)])
        while self.r!=end:
            r=self.r;direction=1 if end>r else -1;R=min(arb(max_radius),(r-2)/2,r/2)
            h=min(arb(max_step),R/4,abs(end-r));dr=direction*h;lo=min(r,r+dr)
            aa=[2*(-1)**k/(r-2)**(k+1)+(1 if k==0 else 0) for k in range(radial_order)]
            uu=[2*L**(k+2)*(2*L+3)*(-1)**k*(k+1)/(3*(L*r+3)**(k+2))+2*L*(-1)**k*(k+1)/(3*r**(k+2))
                +(-1)**k*(k+1)*(k+2)/r**(k+3) for k in range(radial_order)]
            c=[[self.state[0]],[self.state[1]]]
            for n in range(radial_order):
                c[0].append(sum((aa[k]*c[1][n-k] for k in range(n+1)),acb_series([0]))/(n+1))
                c[1].append(sum((uu[k]*c[0][n-k]+2*I*w*aa[k]*c[1][n-k] for k in range(n+1)),acb_series([0]))/(n+1))
            am=1+2/(r-2-R)
            um=2*L**2*(2*L+3)/(3*(L*r+3-L*R)**2)+2*L/(3*(r-R)**2)+2/(r-R)**3
            M=j.up(max(3*um,am/3+2*(abs(self.center)+self.scale*self.rho)*am))
            Y=sum(((j.az(self.state[0][k])+3*j.az(self.state[1][k]))*self.rho**k for k in range(self.degree+1)),arb(0))
            rem=j.up((M*R).exp()*Y*(h/R)**(radial_order+1)/(1-h/R))
            U=2*L**2*(2*L+3)/(3*(L*lo+3)**2)+2*L/(3*lo**2)+2/lo**3
            dx=abs(dr+2*((r+dr-2)/(r-2)).log())
            growth=(h*U/(2*self.mu)+2*arb(2).sqrt()*self.scale*self.rho*dx).exp()
            analytic_growth=(h*U/(2*self.mu)+2*arb(2).sqrt()*self.eta*dx).exp()
            if observer is not None:
                observer(self.segment_enclosure(c,r,dr,R,M,Y))
            nxt=[]
            for row in c:
                value=acb_series([0])
                for coefficient in reversed(row):value=value*dr+coefficient
                nxt.append(value)
            rounding=sum(((2*j.rounding(nxt[0][k])+j.rounding(nxt[1][k])/self.mu)*self.rho**k for k in range(self.degree+1)),arb(0))
            self.error=j.up(growth*self.error+(2+1/(3*self.mu))*rem+rounding)
            self.bound=j.up(analytic_growth*self.bound)
            self.state=[acb_series([j.mid(a[k]) for k in range(self.degree+1)]) for a in nxt]
            self.r+=dr;self.steps+=1

    def segment_enclosure(self,coefficients,r,dr,R,M,Y):
        """All real radii in a marched segment and all requested frequencies."""
        delta=arb(dr/2,j.up(abs(dr)/2));H=j.az(acb(delta));lo=r-H
        rr=r+delta;flo=(1-2/rr).lower();mu=self.mu
        if not flo>0 or not H<R:raise ArithmeticError('dense segment leaves real exterior/Taylor disk')
        L=arb((self.ell-1)*(self.ell+2))/2
        U=2*L**2*(2*L+3)/(3*(L*lo+3)**2)+2*L/(3*lo**2)+2/lo**3
        dx=max(abs(H+2*((r+H-2)/(r-2)).log()),abs(-H+2*((r-H-2)/(r-2)).log()))
        growth=(H*U/(2*mu)+2*arb(2).sqrt()*self.scale*self.rho*dx).exp()
        rem=j.up((M*R).exp()*Y*(H/R)**len(coefficients[0])/(1-H/R))
        E=j.up(growth*self.error+(2+1/(3*mu))*rem)
        B=j.up((H*U/(2*mu)+2*arb(2).sqrt()*self.eta*dx).exp()*self.bound)
        w=acb_series([acb(self.center),acb(self.scale)])
        UH=arb(27 if self.ell==2 else 121)/28;a=2*UH/(1-4*I*w)
        nz=[acb_series([0]) for _ in range(len(coefficients[0])+2)]
        for k,(n,p) in enumerate(zip(*coefficients)):
            nz[k]+=r*r*p-a*r*(r-2)*n
            nz[k+1]+=2*r*p-a*(2*r-2)*n
            nz[k+2]+=p-a*n
        values=[]
        for row in [*coefficients,nz]:
            value=acb_series([0])
            for coefficient in reversed(row):value=value*delta+coefficient
            values.append(value)
        values[2]/=(rr-2)**2
        t=arb(0,1);T=abs(t).upper();ratio=T*self.scale/self.eta
        tailfactor=ratio**(self.degree+1)/(1-ratio)
        S=sum(((T/self.rho)**k for k in range(self.degree+1)),arb(0))
        A=lambda radius:2*UH/(abs(1-4*I*self.center).lower()-4*radius)
        if not abs(1-4*I*self.center).lower()>4*self.eta:raise ArithmeticError('auxiliary pole enters analytic disk')
        zeta_error=E*S*(2*mu/flo**2+A(self.scale*self.rho)/flo)
        zeta_tail=B*tailfactor*(2*mu/flo**2+A(self.eta)/flo)
        errors=[E*S+B*tailfactor,2*mu*(E*S+B*tailfactor),zeta_error+zeta_tail]
        enclosed=[polynomial([a[k] for k in range(self.degree+1)],acb(t))+noise(e) for a,e in zip(values,errors)]
        return dict(left=str(min(r,r+dr)),right=str(max(r,r+dr)),
            n=str(enclosed[0]),p=str(enclosed[1]),zeta=str(enclosed[2]),
            bounds=[str(j.az(a)) for a in enclosed],
            dense_energy_error=str(E),parameter_tail_energy=str(j.up(B*tailfactor)))

    def enclosure(self,parameter=None):
        t=arb(0,1) if parameter is None else arb(parameter)
        T=abs(t).upper()
        if not T<self.rho:raise ValueError('parameter outside analytic remainder domain')
        ratio=T*self.scale/self.eta;tail=j.up(self.bound*ratio**(self.degree+1)/(1-ratio))
        coefficient_error=self.error*sum(((T/self.rho)**k for k in range(self.degree+1)),arb(0))
        values=[polynomial([a[k] for k in range(self.degree+1)],acb(t)) for a in self.state]
        return [values[0]+noise(coefficient_error+tail),values[1]+noise(2*self.mu*(coefficient_error+tail))]
