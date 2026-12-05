"""Bivariate real-parameter complex Taylor models with uniform disk errors.

Native Acb polynomials use a no-carry Kronecker encoding. Every discarded
coefficient is charged, never rounded to zero. The model represents
P(x,y)+e(x,y), |e|<=error, for all real |x|,|y|<=1.
"""
import math
from functools import lru_cache
from flint import acb,arb,acb_poly
import p3_v9_jost_certificate as j


def noise(e):return acb(arb(0,j.up(e)),arb(0,j.up(e)))


@lru_cache(None)
def monomial_indices(degree,stride,first,last):
    return tuple(d*stride+p for d in range(max(0,first),last+1) for p in range(d+1))


class TM:
    DEGREE=6
    STRIDE=13                # 2*DEGREE+1: product x powers cannot carry.

    def __init__(self,value=0,error=0):
        if isinstance(value,TM):self.poly=value.poly;self.error=j.up(value.error+error);self._norm=value._norm
        else:self.poly=acb_poly([acb(value)]);self.error=j.up(error);self._norm=None

    @classmethod
    def from_poly(cls,poly,error=0):
        # Encode x^p y^q as z^((p+q)*STRIDE+p). Products have p<=2D<STRIDE,
        # so no carry occurs. Native univariate truncation therefore removes
        # exactly all total degrees>D. Only those discarded coefficients
        # need a Python-level modulus calculation.
        maximum=poly.degree()//cls.STRIDE
        discarded=sum((j.az(poly[k]) for k in monomial_indices(cls.DEGREE,cls.STRIDE,cls.DEGREE+1,maximum)),arb(0))
        kept=poly.truncate((cls.DEGREE+1)*cls.STRIDE)
        return cls.from_kept(kept,error+discarded)

    @classmethod
    def variable(cls,slot):
        if slot not in [0,1]:raise ValueError('two real model parameters only')
        coefficients=[acb(0)]*((cls.STRIDE+1 if slot==0 else cls.STRIDE)+1);coefficients[-1]=1
        return cls.from_poly(acb_poly(coefficients))

    @classmethod
    def from_kept(cls,poly,error=0,norm=None):
        result=object.__new__(cls);result.poly=poly;result.error=j.up(error);result._norm=norm
        return result

    @staticmethod
    def coerce(other):
        if isinstance(other,TM):return other
        try:return TM(other)
        except (TypeError,ValueError):return None

    def norm(self):
        if self._norm is None:
            maximum=min(self.DEGREE,self.poly.degree()//self.STRIDE)
            self._norm=j.up(sum((j.az(self.poly[k]) for k in monomial_indices(self.DEGREE,self.STRIDE,0,maximum)),arb(0)))
        return self._norm

    def abs_bound(self):return j.up(self.norm()+self.error)
    def is_zero(self):return not self.poly and self.error.is_zero()
    def is_finite(self):return self.error.is_finite() and all(c.is_finite() for c in self.poly)
    def contains(self,value):
        if value!=0:raise ValueError('only conservative zero containment is needed')
        variation=sum((j.az(c) for k,c in enumerate(self.poly) if k),arb(0))+self.error
        return not self.poly[0].abs_lower()>variation

    def __neg__(self):return TM.from_kept(-self.poly,self.error,self._norm)
    def __add__(self,other):
        b=self.coerce(other)
        if b is None:return NotImplemented
        return TM.from_kept(self.poly+b.poly,self.error+b.error)
    __radd__=__add__
    def __sub__(self,other):
        b=self.coerce(other)
        if b is None:return NotImplemented
        return TM.from_kept(self.poly-b.poly,self.error+b.error)
    def __rsub__(self,other):
        b=self.coerce(other)
        return NotImplemented if b is None else b-self

    def __mul__(self,other):
        b=self.coerce(other)
        if b is None:return NotImplemented
        if b.poly.degree()<=0 and b.error.is_zero():
            return TM.from_kept(self.poly*b.poly[0],self.error*j.az(b.poly[0]))
        if self.poly.degree()<=0 and self.error.is_zero():
            return TM.from_kept(b.poly*self.poly[0],b.error*j.az(self.poly[0]))
        error=self.error*b.error
        if not b.error.is_zero():error+=self.norm()*b.error
        if not self.error.is_zero():error+=b.norm()*self.error
        return TM.from_poly(self.poly*b.poly,error)
    __rmul__=__mul__

    def affine(self):
        return self.error.is_zero() and self.poly.degree()<2*self.STRIDE

    def inverse(self):
        if self.poly.degree()<=0 and self.error.is_zero():
            if self.poly[0].contains(0):raise ZeroDivisionError('constant Taylor model divisor unresolved')
            return TM(1/self.poly[0])
        if self.affine():
            a0=self.poly[0];a=self.poly[self.STRIDE+1];b=self.poly[self.STRIDE];lower=a0.abs_lower()
            if not lower>0:raise ZeroDivisionError('Taylor model divisor constant unresolved')
            r=(j.az(a)+j.az(b))/lower
            if not r<1:raise ZeroDivisionError('Taylor model affine divisor unresolved on the domain')
            coefficients=[acb(0)]*(self.DEGREE*self.STRIDE+self.DEGREE+1)
            for p in range(self.DEGREE+1):
                for q in range(self.DEGREE-p+1):
                    coefficients[(p+q)*self.STRIDE+p]=math.comb(p+q,p)*(-a/a0)**p*(-b/a0)**q/a0
            error=r**(self.DEGREE+1)/(lower*(1-r))
            return TM.from_poly(acb_poly(coefficients),error)
        a0=j.mid(self.poly[0]);lower=a0.abs_lower()
        if not lower>0:raise ZeroDivisionError('Taylor model divisor midpoint unresolved')
        h=(self-a0)*(1/a0);r=h.abs_bound()
        if not r<1:raise ZeroDivisionError('Taylor model nonlinear divisor unresolved on the domain')
        result=TM(1);term=TM(1)
        for _ in range(self.DEGREE):term=term*(-h);result+=term
        result=result*(1/a0)
        return result.with_error(r**(self.DEGREE+1)/(lower*(1-r)))

    def __truediv__(self,other):
        b=self.coerce(other)
        if b is None:return NotImplemented
        return self*b.inverse()
    def __rtruediv__(self,other):
        b=self.coerce(other)
        return NotImplemented if b is None else b*self.inverse()

    def __pow__(self,power):
        if not isinstance(power,int):raise TypeError('integer Taylor model powers only')
        if power<0:return self.inverse()**(-power)
        result=TM(1);base=self
        while power:
            if power&1:result=result*base
            power//=2
            if power:base=base*base
        return result

    def sqrt(self):
        if self.poly.degree()>0 or not self.error.is_zero():raise ValueError('only constant angular square roots are used')
        return TM(self.poly[0].sqrt())

    def exp(self):
        if self.poly.degree()<=0 and self.error.is_zero():return TM(self.poly[0].exp())
        if self.affine():
            a0=self.poly[0];a=self.poly[self.STRIDE+1];b=self.poly[self.STRIDE];e=a0.exp();r=j.az(a)+j.az(b)
            coefficients=[acb(0)]*(self.DEGREE*self.STRIDE+self.DEGREE+1)
            for p in range(self.DEGREE+1):
                for q in range(self.DEGREE-p+1):coefficients[(p+q)*self.STRIDE+p]=e*a**p*b**q/(math.factorial(p)*math.factorial(q))
            error=j.az(e)*r.exp()*r**(self.DEGREE+1)/math.factorial(self.DEGREE+1)
            return TM.from_poly(acb_poly(coefficients),error)
        a0=j.mid(self.poly[0]);h=self-a0;r=h.abs_bound();result=TM(1);term=TM(1)
        count=max(self.DEGREE,int(float(r))+self.DEGREE+12)
        for k in range(1,count+1):term=term*h/k;result+=term
        result=result*a0.exp()
        return result.with_error(j.az(a0.exp())*r.exp()*r**(count+1)/math.factorial(count+1))

    def conjugate(self):return TM.from_kept(acb_poly([c.conjugate() for c in self.poly]),self.error,self._norm)
    def with_error(self,error):return TM.from_kept(self.poly,self.error+error,self._norm)

    def value(self,x,y):
        x=arb(x);y=arb(y)
        if not abs(x).upper()<arb('1.00000001') or not abs(y).upper()<arb('1.00000001'):raise ValueError('Taylor model evaluation outside the real square')
        result=acb(0)
        for k,c in enumerate(self.poly):
            if not c.is_zero():result+=c*x**(k%self.STRIDE)*y**(k//self.STRIDE-k%self.STRIDE)
        return result+noise(self.error)

    def integral(self):
        result=acb(0)
        for k,c in enumerate(self.poly):
            p=k%self.STRIDE;q=k//self.STRIDE-p
            if p%2==0 and q%2==0:result+=4*c/((p+1)*(q+1))
        return result+noise(4*self.error)
