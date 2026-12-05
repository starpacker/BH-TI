"""Tracked radial Laurent series with rigorous frequency Taylor models."""
from p3_v9_overlap import BallLaurent
from p5_frequency_taylor_model import TM


class TaylorLaurent(BallLaurent):
    CAP=48

    def __init__(self,terms=None,precision=BallLaurent.INF):
        terms=terms or {}
        if any(k>=self.CAP for k in terms):precision=min(precision,self.CAP)
        self.precision=precision
        self.terms={k:TM(v) for k,v in terms.items() if k<precision and not TM(v).is_zero()}
