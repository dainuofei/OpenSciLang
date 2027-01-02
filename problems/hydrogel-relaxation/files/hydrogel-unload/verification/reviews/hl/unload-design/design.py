"""UD1 control geometry and report envelopes. Independent of the authors' modules."""
from fractions import Fraction as R
from itertools import pairwise, product
from math import isqrt

from envelope import W, ELL, P, A

h, V, eps = R(1, 4), R(1, 10), R(1, 1000)
SB0, SB, LB = R('50.16705'), R('83.61175'), R('11.9848')
SC0, SC, LC = R('188.595'), R('314.325'), R('19.518')
RB, N2 = 2*eps*(SB+LB/(10*W)), eps**2*(SB+LB/W)
OLD = R('2.28')*ELL*R('1.44')*(1+eps)**2*LB


def root(x, up):
    n = 10**36
    a = isqrt(x*n*n//1)
    return R(a+(up and a*a != x*n*n), n)


def rounded(x, up=False, places=9):
    scale = 10**places
    return R(-(-x*scale//1) if up else x*scale//1, scale)


def fmt(x, up=False):
    a = int(rounded(x, up)*10**9)
    b, c = divmod(abs(a), 10**9)
    return ('-' if a < 0 else '')+f'{b}.{c:09}'


def scenario(j, up=True, entry=None):
    assert j in (0, 1, 2, 4)
    r = j*(R('.2')+5*(h/2+j*R('.005')))
    xi = j*(R('.0001')+V*R('.010'))
    g = j*R('.03')
    E = R(j, 10)
    if entry is not None:
        E = entry
    eb = root(2*E*SB, up)
    p = RB+N2+2*E+eb+root(8*E*N2, up)
    return r, xi, (1-g, 1+g), p, (SB0-R('1.2')*LB-RB-eb, SB+RB+eb)


class Design:
    def __init__(self, spec):
        wait, parts, tail = spec
        self.wait, self.tail = R(wait), R(tail)
        self.parts = [(R(t), R(d)) for t, d in parts]
        assert self.wait >= 0 and self.tail >= 0
        # Same clock, including the tail. Do not count it toward the read.
        self.z = z = sum(d for t, d in self.parts)
        self.T = T = 30+self.wait+sum(t for t, d in self.parts)
        assert 0 < z <= 1 and T+self.tail <= 90 and self.wait % h == 0
        self.M = R()
        self.v = [R()] * int((30+self.wait)/h)
        for t, d in self.parts:
            assert t > 0 and d > 0 and t % h == 0
            self.v.extend([d/t]*int(t/h))
        assert len(self.v) == T/h
        self.M = sum(h*v*(5+h*(i+R(1, 2))) for i, v in enumerate(self.v))
        self.tv = sum(abs(v-u) for u, v in pairwise([*self.v, R()]))
        self.command = self.v.copy()
        if self.tail:
            assert z < 1 and self.tail % h == 0
            self.command += [(1-z)/self.tail]*int(self.tail/h)
        self.command += [R()] * (360-len(self.command))
        self.travel = 1+h*sum(self.command)
        self.changes = sum(u != v for u, v in pairwise([*self.command, 0]))
        assert self.travel <= 2 and max(self.command) <= V
        assert 480+len(self.command) == 840
        self.U = 1-z/2-ELL*P
        self.rv = eps*(2*SC+LC*self.tv/(W*z))
        self.direct = sum(v*v for v in self.v)*h/(W*z)
        self.cinf = self.direct+ELL*A+(self.v[120]/(W*z))**2/(4*ELL)

    def i(self, C):
        return self.U*SC0-C*LC-OLD-SB-RB-self.rv

    def bounds(self, j, low, high, *, r_override=None, entry=None):
        z = self.z
        r, xi, gains, _, _ = scenario(j)
        if r_override is not None:
            r = r_override
        # Propagate all endpoints, including negative thresholds, before rounding.
        slope, m, k = R(j, 100), R(j, 10), 2*j
        dP = (slope*(self.M+(2*self.T+5)*eps)+r*(min(1, z+20*eps)+z+eps)
              +m*(V*V/2+V*(z+eps)/5)+R(j, 10))
        dI = slope*self.M/z+2*r+m*V*(self.tv/z+R(1, 5))
        values = []
        for up, C in product((False, True), (low, high)):
            _, _, _, p, B = scenario(j, up, entry)
            D = (R(j, 2)+dP+max((p+b)/2-z*b for b in B))/z
            H = max((D+k)/g for g in gains)
            L = min((self.i(C)-dI)/g for g in gains)
            Kcrit = min(g*L-D for g in gains)
            assert (Kcrit > k) == (H < L)
            values.append((H, L, L-H, Kcrit))
        result = {n: (min(t), max(t)) for n, t in zip(
            ('H', 'L', 'G', 'Kcrit'), zip(*values), strict=True)}
        return result, dict(dP=dP, dI=dI, Rv=self.rv, k=R(k))
