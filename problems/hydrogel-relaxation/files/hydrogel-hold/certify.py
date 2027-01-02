"""WT1-R/E. Exact rational intervals, cubic Bernstein covers and shared-input bounds."""
from dataclasses import dataclass
from fractions import Fraction as Q
from functools import lru_cache
from math import isqrt


def require(test, context):
    if not test:
        raise ValueError(context)


@dataclass(frozen=True)
class Interval:
    lo: Q
    hi: Q

    def __post_init__(self):
        require(self.lo <= self.hi, 'empty interval')

    def __add__(self, v):
        if isinstance(v, Interval):
            return Interval(self.lo + v.lo, self.hi + v.hi)
        return Interval(self.lo + v, self.hi + v)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, v):
        return self + (-v)

    def __rsub__(self, v):
        return -self + v

    def __mul__(self, v):
        if isinstance(v, Interval):
            p = [x*y for x in (self.lo, self.hi) for y in (v.lo, v.hi)]
            return Interval(min(p), max(p))
        a, b = self.lo*v, self.hi*v
        return Interval(min(a, b), max(a, b))

    __rmul__ = __mul__

    def size(self):
        return max(abs(self.lo), abs(self.hi))

    def minimum_abs(self):
        return max(0, self.lo, -self.hi)


def exact(x):
    return Interval(Q(x), Q(x))


def ceil(x):
    return -((-x.numerator)//x.denominator)


def upper_root(x):
    scale = 10**24
    n = ceil(x*scale**2)
    return Q(isqrt(n-1)+1 if n else 0, scale)


U = 10**70


@lru_cache(30000)
def decay(x):
    """Enclose exp(-x) by directed integer Taylor steps and 14 squarings."""
    require(x >= 0, 'negative time or rate')
    if x == 0:
        return exact(1)
    if x >= 200:
        require(5**200 > 2**200*U, 'exp tail')
        return Interval(Q(0), Q(1, U))
    t = Q(x)/16384
    a, b = t.numerator, t.denominator
    low = high = dl = dh = U
    for k in range(1, 29):
        dl = (dl*a)//(b*k)
        dh = -((-dh*a)//(b*k))
        if k % 2:
            low -= dh
            high -= dl
        else:
            if k < 28:                   # lower uses the odd sum through 27
                low += dl
            high += dh
    require(0 < low <= high, 'Taylor sign')
    for _ in range(14):
        low = low*low//U
        high = -((-high*high)//U)
    return Interval(Q(low, U), Q(high, U))


@lru_cache(30000)
def kernel(r, t):
    if not r:
        return exact(1)
    return (decay(r*t)-decay(r*(t+1)))*(Q(1)/r)


def signed_terms(x, w, sign, windows):
    """Majorize sign*d only, before the unknown signed initial condition."""
    terms = [(Q(1000), Q(sign))]
    for t, wi in zip(x, w, strict=True):
        a = -sign*wi
        if not a:
            continue
        if not windows:
            terms.append((t, a))
        elif a < 0:
            terms.append((t+Q(1, 20), a))
        else:
            terms.extend([(t-Q(11, 20), a/2), (t+Q(9, 20), a/2)])
    return tuple(terms)


@lru_cache(30000)
def value(terms, r):
    return sum((kernel(r, t)*a for t, a in terms), exact(0))


def cubic(terms, l, h):
    """Upper bound from the four Bernstein coefficients and a fourth derivative."""
    f, g, j, k = [value(terms, l+(h-l)*i/3) for i in range(4)]
    b1 = (54*g.hi - 27*j.lo - 15*f.lo + 6*k.hi)/18
    b2 = (54*j.hi - 27*g.lo - 15*k.lo + 6*f.hi)/18
    derivative = sum(abs(a)*(t+1)**4*decay(l*t).hi for t, a in terms)
    # |u(u-1)| <= 1/4, |u-1/3| and |u-2/3| <= 2/3, remainder /4!
    return max(f.hi, b1, b2, k.hi) + derivative*(h-l)**4/216


def tail(terms):
    return sum(abs(a)*decay(3*t).hi for t, a in terms)


def partition(accept):
    pending = [(Q(0), Q(3), 0)]
    count = 0
    while pending:
        l, h, depth = pending.pop()
        if accept(l, h):
            count += 1
            continue
        require(depth < 52, ('uncovered', float(l), float(h)))
        mid = (l+h)/2
        pending.extend(((l, mid, depth+1), (mid, h, depth+1)))
    return count


@lru_cache(None)
def enclose(terms):
    """Independent supremum bracket. No reference samples or F caps in stopping test."""
    floor = Q(0)
    top = tail(terms)
    scale = 10**17

    def accept(l, h):
        nonlocal floor, top
        bound = cubic(terms, l, h)
        floor = max(floor, value(terms, l).lo, value(terms, h).lo)
        if bound > floor + Q(1, scale):
            return False
        top = max(top, bound)
        return True

    count = partition(accept)
    require(0 <= top-floor <= Q(1, scale), 'supremum bracket')
    return Q(ceil(top*scale), scale), count


def material(p, n, S, B, P=None):
    """Maximize z + sqrt(B*((p-n)z + p*n*S)), z = integral d."""
    if n > p and B*(n-p)**2 > 4*S*p*p:
        bound = S*p*n/(n-p)+B*(n-p)/4
    else:
        bound = p*(S+upper_root(B*S))
    if P is not None:
        bound = min(bound, S*p+((p+n)*upper_root(B*S)+abs(p-n)*P)/2)
    return bound


def drift(x, w, radius=Q(1, 20)):
    """Exact maximum over the 32 extreme centroid vectors, tail sums via prefixes."""
    require(len(w) == len(x) == 5 and sum(w) == 1, 'constant not cancelled')
    W = [abs(1-sum(w[:i])) for i in range(5)]
    def gain(mask):
        a = [Q(0)]+[t+(1 if mask >> i & 1 else -1)*radius for i, t in enumerate(x)]
        require(all(l < h for l, h in zip(a, a[1:])), 'clock order')
        return sum(z*(h-l) for l, h, z in zip(a, a[1:], W))
    return max(map(gain, range(32)))


def memory(l, h, x, w):
    """Upper L1 gain of the past-input part alone, uniformly over ordered supports."""
    a = [-wi for wi in w]+[Q(1)]
    band = Q(11, 20)
    t = [Q(-1), *x, Q(1000)]
    rad = [0]+[band]*5+[0]
    A = exact(1)
    g = Q(0)
    for j in reversed(range(6)):
        dt = t[j+1]-t[j]
        margin = rad[j]+rad[j+1]
        require(dt > margin, 'order of supports')
        decay_range = Interval(decay(h*(dt+margin)).lo, decay(l*(dt-margin)).hi)
        g += (1-decay_range.lo)*A.size()
        if j:
            A = a[j-1]+decay_range*A
    return min(g, sum(map(abs, a)))


def shared(x, w, b, S, lambdas, goal):
    """Certify a new post hoc affine rule, including nonzero entrance and control."""
    G = sum(map(abs, w))
    terms = [signed_terms(x, w, s, True) for s in (1, -1)]
    common = Q(4, 5)*G + Q(1, 5) + drift(x, w)/1000 + Q(1155, 10000)*(1+G)

    def price(p, n, g):
        require(p >= -n, 'signed envelope')
        costs = []
        for s, lam in zip((1, -1), lambdas, strict=True):
            require(lam > 0, 'energy multiplier')
            v = max(s*d+d*d/(4*lam) for d in (-n, p))
            costs.append(-s*b+10*lam+S*max(0, v+g/10000))
        return common+max(costs)

    peak = price(*(tail(t) for t in terms), 1+G)
    require(peak <= goal, 'large rates')

    def accept(l, h):
        nonlocal peak
        cost = price(*(cubic(t, l, h) for t in terms), memory(l, h, x, w))
        if cost > goal:
            return False
        peak = max(peak, cost)
        return True

    count = partition(accept)
    require(peak <= goal < 10, 'insufficient margin')
    return count, Q(ceil(peak*10**9), 10**9)
