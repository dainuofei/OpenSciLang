"""Independent UD1 spectral check. Causal propagation and local Taylor inequalities."""
from collections import defaultdict
from fractions import Fraction as R
from functools import cache
from math import comb

ELL, A, P = R(14, 100), R(184, 100), R(153, 1000)
W = R(1, 100)


@cache
def decay(t):
    """Rational enclosure of exp(-t) for t >= 0 via reciprocal and squaring."""
    assert t >= 0
    if t == 0:
        return R(1), R(1)
    # Reduce into (0,1]. Bound the positive Taylor tail by a geometric series.
    k = 0
    while t > 1:
        t /= 2
        k += 1
    s = term = R(1)
    for n in range(1, 23):
        term *= t/n
        s += term
    scale = 10**27
    a, b = scale/(s+term*t/23/(1-t/24)), scale/s
    lo, hi = a//1, -(-b//1)
    for _ in range(k):
        lo, hi = lo*lo//scale, -(-hi*hi//scale)
    return R(lo, scale), R(hi, scale)


def build(wait, parts, C):
    """P(x) = x²(A+Px)[(1+x²) f(x) - U + C x]. No jump autocorrelations."""
    z = sum(d for t, d in parts)
    start = wait*W
    h = defaultdict(R)
    j = defaultdict(R)
    q = {}  # x times the retarded extension, key is lag in omega-time
    visc = R()
    for duration, amount in parts:
        tau = duration*W
        b = amount/tau
        visc += b*amount/z
        h[start] += b/z
        h[start+tau] -= b/z
        q[0] = q.get(0, R())-b
        for lag, coeff in q.items():
            j[lag] += b*coeff/z
            j[lag+tau] -= b*coeff/z
        q = {lag+tau: coeff for lag, coeff in q.items()}
        q[0] = b
        start += tau
    # h=xH; x²J = visc*x + j. The permanent mode anchors the intercept.
    U = 1-z/2-ELL*P
    inner = defaultdict(R)
    inner[0, 2] -= ELL*A*P+P*visc
    inner[0, 1] -= A*visc
    for k, coef in j.items():
        inner[k, 0] -= A*coef
        inner[k, 1] -= P*coef
    for k, a in h.items():
        inner[k, 1] += A*a
        for l, b in h.items():
            inner[k+l, 1] += (1-A)*a*b/(4*ELL)
            inner[k+l, 2] -= P*a*b/(4*ELL)
    out = defaultdict(R)
    out[0, 2] -= U*A
    out[0, 3] += C*A-U*P
    out[0, 4] += C*P
    for (k, n), coeff in inner.items():
        out[k, n] += coeff
        out[k, n+2] += coeff
    infimum = visc+ELL*A+h[0]**2/(4*ELL)
    assert out[0, 4] == P*(C-infimum)
    return {key: c for key, c in out.items() if c}, visc, infimum


def point_upper(poly, x):
    return sum(c*x**n*decay(k*x)[c > 0] for (k, n), c in poly.items())


def tail(poly, M):
    """Lower bound on P(x)/x³ for x >= M, omitting positive decaying terms."""
    floor = R()
    for (k, n), c in poly.items():
        if k == 0:
            if n == 4:
                assert c > 0
            if n >= 3 or c < 0:
                floor += c*M**(n-3)
        elif c < 0:
            assert k*M >= n-3
            floor += c*M**(n-3)*decay(k*M)[1]
    return floor


@cache
def series(k):
    terms = [R(1)]
    for i in range(1, 13):
        terms.append(-k*terms[-1]/i)
    return terms


def positive_box(poly, L, width):
    # Lower polynomial in w=x-L. Use degree 11 for positive terms, 12 for negatives.
    # Expand x^n first; w and all binomial multipliers are nonnegative.
    coeff = [R()] * 17
    for (k, n), c in poly.items():
        e = decay(k*L)
        for i, value in enumerate(series(k)[:12 if c > 0 else 13]):
            if not value:
                continue
            weight = c*value*e[c*value < 0]
            for j in range(n+1):
                coeff[i+j] += weight*comb(n, j)*L**(n-j)
    if not L:
        assert coeff[:3] == [0]*3
        coeff = coeff[3:]  # x=0 by continuation
    lo = R()
    for c in reversed(coeff):
        lo = c+min(0, lo*width)
    return lo > 0


def certify(wait, parts, C):
    poly, direct, high_rate = build(wait, parts, C)
    assert C >= high_rate >= direct
    M = R(256)
    assert tail(poly, M) > 0
    todo = [(R(), R(1))]
    while todo[-1][1] < M:
        a = todo[-1][1]
        todo.append((a, 2*a))
    boxes = 0
    while todo:
        l, r = todo.pop()
        if positive_box(poly, l, r-l):
            boxes += 1
        else:
            assert r-l > R(1, 2**32), (l, r, C)
            mid = (l+r)/2
            todo.extend([(l, mid), (mid, r)])
    return direct, high_rate, boxes
