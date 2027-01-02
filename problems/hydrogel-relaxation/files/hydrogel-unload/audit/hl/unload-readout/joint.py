"""One possible displacement path in the effective-time relaxation of UD1.

Every accepted path is replayed with rational arithmetic. A construction
failure is not in general a proof of physical impossibility. Never use the
constructed path or its endpoint bands in the registered work calculation.
"""
from dataclasses import dataclass, replace
from fractions import Fraction as R
from math import isqrt

from ud1 import H, TR, D


def clip(x, a, b):
    return min(b, max(a, x))


def quadratic_min(u, slope, h, g, a, b):
    """Minimize (u+slope*s)^2 - g^2*s*(h-s) on [a,b], including equality."""
    q = slope*slope+g*g
    s = clip((g*g*h-2*u*slope)/(2*q), a, b) if q else a
    return s, (u+slope*s)**2-g*g*s*(h-s)


def rms_conflict(xbox, ybox, band, a, b, g):
    """Outer test only. Even the best chord on an entire exposure may fail."""
    for side, m, x, y in (('above', band[0], xbox[1], ybox[1]),
                          ('below', -band[1], -xbox[0], -ybox[0])):
        u, slope = m-x, (x-y)/H
        if min(u+slope*a, u+slope*b) <= 0:
            continue
        s, excess = quadratic_min(u, slope, H, g, a, b)
        if excess > 0:
            return dict(side=side, local_support_s=[a,b], g_per_s=g,
                        start_u=xbox, end_u=ybox, measured_band=band,
                        minimizing_s=s, squared_excess=excess)
    return None


@dataclass(frozen=True)
class Link:
    """One sample in a linear corridor, time relative to the segment's start."""
    i: int
    h: R
    a: R
    b: R
    measured: tuple
    lower: tuple  # (value at 0, slope) for each affine lower constraint
    upper: tuple
    g: R | None

    def reversed(self):
        def flip(lines):
            return tuple((x+m*self.h, -m) for x,m in lines)
        return Link(self.i, self.h, self.h-self.b, self.h-self.a, self.measured,
                    flip(self.lower), flip(self.upper), self.g)


def restrict(a, b, lines, level):
    """Keep times at which every given affine upper bound can reach level."""
    for x, m in lines:
        if m > 0:
            a = max(a, (level-x)/m)
        elif m < 0:
            b = min(b, (level-x)/m)
        elif x < level:
            return None
    return (a,b) if a <= b else None


def hit(link, x, y, v):
    """Witness on a fixed chord or a single two-slope detour. Return (s,z)."""
    h, a, b = link.h, link.a, link.b
    if abs(x-y) > v*h:
        return None
    slope = (y-x)/h
    lo, hi = link.measured
    first, last = x+slope*a, x+slope*b
    if min(first,last) <= hi and max(first,last) >= lo:
        z = clip(first, lo, hi)
        return ((z-x)/slope if slope else a), z
    z = lo if max(first,last) < lo else hi
    if v:
        a = max(a, abs(z-x)/v)
        b = min(b, h-abs(z-y)/v)
    elif z != x or z != y:
        return None
    upper = restrict(a, b, link.upper, z)
    if upper is None:
        return None
    lower = restrict(*upper, ((-c,-m) for c,m in link.lower), -z)
    if lower is None:
        return None
    if link.g is None:
        return sum(lower)/2, z
    s, excess = quadratic_min(z-x, -slope, h, link.g, *lower)
    return (s,z) if excess <= 0 else None


def side_limit(link, x, target, upper, v):
    """Lower end bound for a sample >= target, with maximum start x.

    At time s the largest reachable sample is the minimum of the tube,
    x+v*s, y+v*(h-s), and (if g is supplied) chord(x,y)+g*sqrt(s*(h-s)).
    If x must first be clipped to y+v*h, the y+v*(h-s) term already
    enforces that clipping. Negation gives the upper end bound.
    """
    h, g = link.h, link.g
    window = restrict(link.a, link.b, (*upper,(x,v)), target)
    if window is None:
        return None
    a, b = window
    if g is None:
        return target-v*(h-a)
    d = target-x
    if not g:
        s = b if d > 0 else a
        return max(target-v*(h-s), x+d*h/s) if s else target-v*h
    # With w=sqrt((h-s)/s), the RMS bound is target+d*w^2-g*h*w.
    # Its minimum is at a, or at the clipped quadratic vertex for d>0.
    # The speed bound is increasing in s. Only their crossing may intervene.
    s = a if d <= 0 else clip(h/(1+(g*h/(2*d))**2), a, b)

    def speed_dominates(t):
        gap = d+v*t
        return gap <= 0 or gap*gap*(h-t) <= g*g*h*h*t

    if speed_dominates(a):
        s = a
    elif speed_dominates(s) and s > a:
        left = a
        for _ in range(96):
            mid = (left+s)/2
            if speed_dominates(mid):
                s = mid
            else:
                left = mid
    speed = target-v*(h-s)
    if not s or speed_dominates(s):
        return speed
    rad = g*g*s*(h-s)
    # A smaller deviation allowance gives an INNER candidate band. Never
    # decide on a rounded residual. The eventual witness is checked exactly.
    numer, denom = isqrt(rad.numerator), isqrt(rad.denominator)
    if numer*numer == rad.numerator and denom*denom == rad.denominator:
        root = R(numer, denom)
    else:
        scale = 10**60
        root = R(isqrt(rad*scale**2//1), scale)
    return max(speed, x+(d-root)*h/s)


def extend(link, start, end, v):
    """Propagate one band of reachable common endpoints (not the K boxes)."""
    lo, hi = start
    a = side_limit(link, hi, link.measured[0], link.upper, v)
    b = side_limit(link, -lo, -link.measured[1], [(-x,-m) for x,m in link.lower], v)
    if a is None or b is None:
        return None
    left = max(end[0], lo-v*link.h, a)
    right = min(end[1], hi+v*link.h, -b)
    # Keep gratuitous denominator growth out of a long witness search.
    # Only move inward and retain exact narrow or singleton intervals.
    if max(left.denominator, right.denominator).bit_length() > 256:
        scale = 10**60
        low = -(-left*scale//1)
        high = right*scale//1
        if low < high:
            left, right = R(low,scale), R(high,scale)
    return (left,right) if left <= right else None


def links(p, u, txs, clocks, limits, error, rms):
    """Split cell 0 so each link contains one ordered exposure. No split after TR."""
    tube, cone = limits['tube'], limits['last_cone_per_s']
    rho = clocks['position_radius_s']
    for i, (x,t) in enumerate(zip(u,txs,strict=True)):
        k = max(i-1,0)
        h = H/2 if i < 2 else H
        shift = H/2 if i == 1 else R()
        t0 = (k-TR)*H+shift
        slope = -p.steps[k]/H
        ref = p.u[k]+slope*shift
        lower, upper = [(ref-tube,slope)], [(ref+tube,slope)]
        if TR-4 <= k < TR:
            lower.append((1+t0*cone,cone))
            upper.append((1-t0*cone,-cone))
        y = ref+slope*h
        cap = min(tube, -cone*(t0+h)) if TR-4 <= i <= TR else tube
        yield (Link(i,h,t-t0-rho,t-t0+rho,(x-error,x+error),tuple(lower),tuple(upper),
                    rms.get(k)), y, (y-cap,y+cap))


def verify(link, x, y, s, z, v):
    """Check the piecewise-linear witness directly, including zero-length pieces."""
    h = link.h
    if not (link.a <= s <= link.b and link.measured[0] <= z <= link.measured[1]):
        return False
    if abs(z-x) > v*s or abs(y-z) > v*(h-s):
        return False
    for t, value in ((R(),x),(s,z),(h,y)):
        if any(value < c+m*t for c,m in link.lower) or any(value > c+m*t for c,m in link.upper):
            return False
    if link.g is not None and 0 < s < h:
        integral = (z-x)**2/s+(y-z)**2/(h-s)
        if integral-(y-x)**2/h > h*link.g**2:
            return False
    return True


def witness(chain, v, limits, policy, forward=False):
    """Select one position at each shared knot and repay every excursion in TV."""
    current = R() if forward else clip(limits['final'], *chain[-1][3])
    totals = dict(tv_all=R(), tv_clamp=R(), tv_d_to_T=R())
    detours, points = 0, []
    for link, allowed, ref, _ in (chain if forward else reversed(chain)):
        if allowed[0] == allowed[1]:
            chosen = allowed[0]
        else:
            direction = link if forward else link.reversed()
            possible = extend(direction, (current,current), allowed, v)
            if possible is None:
                return None
            chosen = clip(ref if policy == 'reference' else current, *possible)
        x,y = (current,chosen) if forward else (chosen,current)
        sample = hit(link, x, y, v)
        if (link.i == TR and y != 1) or sample is None or not verify(link, x, y, *sample, v):
            return None
        s, z = sample
        if limits['show']:
            t0 = (link.i-TR)*H-link.h if link.i else -TR*H
            points.append((link.i,t0,x,t0+s,z,t0+link.h,y))
        detours += (z-x)*link.h != (y-x)*s
        change = abs(z-x)+abs(y-z)
        totals['tv_all'] += change
        if TR < link.i <= D:
            totals['tv_clamp'] += change
        if D < link.i <= limits['stop']:
            totals['tv_d_to_T'] += change
        current = chosen
    if (not forward and current != 0) or any(val > limits[k] for k,val in totals.items()):
        return None
    report = dict(direction='forward' if forward else 'backward', policy=policy,
                  checked_exposures=len(chain), nonaffine_links=detours, tv=totals)
    if limits['show']:
        report['points'] = points if forward else points[::-1]
    return report


def propagate(cells, v, limits, mode):
    """Try simple sufficient witnesses first. Only the last pass uses all slack."""
    chain, prior, prev_ref = [], (R(),R()), R()
    for link, ref, band in cells:
        if mode == 'affine':
            link = replace(link, g=R())
        end = (ref,ref) if mode == 'nominal_nodes' else extend(link, prior, band, v)
        if end is None:
            return None, link.i
        chain.append((link, prior, prev_ref, end))
        prior, prev_ref = end, ref
    if mode == 'nominal_nodes':
        result = witness(chain, v, limits, 'reference')
        return (dict(mode=mode, **result) if result else None), None
    # Measurements close to the right knot constrain that knot much better.
    # Propagate suffix viability first, then select from the known starting point.
    suffix, future, target = [], chain[-1][3], limits['final']
    for link, prev, ref, _ in reversed(chain):
        suffix.append((link, future, target, None))
        future = extend(link.reversed(), future, prev, v)
        if future is None:
            break
        target = ref
    else:
        suffix.reverse()
        for policy in ('reference','nearest'):
            result = witness(suffix, v, limits, policy, True)
            if result is not None:
                return dict(mode=mode, **result), None
    for policy in ('reference','nearest'):
        result = witness(chain, v, limits, policy)
        if result is not None:
            return dict(mode=mode, **result), None
    return None, None


def check(p, u, txs, clocks, limits, error, blocks, reasons, show=False):
    rms = {k:b['g_per_s'] for b in blocks for k in range(b['start'],b['stop'])}
    v = limits['speed_per_s']
    motion = dict(limits, stop=p.stop, final=p.u[-1], show=show)
    cells = list(links(p,u,txs,clocks,limits,error,rms))
    outer = (R(),R())
    for link, ref, band in cells:
        if not 0 <= link.a <= link.b <= link.h:
            reasons.append(f'path.joint_support[{link.i}]')
            return dict(verified=False)
        if link.g is not None:
            conflict = rms_conflict(outer, band, link.measured, link.a, link.b, link.g)
            if conflict:
                reasons.append(f'path.rms_unreachable[{link.i-1},{link.i}]')
                return dict(verified=False, cell=link.i-1, position=link.i, rms_check=conflict)
        # Only guaranteed outer information is allowed in a contradiction proof.
        lag = v*(link.h-link.a)
        outer = max(band[0],link.measured[0]-lag), min(band[1],link.measured[1]+lag)
    for mode in ('nominal_nodes','affine','full'):
        result, failed = propagate(cells, v, motion, mode)
        if result is not None:
            return dict(verified=True, scope='EFFECTIVE_TIMES_ONLY', rms_cells=len(rms), **result)
    if failed is not None:
        reasons.append(f'path.joint_unresolved[{failed}]')
        return dict(verified=False, position=failed)
    reasons.append('path.no_verified_common_witness')
    return dict(verified=False)
