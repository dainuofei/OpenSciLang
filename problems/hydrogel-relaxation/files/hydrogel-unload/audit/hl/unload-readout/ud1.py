"""UD1 arithmetic. All reports, bounds and inequalities use exact rationals."""
from csv import DictReader
from fractions import Fraction as R
from hashlib import sha256
from itertools import combinations, pairwise, product
from math import isqrt
from pathlib import Path
import json

HERE = Path(__file__).resolve().parent
QDIR, FDIR = HERE.parent/'unload-design', HERE.parent/'unload-design-forecast'
EDIR = HERE.parents[2]/'verification/reviews/hl/unload-design'
E_SHA = 'bc7c6a6bdc22b0cfc2c28c0619aa032e1cd729937ef26f1d46c789b3a7fafe74'
H, V, EPS = R(1, 4), R(1, 10), R(1, 1000)
TR, D = 480, 600
PI_REPORT = R('3.14159265358979323846264338327950288419716939937510')


def pinned(path, digest):
    buf = path.read_bytes().replace(b'\r\n', b'\n')
    if sha256(buf).hexdigest() != digest:
        raise ValueError('UD1 digest mismatch: '+path.name)
    return buf


def frozen():
    e = json.loads(pinned(EDIR/'E.local.json', E_SHA))
    q = json.loads(pinned(QDIR/'q.local.json', e['Q']['sha256_lf']))['Q']
    f = json.loads(pinned(FDIR/'F.local.json', e['F']['sha256_lf']))['F']
    digest = f['files_sha256_lf']['forecast.csv']
    table = pinned(FDIR/'forecast.csv', digest).decode('ascii').splitlines()
    rows = {(x['program'], int(x['j'])): x for x in DictReader(table)}
    refs = dict(E=E_SHA, Q=e['Q']['sha256_lf'], F=e['F']['sha256_lf'], forecast=digest)
    return q, rows, refs


class Profile:
    """Indices are absolute, with cell 480 beginning at the actual trigger."""
    def __init__(self, spec):
        wait, parts, tail = spec
        self.start = D+int(R(wait)/H)
        steps = [R('-0.025')]*40 + [R()]*(self.start-40)
        for seconds, drop in parts:
            n = int(R(seconds)/H)
            steps.extend([R(drop)/n]*n)
        self.stop = len(steps)
        self.z = sum(steps[TR:])
        if tail:
            n = int(R(tail)/H)
            steps.extend([(1-self.z)/n]*n)
        self.u = [R()]
        self.steps = steps + [R()]*(840-len(steps))
        for v in self.steps:
            self.u.append(self.u[-1]-v)
        v = [x/H for x in steps[TR:self.stop]]
        self.T = H*(self.stop-TR)
        self.tv = sum(abs(x-y) for x, y in pairwise([R(), *v, R()]))
        self.moment = H*sum(s*(5+H*i+H/2) for i, s in enumerate(v))
        self.VD = min(R(1), self.z+R('.02'))


def envelope(q, j, p, row):
    """B uses the same outward 10^-36 root as independent E. H,L come from F."""
    bounds = {key: R(x)*j for key, x in q['stress'].items()
              if key not in ('kind', 'j', 'primary_j', 'constant_zero')}
    g = bounds['gain_radius']
    a, w = bounds['alignment_s'], bounds['aperture_s']
    r = bounds['force_error_Pa']+bounds['signal_L_Pa_s']*(H/2+a+w/2)
    xi = bounds['position_error']+V*(2*a+w)
    box = q['models']
    boxes = {k: [R(x)*R(f) for f in box['box_factors']]
             for k, x in zip(('SB', 'LB', 'SC', 'LC'), box['SB_LB_SC_LC_Pa'], strict=True)}
    (lo, hi), loss = boxes['SB'], boxes['LB'][1]
    scale = 10**36
    rad = 2*bounds['P_entry_Pa']*hi*scale**2
    n = isqrt(rad//1)
    be = 2*EPS*(hi+loss/(10*R(box['omega_rad_s'])))+R(n+(n*n < rad), scale)
    B = [lo-R('1.2')*loss-be, hi+be]
    s, m = bounds['slope_Pa_s'], bounds['inertia_abs_Pa_s2']
    z, dstar = p.z, p.z+EPS
    dp = dict(drift=s*(p.moment+(2*p.T+5)*EPS), residual=r*p.VD,
              front_residual=r*dstar, kinetic=m*V*V/2, front_inertia=m*(V/5)*dstar,
              other_work=bounds['other_work_Pa'])
    di = dict(drift=s*p.moment/z, residual=r, front_residual=r,
              momentum=m*V*p.tv/z, front_inertia=m*V/5)
    if (not all(0 <= R(row[key])-sum(terms.values()) < R(1,10**9)
                for key, terms in [('dP_hi_Pa',dp), ('dI_hi_Pa',di)])
            or R(row['k_Pa']) != bounds['K_gate_Pa']):
        raise ValueError('profile and frozen metrology disagree')
    return dict(registered=bounds, gains=[1-g, 1+g], B_Pa=B, boxes_Pa=boxes,
                T_s=p.T, z=z, V_D=p.VD, V_v_per_s=p.tv, M0_s=p.moment,
                r_Pa=r, xi=xi, dP_Pa=dp, dI_Pa=di,
                H_Pa=R(row['H_hi_Pa']), L_Pa=R(row['L_lo_Pa']),
                k_Pa=R(row['k_Pa']), G_floor_Pa=R(row['G_lo_Pa']))


def minimum_tv(intervals):
    # Project the minimizing interval of the convex running cost onto the next box.
    a, b = intervals[0]
    tv = R()
    for x, y in intervals[1:]:
        if x > b:
            tv += x-b
            a = b = x
        elif y < a:
            tv += a-y
            a = b = y
        else:
            a, b = max(a, x), min(b, y)
    return tv


def signal_reach(y, centers, stop, radius, gain, error, L, show=False):
    """One continuous de-drifted signal on [-10,T]. All distances in force units.

    The reachable values at each right edge form an interval. Intersect the
    reading band at the earliest possible time, then spend the remaining
    Lipschitz allowance. A later hit cannot widen that right-edge interval.
    Shrinking an admissible signal and its errors to gain_low preserves L.
    """
    end, edges = None, []
    for i in range(440, stop):
        a, b = centers[i]-radius, centers[i]+radius
        lo, hi = gain*y[i]-error, gain*y[i]+error
        if end is None:
            x, y_max = lo, hi
            end = a
        available = L*(b-end)
        earliest = max(L*(a-end), lo-y_max, x-hi)
        if earliest > available:
            return dict(feasible=False, first_conflict=i, support_s=[a,b],
                        prior_edge_s=end, prior_reach_Pa=[x,y_max], required_Pa=[lo,hi],
                        deficit_Pa=earliest-available)
        remaining = available-earliest
        low_hit, high_hit = max(lo, x-earliest), min(hi, y_max+earliest)
        t = end+R(earliest)/L if L else a
        edges.append((i,t,low_hit,high_hit,x,y_max))
        x, y_max = low_hit-remaining, high_hit+remaining
        end = b

    # Select one time and one signal value per window, then independently
    # replay their inequalities (also when the optional detail is suppressed).
    right, points = x, []
    for i,t,low_hit,high_hit,prev_low,prev_high in reversed(edges):
        f = max(low_hit, min(high_hit, right))
        right = max(prev_low, min(prev_high, f))
        if abs(f-gain*y[i]) > error or abs(t-centers[i]) > radius:
            raise ValueError(f'cell.force_witness[{i}]')
        if points and (points[-1][1] < t or abs(points[-1][2]-f) > L*(points[-1][1]-t)):
            raise ValueError(f'cell.force_witness_continuity[{i}]')
        points.append((i,t,f))
    report = dict(feasible=True, scope='EFFECTIVE_TIMES_ONLY', gain=gain,
                  cells=stop-440, edge_s=end, edge_Pa=[x,y_max])
    if show:
        report['points'] = points[::-1]
    return report


def _minimum(lines, left, right, v):
    """min_s max_(m,b) (m*s+b) + v*s on a closed feasible time interval."""
    def value(s):
        return max(m*s+b for m,b in lines)+v*s
    if left == right or all(m >= -v for m,_ in lines):
        return value(left)
    # A declared speed may be lower than the nominal slope. Do not assume
    # the optimum is at an endpoint when affine pieces have opposite slopes.
    best = min(value(left), value(right))
    for (m,b), (n,c) in combinations(lines, 2):
        if m != n:
            s = (c-b)/(m-n)
            if left < s < right:
                best = min(best, value(s))
    return best


def _exposure(reach, v, window, measurement, reference, tube, cone):
    """Propagate a possible point inside a nonnegative normalized exposure.

    Local time s starts at the cell's left node. Prior positions can reach
    [A-v*s, B+v*s]. Hit the measurement band at one common time satisfying
    the whole corridor. Its feasible (s,x) set is convex. At any subsequent
    t the reachable interval is [min(x+v*s)-v*t, max(x-v*s)+v*t].
    """
    left, right = window
    a, b = reach
    m, ref = reference
    lower = [(-v, a), (m, ref-tube)]
    upper = [(v, b), (m, ref+tube)]
    if measurement is not None:
        lower.append((0, measurement[0]))
        upper.append((0, measurement[1]))
    if cone is not None:
        rate, t0 = cone
        lower.append((rate, 1+rate*t0))
        upper.append((-rate, 1-rate*t0))
    # Every lower line must lie below every upper line at the SAME s.
    for (m,b), (n,c) in product(lower, upper):
        if m == n:
            if b > c:
                return None
        elif m > n:
            right = min(right, (c-b)/(m-n))
        else:
            left = max(left, (c-b)/(m-n))
        if left > right:
            return None
    # For a failure diagnostic omit the current report and project x itself.
    shift = v if measurement is not None else R()
    return (_minimum(lower, left, right, shift),
            -_minimum([(-m,-b) for m,b in upper], left, right, shift))


def motion(p, u, txs, clocks, bound, point_error, reasons):
    """Necessary checks at actual exposures and target nodes, never used to shrink K."""
    xi, rho = clocks['xi_used'], clocks['position_radius_s']
    boxes = []
    for i, (x, ref) in enumerate(zip(u, p.u, strict=True)):
        cap = bound['tube']
        if TR-4 <= i <= TR:
            cap = min(cap, bound['last_cone_per_s']*(TR-i)*H)
        if i == 0:
            cap = R()
        lo, hi = max(ref-cap, x-xi), min(ref+cap, x+xi)
        if lo > hi:
            reasons.append(('tail' if i > p.stop else 'path')+f'.empty_node[{i}]')
            return {}
        boxes.append((lo, hi))
    # All knots, including the start of the last-second cone, are grid nodes.
    # The first sample goes inward. All others belong to the preceding cell.
    v = bound['speed_per_s']
    sequence, index = [boxes[0]], [0]
    for k in range(840):
        t0 = (k-TR)*H
        reach = boxes[k]
        cone = (bound['last_cone_per_s'], t0) if TR-4 <= k < TR else None
        previous = R()
        for i in ((0, 1) if k == 0 else (k+1,)):
            center = txs[i]-t0
            window = (center-rho, center+rho)
            if not previous <= window[0] <= window[1] <= H:
                reasons.append(f'path.position_support[{i}]')
                return {}
            previous = window[1]
            measured = (u[i]-point_error, u[i]+point_error)
            params = ((-p.steps[k]/H, p.u[k]), bound['tube'], cone)
            prior = reach
            reach = _exposure(prior, v, window, measured, *params)
            if reach is None:
                reasons.append(('tail' if i > p.stop else 'path')+f'.exposure[{i}]')
                possible = _exposure(prior, v, window, None, *params)
                band = None if possible is None else [possible[0]-point_error, possible[1]+point_error]
                return dict(position_conflict=dict(index=i, support_s=[txs[i]-rho, txs[i]+rho],
                            report_u=u[i], point_error=point_error, prefix_report_band=band))
            sequence.append(measured)
        a, b = boxes[k+1]
        lo, hi = max(a, reach[0]-v*H), min(b, reach[1]+v*H)
        if lo > hi:
            reasons.append(('tail' if k+1 > p.stop else 'path')+f'.speed[{k+1}]')
            return {}
        boxes[k+1] = (lo, hi)
        index.append(len(sequence))
        sequence.append(boxes[k+1])
    tv = {key: minimum_tv(sequence[index[i]:index[j]+1]) for key, i, j in
          [('tv_all', 0, 840), ('tv_clamp', TR, D), ('tv_d_to_T', D, p.stop)]}
    for key, lower in tv.items():
        if lower > bound[key]:
            reasons.append('motion.contradiction.'+key)
    return dict(necessary_tv_floor=tv, final_u=boxes[-1], cutoff_u=boxes[p.stop],
                final_target=p.u[-1], final_report=u[-1], cutoff_report=u[p.stop])


def qboxes(p, u, xi):
    # Deliberately use the registered guard even if calibration is tighter.
    result = [(R(), R())]
    for i in range(TR+1, p.stop+1):
        x = u[i]-p.u[i]
        result.append((max(-EPS, x-xi), min(EPS, x+xi)))
    return result


def integral(p, ranges, boxes, limits, reasons):
    """Whole-cell means. Each half-open block pays its own covariance."""
    cursor = TR
    mean = work = cov = R()
    for block in ranges:
        a, b = block['start'], block['stop']
        if a != cursor or not a < b <= p.stop:
            raise ValueError('integral.blocks must partition [480,cutoff)')
        bi, fi, gi = block['b_Pa'], block['f_Pa'], block['g_per_s']
        for i in range(a, b):
            left, right = boxes[i-TR:i-TR+2]
            dd = p.steps[i]
            high = max(abs(dd+left[0]-right[1]), abs(dd+left[1]-right[0]))
            mean += bi*dd
            work += bi*high
            cov += H*fi*gi
        cursor = b
    if cursor != p.stop:
        raise ValueError('integral.blocks incomplete')
    c_mean, c_work = limits['r_Pa']*p.z, limits['r_Pa']*p.VD
    if mean > c_mean:
        reasons.append('integral.mean')
    if work+cov > c_work:
        reasons.append('integral.work_with_covariance')
    return dict(weighted_mean_Pa=mean, mean_cap_Pa=c_mean, work_mean_Pa=work,
                covariance_Pa=cov, work_plus_covariance_Pa=work+cov, work_cap_Pa=c_work)


def reports(p, y, u, joules_per_Pa):
    front = sum(y[440:TR])/40
    a = [v-front for v in y[TR:p.stop]]
    Y = sum(v*d for v, d in zip(a, p.steps[TR:p.stop], strict=True))/p.z
    work = {}
    for name, i, j in [('clamp', TR, D), ('wait', D, p.start), ('ramp', p.start, p.stop),
                       ('trigger_to_cutoff', TR, p.stop)]:
        raw = sum((y[t]*(u[t]-u[t+1]) for t in range(i, j)), R())
        work[name] = dict(start_s=H*(i-TR), end_s=H*(j-TR), delta_D=u[i]-u[j],
                          signed_Pa=raw, signed_J=raw*joules_per_Pa,
                          centered_Pa=raw-front*(u[i]-u[j]))
    return dict(Bhat_Pa=front, Y_Pa=Y, discrete_work_only=work), a


def support(p, a, Y, boxes, limits):
    """Two-sided W enclosure from the same linear form as the one-sided K."""
    corners = []
    for gain, B in product(limits['gains'], limits['B_Pa']):
        coefs = [gain*(x-y) for x, y in pairwise(a)]+[gain*a[-1]+B]
        lower = upper = R()
        for c, (x, y) in zip(coefs, boxes[1:], strict=True):
            lower += c*(x if c >= 0 else y)
            upper += c*(y if c >= 0 else x)
        base = p.z*(gain*Y+B)
        corners.append(dict(gain=gain, B_Pa=B, K_upper_Pa=upper/p.z,
                            lower_Pa=base-upper, upper_Pa=base-lower))
    dp = sum(limits['dP_Pa'].values())
    return dict(corners_before_dP=corners, K_Pa=max(c['K_upper_Pa'] for c in corners),
                W_model_outer_Pa=[min(c['lower_Pa'] for c in corners)-dp,
                                  max(c['upper_Pa'] for c in corners)+dp])


def verdict(Y, K, limits, reasons):
    if K > limits['k_Pa']:
        reasons.append('K_above_registered_limit')
    if reasons:
        return 'HOLD'
    reject_p, reject_i = Y > limits['H_Pa'], Y < limits['L_Pa']
    return {(False, False): 'RETAIN_BOTH', (True, True): 'EXCLUDE_BOTH',
            (True, False): 'EXCLUDE_P', (False, True): 'EXCLUDE_I'}[reject_p, reject_i]
