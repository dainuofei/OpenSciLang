"""Offline UD1 readout. No model labels, fitting, file discovery or clock recovery."""
import argparse
import csv
from fractions import Fraction as R
from hashlib import sha256
import io
import json
from pathlib import Path
import re
import sys

if __name__ == '__main__':
    sys.path.insert(0, str(Path(__file__).resolve().parent))
import ud1 as calc
import joint

VERSION = 'UD1-readout/1'
REVISION = '1.2'
EVIDENCE = (
    'registered_plan_and_copies', 'same_specimen_and_history', 'physical_trigger_and_clock',
    'exposure_and_filter_support', 'signed_material_port_and_geometry', 'linear_no_slip_temperature',
    'zero_and_signed_trigger_amplitude', 'position_calibration', 'empty_and_stimulus_blank',
    'loaded_gain_and_common_zero', 'residual_inertia_and_velocity_regularity',
    'continuous_path_cone_speed_tv', 'tail_and_safety', 'unsampled_force_and_work',
    'other_ports_and_work_error', 'same_scale_front_box', 'I_final_box',
    'front_gradient_scope', 'P_entry_energy', 'I_zero_including_disconnected',
    'I_friction_order_and_fixed_dynamics', 'independent_review')
PORTS = {
    'shear': ('x_m', 'net_force_N', 'area_m2', 'residual_mass_kg'),
    'plates': ('angle_rad', 'net_torque_Nm', 'radius_m', 'residual_inertia_kg_m2')}
METHODS = ('center', 'integral')
SHA = r'[0-9a-f]{64}'


def review_schema(method):
    """Detached scope of the existing independent_review receipt, physical only."""
    method_check = {'integral':'true_cell_means_rms_and_covariance',
                    'center':'single_calibrated_lipschitz_signal_and_point_errors'}[method]
    scopes = ('raw_records_identity_completeness_and_prior_lock',
              'actual_trigger_shared_clock_and_filter_support',
              'actual_kernels_joint_timing_and_correlated_errors',
              'continuous_motion_tv_inertia_and_required_regularity',
              'same_realization_net_load_position_gain_bias_and_work', method_check)
    return dict(version=('UD1-joint-review/1',), trial='id', clock='id', reviewer='id',
                method=(method,), plan_sha256='sha256', trace_sha256='sha256',
                cert_scope_sha256='sha256', checks={key:('accepted',) for key in scopes})


def scope_digest(raw):
    """Hash the complete original certificate object except its review pointer."""
    require(isinstance(raw, dict) and isinstance(raw.get('evidence'), dict), 'cert.evidence')
    scope = dict(raw, evidence={k:v for k,v in raw['evidence'].items() if k != 'independent_review'})
    return digest(json.dumps(scope, sort_keys=True, ensure_ascii=False, allow_nan=False,
                             separators=(',', ':')).encode('utf-8'))


def joint_receipt(buf, plan, raw, c):
    require(buf is not None, 'missing independent joint review: raw signals, kernels, clock, '
            'correlated errors and continuous metrology')
    require(digest(buf) == c['evidence']['independent_review']['sha256'],
            'joint_review: independent_review digest mismatch')
    receipt = checked(parse(buf), review_schema(plan['method']), 'joint_review')
    for key in ('trial','clock','reviewer','plan_sha256','trace_sha256'):
        require(receipt[key] == c[key], 'joint_review.'+key+' mismatch')
    require(receipt['cert_scope_sha256'] == scope_digest(raw), 'joint_review: stale certificate scope')
    return dict(binding='MATCHED_EXTERNAL_RECEIPT_ONLY', sha256=digest(buf),
                cert_scope_sha256=receipt['cert_scope_sha256'], checks=sorted(receipt['checks']))


def schema(port, method, kind, q):
    x, y, size, mass = PORTS[port]
    header = ['trial', 'clock', 'index', 'node_s', 'trigger', 'position_center_s',
              x, 'force_center_s', y]
    plan = dict(version=(VERSION,), kind=(kind,), trial='id', clock='id', operator='id',
                program=tuple(q['profiles']), j=tuple(j for j in q['stress']['j'] if j or kind=='synthetic'),
                method=(method,),
                geometry={'port': (port,), 'gap_m': 'positive', size: 'positive', 'force_sign': (-1, 1)})
    force = (dict(force_error_Pa='bound', signal_L_Pa_s='bound') if method == 'center' else
             dict(front_mean_Pa='bound', blocks=[dict(start='int', stop='int', b_Pa='bound',
                                                      f_Pa='bound', g_per_s='bound')]))
    cert = dict(version=(VERSION,), kind=(kind,), trial='id', clock='id', reviewer='id',
                plan_sha256='sha256', trace_sha256='sha256',
                actual_trigger_s='number', zero='number', at_trigger='number',
                amplitude_abs_error='bound', omega_rad_s='positive',
                endpoints_Pa={k: dict(low='positive', high='positive') for k in ('SB','LB','SC','LC')},
                entry=dict(P_upper_Pa='bound', I_upper_Pa='bound'),
                motion=dict(tube='bound', last_cone_per_s='bound', speed_per_s='bound',
                            tv_all='bound', tv_clamp='bound', tv_d_to_T='bound'),
                meter=dict(zero_mode=('common_constant',), gain_low='positive', gain_high='positive',
                           slope_Pa_s='bound', position_error='bound', position_clock_s='bound',
                           force_clock_s='bound', position_width_s='bound', force_width_s='bound',
                           inertia_abs_Pa_s2='bound', other_work_Pa='bound', **{mass: 'bound'}),
                cell=force, evidence={k: ('SIMULATED',) if kind == 'synthetic' else
                                     {'status': ('accepted',), 'sha256': 'sha256'} for k in EVIDENCE})
    return plan, header, cert


def require(ok, message):
    if not ok:
        raise ValueError(message)


def number(v, path):
    ok = (type(v) in (str, int) and len(str(v)) <= 160 and
          re.fullmatch(r'[+-]?(?:[0-9]+/[1-9][0-9]*|[0-9]+(?:\.[0-9]+)?|\.[0-9]+)', str(v)))
    require(ok, path+': rational number required')
    return R(v)


def checked(v, spec, path):
    if isinstance(spec, dict):
        require(isinstance(v, dict), path+': object required')
        missing = sorted(set(spec)-set(v))
        require(not missing, path+': missing '+','.join(missing))
        require(set(v) == set(spec), path+': unexpected field')
        return {k: checked(v[k], sub, path+'.'+k) for k, sub in spec.items()}
    if isinstance(spec, list):
        require(isinstance(v, list) and 1 <= len(v) <= 360, path+': invalid blocks')
        return [checked(el, spec[0], f'{path}[{i}]') for i, el in enumerate(v)]
    if isinstance(spec, tuple):
        require(type(v) is type(spec[0]) and v in spec, path+': invalid choice')
    elif spec == 'int':
        require(type(v) is int, path+': integer required')
    elif spec == 'id':
        require(isinstance(v, str) and re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]{0,79}', v),
                path+': invalid ID')
    elif spec == 'sha256':
        require(isinstance(v, str) and re.fullmatch(SHA, v) and len(set(v)) > 1,
                path+': digest required')
    else:
        v = number(v, path)
        require(spec == 'number' or (spec == 'bound' and v >= 0) or
                (spec == 'positive' and v > 0), path+': invalid sign')
    return v


def unique(pairs):
    require(len(dict(pairs)) == len(pairs), 'duplicate JSON key')
    return dict(pairs)


def parse(buf):
    return json.loads(buf.decode('utf-8-sig'), object_pairs_hook=unique)


def digest(buf):
    return sha256(buf).hexdigest()


def decimal(x, up=False):
    """Nine-place display only. The exact decision never uses these strings."""
    n = -(-x*10**9//1) if up else x*10**9//1
    a, b = divmod(abs(n), 10**9)
    return ('-' if n < 0 else '')+f'{a}.{b:09}'


def port_scale(g, cert, reasons):
    """The event and origin are independent fiducials, not delayed node estimates."""
    h = g['gap_m']
    amplitude = cert['at_trigger']-cert['zero']
    minimum = abs(amplitude)-cert['amplitude_abs_error']
    require(minimum > 0, 'signed amplitude: zero or indeterminate')
    m = cert['meter']
    # Sufficient, deliberately without relying on cancellation of scale errors.
    amp_share = (1+calc.EPS)*cert['amplitude_abs_error']/abs(amplitude)
    if amp_share > m['position_error']:
        reasons.append('meter.amplitude_share_above_position_budget')
    if g['port'] == 'shear':
        volume = g['area_m2']*h
        gamma2 = (amplitude/h)**2
    else:
        radius = g['radius_m']
        volume = calc.PI_REPORT*radius**2*h
        gamma2 = (radius*amplitude/h)**2/2
    scale = volume*gamma2
    mass = m[PORTS[g['port']][3]]
    m_report = mass*amplitude**2/scale
    if m_report > m['inertia_abs_Pa_s2']:
        reasons.append('meter.inertia_contradiction')
    return dict(signed_amplitude=amplitude, min_abs_amplitude=minimum, amplitude_share=amp_share,
                strain_sign=1 if amplitude > 0 else -1, strain_squared=gamma2,
                J_per_Pa=scale, Pa_per_load=g['force_sign']*amplitude/scale,
                m_from_declared_residual_Pa_s2=m_report)


def qualification(c, plan, limits, p, reasons):
    b, meter = limits['registered'], c['meter']
    caps = dict(speed_per_s=calc.V, tube=calc.EPS, last_cone_per_s=calc.EPS, tv_all=2,
                tv_clamp=R('.01'), tv_d_to_T=p.z+R('.01'))
    for key, cap in caps.items():
        if c['motion'][key] > cap:
            reasons.append('motion.'+key)
    if c['omega_rad_s'] != R('.01'):
        reasons.append('omega_rad_s')
    for key, (lo, hi) in limits['boxes_Pa'].items():
        x = c['endpoints_Pa'][key]
        if not lo <= x['low'] <= x['high'] <= hi:
            reasons.append('endpoints_Pa.'+key)
    if c['entry']['P_upper_Pa'] > b['P_entry_Pa']:
        reasons.append('P.entry')
    if c['entry']['I_upper_Pa'] != 0:
        reasons.append('I.zero_entry')
    g0, g1 = limits['gains']
    if not g0 <= meter['gain_low'] <= meter['gain_high'] <= g1:
        reasons.append('meter.shared_gain')
    for key in ('slope_Pa_s', 'position_error', 'inertia_abs_Pa_s2', 'other_work_Pa'):
        if meter[key] > b[key]:
            reasons.append('meter.'+key)
    if meter['position_width_s'] > b['aperture_s']:
        reasons.append('meter.position_width_s')
    if plan['method'] == 'center':
        if meter['force_width_s'] > b['aperture_s']:
            reasons.append('meter.force_width_s')
        for key in ('force_error_Pa', 'signal_L_Pa_s'):
            if c['cell'][key] > b[key]:
                reasons.append('cell.'+key)
    else:
        if not 0 < meter['force_width_s'] <= calc.H:
            reasons.append('meter.force_width_s')
        if c['cell']['front_mean_Pa'] > limits['r_Pa']:
            reasons.append('cell.front_mean_Pa')
    return caps


def trace(buf, header, plan, c, scale, limits):
    rows = csv.reader(io.StringIO(buf.decode('utf-8-sig'), newline=''), strict=True)
    require(next(rows, None) == header, 'CSV: header, port or units')
    b, m = limits['registered'], c['meter']
    delta = b['alignment_s']
    lead = delta+b['aperture_s']/2
    u, y, txs, tfs = [], [], [], []
    skew_x = skew_f = R()
    for i, row in enumerate(rows):
        tag = f'CSV[{i}]'
        require(i <= 840 and len(row) == len(header), tag+': shape')
        run, clock, index, node, event, tx, x, tf, load = row
        require((run, clock, index) == (plan['trial'], plan['clock'], str(i)), tag+': identity/order')
        require(event == ('1' if i == calc.TR else '0'), tag+': event')
        t = c['actual_trigger_s']+(i-calc.TR)*calc.H
        require(number(node, tag+'.node_s') == t, tag+': node clock')
        txs.append(number(tx, tag+'.position_center_s')-c['actual_trigger_s'])
        lag = (txs[-1]-(i-calc.TR)*calc.H)*(1 if i == 0 else -1)
        dx = abs(lag-lead)+m['position_clock_s']
        require(dx <= delta and lag >= m['position_clock_s']+m['position_width_s']/2,
                tag+': noncausal or misaligned position')
        skew_x = max(skew_x, dx)
        u.append((number(x, tag+'.position')-c['zero'])/scale['signed_amplitude'])
        if i == 840:
            require(tf == load == '', tag+': extraneous force')
            continue
        tfs.append(number(tf, tag+'.force_center_s')-c['actual_trigger_s'])
        df = abs(tfs[-1]-(i-calc.TR)*calc.H-calc.H/2)+m['force_clock_s']
        support = df+m['force_width_s']/2
        require(df <= delta and (support < calc.H/2 if plan['method'] == 'center'
                                  else support <= calc.H/2), tag+': force support/alignment')
        skew_f = max(skew_f, df)
        y.append(number(load, tag+'.load')*scale['Pa_per_load'])
    require((len(u), len(y)) == (841, 840), 'CSV: require 841 nodes and 840 cells')
    clocks = dict(max_position_skew_s=skew_x, max_force_skew_s=skew_f, lead_s=lead,
                  position_radius_s=m['position_clock_s']+m['position_width_s']/2,
                  force_radius_s=m['force_clock_s']+m['force_width_s']/2,
                  xi_used=m['position_error']+calc.V*(lead+skew_x+m['position_width_s']/2))
    return u, y, clocks, txs, tfs


def center_check(y, tfs, p, limits, cert, clocks, reasons, show):
    cell = cert['cell']
    L = cell['signal_L_Pa_s']
    e = cell['force_error_Pa']+L*(clocks['max_force_skew_s']+cert['meter']['force_width_s']/2)
    r = e+L*calc.H/2
    if r > limits['r_Pa']:
        reasons.append('cell.center_residual')
    # r above covers the nominal grid. At the recorded centers only residual
    # clock uncertainty and the aperture remain. Do not charge observed jitter twice.
    local = cell['force_error_Pa']+L*clocks['force_radius_s']
    gain = cert['meter']['gain_low']
    worst = None
    for sign in (-1, 1):
        low = None
        for i in range(440, p.stop):
            val = sign*gain*y[i]-L*tfs[i]
            if low is not None:
                margin = 2*local-(val-low)
                if worst is None or margin < worst[0]:
                    worst = (margin, first, i)
            if low is None or val < low:
                low, first = val, i
    margin, i, j = worst
    if margin < 0:
        reasons.append(f'cell.L_contradiction[{i},{j}]')
    chain = calc.signal_reach(y, tfs, p.stop, clocks['force_radius_s'],
                              gain, cell['force_error_Pa'], L, show)
    if not chain['feasible']:
        reasons.append(f"cell.force_chain[{chain['first_conflict']}]")
    return dict(**cell, center_error_Pa=e, r_used_Pa=r, local_error_Pa=local,
                chain=chain,
                tightest_pair=[i,j], pair_margin_Pa=margin, pair_observed_Pa=gain*abs(y[j]-y[i]),
                pair_cap_Pa=L*(tfs[j]-tfs[i])+2*local)


def audit(plan_bytes, trace_bytes, cert_bytes, plan_pin=None, cert_pin=None, review_bytes=None,
          *, show_witness=False):
    reasons = []
    out = dict(version=VERSION, reader_revision=REVISION, status='HOLD', decision='HOLD', reasons=reasons,
               authenticates_evidence=False, hashes=dict(plan=digest(plan_bytes),
               trace=digest(trace_bytes), cert=digest(cert_bytes)))
    try:
        q, rows, out['frozen_sha256_lf'] = calc.frozen()
        out['reader_sha256_lf'] = {src.name:digest(src.read_bytes().replace(b'\r\n',b'\n'))
                                   for src in map(Path, (__file__,calc.__file__,joint.__file__))}
        raw = parse(plan_bytes)
        require(isinstance(raw, dict) and isinstance(raw.get('geometry'), dict), 'plan.geometry')
        port, method, kind = raw['geometry'].get('port'), raw.get('method'), raw.get('kind')
        require(port in tuple(PORTS) and method in METHODS and kind in ('synthetic','physical'),
                'plan: bad port, method or kind')
        ps, header, cs = schema(port, method, kind, q)
        plan = checked(raw, ps, 'plan')
        out['plan'] = plan
        out['scope'] = 'SYNTHETIC_ONLY' if kind == 'synthetic' else 'CONDITIONAL_ON_EXTERNAL_REVIEW'
        name, j = plan['program'], plan['j']
        p = calc.Profile(q['profiles'][name])
        limits = out['limits'] = calc.envelope(q, j, p, rows[name, j])
        out['P_only_supply_hypothesis_Pa'] = limits['registered'].pop('nonport_supply_Pa')
        raw_cert = parse(cert_bytes)
        c = checked(raw_cert, cs, 'cert')
        require(c['plan_sha256'] == out['hashes']['plan'], 'cert.plan_sha256 mismatch')
        require(c['trace_sha256'] == out['hashes']['trace'], 'cert.trace_sha256 mismatch')
        require(c['trial'] == plan['trial'] and c['clock'] == plan['clock'], 'cert.identity')
        require(c['reviewer'] != plan['operator'], 'operator cannot self-review')
        if kind == 'physical':
            out['review'] = dict(binding='NOT_VERIFIED')
            require(plan_pin == out['hashes']['plan'], 'missing or mismatched independent plan pin')
            require(cert_pin == out['hashes']['cert'], 'missing or mismatched independent review pin')
            out['review'] = joint_receipt(review_bytes, plan, raw_cert, c)
        else:
            require(review_bytes is None, 'synthetic input cannot carry a physical review')
            out['review'] = dict(binding='SIMULATED')
        out['external_bounds'] = {k: c[k] for k in ('motion','meter','entry','endpoints_Pa',
                                                     'actual_trigger_s','zero','at_trigger',
                                                     'amplitude_abs_error','omega_rad_s','reviewer')}
        out['motion_caps'] = qualification(c, plan, limits, p, reasons)
        scale = out['scale'] = port_scale(plan['geometry'], c, reasons)
        u, y, clocks, txs, tfs = trace(trace_bytes, header, plan, c, scale, limits)
        out['clock'] = clocks
        report, a = calc.reports(p, y, u, scale['J_per_Pa'])
        out['report'] = report
        out['path'] = calc.motion(p, u, txs, clocks, c['motion'], c['meter']['position_error'], reasons)
        if not out['path'] or 'position_conflict' in out['path']:
            return out
        require(clocks['xi_used'] <= limits['xi'], 'no valid displacement envelope')
        boxes = calc.qboxes(p, u, limits['xi'])
        if method == 'integral':
            out['cell'] = calc.integral(p, c['cell']['blocks'], boxes, limits, reasons)
            out['cell']['front_mean_Pa'] = c['cell']['front_mean_Pa']
        else:
            out['cell'] = center_check(y, tfs, p, limits, c, clocks, reasons, show_witness)
        if not reasons:
            out['path']['joint'] = joint.check(p, u, txs, clocks, c['motion'],
                c['meter']['position_error'], c['cell'].get('blocks', []), reasons, show_witness)
        gate = calc.support(p, a, report['Y_Pa'], boxes, limits)
        out['K_Pa'] = gate['K_Pa']
        out['display_Pa'] = dict(Y_floor=decimal(report['Y_Pa']), Y_ceil=decimal(report['Y_Pa'], True),
                                 K_ceil=decimal(gate['K_Pa'], True), k=decimal(limits['k_Pa']),
                                 H=decimal(limits['H_Pa']), L=decimal(limits['L_Pa']))
        out['decision'] = calc.verdict(report['Y_Pa'], gate['K_Pa'], limits, reasons)
        if not reasons:
            out['work_certificate'] = gate
            out['status'] = out['scope']
    except (ValueError, ZeroDivisionError, csv.Error, RecursionError) as exc:
        reasons.append(str(exc) if not isinstance(exc, UnicodeError) else 'need UTF-8')
    return out


def local_blob(label, path):
    try:
        with Path(path).open('rb') as stream:
            buf = stream.read(2**21+1)
    except OSError:
        raise ValueError(label+': cannot read file') from None
    require(len(buf) <= 2**21, label+': file too large')
    return buf


def main(argv):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--schema', nargs=3, metavar=('PORT','METHOD','KIND'),
                        help='shear|plates center|integral physical|synthetic')
    parser.add_argument('--plan-sha256', help='previously frozen plan digest (physical only)')
    parser.add_argument('--cert-sha256', help='independently accepted digest (physical only)')
    parser.add_argument('--joint-review', help='detached independent review JSON (physical only)')
    parser.add_argument('--review-scope', metavar='CERT', help='print scope digest only, no decision')
    parser.add_argument('--witness', action='store_true', help='include mathematical effective-time points')
    parser.add_argument('files', nargs='*', metavar='FILE', help='PLAN.json TRACE.csv CERT.json')
    args = parser.parse_args(argv)
    try:
        if args.review_scope:
            require(not args.files and not args.schema and not args.joint_review, 'scope digest only')
            print(json.dumps(dict(cert_scope_sha256=scope_digest(parse(
                local_blob('cert', args.review_scope))))))
            return 0
        if args.schema:
            port, method, kind = args.schema
            require(not args.files and port in PORTS and method in METHODS and
                    kind in ('physical','synthetic'), 'invalid schema request')
            ps, columns, cs = schema(port, method, kind, calc.frozen()[0])
            packet = dict(plan=ps, csv=columns, cert=cs)
            if kind == 'physical':
                packet['joint_review'] = review_schema(method)
            print(json.dumps(packet, indent=2))
            return 0
        require(len(args.files) == 3, 'supply PLAN.json TRACE.csv CERT.json')
        blobs = [local_blob(label, path) for label, path in
                 zip(('plan', 'trace', 'cert'), args.files, strict=True)]
        review = local_blob('joint_review',args.joint_review) if args.joint_review else None
        result = audit(*blobs, args.plan_sha256, args.cert_sha256, review, show_witness=args.witness)
        print(json.dumps(result, default=str))
        return 2 if result['decision'] == 'HOLD' else 0
    except (ValueError, OSError, RecursionError) as exc:
        print(json.dumps(dict(status='HOLD', decision='HOLD', reader_revision=REVISION,
                              reasons=[str(exc) if not isinstance(exc, OSError) else 'UD1 files missing'])))
        return 2


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
