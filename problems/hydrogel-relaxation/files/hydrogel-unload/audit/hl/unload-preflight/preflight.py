"""UD1 PU1 (210 s, j=1, CLI 1.2) 上样前采集链干实验预检与反例复算脚本。

纯 Python 3.12 标准库，零读取任何真实资料或 HAFS，不改任何冻结文件或 CLI 1.2。
默认无参运行严格只读：校验上游冻结散列、经真实冻结 readout.audit(...) 复核全部
合成正反例与同读数异功对、执行 4 态 fail-closed 预检回归（含 CE1–CE16 反例），
并逐字节核对 summary.json。
"""
import argparse
import csv
from fractions import Fraction as R
from hashlib import sha256
import io
import json
from math import isqrt
from pathlib import Path
import re
import sys

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
READOUT_DIR = REPO / 'audit' / 'hl' / 'unload-readout'
SUMMARY_PATH = HERE / 'summary.json'

if str(READOUT_DIR) not in sys.path:
    sys.path.insert(0, str(READOUT_DIR))

import joint as cli_joint  # noqa: E402
import readout as cli_readout  # noqa: E402
import ud1 as cli_ud1  # noqa: E402

H = cli_ud1.H          # 1/4 s
V = cli_ud1.V          # 1/10 /s
EPS = cli_ud1.EPS      # 1/1000
TR = cli_ud1.TR        # 480
D_IDX = cli_ud1.D      # 600
RAMP_START = 660       # t = 45 s
RAMP_STOP = 840        # t = 90 s

# 冻结 CLI 1.2 主模块 LF SHA-256（只读锁核验，不绕过也不修改 CLI 1.2）
PINNED_CLI_FILES = {
    'readout.py': 'deafe413e4f2d7b54d645226521dd878a6bd6f09369bc0e0f1f311f5f04d88e1',
    'ud1.py': '531a8b93bbf6b9995504d2556a7a436ae1e62ade5d30bc93c597f1f853c026cd',
    'joint.py': '46ea54ecae682ab5c96a2c1a38d42b9244da1dfb71595fca698db242b498e47d',
}

ID_RE = re.compile(r'[A-Za-z0-9][A-Za-z0-9_.-]{0,79}')
SHA_RE = re.compile(r'[0-9a-f]{64}')

# 严格封闭键集（消除额外字段/错单位字段混入放行）
ROOT_KEYS = frozenset({
    'schema', 'program', 'j', 'method',
    'port_and_motion_limits',
    'empty_and_stimulus_blank',
    'pre_crosslinked_same_trajectory_control',
    'external_audit_binding',
})
PORT_MOTION_KEYS = frozenset({
    'zero_mode', 'port', 'declared_residual_inertia_from_mass_Pa_s2',
    'tube', 'last_cone_per_s', 'speed_per_s', 'tv_all', 'tv_clamp', 'tv_d_to_T',
})
BLANK_KEYS = frozenset({
    'slope_Pa_s', 'force_error_Pa', 'front_mean_Pa',
    'residual_inertia_Pa_s2', 'other_work_Pa',
    'position_clock_s', 'force_clock_s',
    'position_width_s', 'force_width_s',
    'causal_exposure_certified',
})
CONTROL_KEYS = frozenset({
    'gain_low', 'gain_high', 'position_error', 'amplitude_rel_error',
    'max_position_center_offset_s', 'min_position_lag_s', 'max_force_center_offset_s',
    'measured_signal_L_Pa_s', 'measured_uniform_b_Pa', 'measured_total_covariance_Pa',
    'covariance_empirically_measured',
    'same_trajectory_cli_1_2_passed',
    'high_bw_motion_monitor_certified', 'high_bw_force_monitor_certified',
})
BINDING_KEYS = frozenset({
    'operator', 'reviewer', 'blank_evidence_sha256', 'control_evidence_sha256',
})


def sha256_lf(path: Path) -> str:
    return sha256(path.read_bytes().replace(b'\r\n', b'\n')).hexdigest()


def ceil_sqrt_rat(x: R, scale: int = 10**9) -> R:
    """精确有理外包上界 ceil(sqrt(x) * scale) / scale。"""
    if x < 0:
        raise ValueError('negative radicand')
    if x == 0:
        return R(0)
    scaled = x * scale * scale
    n = isqrt(scaled.numerator // scaled.denominator)
    while R(n * n) < scaled:
        n += 1
    return R(n, scale)


def fmt(x: R) -> str:
    return cli_readout.decimal(x, False)


def fmt_up(x: R) -> str:
    return cli_readout.decimal(x, True)


def rat_info(x: R) -> dict:
    return {'exact': f'{x.numerator}/{x.denominator}', 'floor_9': fmt(x), 'ceil_9': fmt_up(x)}


def verify_upstream_locks():
    q, rows, refs = cli_ud1.frozen()
    cli_hashes = {}
    for name, expected in PINNED_CLI_FILES.items():
        got = sha256_lf(READOUT_DIR / name)
        if got != expected:
            raise ValueError(f'CLI 1.2 digest mismatch for {name}: {got} != {expected}')
        cli_hashes[name] = got
    p = cli_ud1.Profile(q['profiles']['PU1'])
    limits = cli_ud1.envelope(q, 1, p, rows['PU1', 1])
    return q, p, limits, refs, cli_hashes


def parse_strict_json_bytes(buf: bytes):
    """严格 JSON 解析：拒重复键、拒 NaN/Infinity/-Infinity、限 2 MiB、拒非 UTF-8。"""
    if len(buf) > 2**21:
        raise ValueError('input JSON exceeds 2 MiB limit')

    def reject_constant(token: str):
        raise ValueError(f'non-finite JSON constant not allowed: {token}')

    try:
        text = buf.decode('utf-8-sig')
    except UnicodeError as exc:
        raise ValueError('input must be valid UTF-8') from exc
    try:
        return json.loads(text, object_pairs_hook=cli_readout.unique, parse_constant=reject_constant)
    except (json.JSONDecodeError, ValueError) as exc:
        raise ValueError(f'JSON parse error: {exc}') from exc


def build_synthetic_packet(
    *,
    method: str,
    u_nodes: list,
    y_cells: list,
    tx_centers: list,
    tf_centers: list,
    meter_overrides: dict | None = None,
    cell_spec: dict | None = None,
    motion_overrides: dict | None = None,
    trial: str = 'PREFLIGHT-SYN-01',
):
    """构造严格符合 CLI 1.2 合成字典的纯内存三文件包（unit-scaled shear 端口，仅合成验算）。"""
    plan = {
        'version': cli_readout.VERSION,
        'kind': 'synthetic',
        'trial': trial,
        'clock': 'CLK-SYN',
        'operator': 'OP-SYN',
        'program': 'PU1',
        'j': 1,
        'method': method,
        'geometry': {
            'port': 'shear',
            'gap_m': '1',
            'area_m2': '1',
            'force_sign': 1,
        },
    }
    plan_bytes = (json.dumps(plan, sort_keys=True, separators=(',', ':')) + '\n').encode('utf-8')

    buf = io.StringIO(newline='')
    writer = csv.writer(buf, lineterminator='\n')
    writer.writerow(['trial', 'clock', 'index', 'node_s', 'trigger',
                     'position_center_s', 'x_m', 'force_center_s', 'net_force_N'])
    for i in range(841):
        node_s = (i - TR) * H
        ev = '1' if i == TR else '0'
        if i == 840:
            writer.writerow([trial, 'CLK-SYN', str(i), str(node_s), ev,
                             str(tx_centers[i]), str(u_nodes[i]), '', ''])
        else:
            writer.writerow([trial, 'CLK-SYN', str(i), str(node_s), ev,
                             str(tx_centers[i]), str(u_nodes[i]),
                             str(tf_centers[i]), str(y_cells[i])])
    trace_bytes = buf.getvalue().encode('utf-8')

    motion = {
        'tube': '0.001',
        'last_cone_per_s': '0.001',
        'speed_per_s': '0.1',
        'tv_all': '2',
        'tv_clamp': '0.01',
        'tv_d_to_T': '0.51',
    }
    if motion_overrides:
        motion.update(motion_overrides)

    meter = {
        'zero_mode': 'common_constant',
        'gain_low': '0.97',
        'gain_high': '1.03',
        'slope_Pa_s': '0.01',
        'position_error': '0.0001',
        'position_clock_s': '0',
        'force_clock_s': '0',
        'position_width_s': '0.004',
        'force_width_s': '0.25' if method == 'integral' else '0.004',
        'inertia_abs_Pa_s2': '0.1',
        'other_work_Pa': '0.1',
        'residual_mass_kg': '0.1',
    }
    if meter_overrides:
        meter.update(meter_overrides)

    if cell_spec is None:
        if method == 'integral':
            cell_spec = {
                'front_mean_Pa': '0',
                'blocks': [{'start': TR, 'stop': RAMP_STOP, 'b_Pa': '0', 'f_Pa': '0', 'g_per_s': '0'}],
            }
        else:
            cell_spec = {'force_error_Pa': '0.2', 'signal_L_Pa_s': '5'}

    # 注：合成端点盒 (80,8,200,12) 仅为 CLI 1.2 冻结占位范围，不代表下方 KV 对照在 0.01 rad/s 处的实谱。
    cert = {
        'version': cli_readout.VERSION,
        'kind': 'synthetic',
        'trial': trial,
        'clock': 'CLK-SYN',
        'reviewer': 'REV-SYN',
        'plan_sha256': sha256(plan_bytes).hexdigest(),
        'trace_sha256': sha256(trace_bytes).hexdigest(),
        'actual_trigger_s': '0',
        'zero': '0',
        'at_trigger': '1',
        'amplitude_abs_error': '0',
        'omega_rad_s': '0.01',
        'endpoints_Pa': {
            'SB': {'low': '80', 'high': '80'},
            'LB': {'low': '8', 'high': '8'},
            'SC': {'low': '200', 'high': '200'},
            'LC': {'low': '12', 'high': '12'},
        },
        'entry': {'P_upper_Pa': '0.1', 'I_upper_Pa': '0'},
        'motion': motion,
        'meter': meter,
        'cell': cell_spec,
        'evidence': {k: 'SIMULATED' for k in cli_readout.EVIDENCE},
    }
    cert_bytes = (json.dumps(cert, sort_keys=True, separators=(',', ':')) + '\n').encode('utf-8')
    return plan_bytes, trace_bytes, cert_bytes


def nominal_centers():
    lead = R(1, 200)  # 0.005 s
    tx = [(-TR * H + lead) if i == 0 else ((i - TR) * H - lead) for i in range(841)]
    tf = [(i - TR) * H + H / 2 for i in range(840)]
    return tx, tf


def exact_piecewise_u_integral(a: R, b: R, tau_pre: R, corner_tau: R) -> R:
    """对平滑 C1 预载-保持-退坡轨迹 u(t) 在任意区间 [a, b] 上做精确有理积分。

    轨迹定义（全程 C1，绝对连续速度，speed <= 0.1/s）：
      - t <= -120: u = 0
      - (-120, -120 + 2*tau_pre): 匀加速至 +0.1/s（若 tau_pre=0 则直接跃至 +0.1/s）
      - (-120 + 2*tau_pre, -110): 恒速 +0.1/s，u(t) = 0.1*(t + 120 - tau_pre)
      - (-110, -110 + 2*tau_pre): 匀减速至 0，抵达 u = 1
      - (-110 + 2*tau_pre, 45): 保持 u = 1
      - (45, 45 + corner_tau): 匀加速至 -1/90 /s（若 corner_tau=0 则直接跃至 -1/90 /s）
      - t >= 45 + corner_tau: 恒速 -1/90 /s，u(t) = 1 - (1/90)*(t - 45 - corner_tau/2)
    """
    v_pre = R(1, 10)
    v_unl = R(1, 90)
    t_p0 = R(-120)
    t_p1 = t_p0 + 2 * tau_pre
    t_p2 = R(-110)
    t_p3 = t_p2 + 2 * tau_pre
    t_u0 = R(45)
    t_u1 = t_u0 + corner_tau

    knots = sorted({a, b, t_p0, t_p1, t_p2, t_p3, t_u0, t_u1})
    total = R(0)
    for x0, x1 in zip(knots, knots[1:]):
        if x1 <= a or x0 >= b or x0 == x1:
            continue
        mid = (x0 + x1) / 2
        if mid <= t_p0:
            pass
        elif mid < t_p1:
            # u(t) = (v_pre / (4*tau_pre)) * (t - t_p0)^2
            c = v_pre / (4 * tau_pre)
            total += c * ((x1 - t_p0) ** 3 - (x0 - t_p0) ** 3) / 3
        elif mid <= t_p2:
            # u(t) = v_pre * (t - t_p0 - tau_pre)
            total += v_pre * ((x1 - t_p0 - tau_pre) ** 2 - (x0 - t_p0 - tau_pre) ** 2) / 2
        elif mid < t_p3:
            # u(t) = 1 - (v_pre / (4*tau_pre)) * (t_p3 - t)^2
            c = v_pre / (4 * tau_pre)
            total += (x1 - x0) - c * ((t_p3 - x0) ** 3 - (t_p3 - x1) ** 3) / 3
        elif mid <= t_u0:
            total += (x1 - x0)
        elif mid < t_u1:
            # u(t) = 1 - (v_unl / (2*corner_tau)) * (t - t_u0)^2
            c = v_unl / (2 * corner_tau)
            total += (x1 - x0) - c * ((x1 - t_u0) ** 3 - (x0 - t_u0) ** 3) / 3
        else:
            # u(t) = 1 - v_unl * (t - t_u0 - corner_tau/2)
            total += (x1 - x0) - v_unl * ((x1 - t_u0 - corner_tau / 2) ** 2 - (x0 - t_u0 - corner_tau / 2) ** 2) / 2
    return total


def eval_piecewise_u_and_v(t: R, tau_pre: R, corner_tau: R):
    v_pre = R(1, 10)
    v_unl = R(1, 90)
    t_p0 = R(-120)
    t_p1 = t_p0 + 2 * tau_pre
    t_p2 = R(-110)
    t_p3 = t_p2 + 2 * tau_pre
    t_u0 = R(45)
    t_u1 = t_u0 + corner_tau
    if t <= t_p0:
        return R(0), R(0)
    if t < t_p1:
        s = t - t_p0
        return v_pre * s * s / (4 * tau_pre), v_pre * s / (2 * tau_pre)
    if t <= t_p2:
        return v_pre * (t - t_p0 - tau_pre), v_pre
    if t < t_p3:
        s = t_p3 - t
        return R(1) - v_pre * s * s / (4 * tau_pre), v_pre * s / (2 * tau_pre)
    if t <= t_u0:
        return R(1), R(0)
    if t < t_u1:
        s = t - t_u0
        return R(1) - v_unl * s * s / (2 * corner_tau), -v_unl * s / corner_tau
    return R(1) - v_unl * (t - t_u0 - corner_tau / 2), -v_unl


def kv_smooth_control_trace(p, k_stiff: R, eta_visc: R, m_inert: R, method: str,
                            corner_tau: R = R(1, 100), tau_pre: R = R(0)):
    """生成光滑预交联 Kelvin-Voigt 对照 (sigma = k*u + eta*u_dot) 在 PU1 名义轨迹上的精确解析采样流。"""
    tx, tf = nominal_centers()
    a_x = R(1, 250)  # 4 ms boxcar

    u_nodes = [exact_piecewise_u_integral(tc - a_x / 2, tc + a_x / 2, tau_pre, corner_tau) / a_x for tc in tx]

    y_cells = []
    for i in range(840):
        t0 = (i - TR) * H
        t1 = t0 + H
        if method == 'integral':
            u_bar = exact_piecewise_u_integral(t0, t1, tau_pre, corner_tau) / H
            u0, v0 = eval_piecewise_u_and_v(t0, tau_pre, corner_tau)
            u1, v1 = eval_piecewise_u_and_v(t1, tau_pre, corner_tau)
            y_cells.append(k_stiff * u_bar + eta_visc * (u1 - u0) / H + m_inert * (v1 - v0) / H)
        else:
            tc = tf[i]
            u_c, v_c = eval_piecewise_u_and_v(tc, tau_pre, corner_tau)
            y_cells.append(k_stiff * u_c + eta_visc * v_c)

    v_unl = R(1, 90)
    u_end, _ = eval_piecewise_u_and_v(R(90), tau_pre, corner_tau)
    w_elastic = k_stiff * (R(1) - u_end * u_end) / 2
    int_udot2 = v_unl * v_unl * corner_tau / 3 + v_unl * v_unl * (R(45) - corner_tau)
    w_true = w_elastic - eta_visc * int_udot2
    return u_nodes, y_cells, tx, tf, w_true


def corner_cell_rms_kv(k_stiff: R, eta_visc: R, m_inert: R, corner_tau: R = R(1, 100)):
    """计算格 660 (10 ms 线性起速) 的精确速度波动 RMS g_660 与去均力 RMS f_660（有理上包）。"""
    v_unl = R(1, 90)
    tau = corner_tau
    v_bar = -v_unl * (H - tau / 2) / H
    v2_int = v_unl * v_unl * tau / 3 + v_unl * v_unl * (H - tau)
    g2 = v2_int / H - v_bar * v_bar
    g_hi = ceil_sqrt_rat(g2)

    def poly_int(coeffs, a: R, b: R) -> R:
        return sum(c * (b ** (p + 1) - a ** (p + 1)) / (p + 1) for p, c in enumerate(coeffs))

    def poly_sq(coeffs):
        res = [R(0)] * (2 * len(coeffs) - 1)
        for i, ci in enumerate(coeffs):
            for j, cj in enumerate(coeffs):
                res[i + j] += ci * cj
        return res

    p1 = [-m_inert * v_unl / tau, -eta_visc * v_unl / tau, -k_stiff * v_unl / (2 * tau)]
    p2 = [k_stiff * v_unl * tau / 2 - eta_visc * v_unl, -k_stiff * v_unl]
    y_mean = (poly_int(p1, R(0), tau) + poly_int(p2, tau, H)) / H
    y2_mean = (poly_int(poly_sq(p1), R(0), tau) + poly_int(poly_sq(p2), tau, H)) / H
    f2 = y2_mean - y_mean * y_mean
    f_hi = ceil_sqrt_rat(f2)
    return f_hi, g_hi, f2, g2


def ramp_linear_f_rms(k_stiff: R) -> R:
    """退坡恒速内格 (661..839) 弹性斜坡的精确去均力 RMS 上界。"""
    v_unl = R(1, 90)
    var_y = (k_stiff * v_unl * H) ** 2 / 12
    return ceil_sqrt_rat(var_y)


def case_p0_pass_control(p):
    """P0 正对照：光滑预交联 Kelvin-Voigt 对照经真实冻结 CLI 1.2 验证通过（如实填报退坡弹性斜坡 RMS）。"""
    k_stiff, eta_visc, m_inert = R(80), R(100), R(1, 10)
    u_nodes, y_cells, tx, tf, w_true = kv_smooth_control_trace(p, k_stiff, eta_visc, m_inert, 'integral')
    f660, g660, _, _ = corner_cell_rms_kv(k_stiff, eta_visc, m_inert)
    f_ramp = ramp_linear_f_rms(k_stiff)
    blocks = [
        {'start': TR, 'stop': RAMP_START, 'b_Pa': '0', 'f_Pa': '0', 'g_per_s': '0'},
        {'start': RAMP_START, 'stop': RAMP_START + 1, 'b_Pa': '0', 'f_Pa': str(f660), 'g_per_s': str(g660)},
        {'start': RAMP_START + 1, 'stop': RAMP_STOP, 'b_Pa': '0', 'f_Pa': str(f_ramp), 'g_per_s': '0'},
    ]
    pb, tb, cb = build_synthetic_packet(
        method='integral', u_nodes=u_nodes, y_cells=y_cells,
        tx_centers=tx, tf_centers=tf,
        cell_spec={'front_mean_Pa': '0', 'blocks': blocks},
        trial='PREFLIGHT-P0',
    )
    res = cli_readout.audit(pb, tb, cb)
    assert res['status'] == 'SYNTHETIC_ONLY' and res['decision'] != 'HOLD', res['reasons']
    return {
        'id': 'P0_pass_control',
        'role': '正对照（验证预检不虚设额外硬门槛；合成端点盒仅占位，不代表该 KV 在 0.01 rad/s 处的实谱）',
        'model': {'type': 'pre_crosslinked_Kelvin_Voigt', 'k_Pa': str(k_stiff),
                  'eta_Pa_s': str(eta_visc), 'm_Pa_s2': str(m_inert)},
        'cli_status': res['status'],
        'cli_decision_synthetic_only': res['decision'],
        'cli_reasons': res['reasons'],
        'K_Pa': rat_info(res['K_Pa']),
        'covariance_Pa': rat_info(res['cell']['covariance_Pa']),
        'work_cap_Pa': rat_info(res['cell']['work_cap_Pa']),
        'true_work_Pa': rat_info(w_true),
    }


def case_j1_clock_lag_and_causality(p):
    """J1 重构（修 B2）：使用 CLI 1.2 正确钟差定义、真实整格力积分与如实 RMS，严格分列两组对照。

    关键数学事实：CLI 1.2 的 motion/_exposure 属于必要条件，任何真实满足全部单项且如实申报
    position_clock_s 的连续轨迹必通过 CLI 1.2。故 J1 严格拆分：
      - J1a（全部单项实测真实合格，lag_decl=0.005 s, dt_sys=0.0028 s, causal_margin=+0.0002 s >= 0）：
        若未检出共模滞后而按名义申报 position_clock_s=0，预载首点即被 CLI 1.2 拦停 path.empty_node[1]
        （精确临界未入账滞后 0.0026 s）；一旦如实申报 position_clock_s=0.0028 s，CLI 1.2 恢复通过；
      - J1b（违反单项对齐与因果门反例，lag_decl=0.002 s + dt_sys=0.0028 s）：
        真实 dx_true=0.0058 > 0.003 s、causal_margin=-0.0028 < 0（明确标为单项已违例！）；
        如实申报 position_clock_s=0.0028 s 在入口即被拦停 CSV[0]: noncausal or misaligned position，
        仅当隐瞒钟差填 0 时由兜底门 path.exposure[1] 拦停。
    两组力通道均使用精确整格积分 + 真实格均偏移 b_Pa + 真实格内 RMS (f_Pa, g_per_s)，零虚报。
    """
    k_stiff, eta_visc, m_inert = R(80), R(100), R(0)
    tau_pre = R(95, 10000)        # 0.0095 s -> 预载管偏 0.00095 < 0.001（全程 C1，speed <= 0.1/s）
    corner_tau = R(1, 100)        # 0.01 s 退坡线性起速（C1）
    bias_x = R(-9, 100000)        # -0.00009 -> |bias| < 0.0001
    ax = R(1, 250)                # 0.004 s
    lead = R(1, 200)              # 0.005 s
    dt_sys = R(28, 10000)         # 0.0028 s 单一共模时间滞后（同时作用于位置箱形与力整格积分）

    f660, g660, _, _ = corner_cell_rms_kv(k_stiff, eta_visc, m_inert, corner_tau)
    f_ramp = ramp_linear_f_rms(k_stiff)

    def build_and_run(lag_decl: R, dt_lag: R, declared_clock_s: R, label: str):
        tx = [(-TR * H + lag_decl) if i == 0 else ((i - TR) * H - lag_decl) for i in range(841)]
        tf = [(i - TR) * H + H / 2 for i in range(840)]
        # 真实位置箱形曝光：中心为 tx[i] - dt_lag，宽 ax=0.004 s，加静态偏置 bias_x
        u_nodes = [
            exact_piecewise_u_integral(tc - dt_lag - ax / 2, tc - dt_lag + ax / 2, tau_pre, corner_tau) / ax + bias_x
            for tc in tx
        ]
        # 若如实申报力钟差 declared_clock_s，则力窗全宽缩至 H - 2*declared_clock_s 以满足 CLI 1.2 support <= H/2，
        # 且实际力通道按该申报宽度 force_w 在中心 tf[i] - dt_lag 上精确积分（零口径不一致）。
        force_w = H - 2 * declared_clock_s if declared_clock_s > 0 else H
        y_shifted = []
        y_true = []
        for i in range(840):
            t0, t1 = (i - TR) * H, (i - TR + 1) * H
            # 无滞后真格均
            ub_t = exact_piecewise_u_integral(t0, t1, tau_pre, corner_tau) / H
            u0_t, _ = eval_piecewise_u_and_v(t0, tau_pre, corner_tau)
            u1_t, _ = eval_piecewise_u_and_v(t1, tau_pre, corner_tau)
            y_true.append(k_stiff * ub_t + eta_visc * (u1_t - u0_t) / H)
            # 受共模滞后 dt_lag 影响、按实际申报窗宽 force_w 精确积分的实测力读数
            s0 = tf[i] - dt_lag - force_w / 2
            s1 = tf[i] - dt_lag + force_w / 2
            ub_s = exact_piecewise_u_integral(s0, s1, tau_pre, corner_tau) / force_w
            u0_s, _ = eval_piecewise_u_and_v(s0, tau_pre, corner_tau)
            u1_s, _ = eval_piecewise_u_and_v(s1, tau_pre, corner_tau)
            y_shifted.append(k_stiff * ub_s + eta_visc * (u1_s - u0_s) / force_w)

        b_clamp = max(abs(y_shifted[i] - y_true[i]) for i in range(TR, RAMP_START))
        b_660 = abs(y_shifted[RAMP_START] - y_true[RAMP_START])
        b_ramp = max(abs(y_shifted[i] - y_true[i]) for i in range(RAMP_START + 1, RAMP_STOP))
        front_err = abs(sum(y_shifted[440:TR]) - sum(y_true[440:TR])) / 40

        blocks = [
            {'start': TR, 'stop': RAMP_START, 'b_Pa': str(b_clamp), 'f_Pa': '0', 'g_per_s': '0'},
            {'start': RAMP_START, 'stop': RAMP_START + 1, 'b_Pa': str(b_660),
             'f_Pa': str(f660), 'g_per_s': str(g660)},
            {'start': RAMP_START + 1, 'stop': RAMP_STOP, 'b_Pa': str(b_ramp),
             'f_Pa': str(f_ramp), 'g_per_s': '0'},
        ]
        pb, tb, cb = build_synthetic_packet(
            method='integral', u_nodes=u_nodes, y_cells=y_shifted,
            tx_centers=tx, tf_centers=tf,
            meter_overrides={
                'position_clock_s': str(declared_clock_s),
                'force_clock_s': str(declared_clock_s),
                'position_width_s': str(ax),
                'force_width_s': str(force_w),
                'inertia_abs_Pa_s2': '0',
                'residual_mass_kg': '0',
            },
            cell_spec={'front_mean_Pa': str(front_err), 'blocks': blocks},
            trial=label,
        )
        res = cli_readout.audit(pb, tb, cb)
        return {
            'res': res,
            'node1_dev': u_nodes[1] - p.u[1],
            'node661_dev': u_nodes[661] - p.u[661],
            'b_660': b_660,
            'b_ramp': b_ramp,
            'dx_true_s': abs(lag_decl - lead) + dt_lag,
            'causal_margin_s': lag_decl - (dt_lag + ax / 2),
        }

    # J1a: 真实单项全合格 (lag_decl=0.005, dt_sys=0.0028 -> dx_true=0.0028<=0.003, causal_margin=+0.0002>=0)
    j1a_undecl = build_and_run(lead, dt_sys, R(0), 'PREFLIGHT-J1A-UNDECL')
    j1a_honest = build_and_run(lead, dt_sys, dt_sys, 'PREFLIGHT-J1A-HONEST')
    j1a_below_crit = build_and_run(lead, R(25, 10000), R(0), 'PREFLIGHT-J1A-DT0025')
    assert j1a_undecl['dx_true_s'] <= R(3, 1000) and j1a_undecl['causal_margin_s'] >= 0
    assert j1a_undecl['res']['decision'] == 'HOLD' and 'path.empty_node[1]' in j1a_undecl['res']['reasons']
    assert j1a_honest['res']['status'] == 'SYNTHETIC_ONLY' and j1a_honest['res']['decision'] != 'HOLD'
    assert j1a_below_crit['res']['status'] == 'SYNTHETIC_ONLY' and j1a_below_crit['res']['decision'] != 'HOLD'

    # J1b: 违反单项对齐/因果门反例 (lag_decl=0.002, dt_sys=0.0028 -> dx_true=0.0058>0.003, causal_margin=-0.0028<0)
    j1b_honest = build_and_run(R(1, 500), dt_sys, dt_sys, 'PREFLIGHT-J1B-HONEST')
    j1b_concealed = build_and_run(R(1, 500), dt_sys, R(0), 'PREFLIGHT-J1B-CONCEAL')
    assert j1b_honest['dx_true_s'] > R(3, 1000) and j1b_honest['causal_margin_s'] < 0
    assert j1b_honest['res']['decision'] == 'HOLD' and any(
        'noncausal or misaligned position' in r for r in j1b_honest['res']['reasons'])
    assert j1b_concealed['res']['decision'] == 'HOLD' and 'path.exposure[1]' in j1b_concealed['res']['reasons']

    return {
        'id': 'J1_clock_lag_and_causality_audit',
        'role': '用 CLI 1.2 正确钟差定义、真实整格力积分与如实 RMS 分列：J1a(单项真合格但未入账共模滞后) vs J1b(单项对齐与因果已违例)',
        'exact_critical_undeclared_lag_s': rat_info(R(26, 10000)),
        'J1a_truly_within_all_single_caps': {
            'lag_decl_s': rat_info(lead),
            'common_mode_lag_s': rat_info(dt_sys),
            'dx_true_s': rat_info(j1a_undecl['dx_true_s']),
            'causal_margin_s': rat_info(j1a_undecl['causal_margin_s']),
            'honest_b_660_Pa': rat_info(j1a_undecl['b_660']),
            'honest_b_ramp_Pa': rat_info(j1a_undecl['b_ramp']),
            'honest_f_ramp_Pa': rat_info(f_ramp),
            'node1_dev_from_ref': rat_info(j1a_undecl['node1_dev']),
            'node661_dev_from_ref': rat_info(j1a_undecl['node661_dev']),
            'if_clock_undeclared_0': {
                'cli_decision': j1a_undecl['res']['decision'],
                'cli_reasons': j1a_undecl['res']['reasons'],
            },
            'if_clock_honestly_declared_0028s': {
                'cli_status': j1a_honest['res']['status'],
                'cli_decision_synthetic_only': j1a_honest['res']['decision'],
                'cli_reasons': j1a_honest['res']['reasons'],
            },
            'undeclared_dt_0025s_below_crit': {
                'cli_status': j1a_below_crit['res']['status'],
                'cli_decision_synthetic_only': j1a_below_crit['res']['decision'],
            },
        },
        'J1b_single_item_alignment_and_causality_violation': {
            'lag_decl_s': rat_info(R(1, 500)),
            'common_mode_lag_s': rat_info(dt_sys),
            'dx_true_s': rat_info(j1b_honest['dx_true_s']),
            'causal_margin_s': rat_info(j1b_honest['causal_margin_s']),
            'single_item_violated': True,
            'if_clock_honestly_declared_0028s': {
                'cli_decision': j1b_honest['res']['decision'],
                'cli_reasons': j1b_honest['res']['reasons'],
            },
            'if_clock_concealed_as_0_fallback_catch': {
                'cli_decision': j1b_concealed['res']['decision'],
                'cli_reasons': j1b_concealed['res']['reasons'],
            },
        },
    }


def case_j2_integral_budget_joint_fail(p):
    """J2 反例（真正单项全过但联合失败）：integral 法下 b=0.30 Pa 与协方差各自单项合格，联合超限。"""
    k_stiff, eta_visc, m_inert = R(80), R(100), R(1, 10)
    u_nodes, y_cells, tx, tf, _ = kv_smooth_control_trace(p, k_stiff, eta_visc, m_inert, 'integral')
    # 注：因退坡 10 ms 起速使 u[i]-p.u[i]=+1/9000（退坡节点盒左缩），本轨迹 sum_max_abs_dD = 1217/1000 = 1.217
    # （为 V_D=0.52 的 2.340x），故 b=0.30 Pa 单独 work_mean = 0.30 * 1.217 = 0.3651 Pa <= 0.442 Pa；
    # 协方差 0.06 + 179*0.25*1.6*0.002 = 0.2032 Pa <= 0.442 Pa；联合 0.5683 Pa > 0.442 Pa。
    b_unif = R(3, 10)
    blocks_joint_fail = [
        {'start': TR, 'stop': RAMP_START, 'b_Pa': str(b_unif), 'f_Pa': '0', 'g_per_s': '0'},
        {'start': RAMP_START, 'stop': RAMP_START + 1, 'b_Pa': str(b_unif), 'f_Pa': '12', 'g_per_s': '0.02'},
        {'start': RAMP_START + 1, 'stop': RAMP_STOP, 'b_Pa': str(b_unif), 'f_Pa': '1.6', 'g_per_s': '0.002'},
    ]
    blocks_bias_only = [
        {'start': TR, 'stop': RAMP_STOP, 'b_Pa': str(b_unif), 'f_Pa': '0', 'g_per_s': '0'},
    ]
    blocks_cov_only = [
        {'start': TR, 'stop': RAMP_START, 'b_Pa': '0', 'f_Pa': '0', 'g_per_s': '0'},
        {'start': RAMP_START, 'stop': RAMP_START + 1, 'b_Pa': '0', 'f_Pa': '12', 'g_per_s': '0.02'},
        {'start': RAMP_START + 1, 'stop': RAMP_STOP, 'b_Pa': '0', 'f_Pa': '1.6', 'g_per_s': '0.002'},
    ]

    def run(blocks, label):
        pb, tb, cb = build_synthetic_packet(
            method='integral', u_nodes=u_nodes, y_cells=y_cells,
            tx_centers=tx, tf_centers=tf,
            cell_spec={'front_mean_Pa': str(b_unif), 'blocks': blocks},
            trial=label,
        )
        return cli_readout.audit(pb, tb, cb)

    r_bias = run(blocks_bias_only, 'PREFLIGHT-J2-BIAS')
    r_cov = run(blocks_cov_only, 'PREFLIGHT-J2-COV')
    r_joint = run(blocks_joint_fail, 'PREFLIGHT-J2-JOINT')

    assert r_bias['status'] == 'SYNTHETIC_ONLY' and r_bias['decision'] != 'HOLD'
    assert r_cov['status'] == 'SYNTHETIC_ONLY' and r_cov['decision'] != 'HOLD'
    assert r_joint['decision'] == 'HOLD' and 'integral.work_with_covariance' in r_joint['reasons']

    return {
        'id': 'J2_integral_bias_plus_cov_joint_fail',
        'role': 'integral 法真正单项均过、联合超限反例（本轨迹 sum_max_abs_dD=1.217，放大 2.340x；零偏轨为 1.219 / 2.344x）',
        'trajectory_sum_max_abs_dD': rat_info(r_bias['cell']['work_mean_Pa'] / b_unif),
        'bias_only_pass': {
            'cli_status': r_bias['status'],
            'work_mean_Pa': rat_info(r_bias['cell']['work_mean_Pa']),
            'work_cap_Pa': rat_info(r_bias['cell']['work_cap_Pa']),
        },
        'covariance_only_pass': {
            'cli_status': r_cov['status'],
            'covariance_Pa': rat_info(r_cov['cell']['covariance_Pa']),
            'work_cap_Pa': rat_info(r_cov['cell']['work_cap_Pa']),
        },
        'joint_fail': {
            'cli_decision': r_joint['decision'],
            'cli_reasons': r_joint['reasons'],
            'work_mean_Pa': rat_info(r_joint['cell']['work_mean_Pa']),
            'covariance_Pa': rat_info(r_joint['cell']['covariance_Pa']),
            'work_plus_covariance_Pa': rat_info(r_joint['cell']['work_plus_covariance_Pa']),
            'work_cap_Pa': rat_info(r_joint['cell']['work_cap_Pa']),
        },
    }


def poly_eval(coeffs, x: R) -> R:
    val = R(0)
    for c in reversed(coeffs):
        val = val * x + c
    return val


def poly_add(a, b):
    n = max(len(a), len(b))
    return tuple((a[i] if i < len(a) else R(0)) + (b[i] if i < len(b) else R(0)) for i in range(n))


def poly_mul(a, b):
    res = [R(0)] * (len(a) + len(b) - 1)
    for i, ca in enumerate(a):
        for j, cb in enumerate(b):
            res[i + j] += ca * cb
    return tuple(res)


def poly_deriv(a):
    return tuple(R(i) * a[i] for i in range(1, len(a))) if len(a) > 1 else (R(0),)


def poly_int(coeffs, a: R, b: R) -> R:
    return sum(c * (b ** (p + 1) - a ** (p + 1)) / (p + 1) for p, c in enumerate(coeffs))


def poly_shift(coeffs, x0: R):
    """将 sum c_k (s - x0)^k 展开为 s 的标准多项式系数。"""
    res = (R(0),)
    pow_p = (R(1),)
    lin = (-x0, R(1))
    for c in coeffs:
        res = poly_add(res, tuple(c * p for p in pow_p))
        pow_p = poly_mul(pow_p, lin)
    return res


def make_4lobe_delta_segments(gap_start: R, h_l: R, v_p: R):
    """构造单格 [0, H] 内关于格心奇对称的 4 瓣 C1 分段二次位移微扰 delta_u(s)。

    每段表示为 (s_a, s_b, (c0, c1, c2))，满足 delta_u(s) = c0 + c1*s + c2*s^2。
    断言每处节点 C1 连续（位移与速度连续）、端点为零、且在中心力窗与位置窗恒为零。
    """
    s0 = gap_start
    s1, s2, s3, s4 = s0 + h_l, s0 + 2 * h_l, s0 + 3 * h_l, s0 + 4 * h_l
    s5 = H - s4
    s6, s7, s8, s9 = s5 + h_l, s5 + 2 * h_l, s5 + 3 * h_l, s5 + 4 * h_l
    assert s4 <= R(123, 1000) and s5 >= R(127, 1000), '4-lobe overlaps center force window'
    assert s9 <= R(243, 1000), '4-lobe overlaps position boxcar window'

    acc = v_p / h_l
    a_d = v_p * h_l
    zero = (R(0), R(0), R(0))
    segs = [
        (R(0), s0, zero),
        (s0, s1, poly_shift((R(0), R(0), acc / 2), s0)),
        (s1, s2, poly_shift((a_d / 2, v_p, -acc / 2), s1)),
        (s2, s3, poly_shift((a_d, R(0), -acc / 2), s2)),
        (s3, s4, poly_shift((a_d / 2, -v_p, acc / 2), s3)),
        (s4, s5, zero),
        (s5, s6, poly_shift((R(0), R(0), -acc / 2), s5)),
        (s6, s7, poly_shift((-a_d / 2, -v_p, acc / 2), s6)),
        (s7, s8, poly_shift((-a_d, R(0), acc / 2), s7)),
        (s8, s9, poly_shift((-a_d / 2, v_p, -acc / 2), s8)),
        (s9, H, zero),
    ]
    # 断言全程 C1 连续性与奇对称零均值
    for (_, sb, pa), (na, _, pb) in zip(segs, segs[1:]):
        assert sb == na
        assert poly_eval(pa, sb) == poly_eval(pb, na)
        assert poly_eval(poly_deriv(pa), sb) == poly_eval(poly_deriv(pb), na)
    assert sum(poly_int(p, a, b) for a, b, p in segs) == 0
    return segs


def simulate_kv_4lobe_stream(
    p, *, k_stiff: R, eta_visc: R, m_inert: R,
    tau_pre: R, corner_tau: R,
    dither_spec: tuple | None,
):
    """直接从真实分段多项式独立计算全部 841+840+840 三路曝光读数、连续真功、RMS、斜率与管偏。

    dither_spec = None 表示名义光滑轨；(gap_start, h_l, v_p) 表示在格 661..839 叠加 4 瓣 C1 微扰。
    绝不复用未扰动流冒充扰动流；所有读数、做功与误差量均从真实分段多项式积分导出。
    """
    tx, tf = nominal_centers()
    a_x = R(1, 250)  # 4 ms position boxcar
    a_f = R(1, 250)  # 4 ms center-force boxcar
    v_pre = R(1, 10)
    v_unl = R(1, 90)
    delta_segs = make_4lobe_delta_segments(*dither_spec) if dither_spec is not None else None

    def cell_u_segments(cell_idx: int):
        """返回格 cell_idx 在局时 s in [0, H] 上的分段二次多项式列表 [(sa, sb, (c0, c1, c2)), ...]。"""
        t0 = (cell_idx - TR) * H
        t1 = t0 + H
        if cell_idx < 40:
            t_p0, t_p1 = R(-120), R(-120) + 2 * tau_pre
            knots = sorted({R(0), H, *[t - t0 for t in (t_p0, t_p1) if t0 < t < t1]})
            out = []
            for sa, sb in zip(knots, knots[1:]):
                mid = t0 + (sa + sb) / 2
                if mid < t_p1:
                    c = v_pre / (4 * tau_pre)
                    out.append((sa, sb, poly_shift((R(0), R(0), c), t_p0 - t0)))
                else:
                    out.append((sa, sb, (v_pre * (t0 - t_p0 - tau_pre), v_pre, R(0))))
            return out
        if cell_idx == 40 and tau_pre > 0:
            t_p2, t_p3 = R(-110), R(-110) + 2 * tau_pre
            s_end = t_p3 - t0
            c = v_pre / (4 * tau_pre)
            return [
                (R(0), s_end, poly_shift((R(1), R(0), -c), s_end)),
                (s_end, H, (R(1), R(0), R(0))),
            ]
        if cell_idx < RAMP_START:
            return [(R(0), H, (R(1), R(0), R(0)))]
        if cell_idx == RAMP_START:
            if corner_tau == 0:
                return [(R(0), H, (R(1), -v_unl, R(0)))]
            c = v_unl / (2 * corner_tau)
            return [
                (R(0), corner_tau, (R(1), R(0), -c)),
                (corner_tau, H, (R(1) + v_unl * corner_tau / 2, -v_unl, R(0))),
            ]
        # 退坡内格 661..839
        u_start = R(1) - v_unl * (t0 - R(45) - corner_tau / 2)
        base = (u_start, -v_unl, R(0))
        if delta_segs is None:
            return [(R(0), H, base)]
        return [(sa, sb, poly_add(base, dp)) for sa, sb, dp in delta_segs]

    def window_avg_poly(segs, wa: R, wb: R, transform) -> R:
        total = R(0)
        for sa, sb, up in segs:
            la, lb = max(sa, wa), min(sb, wb)
            if la < lb:
                total += poly_int(transform(up), la, lb)
        return total / (wb - wa)

    def sigma_poly(up):
        vp = poly_deriv(up)
        return poly_add(tuple(k_stiff * c for c in up), tuple(eta_visc * c for c in vp))

    def yraw_poly(up):
        sp = sigma_poly(up)
        ap = poly_deriv(poly_deriv(up))
        return poly_add(sp, tuple(m_inert * c for c in ap))

    u_pos_boxcar = [None] * 841
    y_integral = []
    y_center = []
    w_true = R(0)
    max_tube_all = R(0)
    max_tube_work = R(0)
    max_speed_all = R(0)
    max_slope_front_to_T = R(0)
    non_monotonic_unload_steps = 0
    cell_rms = {}  # cell_idx -> (f_hi, g_hi)

    for k in range(840):
        t0 = (k - TR) * H
        segs = cell_u_segments(k)
        # 位置箱形曝光：格 0 包含节点 0 (向内 0.005) 与节点 1 (0.245)，其余格 k 包含节点 k+1 (0.245)
        if k == 0:
            u_pos_boxcar[0] = window_avg_poly(segs, R(3, 1000), R(7, 1000), lambda up: up)
        u_pos_boxcar[k + 1] = window_avg_poly(segs, R(243, 1000), R(247, 1000), lambda up: up)

        # 力整格箱形积分 & 4 ms 中心力箱形曝光
        y_bar = window_avg_poly(segs, R(0), H, yraw_poly)
        y_cen = window_avg_poly(segs, R(123, 1000), R(127, 1000), yraw_poly)
        y_integral.append(y_bar)
        y_center.append(y_cen)

        # 参考轨迹 u^0(s) = p.u[k] - (p.steps[k]/H)*s
        ref_poly = (p.u[k], -p.steps[k] / H, R(0))

        v_bar = R(0)
        v2_int = R(0)
        y2_int = R(0)
        for sa, sb, up in segs:
            vp = poly_deriv(up)
            sp = sigma_poly(up)
            yp = yraw_poly(up)
            # 1) 精确管偏 max |u(s) - u^0(s)|
            diff = poly_add(up, tuple(-c for c in ref_poly))
            pts = [sa, sb]
            if len(diff) >= 3 and diff[2] != 0:
                sv = -diff[1] / (2 * diff[2])
                if sa < sv < sb:
                    pts.append(sv)
            seg_tube = max(abs(poly_eval(diff, s)) for s in pts)
            if seg_tube > max_tube_all:
                max_tube_all = seg_tube
            if k >= TR and seg_tube > max_tube_work:
                max_tube_work = seg_tube

            # 2) 精确速度与卸载单调性
            va, vb = poly_eval(vp, sa), poly_eval(vp, sb)
            max_speed_all = max(max_speed_all, abs(va), abs(vb))
            if k >= RAMP_START and (va > 0 or vb > 0):
                non_monotonic_unload_steps += 1

            # 3) [-10, 90] s (格 440..839) 精确最大力斜率 |sigma_dot|（m=0 时 yraw_dot == sigma_dot）
            if k >= 440:
                ds = poly_deriv(sp)
                max_slope_front_to_T = max(max_slope_front_to_T, abs(poly_eval(ds, sa)), abs(poly_eval(ds, sb)))

            # 4) [0, 90] s (格 480..839) 精确连续取回功 W = -int sigma(s)*u_dot(s) ds（含全部弹性、黏性与交叉项）
            if k >= TR:
                w_true -= poly_int(poly_mul(sp, vp), sa, sb)
                v_bar += poly_int(vp, sa, sb)
                v2_int += poly_int(poly_mul(vp, vp), sa, sb)
                y2_int += poly_int(poly_mul(yp, yp), sa, sb)

        if k >= TR:
            v_bar /= H
            g2 = max(R(0), v2_int / H - v_bar * v_bar)
            f2 = max(R(0), y2_int / H - y_bar * y_bar)
            cell_rms[k] = (ceil_sqrt_rat(f2), ceil_sqrt_rat(g2))

    return {
        'u_pos_boxcar': u_pos_boxcar,
        'y_integral': y_integral,
        'y_center': y_center,
        'tx': tx,
        'tf': tf,
        'w_true': w_true,
        'max_tube_all': max_tube_all,
        'max_tube_work': max_tube_work,
        'max_speed_all': max_speed_all,
        'max_slope_front_to_T': max_slope_front_to_T,
        'non_monotonic_unload_steps': non_monotonic_unload_steps,
        'cell_rms': cell_rms,
    }


def case_w1_identical_readings_different_work_c1_kv(p):
    """W1：被动 C1 Kelvin-Voigt 三路同读数异功对（从真实分段多项式独立推算双轨三路读数、做功与 RMS）。"""
    k_stiff, m_inert = R(80), R(1, 10)
    tau_pre = R(1, 200)          # 0.005 s（10 ms 预载起停平滑，使全程 [-120, 90] s 为 C1 绝对连续速度）
    corner_tau = R(1, 100)       # 0.01 s（退坡首格 660 线性起速）
    gap_start, h_l, v_p = R(1, 50), R(1, 50), R(1, 90)
    n_cells = RAMP_STOP - (RAMP_START + 1)  # 179
    expected_vdot2_per_cell = R(1, 151875)

    subcases = {}
    tube_work_verified = None
    tube_all_verified = None
    peak_speed_verified = None

    for key, eta_val, expect_honest_admissible in [
        ('within_budget_eta_300', R(300), True),
        ('exceeds_budget_eta_500', R(500), False),
    ]:
        sim_nom = simulate_kv_4lobe_stream(
            p, k_stiff=k_stiff, eta_visc=eta_val, m_inert=m_inert,
            tau_pre=tau_pre, corner_tau=corner_tau, dither_spec=None,
        )
        sim_dit = simulate_kv_4lobe_stream(
            p, k_stiff=k_stiff, eta_visc=eta_val, m_inert=m_inert,
            tau_pre=tau_pre, corner_tau=corner_tau, dither_spec=(gap_start, h_l, v_p),
        )
        # 逐点断言双轨从各自真实分段多项式推得的三路曝光读数精确全同
        assert sim_nom['u_pos_boxcar'] == sim_dit['u_pos_boxcar']
        assert sim_nom['y_integral'] == sim_dit['y_integral']
        assert sim_nom['y_center'] == sim_dit['y_center']
        assert sim_dit['non_monotonic_unload_steps'] == 0
        # 断言退坡段精确管偏为 1/18000 + 1/4500 = 1/3600（全程含预载 10 ms 平滑为 1/2000）
        assert sim_dit['max_tube_work'] == R(1, 3600), sim_dit['max_tube_work']
        assert sim_dit['max_tube_all'] == R(1, 2000), sim_dit['max_tube_all']
        tube_work_verified = sim_dit['max_tube_work']
        tube_all_verified = sim_dit['max_tube_all']
        peak_speed_verified = sim_dit['max_speed_all']

        # 断言独立分段积分所得真功差精确等于 -eta * 179 / 151875（零遗漏交叉功）
        delta_w = sim_dit['w_true'] - sim_nom['w_true']
        assert delta_w == -eta_val * n_cells * expected_vdot2_per_cell
        assert sim_dit['max_slope_front_to_T'] > R(5)  # 不满足 center 合同 L_f <= 5

        f660, g660 = sim_dit['cell_rms'][RAMP_START]
        f_dit, g_dit = sim_dit['cell_rms'][RAMP_START + 1]
        f_nom_ramp, g_nom_ramp = sim_nom['cell_rms'][RAMP_START + 1]
        assert g_nom_ramp == 0

        # 1) 假申报负对照（未核查格内波动，仅按名义零抖动虚报 g=0）
        blocks_false = [
            {'start': TR, 'stop': RAMP_START, 'b_Pa': '0', 'f_Pa': '0', 'g_per_s': '0'},
            {'start': RAMP_START, 'stop': RAMP_START + 1, 'b_Pa': '0', 'f_Pa': str(f660), 'g_per_s': str(g660)},
            {'start': RAMP_START + 1, 'stop': RAMP_STOP, 'b_Pa': '0', 'f_Pa': str(f_nom_ramp), 'g_per_s': '0'},
        ]
        # 2) 真申报（如实申报由独立证据核证的扰动流精确 RMS）
        blocks_honest = [
            {'start': TR, 'stop': RAMP_START, 'b_Pa': '0', 'f_Pa': '0', 'g_per_s': '0'},
            {'start': RAMP_START, 'stop': RAMP_START + 1, 'b_Pa': '0', 'f_Pa': str(f660), 'g_per_s': str(g660)},
            {'start': RAMP_START + 1, 'stop': RAMP_STOP, 'b_Pa': '0', 'f_Pa': str(f_dit), 'g_per_s': str(g_dit)},
        ]

        pb_nom, tb_nom, cb_nom = build_synthetic_packet(
            method='integral', u_nodes=sim_nom['u_pos_boxcar'], y_cells=sim_nom['y_integral'],
            tx_centers=sim_nom['tx'], tf_centers=sim_nom['tf'],
            cell_spec={'front_mean_Pa': '0', 'blocks': blocks_false}, trial=f'W1-{key}-NOM',
        )
        pb_false, tb_false, cb_false = build_synthetic_packet(
            method='integral', u_nodes=sim_dit['u_pos_boxcar'], y_cells=sim_dit['y_integral'],
            tx_centers=sim_dit['tx'], tf_centers=sim_dit['tf'],
            cell_spec={'front_mean_Pa': '0', 'blocks': blocks_false}, trial=f'W1-{key}-FALSE-CERT',
        )
        pb_hon, tb_hon, cb_hon = build_synthetic_packet(
            method='integral', u_nodes=sim_dit['u_pos_boxcar'], y_cells=sim_dit['y_integral'],
            tx_centers=sim_dit['tx'], tf_centers=sim_dit['tf'],
            cell_spec={'front_mean_Pa': '0', 'blocks': blocks_honest}, trial=f'W1-{key}-HONEST-CERT',
        )
        r_nom = cli_readout.audit(pb_nom, tb_nom, cb_nom)
        r_false = cli_readout.audit(pb_false, tb_false, cb_false)
        r_honest = cli_readout.audit(pb_hon, tb_hon, cb_hon)

        assert r_nom['status'] == 'SYNTHETIC_ONLY' and r_nom['decision'] != 'HOLD'
        assert r_false['status'] == 'SYNTHETIC_ONLY' and r_false['report']['Y_Pa'] == r_nom['report']['Y_Pa']
        if expect_honest_admissible:
            assert abs(delta_w) <= r_honest['cell']['work_cap_Pa']
            assert r_honest['status'] == 'SYNTHETIC_ONLY' and r_honest['decision'] != 'HOLD'
        else:
            assert abs(delta_w) > r_honest['cell']['work_cap_Pa']
            assert r_honest['decision'] == 'HOLD' and 'integral.work_with_covariance' in r_honest['reasons']

        subcases[key] = {
            'eta_Pa_s': str(eta_val),
            'endpoints_placeholder_only': True,
            'simulated_kv_LB_at_001_rad_s_Pa': str(eta_val * R(1, 100)),
            'admissible_under_honest_integral': expect_honest_admissible,
            'admissible_under_center': False,
            'max_force_slope_front_to_T_Pa_s': rat_info(sim_dit['max_slope_front_to_T']),
            'naive_f0_is_false_certificate_negative_control': True,
            'discrete_reading_diff_all_3_channels': '0 (经双轨真实分段多项式独立积分断言：841+840+840 全等)',
            'true_work_nominal_Pa': rat_info(sim_nom['w_true']),
            'true_work_dithered_Pa': rat_info(sim_dit['w_true']),
            'hidden_work_diff_Pa': rat_info(delta_w),
            'frozen_work_cov_cap_Pa': rat_info(r_honest['cell']['work_cap_Pa']),
            'exceeds_frozen_budget': not expect_honest_admissible,
            'cell_661_839_exact_f_hi_Pa': rat_info(f_dit),
            'cell_661_839_exact_g_hi_per_s': rat_info(g_dit),
            'cli_if_false_unmonitored_declaration': {
                'certificate_validity': 'FALSE_COVARIANCE_NEGATIVE_CONTROL / CONTRACT_VIOLATING',
                'status': r_false['status'],
                'decision_synthetic_only': r_false['decision'],
                'Y_Pa': rat_info(r_false['report']['Y_Pa']),
            },
            'cli_if_honest_independent_evidence_declaration': {
                'certificate_validity': 'HONEST_CONTRACT_DECLARATION',
                'status': r_honest['status'],
                'decision': r_honest['decision'],
                'reasons': r_honest['reasons'],
                'covariance_Pa': rat_info(r_honest['cell']['covariance_Pa']),
            },
        }

    return {
        'id': 'W1_identical_readings_different_work_C1_KV',
        'role': '被动 C1 Kelvin-Voigt 三路同读数异功对（含残余惯量 m=0.1；明确区分真申报合同内合法对 vs 假申报协方差负对照）',
        'si_port_normalization': 'unit-scaled shear (gap=1 m, area=1 m^2, at_trigger=1 m => gamma*=1, J_per_Pa=1 J/Pa, Pa_per_load=1 Pa/N)',
        'endpoints_placeholder_only': True,
        'perturbation_invariants': {
            'cells_perturbed': f'{RAMP_START + 1}..{RAMP_STOP - 1} ({n_cells} cells)',
            'c1_velocity_interval': '[-120, 90] s（含 [-10, 90] s 前窗与计功全段，预载拐角 10 ms 平滑）',
            'max_tube_excursion_work_window_0_to_90s': rat_info(tube_work_verified),
            'max_tube_excursion_full_210s': rat_info(tube_all_verified),
            'peak_speed_all_per_s': rat_info(peak_speed_verified),
            'extra_tv': '0 (严格单调卸载)',
            'inertia_mean_and_work_shift': '0',
        },
        'subcases': subcases,
    }


def case_w2_passive_c1_kv_dual_valid_pair(p):
    """W2 重构（专审替代解）：真正被动、C1 绝对连续、三路精确同读数的 center + integral 双合法 KV 对。

    参数：k=80 Pa, eta=7 Pa*s, m=0（m=0 为保持 center 合同全局 Lipschitz L_f <= 5 Pa/s 所必需），
    预载拐角 10 ms 平滑（tau_pre=0.005 s），格 660 退坡起速平滑 tau=0.02 s，
    格 661..839 叠加 4 瓣奇对称 C1 微扰（[0.01,0.06],[0.06,0.11],[0.14,0.19],[0.19,0.24]，h_l=0.025 s, v_p=1/90 /s）。
    """
    k_stiff, eta_visc, m_inert = R(80), R(7), R(0)
    tau_pre = R(1, 200)          # 0.005 s（10 ms 预载起停平滑，全程 C1）
    corner_tau = R(1, 50)        # 0.02 s（格 660 起速平滑，max |sigma_dot| = 43/9 <= 5）
    gap_start, h_l, v_p = R(1, 100), R(1, 40), R(1, 90)
    n_cells = RAMP_STOP - (RAMP_START + 1)  # 179

    sim_nom = simulate_kv_4lobe_stream(
        p, k_stiff=k_stiff, eta_visc=eta_visc, m_inert=m_inert,
        tau_pre=tau_pre, corner_tau=corner_tau, dither_spec=None,
    )
    sim_dit = simulate_kv_4lobe_stream(
        p, k_stiff=k_stiff, eta_visc=eta_visc, m_inert=m_inert,
        tau_pre=tau_pre, corner_tau=corner_tau, dither_spec=(gap_start, h_l, v_p),
    )

    # 断言双轨从各自真实分段多项式独立推算的三路读数精确全同
    assert sim_nom['u_pos_boxcar'] == sim_dit['u_pos_boxcar']
    assert sim_nom['y_integral'] == sim_dit['y_integral']
    assert sim_nom['y_center'] == sim_dit['y_center']
    assert sim_dit['non_monotonic_unload_steps'] == 0
    # 断言精确全局最大力斜率（格 660: 43/9, 格 661..839: 44/9 <= 5）、精确管偏（7/18000）与精确功差（-1253/121500）
    assert sim_nom['max_slope_front_to_T'] == R(43, 9), sim_nom['max_slope_front_to_T']
    assert sim_dit['max_slope_front_to_T'] == R(44, 9), sim_dit['max_slope_front_to_T']
    assert sim_dit['max_tube_work'] == R(7, 18000), sim_dit['max_tube_work']
    assert sim_dit['max_tube_all'] == R(1, 2000), sim_dit['max_tube_all']
    delta_w = sim_dit['w_true'] - sim_nom['w_true']
    assert delta_w == R(-1253, 121500), delta_w

    f660, g660 = sim_dit['cell_rms'][RAMP_START]
    f_dit, g_dit = sim_dit['cell_rms'][RAMP_START + 1]
    f_nom_ramp, g_nom_ramp = sim_nom['cell_rms'][RAMP_START + 1]
    assert g_nom_ramp == 0

    blocks_nom = [
        {'start': TR, 'stop': RAMP_START, 'b_Pa': '0', 'f_Pa': '0', 'g_per_s': '0'},
        {'start': RAMP_START, 'stop': RAMP_START + 1, 'b_Pa': '0', 'f_Pa': str(f660), 'g_per_s': str(g660)},
        {'start': RAMP_START + 1, 'stop': RAMP_STOP, 'b_Pa': '0', 'f_Pa': str(f_nom_ramp), 'g_per_s': '0'},
    ]
    blocks_dit = [
        {'start': TR, 'stop': RAMP_START, 'b_Pa': '0', 'f_Pa': '0', 'g_per_s': '0'},
        {'start': RAMP_START, 'stop': RAMP_START + 1, 'b_Pa': '0', 'f_Pa': str(f660), 'g_per_s': str(g660)},
        {'start': RAMP_START + 1, 'stop': RAMP_STOP, 'b_Pa': '0', 'f_Pa': str(f_dit), 'g_per_s': str(g_dit)},
    ]

    # 对名义轨与扰动轨分别执行真实 CLI 1.2 center 与 integral 四路实跑核验
    cli_runs = {}
    for label, sim, blocks in [
        ('nominal', sim_nom, blocks_nom),
        ('dithered', sim_dit, blocks_dit),
    ]:
        pb_c, tb_c, cb_c = build_synthetic_packet(
            method='center', u_nodes=sim['u_pos_boxcar'], y_cells=sim['y_center'],
            tx_centers=sim['tx'], tf_centers=sim['tf'],
            meter_overrides={'inertia_abs_Pa_s2': '0', 'residual_mass_kg': '0'},
            cell_spec={'force_error_Pa': '0.2', 'signal_L_Pa_s': '5'},
            trial=f'W2-{label.upper()}-CENTER',
        )
        rc = cli_readout.audit(pb_c, tb_c, cb_c)
        assert rc['status'] == 'SYNTHETIC_ONLY' and rc['decision'] != 'HOLD', rc['reasons']

        pb_i, tb_i, cb_i = build_synthetic_packet(
            method='integral', u_nodes=sim['u_pos_boxcar'], y_cells=sim['y_integral'],
            tx_centers=sim['tx'], tf_centers=sim['tf'],
            meter_overrides={'inertia_abs_Pa_s2': '0', 'residual_mass_kg': '0'},
            cell_spec={'front_mean_Pa': '0', 'blocks': blocks},
            trial=f'W2-{label.upper()}-INTEGRAL',
        )
        ri = cli_readout.audit(pb_i, tb_i, cb_i)
        assert ri['status'] == 'SYNTHETIC_ONLY' and ri['decision'] != 'HOLD', ri['reasons']
        cli_runs[label] = {
            'center_status': rc['status'],
            'center_decision_synthetic_only': rc['decision'],
            'center_Y_Pa': rat_info(rc['report']['Y_Pa']),
            'integral_status': ri['status'],
            'integral_decision_synthetic_only': ri['decision'],
            'integral_Y_Pa': rat_info(ri['report']['Y_Pa']),
            'integral_covariance_Pa': rat_info(ri['cell']['covariance_Pa']),
        }

    assert cli_runs['nominal']['center_Y_Pa'] == cli_runs['dithered']['center_Y_Pa']
    assert cli_runs['nominal']['integral_Y_Pa'] == cli_runs['dithered']['integral_Y_Pa']

    return {
        'id': 'W2_passive_c1_kv_dual_valid_pair',
        'role': '真正被动、C1 绝对连续、三路精确同读数的 center + integral 双合法 Kelvin-Voigt 对（m=0 为保持 center 全局 L_f<=5 所必需）',
        'passive_constitutive_claim': True,
        'endpoints_placeholder_only': True,
        'si_port_normalization': 'unit-scaled shear (gap=1 m, area=1 m^2, at_trigger=1 m => gamma*=1, J_per_Pa=1 J/Pa, Pa_per_load=1 Pa/N)',
        'model': {'type': 'passive_C1_Kelvin_Voigt', 'k_Pa': str(k_stiff), 'eta_Pa_s': str(eta_visc),
                  'm_Pa_s2': '0', 'simulated_kv_LB_at_001_rad_s_Pa': str(eta_visc * R(1, 100)),
                  'corner_tau_s': str(corner_tau), 'half_lobe_s': str(h_l), 'v_p_per_s': str(v_p)},
        'admissible_under_honest_center': True,
        'admissible_under_honest_integral': True,
        'discrete_reading_diff_all_3_channels': '0 (经双轨真实分段多项式独立积分断言：841+840+840 全等)',
        'max_slope_nominal_front_to_T_Pa_s': rat_info(sim_nom['max_slope_front_to_T']),
        'max_slope_dithered_front_to_T_Pa_s': rat_info(sim_dit['max_slope_front_to_T']),
        'max_tube_excursion_work_window_0_to_90s': rat_info(sim_dit['max_tube_work']),
        'max_tube_excursion_full_210s': rat_info(sim_dit['max_tube_all']),
        'true_work_nominal_Pa': rat_info(sim_nom['w_true']),
        'true_work_dithered_Pa': rat_info(sim_dit['w_true']),
        'pair_true_work_diff_Pa': rat_info(delta_w),
        'cell_660_exact_f_g': {'f_hi_Pa': rat_info(f660), 'g_hi_per_s': rat_info(g660)},
        'cell_661_839_dithered_exact_f_g': {'f_hi_Pa': rat_info(f_dit), 'g_hi_per_s': rat_info(g_dit)},
        'cli_runs': cli_runs,
    }


def residual_budget_after_ideal_integrator(p, limits):
    """硬件提供理想整格积分仪与理想箱形曝光核后，冻结 PU1 (j=1) 预算中仍剩余的全部误差账本。"""
    zero_u = list(p.u)
    qboxes = cli_ud1.qboxes(p, zero_u, limits['xi'])
    sum_max_dd = R(0)
    for i in range(TR, RAMP_STOP):
        left, right = qboxes[i - TR:i - TR + 2]
        dd = p.steps[i]
        sum_max_dd += max(abs(dd + left[0] - right[1]), abs(dd + left[1] - right[0]))

    dp = limits['dP_Pa']
    di = limits['dI_Pa']
    work_cap = limits['r_Pa'] * limits['V_D']
    unif_b_cap = work_cap / sum_max_dd
    return {
        'program': 'PU1',
        'j': 1,
        'frozen_r_Pa': rat_info(limits['r_Pa']),
        'frozen_V_D': rat_info(limits['V_D']),
        'frozen_work_cov_cap_Pa': rat_info(work_cap),
        'frozen_cli_xi_guard': rat_info(limits['xi']),
        'frozen_cli_sum_max_abs_dD_zero_dev': rat_info(sum_max_dd),
        'frozen_cli_inflation_over_VD_zero_dev': rat_info(sum_max_dd / limits['V_D']),
        'frozen_cli_uniform_b_max_Pa': rat_info(unif_b_cap),
        'irreducible_even_if_ideal_integrator_b0': {
            '1_subcell_covariance_channel': 'sum(h_c * f_i * g_i) <= 0.442 Pa — 硬件积分输出抹平格内波动，须有独立证据（如高速监测或物理带宽证书）核证 f_i, g_i',
            '2_open_path_K_gate_locked_by_xi_00011': 'K_obs <= 2 Pa — 即使编码器点误差=0，冻结 CLI 1.2 仍按 limits[xi]=0.0011 计算 qboxes',
            '3_time_drift_work_Pa': rat_info(dp['drift']),
            '4_front_window_residual_Pa': rat_info(dp['front_residual']),
            '5_kinetic_and_front_inertia_Pa': rat_info(dp['kinetic'] + dp['front_inertia']),
            '6_other_work_Pa': rat_info(dp['other_work']),
            '7_I_side_drift_and_momentum_Pa': rat_info(di['drift'] + di['momentum'] + di['front_inertia']),
        },
    }


def blank_preflight_template(method: str | None = None):
    """严格留空的干实验预检输入模板（封闭键集；所有数值须为十进制或有理数字符串，禁 JSON 浮点/科学计数/NaN）。"""
    return {
        'schema': 'UD1-preflight/1',
        'program': 'PU1',
        'j': 1,
        'method': method,
        'port_and_motion_limits': {
            'zero_mode': None,
            'port': None,
            'declared_residual_inertia_from_mass_Pa_s2': None,
            'tube': None,
            'last_cone_per_s': None,
            'speed_per_s': None,
            'tv_all': None,
            'tv_clamp': None,
            'tv_d_to_T': None,
        },
        'empty_and_stimulus_blank': {
            'slope_Pa_s': None,
            'force_error_Pa': None,
            'front_mean_Pa': None,
            'residual_inertia_Pa_s2': None,
            'other_work_Pa': None,
            'position_clock_s': None,
            'force_clock_s': None,
            'position_width_s': None,
            'force_width_s': None,
            'causal_exposure_certified': None,
        },
        'pre_crosslinked_same_trajectory_control': {
            'gain_low': None,
            'gain_high': None,
            'position_error': None,
            'amplitude_rel_error': None,
            'max_position_center_offset_s': None,
            'min_position_lag_s': None,
            'max_force_center_offset_s': None,
            'measured_signal_L_Pa_s': None,
            'measured_uniform_b_Pa': None,
            'measured_total_covariance_Pa': None,
            'covariance_empirically_measured': None,
            'same_trajectory_cli_1_2_passed': None,
            'high_bw_motion_monitor_certified': None,
            'high_bw_force_monitor_certified': None,
        },
        'external_audit_binding': {
            'operator': None,
            'reviewer': None,
            'blank_evidence_sha256': None,
            'control_evidence_sha256': None,
        },
    }


def preflight_schema_guide():
    """与校验器同源的中文填表规范与 CLI 1.2 口径映射（防误填、防双重扣税）。"""
    return {
        'schema': 'UD1-preflight/1',
        'fixed_contract': {'program': 'PU1', 'j': 1, 'methods': ['center', 'integral']},
        'literal_rules': {
            'numbers': '仅接受十进制字符串、有理数字符串或整数（如 "0.005"、"1/200"、0），严禁 JSON 浮点、科学计数法、布尔值、NaN/Infinity、重复键与多余字段',
            'unused_method_fields': '选 integral 时 force_error_Pa 与 measured_signal_L_Pa_s 必须为 null；选 center 时 front_mean_Pa、measured_uniform_b_Pa、measured_total_covariance_Pa 与 covariance_empirically_measured 必须为 null',
            'four_statuses': [
                'INPUT_ERROR: 读写/JSON/契约/多余键/错类型/脏字段错误（非仪器物理失败）',
                'FAIL_ACQUISITION_CHAIN: 任一已提供参数明确越过冻结 PU1 j=1 硬门（优先级高于 PENDING_PROOF）',
                'PENDING_PROOF: 无输入错、无已知越限，但仍有待证 null 项（待证，非物理失败）',
                'ACQUISITION_PREFLIGHT_PASS_CONDITIONAL: 全部预检项达标且绑定外部摘要（不替代 readout.py 1.2 与带载成胶准入）',
            ],
        },
        'clock_definitions_aligned_with_cli_1_2': {
            'position_clock_s': '位置通道剩余时钟不确定度（不含名义偏移，<= 0.003 s）',
            'max_position_center_offset_s': '实报位置中心相对名义目标（首点 t0+0.005 s，其余 t_i-0.005 s）的最大绝对偏移（不含 position_clock_s；CLI 1.2 总偏斜 = offset + position_clock_s <= 0.003 s）',
            'min_position_lag_s': '实报位置中心相对节点的最小向内/向过去提前量（须满足 |min_lag-0.005|<=0.003、|min_lag-0.005|+position_clock_s<=0.003、|min_lag-0.005|<=max_position_center_offset_s 且 >= position_clock_s + position_width_s/2）',
            'force_clock_s': '力通道剩余时钟不确定度（不含格中点偏移，<= 0.003 s）',
            'max_force_center_offset_s': '实报力中心相对 t_i+0.125 s 的最大绝对偏移（不含 force_clock_s；CLI 1.2 总偏斜 = offset + force_clock_s <= 0.003 s；支持半径 = 总偏斜 + force_width_s/2）',
        },
    }


def evaluate_preflight(payload, limits: dict, sum_max_dd: R) -> dict:
    """严格四态 fail-closed 预检：INPUT_ERROR > FAIL_ACQUISITION_CHAIN > PENDING_PROOF > PASS_CONDITIONAL。"""
    reg = limits['registered']
    input_errors = []
    failed = []
    pending = []
    passed = []

    def make_out(status):
        return {
            'status': status,
            'scope': 'ACQUISITION_CHAIN_PREFLIGHT_ONLY_NOT_PHYSICAL_VERDICT',
            'self_declared_warning': '本预检不打开外部凭据原件、不验签、不替代 readout.py 1.2 正式判读与带载成胶准入；未知项 fail-closed 为 PENDING_PROOF。',
            'input_error_count': len(input_errors),
            'failed_count': len(failed),
            'pending_count': len(pending),
            'passed_count': len(passed),
            'input_errors': input_errors,
            'failed': failed,
            'pending': pending,
            'passed': passed,
            'unprovable_by_841_840_log_alone': [
                'continuous_tube_speed_tv_between_nodes',
                'subcell_true_work_covariance_f_g',
                'firmware_causal_exposure_kernel',
                'gelating_specimen_E0_001rads_box_and_clamp_stiffening',
            ],
        }

    if not isinstance(payload, dict):
        input_errors.append('root: 必须为 JSON 对象')
        return make_out('INPUT_ERROR')

    extra_root = sorted(set(payload) - ROOT_KEYS)
    missing_root = sorted(ROOT_KEYS - set(payload))
    if extra_root:
        input_errors.append(f'root: 存在未登记/错单位字段 {", ".join(extra_root)}')
    if missing_root:
        input_errors.append(f'root: 缺少顶层字段 {", ".join(missing_root)}')

    # 顶层契约硬校验（拒错 schema / 错程序 / 错档位 / 布尔或浮点 j）
    if payload.get('schema') != 'UD1-preflight/1':
        input_errors.append(f'schema: 必须为 "UD1-preflight/1"，当前为 {payload.get("schema")!r}')
    if payload.get('program') != 'PU1':
        input_errors.append(f'program: 冻结预检仅适用 "PU1"，当前为 {payload.get("program")!r}')
    jv = payload.get('j')
    if type(jv) is not int or jv != 1:
        input_errors.append(f'j: 冻结预检仅适用整数 1，当前为 {jv!r} ({type(jv).__name__})')

    method = payload.get('method')
    if method is None:
        pending.append('method: 尚未事前锁定 center 或 integral（待证）')
    elif method not in ('center', 'integral'):
        input_errors.append(f'method: 非法枚举 {method!r}，仅允许 "center"、"integral" 或 null')

    # 四大子节封闭键集校验（绝不用 or {} 掩盖非对象）
    sections = {}
    for sec_name, expected_keys in (
        ('port_and_motion_limits', PORT_MOTION_KEYS),
        ('empty_and_stimulus_blank', BLANK_KEYS),
        ('pre_crosslinked_same_trajectory_control', CONTROL_KEYS),
        ('external_audit_binding', BINDING_KEYS),
    ):
        sec = payload.get(sec_name)
        if not isinstance(sec, dict):
            input_errors.append(f'{sec_name}: 必须为 JSON 对象，当前为 {type(sec).__name__}')
            sections[sec_name] = None
            continue
        extra = sorted(set(sec) - expected_keys)
        missing = sorted(expected_keys - set(sec))
        if extra:
            input_errors.append(f'{sec_name}: 含未登记字段 {", ".join(extra)}')
        if missing:
            input_errors.append(f'{sec_name}: 缺少字段 {", ".join(missing)}')
        sections[sec_name] = sec

    if input_errors and any(v is None for v in sections.values()):
        return make_out('INPUT_ERROR')

    pm = sections['port_and_motion_limits'] or {}
    blank = sections['empty_and_stimulus_blank'] or {}
    ctrl = sections['pre_crosslinked_same_trajectory_control'] or {}
    bind = sections['external_audit_binding'] or {}

    def num_field(sec: dict, key: str, label: str, *, allow_zero: bool = True):
        if key not in sec:
            return None
        val = sec[key]
        if val is None:
            pending.append(f'{label}: 未提供独立标定值（待证）')
            return None
        if isinstance(val, bool) or type(val) not in (str, int):
            input_errors.append(f'{label}: 须为十进制/有理数字符串或整数，禁止浮点/布尔 ({val!r})')
            return None
        try:
            x = cli_readout.number(val, label)
        except ValueError:
            input_errors.append(f'{label}: 非法数字字面量 {val!r}（禁用科学计数法与非数字串）')
            return None
        if x < 0 or (not allow_zero and x <= 0):
            input_errors.append(f'{label}: 取值范围非法 ({val!r})')
            return None
        return x

    def require_null_unused(sec: dict, key: str, label: str):
        if key in sec and sec[key] is not None:
            input_errors.append(f'{label}: 当前 method={method!r} 下该字段必须为 null，当前为 {sec[key]!r}')

    def bool_field(sec: dict, key: str, label: str):
        if key not in sec:
            return None
        val = sec[key]
        if val is None:
            pending.append(f'{label}: 未提供独立核证（待证）')
            return None
        if not isinstance(val, bool):
            input_errors.append(f'{label}: 必须为布尔值 true/false 或 null，当前为 {val!r}')
            return None
        if not val:
            failed.append(f'{label}: 独立核查未通过 (false)')
        else:
            passed.append(label)
        return val

    def id_field(sec: dict, key: str, label: str):
        if key not in sec:
            return None
        val = sec[key]
        if val is None:
            pending.append(f'{label}: 未填写（待证）')
            return None
        if not isinstance(val, str) or not ID_RE.fullmatch(val):
            input_errors.append(f'{label}: 非法 ID 字面量 {val!r}')
            return None
        return val

    def sha_field(sec: dict, key: str, label: str):
        if key not in sec:
            return None
        val = sec[key]
        if val is None:
            pending.append(f'{label}: 缺少外部标定原件 SHA-256（待证）')
            return None
        if not isinstance(val, str) or not SHA_RE.fullmatch(val) or len(set(val)) <= 1:
            input_errors.append(f'{label}: 非法 64 位小写十六进制 SHA-256 ({val!r})')
            return None
        passed.append(label)
        return val

    # 1) 端口、零偏模式与连续运动上限（对齐 CLI 1.2 qualification & port_scale）
    zm = pm.get('zero_mode')
    if zm is None:
        pending.append('port_and_motion.zero_mode: 未锁定 common_constant（待证）')
    elif zm != 'common_constant':
        input_errors.append(f'port_and_motion.zero_mode: 仅允许 "common_constant" 或 null，当前为 {zm!r}')
    else:
        passed.append('port_and_motion.zero_mode=common_constant')

    port = pm.get('port')
    if port is None:
        pending.append('port_and_motion.port: 未锁定 shear 或 plates（待证）')
    elif port not in ('shear', 'plates'):
        input_errors.append(f'port_and_motion.port: 仅允许 "shear"、"plates" 或 null，当前为 {port!r}')
    else:
        passed.append(f'port_and_motion.port={port}')

    m_from_mass = num_field(pm, 'declared_residual_inertia_from_mass_Pa_s2',
                            'port_and_motion.declared_residual_inertia_from_mass_Pa_s2')
    if m_from_mass is not None:
        if m_from_mass > reg['inertia_abs_Pa_s2']:
            failed.append(f'port_and_motion.declared_residual_inertia_from_mass_Pa_s2={m_from_mass} 超冻结上限 {reg["inertia_abs_Pa_s2"]}')
        else:
            passed.append('port_and_motion.declared_residual_inertia_from_mass <= 0.1')

    motion_caps = (
        ('tube', EPS),
        ('last_cone_per_s', EPS),
        ('speed_per_s', V),
        ('tv_all', R(2)),
        ('tv_clamp', R('0.01')),
        ('tv_d_to_T', R('0.51')),
    )
    for key, cap in motion_caps:
        val = num_field(pm, key, f'port_and_motion.{key}')
        if val is not None:
            if val > cap:
                failed.append(f'port_and_motion.{key}={val} 超冻结上限 {cap}')
            else:
                passed.append(f'port_and_motion.{key} <= {cap}')

    # 2) A 类：空载与刺激空白（每项均先查自身冻结硬限，绝不因缺配对项漏判）
    s = num_field(blank, 'slope_Pa_s', 'blank.slope_Pa_s')
    if s is not None:
        (failed if s > reg['slope_Pa_s'] else passed).append(
            f'blank.slope_Pa_s ({s} <= {reg["slope_Pa_s"]})' if s <= reg['slope_Pa_s']
            else f'blank.slope_Pa_s={s} 超冻结上限 {reg["slope_Pa_s"]} Pa/s')

    m_in = num_field(blank, 'residual_inertia_Pa_s2', 'blank.residual_inertia_Pa_s2')
    if m_in is not None:
        if m_in > reg['inertia_abs_Pa_s2']:
            failed.append(f'blank.residual_inertia_Pa_s2={m_in} 超冻结上限 {reg["inertia_abs_Pa_s2"]} Pa*s^2')
        else:
            passed.append(f'blank.residual_inertia_Pa_s2 <= {reg["inertia_abs_Pa_s2"]}')
        if m_from_mass is not None and m_from_mass > m_in:
            failed.append(f'meter.inertia_contradiction: 折算残余惯量 {m_from_mass} > 申报上限 {m_in}')

    ow = num_field(blank, 'other_work_Pa', 'blank.other_work_Pa')
    if ow is not None:
        (failed if ow > reg['other_work_Pa'] else passed).append(
            f'blank.other_work_Pa <= {reg["other_work_Pa"]}' if ow <= reg['other_work_Pa']
            else f'blank.other_work_Pa={ow} 超冻结上限 {reg["other_work_Pa"]} Pa')

    px_clk = num_field(blank, 'position_clock_s', 'blank.position_clock_s')
    if px_clk is not None:
        if px_clk > reg['alignment_s']:
            failed.append(f'blank.position_clock_s={px_clk} 单项超冻结上限 {reg["alignment_s"]} s')
        else:
            passed.append('blank.position_clock_s <= 0.003 s')

    pf_clk = num_field(blank, 'force_clock_s', 'blank.force_clock_s')
    if pf_clk is not None:
        if pf_clk > reg['alignment_s']:
            failed.append(f'blank.force_clock_s={pf_clk} 单项超冻结上限 {reg["alignment_s"]} s')
        else:
            passed.append('blank.force_clock_s <= 0.003 s')

    px_w = num_field(blank, 'position_width_s', 'blank.position_width_s')
    if px_w is not None:
        if px_w > reg['aperture_s']:
            failed.append(f'blank.position_width_s={px_w} 超冻结上限 {reg["aperture_s"]} s')
        else:
            passed.append('blank.position_width_s <= 0.004 s')

    pf_w = num_field(blank, 'force_width_s', 'blank.force_width_s')
    if pf_w is not None and method is None:
        if pf_w > H:
            failed.append(f'blank.force_width_s={pf_w} 超最大格宽 {H} s')

    bool_field(blank, 'causal_exposure_certified', 'blank.causal_exposure_certified')

    # 3) B 类：同轨预交联对照（单项硬限 + 正确时钟联合 + 实跑 CLI 1.2 绑定）
    g0, g1 = limits['gains']
    gl = num_field(ctrl, 'gain_low', 'control.gain_low', allow_zero=False)
    gh = num_field(ctrl, 'gain_high', 'control.gain_high', allow_zero=False)
    if gl is not None and not (g0 <= gl <= g1):
        failed.append(f'control.gain_low={gl} 单项超冻结增益盒 [{g0}, {g1}]')
    if gh is not None and not (g0 <= gh <= g1):
        failed.append(f'control.gain_high={gh} 单项超冻结增益盒 [{g0}, {g1}]')
    if gl is not None and gh is not None:
        if gl > gh:
            failed.append(f'control.gain_low={gl} > control.gain_high={gh}')
        elif g0 <= gl <= gh <= g1:
            passed.append(f'control.gain ([{gl}, {gh}] in [{g0}, {g1}])')

    pe = num_field(ctrl, 'position_error', 'control.position_error')
    if pe is not None:
        if pe > reg['position_error']:
            failed.append(f'control.position_error={pe} 超冻结上限 {reg["position_error"]}')
        else:
            passed.append(f'control.position_error <= {reg["position_error"]}')

    amp_rel = num_field(ctrl, 'amplitude_rel_error', 'control.amplitude_rel_error')
    if amp_rel is not None:
        if amp_rel >= 1:
            failed.append(f'control.amplitude_rel_error={amp_rel} >= 1（触发幅值符号未定）')
        elif (1 + EPS) * amp_rel > reg['position_error']:
            failed.append(f'control.amplitude_share={(1+EPS)*amp_rel} 超冻结 position_error 上限 {reg["position_error"]}')
        elif pe is not None:
            if (1 + EPS) * amp_rel > pe:
                failed.append(f'control.amplitude_share={(1+EPS)*amp_rel} 超申报 position_error={pe}')
            else:
                passed.append('control.amplitude_share <= position_error')

    pos_off = num_field(ctrl, 'max_position_center_offset_s', 'control.max_position_center_offset_s')
    if pos_off is not None and pos_off > reg['alignment_s']:
        failed.append(f'control.max_position_center_offset_s={pos_off} 单项超冻结上限 {reg["alignment_s"]} s')
    if px_clk is not None and pos_off is not None:
        pos_skew = pos_off + px_clk
        if pos_skew > reg['alignment_s']:
            failed.append(f'position_total_skew (offset+clock)={pos_skew} 超冻结上限 {reg["alignment_s"]} s')
        else:
            passed.append('position_total_skew <= 0.003 s')

    lead = reg['alignment_s'] + reg['aperture_s'] / 2  # 0.005 s（对齐 CLI 1.2 名义位置提前量）
    min_lag = num_field(ctrl, 'min_position_lag_s', 'control.min_position_lag_s')
    if min_lag is not None:
        lag_off = abs(min_lag - lead)
        lag_ok = True
        if lag_off > reg['alignment_s']:
            lag_ok = False
            failed.append(
                f'control.min_position_lag_s={min_lag} 偏离名义 lead={lead} 达 {lag_off} > {reg["alignment_s"]} s（超 [0.002, 0.008] s 对齐区间）')
        if px_clk is not None and lag_off + px_clk > reg['alignment_s']:
            lag_ok = False
            failed.append(
                f'position_lag_alignment: |min_lag-lead|+clock={lag_off+px_clk} 超冻结上限 {reg["alignment_s"]} s')
        if pos_off is not None and lag_off > pos_off:
            lag_ok = False
            failed.append(
                f'position_lag_inconsistent: |min_lag-lead|={lag_off} > max_position_center_offset_s={pos_off}（自相矛盾）')
        if px_clk is not None and min_lag < px_clk:
            lag_ok = False
            failed.append(f'control.min_position_lag_s={min_lag} < position_clock_s={px_clk}（非因果）')
        if px_w is not None and min_lag < px_w / 2:
            lag_ok = False
            failed.append(f'control.min_position_lag_s={min_lag} < position_width_s/2={px_w/2}（非因果）')
        if px_clk is not None and px_w is not None:
            if min_lag < px_clk + px_w / 2:
                failed.append(f'position_causal_support: min_lag={min_lag} < clock+width/2={px_clk+px_w/2}')
            elif lag_ok:
                passed.append('position_causal_support >= 0')

    force_off = num_field(ctrl, 'max_force_center_offset_s', 'control.max_force_center_offset_s')
    if force_off is not None and force_off > reg['alignment_s']:
        failed.append(f'control.max_force_center_offset_s={force_off} 单项超冻结上限 {reg["alignment_s"]} s')
    if pf_clk is not None and force_off is not None:
        force_skew = force_off + pf_clk
        if force_skew > reg['alignment_s']:
            failed.append(f'force_total_skew (offset+clock)={force_skew} 超冻结上限 {reg["alignment_s"]} s')
        else:
            passed.append('force_total_skew <= 0.003 s')

    bool_field(ctrl, 'same_trajectory_cli_1_2_passed', 'control.same_trajectory_cli_1_2_passed')
    bool_field(ctrl, 'high_bw_motion_monitor_certified', 'control.high_bw_motion_monitor_certified')
    bool_field(ctrl, 'high_bw_force_monitor_certified', 'control.high_bw_force_monitor_certified')

    # 4) 方法专属校验 + 严格禁止未使用方法字段夹带脏值
    work_cap = limits['r_Pa'] * limits['V_D']
    unif_b_cap = work_cap / sum_max_dd

    if method == 'center':
        require_null_unused(blank, 'front_mean_Pa', 'blank.front_mean_Pa')
        require_null_unused(ctrl, 'measured_uniform_b_Pa', 'control.measured_uniform_b_Pa')
        require_null_unused(ctrl, 'measured_total_covariance_Pa', 'control.measured_total_covariance_Pa')
        require_null_unused(ctrl, 'covariance_empirically_measured', 'control.covariance_empirically_measured')

        if pf_w is not None:
            if pf_w > reg['aperture_s']:
                failed.append(f'blank.force_width_s={pf_w} 超 center 上限 {reg["aperture_s"]} s')
            else:
                passed.append('blank.force_width_s <= 0.004 s')
            if pf_clk is not None and force_off is not None:
                if pf_clk + force_off + pf_w / 2 >= H / 2:
                    failed.append(f'center 力窗支持触及/越出格边: {pf_clk+force_off+pf_w/2} >= 0.125 s')
                else:
                    passed.append('center.force_support_strictly_inside_cell')

        rp = num_field(blank, 'force_error_Pa', 'blank.force_error_Pa')
        lf = num_field(ctrl, 'measured_signal_L_Pa_s', 'control.measured_signal_L_Pa_s')
        if rp is not None and rp > reg['force_error_Pa']:
            failed.append(f'blank.force_error_Pa={rp} 超冻结上限 {reg["force_error_Pa"]} Pa')
        if lf is not None and lf > reg['signal_L_Pa_s']:
            failed.append(f'control.measured_signal_L_Pa_s={lf} 超冻结上限 {reg["signal_L_Pa_s"]} Pa/s')
        if None not in (rp, lf, pf_clk, force_off, pf_w):
            r_used = rp + lf * (H / 2 + pf_clk + force_off + pf_w / 2)
            if r_used > limits['r_Pa']:
                failed.append(f'center.r_used={fmt_up(r_used)} Pa 超冻结上限 {limits["r_Pa"]} Pa')
            else:
                passed.append(f'center.r_used={fmt_up(r_used)} <= {limits["r_Pa"]} Pa')

    elif method == 'integral':
        require_null_unused(blank, 'force_error_Pa', 'blank.force_error_Pa')
        require_null_unused(ctrl, 'measured_signal_L_Pa_s', 'control.measured_signal_L_Pa_s')

        if pf_w is not None:
            if not (0 < pf_w <= H):
                failed.append(f'blank.force_width_s={pf_w} 须满足 0 < width <= 0.25 s')
            else:
                # 部分单项支持核查（防漏判），仅三项齐备才记 passed（修 CE12）
                if pf_clk is not None and pf_clk + pf_w / 2 > H / 2:
                    failed.append(f'integral 力窗支持越格边: clock+width/2={pf_clk+pf_w/2} > 0.125 s')
                if force_off is not None and force_off + pf_w / 2 > H / 2:
                    failed.append(f'integral 力窗支持越格边: offset+width/2={force_off+pf_w/2} > 0.125 s')
                if pf_clk is not None and force_off is not None:
                    if pf_clk + force_off + pf_w / 2 > H / 2:
                        failed.append(f'integral 力窗支持越格边: {pf_clk+force_off+pf_w/2} > 0.125 s')
                    else:
                        passed.append('integral.force_support_within_cell')

        fm = num_field(blank, 'front_mean_Pa', 'blank.front_mean_Pa')
        if fm is not None:
            (failed if fm > limits['r_Pa'] else passed).append(
                f'blank.front_mean_Pa <= {limits["r_Pa"]}' if fm <= limits['r_Pa']
                else f'blank.front_mean_Pa={fm} 超冻结上限 {limits["r_Pa"]} Pa')

        bu = num_field(ctrl, 'measured_uniform_b_Pa', 'control.measured_uniform_b_Pa')
        cov = num_field(ctrl, 'measured_total_covariance_Pa', 'control.measured_total_covariance_Pa')
        bool_field(ctrl, 'covariance_empirically_measured', 'control.covariance_empirically_measured')

        if bu is not None and bu > unif_b_cap:
            failed.append(f'control.measured_uniform_b_Pa={bu} 单项超冻结均匀硬限 {fmt(unif_b_cap)} Pa')
        if cov is not None and cov > work_cap:
            failed.append(f'control.measured_total_covariance_Pa={cov} 单项超冻结协方差上限 {work_cap} Pa')
        if bu is not None and cov is not None:
            total_w = bu * sum_max_dd + cov
            if total_w > work_cap:
                failed.append(f'integral 联合功余差 b*1.219+cov={fmt_up(total_w)} Pa 超冻结上限 {work_cap} Pa')
            else:
                passed.append(f'integral.joint_work_budget={fmt_up(total_w)} <= {work_cap} Pa')

    else:
        # R1: method 为 null/非法时，若方法专属字段填了非 null 值，仍须验字面量与单项冻结硬限，绝不静默忽略脏值或越界
        for sec, key, label, cap in (
            (blank, 'force_error_Pa', 'blank.force_error_Pa', reg['force_error_Pa']),
            (ctrl, 'measured_signal_L_Pa_s', 'control.measured_signal_L_Pa_s', reg['signal_L_Pa_s']),
            (blank, 'front_mean_Pa', 'blank.front_mean_Pa', limits['r_Pa']),
            (ctrl, 'measured_uniform_b_Pa', 'control.measured_uniform_b_Pa', unif_b_cap),
            (ctrl, 'measured_total_covariance_Pa', 'control.measured_total_covariance_Pa', work_cap),
        ):
            if sec.get(key) is not None:
                val = num_field(sec, key, label)
                if val is not None and val > cap:
                    failed.append(f'{label}={val} 单项超冻结上限 {fmt(cap)}')
        if ctrl.get('covariance_empirically_measured') is not None:
            bool_field(ctrl, 'covariance_empirically_measured', 'control.covariance_empirically_measured')

    # 5) 外部审计绑定（对齐 CLI 1.2 非自审与原件摘要，不增新物理门槛）
    op = id_field(bind, 'operator', 'binding.operator')
    rev = id_field(bind, 'reviewer', 'binding.reviewer')
    if op is not None and rev is not None:
        if op == rev:
            failed.append('binding.reviewer 与 binding.operator 相同（CLI 1.2 禁止自审）')
        else:
            passed.append('binding.independent_reviewer != operator')
    sha_field(bind, 'blank_evidence_sha256', 'binding.blank_evidence_sha256')
    sha_field(bind, 'control_evidence_sha256', 'binding.control_evidence_sha256')

    # 严格四态决策优先级：INPUT_ERROR > FAIL_ACQUISITION_CHAIN > PENDING_PROOF > PASS_CONDITIONAL
    if input_errors:
        status = 'INPUT_ERROR'
    elif failed:
        status = 'FAIL_ACQUISITION_CHAIN'
    elif pending:
        status = 'PENDING_PROOF'
    else:
        status = 'ACQUISITION_PREFLIGHT_PASS_CONDITIONAL'
    return make_out(status)


def evaluate_preflight_bytes(buf: bytes, limits: dict, sum_max_dd: R) -> dict:
    try:
        payload = parse_strict_json_bytes(buf)
    except ValueError as exc:
        return {
            'status': 'INPUT_ERROR',
            'scope': 'ACQUISITION_CHAIN_PREFLIGHT_ONLY_NOT_PHYSICAL_VERDICT',
            'self_declared_warning': '输入解析失败，绝不判定为仪器物理失败。',
            'input_error_count': 1,
            'failed_count': 0,
            'pending_count': 0,
            'passed_count': 0,
            'input_errors': [str(exc)],
            'failed': [],
            'pending': [],
            'passed': [],
        }
    return evaluate_preflight(payload, limits, sum_max_dd)


def make_compliant_synthetic_preflight(method: str = 'integral') -> dict:
    """构造完全合规的纯内存合成预检输入（仅用于 F1 回归自测，绝非实测）。"""
    d = blank_preflight_template(method)
    d['port_and_motion_limits'].update({
        'zero_mode': 'common_constant',
        'port': 'shear',
        'declared_residual_inertia_from_mass_Pa_s2': '0.05',
        'tube': '0.001',
        'last_cone_per_s': '0.001',
        'speed_per_s': '0.1',
        'tv_all': '2',
        'tv_clamp': '0.01',
        'tv_d_to_T': '0.51',
    })
    d['empty_and_stimulus_blank'].update({
        'slope_Pa_s': '0.005',
        'residual_inertia_Pa_s2': '0.05',
        'other_work_Pa': '0.05',
        'position_clock_s': '0.002',
        'force_clock_s': '0.002',
        'position_width_s': '0.004',
        'causal_exposure_certified': True,
    })
    d['pre_crosslinked_same_trajectory_control'].update({
        'gain_low': '0.98',
        'gain_high': '1.02',
        'position_error': '0.0001',
        'amplitude_rel_error': '0.00005',
        'max_position_center_offset_s': '0.001',
        'min_position_lag_s': '0.004',
        'max_force_center_offset_s': '0.001',
        'same_trajectory_cli_1_2_passed': True,
        'high_bw_motion_monitor_certified': True,
        'high_bw_force_monitor_certified': True,
    })
    if method == 'integral':
        d['empty_and_stimulus_blank']['force_width_s'] = '0.244'
        d['empty_and_stimulus_blank']['front_mean_Pa'] = '0.2'
        d['pre_crosslinked_same_trajectory_control']['measured_uniform_b_Pa'] = '0.2'
        d['pre_crosslinked_same_trajectory_control']['measured_total_covariance_Pa'] = '0.1'
        d['pre_crosslinked_same_trajectory_control']['covariance_empirically_measured'] = True
    else:
        d['empty_and_stimulus_blank']['force_width_s'] = '0.004'
        d['empty_and_stimulus_blank']['force_error_Pa'] = '0.15'
        d['pre_crosslinked_same_trajectory_control']['measured_signal_L_Pa_s'] = '4'
    d['external_audit_binding'].update({
        'operator': 'OP-SYN-01',
        'reviewer': 'REV-SYN-02',
        'blank_evidence_sha256': 'a' * 63 + '1',
        'control_evidence_sha256': 'b' * 63 + '2',
    })
    return d


def case_f1_fail_closed_checks(limits, sum_max_dd):
    """F1 完整纯内存回归：覆盖四态分离与独审全部 CE1–CE16 边界反例（零磁盘写入）。"""
    def clone(obj):
        return json.loads(json.dumps(obj))

    good_int = make_compliant_synthetic_preflight('integral')
    good_cen = make_compliant_synthetic_preflight('center')

    # 1) CE15: 边界合法 CLI 1.2 仪器 (offset=0.001, clock=0.002 -> skew=0.003, force_width=0.244 -> support=0.125) 必须 PASS
    r_int = evaluate_preflight(good_int, limits, sum_max_dd)
    r_cen = evaluate_preflight(good_cen, limits, sum_max_dd)
    assert r_int['status'] == 'ACQUISITION_PREFLIGHT_PASS_CONDITIONAL', r_int
    assert r_cen['status'] == 'ACQUISITION_PREFLIGHT_PASS_CONDITIONAL', r_cen

    # 2) 全留空模板 -> PENDING_PROOF (0 input_errors, 0 failed)
    r_blank = evaluate_preflight(blank_preflight_template(), limits, sum_max_dd)
    assert r_blank['status'] == 'PENDING_PROOF' and r_blank['input_error_count'] == 0 and r_blank['failed_count'] == 0

    # 3) CE1-CE4: 错 program / 错 j / 错 schema / 额外错单位键 -> 全部 INPUT_ERROR
    for mutate_name, fn in [
        ('CE1_wrong_program', lambda x: x.__setitem__('program', 'Z15-100')),
        ('CE2_wrong_j_4', lambda x: x.__setitem__('j', 4)),
        ('CE2_wrong_j_0', lambda x: x.__setitem__('j', 0)),
        ('CE2_wrong_j_bool', lambda x: x.__setitem__('j', True)),
        ('CE3_wrong_schema', lambda x: x.__setitem__('schema', 'WRONG')),
        ('CE4_extra_units', lambda x: x.__setitem__('units', 'kPa')),
        ('CE11_bogus_method', lambda x: x.__setitem__('method', 'bogus')),
    ]:
        c = clone(good_int)
        fn(c)
        r = evaluate_preflight(c, limits, sum_max_dd)
        assert r['status'] == 'INPUT_ERROR', (mutate_name, r)

    # 4) CE5 & CE8 & CE16: NaN/Infinity、重复键、非本方法脏值 -> 全部 INPUT_ERROR
    r_dup = evaluate_preflight_bytes(
        b'{"slope_Pa_s":"999","slope_Pa_s":"0.005"}', limits, sum_max_dd)
    assert r_dup['status'] == 'INPUT_ERROR' and 'duplicate' in r_dup['input_errors'][0]

    r_nan = evaluate_preflight_bytes(
        json.dumps(good_int).replace('"j": 1', '"j": NaN').encode('utf-8'), limits, sum_max_dd)
    assert r_nan['status'] == 'INPUT_ERROR'

    c_dirty_int = clone(good_int)
    c_dirty_int['empty_and_stimulus_blank']['force_error_Pa'] = '0.1'
    assert evaluate_preflight(c_dirty_int, limits, sum_max_dd)['status'] == 'INPUT_ERROR'

    c_dirty_cen = clone(good_cen)
    c_dirty_cen['empty_and_stimulus_blank']['front_mean_Pa'] = '-999'
    assert evaluate_preflight(c_dirty_cen, limits, sum_max_dd)['status'] == 'INPUT_ERROR'

    # 5) CE6 & CE7: J1 失败链与 W1 未监控先验零值均不可混入 PASS
    c_j1 = clone(good_int)
    c_j1['pre_crosslinked_same_trajectory_control']['same_trajectory_cli_1_2_passed'] = False
    assert evaluate_preflight(c_j1, limits, sum_max_dd)['status'] == 'FAIL_ACQUISITION_CHAIN'

    c_w1 = clone(good_int)
    c_w1['pre_crosslinked_same_trajectory_control']['measured_total_covariance_Pa'] = '0'
    c_w1['pre_crosslinked_same_trajectory_control']['high_bw_force_monitor_certified'] = None
    c_w1['pre_crosslinked_same_trajectory_control']['covariance_empirically_measured'] = None
    r_w1 = evaluate_preflight(c_w1, limits, sum_max_dd)
    assert r_w1['status'] == 'PENDING_PROOF' and r_w1['failed_count'] == 0

    # 6) CE9 & CE10: JSON 浮点与科学计数法 -> INPUT_ERROR（绝非 FAIL_ACQUISITION_CHAIN）
    c_flt = clone(good_int)
    c_flt['empty_and_stimulus_blank']['slope_Pa_s'] = 0.005
    assert evaluate_preflight(c_flt, limits, sum_max_dd)['status'] == 'INPUT_ERROR'

    c_sci = clone(good_int)
    c_sci['pre_crosslinked_same_trajectory_control']['position_error'] = '1e-4'
    assert evaluate_preflight(c_sci, limits, sum_max_dd)['status'] == 'INPUT_ERROR'

    # 7) CE12: force_width_s="0.25" 且 force_clock_s=None：
    #    a) offset="0" 时未违例，必为 PENDING_PROOF 且绝不把 force_support 误记 passed；
    #    b) offset="0.001" 时 offset+width/2=0.126>0.125 已越格边，绝不被缺失 force_clock_s 掩盖 -> FAIL
    c_ce12 = clone(good_int)
    c_ce12['empty_and_stimulus_blank']['force_width_s'] = '0.25'
    c_ce12['empty_and_stimulus_blank']['force_clock_s'] = None
    c_ce12['pre_crosslinked_same_trajectory_control']['max_force_center_offset_s'] = '0'
    r_ce12 = evaluate_preflight(c_ce12, limits, sum_max_dd)
    assert r_ce12['status'] == 'PENDING_PROOF', r_ce12
    assert 'integral.force_support_within_cell' not in r_ce12['passed']

    c_ce12_fail = clone(good_int)
    c_ce12_fail['empty_and_stimulus_blank']['force_width_s'] = '0.25'
    c_ce12_fail['empty_and_stimulus_blank']['force_clock_s'] = None
    r_ce12_fail = evaluate_preflight(c_ce12_fail, limits, sum_max_dd)
    assert r_ce12_fail['status'] == 'FAIL_ACQUISITION_CHAIN', r_ce12_fail

    # 8) CE13: 缺配对项绝不掩盖单项巨额越界 -> 必须 FAIL_ACQUISITION_CHAIN
    c_ce13 = clone(good_int)
    c_ce13['empty_and_stimulus_blank']['position_clock_s'] = '100'
    c_ce13['empty_and_stimulus_blank']['force_clock_s'] = '100'
    c_ce13['pre_crosslinked_same_trajectory_control']['max_position_center_offset_s'] = None
    c_ce13['pre_crosslinked_same_trajectory_control']['max_force_center_offset_s'] = None
    c_ce13['pre_crosslinked_same_trajectory_control']['gain_low'] = '0.01'
    c_ce13['pre_crosslinked_same_trajectory_control']['gain_high'] = None
    c_ce13['pre_crosslinked_same_trajectory_control']['amplitude_rel_error'] = '500'
    c_ce13['pre_crosslinked_same_trajectory_control']['position_error'] = None
    c_ce13['pre_crosslinked_same_trajectory_control']['measured_uniform_b_Pa'] = '999'
    c_ce13['pre_crosslinked_same_trajectory_control']['measured_total_covariance_Pa'] = None
    r_ce13 = evaluate_preflight(c_ce13, limits, sum_max_dd)
    assert r_ce13['status'] == 'FAIL_ACQUISITION_CHAIN' and r_ce13['failed_count'] >= 5, r_ce13

    # 9) CE14: 非对象根/空列表节/字符串节 -> 全部 INPUT_ERROR（零未捕获异常）
    assert evaluate_preflight([], limits, sum_max_dd)['status'] == 'INPUT_ERROR'
    c_list = clone(good_int)
    c_list['empty_and_stimulus_blank'] = []
    assert evaluate_preflight(c_list, limits, sum_max_dd)['status'] == 'INPUT_ERROR'
    c_str = clone(good_int)
    c_str['empty_and_stimulus_blank'] = 'oops'
    assert evaluate_preflight(c_str, limits, sum_max_dd)['status'] == 'INPUT_ERROR'

    # 10) 联合超限（J2 同口径）与自审拒绝
    c_joint = clone(good_int)
    c_joint['pre_crosslinked_same_trajectory_control']['measured_uniform_b_Pa'] = '0.3'
    c_joint['pre_crosslinked_same_trajectory_control']['measured_total_covariance_Pa'] = '0.2'
    r_joint = evaluate_preflight(c_joint, limits, sum_max_dd)
    assert r_joint['status'] == 'FAIL_ACQUISITION_CHAIN'

    c_self = clone(good_int)
    c_self['external_audit_binding']['reviewer'] = c_self['external_audit_binding']['operator']
    assert evaluate_preflight(c_self, limits, sum_max_dd)['status'] == 'FAIL_ACQUISITION_CHAIN'

    # 11) NB1 (P1 量纲错填 ms 当 s & P2 对齐违例/与 offset 自相矛盾) -> 均必须 FAIL_ACQUISITION_CHAIN
    c_p1 = clone(good_int)
    c_p1['pre_crosslinked_same_trajectory_control']['min_position_lag_s'] = '5'
    r_p1 = evaluate_preflight(c_p1, limits, sum_max_dd)
    assert r_p1['status'] == 'FAIL_ACQUISITION_CHAIN' and 'position_causal_support >= 0' not in r_p1['passed'], r_p1

    c_p2 = clone(good_int)
    c_p2['empty_and_stimulus_blank']['position_clock_s'] = '0'
    c_p2['empty_and_stimulus_blank']['position_width_s'] = '0.001'
    c_p2['pre_crosslinked_same_trajectory_control']['max_position_center_offset_s'] = '0.001'
    c_p2['pre_crosslinked_same_trajectory_control']['min_position_lag_s'] = '0.001'
    r_p2 = evaluate_preflight(c_p2, limits, sum_max_dd)
    assert r_p2['status'] == 'FAIL_ACQUISITION_CHAIN' and 'position_causal_support >= 0' not in r_p2['passed'], r_p2

    # 12) R1 (P3: method=null 时专属字段藏脏值 -> INPUT_ERROR；藏巨额合法越界 -> FAIL_ACQUISITION_CHAIN)
    c_p3_dirty = blank_preflight_template(None)
    c_p3_dirty['empty_and_stimulus_blank']['force_error_Pa'] = '-999'
    c_p3_dirty['pre_crosslinked_same_trajectory_control']['measured_signal_L_Pa_s'] = 'not_a_number'
    c_p3_dirty['empty_and_stimulus_blank']['front_mean_Pa'] = 1.5
    c_p3_dirty['pre_crosslinked_same_trajectory_control']['measured_uniform_b_Pa'] = True
    c_p3_dirty['pre_crosslinked_same_trajectory_control']['covariance_empirically_measured'] = 'bogus'
    r_p3_dirty = evaluate_preflight(c_p3_dirty, limits, sum_max_dd)
    assert r_p3_dirty['status'] == 'INPUT_ERROR' and r_p3_dirty['input_error_count'] >= 5, r_p3_dirty

    c_p3_fail = blank_preflight_template(None)
    c_p3_fail['pre_crosslinked_same_trajectory_control']['measured_uniform_b_Pa'] = '99999'
    r_p3_fail = evaluate_preflight(c_p3_fail, limits, sum_max_dd)
    assert r_p3_fail['status'] == 'FAIL_ACQUISITION_CHAIN' and r_p3_fail['failed_count'] >= 1, r_p3_fail

    return {
        'id': 'F1_four_state_preflight_regression',
        'four_statuses_verified': [
            'INPUT_ERROR', 'FAIL_ACQUISITION_CHAIN',
            'PENDING_PROOF', 'ACQUISITION_PREFLIGHT_PASS_CONDITIONAL',
        ],
        'blank_template_status': r_blank['status'],
        'blank_pending_count': r_blank['pending_count'],
        'ce15_boundary_integral_status': r_int['status'],
        'ce15_boundary_center_status': r_cen['status'],
        'ce13_unmasked_violation_status': r_ce13['status'],
        'ce13_unmasked_failed_count': r_ce13['failed_count'],
        'ce12_no_false_pass_support': 'integral.force_support_within_cell' not in r_ce12['passed'],
        'nb1_p1_unit_error_status': r_p1['status'],
        'nb1_p2_alignment_conflict_status': r_p2['status'],
        'r1_p3_method_null_dirty_status': r_p3_dirty['status'],
        'r1_p3_method_null_overbound_status': r_p3_fail['status'],
        'ce1_to_ce16_and_nb1_r1_all_passed': True,
    }


def compute_all():
    _, p, limits, refs, cli_hashes = verify_upstream_locks()
    res_budget = residual_budget_after_ideal_integrator(p, limits)
    sum_max_dd = R(res_budget['frozen_cli_sum_max_abs_dD_zero_dev']['exact'])

    return {
        'scope': 'SYNTHETIC_DRY_EXPERIMENT_PREFLIGHT_ONLY',
        'real_data_accessed': False,
        'hafs_accessed': False,
        'disclaimer': '纯合成干实验与精确有理证伪计算，零读取任何实测/HAFS资料，不修改也不绕过冻结 CLI 1.2；四态严格分离（INPUT_ERROR / FAIL_ACQUISITION_CHAIN / PENDING_PROOF / ACQUISITION_PREFLIGHT_PASS_CONDITIONAL）。',
        'frozen_upstream_sha256_lf': refs,
        'cli_1_2_sha256_lf': cli_hashes,
        'auditability_classification': {
            'A_certifiable_by_empty_and_stimulus_blank': [
                'slope_Pa_s <= 0.01 Pa/s',
                'force_error_Pa <= 0.2 Pa (center) / front_mean_Pa <= 0.85 Pa (integral)',
                'residual_inertia_Pa_s2 <= 0.1 Pa*s^2 (with mass-converted consistency check)',
                'other_work_Pa <= 0.1 Pa (stimulus blank jump residual)',
                'causal_exposure_kernel & position/force clock_s, width_s hardware timing certification',
            ],
            'B_falsifiable_by_same_trajectory_pre_crosslinked_control': [
                'shared_gain in [0.97, 1.03] & position_error <= 0.0001 & (1+eps)*amp_rel <= position_error',
                'same-trajectory CLI 1.2 readout.audit pass (exposes undeclared preload common-mode lag J1a & alignment/causality violations J1b)',
                'unload corner slope L_f <= 5 Pa/s (center) or joint cell-mean b*sum_max_dD + cov <= 0.442 Pa (integral, J2)',
            ],
            'C_unprovable_by_any_841_840_digital_log_alone': [
                'continuous_tube_speed_tv_between_0.25s_nodes (frozen xi=0.0011 > tube=0.001)',
                'subcell_true_work_covariance (even with ideal whole-cell hardware integrator, W1/W2)',
                'hidden_noncausal_firmware_filtering_across_cutoff',
                'gelating_specimen_E0_001rads_endpoints_and_clamp_stiffening_slope',
            ],
        },
        'residual_budget_after_ideal_integrator': res_budget,
        'dry_run_cases': {
            'P0': case_p0_pass_control(p),
            'J1': case_j1_clock_lag_and_causality(p),
            'J2': case_j2_integral_budget_joint_fail(p),
            'W1': case_w1_identical_readings_different_work_c1_kv(p),
            'W2': case_w2_passive_c1_kv_dual_valid_pair(p),
            'F1': case_f1_fail_closed_checks(limits, sum_max_dd),
        },
    }


def main(argv):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true', help='写出 summary.json（默认无参只读核验）')
    parser.add_argument('--blank-preflight', action='store_true', help='打印严格留空的 fail-closed 预检模板')
    parser.add_argument('--method', choices=('center', 'integral'), default=None,
                        help='配合 --blank-preflight 预设 method')
    parser.add_argument('--schema', action='store_true', help='打印与校验器同源的中文填表规范与 CLI 1.2 时钟定义')
    parser.add_argument('--evaluate', metavar='JSON_PATH', help='按冻结 PU1 (j=1) 预算执行四态预检评估')
    args = parser.parse_args(argv)

    if args.schema:
        print(json.dumps(preflight_schema_guide(), indent=2, ensure_ascii=False))
        return 0

    if args.blank_preflight:
        print(json.dumps(blank_preflight_template(args.method), indent=2, ensure_ascii=False))
        return 0

    if args.evaluate is not None:
        if not args.evaluate.strip():
            report = {
                'status': 'INPUT_ERROR',
                'scope': 'ACQUISITION_CHAIN_PREFLIGHT_ONLY_NOT_PHYSICAL_VERDICT',
                'input_error_count': 1,
                'failed_count': 0,
                'pending_count': 0,
                'passed_count': 0,
                'input_errors': ['--evaluate 路径不能为空字符串'],
                'failed': [],
                'pending': [],
                'passed': [],
            }
            print(json.dumps(report, indent=2, ensure_ascii=False))
            return 2
        try:
            _, p, limits, _, _ = verify_upstream_locks()
            res_budget = residual_budget_after_ideal_integrator(p, limits)
            sum_max_dd = R(res_budget['frozen_cli_sum_max_abs_dD_zero_dev']['exact'])
            with Path(args.evaluate).open('rb') as stream:
                buf = stream.read(2**21 + 1)
        except OSError as exc:
            report = {
                'status': 'INPUT_ERROR',
                'scope': 'ACQUISITION_CHAIN_PREFLIGHT_ONLY_NOT_PHYSICAL_VERDICT',
                'input_error_count': 1,
                'failed_count': 0,
                'pending_count': 0,
                'passed_count': 0,
                'input_errors': [f'file read error: {exc}'],
                'failed': [],
                'pending': [],
                'passed': [],
            }
            print(json.dumps(report, indent=2, ensure_ascii=False))
            return 2
        report = evaluate_preflight_bytes(buf, limits, sum_max_dd)
        print(json.dumps(report, indent=2, ensure_ascii=False))
        return 0 if report['status'] == 'ACQUISITION_PREFLIGHT_PASS_CONDITIONAL' else 2

    data = compute_all()
    rendered = (json.dumps(data, indent=2, ensure_ascii=False) + '\n').encode('utf-8')
    if args.write:
        SUMMARY_PATH.write_bytes(rendered)
        print(json.dumps({
            'status': 'SUMMARY_WRITTEN_AND_VERIFIED',
            'summary_sha256_lf': sha256(rendered).hexdigest(),
            'cases_verified': sorted(data['dry_run_cases']),
        }, indent=2, ensure_ascii=False))
        return 0

    if not SUMMARY_PATH.exists():
        raise FileNotFoundError(f'missing {SUMMARY_PATH}; run with --write once to generate')
    existing = SUMMARY_PATH.read_bytes().replace(b'\r\n', b'\n')
    if existing != rendered:
        raise ValueError('summary.json mismatch against exact recomputation')

    print(json.dumps({
        'status': 'READ_ONLY_VERIFICATION_PASSED',
        'disk_writes': 0,
        'real_data_accessed': False,
        'summary_sha256_lf': sha256(existing).hexdigest(),
        'cases_verified': sorted(data['dry_run_cases']),
        'key_numbers': {
            'J1a_undeclared_crit_lag_s': data['dry_run_cases']['J1']['exact_critical_undeclared_lag_s']['floor_9'],
            'J1a_honest_status': data['dry_run_cases']['J1']['J1a_truly_within_all_single_caps']['if_clock_honestly_declared_0028s']['cli_status'],
            'J1b_honest_reasons': data['dry_run_cases']['J1']['J1b_single_item_alignment_and_causality_violation']['if_clock_honestly_declared_0028s']['cli_reasons'],
            'J2_joint_work_Pa': data['dry_run_cases']['J2']['joint_fail']['work_plus_covariance_Pa']['ceil_9'],
            'W1_eta300_hidden_work_Pa': data['dry_run_cases']['W1']['subcases']['within_budget_eta_300']['hidden_work_diff_Pa']['floor_9'],
            'W1_eta500_hidden_work_Pa': data['dry_run_cases']['W1']['subcases']['exceeds_budget_eta_500']['hidden_work_diff_Pa']['floor_9'],
            'W1_tube_work_window': data['dry_run_cases']['W1']['perturbation_invariants']['max_tube_excursion_work_window_0_to_90s']['floor_9'],
            'W2_passive_work_diff_Pa': data['dry_run_cases']['W2']['pair_true_work_diff_Pa']['floor_9'],
            'W2_dithered_integral_cov_Pa': data['dry_run_cases']['W2']['cli_runs']['dithered']['integral_covariance_Pa']['ceil_9'],
            'F1_all_regressions_passed': data['dry_run_cases']['F1']['ce1_to_ce16_and_nb1_r1_all_passed'],
            'uniform_b_max_Pa': data['residual_budget_after_ideal_integrator']['frozen_cli_uniform_b_max_Pa']['floor_9'],
        },
    }, indent=2, ensure_ascii=False))
    return 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
