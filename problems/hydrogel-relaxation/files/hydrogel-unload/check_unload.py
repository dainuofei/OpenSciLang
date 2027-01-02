"""Recompute the 80 theoretical UD1 rows from the distributed files.
Adapted from the project's internal numerical review. The original commit IDs and
ancillary hashes in the manifests are provenance only. No repository is needed.
"""
from csv import DictReader
from fractions import Fraction as R
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("Run without -O")
ROOT = Path(__file__).resolve().parent
REVIEW = ROOT / "verification/reviews/hl/unload-design"
QDIR = ROOT / "audit/hl/unload-design"
FDIR = ROOT / "audit/hl/unload-design-forecast"
sys.path.insert(0, str(REVIEW))
from design import Design, scenario, fmt, rounded, h
from envelope import build, point_upper, certify


def read(path, digest):
    data = path.read_bytes().replace(b"\r\n", b"\n")
    assert sha256(data).hexdigest() == digest, path.name
    return data.decode("utf-8")


def costs(d, row):
    low, high = R(row['C_lower']), R(row['C_upper'])
    assert low <= high <= low+R(1, 1000)
    direct, limit, boxes = certify(d.wait, d.parts, high)
    assert direct == d.direct and limit == d.cinf
    if row['witness_x'] == 'infinity':
        assert low == limit == high
    else:
        x = R(row['witness_x'])
        poly = build(d.wait, d.parts, low)[0]
        assert x > 0 and -point_upper(poly, x) >= R(row['witness_residual_abs_floor']) > 0
    for key, n in dict(wait_s=d.wait, read_from_trigger_s=d.T, z=d.z, tail_move_s=d.tail,
                       remaining_hold_s=90-d.T-d.tail, travel_with_preload=d.travel,
                       peak_post_per_s=max(d.command), speed_changes_post=d.changes,
                       Vv_per_s=d.tv, M0_s=d.M, U=d.U, C_direct=d.direct, C_infinity=d.cinf,
                       i_floor_Pa=rounded(d.i(high))).items():
        assert n == R(row[key]), (key, n, row)
    return low, high, boxes


def checked_row(row, bounds):
    intervals, costs = bounds
    for key, (lo, hi) in intervals.items():
        assert fmt(lo) == row[key+'_lo_Pa'] and fmt(hi, True) == row[key+'_hi_Pa'], (key, row)
    for key, value in costs.items():
        assert fmt(value, True) == row[key+('_Pa' if key == 'k' else '_hi_Pa')]
    lo, hi = intervals['G']
    assert lo > 0 or hi < 0
    assert row['status'] == ('separated' if lo > 0 else 'no_certificate')


def frozen(q, f, c, rows):
    programs = {n: Design(spec) for n, spec in q['profiles'].items()}
    assert len(programs) == len(c) == 20 and len(rows) == 80
    assert len({(row['program'], row['j']) for row in rows}) == 80
    cert = {r['program']: costs(programs[r['program']], r) for r in c}
    print('Spectral boxes + 20 tails:',
          sum(t[2] for t in cert.values()), '+ 20')
    assert [s['j'] for s in f['scenarios']] == [0, 1, 2, 4]
    assert sum(l == u for l, u, boxes in cert.values()) == 16
    for s in f['scenarios']:
        j = s['j']
        r, xi, _, p, B = scenario(j)
        assert [fmt(v, True) for v in (r, xi, p)] == [s[k] for k in ('r_Pa','xi','p_hi_Pa')]
        assert [fmt(B[0]), fmt(B[1], True)] == s['B_outer_Pa']
        assert j*R('.005') < h/2
        cases = {n: d.bounds(j, *cert[n][:2]) for n, d in programs.items()}
        gap = {n: bounds[0]['G'] for n, bounds in cases.items()}
        ties = 0
        for n, m in combinations(programs, 2):
            if programs[n].v == programs[m].v:
                assert cases[n] == cases[m]
                ties += 1
            else:
                assert gap[n][1] < gap[m][0] or gap[m][1] < gap[n][0]
        assert ties == 3
        for row in rows:
            if int(row['j']) != j:
                continue
            name = row['program']
            checked_row(row, cases[name])
            assert int(row['strictly_ahead_count']) == sum(a > gap[name][1] for a, b in gap.values())
        winners = [name for name in gap if gap[name][0] > 0]
        assert len(winners) == s['separated_count']
        assert [max(gap, key=gap.get)] == s['best_by_G'] == ['PU1']
        full = {n: g for n, g in gap.items() if programs[n].travel == 2}
        assert [max(full, key=full.get)] == s['best_return_by_G'] == ['Z15-short']
        print('j', j, 'strict', len(winners), 'PU1 G >=', fmt(gap['PU1'][0]), 'Z15-short G >=',
              fmt(gap['Z15-short'][0]), ','.join(winners))


if __name__ == "__main__":
    e = json.loads(read(REVIEW/"E.local.json",
                       "bc7c6a6bdc22b0cfc2c28c0619aa032e1cd729937ef26f1d46c789b3a7fafe74"))
    for module in ("design.py", "envelope.py"):
        read(REVIEW/module, e["E"]["files_sha256_lf"][module])
    q = json.loads(read(QDIR/"q.local.json", e["Q"]["sha256_lf"]))["Q"]
    f = json.loads(read(FDIR/"F.local.json", e["F"]["sha256_lf"]))["F"]
    cert, rows = [list(DictReader(read(FDIR/name, f["files_sha256_lf"][name]).splitlines()))
                  for name in ("certificates.csv", "forecast.csv")]
    frozen(q, f, cert, rows)
    primary, = [r for r in rows if r["program"] == "PU1" and r["j"] == "1"]
    print("80 rows checked. PU1 j=1 H upper", primary["H_hi_Pa"],
          "L lower", primary["L_lo_Pa"], "normalized Pa")
