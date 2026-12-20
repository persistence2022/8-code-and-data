import argparse
import csv
from itertools import product
from math import isfinite, log, expm1
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GRID = (250, 1000, 2500, 10000, 100000)
DESIGNS = ('C005_T1', 'C005_T4')
ANGLES = (30, 60)
N = (4, 8)
FIELDS = (('NetLower', 'NetUpper'), ('DirectAtPL_L', 'DirectAtPL_U'),
          ('DirectAtPH_L', 'DirectAtPH_U'), ('FieldAtLow_L', 'FieldAtLow_U'),
          ('FieldAtHigh_L', 'FieldAtHigh_U'), ('DirectLower', 'DirectUpper'),
          ('ShiftLower', 'ShiftUpper'))


def read_csv(path):
    with path.open(encoding='utf-8-sig', newline='') as f:
        yield from csv.DictReader(f)


def require(ok, key):
    if not ok:
        raise ValueError(str(key))


def ints(row, *names):
    vals = [float(row[name]) for name in names]
    require(all(x.is_integer() for x in vals), names)
    return tuple(map(int, vals))


def sign(bounds):
    return 1 if bounds[0] > 0 else -1 if bounds[1] < 0 else 0


def mid(bounds):
    return 0.5 * sum(bounds)


def log_difference(after, before, width):
    return (log(after[0] / before[1]) / width, log(after[1] / before[0]) / width)


def average(a, b):
    return tuple((x + y) / 2 for x, y in zip(a, b))


def read_bounds(source, archive):
    factors = {}
    for v in read_csv(source / 'crossed_factors.csv'):
        key = (v['CaseID'],) + ints(v, 'Angle_deg', 'Segments', 'K2_kNm', 'K3_kNm',
                                    'ForceK2_kNm', 'ForceK3_kNm')
        a, b = float(v['AlphaLower']), float(v['AlphaUpper'])
        require(key not in factors and isfinite(b) and 0 < a < b and
                b - a <= 2.00001e-9 * max(1, b), key)
        factors[key] = a, b
    require(len(factors) == 840, 'factor coverage')
    checked = set()
    for v in read_csv(archive):
        if v['Group'] != 'primary' or v['ForceField'] != 'own' or int(v['Segments']) != 4:
            continue
        k = ints(v, 'K2_kNm', 'K3_kNm')
        key = (v['CaseID'], int(v['AngleDeg']), 4, *k, *k)
        a, b = factors[key]
        c, d = float(v['ExactLowerFactor']), float(v['ExactUpperFactor'])
        require(key not in checked and max(a, c) <= min(b, d), key)
        checked.add(key)
    require(len(checked) == 100, 'reference coverage')
    return factors


def compute(source, archive):
    factors = read_bounds(source, archive)
    pairs = {}
    for v in read_csv(source / 'crossed_secants.csv'):
        key = (v['CaseID'],) + ints(v, 'Angle_deg', 'Segments', 'VaryingAxis',
                                     'Other_kNm', 'Low_kNm', 'High_kNm')
        require(key not in pairs, key)
        pairs[key] = [(float(v[a]), float(v[b])) for a, b in FIELDS]
    require(len(pairs) == 320, 'pair coverage')
    data = {}
    for c, a, n, ax, fixed in product(DESIGNS, ANGLES, N, (2, 3), GRID):
        for low, high in zip(GRID, GRID[1:]):
            key = (c, a, n, ax, fixed, low, high)
            x, y = [(k, fixed) if ax == 2 else (fixed, k) for k in (low, high)]
            ll, lh, hl, hh = [factors[c, a, n, *i, *j] for i, j in product((x, y), repeat=2)]
            g = log(high / low)
            net = log_difference(hh, ll, g)
            d0, d1 = log_difference(hl, ll, g), log_difference(hh, lh, g)
            f0, f1 = log_difference(lh, ll, g), log_difference(hh, hl, g)
            direct, shift = average(d0, d1), average(f0, f1)
            calc = (net, d0, d1, f0, f1, direct, shift)
            diff = max(abs(p - q) for x1, x2 in zip(calc, pairs[key]) for p, q in zip(x1, x2))
            closure = abs(mid(direct) + mid(shift) - mid(net))
            require(diff < 1e-13 and closure < 1e-13, key)
            require(min(sign(d0), sign(d1)) >= 0, key)
            drop = (-100 * expm1(net[1] * g), -100 * expm1(net[0] * g))
            data[key] = dict(net=net, d0=d0, d1=d1, f0=f0, f1=f1, direct=direct,
                             shift=shift, drop=drop, diff=diff, closure=closure,
                             alpha_low=ll, alpha_high=hh)
    return data


def summarize(data):
    for c, a, n, axis in product(DESIGNS, ANGLES, N, (2, 3)):
        group = {k: v for k, v in data.items() if k[:4] == (c, a, n, axis)}
        rows = list(group.values())
        require(len(rows) == 20, (c, a, n, axis))
        lost = [v for v in rows if sign(v['net']) < 0]
        negative = [v for v in rows if sign(v['shift']) < 0]
        matched = sum(sign(v['net']) == sign(data[c, a, 12-n, *k[3:]]['net'])
                      for k, v in group.items())
        yield dict(CaseID=c, Angle_deg=a, Segments=n, Axis=axis, Pairs=len(rows),
                   NetLoss=len(lost), NetUnresolved=sum(sign(v['net']) == 0 for v in rows),
                   ShiftLoss=len(negative), ShiftUnresolved=sum(sign(v['shift']) == 0 for v in rows),
                   ShiftLossWithNetGain=sum(sign(v['net']) > 0 for v in negative),
                   BothOrdersDirectGain=sum(min(sign(v['d0']), sign(v['d1'])) > 0 for v in rows),
                   NetLossWithBothFieldEffectsAdverse=sum(
                       max(sign(v['f0']), sign(v['f1'])) < 0 for v in lost),
                   NetSignMatchesOtherMesh=matched,
                   MaxLossPercentLower=max([0] + [v['drop'][0] for v in lost]),
                   MaxLossPercentUpper=max([0] + [v['drop'][1] for v in lost]))


def main():
    p = argparse.ArgumentParser(description='Recompute paired effects from the positive stiffness test brackets.\n\nThe input consists of the factor and secant CSV files written by\ncrossed_restraint.m. The output retains one line per direction, mesh,\nlayout and varying axis. Endpoints are deterministic bisection bounds.\n')
    p.add_argument('--input', type=Path, default=ROOT / 'results/mechanics/paired_restraint')
    p.add_argument('--archive', type=Path)
    p.add_argument('--output', type=Path, required=True)
    ns = p.parse_args()
    archive = ns.archive
    if archive is None:
        archive, = (ROOT / 'results/mechanics/biaxial').glob('*/states.csv')
    data = compute(ns.input, archive)
    rows = list(summarize(data))
    ns.output.mkdir(exist_ok=True, parents=True)
    with (ns.output / 'paired_summary.csv').open('w', encoding='utf-8', newline='') as f:
        out = csv.DictWriter(f, fieldnames=list(rows[0]))
        out.writeheader()
        out.writerows(rows)
    for n in N:
        sample = [r for r in rows if r['Segments'] == n]
        print('Segments', n, 'net losses', sum(r['NetLoss'] for r in sample),
              'adverse force changes', sum(r['ShiftLoss'] for r in sample))
    print('Maximum endpoint discrepancy', max(v['diff'] for v in data.values()))
    print('Maximum decomposition residual', max(v['closure'] for v in data.values()))


if __name__ == '__main__':
    main()

