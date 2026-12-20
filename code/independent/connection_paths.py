import argparse
import csv
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from math import log
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
LOW, HIGH = 2500, 25000
NODES = ((LOW, LOW), (HIGH, LOW), (LOW, HIGH), (HIGH, HIGH))
CHANGES = (('k2', LOW, 0, 1), ('k2', HIGH, 2, 3),
           ('k3', LOW, 0, 2), ('k3', HIGH, 1, 3), ('both', 0, 0, 3))


def check(ok, where):
    if not ok:
        raise ValueError(str(where))


def read(path):
    with path.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))


def write(path, rows):
    with path.open('w', encoding='utf-8', newline='') as f:
        w = csv.DictWriter(f, rows[0].keys())
        w.writeheader()
        w.writerows(rows)


def sign(a, b):
    return int(a[0] > b[1]) - int(b[0] > a[1])


def mult(a, b):
    return (a[0]*b[0], a[1]*b[1])


def own_key(row):
    return (row['CaseID'], int(row['Angle_deg']), int(row['Segments']))


def read_intervals(directory):
    groups = defaultdict(dict)
    for z in read(directory/'common_factors.csv'):
        key = own_key(z)
        r = NODES.index((int(z['K2_kNm']), int(z['K3_kNm'])))
        c = NODES.index((int(z['ForceK2_kNm']), int(z['ForceK3_kNm'])))
        a = Fraction(z['AlphaLower'])
        b = Fraction(z['AlphaUpper'])
        check(0 < a < b and (r, c) not in groups[key], (key, r, c))
        groups[key][r, c] = (a, b)
    return groups


def path(key, block, signed):
    check(len(block) == 14, key)
    a, b, c, d = [block[i, i] for i in range(4)]
    direct = []
    row = dict(CaseID=key[0], Angle_deg=key[1], Segments=key[2])
    names = ['K2AtLowK3', 'K2AtHighK3', 'K3AtLowK2', 'K3AtHighK2', 'Both']
    for lab, (axis, held, i, j) in zip(names, CHANGES):
        aa, ab = block[i, i], block[i, j]
        ba, bb = block[j, i], block[j, j]
        effects = [
            ('DirectAtLowForces', sign(ba, aa)),
            ('DirectAtHighForces', sign(bb, ab)),
            ('FieldAtLowStiffness', sign(ab, aa)),
            ('FieldAtHighStiffness', sign(bb, ba)),
            ('Direct', sign(mult(ba, bb), mult(aa, ab))),
            ('Field', sign(mult(ab, bb), mult(aa, ba))),
            ('Net', sign(bb, aa))
        ]
        estimate = signed[key+(axis, held)]
        for name, direction in effects:
            check(direction == int(estimate[name+'Sign']), (key, name, axis, held))
        direct.append(effects[-1][1])
        row[lab] = direct[-1]
    row['SingleLosses'] = direct[:4].count(-1)
    row['AllSingleGains'] = int(direct[:4].count(1) == 4)
    row['K2FirstLoss'] = int(-1 in (direct[0], direct[3]))
    row['K3FirstLoss'] = int(-1 in (direct[2], direct[1]))
    row['K2FirstGains'] = int(direct[0] == direct[3] == 1)
    row['K3FirstGains'] = int(direct[2] == direct[1] == 1)
    ad = mult(a, d)
    bc = mult(b, c)
    row['MixedSign'] = sign(ad, bc)
    row['MixedLower'] = log(ad[0]/bc[1])
    row['MixedUpper'] = log(ad[1]/bc[0])
    row['ChangeLower_pct'] = float(100*(d[0]/a[1]-1))
    row['ChangeUpper_pct'] = float(100*(d[1]/a[0]-1))
    for name, bounds in zip(('LL', 'HL', 'LH', 'HH'), [a, b, c, d]):
        row['Unit'+name] = sign(bounds, (1, 1))
    return row


def rank_groups(directory, blocks, masses):
    out = []
    cases = defaultdict(list)
    for row in read(directory/'mass_and_factor.csv'):
        group = row['Comparison'], row['Case'], int(row['Segments'])
        k = int(row['EqualK_kNm'])
        angle = int(row['Angle_deg'])
        x, y = row['X3'], row['Lambda']
        check(x.endswith('_T1') and y.endswith('_T4') and x[:3] == y[:3], (x, y))
        if group[0] == 'A1':
            check(x[:-3] == y[:-3] == group[1], group)
        else:
            check(group[0] == 'A2', group)
            for v in (x, y):
                opts = [m for case, m in masses.items()
                        if case[:3] == group[1] and v[-3:] == case[-3:]]
                check(len(opts) == 3 and min(opts) == masses[v], v)
        i = NODES.index((k, k))
        left, right = (blocks[c, angle, group[2]][i, i] for c in (x, y))
        s = sign(left, right)
        m = int(masses[x] < masses[y]) - int(masses[x] > masses[y])
        check(m != 0, group)
        conv = {1: 'X3', 0: 'unresolved', -1: 'Lambda'}
        check(conv[s] == row['HigherFactor'] and conv[m] == row['Lighter'], group)
        relation = {1: 'same', 0: 'unresolved', -1: 'different'}
        check(relation[s*m] == row['PreferredLayout'], group)
        cases[group].append((angle, k, m, s, x, y))
    for (kind, pair, n), records in sorted(cases.items()):
        check(len(records) == 4, pair)
        a, k, m, s, x, y = records[0]
        ordered = {(a1, k1): s1 for a1, k1, m1, s1, x1, y1 in records if (x1, y1, m1) == (x, y, m)}
        check(set(ordered) == set(product((30, 60), (LOW, HIGH))), pair)
        row = dict(Comparison=kind, Case=pair, Segments=n, X3=x, Lambda=y, Lighter=m)
        for (a, k), direction in sorted(ordered.items()):
            row[f'Factor{a}_{k}'] = direction
        row['FavourLighter'] = list(ordered.values()).count(m)
        row['OpposeLighter'] = list(ordered.values()).count(-m)
        row['Unresolved'] = list(ordered.values()).count(0)
        row['ReversalAtFixedAngle'] = sum(ordered[a, LOW]*ordered[a, HIGH] < 0 for a in (30, 60))
        row['ReversalAtFixedStiffness'] = sum(ordered[30, k]*ordered[60, k] < 0 for k in (LOW, HIGH))
        out.append(row)
    return out


def main():
    parser = argparse.ArgumentParser(description='Joint stiffening, individual stiffness changes and ranking at common sections.\n\nRead numerical factor brackets, use rational endpoint arithmetic for signs, and\ncompare each matched or selected pair at the four specified loading conditions.\n')
    parser.add_argument('--input', type=Path, default=ROOT/'results/mechanics/common_restraint')
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    blocks = read_intervals(args.input)
    z = read(ROOT/'results/mass_analysis/qualified_designs.csv')
    masses = {a['CaseID']: Fraction(a['CommonMass_kg']) for a in z}
    check(len(masses) == 48, 'mass coverage')
    cases = sorted(masses) + ['C005_T1', 'C005_T4']
    check(set(blocks) == set(product(cases, (30, 60), (4, 8))), 'design and mesh coverage')
    steps = read(args.input/'common_steps.csv')
    signed = {own_key(x) + (x['Axis'], int(x['Held_kNm'])): x for x in steps}
    check(len(signed) == len(steps) == 1000, 'factor exchanges')
    paths = [path(key, val, signed) for key, val in sorted(blocks.items())]
    order = rank_groups(args.input, blocks, masses)
    check(len(paths) == 200 and len(order) == 64, 'cases')
    args.output.mkdir(parents=True, exist_ok=True)
    write(args.output/'equilibrium_paths.csv', paths)
    write(args.output/'layout_order.csv', order)
    for n in (4, 8):
        part = [row for row in paths if row['Segments'] == n and row['CaseID'] in masses]
        print('Subsegments', n, 'combined sign and number of individual decreases',
              dict(Counter((v['Both'], v['SingleLosses']) for v in part)))
        for kind in ('A1', 'A2'):
            totals = [v for v in order if v['Segments'] == n and v['Comparison'] == kind]
            print('Subsegments', n, kind, 'agreement over four states',
                  dict(Counter(z['FavourLighter'] for z in totals)))


if __name__ == '__main__':
    main()

