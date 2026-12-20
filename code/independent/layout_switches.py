import argparse
from collections import Counter
from fractions import Fraction
from itertools import product
from pathlib import Path

from connection_paths import ROOT, check, read, read_intervals, sign, write

CORNERS = ('LL', 'HL', 'LH', 'HH')
FIELDS = ('Equilibrium', 'FixedLL', 'FixedHH')


def compare(folder):
    curves = read_intervals(folder)
    pairs = read(folder / 'design_ratios.csv')
    check(len(curves) == 200 and len(pairs) == 64, 'Case coverage')
    ids = set()
    out = []
    for p in pairs:
        n = int(p['Segments'])
        pair = p['Comparison'], p['Case'], n
        check(pair not in ids, pair)
        ids.add(pair)
        for angle, edge, mode in product((30, 60), range(4), range(3)):
            frozen = (edge, 0, 3)[mode]
            fields = [(curves[p[tag], angle, n][edge, frozen]) for tag in ('X3', 'Lambda')]
            a, b = fields
            lo, hi = a[0] / b[1], a[1] / b[0]
            ratio = sum(a) / sum(b)
            check(0 < lo <= ratio <= hi, (pair, angle, edge, mode))
            rank = sign(a, b)
            if mode == 0 and edge in (0, 3):
                source = 'Ratio' + str(angle) + ('_2500' if edge == 0 else '_25000')
                check(abs(ratio - Fraction(p[source])) < Fraction(1, 10**12), pair)
            out.append(dict(Comparison=p['Comparison'], Case=p['Case'], Segments=n,
                            Angle_deg=angle, X3=p['X3'], Lambda=p['Lambda'],
                            Springs=CORNERS[edge], ForceField=FIELDS[mode],
                            AlphaX3=float(sum(a) / 2), AlphaLambda=float(sum(b) / 2),
                            Ratio=float(ratio), Lower=float(lo), Upper=float(hi), Sign=rank))
    check(len(out) == 1536, len(out))
    return out


def inspect(rows):
    summary = []
    for kind, angle, n, mode in product(('A1', 'A2'), (30, 60), (4, 8), FIELDS):
        length = 24 if kind == 'A1' else 8
        cases = {}
        for z in rows:
            if (z['Comparison'], z['Angle_deg'], z['Segments'], z['ForceField']) != (kind, angle, n, mode):
                continue
            group = cases.setdefault(z['Case'], {})
            check(z['Springs'] not in group, z)
            group[z['Springs']] = z['Sign']
        check(len(cases) == length and all(set(v) == set(CORNERS) for v in cases.values()), cases)
        counts = Counter(s for g in cases.values() for s in g.values())
        changes = {key: sum(g[i] * g[j] < 0 for g in cases.values()) for key, i, j in (
            ('K2AtLowK3', 'LL', 'HL'), ('K2AtHighK3', 'LH', 'HH'),
            ('K3AtLowK2', 'LL', 'LH'), ('K3AtHighK2', 'HL', 'HH'), ('Both', 'LL', 'HH'))}
        summary.append(dict(Comparison=kind, Angle_deg=angle, Segments=n, ForceField=mode,
                            Pairs=length, X3Higher=counts[1], LambdaHigher=counts[-1],
                            Unresolved=counts[0], **changes))
    return summary


def main():
    p = argparse.ArgumentParser(description='Compare the bracing layouts at four spring settings under equilibrium and two fixed force fields.')
    p.add_argument('--input', type=Path, default=ROOT / 'results/mechanics/common_restraint')
    p.add_argument('--output', type=Path, required=True)
    args = p.parse_args()
    data = compare(args.input)
    summary = inspect(data)
    args.output.mkdir(exist_ok=True, parents=True)
    write(args.output / 'layout_factors.csv', data)
    write(args.output / 'layout_switches.csv', summary)
    for k in ('A1', 'A2'):
        a = [z for z in data if z['Comparison'] == k and z['ForceField'] == 'Equilibrium' and z['Segments'] == 8]
        print(k, 'Higher factor for X3, Lambda or unresolved', {i: sum(z['Sign'] == i for z in a) for i in (1, -1, 0)})


if __name__ == '__main__':
    main()
