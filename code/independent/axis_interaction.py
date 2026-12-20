import argparse
from collections import Counter
from fractions import Fraction
from itertools import product
from math import log
from pathlib import Path

from connection_paths import ROOT, check, mult, read, read_intervals, sign, write

ONE = (Fraction(1), Fraction(1))
NAMES = ('LL', 'HL', 'LH', 'HH')
EDGES = ((0, 1), (0, 2), (2, 3), (1, 3))


def divide(x, y):
    check(x[0] > 0 and y[0] > 0, (x, y))
    return x[0] / y[1], x[1] / y[0]


def interaction(values):
    a, b, c, d = values
    return divide(mult(a, d), mult(b, c))


def describe(answer, prefix, bounds):
    lo, hi = bounds
    answer[prefix+'Sign'] = sign(bounds, ONE)
    answer[prefix+'Lower'] = log(lo)
    answer[prefix+'Upper'] = log(hi)
    answer[prefix+'RatioLower'] = float(lo)
    answer[prefix+'RatioUpper'] = float(hi)


def diagnostic(key, block):
    case, angle, n = key
    row = dict(CaseID=case, Angle_deg=angle, Segments=n)
    check(len(block) == 14, key)
    own = [block[i, i] for i in range(4)]
    r = interaction(own)
    describe(row, 'Equilibrium', r)
    row['SingleDrops'] = sum(sign(own[j], own[i]) < 0 for i, j in EDGES)
    row['SingleOpen'] = sum(sign(own[j], own[i]) == 0 for i, j in EDGES)
    for j in (0, 3):
        z = NAMES[j]
        fixed = [block[i, j] for i in range(4)]
        direct = [sign(fixed[v], fixed[u]) for u, v in EDGES]
        check(-1 not in direct, (key, z, direct))
        row['DirectGains'+z] = direct.count(1)
        row['DirectOpen'+z] = direct.count(0)
        q = interaction(fixed)
        describe(row, 'Fixed'+z, q)
        k = 3 - j
        dx = divide(mult(mult(own[k], fixed[1]), fixed[2]),
                    mult(mult(fixed[k], own[1]), own[2]))
        full = divide(r, q)
        check(full[0] <= dx[0] <= dx[1] <= full[1], (key, dx, full))
        describe(row, 'Update'+z, dx)
    return row


def calculate(folder, strict=True):
    groups = read_intervals(folder)
    if strict:
        designs = {v['CaseID'] for v in read(ROOT/'results/mass_analysis/qualified_designs.csv')}
        check(len(designs) == 48, 'qualified designs')
        expected = designs | {'C005_T1', 'C005_T4'}
        check(set(groups) == set(product(expected, (30, 60), (4, 8))), 'factor coverage')
    return [diagnostic(key, block) for key, block in sorted(groups.items())]


def main():
    parser = argparse.ArgumentParser(description='Compare the two stiffness increments under equilibrium and fixed axial forces.\n\nThe input consists of elastic stability brackets at four spring settings.\nFor the two controls, every corner uses the same axial force field. Force\nfields are never exchanged between structures, directions or meshes.\n')
    parser.add_argument('--input', type=Path, default=ROOT/'results/mechanics/common_restraint')
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    rows = calculate(args.input)
    args.output.mkdir(parents=True, exist_ok=True)
    write(args.output/'axis_interaction.csv', rows)
    for n in (4, 8):
        data = [r for r in rows if r['Segments'] == n and not r['CaseID'].startswith('C005')]
        for label in ('Equilibrium', 'FixedLL', 'FixedHH', 'UpdateLL', 'UpdateHH'):
            print(n, label, 'signs of mixed log differences or changes',
                  dict(Counter(r[label+'Sign'] for r in data)))


if __name__ == '__main__':
    main()
