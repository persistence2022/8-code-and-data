import argparse
from math import log
from pathlib import Path

from connection_paths import ROOT, read_intervals, write, check, sign, mult
from axis_interaction import divide, interaction, ONE


def midpoint(interval):
    return sum(interval) / 2


def measure(case, angle, n, label, factors):
    a, b, c, d = factors
    product = divide(mult(b, c), mult(a, a))
    total = divide(d, a)
    extra = interaction(factors)
    p = midpoint(b) * midpoint(c) / midpoint(a)**2
    t = midpoint(d) / midpoint(a)
    check(product[0] <= p <= product[1] and total[0] <= t <= total[1], case)
    check(extra[0] <= t/p <= extra[1], case)
    check(abs(log(t) - log(p) - log(t/p)) < 1e-14, case)
    row = dict(CaseID=case, Angle_deg=angle, Segments=n, ForceField=label)
    for name, value, bounds in [('Separate', p, product), ('Combined', t, total)]:
        row[name+'Change_pct'] = float(100 * (value-1))
        row[name+'Lower_pct'] = float(100 * (bounds[0]-1))
        row[name+'Upper_pct'] = float(100 * (bounds[1]-1))
        row[name+'Sign'] = sign(bounds, ONE)
    row['MixedLogDifference'] = log(t/p)
    row['OppositeSigns'] = int(row['CombinedSign'] * row['SeparateSign'] < 0)
    return row


def main():
    parser = argparse.ArgumentParser(description='Compare the product of the response ratios for separate spring increments with the ratio for joint stiffening.')
    parser.add_argument('--input', type=Path, default=ROOT/'results/mechanics/common_restraint')
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    data = []
    sets = read_intervals(args.input)
    check(len(sets) == 200, 'four spring settings per case, direction and mesh')
    for (case, angle, n), values in sorted(sets.items()):
        for label, index in [('Equilibrium', None), ('FixedLL', 0), ('FixedHH', 3)]:
            factors = [values[i, i if index is None else index] for i in range(4)]
            data.append(measure(case, angle, n, label, factors))
    args.output.mkdir(exist_ok=True, parents=True)
    write(args.output/'separate_steps.csv', data)
    for n in (4, 8):
        for group in ('Equilibrium', 'FixedLL', 'FixedHH'):
            sample = [z for z in data if z['Segments'] == n and z['ForceField'] == group and not z['CaseID'].startswith('C005')]
            check(len(sample) == 96, group)
            print(n, group, 'opposite signs', sum(z['OppositeSigns'] for z in sample))


if __name__ == '__main__':
    main()
