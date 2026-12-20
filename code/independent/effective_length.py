from bisect import bisect_left, bisect_right
from math import fsum, sqrt
from decimal import Decimal as D, localcontext
from argparse import ArgumentParser
from pathlib import Path
from collections import defaultdict
from brace_transition import catalogue, RHO, DEN, DATA
from assignment_contrasts import ROOT, csvrows, require, write


def solve(cases):
    groups = defaultdict(list)
    for row in csvrows(cases/'brace_catalogue.csv'):
        groups[row['Case']].append((D(row['MaxSpan_mm']), D(row['TotalLength_mm']),
                                    D(row['DiscreteMass_kg'])))
    tube = catalogue()
    by_radius = sorted((r, a) for a, r, i in tube)
    r2 = [x for x, y in by_radius]
    areas = [a for r, a in by_radius]
    for i in range(len(areas)-2, -1, -1):
        areas[i] = min(areas[i], areas[i+1])
    pairs = [z for z in csvrows(cases/'transition_ratios.csv') if int(z['Selected'])]
    results = []
    for row in pairs:
        key = row['Pair']
        x = groups[key+'_T1']
        target = sum(m for _, _, m in groups[key+'_T4'])
        require(len(x) == int(row['Count']) and sum(t[2] for t in x) < target, key)
        limits = [[s*DEN**2/(span*span) for s in r2] for span, length, m in x]
        events = sorted({v for a in limits for v in a if v >= 1})

        def mass2(v, right):
            amount = D(0)
            first = bisect_right if right else bisect_left
            for lim, (_, length, _) in zip(limits, x):
                index = first(lim, v)
                if index == len(lim):
                    return D('Infinity')
                amount += length*areas[index]*RHO
            return amount

        require(abs(mass2(D(1), False)-sum(t[2] for t in x)) < D('1e-40'), key)
        left, right = -1, len(events)-1
        while right-left > 1:
            i = (left+right)//2
            if mass2(events[i], True) < target:
                left = i
            else:
                right = i
        event = events[right]
        before, after = mass2(event, False), mass2(event, True)
        require(before < target <= after and after.is_finite(), key)
        critical = event.sqrt()
        raw = [(sqrt(float(s)), float(a)) for a, s, i in tube]

        def check_mass(k):
            q = []
            for length0, total, _ in x:
                radius = k*float(length0)/float(DEN)
                q.append(float(total)*min(a for r, a in raw if r >= radius))
            return float(RHO)*fsum(q)

        errors = [abs(check_mass(float(critical)*(1+step))-float(z))
                  for step, z in [(-1.e-9, before), (1.e-9, after)]]
        require(max(errors) < 1.e-6, (key, errors))
        analytic = 1/D(row['ContinuousRatio']).sqrt()
        results.append(dict(Pair=key, N=int(row['Count']), KLambda=1, GroupedEquality=analytic,
                            CatalogueThreshold=critical, XLambdaAtThreshold=before/target,
                            XLambdaAboveThreshold=after/target, Difference=critical-analytic))
    require(len(results) == 24, 'coverage')
    return results


def main():
    parser = ArgumentParser(description='Compute the effective length multiplier at which the X3 brace mass advantage ends.')
    parser.add_argument('--input', type=Path, default=ROOT/'results/brace_geometry')
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    with localcontext() as ctx:
        ctx.prec = 62
        rows = solve(args.input)
    args.output.mkdir(parents=True, exist_ok=True)
    write(args.output/'effective_length.csv', rows)
    for k in ('GroupedEquality', 'CatalogueThreshold', 'Difference'):
        v = [(float(q[k]), q['Pair']) for q in rows]
        print(k, min(v), max(v))
    print('Lower catalogue threshold', sum(v['Difference'] < 0 for v in rows))


if __name__ == '__main__':
    main()
