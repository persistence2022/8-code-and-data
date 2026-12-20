from argparse import ArgumentParser
from collections import defaultdict
from math import fsum
from pathlib import Path
from assignment_contrasts import ROOT, csvrows, require, write

GEOMETRY = ROOT/'results/brace_geometry'


def indexed(file, keys, count):
    items = csvrows(file)
    data = {tuple(z[k] for k in keys): z for z in items}
    require(len(data) == len(items) == count, file.name)
    return data


def compare(models, equations):
    elements = indexed(models/'model_braces.csv', ('CaseID', 'Panel'), 3344)
    exact = indexed(equations/'brace_catalogue.csv', ('Case', 'Panel'), 3344)
    ratios = indexed(models/'model_ratios.csv', ('Block', 'Count'), 152)
    closed = indexed(equations/'transition_ratios.csv', ('Block', 'Count'), 152)
    require(elements.keys() == exact.keys() and ratios.keys() == closed.keys(), 'case identity')
    require({int(t) for _, t in ratios} == set(range(2, 21)), 'panel counts')
    sums = defaultdict(lambda: defaultdict(list))
    total = 0
    for key, e in elements.items():
        q = exact[key]
        case, j = key
        population = {'T1': 16, 'T4': 8}[case[-2:]]
        require(1 <= int(j) <= int(case[5:7]) and int(e['Members']) == population, key)
        total += population
        require(int(e['CatalogueID']) == int(q['CatalogueID']), key)
        for col, tol in [('MaxSpan_mm', 1e-6), ('TotalLength_mm', 1e-5),
                         ('ContinuousMass_kg', 1e-6), ('DiscreteMass_kg', 1e-6)]:
            a, b = float(e[col]), float(q[col])
            require(a > 0 and abs(a-b) <= tol, (key, col))
            sums[case][col].append(a)
    require(len(sums) == 304 and total == 40128, 'coverage')
    results = []
    for key, x in sorted(ratios.items(), key=lambda t: (t[0][0], int(t[0][1]))):
        c = closed[key]
        pair = c['Pair']
        left, right = sums[pair+'_T1'], sums[pair+'_T4']
        n = int(key[1])
        require(len(left['MaxSpan_mm']) == len(right['MaxSpan_mm']) == n, pair)
        span = [left['MaxSpan_mm'][j]/right['MaxSpan_mm'][j] for j in range(n)]
        r = dict(LengthRatio=fsum(left['TotalLength_mm'])/fsum(right['TotalLength_mm']),
                 MaxSpanRatio=fsum(span)/n)
        require(max(span)-min(span) < 1e-10, pair)
        for basis in ('Continuous', 'Discrete'):
            mx, my = [fsum(t[basis+'Mass_kg']) for t in (left, right)]
            require(abs(mx-float(x[basis+'X_kg'])) < 1e-6, pair)
            require(abs(my-float(x[basis+'Lambda_kg'])) < 1e-6, pair)
            r[basis+'Ratio'] = mx/my
        row = dict(Pair=pair, Panels=n, BraceMembers=24*n, Selected=int(c['Selected']))
        for name, a in r.items():
            b, t = float(c[name]), float(x[name])
            require(max(abs(a-b), abs(t-b)) < 1e-10, (pair, name))
            row[name+'Model'], row[name+'Formula'] = t, b
        swapped = int((r['ContinuousRatio']-1)*(r['DiscreteRatio']-1) < 0)
        require(swapped == int(x['OrderingChanged']), pair)
        row['ChangedOrder'] = swapped
        results.append(row)
    require(sum(z['Selected'] for z in results) == 24, 'matched counts')
    return results


def main():
    ap = ArgumentParser(description='Compare reconstructed braces and section choices with the tapered panel equations.')
    ap.add_argument('--models', type=Path, default=GEOMETRY)
    ap.add_argument('--equations', type=Path, default=GEOMETRY)
    ap.add_argument('--output', type=Path, required=True)
    args = ap.parse_args()
    rows = compare(args.models, args.equations)
    args.output.mkdir(parents=True, exist_ok=True)
    write(args.output/'panel_comparison.csv', rows)
    print('Layouts', len(rows)*2, 'members', sum(x['BraceMembers'] for x in rows))
    print('Catalogue reversals', [x['Pair'] for x in rows if x['ChangedOrder']])
    for k in ['LengthRatio', 'MaxSpanRatio', 'ContinuousRatio', 'DiscreteRatio']:
        print(k, 'largest absolute difference', max(abs(z[k+'Model']-z[k+'Formula']) for z in rows))


if __name__ == '__main__':
    main()

