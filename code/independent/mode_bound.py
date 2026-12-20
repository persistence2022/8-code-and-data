import argparse
from fractions import Fraction
from math import sqrt
from pathlib import Path
from statistics import median

from connection_paths import ROOT, check, mult, read_intervals, write


def rows(groups):
    results = []
    for key, block in sorted(groups.items()):
        check(len(block) == 14, key)
        for j, label in [(0, 'FixedLL'), (3, 'FixedHH')]:
            a, b, c, d = [block[i, j] for i in range(4)]
            for pair in [(a,b), (a,c), (b,d), (c,d)]:
                check(pair[0][1] < pair[1][0], key)
            lower = (a[0] + d[0]) / (b[1] + c[1]) - 1
            upper = (a[1] + d[1]) / (b[0] + c[0]) - 1
            ia = mult(a, d)
            ib = mult(b, c)
            pos = ia[0] > ib[1]
            if pos:
                check(lower > 0, key)
            aa, bb, cc, dd = (sum(z) / 2 for z in (a,b,c,d))
            gap = aa + dd - bb - cc
            check(aa * gap == (bb-aa)*(cc-aa) + aa*dd - bb*cc, key)
            mid = gap / (bb + cc)
            check(lower <= mid <= upper, key)
            results.append(dict(CaseID=key[0], Angle_deg=key[1], Segments=key[2],
                ForceField=label, PositiveInteraction=int(pos), PositiveBound=int(lower>0),
                Gamma_pct=float(100*mid), GammaLower_pct=float(100*lower), GammaUpper_pct=float(100*upper),
                FromHLtoLH_pct=float(100*gap/cc), FromLHtoHL_pct=float(100*gap/bb),
                LL=float(aa), HL=float(bb), LH=float(cc), HH=float(dd)))
    return results


def controls():
    cases = []
    for name, h in [('Diagonal',0), ('Coupled',Fraction(1,4))]:
        vals = []
        for i, j in [(0,0), (1,0), (0,1), (1,1)]:
            v, w = 1 + 2*i, Fraction(3,2) + 2*j
            vals.append((v+w-sqrt((v-w)**2 + 4*h*h))/2)
        cases.append((name,vals))
    cases.append(('Single', (1, 2, 3, 4)))
    results = []
    for case, (a, b, c, d) in cases:
        g = (a+d)/(b+c)-1
        check((g > 0 and a*d > b*c) if case != 'Single' else (g == 0 and a*d < b*c), case)
        results.append(dict(Model=case, LL=a, HL=b, LH=c, HH=d, Gamma_pct=100*g))
    return results


def main():
    p = argparse.ArgumentParser(description='Compute the relative error bound for a common trial field at fixed axial forces.')
    p.add_argument('--input', type=Path, default=ROOT/'results/mechanics/common_restraint')
    p.add_argument('--output', type=Path, required=True)
    args = p.parse_args()
    out = args.output
    out.mkdir(parents=True, exist_ok=True)
    write(out/'mode_controls.csv', controls())
    groups = read_intervals(args.input)
    data = rows(groups)
    check(len(data) == 400, 'force fields')
    write(out/'mode_bounds.csv', data)
    for n in (4,8):
        for ref in ('FixedLL', 'FixedHH'):
            s = [t for t in data if t['Segments']==n and t['ForceField']==ref and not t['CaseID'].startswith('C005')]
            check(len(s) == 96, (ref, n))
            g = [x['Gamma_pct'] for x in s]
            print(n, ref, sum(x['PositiveBound'] for x in s), min(g), median(g), max(g))


if __name__ == '__main__':
    main()