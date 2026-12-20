import argparse
from pathlib import Path
from statistics import median

from connection_paths import ROOT, read, check, write


def key(row):
    return row['CaseID'], int(row['Angle_deg']), int(row['Segments']), row['ForceField']


def main():
    p = argparse.ArgumentParser(description='Compare fixed field stability factors with four Hermite solutions in a common space.')
    root = ROOT/'results/mechanics/common_restraint'
    p.add_argument('--bounds', type=Path, default=root/'mode_bounds.csv')
    p.add_argument('--modes', type=Path, default=root/'trial_modes.csv')
    p.add_argument('--output', type=Path, required=True)
    args = p.parse_args()
    exact = {key(x): x for x in read(args.bounds)}
    approx = {key(x): x for x in read(args.modes)}
    check(len(exact) == len(approx) == 400 and exact.keys() == approx.keys(), 'paired records')
    data = []
    for k in sorted(exact):
        a, b = exact[k], approx[k]
        check(float(b['EigenResidual']) < 1e-7 and float(b['PoleAtHH']) < 1, k)
        check(max(float(b[j]) for j in ('AffineError','GeometricError')) < 1e-12, k)
        r = dict(zip(('CaseID','Angle_deg','Segments','ForceField'), k))
        for name in ('LL','HL','LH','HH'):
            r[name+'Error_pct'] = 100*(float(b[name])/float(a[name])-1)
        r['Bound_pct'] = float(a['Gamma_pct'])
        r['HermiteBound_pct'] = 100*((float(b['LL'])+float(b['HH']))/(float(b['HL'])+float(b['LH']))-1)
        r['BoundDifference_pp'] = r['HermiteBound_pct'] - r['Bound_pct']
        check(abs(r['HermiteBound_pct']-float(b['Gamma_pct'])) < 1e-9, k)
        for x,y in [('HL','LH'), ('LH','HL')]:
            r['Minimum'+x+'to'+y+'_pct'] = 100*((float(b['LL'])+float(b['HH'])-float(b[x]))/float(b[y])-1)
            r['Observed'+x+'to'+y+'_pct'] = 100*(float(b[x+'modeAt'+y])/float(b[y])-1)
            check(r['Observed'+x+'to'+y+'_pct']+1e-7 >= r['Minimum'+x+'to'+y+'_pct'], k)
            check(abs(r['Observed'+x+'to'+y+'_pct']-float(b['From'+x+'to'+y+'_pct'])) < 1e-8, k)
        r['TransferAsymmetry_pp'] = abs(r['ObservedHLtoLH_pct']-r['ObservedLHtoHL_pct'])
        data.append(r)
    out = args.output
    out.mkdir(exist_ok=True, parents=True)
    write(out/'mode_comparison.csv', data)
    for n in (4,8):
        s = [row for row in data if row['Segments'] == n and not row['CaseID'].startswith('C005')]
        e = [row[i+'Error_pct'] for row in s for i in ('LL','HL','LH','HH')]
        print(n, 'factors', len(e), 'largest absolute error (%)', max(map(abs,e)))
        for col in ('Bound_pct','BoundDifference_pp','ObservedHLtoLH_pct','ObservedLHtoHL_pct'):
            u = [row[col] for row in s]
            print(col, min(u), median(u), max(u))


if __name__ == '__main__':
    main()
