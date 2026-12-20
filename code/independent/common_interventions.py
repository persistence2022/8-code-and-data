import argparse
import csv
import json
from collections import Counter
from itertools import product
from math import isfinite, log
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
L, H = 2500, 25000
SETTINGS = ((L, L), (H, L), (L, H), (H, H))
EDGES = ((0, 1, 'k2', L), (2, 3, 'k2', H),
         (0, 2, 'k3', L), (1, 3, 'k3', H), (0, 3, 'both', 0))
ANGLES = (30, 60)
MESHES = (4, 8)
CONTROLS = ('C005_T1', 'C005_T4')


def require(condition, key):
    if not condition:
        raise ValueError(str(key))


def rows(path):
    with path.open(encoding='utf-8-sig', newline='') as f:
        yield from csv.DictReader(f)


def write(path, seq):
    require(len(seq), path)
    with path.open('w', encoding='utf-8', newline='') as f:
        writer = csv.DictWriter(f, list(seq[0]))
        writer.writeheader()
        writer.writerows(seq)


def sign(bounds):
    return int(bounds[0] > 0) - int(bounds[1] < 0)


def mid(bounds):
    return sum(bounds) / 2


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def change(post, pre):
    return tuple((log(post[h]) - log(pre[1-h])) / log(H/L) for h in (0, 1))


def average(a, b):
    return tuple(x/2 for x in add(a, b))


def percent(post, pre):
    return tuple(100*(post[h]/pre[1-h]-1) for h in (0, 1))


def overlaps(a, b):
    return max(a[0], b[0]) <= min(a[1], b[1])


def panel_pairs(root):
    source = root/'results/mass_analysis'
    q = {s['CaseID']: s for s in rows(source/'qualified_designs.csv')}
    require(len(q) == 48 and all(v['CommonQualified'].lower() == 'true' for v in q.values()), 'qualified designs')
    arr = [s for s in rows(source/'contrast_intervals.csv') if s['Domain'] == 'common']
    pairs = []
    for row in arr:
        b = row['BlockID']
        x = b + '_N%02d_T1' % int(row['N_X3'])
        y = b + '_N%02d_T4' % int(row['N_Lambda'])
        for case, key in ((x, 'U_X3_kg'), (y, 'U_Lambda_kg')):
            require(abs(float(q[case]['CommonMass_kg']) - float(row[key])) < 1e-6, case)
            if row['Level'] == 'A2':
                others = (float(s['CommonMass_kg']) for ident, s in q.items()
                          if ident.startswith(b + '_') and ident[-2:] == case[-2:])
                require(abs(min(others) - float(row[key])) < 1e-6, (case, 'minimum qualified mass'))
        pairs.append((row['Level'], row['Key'], x, y))
    require(Counter(item[0] for item in pairs) == {'A1':24, 'A2':8}, 'comparison coverage')
    require({k for typ, _, x, y in pairs if typ == 'A1' for k in (x, y)} == set(q), 'paired cases')
    return q, pairs


def read_factors(path):
    f = {}
    for row in rows(path):
        case = row['CaseID']
        theta, n = int(row['Angle_deg']), int(row['Segments'])
        i = SETTINGS.index((int(row['K2_kNm']), int(row['K3_kNm'])))
        j = SETTINGS.index((int(row['ForceK2_kNm']), int(row['ForceK3_kNm'])))
        key = (case, theta, n, i, j)
        a, b = float(row['AlphaLower']), float(row['AlphaUpper'])
        require(key not in f and 0 < a < b and isfinite(b), key)
        require(b-a <= 2.00001e-9*max(1, b), (key, 'width'))
        f[key] = (a, b)
    return f


def validate(f, root, designs):
    needed = {(j, j) for j in range(4)}
    for a, b, _, _ in EDGES:
        needed.update({(a, b), (b, a)})
    require(len(needed) == 14, needed)
    target = {(case, angle, n, i, j) for case, angle, n in product(designs, ANGLES, MESHES) for i, j in needed}
    require(set(f) == target, ('factor coverage', len(f), len(target)))
    sel = json.loads((root/'inputs/archive_selection.json').read_text(encoding='utf-8-sig'))
    old = root/sel['BiaxialDirectory']/'states.csv'
    compared = []
    for v in rows(old):
        if v['ForceField'] != 'own' or v['Group'] not in ('primary', 'cross-shape'):
            continue
        k = (int(float(v['K2_kNm'])), int(float(v['K3_kNm'])))
        if k not in SETTINGS:
            continue
        i = SETTINGS.index(k)
        key = (v['CaseID'], int(float(v['AngleDeg'])), int(v['Segments']), i, i)
        require(key in f, key)
        ref = (float(v['ExactLowerFactor']), float(v['ExactUpperFactor']))
        require(overlaps(f[key], ref), (key, ref, f[key]))
        compared.append(key)
    require(len(set(compared)) == 20, ('state checks', len(compared)))
    for row in rows(root/'results/mechanics/paired_restraint/crossed_factors.csv'):
        if all(int(row[k]) == L for k in ('K2_kNm','K3_kNm','ForceK2_kNm','ForceK3_kNm')):
            key = (row['CaseID'], int(row['Angle_deg']), int(row['Segments']), 0, 0)
            require(overlaps(f[key], (float(row['AlphaLower']), float(row['AlphaUpper']))), key)
            compared.append(key)
    require(len(compared) == 28, 'control checks')
    return len(set(compared))


def step(f, case, angle, n, a, b, axis, held):
    lo, lhi, hlo, hi = (f[case, angle, n, i, j] for i, j in ((a, a), (a, b), (b, a), (b, b)))
    d0, d1 = change(hlo, lo), change(hi, lhi)
    p0, p1 = change(lhi, lo), change(hi, hlo)
    direct = average(d0, d1)
    field = average(p0, p1)
    net = change(hi, lo)
    require(overlaps(add(direct, field), net), (case, 'decomposition'))
    require(abs(mid(net)-mid(direct)-mid(field)) < 2e-14, 'closure')
    require(max(abs(direct[1]-direct[0]),abs(field[1]-field[0])) < 1e-7, 'bracket')
    require(min(d0[1], d1[1]) >= 0, (case, 'nonnegative spring increment'))
    ans = dict(CaseID=case, Angle_deg=angle, Segments=n, Axis=axis, Held_kNm=held,
               FromK2_kNm=SETTINGS[a][0], FromK3_kNm=SETTINGS[a][1],
               ToK2_kNm=SETTINGS[b][0], ToK3_kNm=SETTINGS[b][1])
    for name, z in [('DirectAtLowForces',d0),('DirectAtHighForces',d1),
                    ('FieldAtLowStiffness',p0),('FieldAtHighStiffness',p1),
                    ('Direct',direct),('Field',field),('Net',net)]:
        ans[name+'Lower'], ans[name+'Upper'], ans[name+'Sign'] = *z, sign(z)
    ans.update(AlphaBefore=mid(lo), AlphaAfter=mid(hi), Change_pct=100*(mid(hi)/mid(lo)-1))
    ans['ChangeLower_pct'], ans['ChangeUpper_pct'] = percent(hi, lo)
    return ans


def compare(f, designs, pairs):
    answers = []
    for (typ, label, x, y), angle, n, j in product(pairs, ANGLES, MESHES, (0, 3)):
        mx, my = (float(designs[k]['CommonMass_kg']) for k in (x, y))
        ax, ay = (f[k,angle,n,j,j] for k in (x, y))
        contrast = percent(ax, ay)
        lighter = 'X3' if mx < my else 'Lambda' if my < mx else 'tie'
        more = {-1:'Lambda',1:'X3',0:'unresolved'}[sign(contrast)]
        order = ('unresolved' if more=='unresolved' or lighter=='tie' else
                 'same' if more==lighter else 'different')
        answers.append(dict(Comparison=typ, Case=label, X3=x, Lambda=y, Angle_deg=angle,
            Segments=n, EqualK_kNm=SETTINGS[j][0], MassX3_kg=mx, MassLambda_kg=my,
            MassContrast_pct=200*(mx-my)/(mx+my), AlphaX3=mid(ax), AlphaLambda=mid(ay),
            FactorRatioLower=ax[0]/ay[1], FactorRatioUpper=ax[1]/ay[0],
            Lighter=lighter, HigherFactor=more, PreferredLayout=order))
    return answers


def summary(edges):
    out = []
    for group, n, layout, axis in product(('common','C005'), MESHES, ('T1','T4'), ('k2','k3','both')):
        cases = [e for e in edges if e['Segments']==n and e['Axis']==axis
                 and e['CaseID'].endswith(layout) and (e['CaseID'] in CONTROLS)==(group=='C005')]
        require(len(cases) == (1 if group=='C005' else 24)*2*(1 if axis=='both' else 2), (group,n,layout,axis))
        out.append(dict(Sample=group, Layout=layout, Segments=n, Axis=axis, Steps=len(cases),
            DirectPositive=sum(e['DirectSign']>0 for e in cases),
            ForceAdverse=sum(e['FieldSign']<0 for e in cases),
            ForceUnresolved=sum(e['FieldSign']==0 for e in cases),
            Negative=sum(e['NetSign']<0 for e in cases),
            Unresolved=sum(e['NetSign']==0 for e in cases),
            MinChange_pct=min(e['Change_pct'] for e in cases),
            MaxChange_pct=max(e['Change_pct'] for e in cases)))
    return out


def main():
    parser = argparse.ArgumentParser(description='Calculate stiffness effects on the common designs and the two fixed controls.')
    parser.add_argument('--input', type=Path, default=ROOT/'results/mechanics/common_restraint')
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    designs, pairs = panel_pairs(ROOT)
    cases = sorted(designs) + list(CONTROLS)
    f = read_factors(args.input/'common_factors.csv')
    print('Overlapping reference brackets', validate(f, ROOT, cases))
    edges = [step(f, case, angle, n, *link)
             for case,angle,n,link in product(cases,ANGLES,MESHES,EDGES)]
    orders = compare(f, designs, pairs)
    require(len(edges)==1000 and len(orders)==256, 'coverage')
    write(args.output/'common_steps.csv',edges)
    write(args.output/'common_summary.csv',summary(edges))
    write(args.output/'mass_and_factor.csv',orders)
    for n in MESHES:
        part = [r for r in edges if r['Segments']==n and r['CaseID'] not in CONTROLS]
        for subset in ('single','both'):
            sample = [v for v in part if (v['Axis']=='both') == (subset=='both')]
            print('Mesh', n, subset, 'steps', len(sample), 'net signs',
                  dict(Counter(t['NetSign'] for t in sample)))
        for typ in ('A1', 'A2'):
            print('Mesh', n, typ, 'agreement', dict(Counter(r['PreferredLayout'] for r in orders
                                               if r['Segments']==n and r['Comparison']==typ)))


if __name__ == '__main__':
    main()

