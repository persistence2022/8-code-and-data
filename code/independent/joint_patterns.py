from argparse import ArgumentParser
from itertools import product
from pathlib import Path
from statistics import median
from common_interventions import ROOT, SETTINGS, EDGES, CONTROLS, ANGLES, MESHES, rows, write, require

SOURCE = ROOT/'results/mechanics/common_restraint'


def count(seq, col, val):
    return sum(int(t[col]) == val for t in seq)


def changes(inputs, complete):
    table = [z for z in rows(inputs/'common_steps.csv') if z['CaseID'] not in CONTROLS]
    if complete:
        require(len(table) == 960, 'common interventions')
    all_cases = [z for z in rows(ROOT/'results/mass_analysis/qualified_designs.csv')]
    names = [q['CaseID'] for q in all_cases]
    require(len(names) == len(set(names)) == 48, 'common designs')
    index = {}
    for z in table:
        key = (z['CaseID'], int(z['Angle_deg']), int(z['Segments']), z['Axis'], int(z['Held_kNm']))
        require(key[0] in names and key not in index, key)
        index[key] = z
        if int(z['NetSign']) < 0 and min(int(z[k]) for k in
                                      ('DirectAtLowForcesSign', 'DirectAtHighForcesSign')) >= 0:
            require(int(z['FieldAtLowStiffnessSign']) == int(z['FieldAtHighStiffnessSign']) == -1, key)
    output = []
    for n, top, angle, edge in product(MESHES, ('T1', 'T4'), ANGLES, EDGES):
        i, j, q, fixed = edge
        points = [(cid, angle, n, q, fixed) for cid in names if cid.endswith(top)]
        if complete:
            require(len(points) == 24 and all(k in index for k in points), (top, angle, edge))
        matches = [index[k] for k in points if k in index]
        if not matches:
            continue
        for a in matches:
            for starter, node in [('From', i), ('To', j)]:
                require(tuple(int(a[starter+t]) for t in ('K2_kNm', 'K3_kNm')) == SETTINGS[node], a)
        losses = [z for z in matches if int(z['NetSign']) < 0]
        lifts = [float(z['Change_pct']) for z in matches]
        signs = [(int(z['FieldAtLowStiffnessSign']), int(z['FieldAtHighStiffnessSign'])) for z in matches]
        z = dict(Segments=n, Layout='X3' if top == 'T1' else 'Lambda',
                 Angle_deg=angle, Axis=q, Held_kNm=fixed, N=len(matches))
        for kind in ['Direct', 'Field', 'Net']:
            for val, name in [(-1, 'Negative'), (0, 'Unresolved'), (1, 'Positive')]:
                z[kind+name] = count(matches, kind+'Sign', val)
        z['FieldBothNegative'] = signs.count((-1, -1))
        z['FieldBothPositive'] = signs.count((1, 1))
        z['FieldOpposite'] = sum(a*b == -1 for a, b in signs)
        z['FieldEitherUnresolved'] = sum(a*b == 0 for a, b in signs)
        z.update(MinChange_pct=min(lifts), MedianChange_pct=median(lifts), MaxChange_pct=max(lifts))
        z['LargestFall_pct'] = max((-float(t['Change_pct']) for t in losses), default='')
        z['MinimumDesignFactor'] = min(float(t[k]) for t in matches for k in ('AlphaBefore', 'AlphaAfter'))
        output.append(z)
    if complete:
        require(sum(z['N'] for z in output) == 960 and len(output) == 40, 'step coverage')
    return output


def interactions(inputs, complete):
    selected = [z for z in rows(inputs/'equilibrium_paths.csv') if z['CaseID'] not in CONTROLS]
    seq = []
    for n, top, angle in product(MESHES, ('T1', 'T4'), ANGLES):
        t = [z for z in selected if z['CaseID'].endswith(top) and
             int(z['Segments']) == n and int(z['Angle_deg']) == angle]
        if complete:
            require(len(t) == len(set(z['CaseID'] for z in t)) == 24, 'path coverage')
        if not t:
            continue
        paths = dict(Segments=n, Layout='X3' if top == 'T1' else 'Lambda', Angle_deg=angle, N=len(t))
        for col in ('K2AtLowK3', 'K2AtHighK3', 'K3AtLowK2', 'K3AtHighK2', 'Both'):
            paths[col+'Loss'] = count(t, col, -1)
            paths[col+'Gain'] = count(t, col, 1)
            paths[col+'Open'] = count(t, col, 0)
        for col in ('AllSingleGains', 'K2FirstGains', 'K3FirstGains', 'K2FirstLoss', 'K3FirstLoss'):
            paths[col] = count(t, col, 1)
        paths['OnlyOneIncreasingOrder'] = sum(int(z['K2FirstGains']) + int(z['K3FirstGains']) == 1 for z in t)
        paths['BothOrdersIncrease'] = sum(int(z['K2FirstGains']) == int(z['K3FirstGains']) == 1 for z in t)
        paths['MixedPositive'] = count(t, 'MixedSign', 1)
        paths['MixedNegative'] = count(t, 'MixedSign', -1)
        paths['MixedOpen'] = count(t, 'MixedSign', 0)
        paths['MixedMinimumLower'] = min(float(z['MixedLower']) for z in t)
        paths['MixedMaximumUpper'] = max(float(z['MixedUpper']) for z in t)
        seq.append(paths)
    return seq


def envelopes(inputs, complete):
    comparisons = list(rows(inputs/'mass_and_factor.csv'))
    directions = list(rows(inputs/'layout_order.csv'))
    groups = {}
    for z in comparisons:
        idx = (z['Comparison'], z['Case'], int(z['Segments']))
        setting = (int(z['Angle_deg']), int(z['EqualK_kNm']))
        require(setting not in groups.setdefault(idx, {}), (idx, setting))
        groups[idx][setting] = z
    result = []
    for d in directions:
        key = (d['Comparison'], d['Case'], int(d['Segments']))
        branch = groups.pop(key)
        require(set(branch) == set(product(ANGLES, (2500, 25000))), key)
        ratio = {}
        for (theta, stiffness), t in branch.items():
            require(d['X3'] == t['X3'] and d['Lambda'] == t['Lambda'], key)
            require(t['Lighter'] == ('X3' if int(d['Lighter']) > 0 else 'Lambda'), key)
            v = float(t['AlphaX3']) / float(t['AlphaLambda'])
            require(float(t['FactorRatioLower']) <= v <= float(t['FactorRatioUpper']), key)
            ratio[theta, stiffness] = v
        record = dict(Comparison=key[0], Case=key[1], Segments=key[2], X3=d['X3'], Lambda=d['Lambda'],
                      Lighter=int(d['Lighter']), MassContrast_pct=branch[30, 2500]['MassContrast_pct'])
        for (theta, stiffness), v in sorted(ratio.items()):
            record[f'Ratio{theta}_{stiffness}'] = v
        record['MinRatio'] = min(ratio.values())
        record['MaxRatio'] = max(ratio.values())
        record['OuterLower'] = min(float(z['FactorRatioLower']) for z in branch.values())
        record['OuterUpper'] = max(float(z['FactorRatioUpper']) for z in branch.values())
        record['HigherForX3'] = sum(z['HigherFactor'] == 'X3' for z in branch.values())
        record['HigherForLambda'] = sum(z['HigherFactor'] == 'Lambda' for z in branch.values())
        record['FavourLighter'] = int(d['FavourLighter'])
        result.append(record)
    require(not groups, 'pair coverage')
    if complete:
        require(len(result) == 64, 'panel selection')
    return result


def generate(source, output, complete=True):
    output.mkdir(exist_ok=True, parents=True)
    for func, filename in [(changes, 'axis_effects'), (interactions, 'path_effects'),
                           (envelopes, 'design_ratios')]:
        result = func(source, complete)
        write(output/(filename+'.csv'), result)
        print(filename, len(result))


if __name__ == '__main__':
    cli = ArgumentParser(description='Tabulate equilibrium changes, paths and mass rankings for the common designs.')
    cli.add_argument('--input', type=Path, default=SOURCE)
    cli.add_argument('--output', type=Path, required=True)
    opts = cli.parse_args()
    generate(opts.input, opts.output)

