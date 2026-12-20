import argparse
import csv
import json
from collections import Counter, defaultdict
from math import dist, fsum, isclose, pi, isfinite
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
MASS = ROOT/'results/mass_analysis'
STUDY = ROOT/'results/section_starts'
SMALL, MID = 'commonRoleSmall', 'commonRoleMid'
ROLES = ('Leg', 'Brace', 'Crossbar')
SETTINGS = {'original', 'isotropic2500', 'isotropic25000'}


def require(condition, case):
    if not condition:
        raise ValueError(case)


def csvrows(f):
    with f.open('r', encoding='utf-8-sig', newline='') as src:
        return list(csv.DictReader(src))


def write(f, rows):
    with f.open('w', encoding='utf-8', newline='') as dst:
        writer = csv.DictWriter(dst, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def near(a, b):
    return isclose(float(a), float(b), rel_tol=3e-11, abs_tol=2e-12)


def load(f):
    return json.loads(f.read_text(encoding='utf-8-sig'))


def mass_by_role():
    data = ROOT/'inputs/mass'
    area = {}
    for z in csvrows(data/'catalogue.csv'):
        d, t = int(z['D_mm']), int(z['T_mm'])
        area[int(z['ID'])] = pi*t*(d-t)
        require(near(area[int(z['ID'])], z['Area_mm2']), z)
    require(len(area) == 763, 'catalogue rows')
    spans = defaultdict(list)
    role = {}
    for z in csvrows(data/'physical_members.csv'):
        key = z['CaseID'], int(z['GroupID'])
        pts = [[float(z[x+suffix]) for x in 'XYZ'] for suffix in ('i', 'j')]
        length = dist(*pts)
        require(near(length, z['Length_mm']), z)
        spans[key].append(length)
        role_id = int(z['MemberClass'])
        require(role_id in (1, 2, 3) and role.setdefault(key, role_id) == role_id, z)
    require(len(spans) == 714, 'member groups')
    rec = {z['CaseID']: z for z in csvrows(MASS/'qualified_designs.csv')}
    source = ROOT/load(ROOT/'inputs/archive_selection.json')['MassDirectory']
    assigned, split = {}, []
    for cid, line in sorted(rec.items()):
        case = load(source/cid/'completed.json')
        small, mid = case['Starts']
        require(case['CaseID'] == cid and case['CommonQualified'] and small['Pass'] and mid['Pass'], cid)
        require(small['IDs'] == case['CommonIDs'] == case['NominalIDs'] and
                small['Name'] == SMALL and mid['Name'] == MID, cid)
        g = int(line['GroupCount'])
        for item in (small, mid):
            name = item['Name']
            by_kind = defaultdict(list)
            require(len(item['IDs']) == g, cid)
            for j, index in enumerate(item['IDs'], 1):
                key = cid, j
                mass = 7.85e-6*fsum(spans[key])*area[index]
                by_kind[ROLES[role[key]-1]].append(mass)
                split.append(dict(CaseID=cid, Start=name, GroupID=j, MemberClass=role[key],
                                  SectionID=index, Mass_kg=mass))
            parts = {k: fsum(by_kind[k]) for k in ROLES}
            total = fsum(parts.values())
            require(near(total, item['Mass_kg']), (cid, name))
            assigned[cid, name] = dict(Mass=total, **parts)
        require(near(assigned[cid, SMALL]['Mass'], line['CommonMass_kg']), cid)
    require(len(rec) == 48 and len(split) == 1428, 'vector coverage')
    return assigned, split


def verify(f, assigned):
    fine = {(z['CaseID'], z['Scenario']): z for z in
            csvrows(ROOT/'results/mass_sampling/full_witness_sampling/scenario_results.csv')}
    initial = ROOT/load(ROOT/'inputs/archive_selection.json')['MassDirectory']
    all_mid = defaultdict(set)
    controls = defaultdict(set)
    decision = {}
    for z in csvrows(f):
        cid, s, env = z['CaseID'], z['Start'], z['Scenario']
        require(near(z['Mass_kg'], assigned[cid, s]['Mass']), z)
        vals = [float(z[k]) for k in ('Ratio1', 'RatioHalf', 'RatioFine')]
        require(all(isfinite(x) and x > 0 for x in vals), z)
        good = max(vals) <= 1.000001
        both = all(int(z[m]) == 1 for m in ('N4Pass', 'N8Pass'))
        require(good == bool(int(z['ResponsePass'])) and (good and both) == bool(int(z['Accepted'])), z)
        require((int(z['UnresolvedLeaves']) == 0) == both, z)
        require(float(z['DamageFine'])+1.e-11 >= float(z['DamageHalf']), z)
        require(0 <= float(z['Residual']) < 1.e-7 and 0 <= float(z['HarmonicError']) < 1.e-8, z)
        if s == SMALL:
            require(good and both and env not in controls[cid], z)
            controls[cid].add(env)
            ref = fine[cid, env]
            for a, b in [('RatioFine', 'MaxConstraintRatio'), ('RatioHalf', 'InheritedMaxConstraintRatio'),
                         ('DamageHalf', 'InheritedMaxFatigueDamage'), ('DamageFine', 'MaxFatigueDamage')]:
                require(near(z[a], ref[b]), (cid, env, a))
            rows = csvrows(initial/cid/'qualification_trace.csv')
            for phase, value in (('common-coarse', vals[0]), ('common-final', vals[1])):
                match = [x for x in rows if x['Phase'] == phase and x['Scenario'] == env]
                require(len(match) == 1 and near(value, match[0]['MaxConstraintRatio']), (cid, phase, env))
                n = int(z['N4Trials']) + (int(z['N8Trials']) if phase == 'common-final' else 0)
                require(n == int(match[0]['BoxTrials']), (cid, phase, n))
        else:
            require(s == MID and env not in all_mid[cid], z)
            all_mid[cid].add(env)
            decision[cid] = decision.get(cid, True) and good and both
    require(set(controls) == {'D01_N05_T1', 'V01_N05_T4'}, 'small controls')
    require(len(all_mid) == 48 and all(x == SETTINGS for x in [*all_mid.values(), *controls.values()]),
            'condition coverage')
    return decision


def compare(assigned, valid):
    results = []
    choices = sorted(cid[:-3] for (cid, s) in assigned if cid.endswith('_T1') and s == SMALL)
    require(len(choices) == 24, 'matched sets')
    for key in choices + sorted(set(c[:3] for c in choices)):
        groups = [k for k in choices if k.startswith(key)]
        row = dict(Comparison='A1' if len(groups) == 1 else 'A2', Block=key[:3],
                   Panels=int(key[5:]) if len(groups) == 1 else '')
        parts = []
        for start, label in [(SMALL, 'Small'), (MID, 'Mid')]:
            pair = []
            for top, suffix in [('X', '_T1'), ('Lambda', '_T4')]:
                names = [k+suffix for k in groups if start == SMALL or valid[k+suffix]]
                best = min(names, key=lambda t: (assigned[t, start]['Mass'], t)) if names else ''
                row[label+top] = best
                row[label+top+'Options'] = len(names)
                pair.append(assigned[best, start] if best else None)
            if all(pair):
                x, y = pair
                parts.append({k: x[k]-y[k] for k in x})
                a = parts[-1]['Mass']
                row[label+'Difference_kg'] = a
                row[label+'Contrast_pct'] = 200*a/(x['Mass']+y['Mass'])
                row[label+'Lighter'] = 'X3' if a < 0 else 'Lambda' if a > 0 else 'equal'
                row[label+'OnePercent'] = int(201*x['Mass'] <= 199*y['Mass'])
            else:
                for h in ['Difference_kg', 'Contrast_pct', 'Lighter', 'OnePercent']:
                    row[label+h] = ''
        ready = len(parts) == 2
        row['Comparable'] = int(ready)
        row['Reversal'] = int(parts[0]['Mass']*parts[1]['Mass'] < 0) if ready else ''
        for k in ROLES + ('Mass',):
            row[k+'Shift_kg'] = parts[1][k]-parts[0][k] if ready else ''
        if ready:
            require(abs(fsum(row[k+'Shift_kg'] for k in ROLES)-row['MassShift_kg']) < 1e-7, key)
        results.append(row)
    return results


def main():
    p = argparse.ArgumentParser(description='Compare the two initial section assignments without resizing any of the retained vectors.')
    p.add_argument('--input', type=Path, default=STUDY/'alternate_envelopes.csv')
    p.add_argument('--output', type=Path, required=True)
    opts = p.parse_args()
    assigned, groups = mass_by_role()
    decisions = verify(opts.input, assigned)
    results = compare(assigned, decisions)
    opts.output.mkdir(parents=True, exist_ok=True)
    write(opts.output/'start_vectors.csv', groups)
    write(opts.output/'start_order.csv', results)
    print('Mid start assignments passing all checks', sum(decisions.values()), 'of', len(decisions))
    for case in ['A1', 'A2']:
        selected = [t for t in results if t['Comparison'] == case and t['Comparable']]
        print(case, 'paired comparisons', len(selected),
              'lighter designs', dict(Counter((t['SmallLighter'], t['MidLighter']) for t in selected)))


if __name__ == '__main__':
    main()
