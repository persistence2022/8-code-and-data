import argparse
import csv
from collections import defaultdict
from decimal import Decimal, localcontext
from fractions import Fraction
from itertools import combinations
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
D = Decimal
PI = D('3.14159265358979323846264338327950288419716939937510582')


def records(path):
    with path.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))


def require(value, key):
    if not value:
        raise ValueError(str(key))


def pair(row):
    return row['CaseID'], int(row['GroupID'])


def check_panels(folder):
    angles = defaultdict(dict)
    for row in records(folder/'panel_assignment_candidates.csv'):
        angles[row['BlockID']][int(row['Nseg'])] = D(row['X3FaceAngle_deg'])
    out = []
    for row in records(folder/'outer_blocks.csv'):
        key = row['BlockID']
        theta = angles[key]
        require(set(theta) == set(range(2, 21)), key)
        choices = [(
            sum((theta[n]-target)**2 for n, target in zip(reversed(p), (40, 45, 50))), p)
            for p in combinations(sorted(theta), 3)]
        choices.sort()
        counts = tuple(int(row['N_for'+str(x)]) for x in (50, 45, 40))
        require(choices[0][1] == counts, key)
        require(abs(choices[0][0]-D(row['SquaredAngleDeviation'])) < D('1e-9'), key)
        out.append((key, len(choices), choices[1][0]-choices[0][0]))
    require(len(out) == 8, 'outer blocks')
    return out


def check(root):
    folder = root/'inputs/mass'
    target = root/'results/mass_analysis'
    data = records(folder/'nodes.csv')
    scale = 10**max(-D(s[t+'_mm']).as_tuple().exponent for s in data for t in 'XYZ')
    nodes = {}
    for s in data:
        p = tuple(D(s[t+'_mm'])*scale for t in 'XYZ')
        require(all(v == int(v) for v in p), s['NodeID'])
        k = (s['CaseID'], s['NodeID'])
        require(k not in nodes, k)
        nodes[k] = tuple(int(v) for v in p)
    areas, radius = {}, {}
    for z in records(folder/'catalogue.csv'):
        i, d, t = map(int, (z['ID'], z['D_mm'], z['T_mm']))
        require(i not in areas and d > 2*t > 0, i)
        areas[i] = (d-t)*t
        radius[i] = d*d+(d-2*t)**2
    require(len(areas) == 763, 'section catalogue')
    lengths = defaultdict(list)
    for e in records(folder/'physical_members.csv'):
        a, b = (nodes[e['CaseID'], e['Node'+k]] for k in 'IJ')
        l2 = sum((x-y)**2 for x, y in zip(a, b))
        require(l2 > 0, pair(e))
        lengths[pair(e)].append((l2, int(e['MemberClass'])))
    relax = Fraction(1000100000001, 10**12)
    factor = {limit: (Fraction(4, 5)*limit*relax*scale)**2 for limit in (150, 180)}
    selected = {pair(z): z for z in records(target/'section_vectors.csv')}
    masses = defaultdict(lambda: [D(0), D(0), D(0)])
    require(len(lengths) == len(selected) == 714, 'groups')
    counts = [0, 0, 0]
    nearest = None
    changes = [0, 0]
    squared = [Fraction(1000001, 1000000)**2, Fraction(1, 1)]
    rescale = [x/relax**2 for x in squared]
    tied = 0
    for s in records(folder/'groups_and_bounds.csv'):
        key = pair(s)
        limit = 150 if int(s['MemberClass']) == 1 else 180
        require(all(c == int(s['MemberClass']) for _, c in lengths[key]), key)
        length2 = max(x for x, _ in lengths[key])
        left = 16*length2*factor[limit].denominator
        multiplier = factor[limit].numerator
        eligible = []
        for section, radius16 in radius.items():
            delta = radius16*multiplier-left
            for z, ratio in enumerate(rescale):
                smaller = (radius16*multiplier*ratio.numerator >= left*ratio.denominator)
                changes[z] += int(smaller != (delta >= 0))
            if delta == 0:
                counts[2] += 1
            if delta >= 0:
                eligible.append((areas[section], section))
                counts[0] += 1
            else:
                counts[1] += 1
            if nearest is None or abs(delta)*nearest[1] < nearest[0]*left:
                nearest = (abs(delta), left, key, section)
        lower = int(s['LowerSectionRow'])
        require((areas[lower], lower) in eligible and areas[lower] == min(eligible)[0], key)
        tied += int(sum(v == areas[lower] for v, _ in eligible) > 1)
        length = sum(D(x).sqrt() for x, _ in lengths[key])/scale
        identifiers = [lower, int(selected[key]['CommonID']), int(selected[key]['NominalID'])]
        for i, idx in enumerate(identifiers):
            require((areas[idx], idx) in eligible, (key, idx))
            masses[key[0]][i] += length*areas[idx]*PI*D('0.00000785')
    errors = [D(0), D(0), D(0)]
    for s in records(target/'qualified_designs.csv'):
        z = masses[s['CaseID']]
        z[0] -= D('1e-12')*max(1, z[0])
        for i, label in enumerate(['LowerBound_kg', 'CommonMass_kg', 'NominalMass_kg']):
            errors[i] = max(errors[i], abs(z[i]-D(s[label])))
    require(len(masses) == 48 and max(errors) < D('1e-6'), errors)
    require(sum(counts[:2]) == len(lengths)*len(areas), counts)
    panels = check_panels(folder)
    return [dict(Designs=len(masses), CatalogueRows=len(areas), Groups=len(lengths),
                 Eligible=counts[0], Ineligible=counts[1], OnBoundary=counts[2],
                 ChangedAtTightTolerance=changes[0], ChangedAtZeroTolerance=changes[1],
                 MinSquaredRelativeSeparation=D(nearest[0])/nearest[1],
                 ClosestCase=nearest[2][0], ClosestGroup=nearest[2][1],
                 ClosestSection=nearest[3], TiedMinimumGroups=tied,
                 MaxLowerDifference_kg=errors[0], MaxCommonDifference_kg=errors[1],
                 MaxNominalDifference_kg=errors[2], PanelChoices=sum(i for _, i, _ in panels),
                 MinGap_deg2=min(p for _, _, p in panels))]


def main():
    parser = argparse.ArgumentParser(description='Independent section membership and area check using decimal coordinates as supplied.')
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    with localcontext() as ctx:
        ctx.prec = 54
        result = check(ROOT)
    with (args.output/'catalogue_integer.csv').open('w', encoding='utf-8', newline='') as f:
        w = csv.DictWriter(f, result[0].keys())
        w.writeheader()
        w.writerows(result)
    print(result[0])


if __name__ == '__main__':
    main()

