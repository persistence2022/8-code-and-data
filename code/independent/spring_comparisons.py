import argparse
import csv
import json
import math
from pathlib import Path


def write(folder, name, rows):
    with (folder / (name + '.csv')).open('w', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f, list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def compare(source, folder):
    folder.mkdir(parents=True, exist_ok=True)
    if source.resolve() == folder.resolve():
        raise ValueError("Separate the input and output directories")
    by = {}
    with (source / 'states.csv').open(encoding='utf-8-sig') as f:
        for row in csv.DictReader(f):
            if row['Purpose'] != 'formal':
                continue
            if int(row['Segments']) != 4:
                raise ValueError(row['Segments'])
            key = (row['CaseID'], int(row['AngleDeg']), float(row['K2_kNm']),
                   float(row['K3_kNm']), row['FieldTag'])
            if key in by:
                raise ValueError(key)
            by[key] = row
    towers = ['C005_T1', 'C005_T4']
    angles = range(0, 360, 30)
    rigid = math.inf
    if len(by) != 552:
        raise ValueError('Expected 552 formal restraint records')
    for tower in towers:
        for a in angles:
            for k, field in [(0, 'P0'), (rigid, 'PInf')]:
                by[tower, a, k, rigid, field] = by[tower, a, k, rigid, 'own']
    endpoint = []
    fixed = []
    pairs = []
    def threshold(key):
        return float(by[key]['CriticalUpper'])
    for tower in towers:
        for a in angles:
            x, y, z, t = (threshold((tower, a, k, rigid, field))
                          for field in ('P0', 'PInf') for k in (0, rigid))
            total = math.log(t / x)
            c0, r1 = math.log(y / x), math.log(t / y)
            r0, c1 = math.log(z / x), math.log(t / z)
            mean_c = (c0 + c1) / 2
            mean_r = (r0 + r1) / 2
            endpoint.append(dict(CaseID=tower, AngleDeg=a, K0_P0=x, KInf_P0=y,
                K0_PInf=z, KInf_PInf=t, TotalLogChange=total,
                FixedForceConnectionLogChangeFirst=c0,
                ForceRedistributionLogChangeAfter=r1,
                ForceRedistributionLogChangeFirst=r0,
                FixedForceConnectionLogChangeAfter=c1,
                PathAverageConnectionLogChange=mean_c, PathAverageForceLogChange=mean_r,
                PathAverageConnectionShare=mean_c / total,
                AdditiveResidual=mean_c + mean_r - total))
    own = [(tower, a, k, l) for tower, a, k, l, field in by if field == 'own']
    for tower, a, k, l in sorted(own, key=lambda x: (math.isfinite(x[-1]), x)):
        key = tower, a, k, l, 'P0'
        b = threshold(key)
        c = threshold((tower, a, k, l, 'own'))
        fixed.append(dict(CaseID=tower, AngleDeg=float(a), K2_kNm=k, K3_kNm=l,
            SelfConsistentThreshold=c, FixedP0Threshold=b, OwnOverFixedP0=c / b,
            RelativeOwnVersusFixedP0=c / b - 1, AppliedToOwnPrestressRelativeDifference=
            float(by[key]['AppliedToOwnPrestressRelativeDifference'])))
    fields = ['own', 'P0', 'PInf']
    params = ('DominantMember', 'DominantClass', 'LegBendingFraction',
              'BraceBendingFraction', 'CrossbarBendingFraction', 'GlobalM2BendingFraction',
              'GlobalM3BendingFraction', 'DominantMemberM2Fraction')
    settings = sorted({(k, l, a, fields.index(field)) for tower, a, k, l, field in by})
    for k, l, a, j in settings:
        f = fields[j]
        x, y = [(tower, a, k, l, f) for tower in towers]
        b, c = threshold(x), threshold(y)
        row = dict(K2_kNm=k, K3_kNm=l, AngleDeg=a, FieldTag=f, X3Threshold=b,
                   LambdaThreshold=c, X3OverLambda=b / c)
        for prefix, key in [('X3', x), ('Lambda', y)]:
            row.update({prefix + name: float(by[key][name]) for name in params})
        pairs.append(row)
    if (len(endpoint), len(fixed), len(pairs)) != (24, 264, 300):
        raise ValueError('Incomplete comparison grid')
    write(folder, 'endpoint_operator_decomposition', endpoint)
    write(folder, 'self_consistent_vs_fixed_P0', fixed)
    write(folder, 'same_angle_topology_comparison', pairs)


if __name__ == '__main__':
    root = Path(__file__).resolve().parents[2]
    source = json.loads((root / 'inputs' / 'archive_selection.json').read_text('utf-8-sig'))
    p = argparse.ArgumentParser()
    p.add_argument('--input', type=Path, default=root / source['PhysicalSpringsDirectory'])
    p.add_argument('--output', type=Path, required=True)
    args = p.parse_args()
    compare(args.input, args.output)
