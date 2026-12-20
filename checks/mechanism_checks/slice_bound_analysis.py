





from pathlib import Path
import argparse
import csv
import datetime
import hashlib
import json
import math

stage = Path(__file__).resolve().parents[2]
parser=argparse.ArgumentParser()
parser.add_argument('--input',type=Path,required=True)
parser.add_argument('--output',type=Path,required=True)
args=parser.parse_args()
source=args.input.resolve()
out=args.output.resolve()
out.mkdir(parents=True,exist_ok=True)
if source==out and source.name=='formal_f8a8b287a85ab3e6':
    raise ValueError('Choose a new output directory for retained evidence')
rows = list(csv.DictReader((source / 'states.csv').open(encoding='utf-8-sig')))
grid = [250., 1000., 2500., 10000., 100000.]
primary = [r for r in rows if r['Group'] == 'primary']
assert len(primary) == 200
lookup = {(r['CaseID'], float(r['AngleDeg']), float(r['K2_kNm']),
           float(r['K3_kNm']), r['ForceField']): r for r in primary}

def get(case, angle, k2, k3, field):
    return lookup[(case, angle, k2, k3, field)]

def value(row):
    return float(row['ExactLowerFactor'])

bound_rows, sensitivities, mixed = [], [], []
for case in ['C005_T1', 'C005_T4']:
    for angle in [30., 60.]:
        for k2 in grid:
            for k3 in grid:
                own, fixed = (get(case, angle, k2, k3, f) for f in ['own', 'P0'])
                high3 = get(case, angle, k2, grid[-1], 'P0')
                high2 = get(case, angle, grid[-1], k3, 'P0')
                upper_lower = min(value(high3), value(high2))
                upper_upper = min(float(high3['ExactUpperFactor']), float(high2['ExactUpperFactor']))
                factor = value(fixed)

                assert factor <= upper_upper + 1e-10
                bound_rows.append(dict(CaseID=case, AngleDeg=angle, K2_kNm=k2, K3_kNm=k3,
                    OwnFactor=value(own), P0Factor=factor,
                    HighM3SliceFactor=value(high3), HighM2SliceFactor=value(high2),
                    TwoSliceUpperLowerEndpoint=upper_lower,
                    TwoSliceUpperUpperEndpoint=upper_upper,
                    RelativeUpperGap=(upper_lower-factor)/factor,
                    OwnRelativeToP0=(value(own)-factor)/factor,
                    OwnM2Fraction=float(own['ExactGlobalM2Fraction']),
                    P0M2Fraction=float(fixed['ExactGlobalM2Fraction']),
                    P0Class=int(fixed['ExactDominantClass']),
                    P0RelativeSpectralGap12=float(fixed['RelativeSpectralGap12']),
                    LimitingSlice='high-M3' if value(high3) <= value(high2) else 'high-M2',
                    InteriorOfHighBoundary=(k2 != grid[-1] and k3 != grid[-1])))
        for field in ['own', 'P0']:
            for axis in [2, 3]:
                for other in grid:
                    for low, high in zip(grid[:-1], grid[1:]):
                        a = get(case, angle, low, other, field) if axis == 2 else get(case, angle, other, low, field)
                        b = get(case, angle, high, other, field) if axis == 2 else get(case, angle, other, high, field)
                        slope = math.log(value(b)/value(a))/math.log(high/low)
                        sensitivities.append(dict(CaseID=case, AngleDeg=angle, ForceField=field,
                            VaryingAxis=axis, OtherAxisStiffness_kNm=other, LowStiffness_kNm=low,
                            HighStiffness_kNm=high, LowFactor=value(a), HighFactor=value(b),
                            SignedLogSecantSensitivity=slope,
                            SignedOrdinaryRelativeChange=(value(b)-value(a))/value(a)))
            for low2, high2 in zip(grid[:-1], grid[1:]):
                for low3, high3 in zip(grid[:-1], grid[1:]):
                    a, b, c, d = [get(case, angle, x, y, field)
                                  for x, y in [(low2, low3), (high2, low3), (low2, high3), (high2, high3)]]
                    delta = math.log(value(d)*value(a)/(value(b)*value(c)))
                    mixed.append(dict(CaseID=case, AngleDeg=angle, ForceField=field,
                        K2Low=low2, K2High=high2, K3Low=low3, K3High=high3,
                        MixedLogDifference=delta,
                        MixedLogSecant=delta/(math.log(high2/low2)*math.log(high3/low3)),
                        MultiplicativeInteraction=math.expm1(delta)))

def write(name, data):
    with (out / name).open('w', encoding='utf-8', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(data[0]))
        writer.writeheader()
        writer.writerows(data)

write('two_slice_upper_bound.csv', bound_rows)
write('signed_log_sensitivities.csv', sensitivities)
write('mixed_log_secants.csv', mixed)
interior = [r for r in bound_rows if r['InteriorOfHighBoundary']]
receipt = dict(Pass=True, PosthocExploratory=True, NewFiniteElementSolves=0,
    BoundPoints=len(bound_rows), InteriorPoints=len(interior), SignedSecants=len(sensitivities),
    MixedLogRectangles=len(mixed),
    MaximumInteriorRelativeUpperGap=max(r['RelativeUpperGap'] for r in interior),
    MinimumInteriorRelativeUpperGap=min(r['RelativeUpperGap'] for r in interior),
    Meaning='Two high stiffness slices provide an upper bound for the factor at the fixed reference force field.',
    SourceSHA256=hashlib.sha256((source/'states.csv').read_bytes()).hexdigest(),
    ScriptSHA256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
    UTC=datetime.datetime.now(datetime.timezone.utc).isoformat())
(out/'slice_bound_analysis_receipt.json').write_text(json.dumps(receipt, indent=2), encoding='utf-8')
print(json.dumps(receipt, indent=2))
