from pathlib import Path
from decimal import Decimal
import argparse
import csv

ROOT = Path(__file__).resolve().parents[2]


def read(path):
    with path.open(encoding='utf-8-sig', newline='') as fp:
        return list(csv.DictReader(fp))


def eligible(upper, lower):
    return 199*lower >= 201*upper


def contrast(upper, lower):
    return 200*(upper-lower)/(upper+lower)


def analyse(source):
    qpath = ROOT/'vendor/Code_and_Data/catalogue/results/bounds'
    table = read(source/'catalogue_designs.csv')
    alternative = read(source/'tolerance_designs.csv')
    steps = read(qpath/'events_python/case_events.csv')
    grid = read(qpath/'python/case_grid.csv')
    low = {(x['CaseID'], Decimal(x['u_g'])): Decimal(x['GuardedLower_kg']) for x in grid}
    fam = sorted({r['FamilyID'] for r in table})
    affected = {r['CaseID'] for r in table if Decimal(r['MaxConstraintRatio']) > Decimal('1.000001')}
    assert len(table)==80 and len(fam)==40 and len(low)==1680
    assert affected=={r['CaseID'] for r in alternative}
    assert all(Decimal(r['MaxConstraintRatio']) <= Decimal('1.0001') for r in table)
    out = []
    for mode, tol in [('OriginalPass', '0.0001'), ('TightPass', '0.000001')]:
        limit = Decimal(1)+Decimal(tol)
        mass = {r['CaseID']:Decimal(r['Mass_kg']) for r in table if Decimal(r['MaxConstraintRatio']) <= limit}
        for design in affected:
            rows = [r for r in alternative if r['CaseID']==design and r[mode] in {'1','True','true'}]
            assert all(Decimal(r['MaxResponse'])<=limit for r in rows)
            mass[design] = min(Decimal(r['Mass_kg']) for r in rows)
        assert len(mass)==80
        for block in fam:
            x = block + '_T1'
            y = block + '_T4'
            upper = mass[x] + Decimal('1e-12')*max(1,mass[x])
            first = low[y,Decimal('.8')]
            last = low[y,Decimal('1')]
            baseline = eligible(upper,first)
            endpoint = eligible(upper,last)
            events = sorted((r for r in steps if r['CaseID']==y), key=lambda v: int(v['EventIndex']))
            switches = [r for r in events if eligible(upper, Decimal(r['GuardedBefore_kg'])) and not eligible(upper, Decimal(r['GuardedAfter_kg']))]
            assert len(switches)==int(baseline)-int(endpoint)
            hit = switches[0] if switches else None
            out.append(dict(FamilyID=block,Tolerance=tol,MassX3_kg=mass[x],MassLambda_kg=mass[y],
                            SupportAt08=int(baseline),SupportAt1=int(endpoint),
                            FirstLoss=hit['EventParameter'] if hit else '',
                            EventID=hit['EventID'] if hit else '',
                            Before_pct=contrast(upper,Decimal(hit['GuardedBefore_kg'])) if hit else '',
                            After_pct=contrast(upper,Decimal(hit['GuardedAfter_kg'])) if hit else ''))
    return out


def reentry(source, fixed):
    cached = read(source/'catalogue_designs.csv')
    strict = Decimal('0.000001')
    limit = Decimal(1) + strict
    target = Decimal('0.8')
    changed = [row for row in cached if Decimal(row['MaxConstraintRatio']) > limit]
    assert len(changed) == 1 and changed[0]['GoverningConstraint'] == 'slenderness'
    job = changed[0]
    block = job['FamilyID']
    before = next(row for row in fixed if row['FamilyID'] == block and row['Tolerance']=='0.0001')
    after = next(row for row in fixed if row['FamilyID'] == block and row['Tolerance']=='0.000001')
    assert job['CaseID']==block+'_T1' and before['SupportAt08'] and after['SupportAt08']
    others = max(Decimal(job[k])/scale for k,scale in
                 [('Strength',target), ('Stability',target), ('FatigueDamage',1),
                  ('LocalRatio',1), ('DisplacementRatio',1)])
    assert others <= limit
    rejoin = Decimal(job['Slenderness'])/limit
    assert abs(Decimal(job['Slenderness'])/target-Decimal(job['MaxConstraintRatio']))<Decimal('1e-12')
    f = ROOT/'vendor/Code_and_Data/catalogue/results/bounds/events_python/case_events.csv'
    events = sorted((row for row in read(f) if row['CaseID']==block+'_T4'), key=lambda r: int(r['EventIndex']))
    first = Decimal(events[0]['EventLowerDecimal'])
    assert target < rejoin < first < Decimal(after['FirstLoss']) < Decimal(before['FirstLoss'])
    return dict(FamilyID=block, StrictTolerance=strict, MaximumOtherRatio=others,
                ReentryAt=rejoin, TargetIncrement=rejoin-target,
                FirstCompetingTransition=events[0]['EventParameter'],
                FixedDesignLoss=after['FirstLoss'], ReentryLoss=before['FirstLoss'],
                ReentryLossEvent=before['EventID'], MassChange_kg=after['MassX3_kg']-before['MassX3_kg'])


def main():
    parser=argparse.ArgumentParser(description='Recalculate the first loss of support at fixed catalogue bounds.')
    parser.add_argument('--input', type=Path, default=ROOT/'results/catalogue_designs')
    parser.add_argument('--output', type=Path, required=True)
    args=parser.parse_args()
    out=analyse(args.input)
    args.output.mkdir(exist_ok=True, parents=True)
    with (args.output/'tolerance_transitions.csv').open('w', encoding='utf-8', newline='') as fp:
        writer=csv.DictWriter(fp,fieldnames=out[0].keys())
        writer.writeheader()
        writer.writerows(out)
    state = reentry(args.input, out)
    with (args.output/'tolerance_reentry.csv').open('w', encoding='utf-8', newline='') as fp:
        writer=csv.DictWriter(fp,fieldnames=state.keys())
        writer.writeheader()
        writer.writerow(state)
    print('Reentry at', state['ReentryAt'], 'first loss after reentry', state['ReentryLoss'])
    for tol in sorted({s['Tolerance'] for s in out}):
        subset=[s for s in out if s['Tolerance']==tol]
        print('Tolerance',tol,'pairs',len(subset),'support at 0.8',sum(s['SupportAt08'] for s in subset),
              'support at 1',sum(s['SupportAt1'] for s in subset))
    for a,b in zip(out[:40],out[40:]):
        if a['FirstLoss']!=b['FirstLoss']:
            print(a['FamilyID'], a['FirstLoss'], b['FirstLoss'])


if __name__=='__main__':
    main()

