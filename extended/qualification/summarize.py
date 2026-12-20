import argparse
import csv
from math import isclose
from pathlib import Path


def read(f):
    with f.open(newline='', encoding='utf-8-sig') as fp:
        return list(csv.DictReader(fp))


def write(f, rows):
    with f.open('w', newline='', encoding='utf-8') as fp:
        w = csv.DictWriter(fp, fieldnames=list(rows[0]), lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def check(condition, msg):
    if not condition:
        raise ValueError(msg)


def delta(x, y):
    return 200 * (x-y) / (x+y)


def main():
    ap = argparse.ArgumentParser(description='Join extended search traces to the fixed-vector checks, preserving failures.\n\nThe supplementary comparisons keep the original 48 cases in the archive.\nChanged upper endpoints use only passing assignments. Unmodified panel counts\nare carried over, so A2 updates are selective sensitivity checks.')
    ap.add_argument('--root', type=Path, default=Path.cwd(), help='Data and Code')
    ap.add_argument('--budget', type=Path, required=True, help='Folder with the eight search CSV files')
    ap.add_argument('--checks', type=Path, required=True, help='Folder with the four *_checks.csv files')
    ap.add_argument('--output', type=Path, required=True, help='Destination for the summary tables')
    args = ap.parse_args()
    out = args.output
    out.mkdir(exist_ok=True, parents=True)
    designs = read(args.root/'results/mass_analysis/qualified_designs.csv')
    q = {r['CaseID']: r for r in designs}
    original = {k:float(v['CommonMass_kg']) for k,v in q.items()}
    lower = {k:float(v['LowerBound_kg']) for k,v in q.items()}
    updated = original.copy()
    units = ['D04_N03','V03_N04']
    orders = ['forward','reverse']
    layouts = ['T1','T4']
    checkpoints = []
    comparisons = []
    detail = []
    for unit in units:
        for order in orders:
            records=[]
            for layout in layouts:
                case = unit+'_'+layout
                path = args.budget / f'{case}_{order}.csv'
                search=[s for s in read(path) if int(s['ChargedCall'])]
                n=len(search)
                check(64 <= n <= 128 and int(search[-1]['Sweep']) <= 4, case)
                check([int(s['SolverCallIndex']) for s in search] == list(range(1,n+1)), case)
                check(all(s['AnalysisStatus']=='success' for s in search),case)
                if order=='forward':
                    ref = args.root / Path(q[case]['Input']).parent / 'commonRoleSmall_trace.csv'
                    previous=[s for s in read(ref) if int(s['ChargedCall'])]
                    check([s['SectionIDs'] for s in search[:32]] == [s['SectionIDs'] for s in previous],
                          'First 32 proposals differ: '+case)
                record=dict(CaseID=case,Order=order,ChargedCalls=n,FinalSweep=search[-1]['Sweep'])
                for label,stop in [('32',32),('64',64),('End',n)]:
                    best = min((s for s in search[:stop] if int(s['Feasible'])),
                               key=lambda x:float(x['Mass_kg']))
                    x = float(best['Mass_kg'])
                    check(isclose(x,float(search[stop-1]['BestFeasibleMass_kg']),rel_tol=1e-10),case)
                    record[f'Best{label}_kg']=x
                record['Drop32ToEnd_pct']=100*(1-x/record['Best32_kg'])
                ids=tuple(map(int,best['SectionIDs'].strip(',').split(',')))
                record['FinalIDs']=' '.join(map(str, ids))
                checkrows=read(args.checks/f'{case}_checks.csv')
                checks=[c for c in checkrows if c['Orders'] in ('both',order)]
                check(len(checks)==3 and {c['Scenario'] for c in checks} ==
                      {'original','isotropic2500','isotropic25000'},case)
                for c in checks:
                    check(c['CaseID']==case and tuple(map(int,c['SectionIDs'].split()))==ids,case)
                    check(isclose(float(c['Mass_kg']),x,rel_tol=1e-10),case)
                    ok = all(float(c[s])<=1.000001 for s in ('Ratio1','RatioHalf','RatioFine'))
                    check(bool(int(c['ResponsePass']))==ok,case)
                    ok = ok and int(c['N4Pass']) and int(c['N8Pass'])
                    check(bool(int(c['Accepted']))==bool(ok),case)
                    if c['Orders']!='both' or order=='forward':
                        detail.append(c)
                record['CommonPass']=int(all(int(c['Accepted']) for c in checks))
                record['FailedScenarios']=' '.join(c['Scenario'] for c in checks if not int(c['Accepted']))
                record['MaxRatio']=max(float(c[h]) for c in checks for h in ('Ratio1','RatioHalf','RatioFine'))
                if record['CommonPass']:
                    updated[case]=min(updated[case],x)
                checkpoints.append(record)
                records.append(record)
            a,b=records
            row=dict(Pair=unit,Order=order,CallsX3=a['ChargedCalls'],CallsLambda=b['ChargedCalls'])
            for label in ('32','64','End'):
                key=f'Best{label}_kg'
                row[f'Delta{label}_pct']=delta(a[key],b[key])
            row['BothPass']=int(a['CommonPass'] and b['CommonPass'])
            comparisons.append(row)
    check(len(detail)==18, 'Expected six distinct final assignments at three restraints')
    write(out/'search_checkpoints.csv',checkpoints)
    write(out/'screening_comparisons.csv',comparisons)
    write(out/'unique_scenario_results.csv',detail)
    changes=[]
    for unit in units:
        for level in ['A1','A2']:
            key=unit if level=='A1' else unit[:3]
            row=dict(Comparison=level,Unit=key)
            for tag,layout in zip(('X3','Lambda'),layouts):
                group=[i for i in q if i.startswith(key+'_') and i.endswith(layout)]
                check(len(group)==(1 if level=='A1' else 3),key)
                row[tag+'Lower_kg']=min(lower[i] for i in group)
                for label,m in [('Original',original),('Updated',updated)]:
                    value,case=min((m[i],i) for i in group)
                    row[tag+label+'_kg']=value
                    row[tag+label+'Case']=case
            for label in ['Original','Updated']:
                x=row['X3'+label+'_kg']
                y=row['Lambda'+label+'_kg']
                row[label+'Delta_pct']=delta(x,y)
                row[label+'Lower_pct']=delta(row['X3Lower_kg'],y)
                row[label+'Upper_pct']=delta(x,row['LambdaLower_kg'])
            changes.append(row)
    write(out/'selective_updates.csv',changes)
    print('Distinct scenario checks',len(detail))
    print('Passing scenarios',sum(int(i['Accepted']) for i in detail))
    print('Failure records',[(r['CaseID'],r['Orders'],r['Scenario'],r['ModeFine'],r['RatioFine'])
         for r in detail if not int(r['Accepted'])])
    print('All checks and joins completed.')


if __name__=='__main__':
    main()

