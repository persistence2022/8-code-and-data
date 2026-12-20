


from pathlib import Path
import csv,json,hashlib,datetime,re,argparse,tempfile
root=Path(__file__).resolve().parents[2]
parser=argparse.ArgumentParser();parser.add_argument('--input',type=Path,default=root/'results/directional');parser.add_argument('--output',type=Path);args=parser.parse_args();source=args.input.resolve();out=args.output or Path(tempfile.mkdtemp(prefix='direction_audit_'));out.mkdir(parents=True,exist_ok=True)
def read(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def flag(value):return str(value).lower() in ('1','true')
def tile(items,left,right):
    items=sorted(items,key=lambda x:x['left'])
    assert items and abs(items[0]['left']-left)<1e-9 and abs(items[-1]['right']-right)<1e-9
    assert all(x['right']>x['left'] for x in items)
    assert all(abs(a['right']-b['left'])<1e-9 for a,b in zip(items,items[1:]))
    assert abs(sum(x['right']-x['left'] for x in items)-(right-left))<1e-8
mapping={int(x['RecordedRow']):int(x['DistinctVectorID']) for x in read(root/'checks/numerical_checks/duplicates.csv')}
details=[];summaries=[];sources=[];runs=[]
for directory in sorted(source.iterdir()):
    if not directory.is_dir():continue
    if not (directory/'summary.csv').exists() or not (directory/'protocol_used.json').exists():continue
    p=json.loads((directory/'protocol_used.json').read_text(encoding='utf-8-sig'))
    if 'AngleSectorWidths_deg' not in p:continue
    levels=len(p['AngleSectorWidths_deg']);run_summary=read(directory/'summary.csv');runs.append(directory.name)
    for expected in run_summary:
        case=expected['CaseID']
        if directory.name.startswith('fresh_'):
            beta=float(expected['FactorRelativeToInheritedN4Box']);tag=f"{case}_n{int(expected['Segments'])}_beta{round(100*beta):03d}"
        elif directory.name.startswith('followup_'):
            beta=float(expected['FactorRelativeToFreshN4Box']);tag=f"{case}_k{int(float(expected['K2_kNm_rad']))}_beta{round(1e6*beta):07d}"
        elif directory.name.startswith('frontier_'):
            beta=float(expected['FactorRelativeToFreshN4Box']);tag=f"{case}_k{int(float(expected['K2_kNm_rad']))}_beta{round(100*beta):03d}"
        else:continue
        file=directory/(tag+'_trials.csv');raw=read(file);t=[]
        for x in raw:
            t.append(dict(lc=int(x['LoadCase_0All']),level=int(x['Level']),left=float(x['Left_deg']),right=float(x['Right_deg']),passed=flag(x['Pass'])))
        roots=[x for x in t if x['lc']==0];assert len(roots)==1 and roots[0]['level']==0 and roots[0]['left']==0 and roots[0]['right']==360
        rootpass=roots[0]['passed'];coverage=[]
        if rootpass:
            assert len(t)==1;coverage=[360.0]*16
        else:
            for lc in range(1,17):
                rows=[x for x in t if x['lc']==lc];assert rows
                full=[x for x in rows if x['level']==1];assert len(full)==1 and full[0]['left']==0 and full[0]['right']==360
                leaves=[x for x in rows if x['passed'] or x['level']==levels]
                tile(leaves,0,360)
                for parent in rows:
                    children=[x for x in rows if x['level']==parent['level']+1 and x['left']>=parent['left']-1e-9 and x['right']<=parent['right']+1e-9]
                    if parent['passed'] or parent['level']==levels:assert not children
                    else:tile(children,parent['left'],parent['right'])
                covered=sum(x['right']-x['left'] for x in leaves if x['passed']);coverage.append(covered)
                details.append(dict(Run=directory.name,Case=tag,RecordedLoadRow=lc,DistinctVectorID=mapping[lc],PassedCoverage_deg=covered,FailedCoverage_deg=360-covered,LeafCount=len(leaves),Pass=True))
        adaptive=all(abs(x-360)<1e-9 for x in coverage)
        unresolved=sum(not x['passed'] and x['level']==levels for x in t)
        assert rootpass==flag(expected['RootBoxPass']) and adaptive==flag(expected['AdaptivePass'])
        assert len(t)==int(expected['Trials']) and unresolved==int(expected['UnresolvedLeaves'])
        assert abs(min(coverage)-float(expected['MinimumCoveredAngle_deg']))<1e-9
        failed_full=[x['lc'] for x in t if x['level']==1 and not x['passed']]
        if 'FailingFullCircleLoadRows' in expected:assert len(failed_full)==int(expected['FailingFullCircleLoadRows'])
        summaries.append(dict(Run=directory.name,Case=tag,RootBoxPass=rootpass,AdaptivePass=adaptive,Trials=len(t),UnresolvedLeaves=unresolved,FailingFullCircleRecordedRows=len(failed_full),FailingFullCircleDistinctVectors=len({mapping[x] for x in failed_full}),MinimumCoveredAngle_deg=min(coverage),Pass=True))
        sources.append(dict(Path=str(file.resolve()),SHA256=hashlib.sha256(file.read_bytes()).hexdigest()))
assert summaries and details,'No complete direction tables were found'
for name,rows in [('directional_coverage_cases.csv',summaries),('directional_coverage_rows.csv',details)]:
    with (out/name).open('w',encoding='utf-8-sig',newline='') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
receipt=dict(Pass=True,UTC=datetime.datetime.now(datetime.timezone.utc).isoformat(),CompletedRuns=runs,QualificationCases=len(summaries),LoadRowCoverageRecords=len(details),Sources=sources,Scope='Independent scalar tree/interval/coverage and reported-status audit only. Does not independently re-solve FE energy, validate physical instability, or infer stability from an unresolved leaf.')
(out/'directional_coverage_receipt.json').write_text(json.dumps(receipt,indent=2),encoding='utf-8');print(json.dumps({k:v for k,v in receipt.items() if k!='Sources'},indent=2))
print([x for x in summaries if 'k2500_beta150' in x['Case'] and x['AdaptivePass']])
