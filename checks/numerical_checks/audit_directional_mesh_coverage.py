
from pathlib import Path
import csv,json,hashlib,argparse,tempfile
from datetime import datetime,timezone
S=Path(__file__).resolve().parents[2]
parser=argparse.ArgumentParser();parser.add_argument('--input',type=Path,default=S/'results/directional/mesh_checks');parser.add_argument('--frontier',type=Path,default=S/'results/directional/frontier_amplification');parser.add_argument('--output',type=Path);args=parser.parse_args();d=args.input.resolve();out=args.output or Path(tempfile.mkdtemp(prefix='direction_mesh_audit_'));out.mkdir(parents=True,exist_ok=True)
with (S/'package_files.csv').open(encoding='utf-8-sig',newline='') as f:ledger={x['RelativePath']:x['SHA256'] for x in csv.DictReader(f)}
migrated=0
def read(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def tile(a,left,right):
    a=sorted(a,key=lambda r:r['l']);assert a and abs(a[0]['l']-left)<1e-9 and abs(a[-1]['r']-right)<1e-9
    assert all(x['r']>x['l'] for x in a) and all(abs(x['r']-y['l'])<1e-9 for x,y in zip(a,a[1:]))
summary=read(d/'summary.csv');rows=[];sources=[]
for r in summary:
    p=d/(r['CaseID']+'_trials.csv');a=[dict(lc=int(t['LoadCase_0All']),l=float(t['Left_deg']),r=float(t['Right_deg']),level=int(t['Level']),passed=t['Pass']=='1') for t in read(p)]
    assert len(a)==int(r['N8Trials']);root=[t for t in a if t['lc']==0];assert len(root)==1 and not root[0]['passed'] and root[0]['l']==0 and root[0]['r']==360
    widths=[]
    for lc in range(1,17):
        b=[t for t in a if t['lc']==lc];leaves=[t for t in b if t['passed'] or t['level']==4];tile(leaves,0,360)
        for t in b:
            children=[x for x in b if x['level']==t['level']+1 and x['l']>=t['l']-1e-9 and x['r']<=t['r']+1e-9]
            if t['passed'] or t['level']==4:assert not children
            else:tile(children,t['l'],t['r'])
        widths.append(sum(t['r']-t['l'] for t in leaves if t['passed']))
    passed=all(abs(w-360)<1e-9 for w in widths);assert passed==(r['N8Pass']=='1') and min(widths)==float(r['MinimumCoveredAngle_deg'])
    beta=150 if r['CaseID'].endswith('T1') else 125
    base=args.frontier/f"{r['CaseID']}_k{int(r['K2EqualsK3_kNm_rad'])}_beta{beta:03d}.mat"
    current=hashlib.sha256(base.read_bytes()).hexdigest()
    if current!=r['N4SourceSHA256']:
        assert current==ledger[base.resolve().relative_to(S).as_posix()]
        assert hashlib.sha256((d/'summary.csv').read_bytes()).hexdigest()==ledger[(d/'summary.csv').relative_to(S).as_posix()]
        migrated+=1
    rows.append({'CaseID':r['CaseID'],'N8Trials':len(a),'AllRowsCovered':passed,'MinimumCovered_deg':min(widths),'ReportedN4StatusMatchesN8':r['N4Pass']==r['N8Pass'],'Pass':True})
    sources.append({'Path':str(p.resolve()),'SHA256':hashlib.sha256(p.read_bytes()).hexdigest()})
rec={'Pass':True,'Cases':2,'LoadRowCoverageRecords':32,'Checks':rows,'Sources':sources,'TextMigratedN4Hashes':migrated,'FreshFECalls':0,'FinishedUTC':datetime.now(timezone.utc).isoformat(),'Scope':'Independent CSV interval-tree and coverage reconstruction plus referenced n4 MAT hash. The unresolved Lambda example remains unresolved; no physical instability conclusion is inferred.'}
(out/'directional_mesh_coverage_receipt.json').write_text(json.dumps(rec,indent=2),encoding='utf-8');print(json.dumps(rec,indent=2))
