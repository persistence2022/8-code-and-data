
from pathlib import Path
from datetime import datetime,timezone
import csv,json,math,hashlib
HERE=Path(__file__).resolve().parent;BASE=HERE.parent/'results/bounds';A=BASE/'events_python';B=BASE/'events_matlab';O=BASE/'events_cross_language';O.mkdir(parents=True,exist_ok=True)
FILES={'case_events.csv':['CaseID','EventID'],'group_transitions.csv':['CaseID','EventID','GroupID'],'initial_states.csv':['CaseID'],'certificate_event_boundaries.csv':['FamilyID','Criterion'],'grid_reconstruction.csv':['CaseID','u_g'],'C002_first_loss.csv':['FamilyID','Criterion'],'C002_first_loss_groups.csv':['CaseID','EventID','GroupID'],'C002_staircase.csv':['u_g','Side']}
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def read(p):
 with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def canonical(s):
 try:return format(float(s),'.11g')
 except ValueError:return s
def missing(s):return s in ['', 'NaN','nan']
rows=[];manifest=[]
for name,keys in FILES.items():
 aa=read(A/name);bb=read(B/name);key=lambda r:tuple(canonical(r[k]) for k in keys);da={key(r):r for r in aa};db={key(r):r for r in bb}
 assert len(aa)==len(da)==len(bb)==len(db) and set(da)==set(db),name
 fields=[k for k in aa[0] if k in bb[0] and k not in keys and k not in ['EventLowerDecimal','EventUpperDecimal']]
 manifest.append(dict(File=name,Rows=len(aa),Fields=fields,PythonSHA256=sha(A/name),MATLABSHA256=sha(B/name)))
 for k,r in da.items():
  for field in fields:
   x=r[field];y=db[k][field];diff=None;allowed=None
   if field=='Pass':ok=(x.lower() in ['1','true'])==(y.lower() in ['1','true'])
   elif missing(x) or missing(y):ok=missing(x) and missing(y)
   else:
    try:
     x=float(x);y=float(y);diff=abs(x-y)
     if field in ['EventParameter','u_g']:allowed=1e-12
     elif field in ['EventIndex','NearEqualCluster','ChangedGroups','Groups','GroupID','Panel','MemberClass','OldCatalogueRow','NewCatalogueRow','OldD_mm','OldT_mm','NewD_mm','NewT_mm','Nseg','OriginalLowPanelDomain']:allowed=0
     else:allowed=1e-8+1e-11*max(abs(x),abs(y))
     ok=math.isfinite(x) and math.isfinite(y) and diff<=allowed
    except ValueError:ok=x==y
   rows.append(dict(File=name,Key='|'.join(k),Field=field,AbsoluteDifference=diff,AllowedDifference=allowed,Pass=ok))
with (O/'comparisons.csv').open('w',encoding='utf-8-sig',newline='') as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
ev=read(A/'case_events.csv');near=0;prior={}
for r in ev:
 c=r['CaseID'];u=float(r['EventParameter'])
 if c in prior and u-prior[c]<=1e-12:near+=1
 prior[c]=u
receipt=dict(Pass=all(r['Pass'] for r in rows),CreatedUTC=datetime.now(timezone.utc).isoformat(),SourceSHA256=sha(__file__),ComparedFiles=len(FILES),ComparedFields=len(rows),FailedFields=sum(not r['Pass'] for r in rows),EffectiveEvents=len(ev),NearCoincidentAdjacentEventsWithin1e_12=near,MaximumEventCoordinateDifference=max(r['AbsoluteDifference'] or 0 for r in rows if r['Field']=='EventParameter'),MaximumMassDifference_kg=max(r['AbsoluteDifference'] or 0 for r in rows if r['Field'].endswith('_kg')),PythonExecutionSHA256=sha(A/'execution_receipt.json'),MATLABExecutionSHA256=sha(B/'execution_receipt.json'),InputManifest=manifest,ComparisonSHA256=sha(O/'comparisons.csv'),Scope='Coordinate agreement is checked within the specified tolerance. Python computes rational event enclosures and MATLAB computes double-precision coordinates.')
(O/'receipt.json').write_text(json.dumps(receipt,indent=2),encoding='utf-8');print(json.dumps({k:v for k,v in receipt.items() if k!='InputManifest'},indent=2));assert receipt['Pass']
