
from pathlib import Path
from datetime import datetime,timezone
import csv,json,math,hashlib

HERE=Path(__file__).resolve().parent
BASE=HERE.parent/'results/bounds'
LEFT=BASE/'python';RIGHT=BASE/'matlab';OUT=BASE/'cross_language_audit';OUT.mkdir(parents=True,exist_ok=True)
FILES={
 'catalogue_rebuilt.csv':['CatalogueRow'],
 'group_inputs.csv':['CaseID','GroupID'],
 'archived_witnesses.csv':['CaseID'],
 'baseline_reconstruction.csv':['CaseID'],
 'case_grid.csv':['CaseID','u_g'],
 'paired_grid.csv':['FamilyID','u_g'],
 'certificate_boundaries.csv':['FamilyID','Criterion'],
 'certificate_counts.csv':['u_g','Domain'],
 'witness_headroom.csv':['FamilyID','u_g']}
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def read(p):
 with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def canonical(s):
 try:return format(float(s),'.11g')
 except ValueError:return s
def missing(s):return s in ['', 'NaN','nan']
records=[];manifest=[]
for file,keys in FILES.items():
 a=read(LEFT/file);b=read(RIGHT/file)
 key=lambda r:tuple(canonical(r[k]) for k in keys)
 aa={key(r):r for r in a};bb={key(r):r for r in b}
 assert len(aa)==len(a)==len(bb)==len(b) and set(aa)==set(bb),file
 fields=[x for x in a[0] if x in b[0] and x not in keys]
 manifest.append(dict(File=file,PythonSHA256=sha(LEFT/file),MATLABSHA256=sha(RIGHT/file),Rows=len(a),FieldsCompared=fields))
 for k,r in aa.items():
  for field in fields:
   x=r[field];y=bb[k][field];diff=None;allowed=None
   if missing(x) or missing(y):ok=missing(x) and missing(y)
   else:
    try:
     x=float(x);y=float(y);diff=abs(x-y)
     if field in ['LastCertified_u_g','FirstUncertified_u_g','BracketWidth']:allowed=1e-10
     elif field in ['Nseg','Topology','Families','OriginalLowPanelDomain','CertifiesStrictX3Direction','CertifiesX3OnePercent','CertifiesStrictLambdaDirection','StrictX3Certificates','OnePercentX3Certificates','StrictLambdaCertificates','Members']:allowed=0
     else:allowed=1e-8+1e-11*max(abs(x),abs(y))
     ok=math.isfinite(x) and math.isfinite(y) and diff<=allowed
    except ValueError:ok=x==y
   records.append(dict(File=file,Key='|'.join(k),Field=field,AbsoluteDifference=diff,AllowedDifference=allowed,Pass=ok))
with (OUT/'comparisons.csv').open('w',encoding='utf-8-sig',newline='') as f:
 w=csv.DictWriter(f,fieldnames=list(records[0]));w.writeheader();w.writerows(records)
passed=all(r['Pass'] for r in records)
receipt=dict(Pass=passed,CreatedUTC=datetime.now(timezone.utc).isoformat(),SourceSHA256=sha(__file__),ComparedFiles=len(FILES),ComparedFields=len(records),FailedFields=sum(not r['Pass'] for r in records),MaximumAbsoluteMassDifference_kg=max(r['AbsoluteDifference'] or 0 for r in records if r['Field'].endswith('_kg')),MaximumBoundaryDifference=max(r['AbsoluteDifference'] or 0 for r in records if r['Field'] in ['LastCertified_u_g','FirstUncertified_u_g']),PythonExecutionSHA256=sha(LEFT/'execution_receipt.json'),MATLABExecutionSHA256=sha(RIGHT/'execution_receipt.json'),InputManifest=manifest,ComparisonsSHA256=sha(OUT/'comparisons.csv'),NewScientificCalculations=0)
(OUT/'receipt.json').write_text(json.dumps(receipt,indent=2),encoding='utf-8')
print(json.dumps({k:v for k,v in receipt.items() if k!='InputManifest'},indent=2))
assert passed,'Cross-language disagreement; inspect comparisons.csv'
