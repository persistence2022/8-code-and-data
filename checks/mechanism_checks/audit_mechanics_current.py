
from pathlib import Path
import argparse,csv,hashlib,json
from datetime import datetime,timezone
ROOT=Path(__file__).resolve().parents[2]
p=argparse.ArgumentParser();p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path,required=True);p.add_argument('--archive',action='store_true');p.add_argument('--execution-root',type=Path,default=ROOT);a=p.parse_args()
source=a.input.resolve();out=a.output.resolve();out.mkdir(parents=True,exist_ok=True)
assert source!=out,'Choose a separate audit output directory'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(name):
 with (source/name).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def pairs(x):
 if x and isinstance(x[0],list):return x
 n=len(x)//2;assert len(x)%2==0;return list(zip(x[:n],x[n:]))
formal=0;post=0;context=None
if a.archive:
 with (ROOT/'package_files.csv').open(encoding='utf-8-sig',newline='') as f:ledger={r['RelativePath']:r['SHA256'] for r in csv.DictReader(f)}
 for f in source.rglob('*'):
  if f.is_file():assert sha(f)==ledger[f.relative_to(ROOT).as_posix()],str(f)
else:
 before=json.loads((source/'context_before.json').read_text());after=json.loads((source/'context_after.json').read_text());assert before==after;context=before['SHA256']
 for rel,h in pairs(before['Manifest']):assert sha(a.execution_root/Path(rel.replace('\\','/')))==h,rel
 for f in source.glob('*.mat.receipt.json'):
  rec=json.loads(f.read_text());native=Path(str(f)[:-len('.receipt.json')]);assert sha(native)==rec['MATSHA256'];assert rec['ContextSHA256']==context;formal+=1
 before_post=json.loads((source/'posthoc/context_before.json').read_text());after_post=json.loads((source/'posthoc/context_after.json').read_text());assert before_post==after_post
 for rel,h in pairs(before_post['AdditionalManifest']):assert sha(a.execution_root/'checks/mechanism_checks'/rel)==h,rel
 for f in (source/'posthoc').glob('*.mat.receipt.json'):
  rec=json.loads(f.read_text());native=Path(str(f)[:-len('.receipt.json')]);assert sha(native)==rec['MATSHA256'];assert rec['SourceContextSHA256']==context;post+=1
sens=read('local_sensitivity_counterfactual.csv');assert len(sens)==4
for r in sens:
 x={k:float(v) for k,v in r.items() if k!='CaseID'}
 assert x['OwnExactSecantUpper']<0<x['FixedExactSecantLower']
 assert x['OwnExactSecantLower']<=x['HFPredictedOwnSensitivity']<=x['OwnExactSecantUpper']
 assert x['FixedExactSecantLower']<=x['HFDirectSpringTerm']<=x['FixedExactSecantUpper']
 assert x['HFForceRedistributionTerm']<0<x['HFDirectSpringTerm'] and x['RelativeSpectralGap12']>.01
mesh=read('spectral_mesh_diagnostics.csv');assert len(mesh)==13 and all(abs(float(r['N8RitzRelativeDifference']))<.001 for r in mesh)
clusters=read('near_multiple_mode_diagnostics.csv');assert len(clusters)==2 and all(float(r['ExactFirstVectorProjectionIntoRitzCluster'])>.999 for r in clusters)
manifest={str(f):sha(f) for f in sorted(source.rglob('*')) if f.is_file()};(out/'evidence_manifest.json').write_text(json.dumps(manifest,indent=2),encoding='utf-8')
receipt=dict(Pass=True,UTC=datetime.now(timezone.utc).isoformat(),SourceContextSHA256=context,ArchivedInput=a.archive,CurrentPackageBytesChecked=a.archive,HistoricalCacheRevalidated=False,GuardedFreshFormalFiles=formal,GuardedFreshDiagnosticFiles=post,LocalSensitivityChecks=4,RefinedSpectrumChecks=13,SingleVectorClusterProjectionChecks=2,ManifestFiles=len(manifest),ManifestSHA256=sha(out/'evidence_manifest.json'))
(out/'receipt.json').write_text(json.dumps(receipt,indent=2),encoding='utf-8');print(json.dumps(receipt,indent=2))
