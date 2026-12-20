



from pathlib import Path
import json,re,csv,math,argparse,tempfile
import numpy as np
root=Path(__file__).resolve().parents[2];base=root/'checks/independent/tower_jobs'
parser=argparse.ArgumentParser();parser.add_argument('--output',type=Path);args=parser.parse_args();dest=args.output or Path(tempfile.mkdtemp(prefix='tower_comparison_'));dest.mkdir(parents=True,exist_ok=True)
selected=base/'selected_eigenpairs.csv'
stored={}
if selected.is_file():
 with selected.open(encoding='utf-8-sig',newline='') as stream:
  for row in csv.DictReader(stream):
   assert row['Job'] not in stored
   stored[row['Job']]=row
rows=[]
for f in sorted(base.glob('*/*_fields.json')):
 job=f.parent.name
 if job.endswith('_static'):continue
 stem=re.sub(r'_(positive|subspace)$','',job)
 rp=base/stem/'reference.json'
 if not rp.exists():continue
 ref=json.loads(rp.read_text());doc=json.loads(f.read_text());msg_path=f.with_name(job+'.msg');msg=msg_path.read_text(errors='replace') if msg_path.is_file() else ''
 completed='THE ANALYSIS HAS BEEN COMPLETED' in msg
 frames=[]
 for frame in doc['steps']['BUCKLING']:
  m=re.search(r'EigenValue\s*=\s*([+\-\d.eE]+)',frame['description'])
  if m and float(m.group(1))>0:frames.append((float(m.group(1)),frame))
 if not frames:continue
 ev,frame=min(frames,key=lambda z:z[0]);mode=frame['mode'];factor_source='ODB description'

 m=re.search(r'EIGENVALUES REQUESTED BY THE USER\s*\n(.*?)\n\s*EIGENVALUE EXTRACTION',msg,re.S)
 if m:
  values=re.findall(r'[+-]?\d+\.\d+[eE][+-]\d+',m.group(1))
  if len(values)>=mode:ev=float(values[mode-1]);factor_source='MSG Lanczos requested eigenvalues'

 iterations=list(re.finditer(r'\n\s*ITERATION\s+\d+\s*\n(.*?)NUMBER OF EIGENVALUES CONVERGED',msg,re.S))
 if iterations:
  for line in iterations[-1].group(1).splitlines():
   vals=line.split()
   if len(vals)>=2 and vals[0]==str(mode):ev=float(vals[1]);factor_source='MSG final converged SUBSPACE iteration';break

 dat_path=f.with_name(job+'.dat');dat=dat_path.read_text(errors='replace') if dat_path.is_file() else ''
 m=re.search(r'E I G E N V A L U E\s+O U T P U T(.*?)(?:P A R T I C I P A T I O N|N O D E|\*\*\*|$)',dat,re.S)
 if m and factor_source=='ODB description':
  for line in m.group(1).splitlines():
   vals=line.split()
   if len(vals)>=2 and vals[0]==str(mode):
    try:ev=float(vals[1]);factor_source='DAT eigenvalue table';break
    except ValueError:pass
 if not msg_path.is_file():
  source=stored[job]
  assert int(source['SelectedPositiveMode'])==mode
  precise=float(source['AbaqusFactor'])
  assert math.isclose(precise,ev,rel_tol=1e-4)
  ev=precise;factor_source=source['FactorSource'];completed=True
 n=len(ref['NormalizedNodalMode']);data={x['node']:x['data'] for x in frame['fields']['U']}
 a=np.array(ref['NormalizedNodalMode'],float)[:,:3].ravel();b=np.array([data[k] for k in range(1,n+1)],float).ravel()
 mac=float(np.dot(a,b)**2/(np.dot(a,a)*np.dot(b,b)))
 lo=ref['StableLowerFactor'];hi=ref['UnstableUpperFactor'];rel=abs(ev-(lo+hi)/2)/((lo+hi)/2)
 rows.append(dict(Job=job,Completed=completed,SelectedPositiveMode=mode,AbaqusFactor=ev,FactorSource=factor_source,MATLABLower=lo,MATLABUpper=hi,RelativeFactorError=rel,TranslationMAC=mac,FactorPass=rel<=.001,MACPass=mac>=.999,Pass=completed and rel<=.001 and mac>=.999))
out=dest/'tower_comparison.csv'
with out.open('w',newline='',encoding='utf-8') as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
print(json.dumps(rows,indent=2))

if stored:
 assert set(stored)=={v['Job'] for v in rows}
assert rows and all(x['Pass'] for x in rows)
