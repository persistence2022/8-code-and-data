



from pathlib import Path
import json,datetime,hashlib
ROOT=Path(__file__).resolve().parents[2]
base=ROOT/'checks/independent/tower_jobs'
protocol={
 'time_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),
 'reason':'Original Lambda no-window Lanczos fails; signed prestress produces positive and negative buckling eigenvalues. Retain source decks. Select smallest positive factor, not mode 1 or ODB frameValue.',
 'source':'https://docs.software.vt.edu/abaqusv2025/English/SIMACAEKEYRefMap/simakey-r-buckle.htm',
 'change':'Lanczos requests 10 modes with minimum eigenvalue 0. Static perturbation variant checks constraints. Geometry, sections, springs, loads and mesh unchanged.',
 'acceptance':'Original protocol factor and MAC criteria unchanged. Solver completion must be read from logs, not shell exit code.',
 'follow_up':'If positive-window fails, use documented SUBSPACE with 10 modes, 30 iteration vectors and 100 iterations; this changes numerical extraction only.'}
(base/'solver_diagnostics_protocol.json').write_text(json.dumps(protocol,indent=2),encoding='utf-8')
rows=[]
for p in sorted(base.glob('s2_*_n8/*.inp')):
 text=p.read_text(); key='*BUCKLE, EIGENSOLVER=LANCZOS\n5,\n'; assert text.count(key)==1
 for suffix,repl in [('positive','*BUCKLE, EIGENSOLVER=LANCZOS\n10, 0.,\n'),('static','*STATIC\n')]:
  if suffix=='static' and 'T4_' not in p.name: continue
  folder=base/(p.stem+'_'+suffix);folder.mkdir(exist_ok=True)
  out=folder/(folder.name+'.inp');out.write_text(text.replace(key,repl))
  rows.append({'source':str(p.relative_to(ROOT)),'source_sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'variant':str(out.relative_to(ROOT)),'variant_sha256':hashlib.sha256(out.read_bytes()).hexdigest()})
(base/'solver_diagnostic_variants.json').write_text(json.dumps(rows,indent=2),encoding='utf-8')
print(json.dumps(rows,indent=2))
