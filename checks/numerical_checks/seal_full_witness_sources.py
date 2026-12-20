from pathlib import Path
import argparse,hashlib,json
from datetime import datetime,timezone
root=Path(__file__).resolve().parents[2]
p=argparse.ArgumentParser();p.add_argument('--source-run',type=Path);p.add_argument('--output',type=Path,required=True);p.add_argument('--verify',action='store_true');a=p.parse_args();out=a.output.resolve();out.mkdir(parents=True,exist_ok=True);manifest=out/'input_source_manifest.json'
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
if a.verify:
 m=json.loads(manifest.read_text());bad=[r['Path'] for r in m['Files'] if sha(root/Path(r['Path']))!=r['SHA256']];receipt=dict(Pass=not bad,Changed=bad,Files=len(m['Files']),Context=m['Context'],UTC=datetime.now(timezone.utc).isoformat());(out/'input_source_endhash.json').write_text(json.dumps(receipt,indent=2));print(receipt);assert not bad
else:
 assert not manifest.exists(),'Choose a new output directory'
 selected=json.loads((root/'inputs/archive_selection.json').read_text());source=a.source_run.resolve() if a.source_run else root/selected['MassDirectory']
 files=set()
 for folder in ['vendor/Code_and_Data','code/mass','code/mechanics','inputs','protocol']:
  files.update(p for p in (root/folder).rglob('*') if p.is_file())
 files.update(p for p in source.rglob('*') if p.is_file())
 files.update(p for p in (root/'checks/numerical_checks').glob('*') if p.is_file() and p.suffix in ['.m','.py','.json'])
 files.add(root/'run_reproduction.m')
 rows=[dict(Path=str(p.relative_to(root)) if p.is_relative_to(root) else str(p),SHA256=sha(p),Bytes=p.stat().st_size) for p in sorted(files)];context=hashlib.sha256(json.dumps(rows,sort_keys=True).encode()).hexdigest();data=dict(Context=context,SourceRun=str(source),Files=rows,UTC=datetime.now(timezone.utc).isoformat());manifest.write_text(json.dumps(data,indent=2),encoding='utf-8');print(dict(Context=context,Files=len(rows)))
