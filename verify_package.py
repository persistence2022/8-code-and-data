
from pathlib import Path
import csv
import hashlib
import json
import sys

root = Path(__file__).resolve().parent
with (root / 'package_files.csv').open(encoding='utf-8-sig', newline='') as stream:
    rows = list(csv.DictReader(stream))
failures = []
for row in rows:
    path = (root / row['RelativePath']).resolve()
    if not path.is_relative_to(root.resolve()):
        failures.append({'Path': row['RelativePath'], 'Reason': 'outside package'})
        continue
    if not path.is_file():
        failures.append({'Path': row['RelativePath'], 'Reason': 'missing'})
        continue
    actual = hashlib.sha256(path.read_bytes()).hexdigest()
    if actual != row['SHA256'] or path.stat().st_size != int(row['Bytes']):
        failures.append({'Path': row['RelativePath'], 'Reason': 'bytes differ'})
expected = {r['RelativePath'].replace('\\', '/') for r in rows}
actual = {p.relative_to(root).as_posix() for p in root.rglob('*') if p.is_file() and p != root / 'package_files.csv' and '.git' not in p.relative_to(root).parts and '__pycache__' not in p.relative_to(root).parts}
for relative in sorted(actual - expected):
    failures.append({'Path': relative, 'Reason': 'not in ledger'})
result = {'Pass': not failures, 'ExpectedFilesChecked': len(rows), 'Failures': failures}
print(json.dumps(result, indent=2))
sys.exit(0 if result['Pass'] else 1)
