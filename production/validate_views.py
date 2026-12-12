"""Offline integrity check of the distributed snapshot, independent of restored tables."""
from pathlib import Path
import hashlib,csv
with open('data/source_views.tsv') as f:
    rows=list(csv.DictReader(f,delimiter='\t'))
for entry in rows:
    p=Path(entry['path'])
    if not p.is_file() or hashlib.sha256(p.read_bytes()).hexdigest()!=entry['sha256']:
        raise SystemExit('Missing or modified view: '+str(p))
print('Verified',len(rows),'distributed source views')
