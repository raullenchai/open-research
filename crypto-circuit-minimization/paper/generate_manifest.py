#!/usr/bin/env python3
"""Bind the prepared release bytes, without running search or verification."""
import hashlib
import json
from pathlib import Path
P=Path(__file__).resolve().parent.parent
excluded={'.aux','.bbl','.blg','.log','.out','.pyc','.synctex'}
rows=[]
for f in sorted(P.rglob('*')):
    if not f.is_file() or f==P/'manifest.json' or f.suffix in excluded or '__pycache__' in f.parts:continue
    raw=f.read_bytes()
    rows.append(dict(path=f.relative_to(P).as_posix(),bytes=len(raw),sha256=hashlib.sha256(raw).hexdigest()))
(P/'manifest.json').write_text(json.dumps(dict(schema=1,hash_scope='Stored file bytes; decompressed circuit hashes are in master_verification.json',files=rows),indent=2)+'\n')
print(f'Manifest: {len(rows)} release files')
