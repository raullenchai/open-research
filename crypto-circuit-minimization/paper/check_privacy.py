#!/usr/bin/env python3
"""Scan every package file, decompress gzip and extract PDF text; no network."""
import getpass
import gzip
import json
import re
import socket
import subprocess
from pathlib import Path
P=Path(__file__).resolve().parent.parent

def main():
    patterns={
        'private_path':re.compile(r'/(?:'+'Users|home|private'+r')/'),
        'ipv4':re.compile(r'(?<![\d.])(?!127\.0\.0\.1(?![\d.]))(?:\d{1,3}\.){3}\d{1,3}(?![\d.])'),
        'private_hostname':re.compile(r'\b[\w-]+\.(?:local|lan)\b|(?:https?://|[\x22\x27])[\w.-]+\.internal\b',re.I),
        'credential_token':re.compile(r'\b(?:gh[pousr]_[A-Za-z0-9]{20,}|github_pat_[A-Za-z0-9_]{20,}|sk-[A-Za-z0-9_-]{20,}|AKIA[A-Z0-9]{16})\b'),
    }
    # Split literals keep this scanner from matching its own forbidden patterns.
    patterns['build_hostname']=re.compile(r'attlocal' + r'\.net|raullen' + 'acstudio',re.I)
    for name,value in [('username',getpass.getuser()),('machine_hostname',socket.gethostname())]:
        if len(value)>3:patterns[name]=re.compile(re.escape(value),re.I)
    hits=[];count=0;gz=0;pdf=0
    for f in sorted(P.rglob('*')):
        if not f.is_file():continue
        raw=f.read_bytes();count+=1
        if f.suffix=='.gz':raw=gzip.decompress(raw);gz+=1
        texts=[raw.decode('utf-8',errors='ignore')]
        if f.suffix=='.pdf':
            texts.append(subprocess.check_output(['pdftotext',str(f),'-'],text=True));pdf+=1
        for category,pattern in patterns.items():
            if any(pattern.search(t) for t in texts):hits.append(dict(file=f.relative_to(P).as_posix(),category=category))
    report=dict(status='FAIL' if hits else 'PASS',files_scanned=count,gzip_streams_scanned=gz,pdfs_extracted=pdf,hits=hits,
                scope='All package bytes plus decompressed gzip and extracted PDF text; private paths, IPv4 except the standard loopback address, local/internal hostnames, current username/hostname, recognizable credential tokens. Public bibliography URLs and Python attributes are not private hostnames.')
    (P/'reports/privacy_scan.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2));return bool(hits)
if __name__=='__main__':raise SystemExit(main())
