#!/usr/bin/env python3
"""Verify every source and evidence path listed in FILE_HASHES.sha256, without third-party modules."""
from pathlib import Path
from hashlib import sha256
import sys
ROOT=Path(__file__).resolve().parent.parent
manifest=ROOT/'FILE_HASHES.sha256'
if not manifest.exists():
    print('ERROR: missing FILE_HASHES.sha256');raise SystemExit(2)
bad=[];count=0
for row in manifest.read_text().splitlines():
    if not row or row.startswith('#'):continue
    hashval,relpath=row.split('  ',1)
    p=ROOT/relpath
    count+=1
    if not p.is_file() or sha256(p.read_bytes()).hexdigest()!=hashval:bad.append(relpath)
print('FILE_HASHES: %d checked; %d mismatches'%(count,len(bad)))
for x in bad:print('FAIL',x)
raise SystemExit(1 if bad else 0)
