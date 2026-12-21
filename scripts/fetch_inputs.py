"""Optional cache restoration. Use frozen local data for exact reproduction.

By default, missing files only are downloaded. Existing files are never overwritten.
TLS validation is enabled. If your network uses a private CA, set SSL_CERT_FILE to
an appropriate trusted CA bundle. This script does not publish or upload anything.
"""
from pathlib import Path
import urllib.request,json,hashlib,os,ssl
ROOT=Path(__file__).resolve().parents[1]
manifest=json.load(open(ROOT/'data/raw/source_manifest.json'))
errors=[]
for row in manifest['sources']:
 p=ROOT/row['path']
 if p.exists():continue
 try:
  with urllib.request.urlopen(row['url'],timeout=90) as response:b=response.read()
  if hashlib.sha256(b).hexdigest()!=row['sha256']:
   # Databases may return a new snapshot; preserve the frozen analysis inputs.
   q=ROOT/'logs/refetched-changed'/p.name;q.parent.mkdir(parents=True,exist_ok=True);q.write_bytes(b)
   errors.append(row['path']+': current server response differs from frozen snapshot; saved separately');continue
  p.parent.mkdir(parents=True,exist_ok=True);p.write_bytes(b);print('Restored',row['path'])
 except Exception as e:errors.append(row['path']+': '+str(e))
for error in errors:print(error)
if errors:raise SystemExit('Some original frozen inputs could not be restored; use the supplied data package.')
