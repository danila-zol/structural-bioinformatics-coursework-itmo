"""Make local submission and reproducibility archives without publishing them."""
from pathlib import Path
import zipfile,json,hashlib
ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'submission'
files=[]
for folder in ['scripts','data','results','figures','manuscript']:
 for p in (ROOT/folder).rglob('*'):
  if p.is_file() and '__pycache__' not in p.parts:files.append(p)
for name in ['README.md','environment.yml','conda-linux-64.lock.txt']:
 files.append(ROOT/name)
for p in OUT.iterdir():
 if p.is_file() and p.suffix in ['.pdf','.md']:files.append(p)
archive=OUT/'ISBR_Zolotarev_Reproducibility.zip'
with zipfile.ZipFile(archive,'w',zipfile.ZIP_DEFLATED,compresslevel=7) as z:
 for p in sorted(set(files)):z.write(p,p.relative_to(ROOT))
submission=OUT/'ISBR_Zolotarev_Submission.zip'
with zipfile.ZipFile(submission,'w',zipfile.ZIP_DEFLATED,compresslevel=7) as z:
 for name in ['ISBR_Zolotarev_ResearchArticle.pdf','ISBR_Zolotarev_SupportingInformation.pdf','cover-letter.md','submission-checklist.md']:z.write(OUT/name,name)
meta=[]
for p in [archive,submission]:
 with zipfile.ZipFile(p) as z:assert z.testzip() is None;count=len(z.namelist())
 meta.append({'file':str(p.relative_to(ROOT)),'bytes':p.stat().st_size,'sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'files':count})
(OUT/'archive_manifest.json').write_text(json.dumps(meta,indent=2));print(json.dumps(meta,indent=2))
