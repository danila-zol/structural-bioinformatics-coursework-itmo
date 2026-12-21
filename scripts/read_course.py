from pathlib import Path
from pypdf import PdfReader
from pptx import Presentation
import json
out=Path('course_materials/text');out.mkdir(exist_ok=True)
rows=[]
for p in Path('course_materials/Seminars').rglob('*'):
 if p.suffix not in ['.pdf','.pptx']:continue
 try:
  if p.suffix=='.pdf':text='\n'.join(page.extract_text() or '' for page in PdfReader(p).pages)
  else:text='\n'.join(s.text for sl in Presentation(p).slides for s in sl.shapes if s.has_text_frame)
  target=out/(p.parent.name+'_'+p.stem+'.txt');target.write_text(text)
  rows.append({'path':str(p),'text_path':str(target),'first_300_characters':text[:300]})
 except Exception as e:rows.append({'path':str(p),'error':str(e)})
(out / 'seminar_inventory.json').write_text(json.dumps(rows,indent=2))
print(len(rows),'presentations examined')
