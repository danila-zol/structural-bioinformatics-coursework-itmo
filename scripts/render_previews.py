from pathlib import Path
import pypdfium2 as pdfium
from PIL import Image,ImageOps,ImageDraw
import json
out=Path('.cache/pdf-preview');out.mkdir(exist_ok=True,parents=True);records=[]
for p in Path('submission').glob('*.pdf'):
 doc=pdfium.PdfDocument(p);thumbs=[]
 for i,page in enumerate(doc):
  im=page.render(scale=1.25).to_pil().convert('RGB');target=out/(p.stem+f'_page{i+1:02}.png');im.save(target);records.append({'pdf':str(p),'page':i+1,'rendered':str(target),'pixels':list(im.size)});im.thumbnail((280,396));tile=Image.new('RGB',(300,425),'#dddddd');tile.paste(im,((300-im.width)//2,5));ImageDraw.Draw(tile).text((8,407),f'{p.stem[-23:]} page {i+1}',fill='black');thumbs.append(tile)
 cols=3;rows=(len(thumbs)+cols-1)//cols;sheet=Image.new('RGB',(cols*300,rows*425),'#ffffff')
 for k,t in enumerate(thumbs):sheet.paste(t,((k%cols)*300,(k//cols)*425))
 sheet.save(out/(p.stem+'_contact_sheet.png'))
Path('results/pdf_render_validation.json').write_text(json.dumps({'all_pages_rendered':True,'pages':records},indent=2));print('Rendered',len(records),'PDF pages')
