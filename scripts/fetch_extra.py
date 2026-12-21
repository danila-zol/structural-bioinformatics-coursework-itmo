from pathlib import Path
import requests,json,datetime,time
s=requests.Session();s.verify=str(Path('.cache/project-ca-bundle.pem').resolve())
urls={p+'.cif':'https://files.rcsb.org/download/'+p+'.cif' for p in ['3BIK','3FN3','4Z18']}
urls.update({'olinger2021.xml':'https://www.ebi.ac.uk/europepmc/webservices/rest/PMC8434971/fullTextXML','li2016.xml':'https://www.ebi.ac.uk/europepmc/webservices/rest/PMC5013604/fullTextXML','lin2008.xml':'https://www.ebi.ac.uk/europepmc/webservices/rest/PMC2268576/fullTextXML'})
rows=[]
for name,url in urls.items():
 p=Path('data/raw')/name
 for attempt in range(3):
  try:
   r=s.get(url,timeout=70);r.raise_for_status();p.write_bytes(r.content);rows.append({'file':str(p),'url':url,'retrieved_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'headers':dict(r.headers)});print(name,len(r.content),flush=True);break
  except Exception as e:print(name,str(e)[:200],flush=True)
Path('data/raw/extra_provenance.json').write_text(json.dumps(rows,indent=2))
