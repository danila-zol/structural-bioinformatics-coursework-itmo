"""Retrieve verifiable metadata and reading copies; never create missing citations."""
import urllib.request,urllib.parse,json,time,datetime,xml.etree.ElementTree as E
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor,as_completed
OUT=Path('data/raw/literature');OUT.mkdir(exist_ok=True)
DOIS={
 'freeman2000':'10.1084/jem.192.7.1027','keir2006':'10.1084/jem.20051776',
 'zak2015':'10.1016/j.str.2015.09.010','johnson2024':'10.1084/jem.20231704',
 'gong2019':'10.1084/jem.20180870','li2016':'10.1038/ncomms12632',
 'shu2024':'10.1038/s41467-024-51242-8','magiera2021':'10.1016/j.isci.2020.101960',
 'lin2008':'10.1073/pnas.0712278105','chen2010':'10.1007/s13238-010-0022-1',
 'lee2017':'10.1038/s41598-017-06002-8','zhang2017':'10.18632/oncotarget.21652',
 'olinger2021':'10.1002/humu.24251','allegra2003':'10.1111/j.1523-1747.2003.12625.x',
 'jumper2021':'10.1038/s41586-021-03819-2','varadi2024':'10.1093/nar/gkad1011',
 'uniprot2025':'10.1093/nar/gkae1010','wwpdb2019':'10.1093/nar/gky949',
 'cock2009':'10.1093/bioinformatics/btp163','virtanen2020':'10.1038/s41592-019-0686-2',
 'hunter2007':'10.1109/MCSE.2007.55','richards2015':'10.1038/gim.2015.30',
 'abou2018':'10.1002/humu.23626','jaganathan2019':'10.1016/j.cell.2018.12.015',
 'ogishi2021':'10.1038/s41591-021-01388-5'}

def fetch(url):
 for attempt in range(3):
  try:
   with urllib.request.urlopen(url,timeout=50) as r:return r.read(),dict(r.headers)
  except Exception as e:
   if attempt==2:raise
 return None,None

def job(item):
 key,doi=item;p=OUT/(key+'.crossref.json')
 if not p.exists():
  b,h=fetch('https://api.crossref.org/works/'+urllib.parse.quote(doi,safe='/'));p.write_bytes(b)
 d=json.load(open(p))['message'];title=d.get('title',[''])[0]
 print(key,title,flush=True)
 return key,{'doi':doi,'title':title,'metadata_file':str(p),'retrieved_utc':datetime.datetime.now(datetime.timezone.utc).isoformat()}
records={}
with ThreadPoolExecutor(max_workers=4) as ex:
 for fut in as_completed([ex.submit(job,x) for x in DOIS.items()]):
  try:k,r=fut.result();records[k]=r
  except Exception as e:print('ERROR',e,flush=True)
Path('data/processed/reference_metadata_index.json').write_text(json.dumps(records,indent=2))
# PubMed batch for abstracts and indexed metadata, selected through DOI lookup.
# Europe PMC is optional; preserve request failures rather than silently inventing evidence.
for key in ['olinger2021','allegra2003','chen2010','lee2017','zhang2017','magiera2021']:
 doi=DOIS[key];p=OUT/(key+'.europepmc.json')
 try:
  u='https://www.ebi.ac.uk/europepmc/webservices/rest/search?query='+urllib.parse.quote('DOI:"'+doi+'"')+'&format=json&resultType=core'
  if not p.exists():b,h=fetch(u);p.write_bytes(b)
  d=json.load(open(p))
  for r in d.get('resultList',{}).get('result',[])[:1]:
   pmc=r.get('pmcid');print('Abstract',key,r.get('title'),pmc,flush=True)
   if pmc:
    target=OUT/(key+'.xml')
    if not target.exists():b,h=fetch('https://www.ebi.ac.uk/europepmc/webservices/rest/'+pmc+'/fullTextXML');target.write_bytes(b)
 except Exception as e:print('READING ERROR',key,str(e),flush=True)
try:
 b,h=fetch('https://www.ebi.ac.uk/europepmc/webservices/rest/PMC13648448/fullTextXML');(OUT/'recent_splicing_preprint.xml').write_bytes(b)
except Exception as e:print('PREPRINT ERROR',e,flush=True)
