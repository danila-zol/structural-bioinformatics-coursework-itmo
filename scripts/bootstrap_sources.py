import urllib.request, pathlib, json, time
base=pathlib.Path('data/raw');base.mkdir(exist_ok=True,parents=True)
urls={
 'johnson2024.xml':'https://www.ebi.ac.uk/europepmc/webservices/rest/PMC11032109/fullTextXML',
 'gong2019.xml':'https://www.ebi.ac.uk/europepmc/webservices/rest/PMC6446862/fullTextXML',
 'shu2024.xml':'https://www.ebi.ac.uk/europepmc/webservices/rest/PMC11316045/fullTextXML',
 'uniprot_Q9NZQ7.json':'https://rest.uniprot.org/uniprotkb/Q9NZQ7.json',
 'uniprot_Q9NZQ7.fasta':'https://rest.uniprot.org/uniprotkb/Q9NZQ7.fasta',
 'NM_014143.4.gb':'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NM_014143.4&rettype=gb&retmode=text',
 'clinvar_3906943.xml':'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=clinvar&id=3906943&rettype=vcv&retmode=xml',
}
for p in ['4ZQK','3BIS','5J89','5X8L','5XXY','5C3T','6SRU','6R3K']:
 urls[p+'.cif']='https://files.rcsb.org/download/'+p+'.cif'
log=[]
for name,url in urls.items():
 out=base/name
 try:
  if not out.exists():
   with urllib.request.urlopen(url,timeout=90) as r:out.write_bytes(r.read());headers=dict(r.headers)
  else:headers={}
  print(name,out.stat().st_size,flush=True);log.append({'file':str(out),'url':url,'headers':headers,'retrieved_utc':time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime())})
 except Exception as e:print('ERROR',name,str(e),flush=True)
(base/'initial_provenance.json').write_text(json.dumps(log,indent=2))
