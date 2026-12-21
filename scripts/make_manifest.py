from pathlib import Path
import hashlib,json,datetime
R=Path(__file__).resolve().parents[1];D=R/'data/raw';records={}
for name in ['initial_provenance.json','extra_provenance.json']:
 if (D/name).exists():
  for row in json.load(open(D/name)):records[Path(row['file']).name]=row
urls={
'johnson2024.xml':'https://www.ebi.ac.uk/europepmc/webservices/rest/PMC11032109/fullTextXML',
'gong2019.xml':'https://www.ebi.ac.uk/europepmc/webservices/rest/PMC6446862/fullTextXML',
'shu2024.xml':'https://www.ebi.ac.uk/europepmc/webservices/rest/PMC11316045/fullTextXML',
'li2016.xml':'https://www.ebi.ac.uk/europepmc/webservices/rest/PMC5013604/fullTextXML',
'uniprot_Q9NZQ7.json':'https://rest.uniprot.org/uniprotkb/Q9NZQ7.json',
'uniprot_Q9NZQ7.fasta':'https://rest.uniprot.org/uniprotkb/Q9NZQ7.fasta',
'NM_014143.4.gb':'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NM_014143.4&rettype=gb&retmode=text',
'clinvar_3906943_verified.xml':'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=clinvar&id=3906943&rettype=vcv&is_variationid=true',
'alphafold_metadata.json':'https://alphafold.ebi.ac.uk/api/prediction/Q9NZQ7',
'recent_splicing_preprint.xml':'https://www.ebi.ac.uk/europepmc/webservices/rest/PMC13648448/fullTextXML',
'primary_pubmed_abstracts.xml':'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=38634869,14675179,34212438,21203985,28717238,29163822,33437940,26602187,42856285&retmode=xml'}
af=json.load(open(D/'alphafold_metadata.json'))[0];urls['AF-Q9NZQ7-model.pdb']=af['pdbUrl'];urls['AF-Q9NZQ7-pae.json']=af['paeDocUrl']
rows=[]
for p in sorted(D.rglob('*')):
 if not p.is_file() or p.name.endswith('provenance.json') or p.name=='source_manifest.json':continue
 row={'path':str(p.relative_to(R)),'bytes':p.stat().st_size,'sha256':hashlib.sha256(p.read_bytes()).hexdigest()};old=records.get(p.name,{})
 if p.suffix=='.cif':row['url']='https://files.rcsb.org/download/'+p.stem+'.cif'
 elif p.name.endswith('.crossref.json'):row['url']='https://api.crossref.org/works/'+json.load(open(p))['message']['DOI']
 else:row['url']=urls.get(p.name,old.get('url',''))
 row['retrieved_utc']=old.get('retrieved_utc',datetime.datetime.fromtimestamp(p.stat().st_mtime,datetime.timezone.utc).isoformat());row['retrieval_time_source']='recorded request time' if 'retrieved_utc'in old else 'local file creation/modification time at retrieval';rows.append(row)
assert all(r['url'] for r in rows),[r['path'] for r in rows if not r['url']]
(D/'source_manifest.json').write_text(json.dumps({'access_date':'2026-12-20','note':'Frozen input snapshots; source release/accession versions are inside downloaded records. Timestamps explicitly identify their provenance. Checksums verify local integrity.','sources':rows},indent=2))
print(len(rows),'source snapshots in manifest')
