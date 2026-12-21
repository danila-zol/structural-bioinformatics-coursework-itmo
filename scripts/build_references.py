from pathlib import Path
import json,xml.etree.ElementTree as E,re
refs={}
for p in Path('data/raw/literature').glob('*.crossref.json'):
 d=json.load(open(p))['message'];key=p.stem.replace('.crossref','');auth=[]
 for x in d.get('author',[]):
  if 'family'in x:auth.append(x['family']+' '+''.join(y[0] for y in re.findall(r'[A-Za-z]+',x.get('given',''))))
  else:auth.append(x.get('name',''))
 date=d.get('published-print',d.get('published',{})).get('date-parts',[[None]])[0]
 refs[key]={'authors':auth,'title':re.sub('<[^>]+>','',d['title'][0]).strip(),'journal':(d.get('short-container-title') or d.get('container-title') or [''])[0],'year':date[0],'volume':d.get('volume',''),'issue':d.get('issue',''),'pages':d.get('page',d.get('article-number','')),'doi':d['DOI'],'verification':str(p)}
for key,path in [('johnson2024','data/raw/johnson2024.xml'),('rao2026','data/raw/literature/recent_splicing_preprint.xml')]:
 r=E.parse(path).getroot();m=r.find('.//article-meta');doi=next(x.text for x in m.findall('article-id') if x.get('pub-id-type')=='doi');names=m.findall('contrib-group/contrib/name');auth=[x.findtext('surname','')+' '+''.join(y[0] for y in re.findall('[A-Za-z]+',x.findtext('given-names',''))) for x in names];yr=m.findtext('pub-date/year')
 refs[key]={'authors':auth,'title':''.join(m.find('title-group/article-title').itertext()),'journal':'J Exp Med' if key=='johnson2024' else 'bioRxiv [preprint]','year':int(yr),'volume':m.findtext('volume',''),'issue':m.findtext('issue',''),'pages':m.findtext('elocation-id',''),'doi':doi,'verification':path}
refs['magiera2021']['year']=2021
# The original Allegra byline agrees with PubMed rather than the Crossref author order.
pubmed = E.parse('data/raw/literature/primary_pubmed_abstracts.xml')
allegra = pubmed.find(".//MedlineCitation[PMID='14675179']")
refs['allegra2003']['authors'] = [
    f"{author.findtext('LastName')} {author.findtext('Initials')}"
    for author in allegra.findall('Article/AuthorList/Author')
]
refs['lin2008']['authors'][0] = 'Lin DY'
Path('manuscript/references.json').write_text(json.dumps(refs,indent=2,ensure_ascii=False))
print('References',len(refs))
for k in ['johnson2024','gong2019','zhang2017','lee2017','rao2026']:print(k,refs[k])
