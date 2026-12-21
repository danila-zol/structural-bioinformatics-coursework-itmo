"""Validate the manuscript against local requirements and calculated results."""
from pathlib import Path
import json,re,hashlib,importlib.metadata
from pypdf import PdfReader
ROOT=Path(__file__).resolve().parents[1];checks=[]
def check(label,ok,detail=''):
 checks.append({'check':label,'passed':bool(ok),'detail':str(detail)})
 if not ok:raise AssertionError(label+': '+str(detail))
counts=json.load(open(ROOT/'results/manuscript_counts.json'));raw=(ROOT/'manuscript/article.tex').read_text();refs=json.load(open(ROOT/'manuscript/references.json'));order=json.load(open(ROOT/'results/citation_order.json'))
check('Research Article main word limit',2500<=counts['main_text_words']<=4000,counts['main_text_words']);check('Abstract word limit',counts['abstract_words']<=250,counts['abstract_words']);check('Title word limit',counts['title_words']<=16,counts['title_words']);check('Running title character limit',counts['running_title_characters']<40,counts['running_title_characters']);check('Figure/table/reference minima',counts['main_figures']>=3 and counts['main_tables']>=1 and counts['references']>=20,counts)
for sec in ['Introduction','Materials and Methods','Results','Discussion','Conclusion','Declarations','Abstract']:check('Required section: '+sec,r'\section*{'+sec+'}' in raw)
for decl in ['Data availability.','Conflict of interest.','Acknowledgements.','Funding and ethics.']:check('Declaration: '+decl,r'\textbf{'+decl+'}' in raw)
keys=[key for group in re.findall(r'\\citep\{([^{}]+)\}',raw) for key in group.split(',')]
bibliography=raw.split(r'\begin{thebibliography}{99}',1)[1]
check('Every citation has verified reference metadata',all(key in refs for key in keys))
check('No orphan reference in final bibliography',
      list(dict.fromkeys(keys))==order==re.findall(r'\\bibitem\{([^{}]+)\}',bibliography)
      and len(order)==26)
for key, entry in zip(order, re.split(r'\\bibitem\{[^{}]+\}', bibliography)[1:], strict=True):
 check('LaTeX bibliography DOI matches verified metadata: '+key,
       r'\doi{'+refs[key]['doi']+'}' in entry)
for key in order:
 r=refs[key];p=ROOT/r['verification'];check('Reference source exists: '+key,p.exists() and p.stat().st_size>100)
 if p.suffix=='.json':check('Reference DOI verified in Crossref snapshot: '+key,json.load(open(p))['message']['DOI'].lower()==r['doi'].lower())
 else:check('Reference DOI verified in primary full-text XML: '+key,r['doi'] in p.read_text())
manifest=json.load(open(ROOT/'data/raw/source_manifest.json'))
for row in manifest['sources']:
 p=ROOT/row['path'];check('Frozen input integrity: '+row['path'],p.exists() and hashlib.sha256(p.read_bytes()).hexdigest()==row['sha256'])
check('Numeric analysis independently validated',json.load(open(ROOT/'results/validation_analysis.json'))['all_passed'])
for package in ['numpy','scipy','matplotlib','pandas']:
 version=importlib.metadata.version(package);check('Manuscript reports current '+package,version in raw,version)
for source in ['olinger2021','allegra2003','zak2015','gong2019','shu2024','magiera2021']:check('Seminar source used in Discussion: '+source,source in raw.split(r'\section*{Discussion}')[1].split(r'\section*{Conclusion}')[0])
repository_url='https://github.com/danila-zol/structural-bioinformatics-coursework-itmo'
data_availability=raw.split(r'\textbf{Data availability.}',1)[1].split('\n\n',1)[0]
check('Data availability links to the public code repository',rf'\href{{{repository_url}}}' in data_availability)
funding = raw.split(r'\textbf{Funding and ethics.}', 1)[1]
disclosure_heading = r'\textbf{AI use.}'
disclosure = re.match(r'[^\n]*(?:\n(?!\n)[^\n]*)*\n\n'
                      + re.escape(disclosure_heading) + r' (.+?)\n\n', funding, re.S)
check('Disclosure immediately follows Funding and ethics',
      disclosure is not None and raw.count(disclosure_heading) == 1)
check('Recent source correctly marked preprint','preprint by Rao' in raw and 'not peer reviewed' in raw)
for name,minpages in [('ISBR_Zolotarev_ResearchArticle.pdf',1),('ISBR_Zolotarev_SupportingInformation.pdf',3)]:
 p=ROOT/'submission'/name;pdf=PdfReader(p);text='\n'.join(pg.extract_text() or '' for pg in pdf.pages);check('PDF page count and text: '+name,len(pdf.pages)>=minpages and len(text)>5000,(len(pdf.pages),len(text)));check('No replacement glyphs: '+name,'\ufffd' not in text and '\u25a0' not in text)
 if 'ResearchArticle'in name:
  front_matter=pdf.pages[0].extract_text().split('\nAbstract\n',1)
  title_block=re.sub(r'\s+', '', front_matter[0])
  running_title=re.search(r'\\newcommand\{\\runningtitle\}\{([^{}]+)\}',raw)[1]
  word_count=(f"Word count. {counts['main_text_words']:,} words in the main text "
              f"and {counts['abstract_words']:,} in the abstract")
  item_count=f"{counts['main_figures']} figures, {counts['main_tables']} table, {counts['references']} references"
  check('Title block above the abstract reports the running title and current counts',
        len(front_matter)==2 and all(re.sub(r'\s+', '', entry) in title_block
                                   for entry in (running_title,word_count,item_count)),
        f'Expected {word_count} and {item_count}')
  check('PDF contains the complete disclosure',
        re.sub(r'\s+', '', disclosure[1]) in re.sub(r'\s+', '', text))
  availability_page=next((page for page in pdf.pages if 'Data availability.' in page.extract_text()),None)
  check('Main PDF Data Availability statement prints the full repository URL',
        availability_page is not None and repository_url in availability_page.extract_text())
  check('Main PDF Data Availability statement has a clickable repository link',availability_page is not None and any(
   ref.get_object().get('/A',{}).get('/URI')==repository_url
   for ref in availability_page.get('/Annots',[])
  ))
  for needle in ['76.7','78.1','239','187','242','Table 1','Figure 1','Figure 2','Figure 3','Figure 4']:check('Main PDF contains '+needle,needle in text)
  links=[annotation.get_object().get('/A',{}).get('/URI','')
         for page in pdf.pages for annotation in page.get('/Annots',[])]
  check('All 26 references have a DOI link in the PDF',
        all('https://doi.org/'+refs[key]['doi'] in links for key in order))
  enum=[int(x) for x in re.findall(r'^\s*(\d{1,2})\.\s*[A-Za-z]',text,re.M)]
  check('PDF reference numbering is consecutive',enum==list(range(1,27)),enum)
  results=next(i for i,page in enumerate(pdf.pages) if re.search(r'^Results\s*$',page.extract_text(),re.M))
  discussion=next(i for i,page in enumerate(pdf.pages) if re.search(r'^Discussion\s*$',page.extract_text(),re.M))
  for figure in range(1,5):
   caption=re.compile(rf'^Figure\s*{figure}\.\s+[A-Z]', re.M)
   locations=[i for i,page in enumerate(pdf.pages) if caption.search(page.extract_text())]
   check(f'Figure {figure} caption appears in Results',
         len(locations)==1 and results<=locations[0]<=discussion,locations)
  check('Editable table appears in Discussion',any(
        re.search(r'^Table\s*1\.\s+Evidence',page.extract_text(),re.M)
        for page in pdf.pages[discussion:]))
  check('No unresolved LaTeX references or citations',not re.search(r'\?\?|\[\?\]',text))
  check('No editorial/author placeholder in manuscript',not re.search(r'\[(?:TODO|TBD|insert|placeholder)',text,re.I))
(ROOT/'results/validation_submission.json').write_text(json.dumps({'all_passed':True,'checks':checks,'known_unmet_requirements':['Named author review/approval and actual peer review remain human/editorial steps.']},indent=2));print(len(checks),'submission checks passed')
