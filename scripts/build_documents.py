"""Compile the LaTeX article and render the generated supporting information."""
from pathlib import Path
import html
import json
import re
import shutil
import subprocess
import sys
import markdown
import pandas as pd
from bs4 import BeautifulSoup
from reportlab.platypus import SimpleDocTemplate,Paragraph,Spacer,PageBreak,Table,TableStyle,Image
from reportlab.lib.styles import getSampleStyleSheet,ParagraphStyle
from reportlab.lib.enums import TA_LEFT
from reportlab.lib import colors
from reportlab.lib.pagesizes import A4
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from PIL import Image as PILImage
ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'submission';OUT.mkdir(exist_ok=True)
for name,fn in [('Serif','DejaVuSerif.ttf'),('SerifBold','DejaVuSerif-Bold.ttf'),('SerifItalic','DejaVuSerif-Italic.ttf'),('SerifBI','DejaVuSerif-BoldItalic.ttf'),('Sans','DejaVuSans.ttf'),('SansBold','DejaVuSans-Bold.ttf'),('Mono','DejaVuSansMono.ttf')]:
 p=Path('/usr/share/fonts/truetype/dejavu')/fn
 if not p.exists():p=next(Path(sys.prefix).rglob(fn))
 pdfmetrics.registerFont(TTFont(name,str(p)))
pdfmetrics.registerFontFamily('Serif',normal='Serif',bold='SerifBold',italic='SerifItalic',boldItalic='SerifBI');pdfmetrics.registerFontFamily('Sans',normal='Sans',bold='SansBold',italic='Sans',boldItalic='SansBold')
styles=getSampleStyleSheet();styles.add(ParagraphStyle(name='TextBody',fontName='Serif',fontSize=10.2,leading=14.2,spaceAfter=7.5,allowWidows=0,allowOrphans=0));styles.add(ParagraphStyle(name='MainHeading',fontName='SansBold',fontSize=14,leading=19,spaceBefore=15,spaceAfter=9,keepWithNext=True));styles.add(ParagraphStyle(name='SubHeading',fontName='SansBold',fontSize=10.7,leading=15,spaceBefore=10,spaceAfter=6,keepWithNext=True));styles.add(ParagraphStyle(name='PaperTitle',fontName='SerifBold',fontSize=20,leading=26,spaceAfter=24));styles.add(ParagraphStyle(name='SmallText',fontName='Serif',fontSize=8.4,leading=11.5,spaceAfter=6));styles.add(ParagraphStyle(name='Reference',fontName='Serif',fontSize=8.3,leading=11.8,spaceAfter=8,leftIndent=20,firstLineIndent=-20));styles.add(ParagraphStyle(name='Cell',fontName='Serif',fontSize=7.8,leading=10.8));styles.add(ParagraphStyle(name='CellHeader',fontName='SansBold',fontSize=8,leading=11));styles.add(ParagraphStyle(name='CodeText',fontName='Mono',fontSize=7.5,leading=10.5,spaceAfter=8));WIDTH=A4[0]-96

def inline(s):
 s=str(s)
 s=re.sub(r'<code>(.*?)</code>',lambda m:'<font name="Mono" size="8">'+m[1]+'</font>',s)
 s=re.sub(r'<sup>(.*?)</sup>',r'<super>\1</super>',s)
 s=re.sub(r'<a href="([^"]+)">(.*?)</a>',r'<link href="\1" color="#215a78">\2</link>',s)
 return s

def to_story(md,body='TextBody'):
 soup=BeautifulSoup(markdown.markdown(md,extensions=['tables','fenced_code']),'html.parser');out=[]
 for node in soup.children:
  if not getattr(node,'name',None):continue
  if node.name in ['h1','h2','h3','h4']:
   sty='PaperTitle' if node.name=='h1' else 'MainHeading' if node.name=='h2' else 'SubHeading';out.append(Paragraph(inline(node.decode_contents()),styles[sty]))
  elif node.name=='p':out.append(Paragraph(inline(node.decode_contents()),styles[body]))
  elif node.name in ['ul','ol']:
   for i,li in enumerate(node.find_all('li',recursive=False)):
    out.append(Paragraph(('• ' if node.name=='ul' else str(i+1)+'. ')+inline(li.decode_contents()),styles[body]))
  elif node.name=='table':
   rows=[]
   for j,tr in enumerate(node.find_all('tr')):
    rows.append([Paragraph(inline(td.decode_contents()),styles['CellHeader' if j==0 else 'Cell']) for td in tr.find_all(['th','td'])])
   n=len(rows[0]);widths=[WIDTH/n]*n
   t=Table(rows,colWidths=widths,repeatRows=1,hAlign='LEFT');t.setStyle(TableStyle([('BACKGROUND',(0,0),(-1,0),colors.HexColor('#eaf0f4')),('VALIGN',(0,0),(-1,-1),'TOP'),('GRID',(0,0),(-1,-1),.35,colors.HexColor('#b6c1c9')),('LEFTPADDING',(0,0),(-1,-1),6),('RIGHTPADDING',(0,0),(-1,-1),6),('TOPPADDING',(0,0),(-1,-1),7),('BOTTOMPADDING',(0,0),(-1,-1),7)]));out.append(t);out.append(Spacer(1,9))
  elif node.name=='pre':out.append(Paragraph(html.escape(node.get_text()).replace('\n','<br/>').replace(' ','&#160;'),styles['CodeText']))
 return out

def header(c,doc):
 c.saveState();c.setStrokeColor(colors.HexColor('#17566c'));c.setLineWidth(.5);c.line(48,A4[1]-39,A4[0]-48,A4[1]-39);c.setFont('Sans',7.5);c.setFillColor(colors.HexColor('#49606c'));c.drawString(48,A4[1]-31,'ITMO Structural Bioinformatics Reports • Research Article');c.drawRightString(A4[0]-48,27,str(doc.page));c.setFont('Sans',7);c.drawString(48,27,'Zolotarev • CD274 deletion and structural support');c.restoreState()

def build_pdf(path,story,title):
 doc=SimpleDocTemplate(str(path),pagesize=A4,rightMargin=48,leftMargin=48,topMargin=56,bottomMargin=48,title=title,author='Danila Zolotarev',subject='Structural Bioinformatics Research Article',pageCompression=1);doc.build(story,onFirstPage=header,onLaterPages=header)

def tex_wordcount(source):
    """Count prose and headings, excluding commands, citations and display items."""
    source = re.sub(r"\\begin\{(figure|table)\}.*?\\end\{\1\}", "", source, flags=re.S)
    source = re.sub(r"\\(?:citep|figurecallout|tablecallout)(?:\{[^{}]*\})", "", source)
    source = re.sub(r"\\href\{[^{}]*\}", "", source)
    source = re.sub(r"\\(?:[a-zA-Z]+|[ %])", "", source)
    return len(re.findall(r"\b[\w]+(?:[’'_-][\w]+)*\b", source.replace(r"\_", "_")))


def build_article():
    source = (ROOT / 'manuscript/article.tex').read_text()
    body, bibliography = source.split(r'\begin{thebibliography}{99}', 1)
    groups = re.findall(r'\\citep\{([^{}]+)\}', body)
    order = list(dict.fromkeys(key for group in groups for key in group.split(',')))
    if order != re.findall(r'\\bibitem\{([^{}]+)\}', bibliography):
        raise ValueError('LaTeX bibliography must follow first citation order')

    abstract, _ = body.split(r'\section*{Abstract}', 1)[1].split(r'\textbf{Keywords:}', 1)
    main = 'Introduction' + body.split(r'\section*{Introduction}', 1)[1].split(
        r'\section*{Declarations}', 1
    )[0]
    title = re.search(r'pdftitle=\{([^{}]+)\}', source)[1]
    running_title = re.search(r'\\newcommand\{\\runningtitle\}\{([^{}]+)\}', source)[1]
    counts = {
        'title_words': len(title.split()),
        'running_title_characters': len(running_title),
        'main_text_words': tex_wordcount(main),
        'abstract_words': tex_wordcount(abstract),
        'references': len(order),
        'main_figures': body.count(r'\begin{figure}'),
        'main_tables': body.count(r'\begin{table}'),
        'supplementary_figures': 1,
        'counting_rule': 'Unicode word tokens; Introduction through Conclusion, excluding '
                         'display items, citations and cross-references; headings included. '
                         'Abstract counted separately.',
    }
    engine = shutil.which('latexmk')
    if engine is None or shutil.which('pdflatex') is None:
        raise SystemExit('Install latexmk and a TeX Live distribution with pdfLaTeX (see README.md).')
    build_dir = ROOT / '.cache/latex'
    build_dir.mkdir(parents=True, exist_ok=True)
    subprocess.run(
        [engine, '-pdf', '-interaction=nonstopmode', '-halt-on-error',
         '-outdir=.cache/latex', 'manuscript/article.tex'],
        cwd=ROOT, check=True,
    )
    shutil.copyfile(build_dir / 'article.pdf', OUT / 'ISBR_Zolotarev_ResearchArticle.pdf')
    (ROOT / 'results/manuscript_counts.json').write_text(json.dumps(counts, indent=2))
    (ROOT / 'results/citation_order.json').write_text(json.dumps(order, indent=2))
    return counts


counts = build_article()
# Supplement: exact implementation details and complete compact audit tables.
supp='''# Supporting information

## An inherited CD274 splice deletion preserves receptor-contact sequences but removes structural support

Danila Zolotarev · Research Article

### Scope

All measurements use wild-type reference sequences and structures. The patient allele, RNA outcome and functional assays were reported by Johnson et al. (2024), DOI 10.1084/jem.20231704.

### Reproduction

From the project directory, run `bash scripts/run_all.sh` using the supplied conda environment. The exact Linux package versions are pinned in `conda-linux-64.lock.txt`, and the source manifest identifies the frozen inputs. The workflow limits numerical libraries to two threads and runs the contact audit and its independent checks on the cached structures.

### Transcript and residue mapping

RefSeq NM_014143.4 contains the CDS at record positions 70–942, producing NP_054862.1. CDS removal uses zero-based Python slices `cds[:529] + cds[682:]`, deleting one-based coding positions 530–682 inclusively. Translation produces the exact sequence `canonical[:176] + canonical[227:]`. These assertions guard against off-by-one and splice-phase errors. A patient RNA deletion is not simulated by deleting an arbitrary set of complete codons. The new FASTA preserves the full 239-residue reconstructed sequence; all figures continue to use canonical precursor numbering.

Biopython MMCIFParser uses `auth_chains=False, auth_residues=False`; coordinates consequently carry mmCIF label identifiers. Construct polymer sequences are locally aligned to the canonical sequence. An exact canonical 18–239 substring in 3BIS supplies an independent mapping check. Terminal expression tags and mouse PD-L1 are excluded by mapped length/identity. Standard protein residues with positive atom occupancy are retained. Disordered atoms use the parser's selected conformer (highest occupancy; parser selection on a tie). Hydrogens, deuterium, water and non-protein ligands are excluded. A native C2 contact is an unordered intrachain residue pair within positions 133–225, separated by more than two canonical sequence positions, with any heavy atoms within the selected cutoff. No biological assembly or crystallographic-neighbour contact is inferred.

The designed controls start at every integer from 133 through 188 and end at start + 50. A severed disulfide means exactly one member of an annotated cysteine pair lies inside a window; removing both members is recorded separately. Contact loss requires either residue in a window; contact cutting requires exactly one. All coordinate copies are reported descriptively. There are no confidence intervals, p-values, training sets or computed pathogenicity scores in this study. No free-energy predictor, docking program or mutant AlphaFold run was used.

### Clinical accession and evidence strength

ClinVar record VCV003906943.1 (variation 3906943; associated RCV005431032.1) has a literature-only pathogenic assertion with no assertion criteria provided. It points to Johnson et al.; it is not an independent replication or an expert-panel classification. Disease accessions are OMIM 621235 (autoimmune disease, multisystem, infantile-onset, 5) and CD274 OMIM 605402. The transcript consequence and protein loss-of-function interpretation are anchored to the primary report.

### Table S1. Complete ectodomain-coordinate audit

'''
full=pd.read_csv(ROOT/'results/structure_audit.csv');full=full[full.observed_C2>80]
rows=[['PDB / label chain','Resolution (Å)','Observed C2 / deleted','Lost / total C2 contacts, 5 Å','Cut contacts, 5 Å','Cys S–S (Å)']]
for _,r in full.iterrows():rows.append([r.pdb+' / '+r.label_chain,f'{r.resolution_A:.3f}',f'{int(r.observed_C2)} / {int(r.observed_deleted)}',f'{int(r.C2_lost_edges_5A)} / {int(r.C2_edges_5A)}',str(int(r.C2_cut_edges_5A)),f'{r.SG_155_209_A:.3f}'])
def md_table(rows):return '\n'.join(['| '+' | '.join(map(str,rows[0]))+' |','| '+' | '.join(['---']*len(rows[0]))+' |']+['| '+' | '.join(map(str,r))+' |' for r in rows[1:]])
supp+=md_table(rows)+'\n\nAll C2 domains contain 93 observed residues; the clinical interval contains 51 observed residues. “Cut” is the retained/deleted subset of lost contacts. All counts concern native experimental references. Entries 3BIK and 3BIS share the Lin et al. publication; 4Z18 has no linked primary article. Full threshold-dependent values and endpoint distances are in results/structure_audit.csv.\n\n### Table S2. Interface sensitivity at three heavy-atom cutoffs\n\n'
i=pd.read_csv(ROOT/'results/interface_residues.csv');agg=i.groupby(['pdb','pdl1_label_chain','partner','cutoff_A']).agg(n=('residue','count'),removed=('deleted','sum')).reset_index();piv=agg.pivot(index=['pdb','pdl1_label_chain','partner'],columns='cutoff_A',values='n').reset_index();rows=[['PDB / ligand label chain','Partner','4 Å','5 Å','6 Å','Deleted']]
for _,r in piv.iterrows():rows.append([r['pdb']+' / '+r['pdl1_label_chain'],r['partner'].replace('_5X8L','').replace('_5XXY','').replace('_',' '),str(r[4]),str(r[5]),str(r[6]),'0'])
supp+=md_table(rows)+'\n\nCounts are unique ligand residues. PDB label-chain pairs are 4ZQK A–B (human receptor), 3BIK A–B (mouse receptor), and 5XXY C–A/B (atezolizumab). The deposited 5X8L assemblies pair PD-L1 with Fab light/heavy chains as A–B/C, D–E/F, G–H/I, J–K/L and M–N/O. The 5X8L construct has Gln47Glu; the 5XXY ligand maps identically to canonical PD-L1 across its aligned IgV region. None of these contacts was measured on the deleted protein.\n\n### Table S3. Regional wild-type confidence\n\n'
c=pd.read_csv(ROOT/'results/confidence_by_region.csv');rows=[['Region','n','Mean pLDDT','>90','>70–90','>50–70','≤50']]
for _,r in c.iterrows():rows.append([r.region,int(r.n),f'{r.mean_pLDDT:.2f}',int(r['very_high_>90']),int(r['confident_70_to_90']),int(r['low_50_to_70']),int(r['very_low_<=50'])])
supp+=md_table(rows)+'\n\nRegions use canonical positions: IgV 19–127; C2 133–225; deletion 177–227; signal peptide 1–18; transmembrane segment 239–259; tail 260–290. The complete chain also includes linkers. The database model version is 6, not a claim that an “AlphaFold version 6” predictor was used. This is a precomputed AlphaFold2-derived monomer; exact database-generation seeds/recycles are not supplied by the retrieved entry and were not altered. Local high confidence does not validate a variant fold. Directional PAE block statistics are in results/directional_pae.csv.\n\n### Table S4. Domain-local superpositions\n\n'
f=pd.read_csv(ROOT/'results/domain_superpositions.csv');rows=[['PDB / label chain','IgV Cα RMSD (Å)','C2 Cα RMSD (Å)']]
for (pdb,ch),g in f.groupby(['pdb','chain']):
 if pdb=='3BIS' and ch=='A':continue
 rows.append([pdb+' / '+ch,f"{g[g.domain=='IgV'].rmsd_A.iloc[0]:.3f}",f"{g[g.domain=='C2'].rmsd_A.iloc[0]:.3f}"])
supp+=md_table(rows)+'\n\nReference: 3BIS label chain A. Each fit uses 109 IgV or 93 C2 Cα positions without outlier rejection. These are comparisons of experimental reference structures, not variant-versus-reference fits.\n\n### Figure S1. Wild-type predicted-model confidence\n\n(a) Per-position pLDDT for AlphaFold DB AF-Q9NZQ7-F1, model version 6. Blue/cyan/yellow/orange backgrounds denote >90, >70–90, >50–70 and ≤50 bands, respectively; pale red vertical shading marks canonical positions 177–227. (b) Wild-type predicted aligned error (PAE), in ångströms, on a fixed 0–31.75 Å color scale. Horizontal position identifies the scored residue and vertical position identifies the aligned residue. Grey lines mark selected region boundaries. This is a predicted monomer, not an experimental or variant structure. No membrane-relative arrangement is inferred from high inter-region PAE.\n\n### Independent validation\n\nDirect inter-residue distance calculations reproduced 242 total contacts, 187 contacts involving deleted residues and 121 contacts between retained and deleted residues in 3BIS chain A at 5 Å. Independent checks also covered translation, interface retention, confidence bands and window enumeration.\n'
(ROOT/'manuscript/supplement.md').write_text(supp)
story=to_story(supp.split('### Figure S1.')[0]);story.append(PageBreak());story+=to_story('### Figure S1.'+supp.split('### Figure S1.',1)[1].split('### Independent validation',1)[0]);im=ROOT/'figures/figureS1_confidence.png';iw,ih=PILImage.open(im).size;scale=WIDTH/iw;story.append(Image(str(im),width=iw*scale,height=ih*scale));story+=to_story('### Independent validation'+supp.split('### Independent validation',1)[1]);build_pdf(OUT/'ISBR_Zolotarev_SupportingInformation.pdf',story,'Supporting information: CD274 deletion')
print(json.dumps(counts,indent=2));print('Built LaTeX manuscript PDF and supporting information')
