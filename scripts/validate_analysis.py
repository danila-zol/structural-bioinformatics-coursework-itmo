"""Independent checks of the biological reconstruction and key numerical claims."""
from pathlib import Path
import json,itertools
import numpy as np,pandas as pd
from Bio import SeqIO
from Bio.PDB import MMCIFParser
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from scipy.spatial.distance import cdist
checks=[]
def check(label,condition,detail=''):
 checks.append({'check':label,'passed':bool(condition),'detail':str(detail)})
 if not condition:raise AssertionError(label+': '+str(detail))
r=SeqIO.read('data/raw/NM_014143.4.gb','genbank');f=next(x for x in r.features if x.type=='CDS');cds=str(f.extract(r.seq));wt=str(f.extract(r.seq).translate(to_stop=True));mut=str(__import__('Bio.Seq',fromlist=['Seq']).Seq(cds[:529]+cds[682:]).translate(to_stop=True));canonical=json.load(open('data/raw/uniprot_Q9NZQ7.json'))['sequence']['value'];check('Versioned transcript equals UniProt',wt==canonical,r.id);check('RNA reconstruction equals exact 51-residue deletion',mut==wt[:176]+wt[227:] and len(mut)==239)
# Independent mapping for the principal reference: its construct is an exact canonical substring.
d=MMCIF2Dict('data/raw/3BIS.cif');poly=''.join(d['_entity_poly.pdbx_seq_one_letter_code_can'][0].split());offset=wt.index(poly);check('3BIS construct maps as one exact contiguous sequence',offset==17)
st=MMCIFParser(QUIET=True,auth_chains=False,auth_residues=False).get_structure('x','data/raw/3BIS.cif')[0];rs={rr.id[1]+offset:rr for rr in st['A'] if rr.id[0]==' '};pairs=[]
# Brute-force inter-residue distance matrices independently check spatial-tree counting.
for i,j in itertools.combinations(range(133,226),2):
 if j-i<=2:continue
 aa=np.array([a.coord for a in rs[i] if a.element not in ['H','D'] and (a.occupancy or 0)>0]);bb=np.array([a.coord for a in rs[j] if a.element not in ['H','D'] and (a.occupancy or 0)>0]);dist=float(cdist(aa,bb).min())
 if dist<=5:pairs.append((i,j))
lost=sum(177<=i<=227 or 177<=j<=227 for i,j in pairs);cut=sum((177<=i<=227)!=(177<=j<=227) for i,j in pairs)
check('Independent C2 contact count',len(pairs)==242,len(pairs));check('Independent lost/cut C2 contact counts',lost==187 and cut==121,(lost,cut))
a=pd.read_csv('results/structure_audit.csv');full=a[a.observed_C2>80];check('Seven complete-domain chains from four entries',len(full)==7 and full.pdb.nunique()==4);check('All patient-interval coordinates observed',bool((full.observed_deleted==51).all()));check('All C2 coordinates observed',bool((full.observed_C2==93).all()))
for _,row in full.iterrows():
 for threshold in [4,5,6]:
  check(f'Contacts finite, bounded: {row.pdb}/{row.label_chain}/{threshold}',0<=row[f'C2_cut_edges_{threshold}A']<=row[f'C2_lost_edges_{threshold}A']<=row[f'C2_edges_{threshold}A'])
frac=100*full.C2_lost_edges_5A/full.C2_edges_5A;check('Reported 5 A range',round(frac.min(),1)==76.7 and round(frac.max(),1)==78.1,frac.tolist())
i=pd.read_csv('results/interface_residues.csv');check('No mapped interface residue deleted',not i.deleted.any());h=i[(i.pdb=='4ZQK')&(i.cutoff_A==5)];check('22 human receptor contacts',len(h)==22 and h.residue.nunique()==22)
# Deposited 5X8L ligand / light,heavy pairs and unique contacts at 4, 5, 6 Å.
expected_fabs = {
    'A': ('B,C', [23, 28, 34]),
    'D': ('E,F', [22, 27, 36]),
    'G': ('H,I', [22, 28, 35]),
    'J': ('K,L', [21, 29, 35]),
    'M': ('N,O', [21, 27, 35]),
}
fab = i[i.pdb == '5X8L']
check('5X8L ligand copies', set(fab.pdl1_label_chain) == set(expected_fabs))
for ligand, (partners, counts) in expected_fabs.items():
    contacts = fab[fab.pdl1_label_chain == ligand]
    check(f'5X8L {ligand} Fab assignment', set(contacts.partner_chains) == {partners})
    observed = contacts.groupby('cutoff_A').residue.nunique().to_dict()
    check(f'5X8L {ligand} contact counts', observed == dict(zip([4, 5, 6], counts)), observed)
w=pd.read_csv('results/positional_windows.csv');g=w[(w.pdb=='3BIS')&(w.chain=='A')];check('Exactly 56 positional windows',len(g)==56 and g.start.min()==133 and g.end.max()==238);check('Twenty windows lose all three C2 sites',sum(g.glycosites_lost==3)==20);check('53 windows sever disulfide',sum(g.disulfides_severed==1)==53);check('Contact-loss bounds',g.C2_lost_edges_5A.min()==168 and g.C2_lost_edges_5A.max()==202)
c=pd.read_csv('results/confidence_by_region.csv');allrow=c[c.region=='full'].iloc[0];cols=['very_high_>90','confident_70_to_90','low_50_to_70','very_low_<=50'];check('Confidence bands partition all residues',sum(allrow[x] for x in cols)==290)
# Cross-check N-glycosylation sequons independently in the reconstructed sequence.
check('Canonical extracellular glycosylation sequons',[(n,wt[n-1:n+2]) for n in [35,192,200,219]]==[(35,'NMT'),(192,'NVT'),(200,'NTT'),(219,'NHT')]);check('Only Asn35 site remains at its homologous location',mut[34:37]=='NMT' and len(mut)==239)
Path('results/validation_analysis.json').write_text(json.dumps({'all_passed':True,'checks':checks},indent=2));print(len(checks),'independent analysis checks passed')
