"""Deterministic audit of reference structures, not a mutant structure predictor."""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','2');os.environ.setdefault('OMP_NUM_THREADS','2')
import json,time,platform,resource
from pathlib import Path
import numpy as np,pandas as pd
from Bio import SeqIO,__version__ as bioversion
from Bio.Align import PairwiseAligner
from Bio.PDB import MMCIFParser,PDBParser,PDBIO,Select,Superimposer
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from scipy.spatial import cKDTree
T0=time.perf_counter();RAW=Path('data/raw');OUT=Path('results');OUT.mkdir(exist_ok=True)
D=set(range(177,228));IGV=set(range(19,128));C2=set(range(133,226));ECT=set(range(19,239));GLY=[35,192,200,219];SS=[(40,114),(155,209)]
u=json.load(open(RAW/'uniprot_Q9NZQ7.json'));SEQ=u['sequence']['value']
a=PairwiseAligner();a.mode='local';a.match_score=2;a.mismatch_score=-1;a.open_gap_score=-6;a.extend_gap_score=-.3

def mapping(s):
 s=''.join(s.split());al=a.align(SEQ,s)[0];mp={}
 for (b,e),(c,f) in zip(*al.aligned):
  for i,j in zip(range(b,e),range(c,f)):mp[j+1]=i+1
 ident=sum(SEQ[v-1]==s[k-1] for k,v in mp.items())/len(mp)
 return mp,ident,s

def read(p):
 d=MMCIF2Dict(str(p));st=MMCIFParser(QUIET=True,auth_chains=False,auth_residues=False).get_structure(p.stem,p)[0]
 ent={k:(mp,ident,s) for k,s0 in zip(d['_entity_poly.entity_id'],d['_entity_poly.pdbx_seq_one_letter_code_can']) for mp,ident,s in [mapping(s0)]}
 chains={}
 for lab,eid in zip(d['_struct_asym.id'],d['_struct_asym.entity_id']):
  if eid not in ent or lab not in st:continue
  mp,ident,s=ent[eid]
  if ident>.95 and len(mp)>90:
   rs={mp[r.id[1]]:r for r in st[lab] if r.id[1] in mp and r.id[0]==' '}
   chains[lab]={'res':rs,'map':mp,'seq':s,'identity':ident,'structure_chain':st[lab]}
 return d,st,chains

def heavy(res):return [at for at in res.get_atoms() if at.element not in ['H','D'] and at.occupancy and at.occupancy>0]

def edges(rs,maxdist=6):
 atoms=[];ids=[]
 for i,r in rs.items():
  if i not in ECT:continue
  ats=heavy(r);atoms.extend(at.coord for at in ats);ids.extend([i]*len(ats))
 pairs=cKDTree(np.array(atoms)).query_pairs(maxdist,output_type='ndarray');ids=np.array(ids);ar=np.array(atoms);out={}
 for q,w in pairs:
  i,j=int(ids[q]),int(ids[w])
  if abs(i-j)<=2:continue
  if i>j:i,j=j,i
  dist=float(np.linalg.norm(ar[q]-ar[w]));out[(i,j)]=min(dist,out.get((i,j),np.inf))
 return out

r=SeqIO.read(RAW/'NM_014143.4.gb','genbank');feat=next(f for f in r.features if f.type=='CDS');cds=feat.extract(r.seq);wt=str(cds.translate(to_stop=True));mutcds=cds[:529]+cds[682:];mut=str(mutcds.translate(to_stop=True))
assert wt==SEQ and len(wt)==290 and len(mut)==239 and mut==SEQ[:176]+SEQ[227:]
assert SEQ[176]=='G' and SEQ[226]=='P' and SEQ[154]=='C' and SEQ[208]=='C'
Path('data/processed/canonical_and_deletion.fasta').write_text('>NP_054862.1|Q9NZQ7 canonical\n'+SEQ+'\n>NP_054862.1:p.Gly177_Pro227del reconstructed from NM_014143.4:r.530_682del\n'+mut+'\n')
sequons=[(i+1,SEQ[i:i+3]) for i in range(len(SEQ)-2) if SEQ[i]=='N' and SEQ[i+1]!='P' and SEQ[i+2] in 'ST']
summary={'reference':{'transcript':r.id,'protein':feat.qualifiers['protein_id'][0],'uniprot':u['primaryAccession'],'uniprot_entry_audit':u['entryAudit']},'reconstruction':{'cds_length':len(cds),'variant_cds_length':len(mutcds),'wildtype_length':len(wt),'deletion_length':len(mut),'protein_matches_reported':mut==SEQ[:176]+SEQ[227:],'retained_IgV':len(IGV-D),'deleted_C2':len(C2&D),'C2_total':len(C2),'deleted_glycosites':[x for x in GLY if x in D],'sequons':sequons}}
rows=[];edgerows=[];interfaces=[];windows=[];loaded={};chainsall=[]
for p in sorted(RAW.glob('*.cif')):
 d,st,chains=read(p);loaded[p.stem]=(d,st,chains)
 for lab,info in chains.items():
  rs=info['res'];obs=set(rs);res=rs
  row={'pdb':p.stem,'label_chain':lab,'identity':info['identity'],'observed_count':len(obs),'first':min(obs),'last':max(obs),'observed_C2':len(obs&C2),'observed_deleted':len(obs&D),'resolution_A':float(d['_refine.ls_d_res_high'][0]),'title':d['_struct.title'][0]}
  if len(obs&C2)>80:
   ee=edges(rs)
   for (i,j),distance in ee.items():edgerows.append({'pdb':p.stem,'chain':lab,'i':i,'j':j,'distance_A':distance})
   for cutoff in [4,5,6]:
    es=[(i,j) for (i,j),dist in ee.items() if dist<=cutoff]
    c2es=[(i,j) for i,j in es if i in C2 and j in C2]
    row[f'C2_edges_{cutoff}A']=len(c2es);row[f'C2_lost_edges_{cutoff}A']=sum(i in D or j in D for i,j in c2es);row[f'C2_cut_edges_{cutoff}A']=sum((i in D)!=(j in D) for i,j in c2es)
    row[f'ecto_cut_edges_{cutoff}A']=sum((i in D)!=(j in D) for i,j in es)
   for x,y in SS:
    if x in rs and y in rs and 'SG' in rs[x] and 'SG' in rs[y]:row[f'SG_{x}_{y}_A']=float(rs[x]['SG']-rs[y]['SG'])
   if 176 in rs and 228 in rs and 'CA' in rs[176] and 'CA' in rs[228]:row['CA_176_228_A']=float(rs[176]['CA']-rs[228]['CA'])
   if 176 in rs and 228 in rs and 'C' in rs[176] and 'N' in rs[228]:row['C176_N228_A']=float(rs[176]['C']-rs[228]['N'])
   for start in range(133,189):
    w=set(range(start,start+51));ends=[(x in w,y in w) for x,y in SS]
    wr={'pdb':p.stem,'chain':lab,'start':start,'end':start+50,'is_patient':start==177,'observed_window':len(obs&w),'glycosites_lost':len(w&set(GLY)),'disulfides_severed':sum(x!=y for x,y in ends),'disulfides_removed':sum(x and y for x,y in ends)}
    for cutoff in [4,5,6]:
     es=[(i,j) for (i,j),dist in ee.items() if dist<=cutoff and i in C2 and j in C2]
     wr[f'C2_lost_edges_{cutoff}A']=sum(i in w or j in w for i,j in es);wr[f'C2_cut_edges_{cutoff}A']=sum((i in w)!=(j in w) for i,j in es)
    windows.append(wr)
  rows.append(row)

# Interfaces from stated chain sets; no inferred biological assemblies from packing.
specs=[('4ZQK','A',['B'],'human_PD1'),('3BIK','A',['B'],'mouse_PD1'),('5XXY','C',['A','B'],'atezolizumab_5XXY')]
# The five deposited 5X8L assemblies use identity coordinates. Pair both
# Fab chains together so a crystal neighbour cannot supply one of them.
cif = loaded['5X8L'][0]
entities = dict(zip(cif['_struct_asym.id'], cif['_struct_asym.entity_id']))
for operation, labels in zip(cif['_pdbx_struct_assembly_gen.oper_expression'],
                             cif['_pdbx_struct_assembly_gen.asym_id_list'], strict=True):
    chains = labels.split(',')
    by_entity = {entities[chain]: chain for chain in chains}
    if operation != '1' or len(chains) != 3 or set(by_entity) != {'1', '2', '3'}:
        raise ValueError(f'Unexpected 5X8L assembly: {operation} {labels}')
    specs.append(('5X8L', by_entity['1'], [by_entity['2'], by_entity['3']], 'atezolizumab_5X8L'))

for pdb,dlabel,partners,partner_name in specs:
 d,st,ch=loaded[pdb]
 if dlabel not in ch:
  print('Interface chain unavailable',pdb,dlabel,list(ch));continue
 rs=ch[dlabel]['res'];pa=[at for c in partners for r0 in st[c] if r0.id[0]==' ' for at in heavy(r0)]
 coords=np.array([at.coord for at in pa]);tree=cKDTree(coords)
 for i,res in rs.items():
  at=heavy(res)
  if not at:continue
  distance=float(tree.query(np.array([x.coord for x in at]),k=1)[0].min())
  for cut in [4,5,6]:
   if distance<=cut:interfaces.append({'pdb':pdb,'pdl1_label_chain':dlabel,'partner_chains':','.join(partners),'partner':partner_name,'cutoff_A':cut,'residue':i,'amino_acid':SEQ[i-1],'min_distance_A':distance,'deleted':i in D})
pd.DataFrame(rows).to_csv(OUT/'structure_audit.csv',index=False);pd.DataFrame(edgerows).to_csv(OUT/'reference_contact_edges.csv',index=False);pd.DataFrame(windows).to_csv(OUT/'positional_windows.csv',index=False);pd.DataFrame(interfaces).to_csv(OUT/'interface_residues.csv',index=False)

# Domain-local C-alpha superposition controls.
fitrows=[]
ref=loaded['3BIS'][2]['A']['res']
for pdb,(_,st,ch) in loaded.items():
 for lab,info in ch.items():
  if len(set(info['res'])&C2)<80:continue
  for name,region in [('IgV',IGV),('C2',C2)]:
   common=sorted(region&set(ref)&set(info['res']));common=[i for i in common if 'CA' in ref[i] and 'CA' in info['res'][i]]
   sup=Superimposer();sup.set_atoms([ref[i]['CA'] for i in common],[info['res'][i]['CA'] for i in common]);fitrows.append({'reference':'3BIS_A','pdb':pdb,'chain':lab,'domain':name,'n_CA':len(common),'rmsd_A':sup.rms})
pd.DataFrame(fitrows).to_csv(OUT/'domain_superpositions.csv',index=False)

# Wild-type confidence only: no deletion model generated.
af=PDBParser(QUIET=True).get_structure('AF',RAW/'AF-Q9NZQ7-model.pdb')[0]['A'];pl=np.array([af[i]['CA'].bfactor for i in range(1,291)]);pae=np.array(json.load(open(RAW/'AF-Q9NZQ7-pae.json'))[0]['predicted_aligned_error']);assert pae.shape==(290,290)
bands={'very_high_>90':pl>90,'confident_70_to_90':(pl>70)&(pl<=90),'low_50_to_70':(pl>50)&(pl<=70),'very_low_<=50':pl<=50}
regions={'full':range(1,291),'IgV':range(19,128),'C2':range(133,226),'deleted':range(177,228),'signal':range(1,19),'TM':range(239,260),'tail':range(260,291)}
conf=[]
for name,region in regions.items():
 idx=np.array(list(region))-1
 row={'region':name,'n':len(idx),'mean_pLDDT':float(pl[idx].mean()),'median_pLDDT':float(np.median(pl[idx])),'min_pLDDT':float(pl[idx].min())}
 row.update({k:int(v[idx].sum()) for k,v in bands.items()});conf.append(row)
pd.DataFrame(conf).to_csv(OUT/'confidence_by_region.csv',index=False)
paerows=[]
for x in ['IgV','C2','TM','tail']:
 for y in ['IgV','C2','TM','tail']:
  ix=np.array(list(regions[x]))-1;iy=np.array(list(regions[y]))-1;block=pae[np.ix_(ix,iy)]
  paerows.append({'row_region':x,'column_region':y,'mean_PAE_A':float(block.mean()),'median_PAE_A':float(np.median(block))})
pd.DataFrame(paerows).to_csv(OUT/'directional_pae.csv',index=False)
summary['runtime']={'analysis_wall_seconds':time.perf_counter()-T0,'peak_RSS_MB':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024,'python':platform.python_version(),'biopython':bioversion}
summary['structures']=rows;summary['confidence']=conf
(OUT/'summary.json').write_text(json.dumps(summary,indent=2));print(json.dumps(summary['reconstruction'],indent=2));print(pd.DataFrame(rows).to_string(index=False));print('Interfaces\n',pd.DataFrame(interfaces).groupby(['pdb','pdl1_label_chain','partner','cutoff_A']).agg(n=('residue','count'),deleted=('deleted','sum')).to_string());print(summary['runtime'])
