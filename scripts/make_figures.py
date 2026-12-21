import os
os.environ.setdefault('MPLCONFIGDIR',str(__import__('pathlib').Path('.cache/matplotlib').resolve()))
import json
from pathlib import Path
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle,FancyArrowPatch
from matplotlib.lines import Line2D
from scipy.interpolate import make_interp_spline
from Bio.PDB import MMCIFParser
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.Align import PairwiseAligner
OUT=Path('figures');OUT.mkdir(exist_ok=True)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.labelsize':9,'axes.titlesize':10,'figure.titlesize':12,'axes.spines.top':False,'axes.spines.right':False,'savefig.bbox':'tight','pdf.fonttype':42,'svg.fonttype':'none'})
BLUE='#286497';TEAL='#21867a';RED='#c44e52';GOLD='#d5a026';GRAY='#a0a8ae';D=set(range(177,228));C2=set(range(133,226));IGV=set(range(19,128))
seq=json.load(open('data/raw/uniprot_Q9NZQ7.json'))['sequence']['value'];s=pd.read_csv('results/structure_audit.csv');e=pd.read_csv('results/reference_contact_edges.csv');interfaces=pd.read_csv('results/interface_residues.csv');windows=pd.read_csv('results/positional_windows.csv')

def save(fig,name):
 for ext in ['pdf','png','svg']:fig.savefig(OUT/(name+'.'+ext),dpi=300)
 plt.close(fig)

def panel(ax,label,title):ax.set_title(label+'  '+title,loc='left',fontweight='bold',pad=10)

def getchain(pdb,chain):
 dd=MMCIF2Dict('data/raw/'+pdb+'.cif');ent=dict(zip(dd['_struct_asym.id'],dd['_struct_asym.entity_id']))[chain];sx=dict(zip(dd['_entity_poly.entity_id'],dd['_entity_poly.pdbx_seq_one_letter_code_can']))[ent];sx=''.join(sx.split())
 a=PairwiseAligner();a.mode='local';a.match_score=2;a.mismatch_score=-1;a.open_gap_score=-6;a.extend_gap_score=-.3;mp={}
 for (b,k),(c,f) in zip(*a.align(seq,sx)[0].aligned):
  for i,j in zip(range(b,k),range(c,f)):mp[j+1]=i+1
 st=MMCIFParser(QUIET=True,auth_chains=False,auth_residues=False).get_structure(pdb,'data/raw/'+pdb+'.cif')[0]
 rs={mp[r.id[1]]:r for r in st[chain] if r.id[0]==' ' and r.id[1] in mp}
 return st,rs

# Figure 1: sequence consequences, preserving canonical numbering throughout.
fig=plt.figure(figsize=(7.1,7.0));gs=fig.add_gridspec(3,1,height_ratios=[1.05,1.6,1.55],hspace=.7)
ax=fig.add_subplot(gs[0]);panel(ax,'a','Splice change and validated translation');ax.axis('off')
ax.text(.01,.76,'NM_014143.4:c.682+1G>A',fontsize=11,color=RED,weight='bold',transform=ax.transAxes)
ax.text(.01,.42,'Observed RNA outcome: r.530_682del  (153 nucleotides)',transform=ax.transAxes)
ax.text(.01,.08,'Reconstructed protein: NP_054862.1:p.Gly177_Pro227del  (51 residues)',transform=ax.transAxes)
ax=fig.add_subplot(gs[1]);panel(ax,'b','Protein features retained and removed')
regions=[(1,18,GRAY,'Signal'),(19,127,BLUE,'IgV'),(133,225,TEAL,'C2'),(239,259,'#755c9c','TM'),(260,290,GRAY,'Tail')]
for y,label in [(1.0,'Reference'),(0,'Δ51')]:
 ax.hlines(y,1,290,color=GRAY,lw=2)
 for b,t,col,name in regions:
  # Break the deleted interval without inventing a spatial conformation.
  for x in range(b,t+1):
   if y==0 and x in D:continue
   ax.add_patch(Rectangle((x-.5,y-.17),1,.34,color=col,lw=0))
  if y==1:ax.text((b+t)/2,y+.34,name,ha='center',fontsize=8)
 if y==0:
  ax.plot([176.5,227.5],[y,y],ls=':',color=RED,lw=2);ax.text(202,y-.35,'177–227 absent',ha='center',color=RED,fontsize=8)
 ax.text(-4,y,label,ha='right',va='center')
for n in [35,192,200,219]:
 ax.scatter(n,1.1,marker='v',c=GOLD,s=42,zorder=5);ax.annotate(str(n),(n,1.1),xytext=(n,2.02 if n==200 else 1.64),ha='center',fontsize=8,arrowprops={'arrowstyle':'-','lw':.5,'color':GOLD})
 if n not in D:ax.scatter(n,.1,marker='v',c=GOLD,s=42,zorder=5)
ax.set_xlim(-1,296);ax.set_ylim(-.64,2.2);ax.set_yticks([]);ax.set_xticks([1,50,100,150,200,250,290]);ax.set_xlabel('Canonical protein position (UniProt Q9NZQ7; gaps retain reference coordinates)');ax.spines[['left','bottom']].set_visible(False)
ax=fig.add_subplot(gs[2]);panel(ax,'c','Different structural consequences of experimental controls');ax.axis('off')
labels=['Patient Δ51','Engineered 3NQ','Engineered Tyr123Phe'];texts=['Deletes C2 residues + three glycosylation sites + Cys209','Substitutes Asn192, Asn200 and Asn219; backbone retained','Changes a mapped receptor-contact residue; C2 retained']
for y,l,t in zip([.86,.47,.08],labels,texts):ax.text(.0,y,l,weight='bold',fontsize=9,transform=ax.transAxes);ax.text(.0,y-.16,t,fontsize=8.1,transform=ax.transAxes)
save(fig,'figure1_sequence')

# Figure 2: wild-type structure, native contact map and robustness.
st,rs=getchain('3BIS','A');ids=sorted(i for i in rs if 'CA' in rs[i]);xyz=np.array([rs[i]['CA'].coord for i in ids]);center=xyz.mean(0);_,_,vh=np.linalg.svd(xyz-center);xyz=(xyz-center)@vh.T
if xyz[[j for j,i in enumerate(ids) if i in IGV],0].mean()<0:xyz[:,0]*=-1;vh[0]*=-1
trans=lambda x:(x-center)@vh.T
fig=plt.figure(figsize=(7.1,7.4));gs=fig.add_gridspec(2,2,height_ratios=[1.8,1.0],wspace=.43,hspace=.58)
ax=fig.add_subplot(gs[0,0]);panel(ax,'a','Experimental reference, 3BIS chain A')
for j in range(len(ids)-1):
 if ids[j+1]-ids[j]>1:continue
 col=RED if ids[j] in D else BLUE if ids[j] in IGV else TEAL if ids[j] in C2 else GRAY
 ax.plot(xyz[j:j+2,1],xyz[j:j+2,0],color=col,lw=2)
for n in [192,200,219]:
 v=xyz[ids.index(n)];ax.scatter(v[1],v[0],c=GOLD,s=45,zorder=4);off={192:(30,20),200:(40,-12),219:(28,12)}[n];ax.annotate('N'+str(n),(v[1],v[0]),xytext=off,textcoords='offset points',fontsize=8,arrowprops={'arrowstyle':'-','lw':.5})
ssxyz=trans(np.array([rs[i]['SG'].coord for i in [155,209]]));ax.plot(ssxyz[:,1],ssxyz[:,0],color=GOLD,lw=3);ax.scatter(ssxyz[:,1],ssxyz[:,0],color=GOLD,s=35,zorder=4)
for n,offset in [(155,(-58,25)),(209,(-58,-5))]:
 v=trans(rs[n]['SG'].coord);ax.annotate('C'+str(n),(v[1],v[0]),xytext=offset,textcoords='offset points',fontsize=8,arrowprops={'arrowstyle':'-','lw':.6})
for n,offset in [(176,(-55,-15)),(228,(35,-35))]:
 v=xyz[ids.index(n)];ax.scatter(v[1],v[0],s=25,c='black',zorder=4);ax.annotate(str(n),(v[1],v[0]),xytext=offset,textcoords='offset points',fontsize=8,arrowprops={'arrowstyle':'-','lw':.6})
gap=xyz[[ids.index(176),ids.index(228)]];ax.plot(gap[:,1],gap[:,0],'k--',lw=1)
ax.set_aspect('equal');ax.axis('off')
ax=fig.add_subplot(gs[0,1]);panel(ax,'b','Native C2 contacts (≤5 Å)')
ee=e[(e.pdb=='3BIS')&(e.chain=='A')&(e.i>=133)&(e.j<=225)&(e.distance_A<=5)]
ax.axvspan(176.5,225.5,color=RED,alpha=.12);ax.axhspan(176.5,225.5,color=RED,alpha=.12)
for _,r in ee.iterrows():
 col=RED if r.i in D or r.j in D else TEAL
 ax.scatter([r.i,r.j],[r.j,r.i],s=5,c=col,marker='s',linewidths=0)
ax.axvline(176.5,c=RED,lw=.7);ax.axhline(176.5,c=RED,lw=.7);ax.set(xlim=(132,226),ylim=(132,226),xlabel='Canonical protein position',ylabel='Canonical protein position');ax.set_aspect('equal');ax.text(.0,-.32,'187 / 242 contacts involve the\ndeleted segment (77.3%).',transform=ax.transAxes,fontsize=8)
ax=fig.add_subplot(gs[1,:]);panel(ax,'c','Contact loss across experimental coordinates')
full=s[s.observed_C2>80].copy();x=np.arange(len(full))
for cut,marker,col,dx in [(4,'o',BLUE,-.17),(5,'s',RED,0),(6,'^',TEAL,.17)]:
 vals=100*full[f'C2_lost_edges_{cut}A']/full[f'C2_edges_{cut}A'];ax.scatter(x+dx,vals,s=30,marker=marker,c=col,label=f'{cut} Å cutoff')
ax.set_xticks(x,[r.pdb+' '+r.label_chain for _,r in full.iterrows()],rotation=25,ha='right',fontsize=8);ax.set(ylabel='Reference C2 contacts removed (%)',ylim=(70,84));ax.legend(loc='lower left',ncols=3,fontsize=8,frameon=False);ax.grid(axis='y',alpha=.2)
save(fig,'figure2_structural_damage')

# Figure 3: receptor interface reference and sequence preservation.
st,rs=getchain('4ZQK','A');allxyz=np.array([r['CA'].coord for c in st for r in c if r.id[0]==' ' and 'CA' in r]);cen=allxyz.mean(0);_,_,v=np.linalg.svd(allxyz-cen)
fig=plt.figure(figsize=(7.1,4.5));gs=fig.add_gridspec(1,2,width_ratios=[1,.95],wspace=.4)
ax=fig.add_subplot(gs[0,0]);panel(ax,'a','Human receptor complex (4ZQK)')
for ch,col,name in [('A',BLUE,'PD-L1 IgV'),('B',GRAY,'Human PD-1')]:
 coords=np.array([r['CA'].coord for r in st[ch] if r.id[0]==' ' and 'CA' in r]);p=(coords-cen)@v.T;ax.plot(p[:,0],p[:,1],color=col,lw=2,label=name)
hits=interfaces[(interfaces.pdb=='4ZQK')&(interfaces.cutoff_A==5)].residue.tolist();p=(np.array([rs[i]['CA'].coord for i in hits])-cen)@v.T;ax.scatter(p[:,0],p[:,1],s=20,c=GOLD,label='Contact residues (≤5 Å)',zorder=3)
ax.set_aspect('equal',adjustable='datalim');ax.axis('off');ax.legend(fontsize=7,loc='upper center',bbox_to_anchor=(.5,-.04),frameon=False)
ax=fig.add_subplot(gs[0,1]);panel(ax,'b','Contact residues retained')
items=[('4ZQK','A','Human PD-1'),('3BIK','A','Mouse PD-1'),('5XXY','C','Atezolizumab\n(5XXY)'),('5X8L','A','Atezolizumab\n(5X8L A)')]
for y,(pdb,ch,lab) in enumerate(items):
 sub=interfaces[(interfaces.pdb==pdb)&(interfaces.pdl1_label_chain==ch)&(interfaces.cutoff_A==5)];n=len(sub);ax.barh(y,n,color=BLUE if 'PD-1' in lab else TEAL,height=.55);ax.text(n+.6,y,f'{n}/{n}',va='center',fontsize=9)
ax.set_yticks(range(len(items)),[x[2] for x in items]);ax.invert_yaxis();ax.set_xlim(0,34);ax.set_xlabel('Number of PD-L1 contact residues')
save(fig,'figure3_interfaces')

# Figure 4: positional controls are descriptive, not enrichment tests.
fig,axs=plt.subplots(2,1,figsize=(7.1,5.7),gridspec_kw={'height_ratios':[1,1.4]},sharex=True);fig.subplots_adjust(hspace=.45)
w=windows[(windows.pdb=='3BIS')&(windows.chain=='A')]
ax=axs[0];panel(ax,'a','Features removed by every 51-residue window')
ax.step(w.start,w.glycosites_lost,where='mid',color=GOLD,lw=2,label='Glycosylation sites removed');ax.step(w.start,w.disulfides_severed,where='mid',color=TEAL,lw=1.8,label='Disulfides severed');ax.axvline(177,color=RED,ls='--',lw=1.3);ax.text(178,2.58,'Patient start: 177',color=RED,fontsize=8);ax.set_yticks([0,1,2,3]);ax.set_ylabel('Count');ax.set_ylim(-.2,3.6);ax.legend(loc='upper left',frameon=False,fontsize=8)
ax=axs[1];panel(ax,'b','Reference C2 contact loss: 3BIS chain A')
total=float(s[(s.pdb=='3BIS')&(s.label_chain=='A')].C2_edges_5A.iloc[0]);ax.plot(w.start,100*w.C2_lost_edges_5A/total,c=BLUE,lw=2,label='All 56 sequence-defined windows');obs=w[w.observed_window==51];ax.scatter(obs.start,100*obs.C2_lost_edges_5A/total,s=10,c=BLUE);part=w[w.observed_window<51];ax.scatter(part.start,100*part.C2_lost_edges_5A/total,facecolors='white',edgecolors=GRAY,s=24,zorder=4,label='Some linker residues unobserved');pat=w[w.is_patient];ax.scatter(pat.start,100*pat.C2_lost_edges_5A/total,c=RED,s=65,zorder=5,label='Patient deletion');ax.axvline(177,color=RED,ls='--',lw=1.3);ax.set_ylabel('Reference C2 contacts removed (%)');ax.set_xlabel('First deleted canonical residue (window length: 51 residues)');ax.set_xlim(132,189);ax.set_ylim(65,87);ax.legend(loc='lower left',frameon=False,fontsize=8);ax.grid(axis='y',alpha=.2)
save(fig,'figure4_positional_controls')

# Supplement: wild-type confidence and PAE, with conventional colors/bands.
from Bio.PDB import PDBParser
pl=np.array([r['CA'].bfactor for r in PDBParser(QUIET=True).get_structure('af','data/raw/AF-Q9NZQ7-model.pdb')[0]['A'] if 'CA'in r]);pae=np.array(json.load(open('data/raw/AF-Q9NZQ7-pae.json'))[0]['predicted_aligned_error'])
fig,axs=plt.subplots(1,2,figsize=(7.1,3.4),gridspec_kw={'width_ratios':[1.15,1]},layout='constrained')
ax=axs[0];panel(ax,'a','Wild-type local model confidence')
for b,t,col in [(0,50,'#ff7d45'),(50,70,'#ffdb13'),(70,90,'#65cbf3'),(90,100,'#0053d6')]:ax.axhspan(b,t,color=col,alpha=.2)
ax.plot(range(1,291),pl,c='#172935',lw=1.2);ax.axvspan(176.5,227.5,color=RED,alpha=.15);ax.set(xlabel='Canonical protein position',ylabel='Predicted local distance difference test',xlim=(1,290),ylim=(30,101));ax.text(.02,.02,'Shading: deleted interval (177–227)',fontsize=7,transform=ax.transAxes)
ax=axs[1];panel(ax,'b','Predicted aligned error (Å)');im=ax.imshow(pae,origin='lower',vmin=0,vmax=31.75,cmap='Greens_r',extent=(.5,290.5,.5,290.5));ax.set(xlabel='Scored residue',ylabel='Aligned residue');fig.colorbar(im,ax=ax,shrink=.75,label='Å')
for b in [18.5,127.5,132.5,225.5,238.5,259.5]:ax.axvline(b,color=GRAY,lw=.4);ax.axhline(b,color=GRAY,lw=.4)
save(fig,'figureS1_confidence')
print('Saved four main figures and one supplementary figure in PDF, PNG and SVG.')
