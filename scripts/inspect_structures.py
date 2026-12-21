import json
from pathlib import Path
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.Align import PairwiseAligner
seq=json.load(open('data/raw/uniprot_Q9NZQ7.json'))['sequence']['value']
a=PairwiseAligner();a.mode="local";a.match_score=2;a.mismatch_score=-1;a.open_gap_score=-6;a.extend_gap_score=-.3
for p in Path('data/raw').glob('*.cif'):
 d=MMCIF2Dict(str(p));print('\n',p.stem,d.get('_struct.title'),d.get('_refine.ls_d_res_high'))
 for eid,s,chains in zip(d.get('_entity_poly.entity_id',[]),d.get('_entity_poly.pdbx_seq_one_letter_code_can',[]),d.get('_entity_poly.pdbx_strand_id',[])):
  s=''.join(s.split());al=a.align(seq,s)[0];n=0;ident=0;mp={}
  for (b,e),(c,f) in zip(*al.aligned):
   for i,j in zip(range(b,e),range(c,f)):n+=1;ident+=seq[i]==s[j];mp[j+1]=i+1
  print('entity',eid,'chains',chains,'len',len(s),'ident',round(ident/n,3),'range',min(mp.values()),max(mp.values()),'mismatches',[(mp[i+1],seq[mp[i+1]-1],s[i]) for i in range(len(s)) if i+1 in mp and seq[mp[i+1]-1]!=s[i]][:12])
