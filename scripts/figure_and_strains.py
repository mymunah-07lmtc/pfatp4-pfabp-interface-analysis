import csv, numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from Bio import SeqIO, Align
R=list(csv.DictReader(open('interface_conservation.csv')))
for r in R:
    r['resi']=int(r['resi']); r['identity']=float(r['identity']) if r['identity'] else np.nan
# ---- strain variation among P. falciparum
recs={r.id:str(r.seq) for r in SeqIO.parse('/mnt/user-data/uploads/GenesByOrthologs.fasta','fasta')}
pf=lambda i:i.startswith('Pf') or i.startswith('PF3D7')
ids=[i for i in recs if pf(i)]
atp4=[i for i in ids if len(recs[i])==1264]; abp=[i for i in ids if len(recs[i]) in (183,176)]
print('Pf strains: ATP4',len(atp4),' ABP',len(abp))
ref4=recs['PF3D7_1211900.1']; ref_b=recs['PF3D7_1315500.1']
iface={'PfATP4':{r['resi'] for r in R if r['protein']=='PfATP4' and r['cls']=='interface'},'PfABP':{r['resi'] for r in R if r['protein']=='PfABP' and r['cls']=='interface'}}
al=Align.PairwiseAligner(); al.mode='global'; al.open_gap_score=-10; al.extend_gap_score=-0.5
from Bio.Align import substitution_matrices; al.substitution_matrix=substitution_matrices.load('BLOSUM62')
var={'PfATP4':{},'PfABP':{}}
for i in atp4:
    for p,(a,b) in enumerate(zip(ref4,recs[i]),1):
        if a!=b: var['PfATP4'].setdefault(p,[]).append((i,a,b))
for i in abp:
    s=recs[i]
    if s==ref_b: continue
    aln=al.align(ref_b,s)[0]; q=aln.aligned
    # map ref positions
    refpos={}; 
    for (rs,re_),(ss,se) in zip(*q):
        for k in range(re_-rs): refpos[rs+k+1]=s[ss+k]
    for p in range(1,len(ref_b)+1):
        b=refpos.get(p,'-')
        if b!=ref_b[p-1]: var['PfABP'].setdefault(p,[]).append((i,ref_b[p-1],b))
for p in var:
    print(p,'variable positions among Pf strains:',len(var[p]),'| in interface:',sorted(set(var[p])&iface[p]))
    print('   all:',{k:sorted({x[2] for x in v}) for k,v in sorted(var[p].items())} if len(var[p])<40 else f'{len(var[p])} positions')
# ---- resistance table
import numpy as np
from Bio.PDB import MMCIFParser
m=MMCIFParser(QUIET=True).get_structure('x','/mnt/user-data/uploads/9N10.cif')[0]
Bat=[a for r in m['B'] if r.id[0]==' ' for a in r]
rows=[]
for res,lab in ((211,'A211'),(412,'P412T'),(172,'Q172K/H'),(223,'G223R'),(178,'V178I'),(358,'G358'),(353,'A353E')):
    r=m['A'][res]; d=min(np.linalg.norm(a.coord-b.coord) for a in r for b in Bat)
    rows.append((lab,res,r.resname,round(float(d),1)))
with open('resistance_site_distances.csv','w',newline='') as f:
    w=csv.writer(f); w.writerow(['site','pfatp4_resi','resn','min_heavy_atom_dist_to_PfABP_A']); w.writerows(rows)
# ---- figure
inv,var_c,oth='#1f6f8b','#e0a030','#999999'
fig=plt.figure(figsize=(12,8.5)); gs=fig.add_gridspec(2,2,height_ratios=[1,1],hspace=0.55,wspace=0.28)
def bars(ax,prot,title,mark):
    rr=sorted([r for r in R if r['protein']==prot and r['cls']=='interface'],key=lambda r:r['resi'])
    x=np.arange(len(rr)); c=[inv if r['identity']==1 else var_c for r in rr]
    ax.bar(x,[r['identity'] for r in rr],color=c)
    ax.set_xticks(x); ax.set_xticklabels([f"{r['resn']}{r['resi']}" for r in rr],rotation=90,fontsize=7)
    for i,r in enumerate(rr):
        if f"{r['resn']}{r['resi']}" in mark: ax.text(i,1.02,'*',ha='center',fontsize=14,fontweight='bold')
    ax.set_ylim(0,1.25); ax.set_yticks([0,.2,.4,.6,.8,1.0]); ax.set_ylabel('Identity across 6 species'); ax.set_title(title,fontsize=10,loc='left')
    for s in ('top','right'): ax.spines[s].set_visible(False)
ax=fig.add_subplot(gs[0,0]); bars(ax,'PfATP4','A  PfATP4 interface residues (n=31)',{'W1089'})
ax=fig.add_subplot(gs[0,1]); bars(ax,'PfABP','B  PfABP interface residues (n=26)',{'Y183'})
from matplotlib.patches import Patch
ax.legend(handles=[Patch(color=inv,label='invariant'),Patch(color=var_c,label='variable')],frameon=False,fontsize=8,loc='upper left',ncol=2)
# panel C
ax=fig.add_subplot(gs[1,0])
def frac(p,c):
    s=[r for r in R if r['protein']==p and r['cls']==c]; return 100*sum(r['identity']==1 for r in s)/len(s),sum(r['identity']==1 for r in s),len(s)
w=0.25; cols={'interface':inv,'surface':oth,'core':'#6b4c9a'}
for j,c in enumerate(['interface','surface','core']):
    for k,p in enumerate(['PfATP4','PfABP']):
        v,a,b=frac(p,c); ax.bar(k+(j-1)*w,v,w,color=cols[c],label=('other surface' if c=='surface' else c) if k==0 else None)
        ax.text(k+(j-1)*w,v+1.5,f'{a}/{b}',ha='center',fontsize=7)
ax.set_xticks([0,1]); ax.set_xticklabels(['PfATP4','PfABP']); ax.set_ylabel('% residues invariant'); ax.set_ylim(0,100)
ax.set_title('C  Interface vs other surface vs core',fontsize=10,loc='left'); ax.legend(frameon=False,fontsize=8)
for s in ('top','right'): ax.spines[s].set_visible(False)
# panel D resistance distances
ax=fig.add_subplot(gs[1,1])
lab=[r[0] for r in rows][::-1]; d=[r[3] for r in rows][::-1]
ax.barh(lab,d,color='#c0504d'); 
for i,v in enumerate(d): ax.text(v+0.5,i,f'{v}',va='center',fontsize=8)
ax.axvline(4,color='k',ls='--',lw=0.8); ax.text(4.5,len(d)-0.45,'4 Å contact cutoff',fontsize=7)
ax.set_xlim(0,34); ax.set_xlabel('Nearest distance to PfABP (Å)'); ax.set_title('D  Resistance sites are not at the interface',fontsize=10,loc='left')
for s in ('top','right'): ax.spines[s].set_visible(False)
fig.suptitle('9N10 PfATP4–PfABP interface: conservation and distance from resistance sites',fontsize=11,y=0.98)
fig.text(0.01,0.01,'* W1089–Y183 aromatic contact. Cryo-EM 3.8 Å; PfABP residues 105–183 modeled. Identity from 6 Plasmodium species (FAMSA alignment).',fontsize=7)
fig.savefig('Figure1.png',dpi=200,bbox_inches='tight'); fig.savefig('Figure1.pdf',bbox_inches='tight')
print(rows)
