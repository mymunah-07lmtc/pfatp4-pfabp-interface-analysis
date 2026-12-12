import numpy as np, csv, copy
from Bio import SeqIO
from Bio.PDB import MMCIFParser, NeighborSearch
from Bio.PDB.SASA import ShrakeRupley
from Bio.Data.IUPACData import protein_letters_3to1 as t31
from pyfamsa import Aligner, Sequence
from scipy.stats import mannwhitneyu

AA='ACDEFGHIKLMNPQRSTVWY'
bg=np.array([.074,.025,.054,.054,.047,.074,.026,.068,.058,.099,.025,.045,.039,.034,.052,.057,.051,.073,.013,.032]); bg/=bg.sum()
MAXACC={'A':106,'R':248,'N':157,'D':163,'C':135,'Q':198,'E':194,'G':84,'H':184,'I':169,'L':164,'K':205,'M':188,'F':197,'P':136,'S':130,'T':142,'W':227,'Y':222,'V':142}  # Sander & Rost 1994

def align(path):
    recs=list(SeqIO.parse(path,'fasta'))
    seqs=[Sequence(r.id.encode(),str(r.seq).encode()) for r in recs]
    msa=Aligner(guide_tree='upgma').align(seqs)
    d={s.id.decode():s.sequence.decode() for s in msa}
    return [(r.id,d[r.id]) for r in recs]

def colstats(col):
    aa=[c for c in col if c in AA]; gap=1-len(aa)/len(col)
    if len(aa)<4: return gap,np.nan,np.nan,np.nan
    cnt=np.array([aa.count(a) for a in AA],float); p=cnt/cnt.sum()
    ident=cnt.max()/len(aa)
    nz=p[p>0]; H=-(nz*np.log2(nz)).sum(); ce=1-H/np.log2(20)
    pa=0.99*p+0.01*bg; m=0.5*(pa+bg)
    jsd=0.5*(pa*np.log2(pa/m)).sum()+0.5*(bg*np.log2(bg/m)).sum()
    return gap,ident,ce,jsd

st=MMCIFParser(QUIET=True).get_structure('x','/mnt/user-data/uploads/9N10.cif'); m=st[0]
sr=ShrakeRupley()
def resdict(struct):
    sr.compute(struct,level='R'); return {(c.id,r.id[1]):r.sasa for c in struct[0] for r in c if r.id[0]==' '}
cx=resdict(st)
sa=copy.deepcopy(st); sa[0].detach_child('B'); fa=resdict(sa)
sb=copy.deepcopy(st); sb[0].detach_child('A'); fb=resdict(sb)
heavy=lambda ch:[a for r in ch if r.id[0]==' ' for a in r if a.element!='H']
ns=NeighborSearch(heavy(m['B']))
iface={'A':set(),'B':set()}
for a in heavy(m['A']):
    for b in ns.search(a.coord,4.0):
        iface['A'].add(a.get_parent().id[1]); iface['B'].add(b.get_parent().id[1])

out={}
rows_all=[]
for chain,fa_,name in (('A','PfATP4_orthologs.fasta','PfATP4'),('B','PfABP_orthologs.fasta','PfABP')):
    aln=align(fa_); ref=aln[0][1]
    assert aln[0][0].startswith('Pf3D7')
    cols=[[s[i] for _,s in aln] for i in range(len(ref))]
    stats=[colstats(c) for c in cols]
    # map Pf3D7 residue number -> alignment column
    pos2col={}; k=0
    for i,ch in enumerate(ref):
        if ch!='-': k+=1; pos2col[k]=i
    # check numbering vs structure
    ch=m[chain]; mism=0
    seq=str(next(r for r in SeqIO.parse(fa_,'fasta')).seq)
    for r in ch:
        if r.id[0]!=' ': continue
        if t31.get(r.resname.capitalize(),'X')!=seq[r.id[1]-1]: mism+=1
    print(name,'alignment cols',len(ref),'numbering mismatches vs structure:',mism)
    # monomer rSASA
    mono=fa if chain=='A' else fb
    rows=[]
    for r in ch:
        if r.id[0]!=' ': continue
        i=r.id[1]; c=pos2col[i]; gap,ident,ce,jsd=stats[c]
        rsa=mono[(chain,i)]/MAXACC[t31[r.resname.capitalize()]]
        cls='interface' if i in iface[chain] else ('surface' if rsa>=0.25 else 'core')
        rows.append(dict(protein=name,resi=i,resn=t31[r.resname.capitalize()],col=c+1,gap_frac=round(gap,2),identity=ident,entropy_cons=ce,jsd=jsd,rsa_monomer=round(rsa,2),cls=cls,
                         column=''.join(cols[c])))
    rows_all+=rows
    out[name]=(rows,aln)
    # summaries
    def vals(cl,key): return np.array([r[key] for r in rows if r['cls']==cl and not np.isnan(r[key])])
    print(f'\n== {name}: modeled residues {len(rows)}; interface {sum(r["cls"]=="interface" for r in rows)}, other surface {sum(r["cls"]=="surface" for r in rows)}, core {sum(r["cls"]=="core" for r in rows)}')
    for key in ('identity','jsd'):
        print(' ',key,'median  interface %.2f | other surface %.2f | core %.2f'%tuple(np.median(vals(c,key)) for c in ('interface','surface','core')))
        for other in ('surface','core'):
            u=mannwhitneyu(vals('interface',key),vals(other,key),alternative='greater')
            print(f'    interface > {other}: MWU p={u.pvalue:.3g}')
    nid=sum(r['identity']==1.0 for r in rows if r['cls']=='interface'); print('  invariant (100% identity) interface residues:',nid,'/',sum(r['cls']=='interface' for r in rows),
        '| other surface:',sum(r['identity']==1.0 for r in rows if r['cls']=='surface'),'/',sum(r['cls']=='surface' for r in rows))
    # permutation-ish: bootstrap difference in fraction invariant
    rng=np.random.default_rng(1)
    pool=np.array([r['identity']==1.0 for r in rows if r['cls'] in('interface','surface')])
    ni=sum(r['cls']=='interface' for r in rows); obs=np.mean([r['identity']==1.0 for r in rows if r['cls']=='interface'])
    perm=[rng.choice(pool,ni,replace=False).mean() for _ in range(20000)]
    print('  permutation p (interface fraction invariant >= observed vs all surface+interface): %.4f'%((np.sum(np.array(perm)>=obs)+1)/20001))
    # top conserved interface residues
    ifr=[r for r in rows if r['cls']=='interface']
    ifr.sort(key=lambda r:(-(r['identity'] if not np.isnan(r['identity']) else 0),-(r['jsd'] if not np.isnan(r['jsd']) else 0)))
    print('  interface residues, identity/ jsd :'); print('  ',[(f"{r['resn']}{r['resi']}",round(r['identity'],2),round(r['jsd'],2)) for r in ifr])
    with open(f'{name}_alignment.fasta','w') as f:
        for i,s in aln: f.write(f'>{i}\n{s}\n')
with open('interface_conservation.csv','w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(rows_all[0].keys())); w.writeheader()
    for r in rows_all:
        r=dict(r); 
        for k in ('identity','entropy_cons','jsd'): r[k]='' if np.isnan(r[k]) else round(r[k],3)
        w.writerow(r)
