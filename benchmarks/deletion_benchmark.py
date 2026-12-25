"""Deletion benchmark for coding exons of 1-51 nt, with and without the splice-site score.

Usage: python deletion_benchmark.py <data dir>
NCBI files that are not in <data dir> yet are downloaded into it (several GB). Writes deletion_benchmark.csv."""
import sys, os, re, gzip, urllib.request, collections, time
from concurrent.futures import ThreadPoolExecutor
import numpy as np, pandas as pd
sys.path.insert(0,os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from mexverify.gff import read_cds, primary_transcripts
from mexverify.discover import genome_check
from mexverify.seqio import translate, revcomp, read_fasta
from mexverify import splice
if len(sys.argv)!=2: sys.exit(__doc__)
C=os.path.join(sys.argv[1],''); os.makedirs(C,exist_ok=True); B='https://ftp.ncbi.nlm.nih.gov/genomes/all/'
def base(a): n=a[4:13]; return f"{B}{a[:3]}/{n[:3]}/{n[3:6]}/{n[6:9]}/{a}/"
def fetch(u,d):
    if not os.path.exists(d): urllib.request.urlretrieve(u,d+'.part'); os.replace(d+'.part',d)
    return d
H='GCF_000001405.40_GRCh38.p14'; AT='GCF_000001735.4_TAIR10.1'; CH='GCF_016699485.2_bGalGal1.mat.broiler.GRCg7b'; ZF='GCF_000002035.6_GRCz11'; PT='GCF_000002775.5_P.trichocarpa_v4.1'; FL='GCF_000001215.4_Release_6_plus_ISO1_MT'; DV='GCF_030788295.1_Dvir_AGI_RSII-ME'; AE='GCF_002204515.2_AaegL5.0'
HC={'chr1':'NC_000001.11','chr2':'NC_000002.12','chr3':'NC_000003.12','chr11':'NC_000011.10','chr17':'NC_000017.11','chr19':'NC_000019.10'}
t0=time.time()
jobs=[(base(H)+H+f'_assembly_structure/Primary_Assembly/assembled_chromosomes/FASTA/{c}.fna.gz',C+H+f'.{c}.fna.gz') for c in HC]
jobs+=[(base(a)+a+'_protein.faa.gz',C+a+'.faa.gz') for a in (CH,ZF,PT,DV,AE)]+[(base(a)+a+'_genomic.gff.gz',C+a+'.gff.gz') for a in (H,AT,CH,ZF,PT,FL,DV,AE)]+[(base(a)+a+'_genomic.fna.gz',C+a+'.fna.gz') for a in (AT,FL)]
with ThreadPoolExecutor(4) as ex: list(ex.map(lambda x:fetch(*x),jobs))
print('downloaded',round(time.time()-t0),flush=True)
def partner_exons(a):
    """internal coding exons of every transcript with their peptide and 10-residue flanks, from CDS lines + protein FASTA"""
    prot=read_fasta(C+a+'.faa.gz'); seg=collections.defaultdict(set); st={}
    for l in gzip.open(C+a+'.gff.gz','rt'):
        if '\tCDS\t' not in l: continue
        f=l.rstrip('\n').split('\t'); m=re.search(r'protein_id=([^;]+)',f[8])
        if m: seg[m.group(1)].add((int(f[3]),int(f[4]))); st[m.group(1)]=f[6]
    d=collections.defaultdict(set)
    for p,s in seg.items():
        q=prot.get(p); s=sorted(s,reverse=st[p]=='-')
        if not q or abs(sum(e-b+1 for b,e in s)-3*len(q)-3)>3: continue
        cum=0
        for i,(b,e) in enumerate(s):
            L=e-b+1
            if 0<i<len(s)-1 and L<=51:
                x,y=cum//3,(cum+L-1)//3+1
                if x>=10 and y+10<=len(q): d[(L,cum%3)].add((q[x-10:x],q[x:y],q[y:y+10]))
            cum+=L
    return {k:sorted(v) for k,v in d.items()}
def enc(s): return np.frombuffer(s.encode(),dtype='S1')
rows=[]
def bench(name,gffp,G,train_ch,partners):
    cds=read_cds(gffp); model=splice.train({t:r for t,r in cds.items() if r['chrom'] in train_ch},{c:G[c] for c in train_ch})
    P={}
    for pn,a in partners:
        d=partner_exons(a); P[pn]={k:(v,np.array([list(l+m+r) for l,m,r in v])) for k,v in d.items()}
    done=set()
    for t in sorted(primary_transcripts(cds)):
        r=cds[t]; ch=r['chrom']
        if ch not in G or ch in train_ch: continue
        seg=r['segs']; q=G[ch]; lo=min(s for s,_ in seg)-100; hi=max(e for _,e in seg)+100
        if not any(e-s+1<=51 for s,e in seg[1:-1]) or lo<1: continue
        nt=''.join(q[s-1:e] for s,e in sorted(seg)); nt=nt if r['strand']=='+' else revcomp(nt); prot=translate(nt).rstrip('*')
        if '*' in prot or len(prot)<30: continue
        cum=0
        for i,(s,e) in enumerate(seg):
            L=e-s+1
            if 0<i<len(seg)-1 and L<=51 and (ch,s,e) not in done:
                done.add((ch,s,e)); x,y=cum//3,(cum+L-1)//3+1
                if x>=10 and y+10<=len(prot):
                    ctx=np.array(list(prot[x-10:y+10])); reg=q[lo-1:hi]
                    sh=[(a-lo+1,b-lo+1) for j,(a,b) in enumerate(seg) if j!=i]; S,E=s-lo+1,e-lo+1
                    cut=reg[:S-1]+reg[E:]; sh2=[(a-(L if a>E else 0),b-(L if a>E else 0)) for a,b in sh]
                    span=abs(seg[i+1][0]-seg[i-1][1])-1 if r['strand']=='+' else abs(seg[i-1][0]-seg[i+1][1])-1
                    for pn in P:
                        if (L,cum%3) not in P[pn]: continue
                        lst,M=P[pn][(L,cum%3)]; sim=(M==ctx).mean(1); k=int(sim.argmax())
                        if sim[k]<0.55: continue
                        cons=lst[k][1]; o=dict(species=name,partner=pn,gene=r['gene'],chrom=ch,start=s,end=e,strand=r['strand'],exon_nt=L,span=span,peptide_identity=round(float(np.mean([u==v for u,v in zip(cons,prot[x:y])])),2))
                        cand=dict(transcript=t,exon_nt=L,junction_aa=cum//3+1,consensus=cons)
                        for lab,mod in (('v1',None),('splice',model)):
                            v=genome_check(cand,{t:dict(segs=sh,strand=r['strand'],chrom='g')},{'g':reg},splice=mod)
                            called=v['verdict']=='missing_exon_in_genome'
                            o[lab+'_deleted']='correct' if called and v['g_start']==S and v['g_end']==E else 'wrong_place' if called else 'not_found'
                            z=genome_check(cand,{t:dict(segs=sh2,strand=r['strand'],chrom='g')},{'g':cut},splice=mod)
                            o[lab+'_absent']='false_call' if z['verdict']=='missing_exon_in_genome' else 'no_call'
                        rows.append(o)
            cum+=L
    print(name,'cutoff',round(model.cutoff,2),'exons',len(done),'tested',sum(x['species']==name for x in rows),round(time.time()-t0),'s',flush=True)
G={}
for c,n in HC.items(): G[n]=read_fasta(C+H+f'.{c}.fna.gz')[n]
bench('Human',C+H+'.gff.gz',G,[HC['chr2']],[('chicken',CH),('zebrafish',ZF)]); del G
G={k:v for k,v in read_fasta(C+AT+'.fna.gz').items() if k in ('NC_003070.9','NC_003071.7','NC_003074.8','NC_003075.7','NC_003076.8')}
bench('Arabidopsis',C+AT+'.gff.gz',G,['NC_003070.9'],[('poplar',PT)])
ARMS=['NT_033779.5','NT_033778.4','NT_037436.4','NT_033777.3','NC_004354.4']
G={k:v for k,v in read_fasta(C+FL+'.fna.gz').items() if k in ARMS}; assert len(G)==5
bench('Fruit fly',C+FL+'.gff.gz',G,ARMS[:2],[('D. virilis',DV),('mosquito',AE)])
D=pd.DataFrame(rows); D.to_csv('deletion_benchmark.csv',index=False)
D['e']=pd.cut(D.exon_nt,[0,8,15,30,51],labels=['<=8','9-15','16-30','31-51']); D['s']=pd.cut(D.span,[0,2000,10000,1e9],labels=['<2kb','2-10kb','>10kb'])
def summ(g): 
    n=len(g); return pd.Series(dict(n=n,**{f'{l}_{k}':round(100*(g[f'{l}_{c}']==v).mean(),1) for l in('v1','splice') for k,c,v in(('recovered','deleted','correct'),('wrong','deleted','wrong_place'),('false','absent','false_call'))}))
pd.set_option('display.width',220); pd.set_option('display.max_columns',30)
print(D.groupby(['species','partner']).apply(summ,include_groups=False)); print(D.groupby(['species','e'],observed=True).apply(summ,include_groups=False)); print(D.groupby(['species','e','s'],observed=True).apply(summ,include_groups=False).to_string())
