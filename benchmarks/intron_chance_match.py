"""How often an intron holds a chance match to a short exon: AG...GT sites of the right length and similar peptide.

Usage: python intron_chance_match.py <data dir>
NCBI files that are not in <data dir> yet are downloaded into it."""
import sys, os, re, gzip, urllib.request, random, collections, csv, time
import numpy as np, pandas as pd
sys.path.insert(0,os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from mexverify.gff import read_cds, primary_transcripts
from mexverify.discover import genome_check, _sim
from mexverify.seqio import translate, revcomp
if len(sys.argv)!=2: sys.exit(__doc__)
C=os.path.join(sys.argv[1],''); os.makedirs(C,exist_ok=True)
B='https://ftp.ncbi.nlm.nih.gov/genomes/all/'
SP=[('Human','animal','GCF_000001405.40_GRCh38.p14','chr1','NC_000001.11'),
    ('Chicken','animal','GCF_016699485.2_bGalGal1.mat.broiler.GRCg7b','chr1','NC_052532.1'),
    ('Zebrafish','animal','GCF_000002035.6_GRCz11','chr1','NC_007112.7'),
    ('Fruit fly','animal','GCF_000001215.4_Release_6_plus_ISO1_MT',None,None),
    ('Maize','plant','GCF_902167145.1_Zm-B73-REFERENCE-NAM-5.0','chr1','NC_050096.1'),
    ('Arabidopsis','plant','GCF_000001735.4_TAIR10.1',None,None)]
def fetch(url,dst):
    if not os.path.exists(dst):
        urllib.request.urlretrieve(url,dst+'.part'); os.replace(dst+'.part',dst)
    return dst
def base(a): n=a[4:13]; return f"{B}{a[:3]}/{n[:3]}/{n[3:6]}/{n[6:9]}/{a}/"
def fasta(p):
    d={};k=None
    with gzip.open(p,'rt') as f:
        for l in f:
            if l[0]=='>': k=l[1:].split()[0]; d[k]=[]
            else: d[k].append(l.strip().upper())
    return {k:''.join(v) for k,v in d.items()}
LS=[9,15,24,30,45]
BINS=[0,500,2000,10000,50000,10**9]; BL=['<0.5 kb','0.5-2 kb','2-10 kb','10-50 kb','>50 kb']
rng=random.Random(1); summ=[]; rates=[]; raw=[]; ver=[0,0]
def hits(cons,L,intr,up,down,flank=20):
    out=[]
    for m in re.finditer("(?=AG([ACGT]{%d})GT)"%L,intr):
        s=m.start()+2
        if s<flank or len(intr)-(s+L)<flank: continue
        nt=up+m.group(1); aa=translate(nt+down[:(3-len(nt)%3)%3])
        if '*' in aa: continue
        sc=_sim(aa,cons)
        if sc>=0.5: out.append((sc,s))
    return out
IDX={c:i for i,c in enumerate('ACGT')}
def pwm(seqs):
    m=np.ones((len(seqs[0]),4))
    for s in seqs:
        for i,c in enumerate(s):
            if c in IDX: m[i,IDX[c]]+=1
    m/=m.sum(1,keepdims=True); return np.log2(m/0.25)
sc_=lambda M,s: sum(M[i,IDX[c]] if c in IDX else 0 for i,c in enumerate(s))
for name,kd,a,chrf,ch in SP:
    t0=time.time()
    gz=fetch(base(a)+a+'_genomic.gff.gz',C+a+'.gff.gz')
    if chrf: fa=fetch(base(a)+a+f'_assembly_structure/Primary_Assembly/assembled_chromosomes/FASTA/{chrf}.fna.gz',C+a+'.'+chrf+'.fna.gz')
    else: fa=fetch(base(a)+a+'_genomic.fna.gz',C+a+'.fna.gz')
    G=fasta(fa); G={k:v for k,v in G.items() if k.startswith('NC_') or k in ('NT_033779.5','NT_033778.4','NT_037436.4','NT_033777.3')}
    if chrf: assert list(G)==[ch],list(G)
    tmp=C+a+'.sub.gff'
    with gzip.open(gz,'rt') as f, open(tmp,'w') as w:
        for l in f:
            if l[0]=='#' or l.split('\t',1)[0] in G: w.write(l)
    cds=read_cds(tmp); prim=primary_transcripts(cds)
    allseg=collections.defaultdict(set)
    for r in cds.values():
        for s in r['segs']: allseg[r['chrom']].add(tuple(s))
    st={k:np.array(sorted(v)) for k,v in allseg.items()}
    introns=[]; shorts=[]; pool=collections.defaultdict(list); acc=[];don=[]; exsig=[]
    for t in sorted(prim):
        r=cds[t]; seg=r['segs']; q=G[r['chrom']]; cum=0; n=len(seg)
        nt=''.join(q[s-1:e] for s,e in sorted(seg)); nt=nt if r['strand']=='+' else revcomp(nt); prot=translate(nt).rstrip('*')
        if len(prot)<30 or '*' in prot: continue
        for i,(s,e) in enumerate(seg):
            L=e-s+1
            def sig(s,e):
                if r['strand']=='+': return q[s-21:s+2], q[e-3:e+6]
                return revcomp(q[e-3:e+20]), revcomp(q[s-7:s+2])
            if 0<i<n-1:
                A,D=sig(s,e)
                if len(A)==23 and len(D)==9:
                    if hash_(t)%2 if False else (len(acc)<20000 and L>51): acc.append(A); don.append(D)
                    if L<=51: exsig.append((A,D))
                if L<=51:
                    P,N=seg[i-1],seg[i+1]
                    i1=(s-P[1]-1) if r['strand']=='+' else (P[0]-e-1); i2=(N[0]-e-1) if r['strand']=='+' else (s-N[1]-1)
                    if i1>0 and i2>0: shorts.append((L,i1,i2,i1+i2+L))
                    ph=cum%3; pep=prot[cum//3:(cum+L-1)//3+1]
                    if L in LS: pool[(L,ph)].append((t,pep))
            cum+=L
            if i<n-1:
                N=seg[i+1]; lo,hi=(e+1,N[0]-1) if r['strand']=='+' else (N[1]+1,s-1)
                if hi-lo+1<60: continue
                arr=st[r['chrom']]; j=np.searchsorted(arr[:,0],lo); 
                if j<len(arr) and arr[j,0]<=hi: continue   # an annotated CDS exon starts inside this intron
                introns.append((t,i,cum,lo,hi))
    M_a,M_d=pwm(acc),pwm(don)
    ca=np.array([sc_(M_a,x) for x,_ in exsig]); cd=np.array([sc_(M_d,y) for _,y in exsig]); thr=np.percentile(ca+cd,5)
    il=np.array([x[4]-x[3]+1 for x in introns]); sp=pd.DataFrame(shorts,columns=['L','i1','i2','search'])
    summ.append(dict(species=name,kingdom=kd,region=chrf or 'whole genome',introns=len(il),intron_median=int(np.median(il)),intron_p90=int(np.percentile(il,90)),
        short_exons=len(sp),search_median=int(sp.search.median()),search_p90=int(sp.search.quantile(.9)),search_over10kb_pct=round(100*(sp.search>10000).mean(),1)))
    # stratified sample: up to 400 introns per length bin, same introns for all exon lengths
    by=collections.defaultdict(list)
    for x in introns: by[np.searchsorted(BINS,x[4]-x[3]+1,side='right')-1].append(x)
    for b in sorted(by):
        S=rng.sample(by[b],min(400,len(by[b])))
        if len(S)<30: continue
        for L in LS:
            k=kf=nn=0
            for t,i,cum,lo,hi in S:
                pl=[p for p in pool[(L,cum%3)] if p[0]!=t]
                if len(pl)<3: continue
                cons=rng.choice(pl)[1]; r=cds[t]; seg=r['segs']; q=G[r['chrom']]
                if r['strand']=='+':
                    intr=q[lo-1:hi]; up=q[seg[i][1]-(cum%3):seg[i][1]]; down=q[seg[i+1][0]-1:seg[i+1][0]+2]; ctx=q[lo-1-30:hi+30]
                else:
                    intr=revcomp(q[lo-1:hi]); up=revcomp(q[seg[i][0]-1:seg[i][0]-1+cum%3]); down=revcomp(q[seg[i+1][1]-3:seg[i+1][1]]); ctx=revcomp(q[lo-1-30:hi+30])
                H=hits(cons,L,intr,up,down); nn+=1; k+=bool(H)
                keep=[h for h in H if sc_(M_a,ctx[30+h[1]-20:30+h[1]+3])+sc_(M_d,ctx[30+h[1]+L-3:30+h[1]+L+6])>=thr]; kf+=bool(keep)
                if ver[0]<600:
                    st2={t:dict(segs=seg,strand=r['strand'],chrom=r['chrom'])}
                    v=genome_check(dict(transcript=t,exon_nt=L,junction_aa=cum//3+1,consensus=cons),st2,G)
                    ver[0]+=1; ver[1]+=((v['verdict']=='missing_exon_in_genome')==bool(H))
            if nn: rates.append(dict(species=name,kingdom=kd,intron_bin=BL[b],exon_nt=L,introns_tested=nn,chance_hits=k,chance_pct=round(100*k/nn,1),after_splice_score=kf,after_splice_score_pct=round(100*kf/nn,1)))
    print(name,round(time.time()-t0),'s',summ[-1],flush=True); del G,cds
print('agreement with genome_check',ver)
S=pd.DataFrame(summ); R=pd.DataFrame(rates); S.to_csv('intron_length_by_species.csv',index=False); R.to_csv('intron_chance_match_rate.csv',index=False)
print(S.to_string()); 
print(R.pivot_table(index=['species','intron_bin'],columns='exon_nt',values='chance_pct',sort=False).to_string())
print(R.pivot_table(index=['species','intron_bin'],columns='exon_nt',values='after_splice_score_pct',sort=False).to_string())
