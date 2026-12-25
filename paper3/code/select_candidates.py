#!/usr/bin/env python3
"""Lists the candidate and comparison exons of one species and their 32-nt junction windows.

usage: python select_candidates.py "Cucumis sativus" GCF_000004075.3 GCA_000004075.3 FOLDER OUT COUNTER

FOLDER   the files of both assemblies as NCBI names them (addresses and MD5 sums: data/main/ncbi_files.csv):
         GCF_*_genomic.fna.gz, GCF_*_genomic.gff.gz, GCF_*_rna.fna.gz, GCF_*_assembly_report.txt, GCA_*_genomic.gff.gz
OUT      folder for <species>_exons.csv, <species>_windows.tsv and <species>.stats.json
COUNTER  the compiled count_junctions.c

This is the code of the main analysis; only the folder names were turned into arguments. The ids of the exons and the
random draw (seed 20261223) are the same as in the paper. "candidate": RefSeq has the coding exon and no RefSeq coding
sequence skips it; the community annotation has no coding exon with these coordinates, and one of its introns joins
the two neighbouring exons. "shared": both annotations have the exon. "refseq_skips": RefSeq itself also skips it.
"""
import gzip,re,collections,random,subprocess,glob,os,json,sys
import pandas as pd
def one(pat): 
    g=glob.glob(pat); assert len(g)==1,(pat,g); return g[0]
def chains(p,feat,ren=None):
    c=collections.defaultdict(set); gene={}
    for l in gzip.open(p,'rt'):
        if '\t'+feat+'\t' not in l: continue
        f=l.rstrip('\n').split('\t'); at=dict(x.split('=',1) for x in f[8].split(';') if '=' in x)
        k=(at.get('Parent') or at.get('ID'),ren.get(f[0],f[0]) if ren else f[0],f[6]); c[k].add((int(f[3]),int(f[4]))); gene[k]=(at.get('gene',''),at.get('product','').replace('%2C',','))
    return {k:sorted(v) for k,v in c.items()},gene
def ham(a,b): return sum(p!=q for p,q in zip(a,b))
def lenbin(n): return 'short' if n<=51 else 'long'
def run(sp,ga_ref,ga_gb,REF,O,COUNTER):
    REF=os.path.join(REF,''); os.makedirs(O,exist_ok=True); O=os.path.join(O,''); tag=sp.replace(' ','_'); done=O+tag+'.stats.json'
    gr=one(REF+ga_ref+'_*_genomic.gff.gz'); gg=one(REF+ga_gb+'_*_genomic.gff.gz'); genome=one(REF+ga_ref+'_*_genomic.fna.gz'); rna=one(REF+ga_ref+'_*_rna.fna.gz'); ren={}
    for l in open(one(REF+ga_ref+'_*_assembly_report.txt')):
        if l[0]!='#': f=l.rstrip().split('\t'); ren[f[4]]=f[6]
    R,ri=chains(gr,'CDS'); EX,_=chains(gr,'exon'); G_,_=chains(gg,'CDS',ren); st={'species':sp,'refseq_tx':len(R),'community_tx':len(G_)}
    seqs={k[1] for k in R}; st['community_tx_on_refseq_seqs_pct']=round(100*sum(k[1] in seqs for k in G_)/len(G_),1)
    ex=set(); intr=set()
    for (_,s,t),e in G_.items(): ex.update((s,t)+q for q in e); intr.update((s,t,e[i][1],e[i+1][0]) for i in range(len(e)-1))
    byx=collections.defaultdict(dict); skip=set()
    for k,e in R.items():
        s,t=k[1:]
        for i in range(1,len(e)-1):
            if e[i][1]-e[i][0]<200: byx[(s,t)+e[i]].setdefault((e[i-1][1],e[i+1][0]),k)
        skip.update((s,t,e[i][1],e[i+1][0]) for i in range(len(e)-1))
    pool=collections.defaultdict(list)
    for x,fl in byx.items():
        rs=any((x[0],x[1])+z in skip for z in fl); cl=[z for z in fl if (x[0],x[1])+z in intr]; b=lenbin(x[3]-x[2]+1); z0=sorted(fl)[0]
        if rs: pool['refseq_skips',b].append((x,[z for z in sorted(fl) if (x[0],x[1])+z in skip][0],None))
        elif x in ex: pool['shared',b].append((x,z0,None))
        elif cl: pool['candidate',b].append((x,min(cl,key=lambda z:z[1]-z[0]),None))
        st[f'refseq_{b}']=st.get(f'refseq_{b}',0)+1
    for (k,b),v in pool.items(): st[f'{k}_{b}_raw']=len(v)
    rnd=random.Random(20261223); cap={'shared':1300,'refseq_skips':700}
    sel=[(k,b,x,z,byx[x][z]) for (k,b),v in sorted(pool.items()) for x,z,_ in (sorted(v) if k=='candidate' or len(v)<=cap[k] else sorted(rnd.sample(sorted(v),cap[k])))]
    need={x[0] for _,_,x,_,_ in sel}; S={}; name=None; buf=[]
    for l in gzip.open(genome,'rt'):
        if l[0]=='>':
            if name: S[name]=''.join(buf)
            name=l[1:].split()[0]; name=name if name in need else None; buf=[]
        elif name: buf.append(l.strip().upper())
    if name: S[name]=''.join(buf)
    wins={}; info={}; lost=collections.Counter()
    for j,(kind,b,x,z,k) in enumerate(sel):
        s=S[x[0]]; e=EX.get(k) or R[k]
        if z[0] not in [q for p,q in e] or z[1] not in [p for p,q in e]: lost[kind,b,'flank']+=1; continue
        up=''.join(s[p-1:q] for p,q in e if q<=z[0])[-40:]; dn=''.join(s[p-1:q] for p,q in e if p>=z[1])[:40]; m=s[x[2]-1:x[3]]
        if min(len(up),len(dn))<16: lost[kind,b,'flank']+=1; continue
        w={'L':up[-16:]+(m+dn)[:16],'R':(up+m)[-16:]+dn[:16],'S':up[-16:]+dn[:16]}
        if any(len(q)<32 or set(q)-set('ACGT') for q in w.values()): lost[kind,b,'N']+=1; continue
        if min(ham(w['L'],w['S']),ham(w['R'],w['S']))<=2: lost[kind,b,'too similar']+=1; continue
        i=f'{kind[0]}{b[0]}{j}'; info[i]=dict(species=sp,id=i,kind=kind,length_class='1-51' if b=='short' else '52-200',gene=ri[k][0],product=ri[k][1],refseq_tx=k[0],chrom=x[0],strand=x[1],start=x[2],end=x[3],exon_nt=len(m),up_end=z[0],down_start=z[1]); wins[i]=w
    del S
    fn=O+tag+'_pre.tsv'; open(fn,'w').write(''.join(f'{i}|{q}\t{wins[i][q]}\n' for i in wins for q in 'LRS')); sh=lambda f,m: subprocess.run(f'gzip -dc "{f}" | "{os.path.abspath(COUNTER)}" "{fn}" {m}',shell=True,capture_output=True,text=True,check=True).stdout
    t2g={}
    for l in gzip.open(gr,'rt'):
        if 'transcript_id=' in l and '\tCDS\t' not in l:
            m=re.search(r'transcript_id=([^;\n]+)',l); g=re.search(r'gene=([^;\n]+)',l)
            if m and g: t2g[m.group(1)]=g.group(1)
    other=set()
    for l in sh(rna,'l').splitlines():
        f=l.split('\t')
        if '|' in f[0] and not re.fullmatch(r'\d+',f[1]) and t2g.get(f[1])!=info[f[0].split('|')[0]]['gene']: other.add(f[0].split('|')[0])
    gh={l.split('\t')[0].split('|')[0] for l in sh(genome,'g').splitlines() if '|' in l and int(l.split('\t')[1])>0}
    good=[]
    for i,d in info.items():
        r='other gene' if i in other else 'genome' if i in gh else None
        if r: lost[d['kind'],'short' if d['length_class']=='1-51' else 'long',r]+=1
        else: good.append(i)
    keep=[]
    for kind,n in (('candidate',100),('shared',1000),('refseq_skips',500)):
        for lc in ('1-51','52-200'):
            c=[i for i in good if info[i]['kind']==kind and info[i]['length_class']==lc]; b='short' if lc=='1-51' else 'long'; st[f'{kind}_{b}_usable']=len(c); rnd.shuffle(c); seen=set(); k=0
            for i in c:
                pickd=k<n and (kind!='candidate' or info[i]['gene'] not in seen); seen.add(info[i]['gene'])
                info[i]['sampled']=pickd; k+=pickd
                if kind=='candidate' or pickd: keep.append(i)
            st[f'{kind}_{b}_sampled']=k
            if kind=='candidate': st[f'candidate_{b}_genes']=len(seen)
    st['lost']={'|'.join(k):v for k,v in lost.items()}
    open(O+tag+'_windows.tsv','w').write(''.join(f'{i}|{q}\t{wins[i][q]}\n' for i in keep for q in 'LRS')); pd.DataFrame([info[i] for i in keep]).to_csv(O+tag+'_exons.csv',index=False); os.remove(fn)
    json.dump(st,open(done,'w')); return st


if __name__=='__main__':
    if len(sys.argv)!=7: sys.exit(__doc__)
    print(json.dumps(run(*sys.argv[1:]),indent=1))
