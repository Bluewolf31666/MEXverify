"""Fig. S4. Effect of the skipped exons on the protein models (post hoc, exploratory)."""
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
from style import *
use(); plt.rcParams['ytick.labelsize']=8
S=pd.read_csv(DATA/'protein-impact/selection_multiple_of_3.csv'); T=pd.read_csv(DATA/'protein-impact/protein_effect_per_exon.csv.gz'); C=T[(T.kind=='candidate')&T['class'].isin(['error','alternative'])]
def wil(k,n,z=1.96):
    p=k/n; d=1+z*z/n; c=(p+z*z/2/n)/d; h=z*np.sqrt(p*(1-p)/n+z*z/4/n/n)/d; return 100*(c-h),100*(c+h)
fig=plt.figure(figsize=(7.2,5.8)); A=fig.add_axes([.215,.655,.235,.275]); B=fig.add_axes([.685,.655,.295,.275]); E=fig.add_axes([.215,.105,.200,.28]); F=fig.add_axes([.685,.105,.235,.28])
rows=[('in both','In both annotations'),('direct skip (candidate)','Skipped directly\n(our candidates)'),('inside a community intron, flanks differ','Absent, neighbour\nexons differ'),('overlapped by a community exon with other boundaries','Replaced by an exon\nwith other ends')]
for i,(k,_) in enumerate(rows):
    for j,g in enumerate(('plant','animal')):
        s=S[(S['where']==k)&(S.kingdom==g)]; n=s.n.sum(); p=100*s[s.mult3].n.sum()/n
        A.plot(p,i+(j-.5)*.3,MARK[g],color=COL[g],ms=6,mew=0,label=g.capitalize()+'s' if i==0 else None); 
A.axvline(100/3,color=GREY,lw=.8,ls=(0,(4,3)),zorder=0); A.set_yticks(range(4),[r[1] for r in rows]); A.set_ylim(3.6,-.6); A.set_xlim(0,100); A.set_xticks([0,25,50,75,100]); A.set_xlabel('Length a multiple of 3 (%)'); A.grid(axis='x',color=FAINT,lw=.6); A.set_axisbelow(True)
A.legend(loc='lower left',bbox_to_anchor=(-.1,1.0),ncols=2,handletextpad=.1,columnspacing=1)
grp=[('plant','error'),('plant','alternative'),('animal','error'),('animal','alternative')]; nm=lambda g,c,n:f"{g.capitalize()}s, {'annotation error' if c=='error' else 'alternative'}\n(n = {n})"
cats=[('A','Only the exon lost','#D9D9D9',''),('B','Frame broken, regained','#A9C4E0',''),('C2','Frame broken, new C-terminus','#5B8DB8','////'),('C1','Frame broken, ends early','#274B6D',''),('D','New N-terminus','#C9A227',''),('E','Frame differs before and after','#FFFFFF','....')]
for i,(g,c) in enumerate(grp):
    x=C[(C.kingdom==g)&(C['class']==c)]; l=0
    for k,lab,col,h in cats:
        w=100*(x.outcome==k).mean(); B.barh(i,w,left=l,color=col,hatch=h,edgecolor='#444444',lw=.5,height=.62,label=lab if i==0 else None); l+=w
B.set_yticks(range(4),[nm(g,c,((C.kingdom==g)&(C['class']==c)).sum()) for g,c in grp]); B.set_ylim(3.6,-.6); B.set_xlim(0,100); B.set_xlabel('Share of exons (%)')
fig.legend(*B.get_legend_handles_labels(),loc='upper left',bbox_to_anchor=(.475,.58),ncols=2,fontsize=7.5,handlelength=1.2,columnspacing=.9,handletextpad=.4)
def pts(ax,col,den,xl,sub=None):
    for i,(g,c) in enumerate(grp):
        x=C[(C.kingdom==g)&(C['class']==c)]; x=x[x[den].astype(bool)] if den else x; k,n=int(x[col].sum()),len(x); lo,hi=wil(k,n)
        ax.plot([lo,hi],[i,i],color=COL[g],lw=1.3); ax.plot(100*k/n,i,MARK[g],color=COL[g],mfc=COL[g] if c=='error' else 'white',ms=6.5,mew=1.2); ax.text(1.02,i,f'{k}/{n}',transform=ax.get_yaxis_transform(),va='center',fontsize=7.5,color=GREY)
    ax.set_ylim(3.6,-.6); ax.set_xlim(0,None); ax.set_xlabel(xl); ax.grid(axis='x',color=FAINT,lw=.6); ax.set_axisbelow(True)
    ax.set_yticks(range(4),[f"{g.capitalize()}s, {'annotation error' if c=='error' else 'alternative'}" for g,c in grp])
pts(E,'large_loss',None,'At least 10% of the\nprotein affected (%)'); pts(F,'domain_attributable','domain_map_ok','A Pfam domain lost or\nshortened (%)'); 
for x,y,s in ((.01,.985,'a'),(.475,.985,'b'),(.01,.435,'c'),(.475,.435,'d')): letter(fig,x,y,s)
save(fig, 'figS4_protein_effect')
