import argparse,hashlib,json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Rectangle
from matplotlib.colors import Normalize
from matplotlib.lines import Line2D
from matplotlib import ticker
ap=argparse.ArgumentParser(description='Reproduce manuscript figures from curated checksum-bound aggregate inputs')
ap.add_argument('C10',type=Path);ap.add_argument('C11',type=Path);ap.add_argument('output_directory',type=Path);a=ap.parse_args()
def read(p,h):
 b=p.read_bytes()
 if hashlib.sha256(b).hexdigest()!=h:raise RuntimeError('receipt identity '+str(p))
 return json.loads(b)
A=read(a.C10,'b6465e444be6b4033055470972166349495aa126599ffb83abe3e34adf9b8dca');B=read(a.C11,'6bcabc28b58141407d47ef9fd318645c2b01abcbfa7f8d86372d8aca89b9a585')
D=a.output_directory;D.mkdir(parents=True,exist_ok=True)
for n in range(1,6):
 if (D/f'figure{n}.png').exists():raise FileExistsError(D/f'figure{n}.png')
pairs=list(A['pairs']);labels=['–'.join(map(str,A['pairs'][t]['pair'])) for t in pairs]
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8,'axes.labelsize':9,'axes.titlesize':9,'axes.spines.top':False,'axes.spines.right':False,'figure.facecolor':'white','savefig.facecolor':'white','axes.axisbelow':True})
colors=['#087f77','#315ba2','#b66d00'];domains=['M1','M2','M3'];names=['Gene membership','Transcript membership','Consequence sets'];markers=['o','s','D']
def save(fig,n):fig.savefig(D/f'figure{n}.png',dpi=300,facecolor='white');plt.close(fig)
# Figure 1: study design flow, exact scope.
fig,ax=plt.subplots(figsize=(6.5,3.5));ax.set_xlim(0,10);ax.set_ylim(0,10);ax.axis('off')
def box(x,y,w,h,label,sub=None,c='#eaf1f6'):
 ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=.05,rounding_size=.1',fc=c,ec='#50728a',lw=.8))
 ax.text(x+w/2,y+h*(.66 if sub else .5),label,ha='center',va='center',fontsize=8.8,fontweight='bold')
 if sub:ax.text(x+w/2,y+h*.29,sub,ha='center',va='center',fontsize=7.2)
def arrow(x,y,u,v):ax.annotate('',xy=(u,v),xytext=(x,y),arrowprops={'arrowstyle':'-|>','color':'#6c7b86','lw':1})
box(2.35,8.2,5.3,1.35,'ClinVar-derived eligible frame','4,565,901 invariant normalised alleles')
arrow(5,8.2,5,7.7);box(2.35,6.35,5.3,1.3,'Frozen stratified population','100,000 alleles; eight sampling strata')
arrow(5,6.35,5,5.92);ax.plot([1.3,8.7],[5.9,5.9],color='#6c7b86',lw=.8)
for j,r in enumerate([90,100,110,116]):
 x=.1+j*2.46;cx=x+1.2;arrow(cx,5.9,cx,5.45);box(x,4.12,2.4,1.3,f'VEP {r}','Run A and Run B','#f0f5f2')
 arrow(cx,4.12,cx,3.68)
ax.plot([1.3,8.68],[3.68,3.68],color='#6c7b86',lw=.8);arrow(5,3.68,5,3.25)
box(1.6,1.95,6.8,1.25,'Within-release repeatability','400,000 paired allele comparisons')
arrow(5,1.95,5,1.52);box(1.6,.16,6.8,1.32,'Run A cross-release comparisons','6 pairs; primary, robustness and secondary analyses','#f6efe2')
fig.subplots_adjust(left=.03,right=.97,bottom=.04,top=.98);save(fig,1)
# Figure 2: common y scale, adjacent vs nonadjacent.
fig,ax=plt.subplots(figsize=(6.5,3.65))
for j,(m,l,c,marker) in enumerate(zip(domains,names,colors,markers)):
 z=[A['pairs'][t]['domains'][m] for t in pairs];y=np.array([100*v['weighted_change'] for v in z]);ci=np.array([np.array(v['ci95'])*100 for v in z]).T
 ax.errorbar(np.arange(6)+(j-1)*.20,y,yerr=np.array([y-ci[0],ci[1]-y]),fmt=marker,ms=4,mfc='white',mew=1.2,color=c,capsize=2.5,lw=1,label=l,barsabove=True)
ax.axvline(2.5,ls='--',lw=.8,c='#aaa');ax.text(1,1.025,'Adjacent',ha='center',transform=ax.get_xaxis_transform());ax.text(4,1.025,'Non-adjacent',ha='center',transform=ax.get_xaxis_transform())
ax.set_ylim(0,104);ax.set_xticks(range(6),labels);ax.set_ylabel('Weighted modification (%)');ax.set_xlabel('VEP release pair');ax.grid(axis='y',alpha=.25);ax.legend(ncol=3,loc='lower left',bbox_to_anchor=(0,1.09),frameon=False,columnspacing=1,handletextpad=.4,fontsize=7.7)
fig.subplots_adjust(left=.13,right=.98,bottom=.16,top=.80);save(fig,2)
# Figure 3: readable single-page vertical panels, shared colour scale.
fig,axs=plt.subplots(3,1,figsize=(6.5,7.5),sharex=True)
strata=list(A['descriptive_stratum_ordering']['T01']);slab=['Deletion','Insertion','Splice SNV','Coding SNV','UTR SNV','Intronic SNV','Intergenic SNV','Other SNV']
cm=plt.get_cmap('viridis');norm=Normalize(0,100)
for ax,m,n in zip(axs,domains,names):
 ar=np.array([[100*A['pairs'][t]['domains'][m]['strata'][h]['conditional_change'] for t in pairs] for h in strata]);im=ax.imshow(ar,cmap=cm,norm=norm,aspect='auto')
 for i,h in enumerate(strata):
  for j,t in enumerate(pairs):
   r,g,b,_=cm(norm(ar[i,j]));color='black' if .2126*r+.7152*g+.0722*b>.53 else 'white'
   ax.text(j,i,f'{ar[i,j]:.1f}',ha='center',va='center',fontsize=7.5,color=color)
   if not A['descriptive_stratum_ordering'][t][h]['strict_M1_lt_M3_lt_M2']:ax.add_patch(Rectangle((j-.48,i-.48),.96,.96,fill=False,linewidth=1.45,edgecolor='#fa653f'))
 ax.set_title(m+' – '+n,loc='left',pad=4,fontweight='bold');ax.set_yticks(range(8),slab);ax.tick_params(axis='y',length=0,labelsize=7.3)
 ax.set_xticks(range(6),labels);ax.set_xticks(np.arange(-.5,6,1),minor=True);ax.set_yticks(np.arange(-.5,8,1),minor=True);ax.grid(which='minor',c='white',lw=.45,alpha=.5);ax.tick_params(which='minor',left=False,bottom=False)
fig.subplots_adjust(left=.19,right=.87,top=.965,bottom=.09,hspace=.16)
cax=fig.add_axes([.90,.13,.017,.80]);cb=fig.colorbar(im,cax=cax);cb.set_label('Comparable alleles modified (%)',fontsize=8);cb.ax.tick_params(labelsize=7.5)
fig.legend(handles=[Rectangle((0,0),1,1,fill=False,edgecolor='#fa653f',linewidth=1.45,label='Exceptions to aggregate ordering (five stratum-pair combinations)')],loc='lower left',bbox_to_anchor=(.18,.012),fontsize=7.3,frameon=False)
save(fig,3)
# Figure 4: partial M2 composition.
cat=['addition_only','removal_only','both_with_overlap','both_disjoint'];l=['Stable set','Additions only','Removals only','Both, overlap','Both, disjoint'];cl=['#d6dce6','#376da3','#d58d29','#18877a','#9860a7']
vals=[]
for t in pairs:
 z=A['pairs'][t]['partial_membership']['M2']['weighted_fractions_of_eligible'];vals.append([1-sum(z.values())]+[z[k] for k in cat])
v=np.array(vals)*100;fig,ax=plt.subplots(figsize=(6.5,3.55));base=np.zeros(6)
for j,(c,n) in enumerate(zip(cl,l)):
 ax.barh(labels,v[:,j],left=base,color=c,label=n,height=.69,edgecolor='white',linewidth=.45)
 for i,x in enumerate(v[:,j]):
  if x>=9:ax.text(base[i]+x/2,i,f'{x:.1f}',ha='center',va='center',fontsize=7.5,color='#17202c' if j==0 else 'white')
 base+=v[:,j]
ax.invert_yaxis();ax.set_xlim(0,100);ax.set_xlabel('Design-weighted percentage of comparable alleles');ax.axhline(2.5,ls='--',c='#999',lw=.8);ax.grid(axis='x',alpha=.25);ax.legend(ncol=3,loc='lower left',bbox_to_anchor=(0,1.03),frameon=False,columnspacing=1,fontsize=7.5,handlelength=1.5)
fig.subplots_adjust(left=.13,right=.98,bottom=.17,top=.77);save(fig,4)
# Figure 5: matched-transcript and canonical endpoint scopes presented separately.
fig,axs=plt.subplots(2,1,figsize=(6.5,5.1),sharex=True)
x=np.arange(6);a,b=axs
def series(k):return [100*B['pairs'][t]['allele_endpoints'][k]['weighted_modification'] for t in pairs]
a.bar(x-.18,series('all_transcript_same_canonical_denominator'),.36,color='#315ba2',label='All transcripts')
a.bar(x+.18,series('canonical_membership'),.36,color='#67a8a3',label='Affirmative canonical flag')
a.set_title('A. Transcript membership, common canonical-comparable denominator',loc='left',fontweight='bold',fontsize=8.5,pad=35)
a.legend(loc='lower left',bbox_to_anchor=(0,1.03),frameon=False,ncol=2,fontsize=7.5);a.set_ylim(0,106);a.set_ylabel('Weighted modification (%)');a.grid(axis='y',alpha=.25)
b.bar(x-.18,series('canonical_consequence'),.36,color='#b66d00',label='Canonical-only consequence sets')
b.bar(x+.18,series('matched_consequence_allele'),.36,color='#6b5791',label='Any matched-transcript consequence change')
b.set_title('B. Secondary consequence endpoints, different eligible denominators',loc='left',fontweight='bold',fontsize=8.5,pad=35);b.legend(loc='lower left',bbox_to_anchor=(0,1.03),frameon=False,ncol=1,fontsize=7.5)
b.set_ylim(0,35);b.set_ylabel('Weighted modification (%)');b.set_xticks(x,labels);b.set_xlabel('VEP release pair');b.grid(axis='y',alpha=.25)
for ax in axs:ax.axvline(2.5,c='#999',ls='--',lw=.8)
fig.subplots_adjust(left=.13,right=.98,bottom=.12,top=.80,hspace=.92);save(fig,5)
