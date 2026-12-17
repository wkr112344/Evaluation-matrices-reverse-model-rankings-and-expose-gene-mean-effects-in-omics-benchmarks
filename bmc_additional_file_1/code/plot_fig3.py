"""Plot Figure 3 from S33 and S39. Use --input to override the csv directory."""
from pathlib import Path
import argparse
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
p=argparse.ArgumentParser(description=__doc__)
p.add_argument('--input',type=Path,default=Path(__file__).resolve().parents[1]/'csv')
p.add_argument('--out',type=Path,default=Path('Fig3.pdf'))
a=p.parse_args()
d=pd.read_csv(next(a.input.glob('*S33*.csv')))
v=pd.read_csv(next(a.input.glob('*S39*.csv')))
# numbers printed on the figure
assert len(v)==21 and v.evidence_class.value_counts().to_dict()=={'at_least_one_interval_includes_zero':9,'opposite_directions':6,'same_direction':6}
assert (v[v.evidence_class=='opposite_directions'].beta2020_leader=='MultiDCP').all()
mark=(v.evidence_class=='at_least_one_interval_includes_zero')&v.point_order_reversed
assert mark.sum()==3
tp=v[(v.beta2020_leader=='TranSiGen')&(v.comparator=='PertDiT')].iloc[0]
assert round(tp.beta2020_difference,4)==.0452 and round(tp.dcic2021_difference,4)==.0196
assert round(d.dcic2021_PCC.min(),4)==-.0091 and round(d.dcic2021_PCC.max(),4)==.0175
plt.rcParams.update({'font.size':9,'font.family':'DejaVu Sans','pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.edgecolor':'#607581','text.color':'#182732','ytick.color':'#182732','xtick.color':'#182732'})
f=plt.figure(figsize=(6.69,8.72))
blue,orange,ink,grey='#15658c','#bb471d','#132938','#647581'

# ---- A: rank slope graph under the two references (panels as in the submitted Fig 4A)
f.text(.022,.970,'A   Model ranks and mean Pearson correlations',weight='bold',size=11)
ax=f.add_axes([0,.705,1,.245])
ax.axis('off')
ax.set(xlim=(0,1),ylim=(7.5,-.46))
for x,t,ha in [(.038,'beta2020','left'),(.96,'dcic2021','right')]:
    ax.text(x,0,t,ha=ha,weight='bold',color=blue if ha=='left' else orange)
for _,r in d.iloc[::-1].iterrows():
    name=r.model
    hi=name=='MultiDCP'
    y1,y2=int(r.beta2020_rank),int(r.dcic2021_rank)
    co=ink if hi else '#91a4af'
    ax.plot([.354,.646],[y1,y2],color=co,lw=2.05 if hi else 1.1,zorder=4 if hi else 1)
    for xx,yy,c in [(.354,y1,blue),(.646,y2,orange)]:
        ax.plot(xx,yy,marker='o',mec='white',mew=.6,ms=6 if hi else 5,color=c,zorder=5)
    kw=dict(va='center',fontsize=8.6,fontweight='bold' if hi else 'normal')
    ax.text(.037,y1,str(y1),color=blue,**kw)
    ax.text(.071,y1,name,**kw)
    ax.text(.318,y1,f'{r.beta2020_PCC:.4f}',ha='right',**kw)
    ax.text(.673,y2,f'{r.dcic2021_PCC:.4f}'.replace('-','−'),**kw)
    ax.text(.928,y2,name,ha='right',**kw)
    ax.text(.97,y2,str(y2),ha='right',color=orange,**kw)

# ---- B: all 21 pairs, oriented as the beta2020 leader minus the other model
f.text(.022,.648,'B   All 21 pairs, oriented by the beta2020 leader',weight='bold',size=11)
ax=f.add_axes([.225,.075,.727,.557])
ax.axvline(0,color=ink,lw=.95,ls='--')
order=['opposite_directions','same_direction','at_least_one_interval_includes_zero']
labs={'opposite_directions':'Opposite directions (6)','same_direction':'Same direction (6)','at_least_one_interval_includes_zero':'At least one interval includes zero (9)'}
y=0; ticks=[]; names=[]; heads=[]
for cls in order:
    heads.append((y,labs[cls])); y+=.9
    for _,r in v[v.evidence_class==cls].iterrows():
        for est,lo,hi,c,mark_,offset in [(r.beta2020_difference,r.beta2020_lo95,r.beta2020_hi95,blue,'o',-.30),(r.dcic2021_difference,r.dcic2021_lo95,r.dcic2021_hi95,orange,'s',.30)]:
            ax.errorbar(est,y+offset,xerr=[[est-lo],[hi-est]],fmt=mark_,color=c,capsize=2.2,ms=4.4,lw=1.2)
        ticks.append(y)
        names.append(f'{r.beta2020_leader} − {r.comparator}'+(' †' if (cls=='at_least_one_interval_includes_zero' and r.point_order_reversed) else ''))
        y+=1
    y+=.4
for yh,lab in heads: ax.text(-.052,yh+.15,lab,fontweight='bold',fontsize=8.6,va='center',ha='left')
ax.set_yticks(ticks,names)
ax.tick_params(axis='x',length=0)
ax.set_xlim(-.052,.102)
ax.set_ylim(y-.2,-.6)
ax.set_xticks([-.04,-.02,0,.02,.04,.06,.08,.10])
ax.tick_params(axis='y',length=0,pad=8,labelsize=8.6)
ax.grid(axis='x',color='#d5dfe3',lw=.48)
ax.set_xlabel('Difference in drug-averaged Pearson r (simultaneous 95% intervals)',fontsize=8.7,labelpad=6)
ax.errorbar([],[],fmt='o',color=blue,ms=4.4,label='beta2020')
ax.errorbar([],[],fmt='s',color=orange,ms=4.4,label='dcic2021')
ax.legend(loc='lower right',bbox_to_anchor=(1,1.01),ncol=2,frameon=False,fontsize=8.5,borderaxespad=0,handletextpad=.2)
f.text(.225,.012,'† point estimate changes sign between references (3 pairs).',color=grey,size=8)
f.savefig(a.out,dpi=350)
