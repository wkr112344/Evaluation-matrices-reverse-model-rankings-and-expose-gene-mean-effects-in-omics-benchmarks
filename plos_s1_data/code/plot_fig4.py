"""Plot Figure 4 from S33 and S34. Use --input to override the archive's csv directory."""
from pathlib import Path
import argparse
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
p=argparse.ArgumentParser(description=__doc__)
p.add_argument('--input',type=Path,default=Path(__file__).resolve().parents[1]/'csv')
p.add_argument('--out',type=Path,default=Path('Fig4.pdf'))
a=p.parse_args()
d=pd.read_csv(a.input/'S33_seven_models.csv')
v=pd.read_csv(a.input/'S34_paired_contrasts.csv')
plt.rcParams.update({'font.size':9,'font.family':'DejaVu Sans','pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.edgecolor':'#607581','text.color':'#182732','ytick.color':'#182732','xtick.color':'#182732'})
f=plt.figure(figsize=(6.69,7.15))
blue,orange,ink,grey='#15658c','#bb471d','#132938','#647581'
f.text(.022,.962,'A   Model ranks and mean Pearson correlations',weight='bold',size=11)
ax=f.add_axes([0,.576,1,.344])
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
f.text(.022,.505,'B   MultiDCP minus each comparator',weight='bold',size=11)
ax=f.add_axes([.188,.102,.764,.337])
ax.axvline(0,color=ink,lw=.95,ls='--')
names=d.model.tolist()[1:]
for k,(lab,c,mark,offset) in enumerate([('beta2020',blue,'o',-.135),('dcic2021',orange,'s',.135)]):
    for i,name in enumerate(names):
        r=v[((v.model_A=='MultiDCP')&(v.model_B==name))|((v.model_A==name)&(v.model_B=='MultiDCP'))].iloc[0]
        direction=1 if r.model_A=='MultiDCP' else -1
        est=r[lab+'_A_minus_B']*direction
        l,h=sorted([direction*r[lab+'_simultaneous_'+t+'95'] for t in ['lo','hi']])
        ax.errorbar(est,i+offset,xerr=[[est-l],[h-est]],fmt=mark,color=c,capsize=2.2,ms=4.8,lw=1.25,label=lab if i==0 else None)
ax.set_yticks(range(6),names)
ax.set_xlim(-.043,.102)
ax.set_ylim(5.55,-.55)
ax.tick_params(axis='y',length=0,pad=8)
ax.grid(axis='x',color='#d5dfe3',lw=.48)
ax.set_xlabel('Difference in mean Pearson correlation (simultaneous 95% intervals)',fontsize=8.7,labelpad=6)
ax.legend(loc='lower right',bbox_to_anchor=(1,1.01),ncol=2,frameon=False,fontsize=8.5,borderaxespad=0,handletextpad=.2)
f.savefig(a.out,dpi=350)
