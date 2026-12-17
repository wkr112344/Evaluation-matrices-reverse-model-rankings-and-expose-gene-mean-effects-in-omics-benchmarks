"""Plot Figure 1 from S38 (192 drugs held out during adaptation). Use --input to override the csv directory."""
from pathlib import Path
import argparse
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
p=argparse.ArgumentParser(description=__doc__)
p.add_argument('--input',type=Path,default=Path(__file__).resolve().parents[1]/'csv')
p.add_argument('--out',type=Path,default=Path('Fig1.pdf'))
a=p.parse_args()
d=pd.read_csv(next(a.input.glob('*S38*.csv')))
assert len(d)==192 and d.specified_crossover.sum()==(d.D_beta2020>0).mul(d.D_dcic2021<0).sum()==159
classes=d.score_change_class.value_counts().to_dict()
assert classes=={'both_lower':139,'beta_lower_dcic_higher':52,'both_higher':1}
assert not d.opposite_crossover.any()
m=d[['beta_trained_beta2020','beta_trained_dcic2021','dcic_trained_beta2020','dcic_trained_dcic2021']].mean()
b0,b1,d0,d1=[float(x) for x in m]
drop_b,drop_d=round(b0-b1,4),round(d0-d1,4)
lead,after,extra=round(b0-d0,4),round(b1-d1,4),round((b0-b1)-(d0-d1),4)
assert [round(x,4) for x in (b0,b1,d0,d1)]==[0.3598,0.0757,0.1600,0.1210]
assert (drop_b,drop_d,lead,after,extra)==(0.2842,0.0390,0.1998,-0.0453,0.2451)
b0,b1,d0,d1=[round(x,4) for x in (b0,b1,d0,d1)]
plt.rcParams.update({'font.size':9,'font.family':'DejaVu Sans','pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.edgecolor':'#607581','text.color':'#182732','ytick.color':'#182732','xtick.color':'#182732'})
f=plt.figure(figsize=(6.69,3.95))
blue,orange,ink,grey='#15658c','#bb471d','#132938','#647581'

# ---- A: 2x2 of mean Pearson r, plus the drop of each version and of the contrast
f.text(.022,.955,'A   Mean Pearson r, 192 holdout drugs',weight='bold',size=11)
ax=f.add_axes([0,0,.5,1]); ax.axis('off'); ax.set(xlim=(0,3.345),ylim=(3.95,0))
C1,C2,CD=1.15,1.88,2.58                 # box left edges / drop column centre (inches in the panel)
for x,t,c in [(C1+.33,'beta2020',blue),(C2+.33,'dcic2021',orange),(CD+.30,'Drop',grey)]:
    ax.text(x,.66,t,ha='center',weight='bold',color=c)
rows=[('beta-adapted',b0,b1,drop_b,1.22),('dcic-adapted',d0,d1,drop_d,1.90)]
for name,v0,v1,vdrop,cy in rows:
    ax.text(1.05,cy,name,ha='right',va='center',fontsize=8.6)
    for x0,v in [(C1,v0),(C2,v1)]:
        ax.add_patch(plt.Rectangle((x0,cy-.27),.66,.54,fc='#eef2f5',ec='#c3ccd3',lw=.6))
        ax.text(x0+.33,cy,f'{v:.4f}',ha='center',va='center',fontsize=9.5)
    ax.text(CD+.30,cy,f'{vdrop:.4f}',ha='center',va='center')
ax.plot([C1,C2+.66],[2.32,2.32],color=grey,lw=.6)
ax.text(1.05,2.58,'D (beta − dcic)',ha='right',va='center',weight='bold',fontsize=8.6)
for x,v,c in [(C1+.33,lead,blue),(C2+.33,after,orange)]:
    ax.text(x,2.58,f'{v:+.4f}'.replace('-','−'),ha='center',va='center',weight='bold',fontsize=8.8,color=c)
ax.text(CD+.30,2.58,f'+{extra:.4f}',ha='center',va='center',weight='bold')
note=['Drop = beta2020 score − dcic2021 score.',
      f'Beta-adapted drops {drop_b:.4f}, dcic-adapted {drop_d:.4f}:',
      f'the extra {extra:.4f} exceeds the {lead:.4f} lead,',
      f'so {lead:.4f} − {extra:.4f} = {after:.4f}.'.replace('-','−')]
for k,s in enumerate(note):
    ax.text(.14,3.02+k*.165,s,ha='left',va='center',fontsize=8.2,color=grey)

# ---- B: per-drug contrast; the shaded quadrant is the specified crossover
f.text(.612,.955,'B   Drug-level contrasts',weight='bold',size=11)
ax=f.add_axes([.625,.115,.365,.72])
xlo,xhi,ylo,yhi=-.06,.54,-.30,.30
ax.fill_between([0,xhi],[ylo,ylo],[0,0],color='#f3e4da',zorder=0,lw=0)
ax.axhline(0,color=ink,lw=.95,ls='--'); ax.axvline(0,color=ink,lw=.95,ls='--')
sty=[('both_lower','o','Both lower (139)',10,.55,blue,blue,'white'),('beta_lower_dcic_higher','^','Beta lower, dcic higher (52)',13,.80,orange,orange,'white'),('both_higher','D','Both higher (1)',14,1.0,ink,'white',ink)]
for cls,mk,lab,sz,al,c,fc,ec in sty:
    q=d[d.score_change_class==cls]
    ax.scatter(q.D_beta2020,q.D_dcic2021,s=sz,marker=mk,facecolors=fc,edgecolors=ec,lw=.35 if fc!='white' else .8,alpha=al,zorder=3,label=lab)
assert d.D_beta2020.between(xlo,xhi).all() and d.D_dcic2021.between(ylo,yhi).all()
ax.set(xlim=(xlo,xhi),ylim=(ylo,yhi),xlabel='D(beta2020)',ylabel='D(dcic2021)',xticks=[0,.2,.4],yticks=[-.2,0,.2])
ax.set_aspect('equal',adjustable='box')
ax.tick_params(length=0)
ax.text(xhi-.012,ylo+.018,'Specified crossover\n159 / 192',ha='right',va='bottom',fontsize=8.2,color=orange)
ax.legend(loc='upper right',frameon=True,facecolor='white',edgecolor='none',framealpha=1,fontsize=8.2,handletextpad=.2,borderaxespad=.1,borderpad=.25)
f.savefig(a.out,dpi=350)
