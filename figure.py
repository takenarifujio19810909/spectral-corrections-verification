"""Figure 1. No fitting or observations. Output directory as first argument."""
from pathlib import Path
import sys
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
o=Path(sys.argv[1]);o.mkdir(exist_ok=True,parents=True)
mpl.rcParams.update({'font.size':9.5,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#668090','text.color':'#17314b','axes.labelcolor':'#17314b','axes.titleweight':'bold','pdf.fonttype':42})
f,(a,b)=plt.subplots(1,2,figsize=(7.1,2.8),layout='constrained')
blue,red,green='#266994','#ae3336','#006951'
for ax in (a,b):
    ax.axvspan(6.55,7.5,facecolor='#fce4e3')
    ax.axvspan(7.5,8.15,facecolor='#dff4eb')
    ax.axvline(7.5,color=green,lw=.9,ls=':')
    ax.axhline(0,color='#18344c',lw=.85)
    ax.set(xlim=(6.55,8.15),xticks=[6.75,7,7.25,7.5,7.75,8],xlabel='Squared norm bound b')
x=np.linspace(6.55,8.15)
for y,c,ls,n in [(x-5,blue,'--',1),(2*x-15,red,'-',2),(3*x-21,green,'-.',3)]:
    a.plot(x,y,color=c,label='k = '+str(n),ls=ls,lw=1.9)
a.legend(loc='best',fontsize=8,framealpha=.92)
a.set(ylabel='Capacity minus demand',ylim=(-2.4,4.2),yticks=[-2,0,2,4])
a.set_title('a   Margins by dimension',loc='left',fontsize=10,pad=9)
b.plot(x,np.minimum.reduce([x-5,2*x-15,3*x-21]),color='#17314b',lw=2)
b.plot([7],[-1],'o',color=red)
b.plot([7.5],[0],'o',color=green)
b.text(7,-1.45,'7 fails',color=red,ha='center')
b.text(7.56,-.48,'7.5 passes',color=green,ha='left')
b.set(ylabel='Smallest margin',ylim=(-2.4,1.6),yticks=[-2,-1,0,1])
b.set_title('b   Joint feasibility',loc='left',fontsize=10,pad=9)
for ext in ['pdf','png']:
    f.savefig(o/('Capacity.'+ext),dpi=500,bbox_inches='tight',pad_inches=.05,metadata={'CreationDate':None} if ext=='pdf' else None)
