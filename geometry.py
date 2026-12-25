"""Rebuild the illustration of the two independent obstructions in Figure 2."""
import sys
from pathlib import Path
from math import sqrt
import numpy as np
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.patches import Circle, Wedge
out=Path(sys.argv[1]) if len(sys.argv)>1 else Path('figures')
out.mkdir(exist_ok=True,parents=True)
navy='#12344F';green='#006858';red='#A12D3B'
plt.rcParams.update({'font.size':9.5,'text.color':navy,'axes.labelcolor':navy,'xtick.color':navy,'ytick.color':navy,'pdf.fonttype':42})
f,(a,b)=plt.subplots(1,2,figsize=(7.65,3.37),gridspec_kw={'width_ratios':[1,1.26]})
f.subplots_adjust(left=.032,right=.97,top=.835,bottom=.204,wspace=.30)
a.set_aspect('equal')
a.add_patch(Circle((0,0),1,fc='#DBF1FB',ec=navy,lw=1.2))
a.add_patch(Wedge((0,0),1,30,90,fc='#BEEAD9',ec='none'))
for t in np.arange(0,360,120):
 u=np.deg2rad(t);x=np.cos(u);y=np.sin(u)
 a.plot([-y,y],[x,-x],color='#547589',lw=.95,ls='--')
 a.annotate('',xy=(.88*x,.88*y),xytext=(0,0),arrowprops=dict(arrowstyle='-|>',lw=1,color=navy))
 a.text(1.14*x,1.14*y,'$a_'+str(t//120)+'$',ha='center',va='center')
ang=np.deg2rad(np.arange(30,91))
a.plot(np.cos(ang),np.sin(ang),lw=3.5,color=green)
a.scatter([.5],[np.sqrt(3)/2],color=green,s=28,zorder=5)
a.scatter([0],[0],color=red,s=30,zorder=5)
a.text(.13,-.25,'$I/2$',color=red,weight='bold');a.set(xlim=(-1.25,1.3),ylim=(-1.22,1.23))
a.axis('off');a.text(.5,-.165,'Normalized coherence plane',ha='center',transform=a.transAxes)
a.set_title('a   A mixture passes all three',fontsize=10,fontweight='bold',pad=15,loc='center',color=navy)
x=np.linspace(0,1,601)
for lo,hi,c in [(0,.6,'#DCF4E7'),(.6,sqrt(3)/2,'#FCE0E2'),(sqrt(3)/2,1,'#DEEDF4')]:
 b.axvspan(lo,hi,color=c)
b.plot(x,(9-25*x*x)/16,color=navy,lw=1.7)
b.axhline(0,color='#5B7B8A',lw=.9);b.axvline(.6,lw=1,color=green,ls='--')
b.axvline(sqrt(3)/2,color=red,ls='--',lw=1)
b.scatter([.6,.8],[0,-7/16],c=[green,red],zorder=5)
b.text(.08,-.25,'Feasible',weight='bold',color=green)
b.text(.66,.25,'Gap test\nalone',color=red,size=8.7)
b.text(.4,-.72,'$(4/5,-7/16)$',color=red)
b.set(xlabel=r'Input overlap $|p_1^*p_2|$',ylabel='Gram determinant',xlim=(0,1),ylim=(-1.04,.7),xticks=[0,.2,.4,.6,.8,1])
b.set_title('b   The exact overlap cutoff is 3/5',fontsize=10,fontweight='bold',pad=15,loc='left',color=navy)
for p in ('top','right'):b.spines[p].set_visible(False)
for p in ('left','bottom'):b.spines[p].set_color('#99B6C5')
f.savefig(out/'Geometry.pdf',metadata={'CreationDate':None})
f.savefig(out/'Geometry.png',dpi=500)

