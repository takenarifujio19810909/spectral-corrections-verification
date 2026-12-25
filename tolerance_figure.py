"""Figure 3. Exact formula samples are display data only."""
import sys
from pathlib import Path
import csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Circle
def figure(out):
    out.mkdir(exist_ok=True,parents=True)
    navy='#13334C';mint='#D6F2E8';teal='#006954';sky='#DDF1FA';blue='#196589';rose='#FCE0E2';red='#AB3448'
    plt.rcParams.update({'text.color':navy,'axes.labelcolor':navy,'xtick.color':navy,'ytick.color':navy,'font.size':9.5,'pdf.fonttype':42})
    f,(a,b)=plt.subplots(1,2,figsize=(7.55,3.30),gridspec_kw={'width_ratios':[1,1.22]})
    f.subplots_adjust(left=.085,right=.977,top=.838,bottom=.196,wspace=.35)
    a.set_aspect('equal')
    a.add_patch(Circle((.5,0),.5,facecolor=sky,edgecolor=blue,lw=1.2))
    a.add_patch(Circle((.65,0),.15,facecolor=mint,edgecolor=teal,lw=1.6))
    a.plot([.8,.9],[0,0],color=red,lw=1.9)
    a.scatter([.8,.9],[0,0],c=[teal,red],zorder=5,s=16)
    a.annotate('9/10',(.9,0),(.934,.193),ha='center',fontsize=8.5,color=red,arrowprops={'arrowstyle':'-','lw':.7,'color':red})
    a.annotate('4/5',(.8,0),(.8,-.275),ha='center',fontsize=8.5,color=teal,arrowprops={'arrowstyle':'-','lw':.7,'color':teal})
    a.text(.18,.18,'Unrestricted',color=blue,fontsize=8.5)
    a.text(.65,0,'Fixed',color=teal,ha='center',va='center',fontsize=8.5)
    a.set(xlim=(-.02,1.04),ylim=(-.54,.54),xlabel='Real part',ylabel='Imaginary part',xticks=[0,.25,.5,.75,1],yticks=[-.5,-.25,0,.25,.5])
    a.set_title('a   Earlier observation',loc='left',color=navy,weight='bold',size=10.3,pad=11)
    x=np.linspace(0,90,361)
    def tol(angle):
        t=np.deg2rad(np.minimum(90,angle)/2)
        return np.maximum(0,.5*np.cos(t)-np.sin(t))
    p=tol(x);q=tol(x+10)
    b.fill_between(x,p,q,color=rose)
    b.plot(x,p,color=blue,label='Exact lines',lw=1.8)
    b.plot(x,q,color=teal,label='10° allowed',ls='--',lw=1.8)
    b.scatter([np.degrees(np.arccos(.8))],[1/(2*np.sqrt(10))],c=red,s=20,zorder=5)
    b.annotate(r'$1/(2\sqrt{10})$',(np.degrees(np.arccos(.8)),1/(2*np.sqrt(10))),(46,.219),arrowprops={'arrowstyle':'-','color':red,'lw':.8},color=red)
    b.set(xlim=(0,90),ylim=(-.015,.53),xticks=np.arange(0,91,15),xlabel='Measured line angle (degrees)',ylabel='Minimum error')
    b.legend(loc='upper right',frameon=False,fontsize=8.5)
    b.set_title('b   Input angle and output tolerance',loc='left',color=navy,weight='bold',size=10.3,pad=11)
    for ax in (a,b):
        ax.set_axisbelow(True)
        ax.grid(color='#D8E6EA',alpha=.5,lw=.6)
        for d in ['top','right']:ax.spines[d].set_visible(False)
        for d in ['bottom','left']:ax.spines[d].set_color('#A4BDC7')
        ax.tick_params(labelsize=8)
    f.savefig(out/'Tolerance.pdf',metadata={'CreationDate':None})
    f.savefig(out/'Tolerance.png',dpi=500)
    with (out/'Tolerance.csv').open('w',newline='') as g:
        w=csv.writer(g,lineterminator='\n');w.writerow(['angle_deg','exact_lines','ten_deg_total_allowance'])
        for row in zip(x,p,q):w.writerow(['%.14g'%a for a in row])
if __name__=='__main__':figure(Path(sys.argv[1]) if len(sys.argv)>1 else Path('figures'))

