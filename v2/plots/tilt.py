"""Angular projection of the mixed lapse moment, supplemental orientation curve. Run from any directory."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Arc
import pubstyle
here=Path(__file__).resolve().parent
pubstyle.apply(8.25)
plt.rcParams.update({"pdf.fonttype":42,"axes.axisbelow":True,"axes.spines.top":False,"axes.spines.right":False,"xtick.top":False,"ytick.right":False})
def moments(alpha,z):
    """Sphere-average <o D3> for P2 and P3 at angle alpha, lengths in units of M."""
    c2=np.cos(alpha)**2
    p2=27/245*(1-c2)*(1+15*c2)
    p4=45/49*(1-c2)*(1+c2)
    return (1-z*z)**3.5*(16*z*z*(4+z*z)/11025*p2+8*(2744+1541*z*z+170*z**4)/1091475*p4)
def curve(alpha,z):
    c2=np.cos(alpha)**2
    return (1-z*z)**3.5/9800*(1-c2)*(9800+5843*z*z+692*z**4+(9800+10595*z*z+1880*z**4)*c2)
alpha=np.linspace(0,90,361)
ra=np.deg2rad(alpha)
assert np.allclose(curve(ra,0),1-np.cos(ra)**4)
fig=plt.figure(figsize=(3.375,2.12))
ax=fig.add_axes([.152,.20,.814,.754])
ax.set_xlim(0,90);ax.set_ylim(0,1.085)
ax.set_xticks([0,15,30,45,60,75,90]);ax.set_yticks([0,.25,.50,.75,1]);ax.set_yticklabels(['0','0.25','0.5','0.75','1'])
ax.set_xlabel(r'angle between axes $\alpha$ (degrees)',labelpad=2)
ax.set_ylabel(r'projected octupole $\mathcal{P}/\mathcal{P}_\perp$',labelpad=1.8)
ax.grid(axis='y',which='major',color='#dbdfe4',ls=(0,(1,2)),lw=.45)
curves=[]
for z,c,ls,y,lab in [(0,'#0a4779','-',.895,r'$Q/M=0$'),(.4,'#b54909',(0,(5,1.9)),.525,r'$0.4$'),(.65,'#006f62',(0,(3.4,1.5,1,1.5)),.09,r'$0.65$')]:
    vals=curve(ra,z);curves.append(vals)
    assert np.max(np.abs(vals-3465*moments(ra,z)/64))<1e-12
    ax.plot(alpha,vals,lw=1.35,color=c,ls=ls)
    if z:
        ratio=594*z**2*(4+z*z)/(9800+10595*z**2+1880*z**4)
        peak=np.arccos(np.sqrt(ratio))
        ax.plot(np.rad2deg(peak),curve(peak,z),marker='^',mfc='white',mec=c,mew=.88,ms=4.1,zorder=5)
    ax.text(87,y,lab,color=c,fontsize=8.4,ha='right',va='center')
# Inset gives relative symmetry axes. Ellipses show the sphere's equator.
a=fig.add_axes([.168,.663,.22,.27])
a.set_aspect('equal');a.set_xlim(-1.1,1.45);a.set_ylim(-.96,1.18);a.axis('off')
a.add_patch(plt.Circle((0,0),.61,facecolor='#edf1f5',edgecolor='#9aa9b4',lw=.5))
a.add_patch(Arc((0,0),1.22,.35,theta1=178,theta2=362,color='#9aa9b4',lw=.55))
a.add_patch(Arc((0,0),1.22,.35,theta1=1,theta2=179,color='#9aa9b4',lw=.45,ls='dashed'))
b=np.deg2rad(32)
a.plot([0,0],[-.86,1.04],lw=.86,c='#222222')
a.plot([-np.cos(b),np.cos(b)],[-np.sin(b),np.sin(b)],lw=.88,c='#222222')
a.add_patch(Arc((0,0),.78,.78,theta1=32,theta2=90,color='#455667',lw=.69))
a.text(-.14,.93,r'$q$',ha='right',va='center',fontsize=8.7)
a.text(.93,.63,r'$o$',ha='left',va='center',fontsize=8.7)
a.text(.405,.70,r'$\alpha$',ha='center',va='center',fontsize=8.3)
np.savetxt(here/'tilt.csv',np.column_stack([alpha]+curves),header="alpha_deg,P_z0,P_z040,P_z065",delimiter=",",comments="")
fig.savefig(here/'tilt.pdf',metadata={"Creator":"Matplotlib","CreationDate":None})
plt.close(fig)
