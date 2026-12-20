"""Two independent tilted responses. Angles signed in the plane spanned by n1 and n3."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Arc
import pubstyle
here=Path(__file__).resolve().parent
pubstyle.apply(8.25)
plt.rcParams.update({"pdf.fonttype":42,"axes.axisbelow":True,"axes.spines.top":False,"axes.spines.right":False,"xtick.top":False,"ytick.right":False})
def compute(alpha,z):
    s,c=np.sin(alpha),np.cos(alpha)
    a2=16*z*z*(4+z*z)/11025
    a4=8*(2744+1541*z*z+170*z**4)/1091475
    k=np.sqrt(1-z*z)
    p=k**7*(a2*27/245*(1-c*c)*(1+15*c*c)+a4*45/49*(1-c**4))
    h5=76/231*s*(1-5*c*c)
    d5=(4*k**9/11025)*(1-(2119*k*k+544*k**4)/8151)*h5
    return p,d5,h5
alpha=np.linspace(-90,90,721)
a=np.deg2rad(alpha);p,d,h=compute(a,0)
assert np.max(np.abs(p*3465/64-(1-np.cos(a)**4)))<1e-13
assert np.max(np.abs(d/np.max(np.abs(d))-h/np.max(np.abs(h))))<1e-13
assert np.max(np.abs(d+d[::-1]))<1e-14 and np.max(np.abs(p-p[::-1]))<1e-14
assert abs(d[-1]-256/3185325)<1e-15
assert abs(h[-1]-76/231)<1e-15
x=np.polynomial.legendre.leggauss(20)[0];weights=np.polynomial.legendre.leggauss(20)[1]
phi=2*np.pi*np.arange(24)/24
x=x[:,None];y=np.sqrt(1-x*x)*np.cos(phi)
H2=(3*x*x-1)/7
H4=18/35*(35*x**4-30*x*x+3)/8
X5=y*(315*x**4-210*x*x+15)/8
# Independently integrate the STF recoupling for the entire angle sweep.
ct=x[None,:,:]*np.cos(a[:,None,None])+y[None,:,:]*np.sin(a[:,None,None])
o=(5*ct**3-3*ct)/2
num=76/99*np.einsum('ijk,j->i',o*(-54*H2+65*H4)*X5,weights)/48/(15/11)
assert np.max(abs(num-h))<3e-14
np.savetxt(here/'tilt_signed.csv',np.column_stack([alpha,p,d,h]),delimiter=',',header="alpha_deg,P_0,D51_0,H51",comments='')
fig=plt.figure(figsize=(3.375,2.12)); ax=fig.add_axes([.147,.20,.811,.754])
ax.set_xlim(-90,90);ax.set_ylim(-1.55,1.63)
ax.set_xticks([-90,-60,-30,0,30,60,90]);ax.set_yticks([-1,0,1])
ax.axhline(0,c='#757575',lw=.54,zorder=1)
ax.axvline(0,c='#939aa4',lw=.55,zorder=1,ls=(0,(2,2)))
ax.set_xlabel(r'signed tilt $\alpha$ (degrees)',labelpad=2)
ax.set_ylabel(r'response / value at $90^\circ$',labelpad=1)
navy='#00629a';orange='#ca4e00'
ax.plot(alpha,d/d[-1],color=orange,lw=1.35)
ax.plot(alpha,p/p[-1],color=navy,ls=(0,(4.2,1.8)),lw=1.25)
ax.text(-41,-.345,r'$\ell=5,\ \cos\phi$',color=orange,ha='center',va='center',fontsize=8.25)
ax.text(42,1.36,r'$\ell=3$ projection',color=navy,ha='center',va='center',fontsize=8.25)
# Positive direction of tilt from the n3 axis toward the n1 axis.
g=fig.add_axes([.287,.218,.188,.222])
g.set_aspect('equal');g.set_xlim(-1.16,1.5);g.set_ylim(-1.07,1.2);g.axis('off')
g.add_patch(plt.Circle((0,0),.67,facecolor='#edf1f5',edgecolor='#8698a5',lw=.52))
g.add_patch(Arc((0,0),1.34,.40,theta1=179,theta2=361,color='#8698a5',lw=.47))
g.add_patch(Arc((0,0),1.34,.40,theta1=1,theta2=179,color='#8698a5',lw=.47,ls='dashed'))
g.plot([0,0],[-.88,1.04],lw=.87,c='#222222')
b=np.deg2rad(36)
g.plot([-np.cos(b),np.cos(b)],[-np.sin(b),np.sin(b)],lw=.88,c='#222222')
g.add_patch(Arc((0,0),.84,.84,theta1=36,theta2=90,color='#455667',lw=.66))
g.text(-.16,.97,r'$q$',ha='right',va='center',fontsize=8.3)
g.text(.92,.65,r'$o$',ha='left',va='center',fontsize=8.3)
g.text(.495,.78,r'$\alpha$',ha='center',va='center',fontsize=8.2)
fig.savefig(here/'tilt_signed.pdf',metadata={"Creator":"Matplotlib","CreationDate":None})
plt.close(fig)
print('max absolute error of 721 signed projections',np.max(abs(num-h)))
