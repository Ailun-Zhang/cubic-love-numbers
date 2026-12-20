"""Logarithmic response for the correlated real quadrupole and octupole.
Markers use fresh radial field-equation solutions in shape_samples.csv.
"""
from pathlib import Path
from fractions import Fraction
import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import LogLocator, NullFormatter
import pubstyle
root=Path(__file__).resolve().parent
def proj(u,z):
    a=16*z**2*(4+z**2)/11025
    b=8*(2744+1541*z**2+170*z**4)/1091475
    return (1-z*z)**3.5*((3/5)*a*u**2+(5/63)*b*u**4)
t=np.geomspace(1e-3,1,600)
with (root/'data'/'shape_samples.csv').open(encoding="ascii",newline="") as f:
    raw=list(csv.DictReader(f))
ut=np.array([float(Fraction(r['deformation'])) for r in raw])
pubstyle.apply(8.25)
plt.rcParams.update({"pdf.fonttype":42,"axes.axisbelow":True,"axes.spines.top":False,"axes.spines.right":False,"xtick.top":False,"ytick.right":False})
fig=plt.figure(figsize=(3.375,2.22))
ax=fig.add_axes([.193,.21,.766,.757])
ax.set_xscale('log');ax.set_yscale('log')
ax.set_xlim(.00094,1.05);ax.set_ylim(5.e-16,4.e-3)
ax.set_xticks([.001,.01,.1,1]);ax.set_xticklabels([r'$10^{-3}$',r'$10^{-2}$',r'$10^{-1}$',r'$1$'])
ax.set_yticks([10.**p for p in [-15,-12,-9,-6,-3]])
ax.xaxis.set_minor_locator(LogLocator(base=10,subs=[2,5],numticks=15))
ax.yaxis.set_minor_locator(LogLocator(base=10,subs=[1],numticks=23));ax.yaxis.set_minor_formatter(NullFormatter())
ax.grid(axis='y',which='major',color='#d6dce0',ls=(0,(1,2)),lw=.48)
ax.set_xlabel(r'shape parameter $\epsilon$',labelpad=1.8)
ax.set_ylabel(r'projected octupole $\mathcal{P}$',labelpad=0.6)
for charge,col,lin,pt,name in [(0.,'#104d83','-','o','P_z0'),(.03,'#ce5600',(0,(5,1.9)),'s','P_z003'),(.20,'#007962',(0,(3,1.7,1,1.7)),'^','P_z020')]:
    points=np.array([float(r[name]) for r in raw])
    err=np.max(abs(points/proj(ut,charge)-1));assert err<1e-13,err
    print(charge,err)
    ax.plot(t,proj(t,charge),c=col,lw=1.3,ls=lin)
    ax.plot(ut,points,marker=pt,linestyle='none',mec=col,mfc='white',ms=3.55,mew=.92,zorder=5)
    ax.plot([.0015,.0028],[{0.:2.6e-4,.03:1.3e-5,.20:6.5e-7}[charge]]*2,c=col,lw=1.2,ls=lin)
    ax.plot(.0020,{0.:2.6e-4,.03:1.3e-5,.20:6.5e-7}[charge],marker=pt,linestyle='none',mec=col,mfc='white',ms=3.28,mew=.88)
    ax.text(.0033,{0.:2.6e-4,.03:1.3e-5,.20:6.5e-7}[charge],{0.:r'$Q/M=0$',.03:r'$0.03$',.20:r'$0.20$'}[charge],color=col,va='center',ha='left',fontsize=8)
ax.text(.009,2.7e-7,r'$\propto\epsilon^2$',c='#007962',va='bottom',ha='left',fontsize=9)
ax.text(.009,6e-13,r'$\propto\epsilon^4$',c='#104d83',va='center',ha='left',fontsize=9)
fig.savefig(root/'figS1b_shape.pdf',metadata={"Creator":"Matplotlib","CreationDate":None})
fig.savefig(root/'figS1b_shape_300dpi.png',dpi=300)
plt.close(fig)
