# Polar form of the kappa quadrature: check that kappa_s and kappa_x/s are regular.
import sympy as sp
s,x=sp.symbols('s x',positive=True)
u=sp.Function('u')(s,x); w=sp.Function('w')(s,x)
rho=s*sp.sqrt(1-x**2); zeta=s*x
# chain rule: d/drho, d/dzeta in terms of d/ds, d/dx
# s_rho=rho/s, s_zeta=x ; x_rho=-x*rho/s^2, x_zeta=(1-x^2)/s
def dr(f): return sp.diff(f,s)*sp.sqrt(1-x**2)+sp.diff(f,x)*(-x*sp.sqrt(1-x**2)/s)
def dz(f): return sp.diff(f,s)*x+sp.diff(f,x)*(1-x**2)/s
pref=-2/(u-w)**2
frr=pref*2*dr(u)*dr(w); fzz=pref*2*dz(u)*dz(w); frz=pref*(dr(u)*dz(w)+dz(u)*dr(w))
kr=rho*(frr-fzz); kz=2*rho*frz
ks=sp.simplify(kr*sp.sqrt(1-x**2)+kz*x)          # d rho/ds, d zeta/ds
kx=sp.simplify(kr*(-s*x/sp.sqrt(1-x**2))+kz*s)   # d rho/dx, d zeta/dx
us,ux,ws,wx=sp.symbols('us ux ws wx'); D=sp.symbols('D')
rep={sp.diff(u,s):us,sp.diff(u,x):ux,sp.diff(w,s):ws,sp.diff(w,x):wx}
ks=sp.factor(ks.subs(rep).subs(u-w,D)); kx=sp.factor(kx.subs(rep).subs(u-w,D))
print('kappa_s =',ks); print('kappa_x =',kx)
