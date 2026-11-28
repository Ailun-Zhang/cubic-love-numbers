"""Linearized static Einstein-Maxwell (reduced 3D form) about the inner background
V0=t^2-1, Phi0=t, gbar0=dt^2+(t^2-1)dOmega^2, polar gauge, axisymmetric harmonic Y=P_l(x).
Unknown radial functions p,q (dV,dPhi), kap, gam (trace and TF parts of dy)."""
from pathlib import Path
import sympy as sp
t,x,eps=sp.symbols('t x epsilon')
def run(l):
    p,q,kap,gam=[sp.Function(n)(t) for n in ['p','q','kap','gam']]
    Y=sp.legendre(l,x)
    # coordinates (t,x,phi); round sphere: dx^2/(1-x^2)+(1-x^2)dphi^2
    f=t**2-1
    # TF tensor D_A D_B Y - (1/2) Omega Lap Y for axisymmetric Y in (x,phi):
    # components: T_xx = (1/(1-x^2)) * tau,  T_phiphi = -(1-x^2)*tau, with tau = (1-x^2) Y'' + ... compute directly
    Om=sp.diag(1/(1-x**2),1-x**2)
    co=[x,sp.Symbol('phi')]
    # Christoffels of round sphere
    Oi=Om.inv()
    def Gam(a,b,c):
        return sum(Oi[a,d]*(sp.diff(Om[d,b],co[c])+sp.diff(Om[d,c],co[b])-sp.diff(Om[b,c],co[d])) for d in range(2))/2
    dY=[sp.diff(Y,c) for c in co]
    DDY=sp.Matrix(2,2,lambda a,b: sp.diff(dY[a],co[b])-sum(Gam(c,a,b)*dY[c] for c in range(2)))
    lap=sum(Oi[a,b]*DDY[a,b] for a in range(2) for b in range(2))
    TF=sp.simplify(DDY-Om*lap/2)
    V=f+eps*p*Y; Ph=t+eps*q*Y
    y=f*(Om*(1+eps*kap*Y)+eps*2*gam*TF)
    g=sp.zeros(3,3); g[0,0]=1
    for a in range(2):
        for b in range(2): g[a+1,b+1]=y[a,b]
    X=[t]+co
    gi=g.inv()
    gi=gi.applyfunc(lambda e: sp.series(e,eps,0,2).removeO())
    def G3(a,b,c):
        return sum(gi[a,d]*(sp.diff(g[d,b],X[c])+sp.diff(g[d,c],X[b])-sp.diff(g[b,c],X[d])) for d in range(3))/2
    Gm=[[[sp.expand(sp.series(sp.together(G3(a,b,c)),eps,0,2).removeO()) for c in range(3)] for b in range(3)] for a in range(3)]
    def Ric(b,c):
        e=sum(sp.diff(Gm[a][b][c],X[a])-sp.diff(Gm[a][b][a],X[c]) for a in range(3))
        e+=sum(Gm[a][a][d]*Gm[d][b][c]-Gm[a][c][d]*Gm[d][b][a] for a in range(3) for d in range(3))
        return e
    dV=[sp.diff(V,c) for c in X]; dP=[sp.diff(Ph,c) for c in X]
    def lapl(F):
        dF=[sp.diff(F,c) for c in X]
        return sum(gi[a,b]*(sp.diff(dF[a],X[b])-sum(Gm[c][a][b]*dF[c] for c in range(3))) for a in range(3) for b in range(3))
    def dot(A,B): return sum(gi[a,b]*A[a]*B[b] for a in range(3) for b in range(3))
    E1=V*lapl(V)-dot(dV,dV)-2*V*dot(dP,dP)
    E2=V*lapl(Ph)-dot(dV,dP)
    eqs={'E1':E1,'E2':E2}
    for (a,b,nm) in [(0,0,'tt'),(0,1,'tx'),(1,1,'xx'),(2,2,'pp')]:
        eqs[nm]=2*V**2*Ric(a,b)-dV[a]*dV[b]+4*V*dP[a]*dP[b]
    out={}
    for nm,e in eqs.items():
        e0=sp.simplify(e.subs(eps,0))
        e1=sp.simplify(sp.diff(e,eps).subs(eps,0))
        assert e0==0,(nm,e0)
        out[nm]=sp.factor(e1)
    return out
if __name__=='__main__':
    import pickle,sys
    res={}
    for l in [1,2,3]:
        res[l]=run(l)
        print('l=',l)
        for k,v in res[l].items(): print('  ',k,':',v)
    pickle.dump(res,open(Path(__file__).resolve().parent / 'lin_inner.pkl','wb'))
