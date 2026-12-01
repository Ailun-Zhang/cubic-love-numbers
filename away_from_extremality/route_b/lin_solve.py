from pathlib import Path
import sympy as sp, pickle
t,x=sp.symbols('t x')
res=pickle.load(open(Path(__file__).resolve().parent / 'lin_inner.pkl','rb'))
pf,qf,kf,gf=[sp.Function(n)(t) for n in ['p','q','kap','gam']]
for l in [1,2,3]:
    eqs=res[l]
    deg=l+4
    pc=sp.symbols('p0:%d'%(deg+1)); qc=sp.symbols('q0:%d'%(deg+1)); kc=sp.symbols('k0:%d'%(deg+1))
    P=sum(pc[i]*t**i for i in range(deg+1)); Q=sum(qc[i]*t**i for i in range(deg+1)); K=sum(kc[i]*t**i for i in range(deg+1))
    allc=[]
    for nm,e in eqs.items():
        e=e.subs({gf:0}).doit()
        e=e.subs({pf:P,qf:Q,kf:K}).doit()
        e=sp.together(e); num=sp.numer(e)
        poly=sp.Poly(sp.expand(num),t,x)
        allc+=poly.coeffs()
    sol=sp.solve(allc,list(pc)+list(qc)+list(kc),dict=True)[0]
    Ps,Qs,Ks=[sp.factor(sp.expand(e.subs(sol))) for e in (P,Q,K)]
    free=sorted(set().union(*[e.free_symbols for e in (Ps,Qs,Ks)])-{t},key=str)
    print('l=',l,'free',free)
    for fsym in free:
        sub={s:(1 if s==fsym else 0) for s in free}
        print('   mode',fsym,': dV=',sp.factor(Ps.subs(sub)),' dPhi=',sp.factor(Qs.subs(sub)),' kap=',sp.factor(Ks.subs(sub)))
