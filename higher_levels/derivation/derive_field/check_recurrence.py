"""Check all 16 Einstein-Maxwell and staticity rows, including the full cubic solution.

Uses coefficientwise exact field arithmetic, independent of the data tables.
The log column L'(n)K is obtained by symmetric radial evaluation about n of
the order-two pencil L(z), applied to the entire log jet. The two resonant
ordinary scalar data are fixed at zero. Special low spins are then checked
by direct integer-c representation bounds and by repeated, uncompressed raising.
"""
from contextlib import contextmanager
from fractions import Fraction
from pathlib import Path
import json
import sys
import sympy as sp
from sympy.polys.fields import field

sys.dont_write_bytecode = True
out = Path(__file__).resolve().parent
sys.path.insert(0,str(out))
import derive as d


def zero(rows,name):
    nonzero = {k:len(v.d) for k,v in rows.items() if v}
    assert not nonzero,(name,nonzero)


@contextmanager
def shifted_final(z):
    original=d.Jet.rad
    def radial(self,weight):
        return original(self,weight)+self.grade(2,1).times(z)
    d.Jet.rad=radial
    try:
        yield
    finally:
        d.Jet.rad=original


def pure_kernel(logs,rad):
    z=d.Jet()
    a=logs[0]+logs[1]
    b=logs[0].times(-2)+logs[1].times(2*(rad-1)/(rad+2))
    pp,pm=[b.angular(s).times(d.unit/(rad-1)) for s in (1,-1)]
    cp,cm=[p.angular(s).times(2/rad) for s,p in ((1,pp),(-1,pm))]
    return [b,a,pp,pm,z,cp,cm]


def ordinary(src,rad,allowed):
    trace=src["E11"].times(2/(rad*(rad-1)))
    p0p,p0m=[src[k].times(-1/(rad-1)) for k in ("static+","static-")]
    div=(p0p.angular(-1)+p0m.angular(1)).half()
    u=trace.times(rad/2)-src["E01"]-div.times((rad+1)/2)
    v=trace.times(rad/2)-src["M0"]-div
    b,a=d.Jet(),d.Jet()
    for J in allowed:
        up,vp=u.project(J,allowed),v.project(J,allowed)
        A,B,C,D=d.scalar_system(rad,J)
        det=A*D-B*C
        if J in (rad-1,rad+1):
            assert not det
            bj=vp.times(1/C)
            assert not (up-bj.times(A))
            b=b+bj
        else:
            b=b+(up.times(D)-vp.times(B)).times(1/det)
            a=a+(vp.times(A)-up.times(C)).times(1/det)
    pp,pm=[p+b.angular(s).times(1/(rad-1)) for s,p in ((1,p0p),(-1,p0m))]
    cp,cm=[p.angular(s).times(2/rad)+src[k].times(2/(rad*(rad+1)))
           for s,p,k in ((1,pp,"E22"),(-1,pm,"E33"))]
    return [b,a,pp,pm,trace,cp,cm]


def check_all(tower,c):
    d.rad_c=c
    d.tidal_j=c+(-1 if tower=="mp" else 1)
    d.unit=c/c
    bg=[d.Jet.const(v) for v in d.BACKGROUND]
    q,t=d.linear("Q",tower,include_monopole=True),d.linear("T",tower)
    ys=d.add_fields(d.add_fields(bg,q),t)
    zero(d.only_source(ys,1,0),"Q")
    zero(d.only_source(ys,0,1),"T")
    qq=d.induced(d.only_source(d.add_fields(bg,q),2,0),d.sc(2),list(map(d.sc,(0,2,4))))
    qt=d.induced(d.only_source(ys,1,1),c+1,d.candidate_spins(d.tidal_j,2))
    ys=d.add_fields(d.add_fields(ys,qq),qt)
    zero(d.only_source(ys,2,0),"Q^2")
    zero(d.only_source(ys,1,1),"QT")
    cubic=d.only_source(ys,2,1)
    allowed=d.candidate_spins(d.tidal_j,4)
    n=c+2
    logs=[d.cubic_log(cubic,n,L,allowed) for L in (n-1,n+1)]
    assert all(d.MONOPOLE not in key[0] for poly in logs for key in poly.d), 'monopole enters log'
    log_fields=pure_kernel(logs,n)
    log_sol=d.add_fields(bg,log_fields)
    zero(d.only_source(log_sol,2,1),"L(n)K")
    with shifted_final(1):
        plus=d.only_source(log_sol,2,1)
    with shifted_final(-1):
        minus=d.only_source(log_sol,2,1)
    slope={k:(plus[k]-minus[k]).half() for k in cubic}
    extended={k:v+slope[k] for k,v in cubic.items()}
    regular=ordinary(extended,n,allowed)
    res=d.only_source(d.add_fields(ys,regular),2,1)
    zero({k:v+slope[k] for k,v in res.items()},"full coefficient at Q^2 T")
    return logs


def main():
    _,cc=field("c",sp.QQ)
    formulas=json.loads((out/"all_m.json").read_text())
    cvar,mvar=sp.symbols("c m")
    form={k:[sp.sympify(x,locals={"c":cvar,"m":mvar}) for x in v] for k,v in formulas.items()}
    log={}
    for tower in ("mp","black"):
        check_all(tower,cc)
        log[tower]={"generic_c_six_groups_of_16_zero_residuals":True,"sQT_and_s2T_identically_absent_generic_c":True}
        print(tower,"generic c, all 16 equations at six grades/coefficients: pass",flush=True)
        count=0
        for c in range(2,11):
            j=c+(-1 if tower=="mp" else 1)
            logs=check_all(tower,Fraction(c))
            for row,(p,L) in enumerate(zip(logs,(c+1,c+3))):
                for m,x in enumerate(d.output_modes(p,Fraction(L),samples=j)):
                    assert x==form[tower][row].subs({cvar:c,mvar:m}),(c,m,L,x)
                    count+=1
        log[tower]["integer_c_2_to_10_direct_raising_entries_including_m0"]=count
        print(tower,"c=2,...,10 direct raising and all residuals:",count,"entries pass",flush=True)
    (out/"residual_checks.json").write_text(json.dumps(log,indent=2)+"\n")


if __name__=="__main__":
    main()

