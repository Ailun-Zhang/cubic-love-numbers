"""Turn the entire cubic scalar on the sphere into a closed formula for every m.

At the north pole of a unit axial Q only Q_0 is nonzero.  In D_+^m only
monomials Q_{-a} Q_{-b} T_{a+b}, 0<=a,b<=2, can reach Q_0^2 T_m.
"""
from math import comb
from pathlib import Path
import sys
import json
import sympy as sp
from sympy.polys.fields import field

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
from derive import run

out = Path(__file__).resolve().parent
m = sp.symbols("m", integer=True, nonnegative=True)


def falling(z, n):
    return sp.prod((z-i for i in range(n)), start=sp.S.One)


def general(poly, j, delta):
    L = j+delta
    # (j)_m/(L)_m = (L-m)_delta/(L)_delta for delta = L-j >= 0.
    ratio = falling(L-m,delta)/falling(L,delta)
    terms = []
    pole = {}
    for a in range(3):
        for b in range(a,3):
            k = a+b
            key = (tuple(sorted((-a,-b))),k)
            if key not in poly.d:
                continue
            p = sp.factor(poly.d[key].as_expr())
            pole[f"{a},{b}"] = str(p)
            terms.append(p*comb(2+a,a)*comb(2+b,b)*falling(m,k)/falling(j,k))
    return sp.factor(ratio*sum(terms)),pole


def main():
    _,cc = field("c",sp.QQ)
    c = cc.as_expr()
    all_results = {}
    pole_coeffs = {}
    for name,shift in (("mp",-1),("black",1)):
        j=c+shift
        logs=run(name,cc,return_full=True)
        all_results[name],pole_coeffs[name] = [],[]
        for target,p in zip((1,3),logs):
            expr,pole = general(p,j,target-shift)
            all_results[name].append(str(expr))
            pole_coeffs[name].append(pole)
            print(name,target,expr,flush=True)
    (out/"all_m.json").write_text(json.dumps(all_results,indent=2)+"\n")
    (out/"pole_coefficients.json").write_text(json.dumps(pole_coeffs,indent=2)+"\n")


if __name__ == "__main__":
    main()

