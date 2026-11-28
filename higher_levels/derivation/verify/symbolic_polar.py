"""Check quotient recurrences with c and m *both* indeterminate.

This runs the polynomial recurrence program of derivation/polar/quotient.py without
loading its expected values, then compares with a separate factored expression.
It is a second all-m derivation alongside the full spin-equation calculation.
"""
import json
from pathlib import Path
import sys
import time
import sympy as sp
from sympy.polys.fields import field

HERE = Path(__file__).resolve().parent
sys.dont_write_bytecode = True
sys.path.insert(0, str(HERE.parent / "polar"))
import quotient as rec


def formula(c, m, tower):
    n = c + 1
    u = m*m
    def h(j):
        return ((j+1)**2-u)*((j+2)**2-u)
    if tower == "mp":
        diag = (-6*(n+3)*(2*(n-1)**2+7)*u*h(n-2) /
                (n*n*(n-1)*(n+1)*(2*n-3)*(2*n-1)*(2*n+1)*(2*n+3)))
        return (diag, 0*c)
    off = (18*(n-2)*(n+3)*u*(3*n*(n+1)-1-5*u) /
           (n*(n+1)**2*(2*n-1)*(2*n+1)*(2*n+3)**2))
    diag = (-6*(n-2)*(n+3)*(2*(n+2)**2+7)*u*h(n) /
            (n*(n+1)**3*(n+2)*(2*n+1)*(2*n+3)**2*(2*n+5)))
    return (off, diag)


def main():
    K, c, m=field("c,m", sp.QQ)
    rec.K, rec.c, rec.one, rec.zero = K, c, K.one, K.zero
    rec.multiply_zonal.cache_clear()
    out = {}
    for tower in ("mp", "black"):
        start=time.perf_counter()
        lo, hi, _=rec.solve(tower, m)
        expected=formula(c,m,tower)
        residuals = tuple(v-w for v,w in zip((lo,hi),expected))
        assert all(v==0 for v in residuals), (tower, residuals)
        out[tower]=dict(derived=[str(sp.factor(v.as_expr())) for v in (lo,hi)],
                        exact_residuals=[str(v) for v in residuals],
                        computation_seconds=round(time.perf_counter()-start,3))
        print(tower, out[tower], flush=True)
    (HERE / "symbolic_polar.json").write_text(json.dumps(out, indent=2)+"\n", encoding="utf-8")


if __name__=="__main__":
    main()

