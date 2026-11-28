"""Check small c directly in the quotient, using the *finite* harmonic ladder."""
from collections import Counter
from functools import lru_cache

from pathlib import Path
import json
import sys
import time
import sympy as sp
from sympy.polys.fields import field

HERE = Path(__file__).resolve().parent
sys.dont_write_bytecode = True
sys.path.insert(0, str(HERE))
import symbolic_polar as check

rec = check.rec


def finite_ladder(c, unit):
    @lru_cache(None)
    def multiply(p, h, k, m):
        ell = k*c+h
        assert p >= 0 and ell >= m
        if p == 0:
            return {h: unit}
        prev = multiply(p-1,h,k,m)
        out = {}
        for d, v in prev.items():
            j = k*c+d
            up = unit*((j+1)**2-m*m)/((j+1)*(2*j+1))
            rec.put(out,d+1, v*(2*p-1)*up/p)
            if j > m:
                down = unit*j/(2*j+1)
                rec.put(out,d-1,v*(2*p-1)*down/p)
        if p>1:
            for d,v in multiply(p-2,h,k,m).items():
                rec.put(out,d, -v*(p-1)/p)
        return out
    return multiply


def main():
    # Constant rational functions provide the exact arithmetic class expected
    # by the quotient recurrence, including its .as_expr() formatter.
    K, _ = field("dummy", sp.QQ)
    totals=Counter()
    timings={}
    for c in range(2,9):
        start=time.perf_counter()
        rec.K, rec.one, rec.zero, rec.c=K,K.one,K.zero,c*K.one
        rec.multiply_zonal=finite_ladder(c,K.one)
        for tower, ell in (("mp",c-1),("black",c+1)):
            for m in range(1,ell+1):
                low,high,_=rec.solve(tower,m)
                expected=check.formula(c*K.one,m,tower)
                assert (low,high)==expected, (tower,c,m,low,high,expected)
                totals[c]+=2
        timings[c]=round(time.perf_counter()-start,3)
        print(c,totals[c],timings[c],flush=True)
    result={"mode_projection":"forbid every step below |m|",
            "exact_entries_by_level":dict(totals),"seconds_by_level":timings}
    (HERE/"finite_polar.json").write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")


if __name__=="__main__":
    main()

