"""SO(3) tensor multiplicities at each lower-data multidegree.

Every variable of weight w is polar, of degree w-1 or w+1. Spatial parity
therefore selects odd total polynomial degree for either polar target.
"""
from collections import Counter
from functools import lru_cache


@lru_cache(None)
def symchar(j,k):
    a = [Counter({0:1})]+[Counter() for _ in range(k)]
    for m in range(-j,j+1):
        for r in range(1,k+1):
            for M,num in a[r-1].items():
                a[r][M+m] += num
    return a[k]


def channels(n):
    species = [(w,j) for w in range(1,n) for j in (w-1,w+1)]
    out = []
    def visit(i,left,factors,character,degree):
        if not left:
            if degree>=3 and degree%2:
                for L in (n-1,n+1):
                    mult = character[L]-character[L+1]
                    if mult:
                        out.append(dict(target=L, factors=factors, multiplicity=mult,
                                        magnetic_candidates=sum(character[m] for m in range(-L,L+1)),
                                        highest_weight_monomials=character[L]))
            return
        if i==len(species):
            return
        w,j=species[i]
        visit(i+1,left,factors,character,degree)
        for k in range(1,left//w+1):
            ch = Counter()
            for m,a in character.items():
                for h,b in symchar(j,k).items():
                    ch[m+h] += a*b
            visit(i+1,left-w*k,factors+[(w,j,k)],ch,degree+k)
    visit(0,n,[],Counter({0:1}),0)
    return out
