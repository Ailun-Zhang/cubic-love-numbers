"""Independent full-RN recursion in the lapse inverse T and electric difference Y.

Run: python -B -u rn_full_check.py > rn_full_check.log
T=exp(-U), Y=Phi-exp(U), T0=1+1/s, s=r/M. Both full-background equations
are solved directly as finite Laurent polynomials at each amplitude order.
The only shared code with rn_tides is rational polynomial arithmetic, angular
moments and seed bookkeeping. This solver diagonalizes in the Legendre basis.
"""

import itertools
from collections import Counter
from functools import cache
from rn_tides import ONE, ZERO, lap, legendre, projection, splits


def accum(table, key, value):
    total = table.get(key, ZERO) + value
    if total.n:
        table[key] = total
    else:
        table.pop(key, None)


def product(a, b, dest, scale=1):
    for m, u in a.items():
        for n, v in b.items():
            accum(dest, m+n, (u*v).scale(scale))


class Field:
    def __init__(self, terms):
        self.f = terms
        self.rd = {j: v.scale(j) for j,v in terms.items() if j}
        self.dx = {j: t for j,v in terms.items() if (t := v.deriv()).n}


def gradients(left, right, pairs):
    radial, tang = {}, {}
    for i,j in pairs:
        if not (i in left and j in right):
            continue
        product(left[i].rd, right[j].rd, radial)
        product(left[i].dx, right[j].dx, tang)
    for n,v in tang.items():
        accum(radial, n, v.sin2())
    return radial


@cache
def inv_monomial(s, j):
    # P_L expansion of x^j with the kernel removed.
    ans = ZERO
    unit = ONE.shift(j)
    for l in range(j%2, j+1, 2):
        if s*(s+1) != l*(l+1):
            c = projection(unit,l) / (s*(s+1)-l*(l+1))
            ans = ans + legendre(l).scale(c.numerator, c.denominator)
    return ans


def solve(source):
    result = {}
    for s, poly in source.items():
        assert s >= 0 and projection(poly, s) == 0, ("Fredholm obstruction", s, poly)
        f = sum((inv_monomial(s,j).scale(v,poly.d)
                 for j,v in enumerate(poly.n) if v), ZERO)
        assert lap(s, f) == poly
        if f.n:
            result[s] = f
    return result


@cache
def angular_product(degrees):
    """All zonal product channels by successive two-factor Gaunt selection."""
    if len(degrees) == 1:
        return frozenset(degrees)
    last = degrees[-1]
    return frozenset(l for prev in angular_product(degrees[:-1])
                     for l in range(abs(prev-last), prev+last+1, 2))


def main():
    seeds = [("F",l,l+1) for l in range(7)] + [("B",l,l-1) for l in range(2,7)]
    t, y = {0:Field({-1:ONE,0:ONE})}, {0:Field({})}
    yy, ty, ly = {0:{}}, {0:{}}, {0:{}}
    tt = {0:{-2:ONE,-1:ONE.scale(2),0:ONE}}
    print("Direct unshifted T=exp(-U), Y=Phi-exp(U) equations. T0=1+1/s, Y0=0.")
    print("At k>=2 the independent regular kernel components of T and Y are set to zero.")
    print("Targets count seed monomial / tower / L / n. 'Nonempty RHS' means the entire")
    print("angular source at the radial power is nonzero before its P_L projection.")
    overall = Counter()
    for k in range(1,6):
        counts = Counter()
        for word in itertools.combinations_with_replacement(range(12), k):
            key, pairs = splits(word)
            family, ls, cs = zip(*(seeds[i] for i in word))
            proper = [(i,j) for i,j in pairs if i and j]
            yy[key] = gradients(y,y,proper)
            source_y = {}
            for i,j in pairs:
                if i in t:
                    product(t[i].f, yy[j], source_y, -1)
            ly[key] = source_y
            yf = solve(source_y)
            if k==1 and family[0]=="B":
                yf[ls[0]] = legendre(ls[0]).scale(2)
            y[key] = Field(yf)
            ty[key] = gradients(t,y,pairs)
            source_t = {}
            for i,j in pairs:
                if i in t:
                    product(t[i].f,ty[j],source_t,2)
                if i in tt:
                    product(tt[i],ly[j],source_t)
            tf = solve(source_t)
            if k==1:
                # T has the same free P_l term for B_l and F_l in this seed basis.
                accum(tf,ls[0],legendre(ls[0]))
            t[key] = Field(tf)
            if k<5:
                tt[key] = {}
                for i,j in pairs:
                    product(t[i].f,t[j].f,tt[key])
            w = sum(cs)
            assert all(n >= w-1 for n in tf) and all(n >= w+1 for n in yf)
            for l in angular_product(ls):
                for n,source in ((l+1,source_t),(l-1,source_y)):
                    if n >= w:
                        src = source.get(l,ZERO)
                        assert projection(src,l)==0
                        counts["targets"] += 1
                        counts["nonempty"] += bool(src.n)
            counts["words"] += 1
        overall.update(counts)
        print(f"k={k} words={counts['words']} targets={counts['targets']} "
              f"nonempty_RHS={counts['nonempty']} failed_projections=0", flush=True)
    print(f"TOTAL words={overall['words']} targets={overall['targets']} "
          f"nonempty_RHS={overall['nonempty']} failed_projections=0")


if __name__=="__main__":
    main()
