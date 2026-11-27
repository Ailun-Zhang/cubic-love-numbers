"""Exact multivariate static RN tides. Run with Python 3.10+ (standard library).

python -B rn_tides.py --catalog channels.txt > rn_tides.log
python -B rn_tides.py --mode B2 B2 B2

s=r/M, x=cos(theta). F_l (A_l in the text) is the fast tower, B_l the slow.
h=H/s, q=s B, H_0=1, B_0=0. The full physical null coordinates are
a=h+1, b=q/(1+q). At amplitude word alpha, H and B carry s^W_alpha.
No expansion/truncation in the RN monopole or in its radial Taylor tail.
"""

import argparse
import itertools
import math
from collections import Counter
from fractions import Fraction
from functools import cache


class Poly:
    """Small dense polynomial in x with an integer numerator and common denominator."""

    __slots__ = ("n", "d")

    def __init__(self, numer=(), denom=1):
        nums = list(numer)
        while nums and nums[-1] == 0:
            nums.pop()
        g = math.gcd(denom, *nums) if denom != 1 else 1
        if g != 1:
            nums = [v // g for v in nums]
        self.n = tuple(nums)
        self.d = denom // g

    @classmethod
    def fractions(cls, vals):
        den = math.lcm(*(v.denominator for v in vals))
        return cls((v.numerator * (den // v.denominator) for v in vals), den)

    def __eq__(self, other):
        return isinstance(other, Poly) and (self.n, self.d) == (other.n, other.d)

    def __add__(self, other):
        if not self.n:
            return other
        if not other.n:
            return self
        g = math.gcd(self.d, other.d)
        a, b = other.d // g, self.d // g
        out = [a * v for v in self.n]
        out.extend([0] * (len(other.n) - len(out)))
        for i, v in enumerate(other.n):
            out[i] += b * v
        return Poly(out, self.d * a)

    def scale(self, n, d=1):
        if not n or not self.n:
            return ZERO
        return Poly((n * v for v in self.n), d * self.d)

    def __sub__(self, other):
        return self + other.scale(-1)

    def __mul__(self, other):
        if not self.n or not other.n:
            return ZERO
        vals = [0] * (len(self.n) + len(other.n) - 1)
        for i, a in enumerate(self.n):
            if a:
                for j, b in enumerate(other.n):
                    vals[i + j] += a * b
        return Poly(vals, self.d * other.d)

    def deriv(self):
        return Poly((i * self.n[i] for i in range(1, len(self.n))), self.d)

    def at(self, x):
        return Fraction(sum(v * x**i for i, v in enumerate(self.n)), self.d)

    def shift(self, n=1):
        return Poly((0,) * n + self.n, self.d) if self.n else ZERO

    def sin2(self):
        return self - self.shift(2)

    def __repr__(self):
        return f"{list(self.n)}/{self.d}"


ZERO, ONE = Poly(), Poly([1])


@cache
def legendre(l):
    if l == 0:
        return ONE
    if l == 1:
        return ONE.shift()
    return legendre(l - 1).shift().scale(2*l-1, l) - legendre(l-2).scale(l-1, l)


def dfactorial(k):
    return math.prod(range(k, 0, -2))


@cache
def moment(j, l):
    """P_l coefficient of x^j for matching parity and j >= l."""
    return Fraction((2*l+1)*math.factorial(j), dfactorial(j-l)*dfactorial(j+l+1))


def projection(poly, l):
    return sum((p * moment(j, l) for j, p in enumerate(poly.n)
                if p and j >= l and (j-l) % 2 == 0), Fraction()) / poly.d


def lap(s, f):
    return f.scale(s*(s+1)) + f.deriv().sin2().deriv()


def invert(s, src):
    """Solve L_s f = src. Test the actual cokernel before choosing a free mode."""
    if not src.n:
        return ZERO
    if s < len(src.n):
        assert projection(src, s) == 0, ("resonant projection", s, src)
    rhs = [Fraction(v, src.d) for v in src.n]
    out = [Fraction()] * len(rhs)
    for j in reversed(range(len(rhs))):
        pivot = s*(s+1) - j*(j+1)
        if pivot:
            out[j] = rhs[j] / pivot
        else:
            assert rhs[j] == 0, ("singular Legendre pivot", s, j, rhs[j])
        if j >= 2:
            rhs[j-2] -= j*(j-1)*out[j]
    f = Poly.fractions(out)
    v = projection(f, s)
    if v:
        f = f - legendre(s).scale(v.numerator, v.denominator)
    assert lap(s, f) == src
    return f


class Jet:
    __slots__ = ("f", "dx", "rd", "lap")

    def __init__(self, s, f):
        self.f, self.dx, self.rd, self.lap = f, f.deriv(), f.scale(s), lap(s, f)


def splits(word):
    # Base-eight slots are ample through order five. Each ordered split appears once.
    powers = [[n * (1 << (3*i)) for n in range(count+1)]
              for i, count in Counter(word).items()]
    key = sum(1 << (3*i) for i in word)
    return key, [(n, key-n) for n in map(sum, itertools.product(*powers))]


def sigma_source(jets, pairs):
    """f Delta f - 2 (grad f)^2 with the common radial power removed."""
    val, tang = ZERO, ZERO
    for i, j in pairs:
        a, b = jets[i], jets[j]
        val = val + a.f * b.lap - (a.rd * b.rd).scale(2)
        tang = tang + a.dx * b.dx
    return val - tang.sin2().scale(2)


def selected(ls, w):
    total = sum(ls)
    lo = max(total % 2, 2*max(ls)-total)
    # Positive full-background descendants n=w+j, j>=0. No cutoff on descendants.
    return [(l, l+sign, tag) for l in range(lo, total+1, 2)
            for sign, tag in ((1, "F"), (-1, "B")) if l+sign >= w]


def add_power_row(table, key, base, proper, order):
    # Powers of zero-constant series; no factorials in ordinary amplitude coefficients.
    row = [ZERO, base]
    for j in range(2, order+1):
        row.append(sum((table[i][1] * table[k][j-1] for i, k in proper
                        if len(table[k]) >= j), ZERO))
    table[key] = row


def full_fields(k, key, hp, bp, hbp):
    """U-U_RN and Phi/Phi_RN-1 as s^W * sum_j poly[j] s^j/(1+s)^k."""
    u, p = [ZERO]*(2*k+2), [ZERO]*(2*k+2)

    def add(buf, coeff, shift, binom):
        if coeff.n:
            for v in range(binom+1):
                buf[v+shift] = buf[v+shift] + coeff.scale(math.comb(binom, v))

    for j in range(1, k+1):
        sign = (-1)**j
        add(u, hbp[key][j].scale(-1, j), 0, k)  # log(1-H B)
        add(u, hp[key][j].scale(sign, j), 0, k-j)
        add(u, bp[key][j].scale(sign, j), j, k)
        add(p, hp[key][j].scale(sign), 0, k-j)
        add(p, bp[key][j].scale(-sign), j-1, k+1)
    return u, p


def intervals(values):
    if not values:
        return "-"
    runs = []
    for _, grp in itertools.groupby(enumerate(sorted(values)), lambda z: z[1]-z[0]):
        seq = [v for i, v in grp]
        runs.append(str(seq[0]) if len(seq) == 1 else f"{seq[0]}..{seq[-1]}")
    return ",".join(runs)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--order", type=int, choices=range(1, 6), default=5)
    cli.add_argument("--catalog", help="write every monomial and kinematically allowed resonance")
    cli.add_argument("--mode", nargs="+", help="print exact full radial coefficient for this seed word")
    opts = cli.parse_args()
    seeds = [(f"F{l}", l, l+1) for l in range(7)] + [(f"B{l}", l, l-1) for l in range(2, 7)]
    wanted = sorted(opts.mode or [])
    if wanted and (len(wanted) > opts.order or set(wanted) - {a[0] for a in seeds}):
        cli.error("choose 1..order labels from F0..F6 and B2..B6")
    cat = open(opts.catalog, "w", encoding="ascii") if opts.catalog else None
    if cat:
        print("word | W | candidates F(L,n=L+1) B(L,n=L-1); j=n-W; '-' means none.", file=cat)
        print("n is the power in U and relative Phi. Absolute Phi first carries n+1. "
              "Each listed logarithmic coefficient is exactly zero.", file=cat)
    h, b = {0: Jet(-1, ONE)}, {0: Jet(1, ZERO)}
    eh, eb = {0: ONE.scale(-2)}, {0: ZERO}
    hq, den = {0: ZERO}, {0: ZERO}  # den = 1-(1-hq)^2
    kr, kx = {0: ZERO}, {0: ZERO}
    hp, bp, hbp = {}, {}, {}
    print("12 independent amplitudes; M>0, s=r/M; no numerical substitutions.")
    print("F_l: l=0..6, c=l+1; B_l: l=2..6, c=l-1. Full RN a=h+1, b=q/(1+q).")
    print("Every polynomial solve tests the Legendre Fredholm projection and substitutes the answer.")
    print("Every kappa coefficient tests both quadratures and elementary flatness at both poles.")
    for k in range(1, opts.order+1):
        count = Counter()
        unions = {tag: set() for tag in ("F", "B")}
        for word in itertools.combinations_with_replacement(range(len(seeds)), k):
            labels, ls, cs = zip(*(seeds[i] for i in word))
            w = sum(cs)
            key, pairs = splits(word)
            proper = [(i,j) for i,j in pairs if i and j]
            eb[key] = sigma_source(b, proper)  # b has zero background
            rhs_b = eb[key] + sum((h[i].f * eb[j] for i,j in proper), ZERO)
            f_b = invert(w+1, rhs_b)
            if k == 1 and labels[0][0] == "B":
                f_b = legendre(ls[0])
            b[key] = Jet(w+1, f_b)
            rhs_h = f_b.scale(-2) + sum((b[i].f * eh[j] for i,j in proper), ZERO)
            f_h = invert(w-1, rhs_h)
            if k == 1 and labels[0][0] == "F":
                f_h = legendre(ls[0])
            h[key] = Jet(w-1, f_h)
            assert b[key].lap == rhs_b and h[key].lap == rhs_h
            eh[key] = sigma_source(h, pairs) if k < opts.order else ZERO
            hq[key] = sum((h[i].f * b[j].f for i,j in pairs), ZERO)
            den[key] = hq[key].scale(2) - sum((hq[i]*hq[j] for i,j in proper), ZERO)
            aa, cc, ac = ZERO, ZERO, ZERO
            for i,j in pairs:
                a, v = h[i], b[j]
                aa = aa + a.rd * v.rd
                cc = cc + a.dx * v.dx
                ac = ac + a.rd * v.dx + a.dx * v.rd
            diff = (aa - cc.sin2()).scale(4)
            dr = (diff-ac.shift().scale(4)).sin2()
            dx = diff.shift()+ac.sin2().scale(4)
            kr[key] = dr + sum((den[i]*kr[j] for i,j in proper), ZERO)
            kx[key] = dx + sum((den[i]*kx[j] for i,j in proper), ZERO)
            kappa = kr[key].scale(1, w)
            assert kappa.deriv() == kx[key] and kappa.at(1) == kappa.at(-1) == 0
            add_power_row(hp, key, f_h, proper, k)
            add_power_row(bp, key, f_b, proper, k)
            add_power_row(hbp, key, hq[key], proper, k)
            u, p = full_fields(k, key, hp, bp, hbp)
            assert all(len(t.n) <= sum(ls)+1 for t in u+p)
            assert all(not v for t in u+p for i,v in enumerate(t.n) if (sum(ls)-i)%2)
            channels = selected(ls, w)
            for l,n,tag in channels:
                unions[tag].add(l)
                count[tag] += 1
                count["leading" if n == w else "descendant"] += 1
            if cat:
                items = " ".join(f"{tag}({l},{n})" for l,n,tag in channels)
                print(f"{'*'.join(labels)} | {w} | {items or '-'}", file=cat)
            if wanted == sorted(labels):
                print(f"{'*'.join(labels)}: arrays in ascending x powers, each with its denominator.")
                for name, row in [("U-U_RN", u), ("Phi/Phi_RN-1", p)]:
                    print(name, f"= s^{w}/(1+s)^{k} times", [(j,t) for j,t in enumerate(row) if t.n])
                print("kappa =", f"s^{w} times", kappa)
            count["words"] += 1
        print(f"k={k} words={count['words']} F={count['F']} B={count['B']} "
              f"leading={count['leading']} descendants={count['descendant']} "
              f"F_L={intervals(unions['F'])} B_L={intervals(unions['B'])} "
              f"log coefficients(U,Phi,kappa)=(0,0,0)", flush=True)
    if cat:
        cat.close()


if __name__ == "__main__":
    main()
