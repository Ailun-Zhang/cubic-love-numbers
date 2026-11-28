"""Momentum constraint R_sA = S_sA of the reduced system, evaluated on the k^2-extended solution at every order."""
from run_k2 import *
import run_k2


def momentum(h, b, sphere, shape):
    determinant, inv_det, gi = geometry(sphere)
    dg = [[[sphere[a][c].angle(e) for e in range(2)] for c in range(2)] for a in range(2)]
    Gam = [[[sum(gi[a][f]*(dg[f][c][e]+dg[f][e][c]-dg[c][e][f]) for f in range(2))*QQ(1, 2)
             for e in range(2)] for c in range(2)] for a in range(2)]
    den = (1-h*b).inv()
    uh, ub = h.D()-h, b.D()+b
    trL = shape[0][0]+shape[1][1]
    out = []
    for A in range(2):
        div = Jet({})
        for B in range(2):
            div = div + shape[B][A].angle(B)
            for C in range(2):
                div = div + Gam[B][B][C]*shape[C][A] - Gam[C][B][A]*shape[B][C]
        out.append(div - trL.angle(A) - 4*(uh*b.angle(A)+ub*h.angle(A))*den*den)
    return out


if __name__ == "__main__":
    q = (3*x*x-1)/2 + (1-x*x)*(u**2+u**(-2))
    for kind, d2 in (('O', x*(1-x*x)*(u**2-u**(-2))/2 + (5*x**3-3*x)/2), ('D', x)):
        res = run(q, d2, kind, verbose=False)
        # need h: reconstruct from phi and b is awkward; rerun returns h and b
        P = momentum(res['h'], res['b'], res['sphere'], res['shape'])
        keys = sorted(all_orders)
        bad = [k for k in keys if any(P[A][k] for A in range(2))]
        print(kind, ": momentum constraint violated at orders:", bad)
