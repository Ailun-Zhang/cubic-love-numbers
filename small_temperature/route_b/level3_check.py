"""Level three, Q^3: no logarithm at k^0 (weight 3) and none at k^2 (weight 1) -> no k^5 response in the c=1 channels."""
import sys
import ext_k2
ext_k2.IMAX, ext_k2.JMAX, ext_k2.MMAX = 3, 0, 1
ext_k2.all_orders = {(i, 0, m) for i in range(4) for m in range(2)}
from ext_k2 import *
from itertools import product
import gauge_log
from gauge_log import gauge_vector, d

P2 = (3*x*x-1)/2
E2 = (1-x*x)*(u**2+u**(-2))/2
F2c = (1-x*x)*(u**2-u**(-2))/2


def degs_of(key):
    return list(range(0, 2*key[0]+1, 2))


ext_k2.degrees_of = degs_of


def run(q):
    b = Jet({}); h = Jet.constant(1)
    om = [[1/(1-x*x), zero], [zero, x*x-1]]
    sphere = [[Jet.constant(om[i][j]) if om[i][j] else Jet({}) for j in range(2)] for i in range(2)]
    shape = mat(lambda i, j: Jet({}))
    h.v[(0, 0, 1)] = field3(QQ(1, 4)); b.v[(0, 0, 1)] = field3(QQ(1, 4))
    for i in range(2):
        sphere[i][i].v[(0, 0, 1)] = -om[i][i]
        shape[i][i].v[(0, 0, 1)] = one
    cY = 4*q
    ex = {'h': (-QQ(1, 8), QQ(1, 16)), 'b': (QQ(1, 8), -QQ(1, 8)), 'sphere': (1, -1), 'shape': (QQ(1, 2), 0)}
    for m in (0, 1):
        key = (1, 0, m)
        h.v[key] = ex['h'][m]*cY; b.v[key] = ex['b'][m]*cY
        for i in range(2):
            sphere[i][i].v[key] = ex['sphere'][m]*cY*om[i][i]
            if ex['shape'][m]:
                shape[i][i].v[key] = ex['shape'][m]*cY

    def residuals(key):
        eb, em, ey, eh, ham = scalar_equations(h, b, sphere, shape, with_ham=True)
        return [eb[key], eh[key], ham[key]] + [em[i][j][key] for i in range(2) for j in range(2)] + \
               [ey[i][j][key] for i in range(2) for j in range(2)]
    for key in [(0, 0, 1), (1, 0, 0), (1, 0, 1)]:
        assert not any(residuals(key))
    for key in [(2, 0, 0), (3, 0, 0), (2, 0, 1), (3, 0, 1)]:
        w = weight(key)
        eb = scalar_equations(h, b, sphere, shape)[0]
        b.v[key] = ext_k2.scalar_solve(eb[key], key, w+1, 'b')
        em = scalar_equations(h, b, sphere, shape)[1]
        for i, j in product(range(2), repeat=2):
            val = radial_solve(em[i][j][key], w+1)
            if val:
                shape[i][j].v[key] = val
        ey = scalar_equations(h, b, sphere, shape)[2]
        for i, j in product(range(2), repeat=2):
            val = radial_solve(ey[i][j][key], w)
            if val:
                sphere[i][j].v[key] = val
        if w == 0:
            ham0 = scalar_equations(h, b, sphere, shape, with_ham=True)[4][key]
            c = zero
            for ell in degs_of(key):
                comp = project(ham0, degs_of(key), ell)
                c += -comp/(2-ell*(ell+1))
            for i in range(2):
                sphere[i][i].v[key] = sphere[i][i][key] + c*om[i][i]
        eh = scalar_equations(h, b, sphere, shape)[3]
        h.v[key] = ext_k2.scalar_solve(eh[key], key, w-1, 'h')
        assert not any(residuals(key)), key
        print("order", key, "solved, residuals zero", flush=True)
    phi = h.inv()+b
    scalar_d = phi.D()+phi
    det, inv_det, inv = geometry(sphere)
    px, py = phi.angle(0), phi.angle(1)
    angular = (sphere[1][1]*px*px-(sphere[0][1]+sphere[1][0])*px*py+sphere[0][0]*py*py)*inv_det
    F2 = -2*(scalar_d*scalar_d+angular)
    yb = [[sphere[a][c][(2, 0, 1)].diff(log_s) for c in range(2)] for a in range(2)]
    w_up, phi_e, rem = gauge_vector(yb, [0, 2, 4])
    assert not any(rem[a][c] for a in range(2) for c in range(2))
    print("k^0, weight 3: log in F2:", bool(F2[3, 0, 0].diff(log_s)), " in b:", bool(b[3, 0, 0].diff(log_s)),
          " in h:", bool(h[3, 0, 0].diff(log_s)))
    B = F2[3, 0, 1].diff(log_s)
    Bp = B - sum(w_up[a]*d(F2[1, 0, 0], a) for a in range(2))
    print("k^2, weight 1: raw log coefficient of F2 nonzero:", bool(B), "; after removing the coordinate log:", Bp)
    return Bp


if __name__ == "__main__":
    for q in (P2+2*E2, P2+E2+3*F2c):
        run(q)
