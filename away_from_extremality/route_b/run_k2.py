"""Driver: cubic interaction Q^2 x (O or D) through order k^2 on the throat.
Output: log coefficients at k^0 (weight 4) and k^2 (weight 2) of b, h and of F^2."""
import sys, pickle
from itertools import product
from ext_k2 import *

EX = {'Q': {'h': (-QQ(1, 8), QQ(1, 16)), 'b': (QQ(1, 8), -QQ(1, 8)), 'sphere': (1, -1), 'shape': (QQ(1, 2), 0)},
      'O': {'h': (-QQ(3, 20), QQ(1, 20)), 'b': (QQ(1, 4), -QQ(11, 40)), 'sphere': (1, -QQ(6, 5)), 'shape': (1, 0)},
      'D': {'h': (-1, QQ(3, 4)), 'b': (0, QQ(1, 4)), 'sphere': (0, 0), 'shape': (0, 0)}}
CNORM = {'Q': 4, 'O': QQ(5, 2), 'D': 1}     # c*Y = CNORM * (datum as coefficient of a)


def run(q, d2, kind, verbose=True):
    """q: quadrupole datum Q (function of x,u); d2: level-two datum (O if kind=='O', D if kind=='D')."""
    b = Jet({}); h = Jet.constant(1)
    om = [[1/(1-x*x), zero], [zero, x*x-1]]
    sphere = [[Jet.constant(om[i][j]) if om[i][j] else Jet({}) for j in range(2)] for i in range(2)]
    shape = mat(lambda i, j: Jet({}))
    # background at k^2
    h.v[(0, 0, 1)] = field3(QQ(1, 4)); b.v[(0, 0, 1)] = field3(QQ(1, 4))
    for i in range(2):
        sphere[i][i].v[(0, 0, 1)] = -om[i][i]
        shape[i][i].v[(0, 0, 1)] = one
    # first order, m = 0 and 1, from the exact inner modes
    for key0, name, dat in (((1, 0), 'Q', q), ((0, 1), kind, d2)):
        cY = CNORM[name]*dat
        for m in (0, 1):
            key = key0 + (m,)
            for nm, fld in (('h', h), ('b', b)):
                val = EX[name][nm][m]*cY
                if val:
                    fld.v[key] = val
            for i in range(2):
                val = EX[name]['sphere'][m]*cY*om[i][i]
                if val:
                    sphere[i][i].v[key] = val
                val = EX[name]['shape'][m]*cY
                if val:
                    shape[i][i].v[key] = val

    def residuals(key):
        eb, em, ey, eh, ham = scalar_equations(h, b, sphere, shape, with_ham=True)
        return [eb[key], eh[key], ham[key]] + [em[i][j][key] for i in range(2) for j in range(2)] + \
               [ey[i][j][key] for i in range(2) for j in range(2)]

    for key in [(0, 0, 1), (1, 0, 0), (0, 1, 0), (1, 0, 1), (0, 1, 1)]:
        r = residuals(key)
        assert not any(r), (key, [bool(a) for a in r])
    if verbose:
        print("background k^2 and first-order terms (m=0,1): all residuals incl. Hamiltonian constraint vanish", flush=True)

    info = {}
    for key in [(2, 0, 0), (1, 1, 0), (2, 1, 0), (2, 0, 1), (1, 1, 1), (2, 1, 1)]:
        w = weight(key)
        eb = scalar_equations(h, b, sphere, shape)[0]
        b.v[key] = scalar_solve(eb[key], key, w+1, 'b')
        em = scalar_equations(h, b, sphere, shape)[1]
        for i, j in product(range(2), repeat=2):
            assert w+1 != 0
            val = radial_solve(em[i][j][key], w+1)
            if val:
                shape[i][j].v[key] = val
        ey = scalar_equations(h, b, sphere, shape)[2]
        if w != 0:
            for i, j in product(range(2), repeat=2):
                val = radial_solve(ey[i][j][key], w)
                if val:
                    sphere[i][j].v[key] = val
        else:
            for i, j in product(range(2), repeat=2):
                val = radial_solve(ey[i][j][key], 0)      # L * (gauge log), no homogeneous part yet
                if val:
                    sphere[i][j].v[key] = val
            ham0 = scalar_equations(h, b, sphere, shape, with_ham=True)[4][key]
            assert Ldeg(ham0) <= 0, "log in the Hamiltonian constraint"
            degs = degrees_of(key)
            c = zero
            for ell in degs:
                comp = project(ham0, degs, ell)
                if ell == 1:
                    assert not comp, "l=1 Hamiltonian source"
                    continue
                c += -comp/(2-ell*(ell+1))
            for i in range(2):
                val = c*om[i][i]
                if val:
                    sphere[i][i].v[key] = sphere[i][i][key] + val
            info[('conformal', key)] = c
        eh = scalar_equations(h, b, sphere, shape)[3]
        h.v[key] = scalar_solve(eh[key], key, w-1, 'h')
        r = residuals(key)
        ok = not any(r)
        if verbose:
            print(f"order {key}, weight {w}: residuals (b,h,Ham,K,y) zero: {ok}", [bool(a) for a in r][:3], flush=True)
        assert ok
    # Maxwell invariant
    phi = h.inv()+b
    scalar_d = phi.D()+phi
    det, inv_det, inv = geometry(sphere)
    px, py = phi.angle(0), phi.angle(1)
    angular = (sphere[1][1]*px*px-(sphere[0][1]+sphere[1][0])*px*py+sphere[0][0]*py*py)*inv_det
    invariant = -2*(scalar_d*scalar_d+angular)
    out = {'b': b, 'h': h, 'phi': phi, 'F2': invariant, 'sphere': sphere, 'shape': shape, 'info': info}
    return out


if __name__ == "__main__":
    case = sys.argv[1] if len(sys.argv) > 1 else 'example'
    if case == 'example':
        q = (1-x*x)*(u**2+u**(-2))/4
        o = x*(1-x*x)*(u**2-u**(-2))/4
        res = run(q, o, 'O')
        degs = [1, 3, 5, 7]
        a_log = res['phi'][2, 1, 0].diff(log_s)
        f_log = res['F2'][2, 1, 0].diff(log_s)
        p3, p5 = project(a_log, degs, 3), project(a_log, degs, 5)
        print("k^0: lambda3 == o/63:", p3 == o/63, "  lambda5 == -19 o (1-3x^2)/99:", p5 == -19*o*(1-3*x*x)/99,
              "  F2 log == -20(l3+l5):", f_log == -20*(p3+p5))
        f2 = res['F2'][2, 1, 1]
        fl = f2.diff(log_s)
        print("k^2 F2: more than single log?", bool(fl.diff(log_s)))
        comps = {l: project(fl, degs, l) for l in degs}
        print("k^2 s^2 log s coefficient of F^2 by degree:")
        for l in degs:
            print("  l =", l, ":", comps[l])
        print("  l=5 check: equals (120/7) lambda5 ?", comps[5] == QQ(120, 7)*p5)
        print("  l=3: total minus (120/7) lambda3 =", comps[3]-QQ(120, 7)*p3, "  (o =", o, ")")
        print("  ratio of l=3 remainder to o:", (comps[3]-QQ(120, 7)*p3)/o)
        print("  l=1:", comps[1])
        print("b log at k^2:", res['b'][2, 1, 1].diff(log_s), " h log at k^2:", res['h'][2, 1, 1].diff(log_s))
