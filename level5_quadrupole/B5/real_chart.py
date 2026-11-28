"""Independent exact real-chart check of a numerical zero-monopole jet.

The supplied verify_residual.py assembles 4D curvature and Maxwell divergence
from pointwise real-coordinate jets. Reuse its residuals function on the ring
QQ[eps]/(eps^6) so every order is checked exactly (no extrapolation).
Run python -B B5/real_chart.py after generating jet_t0_m0.json.
"""
import ast
import json
from fractions import Fraction as Q
from math import prod
from pathlib import Path

import sympy as sp
from sympy.polys.domains import QQ_I

HERE = Path(__file__).resolve().parent
N = 5
R4 = range(4)
ANG = [(0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2)]
z, w = sp.symbols('z w')


class Series(tuple):
    """Dense auxiliary-weight polynomial, truncated independently of r."""
    def __add__(a, b):
        if not isinstance(b, Series):
            return Series([a[0]+b, *a[1:]])
        return Series(x+y for x, y in zip(a, b))

    __radd__ = __add__

    def __neg__(a):
        return Series(-x for x in a)

    def __sub__(a, b):
        return a+(-b)

    def __mul__(a, b):
        if not isinstance(b, Series):
            return Series(x*b for x in a)
        return Series(sum(a[j]*b[k-j] for j in range(k+1) if a[j] and b[k-j]) for k in range(N+1))

    __rmul__ = __mul__

    def __truediv__(a, b):
        return a*Q(1, b)


def inv4(metric):
    """Independent matrix inversion via the matrix Neumann recursion."""
    g = [sp.Matrix(4, 4, lambda i, j: metric[i][j][k]) for k in range(N+1)]
    inv = [g[0].inv()]
    for k in range(1, N+1):
        inv.append(-inv[0]*sum((g[j]*inv[k-j] for j in range(1, k+1)), sp.zeros(4)))
    return [[Series(Q(x[i, j]) for x in inv) for j in R4] for i in R4]


def real_residual_function():
    archive = HERE.parents[1]/'non_axisymmetric/implementation_b/verify_residual.py'
    module = ast.parse(archive.read_text(encoding='utf-8'))
    fn, = [node for node in module.body if isinstance(node, ast.FunctionDef) and node.name == 'residuals']
    ns = {'inv4': inv4, 'R4': R4, 'NM': ['v', 'r', 'x', 'y']}
    exec(compile(ast.Module([fn], type_ignores=[]), str(archive), 'exec'), ns)
    return ns['residuals']


def eval_angular(coords, field):
    """Evaluate three complex-chart second derivatives then transform to (xi,eta)."""
    xi, eta = coords
    I = QQ_I.imag_unit
    Z, W = QQ_I(xi, eta), QQ_I(xi, -eta)
    base = 1 + xi*xi + eta*eta
    B = sp.Poly(1+z*w, z, w)
    powers = {('z', 0): 1, ('w', 0): 1}

    def power(name, e):
        key = (name, e)
        if key not in powers:
            powers[key] = (Z if name == 'z' else W)**e
        return powers[key]

    def value(pk):
        p, k = pk
        return sum((QQ_I(c)*power('z', i)*power('w', j) for (i, j), c in p.terms()), QQ_I.zero)/QQ_I(base**k)

    def derivative(pk, var):
        p, k = pk
        return B*p.diff(var)-k*sp.Poly(w if var == z else z,z,w)*p, k+1

    p = sp.Poly(sp.sympify(field['p']), z, w, domain=sp.QQ), field['K']
    pz, pw = derivative(p, z), derivative(p, w)
    dz, dw = value(pz), value(pw)
    zz, zw, ww = value(derivative(pz, z)), value(derivative(pz, w)), value(derivative(pw, w))
    return dict(zip(ANG, [value(p), dz+dw, I*(dz-dw), zz+2*zw+ww, I*(zz-ww), -zz+2*zw-ww]))


def real_fields(coords, jet):
    raw = {f: [eval_angular(coords, a) for a in (arr + [jet['log'][f]])]
           for f, arr in jet['levels'].items()}
    I = QQ_I.imag_unit
    maps = {'F': {'F': 1}, 'a': {'a': 1}, 'Hx': {'Hz': 1, 'Hw': 1}, 'Hy': {'Hz': I, 'Hw': -I},
            'Bx': {'Bz': 1, 'Bw': 1}, 'By': {'Bz': I, 'Bw': -I}, 'gxx': {'gzz': 1, 'gzw': 2, 'gww': 1},
            'gyy': {'gzz': -1, 'gzw': 2, 'gww': -1}, 'gxy': {'gzz': I, 'gww': -I}}
    data = {}
    for name, coeffs in maps.items():
        for ij in ANG:
            values = [sum((c*raw[f][k][ij] for f, c in coeffs.items()), QQ_I.zero) for k in range(N+2)]
            assert all(not v.y for v in values)
            data[name, ij] = [Q(v.x.numerator, v.x.denominator) for v in values]
    return data


def tensor_jets(data, log_value, use_log):
    zero = Series([0]*(N+1))
    fields = {(0, 0): ('F',2), (0, 1): ('one',0), (0, 2): ('Hx',1), (0, 3): ('Hy',1),
              (2, 2): ('gxx',0), (2, 3): ('gxy',0), (3, 3): ('gyy',0)}
    potential = {0: ('a',1), 2: ('Bx',0), 3: ('By',0)}

    def field(pair, directions):
        if pair is None or 0 in directions:
            return zero
        name, off = pair
        if name == 'one':
            return zero + int(not directions)
        i, j = directions.count(2), directions.count(3)
        d = directions.count(1)
        arr = data[name, (i, j)]
        result = []
        for n, v in enumerate(arr[:-1]):
            exponent = n+off
            fact = prod(exponent-a for a in range(d))
            dfact = 0 if d == 0 else 1 if d == 1 else 2*exponent-1
            lg = arr[-1] if use_log and n == N else 0
            result.append(fact*(v+log_value*lg)+dfact*lg)
        return Series(result)

    def assemble(directions):
        g = [[field(fields.get(tuple(sorted([i, j]))), directions) for j in R4] for i in R4]
        A = [field(potential.get(i), directions) for i in R4]
        return g, A
    g, a = assemble(())
    dg, da = zip(*(assemble((i,)) for i in R4))
    second = [[assemble((i, j)) for j in R4] for i in R4]
    return g, dg, [[s[0] for s in row] for row in second], a, da, [[s[1] for s in row] for row in second]


def run():
    residuals = real_residual_function()
    jet = json.loads((HERE/'jet_t0_m0.json').read_text(encoding='utf-8'))
    report = []
    for pt in [(Q(1,3), Q(-2,5)), (Q(-3,4), Q(1,7))]:
        data = real_fields(pt, jet)
        scalars = []
        for L in [Q(0), Q(1)]:
            eq, scalar = residuals(*tensor_jets(data, L, True))
            assert all(not any(coeff) for coeff in eq.values()), eq
            scalars.append(scalar[N])
        lam = data['a', (0,0)][-1]
        assert scalars[1]-scalars[0] == -24*lam
        eq, _ = residuals(*tensor_jets(data, Q(0), False))
        assert all(not any(x[:N]) for x in eq.values())
        failed = [k for k, x in eq.items() if x[N]]
        assert failed
        report.append({'point': list(map(str, pt)), 't': 0, 'with_log': 'all 22 components zero through weight 5 at L=0 and L=1',
                       'lambda': str(lam), 'F2_log': str(scalars[1]-scalars[0]), 'without_log_nonzero_at_5': failed})
    (HERE/'real_chart.json').write_text(json.dumps(report, indent=2)+'\n', encoding='utf-8')
    print('Real-stereographic check: 22 equations zero, F2-log=-24*lambda at both rational points.')


if __name__ == '__main__':
    run()
