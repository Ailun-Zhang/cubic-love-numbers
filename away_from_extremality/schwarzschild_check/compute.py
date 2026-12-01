"""Compute the cubic response and substitute the solved modes back into vacuum GR."""

import argparse
from dataclasses import dataclass

import sympy as sp

from radial import (F, W, X, decay_ratio, dx, h, invert, monopole_b, polynomial_integral,
                    s, spectral_coefficients, tide, x)
from vacuum import Expansion, equations


def rat(n, d=1):
    return F(n)/d


@dataclass
class Case:
    # q and o list (l,m,amplitude). Targets give the coefficient of the
    # requested angular function on the positive-m monic Fourier harmonic.
    q: list
    o: list
    targets: dict


CASES = {
    "calibration": Case([], [(3, 1, rat(5))], {(3, 3): rat(1)}),
    "triangle": Case([(2, 0, rat(3, 2))],
                     [(3, m, rat(1, 2)) for m in (3, -3)],
                     {(3, 3): rat(1, 2), (5, 3): rat(-9, 2)}),
    # Multiply the single octupole, and both output harmonics, by i.
    # This cancels in the normalized coefficient at g2^2 g3.
    "half": Case([(2, m, rat(1, 4)) for m in (2, -2)],
                 [(3, 2, rat(1, 4)), (3, -2, rat(-1, 4))],
                 {(3, 2): rat(1, 4), (5, 2): rat(-3, 4)}),
    "control": Case([(2, 0, rat(3, 2))], [(3, 0, rat(5, 2))],
                    {(3, 0): rat(5, 2), (5, 0): rat(63, 8)}),
}


def initial(case):
    powers = (2, 1) if case.q else (0, 3)
    channels = set(case.targets)
    if case.q:
        channels.update((l, -m) for l, m in case.targets)
    exp = Expansion(powers, channels)
    u, b, a, v = (exp.field() for _ in range(4))
    for p, q, tide_list in [(1, 0, case.q), (0, 1, case.o)]:
        for l, m, weight in tide_list:
            key = (p, q, l, m)
            u.values[key] = weight*tide(l)
            bp = -2*u.values[key]/s
            b.values[key] = (2*x*bp-2*dx(u.values[key]))/(l*(l+1)-2)
            assert dx(b.values[key]) == bp
    return exp, (u, b, a, v)


def solve_order(state, order, *, shift=False):
    exp = state[0].expansion
    exp.order = order
    src = {name: field.select(order) for name, field in
           equations(*state, normal_trace=False).items()}
    new = [exp.field() for _ in state]
    u, b, a, v = new
    log_coefficients, forces, shift_count = {}, {}, 0
    keys = sorted(set().union(*(field.values.keys() for field in src.values())))
    for key in keys:
        p, q, l, m = key
        lam = l*(l+1)
        ham = src["ham"].get(key)
        if l == 0:
            assert order == 2
            flux = src["flux"].get(key)
            bk = monopole_b(2*flux-ham)
            b.values[key], a.values[key] = bk, 2*bk+flux
            continue
        ak = -src["tf_e"].get(key)
        mk = src["moment_e"].get(key)
        force = dx(ak)-2*h*ak + 2*mk-src["scalar"].get(key)
        uk, log_value = invert(l, force)
        if order == 2:
            assert not log_value
        if shift and l >= 2 and uk:
            # Nonzero, reproducible and conjugation-compatible homogeneous
            # addition to every excited second-order polar tide.
            weight = sp.Poly(uk.as_expr(), X).LC()/(l+abs(m)+1)
            uk += F.from_expr(weight)*tide(l)
            shift_count += 1
        bp = h*ak-2*uk/s-mk
        if l == 1:
            assert not ak and not src["moment_o"].get(key)
            bk = polynomial_integral(bp)
        else:
            v.values[key] = 2*src["moment_o"].get(key)/(lam-2)
            bk = (2*x*bp-2*dx(uk)-2*ak+ham)/(lam-2)
        assert dx(bk) == bp, ("b derivative", key, (dx(bk)-bp).as_expr())
        u.values[key], b.values[key], a.values[key] = uk, bk, ak
        log_coefficients[key], forces[key] = log_value, force
    return tuple(old+addition for old, addition in zip(state, new)), log_coefficients, forces, shift_count


def verify(state, order):
    residuals = equations(*state)
    for name, field in residuals.items():
        if name != "flux":
            assert not field.select(order).values, (name, order, {
                key: val.as_expr() for key, val in field.select(order).values.items()})
    for field in state:
        for key, val in field.select(order).values.items():
            if order <= 2:
                sp.Poly(val.as_expr(), X, domain=sp.QQ)
            else:
                assert val.denom.as_expr().subs({X: 1, W: sp.log(2)}) != 0, key
    # Angular constancy of surface gravity on the regular horizon.
    u, _, a, _ = state
    for val in (2*u-a).select(order, lmin=1).values.values():
        assert val.as_expr().subs({X: 1, W: sp.log(2)}) == 0
    return [name for name in residuals if name != "flux"]


def compute(name, shift=False, show_fields=False):
    case = CASES[name]
    exp, state = initial(case)
    verify(state, 0)
    verify(state, 1)
    state, _, _, count = solve_order(state, 2, shift=shift)
    verify(state, 2)
    axial = state[3].select(2)
    print("  second-order axial (p,q,l,m):", sorted(axial.values), flush=True)
    if show_fields:
        for key, val in sorted(axial.values.items()):
            print("   v", key, "=", val.as_expr())
    state, logs, forces, _ = solve_order(state, 3)
    checked = verify(state, 3)
    print("  residuals [orders 1, 2, requested order-3 channels]:",
          ", ".join(checked), "= 0", flush=True)
    result = {}
    for (l, m), normalization in case.targets.items():
        key = (*exp.powers, l, m)
        result[l] = logs.get(key, F.zero)/normalization
        if m and case.q:
            negative_m = logs.get((*exp.powers, l, -m), F.zero)
            sign = -1 if name == "half" else 1
            assert negative_m == sign*logs.get(key, F.zero)
        print(f"  l={l} m={m}  L={result[l].as_expr()}"
              f"  resonant RHS={(result[l]*(2*l+1)).as_expr()}", flush=True)
        if show_fields:
            force = forces.get(key, F.zero)/normalization
            print("   force =", force.as_expr())
            print("   force/(s*x) =", sp.factor((force/(s*x)).as_expr()))
            print("   force on T_j =",
                  {j: c.as_expr() for j,c in sorted(spectral_coefficients(force).items())})
            for k, field in zip(("U", "b", "a", "v"), state):
                print("  ", k, "=", (field.get(key)/normalization).as_expr())
    if shift:
        print("  second-order Fourier entries shifted:", count, flush=True)
    if name == "calibration":
        assert result[3] == rat(1792, 1287), result
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cases", nargs="*", metavar="CASE",
                        help="calibration, triangle, half, control (default: all, in this order)")
    parser.add_argument("--shift-check", action="store_true",
                        help="repeat with added homogeneous second-order tides")
    parser.add_argument("--show-fields", action="store_true",
                        help="print each requested normalized cubic solution and forcing")
    args = parser.parse_args()
    for name in args.cases or CASES:
        if name not in CASES:
            parser.error(f"unknown case {name}")
        print(name, flush=True)
        base = compute(name, show_fields=args.show_fields)
        if args.shift_check:
            print("  rerun with homogeneous tides", flush=True)
            assert compute(name, shift=True) == base
    for l in (3, 5):
        print(f"  l={l}  decaying coefficient / L = {decay_ratio(l)}")
