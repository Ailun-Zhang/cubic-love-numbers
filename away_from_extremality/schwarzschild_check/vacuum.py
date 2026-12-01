"""Spectral perturbation algebra and the static vacuum field equations."""

from angular import coupling
from radial import F, dx, h, s


class Expansion:
    def __init__(self, powers, channels):
        self.powers = powers
        self.channels = channels
        self.order = 1

    def allows(self, p, q, l, m):
        return (p <= self.powers[0] and q <= self.powers[1] and p+q <= self.order
                and (p+q < 3 or (l, m) in self.channels))

    def field(self, values=None):
        return Modes(self, values or {})

    def constant(self, value):
        return self.field({(0, 0, 0, 0): F(value)})


class Modes:
    """Keys (quadrupole power, octupole power, l, m); exact radial values."""
    def __init__(self, expansion, values):
        self.expansion = expansion
        self.values = {key: value for key, value in values.items() if value}

    def __add__(self, other):
        if not isinstance(other, Modes):
            other = self.expansion.constant(other)
        out = self.values.copy()
        for key, v in other.values.items():
            out[key] = out.get(key, F.zero) + v
        return self.expansion.field(out)

    __radd__ = __add__

    def __neg__(self):
        return self.expansion.field({k: -v for k, v in self.values.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        if isinstance(other, Modes):
            return bilinear("prod", self, other)
        return self.expansion.field({k: v*other for k, v in self.values.items()})

    __rmul__ = __mul__

    def prime(self):
        return self.expansion.field({k: dx(v) for k, v in self.values.items()})

    def lap(self):
        return self.expansion.field({k: -k[2]*(k[2]+1)*v for k, v in self.values.items()})

    def select(self, order=None, lmin=0):
        return self.expansion.field({k: v for k, v in self.values.items()
                                     if (order is None or k[0]+k[1] == order) and k[2] >= lmin})

    def get(self, key):
        return self.values.get(key, F.zero)

    def exp(self):
        # All callers supply a field of positive perturbative order.
        assert all(p+q for p, q, _, _ in self.values)
        square = self*self
        return 1 + self + square/2 + (square*self)/6

    def __truediv__(self, scalar):
        return self*(F.one/scalar)


def bilinear(op, first, second):
    exp = first.expansion
    out = {}
    for (p1, q1, li, mi), a in first.values.items():
        for (p2, q2, lj, mj), b in second.values.items():
            p, q, m = p1+p2, q1+q2, mi+mj
            if p > exp.powers[0] or q > exp.powers[1] or p+q > exp.order:
                continue
            lo = max(abs(li-lj), abs(m))
            for l in range(lo, li+lj+1):
                if not exp.allows(p, q, l, m):
                    continue
                weight = coupling(op, li, mi, lj, mj, l)
                if weight:
                    key = (p, q, l, m)
                    value = a*b*F(weight.numerator)/weight.denominator
                    out[key] = out.get(key, F.zero) + value
    return exp.field(out)


def equations(u, b, a, v, *, normal_trace=True):
    """Residuals as fields. Products that start at order four are omitted."""
    exp = u.expansion
    c = 2*b-a
    B = b.prime() + h - bilinear("adv", v, b)
    W = u.prime() + 1/s - bilinear("adv", v, u)
    flux = c.exp()*W*s
    scalar = (flux.prime() - bilinear("adv", v, flux)
              + a.exp()*(u.lap()+bilinear("dot", a, u)))

    geom = (2*a-2*b).exp()
    angular_curvature = 1-b.lap()-bilinear("dot", u, u)
    ham = (B*B-W*W)*s - geom*angular_curvature
    ans = {"scalar": scalar, "ham": ham, "flux": flux}

    # K^A_B = e^-a (B delta^A_B - Sigma^A_B), Sigma=D_(A v_B).
    strain_factor = (2*b-2*a).exp()
    for parity in ("e", "o"):
        moment = (-bilinear("sgrad_"+parity, B, a)
                  + bilinear("sheargrad_"+parity, v, c)
                  + 2*bilinear("sgrad_"+parity, W, u))
        strain = (bilinear("scalarshear_"+parity, strain_factor, v.prime())
                  + bilinear("scalarshear_"+parity, strain_factor*(2*B-a.prime()), v))
        tf = (bilinear("gradpair_"+parity, a, a) - 2*bilinear("gradpair_"+parity, b, a)
              + 2*bilinear("gradpair_"+parity, u, u) - strain*s)
        if parity == "e":
            moment += B.select(lmin=1)
            tf += a.select(lmin=2)
        else:
            moment += (2*v+v.lap())/2
        ans["moment_"+parity] = moment
        ans["tf_"+parity] = tf

    if normal_trace:
        accel = a.prime() - bilinear("adv", v, a)
        normal_B = B.prime() - bilinear("adv", v, B) - accel*B
        lapse_lap = a.lap() + bilinear("dot", a, a)
        ans["normal"] = (normal_B+B*B+W*W)*s + geom*lapse_lap/2
        ans["angular_trace"] = geom*(angular_curvature-lapse_lap/2) - (normal_B+2*B*B)*s
    return ans
