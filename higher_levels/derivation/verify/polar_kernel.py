"""Check the two polar-to-Gaussian-null eigenmodes against every indicial equation."""
from pathlib import Path
import json
import sys
import sympy as sp

HERE = Path(__file__).resolve().parent
INPUTS = HERE.parents[1]

# Prevent Python from creating cache files in the read-only source tree.
sys.dont_write_bytecode = True
sys.path.insert(0, str(INPUTS.parent / "non_axisymmetric" / "implementation_a"))
from indicial import pencil, j, t
from gnc import EQ


def main():
    n = sp.Symbol("n", integer=True, positive=True)
    lams = {}
    for name, ell, nu in (("MP", n-1, sp.Integer(1)),
                          ("second", n+1, -(n-1)/(n+2))):
        # polar lapse and electric potential perturbation are rho^(n+1)
        # times nu*Y and Y, respectively. GNC b is defined by g_vv=-r²/b.
        shift = -2*nu/(n-1)
        shear = 2*shift/n
        F_rA = 1-shift
        # A's spin convention: D_±Y=(±ell)Y_±, and the ±± Hessian
        # has coefficient ell(ell-1). The +- metric amplitude vanishes.
        k = sp.Matrix([-2*nu, 1, shift*ell, -shift*ell, 0,
                       shear*ell*(ell-1), shear*ell*(ell-1)])
        residual = (pencil().subs({j: ell, t: n})*k).applyfunc(sp.factor)
        assert residual == sp.zeros(len(EQ),1), dict(zip(EQ, residual))
        # In physical angular components, trace is zero in this radial gauge.
        # Trace/2=[bar metric amplitude -2 nu] - (shift/n) ell(ell+1).
        bar_angular = (0 if name == "MP" else 8 * (2*ell-1) / (2*(ell+1)*(ell-1)))
        assert sp.factor(bar_angular - 2*nu - shift*ell*(ell+1)/n) == 0
        lams[name] = dict(angular_degree=str(ell), polar_lapse=str(nu),
                          gnc_angular_metric_tf=str(sp.factor(shear)),
                          gnc_F_rA=str(sp.factor(F_rA)),
                          r4_coefficients=[str(sp.factor(q.subs(n,4))) for q in (shear, F_rA)],
                          symbolic_indicial_rows_checked=len(EQ))
    result = {"admissible": "integer n>=4 for the claimed application", "modes": lams}
    (HERE / "polar_kernel.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()

