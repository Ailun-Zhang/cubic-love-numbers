"""
Second control (cubic order, mixed tidal-scalar channel):
action R - f(psi) F^2 - 2 (d psi)^2 with f = 1 + kappa psi^2, kappa = -2.
AdS2 x S2 with psi = 0 is still the near-horizon geometry; the scalar acquires
m^2 = 2 in AdS2 units, so its static exponents obey gamma(gamma+1) = l(l+1) + 2:
the l = 0 scalar mode has gamma = 1 (level 1), the other l have non-integer
exponents (not in the polynomial kernel).  At level 3 the product
(l=0 scalar)^2 x (l=2 tidal mode) can drive the l=2 Majumdar-Papapetrou-type
mode.  This is a spherically symmetric scalar combined with a tidal
deformation.
"""
import sys
from sympy import QQ
import gnc_series as G

G.SCALAR = True
G.FUN = G.FUN + ["S"]
G.NPAR = 3
G.FQUAD = QQ(int(sys.argv[2])) if len(sys.argv) > 2 else QQ(-2)

if __name__ == "__main__":
    NMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    with open(f"out_control_fF2_N{NMAX}.txt", "w") as lf:
        try:
            G.run(NMAX, logf=lf, tag=f"CONTROL f(psi) F^2 with f = 1 + ({G.FQUAD}) psi^2", verbose=False)
        except AssertionError as e:
            print("stopped:", e)
