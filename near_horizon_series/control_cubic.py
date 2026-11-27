"""
Positive control: Einstein-Maxwell + scalar with potential U = c psi^3
(action R - F^2 - 2 (d psi)^2 - 2 U;  R_mn = 2 T^EM_mn + 2 d_m psi d_n psi + g_mn U,
Box psi = U'/2).  The linear spectrum is unchanged (scalar exponent gamma = l),
so two l = 1 scalar modes (level 1) resonate with the l = 2 scalar mode (level 2).
The same machinery must return a non-zero coefficient of r^2 log r.
"""
import sys
from sympy import QQ
import gnc_series as G

G.SCALAR = True
G.FUN = G.FUN + ["S"]
G.NPAR = 3
G.CUBIC = QQ(1)

if __name__ == "__main__":
    NMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 2
    with open(f"out_control_cubic_N{NMAX}.txt", "w") as lf:
        try:
            G.run(NMAX, logf=lf, tag="POSITIVE CONTROL Einstein-Maxwell + scalar with psi^3 potential (c = 1)",
                  verbose=False)
        except AssertionError as e:
            print("stopped:", e)
