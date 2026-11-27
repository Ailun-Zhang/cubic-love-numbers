"""
Control: same GNC machinery, Einstein-Maxwell plus a minimally coupled massless
scalar psi (R_mn = 2 T^EM_mn + 2 d_m psi d_n psi, Box psi = 0).
Static scalar modes on AdS2 x S2 have exponent gamma = l (level n kernel: l = n),
so e.g. three l = 1 scalar modes (level 1) can drive the l = 3 scalar mode at level 3.
This run shows whether the machinery detects a forced logarithm when one exists.
"""
import sys
import gnc_series as G

G.SCALAR = True
G.FUN = G.FUN + ["S"]
G.NPAR = 3

if __name__ == "__main__":
    NMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    with open(f"out_control_scalar_N{NMAX}.txt", "w") as lf:
        G.run(NMAX, logf=lf, tag="CONTROL Einstein-Maxwell + massless scalar", verbose=(NMAX <= 2))
