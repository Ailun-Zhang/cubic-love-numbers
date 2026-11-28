"""Remove the coordinate logarithm of polar gauge at order (2,0,1) from scalars at order (2,1,1)."""
from ext_k2 import *

OM = [[1/(1-x*x), zero], [zero, x*x-1]]
OMI = [[1-x*x, zero], [zero, 1/(x*x-1)]]


def d(f, i):
    return f.diff(x) if i == 0 else u*f.diff(u)


GAM = [[[sum(OMI[a][e]*(d(OM[e][b], c)+d(OM[e][c], b)-d(OM[b][c], e)) for e in range(2))/2
         for c in range(2)] for b in range(2)] for a in range(2)]


def hess(f):
    return [[d(d(f, a), b)-sum(GAM[c][a][b]*d(f, c) for c in range(2)) for b in range(2)] for a in range(2)]


def lie_metric(w_low):
    """D_A w_B + D_B w_A for a covector w."""
    def cov(a, b):
        return d(w_low[b], a)-sum(GAM[c][a][b]*w_low[c] for c in range(2))
    return [[cov(a, b)+cov(b, a) for b in range(2)] for a in range(2)]


def inv_lap(f, degrees):
    total = zero
    for ell in degrees:
        comp = project(f, degrees, ell)
        if ell == 0:
            assert not comp, "monopole in inverse Laplacian"
            continue
        total += -comp/(ell*(ell+1))
    return total


def gauge_vector(yb, degrees):
    """Find w^A with D_A w_B + D_B w_A = yb (yb: 2x2 field matrix, lower indices). Returns (w_up, phi_e, remainder)."""
    tr = sum(OMI[a][b]*yb[a][b] for a in range(2) for b in range(2))
    phi_e = inv_lap(tr, degrees)/2
    H = hess(phi_e)
    rem = [[yb[a][b]-2*H[a][b] for b in range(2)] for a in range(2)]
    w_low = [d(phi_e, a) for a in range(2)]
    w_up = [sum(OMI[a][b]*w_low[b] for b in range(2)) for a in range(2)]
    return w_up, phi_e, rem


def odd_potential(rem, degrees):
    """If rem = D_A w_B + D_B w_A with w_A = eps_A^B D_B phi_o, return phi_o (eps_{xy} = sqrt(det) = i-free in this chart)."""
    # In the chart (x, y=i phi): det Omega = -1, use eps_{xy} = 1 (differs from the real volume form by a factor i; irrelevant here).
    # w_A = eps_{AB} D^B phi_o ; curl: eps^{AB} D_A w_B = -+ Lap phi_o. Solve by ansatz on harmonics instead: project D^A D^B-free combination.
    # divergence of rem: D^A rem_AB = (Lap + 1) w_B for divergence-free w  (since D^A D_B w_A = R_BA w^A = w_B)
    def cov2(T, c):   # D_c T_ab
        return [[d(T[a][b], c)-sum(GAM[e][c][a]*T[e][b]+GAM[e][c][b]*T[a][e] for e in range(2)) for b in range(2)]
                for a in range(2)]
    DT = [cov2(rem, c) for c in range(2)]
    div = [sum(OMI[c][a]*DT[c][a][b] for a in range(2) for c in range(2)) for b in range(2)]
    return div
