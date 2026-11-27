"""Four-dimensional static Gaussian null equations in a round reference connection.

g_vv=-r^2/b, g_vA=r P_A/b, g_vr=1, g_AB=gamma_AB.
dt=dv-b dr/r^2-P_A dx^A/r, Phi=r a, F=dPhi wedge dt.
The angular indices 2,3 refer to e_+,e_-. Every component carries r^weight.
Hypersurface orthogonality makes K-flat/g(K,K)=dt closed. Radial-angular
closedness gives (r d/dr-1)P=d_S b. Angular closedness makes the free P_1
exact on S^2. Moving the initial horizon cut fixes its primitive, so P_1=0
and b_1 is constant. The normalized K, round frame and affine GNC transport
fix the scale and angular labeling. Set Phi_H=0. In static coordinates
this gives the general electric F=dPhi wedge dt, including its rA and AB
components after transformation to GNC.
"""
I = range(4)
A = (2,3)
W = (1,-1,0,0)
S = (0,0,1,-1)
FIELDS = ('b','a','P+','P-','gamma+-','gamma++','gamma--')
SPINS = (0,0,1,-1,0,2,-2)
BACKGROUND = (1,1,0,0,2,0,0)
PAIRS = [(i,j) for i in I for j in range(i,4)]
EQ = [f'E{i}{j}' for i,j in PAIRS]+[f'M{i}' for i in I]+['static+','static-']
EQSPIN = [S[i]+S[j] for i,j in PAIRS]+[-S[i] for i in I]+[1,-1]


def equations(y):
    b,a,pp,pm,h,c,d = y
    z = b*0
    one = z+1
    ib = b.inv()
    def matrix():
        return [[z for j in I] for i in I]
    def diff(x, i, weight, spin):
        if i == 0:
            return z
        if i == 1:
            return x.rad(weight)
        return x.angular(S[i],spin)

    p = [z,z,pp,pm]
    g, inv = matrix(), matrix()
    g[0][0] = -ib
    g[1][0] = g[0][1] = inv[0][1] = inv[1][0] = one
    g[2][2],g[3][3],g[2][3],g[3][2] = c,d,h,h
    detinv = (c*d-h*h).inv()
    inv[2][2],inv[3][3] = d*detinv,c*detinv
    inv[2][3] = inv[3][2] = -h*detinv
    for i in A:
        g[0][i] = g[i][0] = ib*p[i]
    for i in A:
        inv[i][1] = inv[1][i] = -sum(inv[i][j]*g[0][j] for j in A)
    inv[1][1] = ib - sum(inv[1][j]*g[0][j] for j in A)

    dg = [[[diff(g[i][j],k,W[i]+W[j],S[i]+S[j]) for j in I] for i in I] for k in I]
    low = [[[ (dg[j][i][k]+dg[k][i][j]-dg[i][j][k]).half()
              for k in I] for j in I] for i in I]
    C = [[[sum(inv[i][l]*low[l][j][k] for l in I) for k in I] for j in I] for i in I]
    tr = [sum(C[k][k][j] for k in I) for j in I]

    dphi = [z,a.rad(1),a.angular(1,0),a.angular(-1,0)]
    dt = [one,-b,-pp,-pm]
    F = [[dphi[i]*dt[j]-dphi[j]*dt[i] for j in I] for i in I]
    mixed = [[sum(F[i][k]*inv[k][j] for k in I) for j in I] for i in I]
    up = [[sum(inv[i][k]*mixed[k][j] for k in I) for j in I] for i in I]
    f2 = 2*sum(F[i][j]*up[i][j] for i in I for j in range(i+1,4))
    out = []
    for i,j in PAIRS:
        # Ric(g) = Ric(ref) + nabla C - nabla tr C + tr C . C - C . C.
        ri = (one*2 if (i,j)==(2,3) else z)
        ri -= diff(tr[i],j,W[i],S[i])
        for k in I:
            ri += diff(C[k][i][j],k,W[i]+W[j]-W[k],S[i]+S[j]-S[k])
            ri += tr[k]*C[k][i][j]
            ri -= sum(C[k][j][l]*C[l][k][i] for l in I)
        out.append(ri-2*sum(mixed[i][k]*F[j][k] for k in I)+(g[i][j]*f2).half())
    for j in I:
        out.append(sum(diff(up[i][j],i,-W[i]-W[j],-S[i]-S[j])+tr[i]*up[i][j] for i in I))
    out.extend([p[i].rad(-1)-b.angular(S[i],0) for i in A])
    return out
