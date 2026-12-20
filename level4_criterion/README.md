# The level-four criterion

For a real, nonzero, traceless symmetric quadrupole $S$, Eq. (S81) defines a linear map $V_1\oplus V_3\to V_3\oplus V_5$ in $(\mathcal D,\mathcal O)$, with $\mathcal Q=\boldsymbol n^\mathsf{T}S\boldsymbol n$ held fixed. The argument in Secs. S1, S6 and S7 gives injectivity for three distinct eigenvalues. At a repeated eigenvalue its kernel consists of the dipole and octupole about the symmetry axis. The tests below include singular values and intermediate angular identities.

`check_criterion.py` fits real harmonics through degree 8 at 4000 points (seed 1). It checks the formula for $\lambda_3(\mathcal D=z)$ and the ranks of the two diagonal blocks. `check_criterion2.py` uses degree 9 and 5000 points (seed 7) to check $H_0,H_2$, both alternative expressions for $L_5$, $L_{3D}$, the $xyz$ sector and the two-column sector matrix.

`kernel_scan.py` constructs all 18 rows and 10 columns of Eq. (S81) in real $L^2(d\Omega)$-orthonormal bases. It integrates products by 16-point Gauss–Legendre quadrature in $z=\cos\theta$ and 32 equally spaced azimuths. The singular values below are divided by their largest value. A relative threshold of $10^{-10}$ defines the numerical rank. The two-dimensional right nullspace is checked by its orthogonal projector, independently of how the SVD orders its null vectors.

| $\mathcal Q$ | Normalized singular values | Rank |
|---|---|---:|
| $P_2(z)$ | 1, 1, 0.667, 0.667, 0.297, 0.297, 0.193, 0.193, 0, 0 | 8 |
| $(x^2-y^2)/2$ | 1, 0.896, 0.896, 0.686, 0.272, 0.272, 0.243, 0.129, 0.114, 0.114 | 10 |
| Traceless part of a symmetric Gaussian matrix, seed 42 | 1, 0.981, 0.761, 0.678, 0.316, 0.259, 0.170, 0.166, 0.158, 0.045 | 10 |

The two specified spectra reproduce the original numerical values to all three displayed decimals. The original random case gave 1, 0.916, 0.875, 0.686, 0.284, 0.258, 0.244, 0.130, 0.125, 0.102. Its matrix and seed were unspecified. The grid $S=\operatorname{diag}(1,t,-1-t)$ has 201 points from $-3$ to $2$ in steps of $1/40$. The rank drops only at $t=-2,-1/2,1$. At $P_2(z)$ the kernel is spanned by $(z,0)$ and $(0,P_3(z))$.

Weight multiplicities are counted by enumerating multisets of the five weights $-2,-1,0,1,2$. The multiplicity of $V_j$ is the difference of the weight counts at $j$ and $j+1$. This gives $V_0+V_2+V_4$ for $\mathrm{Sym}^2 V_2$ and $V_0+V_2+V_3+V_4+V_6$ for $\mathrm{Sym}^3 V_2$ (SM Sec. S6). In $\mathrm{Sym}^5 V_2$ the nonzero multiplicities at $j=(0,2,3,4,5,6,7,8,10)$ are $(1,2,1,2,1,2,1,1,1)$. Both level-five channels therefore occur twice (SM Sec. S7).

The last check projects the exact Legendre derivatives at fixed azimuthal number $m$ using the polynomial weight $(1-z^2)^m$. For $\mathcal Q=P_2(z)$ the triangle has $\lambda_3=-\mathcal O/14$ and $\lambda_5=(19/44)(1-9z^2)\mathcal O$ with $\mathcal O=\sin^3\theta\cos3\phi$. For $\mathcal D=x\sin\beta$, $\mathcal O=0$, it gives $\lambda_3=-(5z^2-1)x\sin\beta/7$, $\lambda_5=0$ and $\int\lambda_3^2d\Omega=(32\pi/1029)\sin^2\beta$. Both identities agree with the original numerical record. The first is the input to the unit-mode triangle in Eq. (S86).

## Commands and expected outputs

| Command | Expected result and stored comparison | Time (s) |
|---|---|---:|
| `python -B check_criterion.py` | triaxial ranks 7/7 and 3/3; axial kernel aligns with P3 and z. | 0.7 |
| `python -B check_criterion2.py` | five formula residuals, maximum 2.84e-14. | 0.8 |
| `python -B kernel_scan.py` | . `kernel_scan_output.txt` | 1.3 |

Times are wall seconds. The [smoke-test record](../SMOKE_TESTS.md) lists the individual comparisons.
