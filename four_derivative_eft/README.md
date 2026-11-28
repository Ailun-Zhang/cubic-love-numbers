# Four-derivative terms

Letter Eq. (7), SM S7 and Table S1 use $c_1(F^2)^2+c_2RFF+c_3(F\tilde F)^2$. The two electrostatic towers have zero first-order shift. The quadrupolar invariant acquires $(192/35)(20c_1+31c_2)\mathcal Qr^3\log r$. The octupole has $\kappa_3=-(10/21)(44c_1+67c_2)$ in horizon units.

| Route | Calculation | Command from the route folder |
|---|---|---|
| [A](route_a/README.md) | Radial Frobenius solution, adjoint pairing and tensor residuals | `wolframscript -file verify_eft.wl` |
| [B](route_b/README.md) | Throat action, nonlinear-electrodynamics equations and direct Riemann-basis check | `wolframscript -file eft_linear_log_action.wl` and `wolframscript -file eft_riemFF_check.wl` |

The route pages give the full commands, timings, checks, basis conversions and limits of the extrapolation in $\ell$.
