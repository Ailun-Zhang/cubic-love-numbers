(* Domains are the continuous envelopes of the two integer mode ranges. *)
Module[{j, m, u, a, d, n, nu, shear, field},
  u = m^2;
  a = -6 (j+3) (2 (j-1)^2+7) u ((j-1)^2-u) (j^2-u) /
       (j^2 (j-1) (j+1) (2 j-3) (2 j-1) (2 j+1) (2 j+3));
  d = -6 (j-2) (j+3) (2 (j+2)^2+7) u ((j+1)^2-u) ((j+2)^2-u) /
       (j (j+1)^3 (j+2) (2 j+1) (2 j+3)^2 (2 j+5));
  nu = {1, -(n-1)/(n+2)};
  shear = -4 nu/(n (n-1));
  field = 1+2 nu/(n-1);
  {
    Reduce[j >= 3 && 1 <= m <= j-2 && a >= 0, {j,m}, Reals],
    Reduce[j >= 3 && 1 <= m <= j && d >= 0, {j,m}, Reals],
    FullSimplify[{shear,field} /. n->4]
  }
]

