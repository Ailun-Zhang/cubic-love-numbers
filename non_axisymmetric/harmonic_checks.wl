(* Exact checks in R^3. Homogeneous input p has degree d. Project on the unit sphere,
   returning the degree-l solid harmonic. No implementation-A or -B data are loaded. *)
Module[{r2,lap,harm,pr,pz,mu,q,nu,i2,i3,h2,h4,
    l3,l5,tri,uz,fz,az,ly,xyz,dz,axis,north,c2,m4,m6,cert,
    termx,termy,x2,x4,mon,pole,ca,cb,cd,hj,mat,
    phi,pm,flags,disc,minor,pure4,pure6,
    pos1,pos2,shape,sq3,dcheck,shift,shapeTri,rootTri,peakTri,
    x,y,z,a,b,xx,yy,u,v,w,c,m,t,f,ss,dd},
  r2=x^2+y^2+z^2;
  lap[p_] := D[p,{x,2}]+D[p,{y,2}]+D[p,{z,2}];
  harm[p_,d_] := Expand[Sum[(-1)^k r2^k Nest[lap,p,k]/
               Product[2j(2d-2j+1),{j,1,k}],{k,0,Floor[d/2]}]];
  pr[p_,d_,l_] := With[{k=(d-l)/2},harm[Expand[Nest[lap,Expand[p],k]/
               Product[2j (2l+2j+1),{j,1,k}]],l]];
  pz[l_] := Expand[Sum[Coefficient[LegendreP[l,f],f,l-2j] z^(l-2j) r2^j,{j,0,Floor[l/2]}]];
  north[p_] := p/.{x->0,y->0,z->1};
  c2[p_,j_] := north[D[p,{x,2}]-D[p,{y,2}]]/(j(j-1));
  mu = {(-a+b)/2,(-a-b)/2,a};
  i2 = Total[mu^2]; i3 = Total[mu^3]; q = mu.{x^2,y^2,z^2};
  nu = (mu^2-i2/3).{x^2,y^2,z^2};
  h2=pr[q^2,4,2]; h4=pr[q^2,4,4];
  disc=Times@@(Subtract@@@Subsets[mu,{2}])^2;
  l3[din_,oin_] := pr[din(-20/21 h2 r2+5/7 h4),5,3]+
                     pr[oin(15/28 h2 r2-55/126 h4),7,3];
  l5[oin_] := pr[oin(-57/22 h2 r2+1235/396 h4),7,5];
  tri=x^3-3 x y^2;
  uz={pz[3],z (x^2-y^2)};
  fz={pz[5],(3z^2-r2) z (x^2-y^2),z(x^4-6x^2y^2+y^4)};
  az={{20/7 dd^2,16/7 ss dd},{-15 ss dd,-12 ss^2+2/3 dd^2},{-15/2 dd^2,-12 ss dd}}/.{ss->-a/2,dd->b/2};
  minor=Factor[Det[az[[#]]]]&/@Subsets[Range[3],{2}];
  xyz=Expand[l5[x y z]+76/33 x y z nu];
  dz=Expand[l3[z,0]-(4/63 b^2 pz[3]+10/21 a b z(x^2-y^2))];
  axis=Expand[({l3[z,pz[3]],l5[pz[3]]}/.b->0)];
  ly=Expand[Table[(99/19)l5[uz[[i]]]-fz.az[[All,i]],{i,1,2}]];
  (* Level five, raw free projections at level three. X and Y use any bases of
     the three-reflection-even sectors. Relative normalizations are immaterial. *)
  x2=xx pz[2]+yy (x^2-y^2);
  x4=u pz[4]+v (7z^2-r2)(x^2-y^2)+w(x^4-6x^2 y^2+y^4);
  pure4=4881344/8085825 pr[q (i3 q-i2 nu),4,4];
  pure6=1071392/353925 pr[q(i2 q^2-6 nu^2),6,6];
  m4=pr[x2(-175/99 h2 r2+35/18 h4),6,4]+
     pr[x4(189/275 h2 r2-182/297 h4),8,4];
  m6=pr[x4(-15484/3575 h2 r2+3871/715 h4),8,6];
  mon=pr[i2 q^2-6 nu^2,4,4];
  cert[f_,g_] := Factor[474a north[f]-158b c2[f,4]+221a north[g]-65b c2[g,6]];
  pole = Factor[-24((pure4+pure6)/.{x->1,y->0,z->0})/.{a->-1-t,b->1-t}];
  (* Entry formulas for general c and edge azimuths. *)
  ca[c_] := 6(c+4)(2c^2+7)/(c(c+1)^2(c+2)(2c-1)(2c+1)(2c+3)(2c+5));
  cb[c_] := 18(c-1)(c+4)/((c+1)(c+2)^2(2c+1)(2c+3)(2c+5)^2);
  cd[c_] := 6(c-1)(c+4)(2c^2+12c+25)/((c+1)(c+2)^3(c+3)(2c+3)(2c+5)^2(2c+7));
  hj[j_,m_] := ((j+1)^2-m^2)((j+2)^2-m^2);
  mat[c_,m_]:=m^2{{-ca[c]hj[c-1,m],cb[c](3c^2+9c+5-5m^2)},{0,-cd[c]hj[c+1,m]}};
  phi[j_,m_] := Expand[Factorial[j]/Factorial[j+m] (x+I y)^m Sum[
        Coefficient[LegendreP[j,f],f,j-2k] Factorial[j-2k]/Factorial[j-2k-m] z^(j-2k-m) r2^k,
        {k,0,Floor[(j-m)/2]}]];
  pm[j_,m_]:=If[m<=j,phi[j,m],0];
  termx=Table[Expand[({l3[pm[1,m],0],0}/.{a->1,b->0})-
              mat[2,m][[All,1]] {phi[3,m],phi[5,m]}],{m,0,1}];
  termy=Table[Expand[({l3[0,phi[3,m]],l5[phi[3,m]]}/.{a->1,b->0})-
              mat[2,m][[All,2]] {phi[3,m],phi[5,m]}],{m,0,3}];
  (* c=3 projection coefficients derived from the local cubic source record. *)
  dcheck=Table[Expand[({pr[phi[2,m](-175/99 h2 r2+35/18 h4),6,4],0}/.{a->1,b->0})-
              mat[3,m][[All,1]] {phi[4,m],phi[6,m]}],{m,0,2}];
  shift=Table[Expand[({pr[phi[4,m](189/275 h2 r2-182/297 h4),8,4],
      pr[phi[4,m](-15484/3575 h2 r2+3871/715 h4),8,6]}/.{a->1,b->0})-
              mat[3,m][[All,2]] {phi[4,m],phi[6,m]}],{m,0,4}];
  pos1=Reduce[c>=2 && 1<=m<=c-1 && mat[c,m][[1,1]]>=0,{c,m},Reals];
  pos2=Reduce[c>=2 && 1<=m<=c+1 && mat[c,m][[2,2]]>=0,{c,m},Reals];
  sq3=Expand[({l3[0,tri],l5[tri]}/.{a->1,b->0})-{-tri/14,19/44(r2-9z^2)tri}];
  shapeTri=(10/7-95/11(1-9z^2))(1-z^2)^(3/2);
  rootTri=z/.First[Solve[10/7-95/11(1-9z^2)==0&&z>0,z,Reals]];
  peakTri=z/.First[Solve[D[shapeTri,z]==0&&1>z>0,z,Reals]];
  shape=Factor[cert[pure4,pure6]/disc];
  flags=<|"projectQ"->(Expand[{h2-4/7 nu,h4-q^2+h2 r2+2/15 i2 r2^2}]==={0,0}),
   "harmonics"->(Expand[lap/@{q,nu,h2,h4,x2,x4}]===ConstantArray[0,6]),
   "level4"->(Flatten[{xyz,dz,axis,ly,sq3}]===ConstantArray[0,8]),
   "triangle"->(FullSimplify[{rootTri^2,peakTri^2}]==={37/399,303/665}),
   "level5_mixed"->(cert[m4,m6]===0),"monopole"->(cert[mon,0]===0 && Expand[mon]=!=0),
   "level5_discriminant"->(shape===25600/18711),
   "level5_pole"->(Expand[pole-248384512/22297275(t-1)(t+2)(2t+1)^2]===0),
   "c2_and_c3"->(Union[Flatten[{termx,termy,dcheck,shift}]]==={0}),
   "diagonal_signs"->({pos1,pos2}==={False,False})|>;
  <|"pass"->And@@Values[flags],"flags"->flags,"l4Minors"->minor,
  "l5Ratio"->shape,"l5PureCertificate"->cert[pure4,pure6],
  "l5MonopoleProjectionAtNorth"->Factor[north[mon]],
  "l5PureF2AtFirstAxis"->pole,"m11Andm22Nonnegative"->{pos1,pos2},
  "triangleZeroPeakHeight"->N[{rootTri,peakTri,shapeTri/.z->peakTri},14],
  "edgec5m5"->mat[5,5][[All,2]],"c2m1"->mat[2,1],"c2m1Det"->Det[mat[2,1]]|>
]
