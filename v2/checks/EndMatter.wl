(* Checks for the End Matter of Horizon Resonances Give Black Holes Cubic Love Numbers.
   Euclidean Cartesian indices in three spatial dimensions, real STF applied tensors.
   Static gravitational tides. M=1, z=0 for the exterior, z=+1 for the horizon.
   The formal variables in the angular tests denote Cartesian coordinates, not charge.
   q, o and the test harmonics are homogeneous polynomials before restriction to S^2.
   Surface brackets denote averages with measure dOmega/(4 Pi). No fitted inputs.
   Independent input for benchmark is Table I and Appendix D of arXiv:2612.04246v1.
   Load this file with Get. All arithmetic is exact. *)
Module[{operator, square, benchmark, angular, checks},
(* Operator basis, coaxial limit, bridge and action evaluated on the triangle *)
operator = Module[{a,b,v,x,y,z,r,q,o,k,basis,id,con,xx,xt,D3proj,ratio,b1,b2,b3,b4,b5,b6,b7,a1,a2,a3,a4,a5,act,aligned},
v={x,y,z};r=v.v;
a={{a1,a2,a3},{a2,a4,a5},{a3,a5,-a1-a4}};
b={{{b1,b2,b3},{b2,b4,b5},{b3,b5,-b1-b4}},{{b2,b4,b5},{b4,b6,b7},{b5,b7,-b2-b6}},{{b3,b5,-b1-b4},{b5,b7,-b2-b6},{-b1-b4,-b2-b6,-b3-b7}}};
con[u_,w_]:=Module[{bs=Flatten/@w}, {Tr[u.u] Flatten[w].Flatten[w], Tr[(u.u).(bs.Transpose[bs])],Total[Tr[u.#.u.#]&/@w],Total[(Tr[u.#]&/@w)^2]}];
{xx,xt}= {con[a,b],con[-D[(3z^2-r)/2,{v,2}],-D[(5z^3-3z r)/2,{v,3}]]};
k=64/1002375 {18,-35,-10};
basis=Expand[xx[[4]]+xx[[1]]/2-2xx[[2]]-xx[[3]]];
id=Expand[(k.Take[xx,3])/4-16/1002375 {13,-15,-10}.xx[[{1,2,4}]]];
aligned={Take[xt,3],Take[xt,3].k,{30,14,5}.k};
ratio=Together[1/((4/11025)(1-(2119+544)/8151))];
q=(3z^2-r)/2;o=x^3-3x y^2;
act=Together[k.Take[con[-D[q,{v,2}],-D[o,{v,3}]],3]/4];
D3proj=Together[448/22275 * 81 * 1/4 * Integrate[z^2(1-z^2)^3,{z,-1,1}]];
{basis,id,aligned,ratio,ratio (1792/1061775),-ratio(1024/3185325),act,D3proj,Together[act-7/2 D3proj]}
];

(* General degree-four STF square and Eq. (S51) *)
square = Module[{a,b,v,x,y,z,r,q,o,con,bb,h4,ar,b1,b2,b3,b4,b5,b6,b7,a1,a2,a3,a4,a5,mphase},
v={x,y,z};r=v.v;
a={{a1,a2,a3},{a2,a4,a5},{a3,a5,-a1-a4}};
b={{{b1,b2,b3},{b2,b4,b5},{b3,b5,-b1-b4}},{{b2,b4,b5},{b4,b6,b7},{b5,b7,-b2-b6}},{{b3,b5,-b1-b4},{b5,b7,-b2-b6},{-b1-b4,-b2-b6,-b3-b7}}};
con[u_,w_]:=Module[{bs=Flatten/@w}, {Tr[u.u] Flatten[w].Flatten[w], Tr[(u.u).(bs.Transpose[bs])],Total[Tr[u.#.u.#]&/@w],Total[(Tr[u.#]&/@w)^2]}];

q=-v.a.v/2;o=-Sum[b[[i,j,h]]v[[i]]v[[j]]v[[h]],{i,3},{j,3},{h,3}]/6;
bb=Expand[v.Cross[D[q,{v}],D[o,{v}]]];
h4=Expand[bb-r Laplacian[bb,v]/14+r^2 Laplacian[Laplacian[bb,v],v]/280];
ar[n_]:=If[EvenQ[n],(n-1)!!,0];
mphase=Total[Function[t,t[[2]]Times@@(ar/@t[[1]])/(Total[t[[1]]]+1)!!]/@CoefficientRules[Expand[h4^2],v]];
{Expand[Laplacian[h4,v]],Expand[4410mphase-{18,-35,-10}.Take[con[a,b],3]],Together[(7/2)(448/22275)/4410-16/1002375],
Together[(512/12375)/(8/35)],Together[(7/2)(512/12375)-1792/12375]}
];

(* Independent tabulated coefficients tested on the triangle and the signed tilt *)
benchmark = Module[{v,x,y,u,r2,q,x3,x5,o,o5,nm,av,op,tri,slope,out},v={x,y,u};r2=v.v;
q=(3u^2-r2)/2;
x3=x(15u^2-3r2)/2;
x5=x(315u^4-210u^2 r2+15r2^2)/8;
o=x^3-3 x y^2;o5=o(r2-9u^2);
nm[n_]:=If[EvenQ[n],(n-1)!!,0];
av[p_]:=Total[Function[rule,rule[[2]]Times@@(nm/@rule[[1]])/(Total[rule[[1]]]+1)!!]/@CoefficientRules[Expand[p],v]];
op[qq_,oo_,test5_]:=Module[{a,b,t,j1,j2,contract,d5,log5},
 a=-D[qq,{v,2}];b=-D[oo,{v,3}];t=D[test5,{v,5}];
 If[!And@@(TrueQ[#==0]&/@Flatten[{Tr[a],Sum[b[[i,i]],{i,3}],Sum[t[[i,i]],{i,3}]}]),Return[$Failed]];
 j1=Sum[(a.a)[[i,j]]Flatten[t[[i,j]]].Flatten[b],{i,3},{j,3}];
 j2=Sum[a[[i,j]]a[[k,l]]Flatten[t[[i,j,k]]].Flatten[b[[l]]],{i,3},{j,3},{k,3},{l,3}];
 contract=128(-4j1+5j2)/1290056625;
 d5=-contract/(11av[test5^2]);
 log5=1833975/448 d5;
 {j1,j2,contract,av[test5^2],d5,log5}];
tri=op[q,o,o5];slope=op[q,x3,x5];
out=<|"Triangle"->tri,"Tilt"->slope,"Checks"->{tri[[-1]]-76/11,slope[[-1]]+304/231,slope[[-2]]+1024/3185325}|>;
out];

(* Angular decomposition (19), harmonicity and normalizations *)
angular = Module[{x,y,z,q,o,r,v,o5,br,ang,l3,l5,t,tri},
v={x,y,z};r=v.v;q=(3 z^2-r)/2;o=x^3-3 x y^2;
o5=(r-9 z^2)o;
br[f_]:=Expand[v.Cross[D[q,{v}],D[f,{v}]]];
ang=br[br[o]];l3=Together[Laplacian[ang,v]/18];l5=Expand[ang-r l3];
tri={(Simplify[Laplacian[br[o],v]]),Laplacian[o5,v]//Expand,Expand[ang+81 z^2 o],Expand[l3+9o],Expand[l5-9o5],Together[9(448/22275)-448/2475],Together[9(76/99)-76/11]};
{tri,Together[1/4 Integrate[(1-t^2)^3(1-9 t^2),{t,-1,1}]],Together[1/4 Integrate[(1-t^2)^3,{t,-1,1}]],Together[1/4 Integrate[(1-t^2)^3(1-9 t^2)^2,{t,-1,1}]]}
];

checks = {operator === {0,0,{{540,252,90},0,0},1833975/448,76/11,-304/231,1792/12375,512/12375,0},
 square === {0,0,0,448/2475,0}, benchmark["Checks"] === {0,0,0},
 angular === {{0,0,0,0,0,0,0},0,8/35,128/385}};
<|"Verified"->And@@checks,"Operator"->operator,"Square"->square,
 "Benchmark"->benchmark,"Angular"->angular|>
]
