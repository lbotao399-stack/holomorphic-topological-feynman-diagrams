# Cold audit of the seven-dimensional W6 reduction: p letters and exact rational fixtures

This audits only the already claimed t03 hyperlog fibre, not a further dimension. Setup: after first virtual spoke and x=t02 integration, p is the degree-two rim4 split and y=t03 remains. Write U_d=A+Bx, U₀=C+Dx, with C,D quadratic in p and A,B p-independent. The log argument before p integration is AD/(BC); Δ=AD−BC is A² times the square of the short-endpoint virtual dipole current on f=02. The variable r denotes the reunited rim35 resistance.

## Full p-alphabet and absence of extra radicals
The compact x-fibre expression expands from J_j(λ), λ=Δ/(BC). Its only p-dependent factors that can enter rational denominators or log arguments are C,D,Δ: the current cofactor polynomial P₄(θ,p) has coefficients polynomial in p (cofactor degree at most four in p; sample at fixed rational θ for interpolation), short-current numerator is polynomial and its denominator is C+Dx, and A,B do not depend on p. Thus the p simple-pole/log alphabet is exactly contained in endpoints 0,1,∞, the two roots of C, the two roots of D, and the affine current root η of Δ (with possible omissions or coincident letters). In particular there is no extra quadratic for Δ. At the source-dependent zeros of the polynomial numerator no pole or log letter is introduced.

Write a,b,c for the baseline two-by-two Green entries at vertices3,5 for each x endpoint network, and q(y)=a+(1−a)y. If Q_s(p;y)=q(y)R_s(p;y)=d₀+d₁p+d₂p², s=C or D, then the p roots are
p_(s,−)=[−d₁+r q σ_s]/(2d₂),   p_(s,+)=[−d₁−r q σ_s]/(2d₂),
where σ_C=1 and σ_D=v>0 after rationalization. The subscript − denotes its negative location, since d₂<0. The proof is the exact identity disc_p Q_s=(r q)[r q+4(b−(ac−b²)/r)y]. The C network has b/(ac−b²)=1/r, the D network strict greater, so the substitution v²=[r q+4(b−(ac−b²)/r)y]/(r q) for D makes **all** these roots rational functions of v and the outside coefficients. When an affine current root goes to infinity (zero slope), take the rational constant-current limit. Factors at y endpoints correspond to the already stated finite v endpoints, not a new algebraic curve.

## No physical p branch crossings, including Δ
Both endpoint virtual resistances R_C=C/A and R_D=D/B are strictly concave p-quadratics positive at 0,1; each has one negative and one >1 root. Thomson monotonicity, or the exact rank-one energy identity, gives R_D−R_C as a positive constant times a squared affine polynomial for all real p. Thus positive intervals nest and D−≤C−<0<1<C+≤D+. Equality of external roots is possible in principle only where that affine dipole current also vanishes, and does not cross the integration contour.

In fact Δ>0 throughout physical p∈[0,1] at every positive y and other outside resistances. In the x=0 endpoint, spoke02 shorts 2 to hub ground. After suppressing 4, the virtual dipole injects positive total current into the free nodes 3,5 with weights 1−p,p. The ungrounded graph has a connected path 1−6−5−3, and its positive grounded Green operator gives strict positive potentials at both 1 and 3 for all those p. At zero-voltage vertex2 the original short-spoke current oriented 0→2 is, by source-free Kirchhoff, z_f(0,p)=−φ₁/t12−φ₃/t23<0. Thus Δ=A² z_f² never vanishes on [0,1], and η remains outside or moves through infinity. This improves the prior removable-zero allowance: for strict positive physical coordinates there is no such p zero at all, although rational formulas can still have apparent v singularities from external root collisions or endpoints. The logarithm log(AD/BC)=log(R_D/R_C) is real positive throughout the p contour. At a fixed positive outside slice and y point the original compact p,θ integrand is analytic in y on a small complex neighborhood because all its true denominators are uniformly nonzero; this rules out an actual passage of the combined fibre through an internal y branch, while individual decomposed hyperlog terms may need common continuation. Algebraic v letters after p integration are only zeros/poles of rational root functions, endpoint/root differences and root-root differences (plus rational prefactors); the choice of branches is anchored by this positive compact integral.

## Two exact fixtures, all retained fixed resistances 1 except r
In these checks the outside H edges other than r and the varying y are all 1. The baseline y=1 Green triples (a,b,c) are:
* r=1: C=(21/55,8/55,24/55), D=(17/33,7/33,31/66); D ratio v²=(17+18y)/(17+16y). The two C roots are −y/(1+y),21/13. The affine Δ root is η(y)=22y/(12y−1).
* r=3: C=(47/107,8/107,56/107), D=(19/31,4/31,67/124); D ratio v²=(19+13y)/(19+12y). The two C roots are −y/[3(1+y)],47/39. The affine Δ root is η(y)=16y/(12y−1).

At r=1, v=21/20 gives y=697/144, C roots (−697/841,21/13), D roots (−17/10,697/430), η=7667/4110. At r=3, v=31/30 gives y=1159/168, C roots (−1159/3981,47/39), D roots (−19/30,1159/960), η=4636/3435. Both verify the exact strict order D−<C−<0<1<C+<D+<η. Their exact difference R_D−R_C has zero discriminant, independently checking the squared-affine condition. For these fixtures η passes through infinity at y=1/12, not through [0,1]. Their p denominators, including the D roots after v substitution, do not require any further square root. No all-parameter assertion about ordering η relative to exterior C/D roots is needed.

The audit confirms the prior 7D reduction as a constructive hyperlog procedure: rationalized p-primitive arguments are rational functions in v over the fixed outside-coefficient field, so derivatives of their dilogs require only logs of rational arguments times rational differentials. Partial fractions and integration by parts give iterated integrals of length at most three, with possible algebraic letters (factorization of rational functions) but without an extra nonrational function of v. This distinction is important: letter locations can be algebraic in the seven fixed variables; the claim is only one-variable reducibility in v, not simultaneous rationality in all variables or a further dimension reduction.

Exact independent rational Green/fixture replay (replace text by console.log standalone):
```javascript

const g=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a;};
const F=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b;}let d=g(a,b);return [a/d,b/d];};
const Z=F(0),O=F(1),add=(a,b)=>F(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>F(a[0]*b[0],a[1]*b[1]),div=(a,b)=>F(a[0]*b[1],a[1]*b[0]),str=a=>a.join('/');
function solve(which,r){let ed=[[0,1],[0,3],[0,5],[0,6],[1,2],[2,3],[3,5],[5,6],[6,1]];if(which===0)ed=ed.map(e=>e.map(x=>x===2?0:x));
let vs=[...new Set(ed.flat())].filter(x=>x!==0).sort((a,b)=>a-b), nn=vs.length, T=Array.from({length:nn},(_,i)=>Array.from({length:nn+2},(_,j)=>j===nn?(vs[i]===3?O:Z):j===nn+1?(vs[i]===5?O:Z):Z));
for(let j=0;j<ed.length;j++){let [u,v]=ed[j],a=vs.indexOf(u),b=vs.indexOf(v),c=j===6?F(1,r):O;if(a>=0)T[a][a]=add(T[a][a],c);if(b>=0)T[b][b]=add(T[b][b],c);if(a>=0&&b>=0){T[a][b]=sub(T[a][b],c);T[b][a]=sub(T[b][a],c);}}
for(let i=0;i<nn;i++){let q=T[i][i];for(let j=i;j<nn+2;j++)T[i][j]=div(T[i][j],q);for(let k=0;k<nn;k++)if(k!==i){let a=T[k][i];for(let j=i;j<nn+2;j++)T[k][j]=sub(T[k][j],mul(a,T[i][j]));}}
let k=vs.indexOf(3),z=vs.indexOf(5),a=T[k][nn],b=T[k][nn+1],c=T[z][nn+1];
let Rp=[a,add(sub(mul(F(2),b),mul(F(2),a)),F(r)),sub(add(sub(a,mul(F(2),b)),c),F(r))],u=[a,sub(b,a)],us=[mul(u[0],u[0]),mul(F(2),mul(u[0],u[1])),mul(u[1],u[1])],q=[a,sub(O,a)];
let Q=Rp.map((v,j)=>[sub(mul(q[0],v),us[j]),add(mul(q[1],v),us[j])]);
const conv=(a,b)=>[mul(a[0],b[0]),add(mul(a[0],b[1]),mul(a[1],b[0])),mul(a[1],b[1])];
let A=conv(Q[1],Q[1]),B=conv(Q[0],Q[2]),D=A.map((v,i)=>sub(v,mul(F(4),B[i])));
let cp=D.reduce((z,a)=>z*a[1]/g(z,a[1]),1n),pp=D.map(a=>a[0]*(cp/a[1])),gg=pp.reduce(g,0n);pp=pp.map(a=>a/gg);
let ds=pp[1]**2n-4n*pp[0]*pp[2];
return {which,r,abc:[a,b,c].map(str),Q:Q.map(a=>a.map(str)),disc:D.map(str),primitive:pp.map(String),ds:String(ds)};
}

const parse=s=>F(...s.split("/")),lt=(a,b)=>a[0]*b[1]<b[0]*a[1];
function fixture(r,v){
const sc=solve(0,r),sd=solve(1,r),[a,b,c]=sd.abc.map(parse),gg=sub(mul(a,c),mul(b,b)),delta=sub(b,div(gg,F(r))),m=sub(mul(v,v),O);
const y=div(mul(m,mul(F(r),a)),sub(mul(F(4),delta),mul(m,mul(F(r),sub(O,a)))));
function data(sol,mulV){let a=parse(sol.abc[0]),q=add(a,mul(sub(O,a),y)),Q=sol.Q.map(([c,d])=>add(parse(c),mul(parse(d),y))),sq=mul(mul(F(r),q),mulV);
let rr=[div(add(neg(Q[1]),sq),mul(F(2),Q[2])),div(sub(neg(Q[1]),sq),mul(F(2),Q[2]))]; 
let disc=sub(mul(Q[1],Q[1]),mul(F(4),mul(Q[0],Q[2])));return {rr,rc:Q.map(z=>div(z,q)),discCheck:str(disc)===str(mul(sq,sq))};}
let C=data(sc,O),D=data(sd,v),dif=D.rc.map((z,i)=>sub(z,C.rc[i]));
let eta=div(neg(dif[1]),mul(F(2),dif[2]));
let difdisc=sub(mul(dif[1],dif[1]),mul(F(4),mul(dif[0],dif[2])));
let order=[["C−",C.rr[0]],["D−",D.rr[0]],["0",Z],["1",O],["C+",C.rr[1]],["D+",D.rr[1]],["eta",eta]].sort((x,y)=>lt(x[1],y[1])?-1:lt(y[1],x[1])?1:0).map(x=>x[0]).join(" < ");
return {r,v:str(v),y:str(y),C:C.rr.map(str),D:D.rr.map(str),eta:str(eta),square:dif.map(str),diffdisc:str(difdisc),checks:[C.discCheck,D.discCheck],order};
}
console.log([fixture(1,F(21,20)),fixture(3,F(31,30))]);

```
