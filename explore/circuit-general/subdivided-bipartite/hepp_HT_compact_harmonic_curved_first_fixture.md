# Curved harmonic transport: first nonzero finite-rank correction

This is an exact finite-dimensional Hodge/Fourier operator model of the compact Ward splitting, with ordinary color and rank-two exterior algebra. It is NOT a claim that its mode matrices are multiplication by local torus functions. The spectral heat endpoint is explicit, so it isolates the compact harmonic mechanism without convergence or geometric-routing ambiguity. No anomaly conclusion is drawn.

## Criterion and first possible coefficient

Use the transferred maps p_V,i_V,h_V,L from the earlier harmonic Schur note. Along the orbit of a fixed even G, U=e^(tG), define A=p_0 U i_V where p_0 is the transferred projection at the base, and compare the finite transport derivative with the bare harmonic heat term:
ξ(t)=∂_t log Ber A−Str_H(p_V G i_V).
The general identity is ξ=Str_H(A^(-1)Y+A^(-1)Z A^(-1)X) with X,Y,Z as in hepp_HT_compact_curved_transfer_t_independent_criterion.md. Thus it is linear in the explicit curvature but can be genuinely nonzero. At t=0 always ξ=0, even for curved V: A=I, p_V L=L i_V=0, so both Y and the product with X vanish. To detect it one needs the next gauge coefficient.

At the base abbreviate p=p_V,i=i_V. Exact differentiation gives A′=p G i and A″=p G² i−2 p G L[D,G]i at t=0; terms with pL drop. Also (p_V)'=−p[D,G]L, (i_V)'=−L[D,G]i. Hence
ξ′(0)=Str_H[p G(I−ip)G i+p[D,G]L G i−p G L[D,G]i].
Insert DL+LD=I−ip+LCL; the crossed D terms cancel and use pD=h p+pCL and Di=i h+LCi. The h terms are a finite graded anticommutator and trace to zero, leaving the exact one-curvature diagnostic
ξ′(0)=Str_H[p C L G L G i + p G L G L C i − p G L C L G i].
This is a practical sufficient condition: if the three displayed traces vanish then the first curved finite correction vanishes. A stronger structural condition is that all maps except C preserve or raise a fixed exterior filtration, and C strictly raises it, as in the circle-independent test. Projected curvature h² alone does not appear in this criterion.

## Explicit model with projected curvature and correction both nonzero

Use Ω=Λ(e1,e2)⊗span{0,p,q}⊗C², with mode indices 0,1,2. Let Q=e1∧D1+e2∧D2, P=ι1 D1+ι2 D2 where D1=diag(0,1,0), D2=diag(0,0,1) on modes. Then Δ=I−Π, Π is projection onto mode 0 and H_t=Π+e^(−t)(I−Π). Thus P_(ε,L)=(e^(−ε)−e^(−L))P and K−I→−Π exactly; in a decaying-heat setting the upper endpoint would instead vanish. Color factors commute with these heat operators.

Write E_ab for mode matrix units and H,E for two color matrices with [H,E]≠0, e.g. standard sl2 H,E on C². Choose
V=λ[e1∧(E02⊗I+E00⊗H)+e2∧(E00⊗E)],
G=(E10+E21)⊗I.
There is no outgoing V from the harmonic mode except to itself, so i_V=i. On that mode D restricts to λ(e1∧H+e2∧E), therefore h_V²=p_V C i_V=λ² e1e2∧[H,E]≠0 exactly: it is not a differential. The linear-in-λ curvature comes only from the off-diagonal mode link and equals λ e1e2∧ E02⊗I. At first λ replace transferred maps in the diagnostic by the bare maps. The first trace p C P G P G i acts as identity on the harmonic top exterior component (and zero elsewhere): G sends 0→p, P contracts e1, G sends p→q, P contracts e2, and C sends q→0 while restoring both exterior forms. Its trace is 2 from color. The other two traces vanish at this order since pG=0. Hence ξ′(0)=2λ+O(λ²). The finite curved Jacobian correction is genuine; removing only the bare harmonic defect, or treating the projected operator as a complex, is not valid for this model.

The dependency-free replay below checks the coefficient with the single scalar off-diagonal mode link before tensoring color. It computes the three curvature pieces [1,0,0], independently expands the harmonic log derivative and the bare projection derivative (respectively 0 and −1), and obtains difference +1. Tensoring the scalar leading link by I₂ doubles it; the color block at mode 0 affects projected curvature at order λ² but not the leading diagnostic because it commutes with Q. Thus both pieces are separately auditable.

This models the difference between a nonvanishing upper heat projection and the decaying-heat response, while explicitly retaining the background-curvature correction to a harmonic transport completion. It does not assert this finite mode algebra is the full local compact field theory or imply a physical anomaly.

## Exact finite matrix replay

```javascript
const n=3,d=12,z=()=>Array(144).fill(0), ad=(x,y)=>x.map((a,i)=>a+y[i]), sc=(x,s)=>x.map(a=>a*s);
function mu(x,y){const a=z();for(let i=0;i<d;i++)for(let k=0;k<d;k++)if(x[i*d+k])for(let j=0;j<d;j++)a[i*d+j]+=x[i*d+k]*y[k*d+j];return a;}
const seq=(...x)=>x.reduce(mu), E=(a,b)=>Array.from({length:9},(_,i)=>Number(i===3*a+b));
function block(i,j,T){let x=z();for(let k=0;k<3;k++)for(let l=0;l<3;l++)x[(3*i+k)*12+3*j+l]=T[3*k+l];return x;}
function op(i,cut,T){let x=z();for(let s=0;s<4;s++){let b=1<<i;if(Boolean(s&b)===cut)x=ad(x,sc(block(s^b,s,T),i===1&&(s&1)?-1:1));}return x;}
const lift=T=>[0,1,2,3].map(i=>block(i,i,T)).reduce(ad);
const Q=ad(op(0,false,E(1,1)),op(1,false,E(2,2))),P=ad(op(0,true,E(1,1)),op(1,true,E(2,2)));
const V=op(0,false,E(0,2)),G=lift(ad(E(1,0),E(2,1))), Pi=lift(E(0,0));
const sh=x=>[1,-1,-1,1].reduce((s,w,i)=>s+w*x[(i*3)*12+i*3],0);
const C=ad(seq(Q,V),seq(V,Q)), d0=ad(seq(Q,G),sc(seq(G,Q),-1)),d1=ad(seq(V,G),sc(seq(G,V),-1));
const dp=sc(seq(V,P),-1),dL=sc(seq(P,V,P),-1),di=sc(seq(P,V),-1);
const pieces=[sh(seq(C,P,G,P,G)),sh(seq(G,P,G,P,C)),-sh(seq(G,P,C,P,G))];
const A1=ad(seq(dp,G),seq(G,di)),A1sq=ad(seq(G,Pi,A1),seq(A1,Pi,G));
const b=ad(ad(ad(seq(dp,G,P,d0),seq(G,dL,d0)),seq(G,P,d1)),seq(G,P,d0,di));
const a=ad(ad(ad(seq(dp,d0,P,G),seq(d0,dL,G)),seq(d1,P,G)),seq(d0,P,G,di));
const logSecond=sh(ad(ad(seq(dp,G,G),seq(G,G,di)),sc(b,-2)))-sh(A1sq);
const bareSecond=-sh(ad(a,b)), out={pieces,logSecond,bareSecond,difference:logSecond-bareSecond};
if(out.difference!==1||pieces.reduce((a,b)=>a+b)!==1)throw Error(JSON.stringify(out));

console.log(JSON.stringify(out));
```
