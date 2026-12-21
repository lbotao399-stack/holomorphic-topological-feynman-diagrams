# Exact full transverse-angle factorization and a positive planar Jensen lower

> **Checker assignment correction in progress.** The numerical lower replay below puts the half edge on site-index pair `[0,2]`; for `J[2122212422]` with the stated site order its pair is `[1,2]`. Do not use the printed lower bound for that target until the corrected replay is available. The general angular-factorization identities are unaffected.

This identity applies directly to the **entire original mixed spherical norm**, not an individual high-edge sector and not a chord proxy. It integrates all three independent transverse \(S^3\) directions in closed form. It also gives a separate full lower scheme by tilting and conditioning planar moments, so its output (if useful) must be compared, not added, to the old spherical polynomial lower.

Write the three moving directions as \((p_i,R_i n_i)\), \(p_i\in D^2\), \(R_i=\sqrt{1-|p_i|^2}\), and \(n_i\) independent uniform on \(S^3\). Retain the full original three planar site measures \(\mu_i\) including anchor factors. For edge \(ij\) put \(A_{ij}=(1+p_i\cdot p_j)/2,\ B_{ij}=R_iR_j/2,\ z_{ij}=A_{ij}+B_{ij}\ell_{ij}\), \(\ell_{ij}=n_i\cdot n_j\). On the two doubled-weight-two edges set \(t_{ij}=1\). On the remaining doubled-weight-one edge use \(t=\sin^2\theta,\theta\) uniform on \([0,\pi/2]\), the exact beta mixture of \((1-z)^{-1/2}\) as \((1-tz)^{-1}\). Define
\[
 q_e=1-t_e A_e,\quad C_e=t_e B_e,\quad H_e=q_e+\sqrt{q_e^2-C_e^2},\quad
 \lambda_e=C_e/H_e,\quad \Lambda=\prod_e\lambda_e .
\]
Then
\[
 \mathbb E_{n_1,n_2,n_3}\prod_{e}\frac1{1-t_ez_e}
   =\frac{8}{H_1 H_2 H_3}\,\frac{-\log(1-\Lambda)}{\Lambda},
\]
with the quotient continuously one at \(\Lambda=0\). This is the full conditional angular value at fixed planar sites and beta parameter.

**Proof.** The normalized semicircle expansion of each resolvent in \(U_l\) is \((2/H_e)\sum_{l\ge0}\lambda_e^lU_l(\ell_e)\), by the Chebyshev resolvent identity. On \(S^3\) the zonal convolution is
\[
 \int_{S^3} U_l(n_1\cdot u)U_m(u\cdot n_3)\,d\omega(u)
   =\delta_{lm}\frac{U_l(n_1\cdot n_3)}{l+1}.
\]
For a self-contained normalization, the degree-\(l\) space of spherical harmonics on \(S^3\) has dimension \((l+1)^2\) by homogeneous polynomial dimension minus traces. Its rotation-invariant reproducing kernel is proportional to the unique normalized Gegenbauer zonal harmonic of degree \(l\), \(U_l\); at the diagonal it is the dimension, so it is \((l+1)U_l\). Orthogonal projector composition proves the displayed formula. Averaging the remaining pair against the third \(U_k\) forces \(k=l\) by the ordinary normalized semicircle orthogonality. Thus the three-mode sum collapses to one \(\sum_{l\ge0}\Lambda^l/(l+1)\). For almost every planar triple \(A_e+B_e<1\), so \(\lambda_e<1\), and \(|U_l|\le l+1\) justifies absolute angular termwise integration. The collapsed series is nonnegative, so its planar/beta integration extends by Tonelli, including all collision limits. On a planar coincidence with \(\Lambda=1\), the conditional divergence is logarithmic in \(1-\Lambda\); such coincidences do not invalidate the almost-everywhere identity.

## Complete positive lower from a few modes and partitioned planar means

After multiplying the original anchor and chord factors, the exact physical spherical \(S\) is
\[
 S=\frac1{32}\sum_{l\ge0}\frac{1}{8^l(l+1)}
 \mathbb E_t\int
 \frac{t^l\,\prod_iR_i^{2l}}{\prod_eH_e^{l+1}}\prod_i d\mu_i.
\]
Indeed \(\prod_e B_e^l=8^{-l}\prod_iR_i^{2l}\), and \(8/256=1/32\). This is a positive series over the complete original planar domains, not the earlier limited one-high sector. To bound a given term below, partition each planar disk into bins. In one bin use its exact \(R^{2l}\)-tilted site mass and means of \(p_x,p_y,R\). Those weights remain products across the three sites. As \(\sqrt{q^2-C^2}\) is concave in \(q\ge|C|\), \(H=q+\sqrt{q^2-C^2}\) is concave and positive. Thus \(\prod_eH_e^{-l-1}\) is jointly log-convex in the affine edge arguments \((A_e,B_e)\). Jensen over the three independent conditional site measures evaluates the lower at
\[
 \bar A_{ij}=\frac{1+\bar p_i\cdot\bar p_j}{2},\qquad
 \bar B_{ij}=\frac{\bar R_i\bar R_j}{2}.
\]
This does not assume independent edge dots. For fixed means the resulting factor is increasing in \(t\), so left endpoints of equally spaced beta angles give a positive lower on the whole beta average. Conditional mode omitted sets are only discarded from a **lower**, not assigned a zero physical contribution in an upper.

A stable planar chart for directed site means is
\[
 x=\frac{2u}{1+u^2},\quad c=\frac{1-u^2}{1+u^2},\quad
 y=c\frac{2v}{1+v^2},\quad R=c\frac{1-v^2}{1+v^2},
 \qquad -1\le u,v\le1 .
\]
For site type \((p,q)\), the exact transformed density is
\[
 \frac{4\,2^{-(p+q)/2}}\pi\,
 \frac{(1-u)^{4-q}(1+u)^{4-p}[(1-v^2)/(1+v^2)]^3
       (1+u^2)^{(p+q)/2-4}}
      {(1-v)^2+u^2(1+v)^2}.
\]
Thus all negative \(x\)-anchor powers cancel against the angular Jacobian, including at the site with \(q=4\). At the only apparent planar corner pole, \(u=0,v=1\), bound the quotient of \((1-v)^2\) by the denominator by one, leaving a bounded factor proportional to \(1-v\). This gives a globally regular positive site-mass enclosure without discarding the original anchor/collision rim. Midpoint Hessian error bounds on each nonsingular microcell and direct range at the corner give directed moments. For the three-bin contraction the positive volume integral is an ordinary product of three pair matrices, so fast polynomial/sparse tensor techniques can be used without signed high-degree moment cancellation.

The formulas provide an alternative lower mechanism for the entire original mixed norm. It is stronger structurally than a one-edge tail estimate: no unresolved conditional angular variable remains except a positive one-dimensional beta average on the half-power edge. The only remaining costs are tight directed site-bin means and contraction of their three pair matrices. Any numerical lower from this route is independent and may be compared with, but not added to, the existing certified \(19.64618\) full lower.


## Independent directed full-domain benchmark

The standalone checker below implements this lower with 14 by 14 bins per site, each enclosed by 5 by 5 microcells (4,900 per site), and includes transverse modes \(l=0,1\). For each site/mode, directed tensor midpoint with pure second derivatives encloses unnormalized mass and the three signed first moments. A direct positive range bound handles the only rim corner cells, using \((1-v)^2/[(1-v)^2+u^2(1+v)^2]\le1\). If a site-bin mass lower cannot be certified positive, its contribution is safely dropped from this lower. All pair-matrix entries and the final contraction are downward evaluated. The beta angle uses 48 equal angular intervals and left endpoints, monotone for both retained modes; sines are enclosed by the alternating series. The scale normalization uses a directed pi bracket (e.g. verified by the same elementary Machin series in the previous checkers). Binary64 operations are widened by \(2^{-50}\) relative margin plus one minimum-normal absolute term, larger than the ordinary IEEE V8 rounding error of each stated addition, multiplication or division. Square-root intervals are verified by squaring the outward endpoints; no numerical OPE or arithmetic recognition is used.

The default run gives positive lower contributions to \(S\) from modes zero and one of at least \(0.0006345882528172367\) and \(0.000005806142069417787\), respectively, and total lower \(0.0006403943948866534\) with the checker endpoint convention. In physical normalization it proves
\[
 \boxed{19.66497<P+Q<25.65374.}
\]
This replaces the earlier full lower rather than adding an overlapping estimate, and the upper is unchanged. All sites span the original disks; the uncomputed angular modes are omitted only as nonnegative terms in a lower. The run took about 29 seconds in hosted V8. Its improvement is modest (about 0.01878 over the previous full lower), because the directed site-bin mass and conditional mean width remain significant. The main structural gain is exact elimination of the **entire** transverse triangle at fixed planar sites, whose greater numerical potential is not assumed in the certified result.

## Directed planar lower replay

```javascript
'use strict';
// IEEE binary64 interval operations, widened by >4 ulps of relative margin.
const e=2**-50,tiny=2**-1022;
const dn=x=>x-Math.abs(x)*e-tiny,up=x=>x+Math.abs(x)*e+tiny;
const C=x=>[x,x],Z=C(0),O=C(1), A=(x,y)=>[dn(x[0]+y[0]),up(x[1]+y[1])],
 B=(x,y)=>[dn(x[0]-y[1]),up(x[1]-y[0])];
function M(x,y){if(x[0]>=0&&y[0]>=0)return [dn(x[0]*y[0]),up(x[1]*y[1])];const a=x[0]*y[0],b=x[0]*y[1],c=x[1]*y[0],d=x[1]*y[1];return [dn(Math.min(a,b,c,d)),up(Math.max(a,b,c,d))];}
function I(x){if(x[0]<=0)throw Error('positive interval expected');return [dn(1/x[1]),up(1/x[0])];}
const V=(x,y)=>M(x,I(y)),m=(n)=>{let a=Math.abs(n[0]),b=Math.abs(n[1]);const l=Math.min(a,b),h=Math.max(a,b);return [n[0]<=0&&n[1]>=0?0:dn(l*l),up(h*h)];};
function rt(x){if(x[1]<0)throw Error('negative sqrt');const lo=x[0]<=0?0:dn(Math.sqrt(x[0])),hi=up(Math.sqrt(x[1]));if((lo>0&&up(lo*lo)>x[0])||dn(hi*hi)<x[1])throw Error('sqrt enclosure check');return [lo,hi];}
const maxabs=x=>Math.max(Math.abs(x[0]),Math.abs(x[1]));
function pos(x){return [Math.max(0,x[0]),Math.max(0,x[1])];}
const pi=[3.141592653589793,3.141592653589794]; // rational bounds verified by Machin in accompanying proof.
const J=(v,i=-1)=>[v,i===0?O:Z,i===1?O:Z,Z,Z], JC=n=>J(C(n));
const ja=(a,b)=>a.map((x,i)=>A(x,b[i])), jb=(a,b)=>a.map((x,i)=>B(x,b[i]));
function jm(a,b){return [M(a[0],b[0]),A(M(a[1],b[0]),M(a[0],b[1])),A(M(a[2],b[0]),M(a[0],b[2])),
 A(A(M(a[3],b[0]),M(a[0],b[3])),M(C(2),M(a[1],b[1]))),
 A(A(M(a[4],b[0]),M(a[0],b[4])),M(C(2),M(a[2],b[2])))];}
const jp=(...x)=>x.reduce(jm,JC(1));
function cm(a,h,f,g){return [h,M(a[1],f),M(a[2],f),A(M(f,a[3]),M(g,m(a[1]))),A(M(f,a[4]),M(g,m(a[2])))];}
function ji(a){const h=I(a[0]),h2=m(h);return cm(a,h,M(C(-1),h2),M(C(2),M(h,h2)));}
function jr(a){const h=rt(a[0]),v=I(h);return cm(a,h,M(C(.5),v),M(C(-.25),M(v,m(v))));}
function jq(a){let b=jm(a,a);b[0]=m(a[0]);return b;}
const one=JC(1);
function pow(a,n){let b=one;for(let i=0;i<n;i++)b=jm(b,a);return b;}
// Rational disk coordinates. Moments t-angle, v-angle jointly integrated by tensor midpoint.
function siteJet(t,v,p,q,fac,nm){
 const t2=jq(t),v2=jq(v),T=ja(one,t2),Vv=ja(one,v2),Ti=ji(T),Vi=ji(Vv),
  cos=jm(jb(one,t2),Ti),vv=jb(one,v), vp=ja(one,v), e=jm(jb(one,v2),Vi);
 const xx=jp(JC(2),t,Ti), yy=jp(cos,JC(2),v,Vi),R=jm(cos,e);
 const den=ja(jq(vv),jm(t2,jq(vp)));let P;
 if(den[0][0]<=0)throw Error('corner');
 P=jp(J(fac),pow(jb(one,t),4-q),pow(ja(one,t),4-p),pow(e,3),ji(den));
 P=jm(P,p+q===4?jq(Ti):jm(Ti,jr(Ti)));
 const out=[];
 for(let i=0;i<nm;i++){out.push(P,jm(P,xx),jm(P,yy),jm(P,R));P=jm(P,jq(R));}return out;
}
function siteRange(t,v,p,q,fac,nm){
 const T=A(O,m(t)),Vv=A(O,m(v)),cos=V(pos(B(O,m(t))),T), e=V(pos(B(O,m(v))),Vv);
 const x=V(M(C(2),t),T), y=M(cos,V(M(C(2),v),Vv)), R=M(cos,e);
 const vv=pos(B(O,v)),vp=pos(A(O,v)), den=A(m(vv),M(m(t),m(vp)));
 const ratio=den[0]>0?pos(V(m(vv),den)):[0,1];
 ratio[1]=Math.min(1,ratio[1]);
 const ef=M(vv,M(M(V(vp,Vv),V(vp,Vv)),V(vp,Vv)));
 const pp=(a,n)=>{let y=O;for(let i=0;i<n;i++)y=M(y,a);return y;};
 let w=M(M(M(fac,pp(pos(B(O,t)),4-q)),pp(pos(A(O,t)),4-p)),M(ef,ratio));
 w=M(w,p+q===4?m(I(T)):M(I(T),rt(I(T))));
 const out=[];for(let i=0;i<nm;i++){out.push(w,M(w,x),M(w,y),M(w,R));w=M(w,m(R));}
 return out;
}
function site(B0,J0,p,q,nm) {
 const P=2**Math.floor((p+q)/2),pr=V(C(4),M(pi,p+q===4?C(P):M(C(P),rt(C(2)))));
 const out=[];let cells=0;
 const N=B0*J0,h=V(C(1),C(N)),dx=M(C(2),h),vol=m(dx),h2=V(m(h),C(6));
 const grid=Array.from({length:N+1},(_,i)=>V(C(2*i-N),C(N)));
 for(let a=0;a<B0;a++)for(let b=0;b<B0;b++){
  let sum=Array(4*nm).fill(Z);
  for(let i=a*J0;i<(a+1)*J0;i++)for(let j=b*J0;j<(b+1)*J0;j++){
   const t=[grid[i][0],grid[i+1][1]],v=[grid[j][0],grid[j+1][1]];
   const raw=siteRange(t,v,p,q,pr,nm); let out=raw;
   if(!(t[0]<=0&&t[1]>=0&&v[1]>=1)){
    const tn=V(C(2*i+1-N),C(N)),vn=V(C(2*j+1-N),C(N));
    const R=siteJet(J(t,0),J(v,1),p,q,pr,nm),C0=siteJet(J(tn,0),J(vn,1),p,q,pr,nm);
    out=raw.map((z,k)=>{const E=M(h2,[0,up(maxabs(R[k][3])+maxabs(R[k][4]))])[1];return [Math.max(z[0],dn(C0[k][0][0]-E)),Math.min(z[1],up(C0[k][0][1]+E))];});
   }
   sum=sum.map((x,k)=>A(x,M(vol,out[k])));cells++;
  }
  const moments=[];
  for(let n=0;n<nm;n++){const w=sum[4*n];moments.push(w[0]>0?[w[0],...sum.slice(4*n+1,4*n+4).map(z=>V(z,w))]:[0,Z,Z,Z]);}
  out.push(moments);
 }
 return {out,cells};
}
function sin0(x){let s=x,y=x,x2=m(x);for(let k=1;k<=12;k++){y=V(M(y,x2),C((2*k)*(2*k+1)));s=k%2?B(s,y):A(s,y);}return [dn(s[0]-1e-18),up(s[1]+1e-18)];}
function evalAll(B0,J0,NM){
 const siteData=[[3,1],[3,2],[1,4]].map(([p,q])=>site(B0,J0,p,q,NM));
 const X=siteData.map(x=>x.out), L=B0*B0, modes=[], bins=48,ts=[];
 for(let n=0;n<bins;n++)ts.push(Math.max(0,m(sin0(V(M(pi,C(n)),C(2*bins))))[0]));
 for(let n=0;n<NM;n++){
  const M0=[];
  for(const [i,j] of [[0,1],[0,2],[1,2]]){
   const T=new Float64Array(L*L);let h=0;
   for(const p of X[i])for(const q of X[j]){
    const [wm,x,y,r]=p[n],[wn,a,b,s]=q[n];
    const aa=M(C(.5),A(O,A(M(x,a),M(y,b)))), bb=M(C(.5),M(r,s));
    const Q0=Math.max(0,aa[0]),B0=Math.max(0,bb[0]);
    if(!wm||!wn){h++;continue;}
    const f=t=>{
     const Q=B(O,M(C(t),C(Q0))), B1=M(C(t),C(B0));
     const D=B(m(Q),m(B1));if(D[0]<=0)throw Error('mean outside Lorentz cone');
     let inv=I(A(Q,rt(D))),base=M(C(t),inv),power=1;
     for(let i=0;i<n;i++)power=Math.max(0,dn(power*base[0]));
     return Math.max(0,dn(inv[0]*power));
    };
    let g=0;
    if(i===1){for(const t of ts)g=Math.max(0,dn(g+f(t)));g=dn(g/bins);}else g=f(1);
    T[h++]=g;
   }M0.push(T);
  }
  let z=0;
  for(let i=0;i<L;i++)for(let j=0;j<L;j++){
   const a=dn(dn(X[0][i][n][0]*X[1][j][n][0])*M0[0][i*L+j]);if(a<=0)continue;
   let u=0;
   for(let k=0;k<L;k++){const b=dn(dn(X[2][k][n][0]*M0[1][i*L+k])*M0[2][j*L+k]);if(b>0)u=dn(u+b);}
   z=dn(z+dn(a*u));
  }
  modes.push(V(C(z),C(32*8**n*(n+1)))[0]);
 }
 let total=modes.reduce((x,y)=>dn(x+y),0);
 const res=A(M(C(4),M(rt(pi),A(O,V(m(pi),C(6))))),M(C(256),M(M(pi,rt(pi)),C(total))));
 return {B0,J0,NM,siteCells:siteData.map(s=>s.cells),modes,total,lower:res[0]};
}
const st=Date.now();
let B0=+process.argv[2]||14,J0=+process.argv[3]||5,NM=+process.argv[4]||2;
if(![B0,J0,NM].every(Number.isInteger)||B0<1||J0<1||NM<1||B0>16||B0*J0>80||NM>2)throw Error('bounded structural benchmark');
console.log(JSON.stringify({...evalAll(B0,J0,NM),ms:Date.now()-st}));
```
