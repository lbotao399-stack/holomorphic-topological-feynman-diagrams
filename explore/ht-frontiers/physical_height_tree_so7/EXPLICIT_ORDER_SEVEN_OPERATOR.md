# Explicit scalar order-seven operator for the scalene zero-cycle tree

The graph is the actual connected zero-cycle height tree. Let \(Q=(16/5)XY+(36/13)XR+(196/65)YR\), \(\Sigma=X+Y+R\), \(D=\Sigma^2+hQ\), and \(E=\Omega/Y_{\mathrm{cov}}\). The tree cut section is \(P_0E/D^3\), with
\[
P_0=XY\left[(1-3h)\Sigma^4+(8h+9h^2/2)Q\Sigma^2-(h^2/2)Q^2\right].
\]
For \(j=0,\ldots,7\), compute the derivative as a sum of forms by the exact rule
\[
\partial_h(P E/D^n)=P_h E/D^n-(n+1/2)P Q E/D^{n+1}.
\]

## Fixed exact normal-form matrices

Order degree-\(d\) monomials by increasing \(X\)-exponent, then increasing \(Y\)-exponent. Set \(V_{ij}=X_iX_j(\partial_i-\partial_j)\), in order \(XY,XR,YR\). All columns are ordinary coefficient vectors over \(\mathbb Q(h)\).

- Degree 2: \(D\), then the five degree-two monomials other than \(R^2\).
- Degree 4: \(D\) times all degree-two monomials, then each \(V(D)\) times all degree-one monomials, then \(R^4\). Keep zero-based columns [0,1,2,3,4,5,6,7,8,9,10,11,12,13,15].
- Degree 6: \(D\) times all degree-four monomials, then each \(V(D)\) times the degree-three monomials. Keep zero-based columns [0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,25,26,27,29,35,36].

Reduce a constituent to the seven compact basis classes \(E\), the five chosen monomials times \(E/D\), and \(R^4E/D^2\). For pole order 1 or 2, solve in the matching degree matrix. A \(DB\) contribution lowers directly to \(BE/D^{n-1}\); a \(BV(D)\) contribution lowers by
\[
\frac{B V(D)E}{D^n}
\equiv
\frac{\left[V(B)+(X_j-X_i)B/2\right]E}{(n-1/2)D^{n-1}}
\]
modulo exact forms, by differentiating the contraction primitive. The \(R^4\) column is retained at pole order 2. For \(n\ge3\), split each degree-\(2n\) monomial into a degree-six factor (greedily take \(X\), then \(Y\), then \(R\)) and its residual. Solve for the degree-six factor, multiply all terms by the residual, then apply the lowering identity at the actual pole order using the full multiplied \(B\). Repeat until reduced. Invertibility of the matrices follows from their good-prime exact checks; compact basis completeness is the affine-cover and de Rham argument in the main proof.

Let \(R_j\) be the resulting seven-entry row for the \(j\)th derivative. Let \(U\) have rows \(R_0,\ldots,R_6\), and let \(U_i\) replace row \(i\) with \(R_7\), indexed from zero. The exact monic operator is
\[
\boxed{\partial_h^7-\sum_{i=0}^{6}\frac{\det U_i(h)}{\det U(h)}\,\partial_h^i}.
\]
These finite rational operations specify all coefficients without expanding them. The check at \(h=1\) modulo 1,000,003 gives \(\det U=951227\) and the vector of \(\det U_i/\det U\) is [241951,357756,986652,813185,612602,220462,184546]. The rational formula is exact, not a modular fit. The modular check also gives zero cyclic determinant for the lower-rank equilateral and right controls. The cut, not the full definite amplitude, is the homogeneous order-seven quantity.

An independent good-prime replay at p=1,000,033 gives cyclic determinant 826505 and coefficient residues [866233,391498,363166,628155,927160,843571,687026], with the same pivots. Both lower-rank controls have determinant zero in both primes.

Standalone exact JavaScript (prepend a definition of text as JSON logging in Node.js).

```javascript
const P=1000003, md=x=>((x%P)+P)%P;
const pow=(x,n)=>{let r=1;x=md(x);while(n){if(n&1)r=md(r*x);x=md(x*x);n>>=1}return r};
const inv=x=>pow(x,P-2), f=(x,y)=>md(md(x)*inv(y));
const key=(i,j,k)=>i+64*j+4096*k, unm=m=>[m%64,Math.floor(m/64)%64,Math.floor(m/4096)];
const mon=(i,j,k,a=1)=>new Map([[key(i,j,k),md(a)]]);
const add=(a,b,c=1)=>{const v=new Map(a);for(const [m,z] of b){const w=md((v.get(m)||0)+c*z);if(w)v.set(m,w);else v.delete(m)}return v};
const scale=(a,c)=>add(new Map(),a,c);
const mult=(a,b)=>{let v=new Map();for(const [i,x]of a)for(const [j,y]of b){const w=md((v.get(i+j)||0)+x*y);if(w)v.set(i+j,w);else v.delete(i+j)}return v};
const deriv=(a,i)=>{const e=64**i,v=new Map();for(const [m,x]of a){const n=unm(m)[i];if(n)v.set(m-e,md(n*x))}return v};
const xp=(a,n)=>{let v=mon(0,0,0);for(let i=0;i<n;i++)v=mult(v,a);return v};
const X=[mon(1,0,0),mon(0,1,0),mon(0,0,1)];
const sum=X.reduce((a,b)=>add(a,b),new Map());
const pairs=[[0,1],[0,2],[1,2]], V=(a,p)=>mult(mult(X[p[0]],X[p[1]]),add(deriv(a,p[0]),deriv(a,p[1]),-1));
const div=(a,p)=>add(V(a,p),mult(a,add(X[p[1]],X[p[0]],-1)),f(1,2));
const mons=n=>{const a=[];for(let i=0;i<=n;i++)for(let j=0;j<=n-i;j++)a.push(mon(i,j,n-i-j));return a};
const ids=n=>mons(n).map(x=>[...x.keys()][0]);
const mat=(columns,deg)=>{
 const keys=ids(deg),B=[],pivot=[];
 for(let c=0;c<columns.length;c++){
  const v=keys.map(k=>columns[c].get(k)||0),u=columns.map((_,j)=>+(j===c));
  for(let i=0;i<keys.length;i++)if(v[i]){
   if(B[i]){const t=v[i];for(let j=i;j<v.length;j++)v[j]=md(v[j]-t*B[i].v[j]);for(let j=0;j<u.length;j++)u[j]=md(u[j]-t*B[i].u[j]);}
   else {const t=inv(v[i]); for(let j=i;j<v.length;j++)v[j]=md(v[j]*t);for(let j=0;j<u.length;j++)u[j]=md(u[j]*t); B[i]={v,u};pivot.push(c);break;}
  }
 }
 return {pivot,rank:B.filter(Boolean).length,solve(a){
  const v=keys.map(k=>a.get(k)||0),u=columns.map(()=>0);
  for(let i=0;i<v.length;i++)if(v[i]){
   if(!B[i])throw new Error('unsolved '+deg+' '+i);
   const t=v[i];for(let j=i;j<v.length;j++)v[j]=md(v[j]-t*B[i].v[j]);for(let j=0;j<u.length;j++)u[j]=md(u[j]+t*B[i].u[j]);
  } return u;
 }};
};
function calc(a,b,c,h){
const Q=add(add(mon(1,1,0,a),mon(1,0,1,b)),mon(0,1,1,c));
const D=add(xp(sum,2),Q,h), VD=pairs.map(p=>V(D,p));
function build(n){
 const src=[...mons(n-2).map(a=>[a,-1]),...pairs.flatMap((_,j)=>mons(n-3).map(a=>[a,j]))];
 const cols=src.map(([a,j])=>mult(a,j===-1?D:VD[j]));
 const rank=mat(cols,n).rank,cx=cols.length;
 for(const a of mons(n))if(mat(cols,n).rank<ids(n).length)if(mat([...cols,a],n).rank>mat(cols,n).rank){cols.push(a);src.push([a,-2]);}
 return{src,rank,cx,mat:mat(cols,n)};
}
const d4=build(4),d6=build(6);if(d4.rank!==14||d6.rank!==28)throw new Error('bad anchor degree ranks '+d4.rank+' '+d6.rank);
const b2=mons(2).filter(a=>!a.has(key(0,0,2)));
const d2=mat([D,...b2],2);
const split6=new Map();for(const a of mons(6))split6.set([...a.keys()][0],d6.mat.solve(a));
function low(n,a){
 if(n===0)return [a.get(0)||0,0,0,0,0,0,0];
 if(n===1){const z=d2.solve(a);return [...z,0];}
 let w=new Map(), out=Array(7).fill(0);
 function accum(ext,src,u){
  for(let i=0;i<src.length;i++)if(u[i]){
   let [a,j]=src[i];a=mult(a,ext);
   if(j===-1)w=add(w,a,u[i]);
   else if(j===-2)out[6]=md(out[6]+u[i]);
   else w=add(w,div(a,pairs[j]),md(u[i]*f(2,2*n-1)));
  }
 }
 if(n===2)accum(mon(0,0,0),d4.src,d4.mat.solve(a));
 else for(const [m,v] of a){
  let [i,j,k]=unm(m),I=Math.min(i,6),J=Math.min(j,6-I),K=6-I-J;if(K>k)throw new Error('not divisible');
  accum(mon(i-I,j-J,k-K,v),d6.src,split6.get(key(I,J,K)));
 }
 const z=low(n-1,w);return z.map((x,i)=>md(x+out[i]));
}
const XY=mon(1,1,0);
const cell=[[3,0,[1,-3]],[3,1,[0,8,f(9,2)]],[3,2,[0,0,f(-1,2)]]];
const choose=(n,k)=>{let a=1;for(let i=1;i<=k;i++)a=a*(n+1-i)/i;return a};
const evder=(cs,d)=>{let a=0;for(let k=d;k<cs.length;k++){let f=1;for(let l=0;l<d;l++)f*=k-l;a=md(a+md(cs[k])*md(f*pow(h,k-d)))}return a;};
let rows=[];
for(let l=0;l<=7;l++){
 let forms=new Map();
 for(const [n,k,c] of cell)for(let j=0;j<=l;j++){
  let coef=md(choose(l,j)*evder(c,l-j));for(let m=0;m<j;m++)coef=md(coef*f(-2*n-2*m-1,2));
  const t=n+j,b=mult(mult(XY,xp(Q,k+j)),xp(sum,2*(n-k-1)));
  forms.set(t,add(forms.get(t)||new Map(),b,coef));
 }
 const r=Array(7).fill(0);
 for(const [n,a]of forms){const z=low(n,a);for(let j=0;j<7;j++)r[j]=md(r[j]+z[j]);}
 rows.push(r)
}
const det=a=>{a=a.map(r=>r.slice());let d=1;for(let i=0;i<a.length;i++){let j=i;while(j<a.length&&!a[j][i])j++;if(j===a.length)return 0;if(i!==j){[a[i],a[j]]=[a[j],a[i]];d=md(-d)}let p=a[i][i];d=md(d*p);for(let k=i+1;k<a.length;k++){let w=md(a[k][i]*inv(p));for(let l=i;l<a.length;l++)a[k][l]=md(a[k][l]-w*a[i][l]);}}return d};
const RR=rows.slice(0,7).map((_,i)=>rows.slice(0,7).map(r=>r[i]).concat(rows[7][i]));
if(det(rows.slice(0,7)))for(let i=0;i<7;i++){let j=i;while(!RR[j][i])j++;[RR[j],RR[i]]=[RR[i],RR[j]];let d=inv(RR[i][i]);for(let k=i;k<8;k++)RR[i][k]=md(RR[i][k]*d);for(let j=0;j<7;j++)if(j!==i){let w=RR[j][i];for(let k=i;k<8;k++)RR[j][k]=md(RR[j][k]-w*RR[i][k]);}}
return {d4:d4.rank,d6:d6.rank,pivot4:d4.mat.pivot,pivot6:d6.mat.pivot,coeff:RR.map(a=>a[7]),det:det(rows.slice(0,7)),rows,complement:d4.src.filter(x=>x[1]===-2).map(x=>unm([...x[0].keys()][0]))};
}
for(const x of [[f(16,5),f(36,13),f(196,65),1],[4,2,2,1],[3,3,3,1]])text([x,calc(...x)]);
```
