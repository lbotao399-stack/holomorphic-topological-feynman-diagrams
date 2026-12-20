# Non-ear orbit 1885/25: a positive integrated root-source quartic

The canonical graph mask is 1885, edges \(01,03,04,05,13,15,23,24\), unordered fixed terminals \(25\). Rename the low diamond terminal \(x=5\), high vertices \(A=0,B=1\), low attachment \(y=3\), new path vertex \(w=4\), and fixed pendant root \(r=2\). Orient edges as the base \((x,A),(A,y),(x,B),(B,y),(A,B),(y,r)\), then \((A,w),(w,r)\); use grouped complex-coordinate fibre order \(A,B,y,w\). In this graph the new two-edge path joins a high vertex to the fixed pendant root, so after collapse its width is a **new** adjacency and cannot simply be combined with an old like-oriented width. The original graph remains connected after deleting the terminals, and is non-ear because removing \(w\) leaves the low/low diamond with pendant.

In bare pure \((2,0)\) at fixed terminal separation \(z\), let \(X=\bar z,\ R^2=z\cdot\bar z>0,\ D_0=[X,\nu]\ne0,\ z\cdot\nu=0\). Use **only** \(\lambda_y=\alpha\nu,\lambda_w=\varepsilon\nu\), with no sources on \(A,B\). Let direct inverse widths be \(a_1,b_1,a_2,b_2,c,b_6\) and the effective collapsed width on \(A-r\) be \(g\). Let \(L_D\) be the two-by-two Gaussian block on \(A,B\) including this extra root conductance \(g\), \(D_D=\det L_D\), and let \(T\) be the Schur complement conductance on \(y\) after eliminating \(A,B\) with both terminals grounded. Let \(F\) be the spanning-tree polynomial of the **reduced** seven-edge graph, so \(S_\mathrm{eff}=F/(D_D T)\), and let \(p_A\) be its harmonic voltage at \(A\) with \(x=1,r=0\). Then the exact quartic is
\[
[\alpha^3\varepsilon]\mathcal A=
+\frac{6D_0^4}{R^8}\int_{(0,1)^6_{\mathrm{sec}}}
  \frac{a_1b_1a_2^2b_2^2 c b_6 g^2\,p_A}{T F^4}.
\]
The sector integral sums the seven maximum-coordinate charts, fixing its maximal conductance to 1 and integrating the other six from 0 to 1. Every factor is strictly positive in the interior; in particular \(p_A>0\) by strict network maximum principle. It is therefore a nonzero **integrated** amplitude, not just an angular rank test. Finiteness follows from the universal bare pure theorem, and the positive explicit reduction gives a more direct evaluation target. The proof does not evaluate the six-cube to special constants.

## Angular conditional-control identity

After collapsing \(A\to w\to r\), the added angular factor is \(-\varepsilon\) times the original six-edge angular times \([\bar A,\nu]\), up to the already-stated fibre sign, and the new conductance has Gamma shape 1. At the chosen lowest degree \([\bar A,\nu]=D_0 p_A\) because Gaussian source shifts are all collinear with \(\nu\). The phase is 1 for these transverse sources. Put \(B_D=L_D^{-1}\), two-vectors \(f=B_D(a_1,a_2)^t\), \(\eta=B_D(b_1,b_2)^t\), \(m=B_De_A\). The root extra width gives \(f+\eta+g m=(1,1)^t\). Given \(y\), define \(Z=X-\bar y,\ C=-g\bar y\); then the \(y\)-relative means at the high vertices are
\[
a=f_A Z+m_A C,\qquad b=f_B Z+m_B C .
\]
The low/low diamond's two angular factors reduce to
\[
K_*=-[a,b]=\frac{a_2}{D_D}[Z,C],\qquad
L_*=[Z,b-a]-[a,b]=-\frac{b_2}{D_D}[Z,C].
\]
To verify, \(f_A m_B-f_Bm_A=-a_2/D_D\), and \(m_B-m_A=-(a_2+b_2)/D_D\). The outer pendant factor is \([X,\bar y]=D_0\alpha/T\) and \([Z,C]=-gD_0\alpha/T\), since only \(y\) has a source in the reduced graph. The six-edge angle is thus exactly \(-D_0^3(\alpha/T)^3 a_2 b_2 g^2/D_D^2\). The appended path regrouping sign is independently minus, making the desired quartic positive. This demonstrates why an old core that could not supply a \(y\)-only source cubed with the extra edge omitted becomes nonzero: the extra root conductance is retained in the high-vertex conditional means.

The complex Gaussian gives \(D_D^{-2}T^{-2}\). Multiply by the six direct bare conductance factors and the shape-1 (Lebesgue) \(dg\) measure. Under a common radial scale \(\rho\) the numerator has width degree 10 and denominator degree 13, before the seven-width Jacobian \(\rho^6\). Thus the radial moment is \(\Gamma(4)D_D^4T^4/(R^8F^4)\), canceling the determinant factors and leaving the displayed \(T^{-1}\) compact integral. The path ratio gives 1 at first order in its source.

## Independent full-angle checks

The standalone Node replay constructs the entire uncollapsed grounded Laplacian at each width fixture, recovers harmonic and source-dependent means by exact Cramer weights in a fixed ordinary prime field, and evaluates the original angular coefficient as a sum of products of the two incidence minors, rather than using the factorized conditional proof. It matches the positive \(\kappa_w a_2b_2g^2 p_A/(D_D^2T^3)\) at 100 nonzero fixtures. This is independent exact falsification and sign evidence, not a modular proof of the positive integral.

```javascript

const prime=65521;
const mod=x=>((x%prime)+prime)%prime;
const inv=[0,1];
for(let i=2;i<prime;i++)inv[i]=mod(-Math.floor(prime/i)*inv[prime%i]);
function dt(M){
 let A=M.map(r=>r.map(mod)),d=1;
 for(let j=0;j<A.length;j++){
  let k=j;while(k<A.length&&A[k][j]===0)k++;if(k===A.length)return 0;
  if(k!==j){[A[k],A[j]]=[A[j],A[k]];d=mod(-d);}
  d=mod(d*A[j][j]);const z=inv[A[j][j]];
  for(let i=j+1;i<A.length;i++){let r=mod(A[i][j]*z); for(let k=j+1;k<A.length;k++)A[i][k]=mod(A[i][k]-r*A[j][k]);}
 }
 return d;
}

const E=[[0,1],[1,3],[0,2],[2,3],[1,2],[3,5],[1,4],[4,5]],I=[1,2,3,4];
const inc=E.map(([a,b])=>I.map(j=>+(j===a)- +(j===b)));
const mul=(a,b)=>mod(a*b), dot=(a,b)=>mod(a.reduce((p,w,i)=>p+w*b[i],0));
let partitions=[];
for(let mask=1;mask<256;mask++){
 const A=E.map((_,j)=>j).filter(j=>mask>>j&1),B=E.map((_,j)=>j).filter(j=>!(mask>>j&1));
 if(A.length!==4)continue;
 let s=mul(mod((-1)**A.reduce((x,y)=>x+y,0)),mul(dt(A.map(j=>inc[j])),dt(B.map(j=>inc[j]))));
 if(s)partitions.push([A,B,s]);
}
let count=0;
for(let k=1;k<=100;k++){
 let C=Array.from({length:8},(_,i)=>1+(k*(i+3)**3+19*i)%43),L=I.map(()=>I.map(()=>0)),S=I.map(()=>0);
 for(let [e,[a,b]] of E.entries()){
  let i=I.indexOf(a),j=I.indexOf(b),c=C[e];
  if(i>=0){L[i][i]+=c;if(b===0)S[i]+=c;}
  if(j>=0){L[j][j]+=c;if(a===0)S[j]+=c;}
  if(i>=0&&j>=0){L[i][j]-=c;L[j][i]-=c;}
 }
 let D=dt(L);if(!D)throw Error("bad width denominator");
 let Z=I.map((_,i)=>I.map((_,j)=>mul(mod((-1)**(i+j)*dt(L.filter((_,k)=>k!==j).map(row=>row.filter((_,k)=>k!==i)))),inv[D])));
 const p=Z.map(q=>dot(q,S)), PE=inc.map((v,j)=>mod(dot(v,p)+ +(E[j][0]===0)- +(E[j][1]===0)));
 const qcols=[2,2,3].map(j=>inc.map(v=>dot(v,Z.map(row=>row[j]))));
 let full=0;
 for(let [A,B,s]of partitions){
  let t=0;
  for(let j=0;j<4;j++){
   let z=qcols[2][A[j]];
   for(let r=0;r<4;r++)if(r!==j)z=mul(z,qcols[0][A[r]]);
   t=mod(t+z);
  }
  full=mod(full+mul(mul(s,t),B.reduce((u,i)=>mul(u,PE[i]),1)));
 }

 const [a,b,c,d,e,f,g0,h0]=C,kw=inv[g0+h0],g=mul(g0,mul(h0,kw));
 const A=mod(a+b+e+g),B=mod(c+d+e),DD=mod(mul(A,B)-e*e);
 const kxy=mul(mod(mul(B,b)+mul(e,d)),inv[DD]),kyy=mul(mod(mul(e,b)+mul(A,d)),inv[DD]);
 const T=mod(b+d+f-mul(b,kxy)-mul(d,kyy));
 const red=[kw,c,d,g,g,inv[DD],inv[DD],inv[T],inv[T],inv[T],p[0]].reduce(mul,1);
 if(full!==red)throw Error("parallel grounded root-source witness mismatch "+k);
 if(full)count++;

}
console.log(JSON.stringify({cases:100,nonzero:count}));

```
