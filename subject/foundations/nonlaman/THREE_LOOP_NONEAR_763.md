# Non-ear three-loop orbit 763/35: explicit positive integrated quartic

The canonical graph mask is 763, with edges \(01,02,04,05,12,13,14,23\) and unordered fixed terminals \(3,5\). This is the first row of the fifteen non-ear pinned-Laman cases. For the following orientation, rename \(x=3,A=1,B=2,y=0,w=4,r=5\) and use ordered edges
\[
(x,A),(A,y),(x,B),(B,y),(A,B),(y,r),(A,w),(w,y)
\]
and complex-component grouped fibre order \(A,B,y,w\). The graph fails terminal-compatible ear elimination: after removing \(w\), the interior vertices \(A,B,y\) all have degree three in the remaining graph, so no further internal degree-two ear can be removed. The graph does have the first degree-two vertex \(w\), and its collapsed width may be combined with the bare \(A-y\) width. This is not a K2,4 example nor the previously solved ear cross-path graph.

In bare pure \((2,0)\), let \(X=\bar z\), \(R^2=z\cdot\bar z>0\), and \(\nu\) satisfy \(z\cdot\nu=0\) with \(D_0=[X,\nu]\ne0\). Set \(\lambda_y=\alpha\nu,\lambda_A=\beta\nu,\lambda_B=0,\lambda_w=\varepsilon\nu\). Then
\[
[\alpha\beta^2\varepsilon]\mathcal A =
\frac{3D_0^4}{R^8}
 \int_{(0,1)^4}
 \frac{W^2\,\omega^2(1-\omega)^3\,s_2(1-s_2)(1-s_1)
       hL f_1}{Q_0^5}\,ds_1\,ds_2\,d\omega\,dh,
\]
where \(W^2=s_1(1-s_1)s_2(1-s_2)\), \(L=1-h\), \(p=\omega s_1+(1-\omega)s_2\), \(f_1=L s_1+h p\), and \(Q_0=p(1-p)-L\omega(1-\omega)(s_1-s_2)^2\). The normalized coefficient is strictly positive, so this is an actual nonzero **integrated** amplitude, not merely angular survival. Degree four is first possible by the pure source threshold. A crude explicit lower bound on the normalized coefficient is \(1/294912\), obtained by keeping only \(s_1\in[1/2,3/4],s_2\in[1/4,1/2],\omega\in[1/3,2/3],h\in[1/4,1/2]\) and using \(Q_0\le1/4\), \(f_1\ge1/4\). Finite convergence follows from the general bare pure theorem or from direct positive Schwinger reduction below. The [exact current distribution](DIAMOND_CURRENT_DISTRIBUTION.md) evaluates the residual four-cube to \(1/72\): the coefficient is \(+D_0^4/(24R^8)\). With the squared source moved to \(B\), it is \(+D_0^4/(12R^8)\).

## Derivation

The first six edges form the previously solved low/low diamond with its pendant. At fixed positions the time-first eight-edge angular polynomial is the negative of the six-edge angular polynomial times \([A-y,w-y]\). The sign is from moving the new first-coordinate fibre differential past the three old second-coordinate differentials. At fixed path times for \(A\to w\to y\), its pure Gaussian brackets \([A-y,w-y]\) into \(\kappa_w[A-y,\lambda_w]\), with \(\kappa_w=t_{w,1}t_{w,2}/(t_{w,1}+t_{w,2})\). The scale-retained collapsed width has inverse Gamma shape 1; combining it with the original edge \(A-y\) of shape 2 changes the original inverse measure by multiplication by \(b_1/2\), where \(b_1\) is the combined conductance. The ratio on the collapsed side path integrates to one at the coefficient under consideration.

At this leading degree, \([A-y,\lambda_w]=\varepsilon D_0(p_A-p_y)\): corrections to the position shift would increase the total degree above four because the old three-vertex angular part already starts at degree three. In the old low/low diamond let \(a_1,b_1\) be the conductances \(x-A,A-y\), \(a_2,b_2\) similarly for \(B\), \(c\) for \(A-B\), and \(b_6\) for the pendant. Let \(L_D\) be the two-internal-vertex grounded diamond matrix and \(D_D=\det L_D\), \(S_D\) the diamond conductance, \(T=S_D+b_6\), \(s=b_6/T\). Then \(p_A-p_y=s f_1\) with \(f_1\) the diamond harmonic voltage at \(A\) from \(x=1,y=0\). The minimally sourced old six-edge angular factor equals \(-D_0^3 a_2 b_2 D_D^{-2}s^2/T\), before its Gaussian determinant factor; this follows either from the exact low/low angular factorization or directly by the determinant replay. The extra path orientation minus and the old angular minus give the asserted positive sign.

Under the standard diamond scale change \(\rho=a_1+b_1+a_2+b_2\), \(S_D=\rho Q_0\) and \(b_1=\rho\omega(1-s_1)\). Relative to the old leading six-edge projective amplitude, the new factor from combining widths and from harmonic displacement is \(\rho \omega(1-s_1)s f_1/2\), with the sign just computed. This increases the old \(\Gamma(3)/(R^2 Q_0 s)^3\) radial moment to \(\Gamma(4)/(R^2 Q_0 s)^4\), so the factor \(s\) cancels and the numeric prefactor becomes \(3\). The old remaining numerator is \(W^2\omega(1-\omega)^3s_2(1-s_2)hL\); these replacements recover the displayed formula. Every operation is at fixed positive times until the positive radial Gamma integral, so no conditional position/scale interchange is needed.

## Independent direct checks

First script: 100 nonzero exact integer orientation controls against the eight-edge determinant. It yields `{"checks":100,"nonzero":100}`. The second is a separate standalone script: exact finite-field controls of the full four-internal-variable grounded Gaussian at 100 width choices. It assembles the original angular \(8\times8\) determinant's \(\alpha\beta^2\varepsilon\) coefficient directly via the two incidence minors and Cramer values, and compares to the reduced \(+\kappa_w a_2 b_2 D_D^{-2}s^3f_1/T\). All 100 are nonzero and agree. The field prime is merely a machine-integer falsification test; the analytic derivation and the strict lower bound are characteristic-zero.

```javascript

function determinant(A){
 let sign=1n, previous=1n; A=A.map(row=>row.slice());
 for(let j=0;j<A.length-1;j++){
  let p=j;while(p<A.length&&A[p][j]===0n)p++;
  if(p===A.length)return 0n;
  if(p!==j){[A[p],A[j]]=[A[j],A[p]];sign=-sign;}
  for(let k=j+1;k<A.length;k++)for(let l=j+1;l<A.length;l++){
   let b=A[j][j]*A[k][l]-A[k][j]*A[j][l];
   if(b%previous!==0n)throw Error("nonexact Bareiss division");
   A[k][l]=b/previous;
  }
  previous=A[j][j];
 }
 return sign*A[A.length-1][A.length-1];
}
const sub=(a,b)=>a.map((v,i)=>v-b[i]);
const det2=(a,b)=>a[0]*b[1]-a[1]*b[0];

function arank(X,E,inner,D){
 let t=0n, om=Array(E.length).fill(0),coord=Array(D).fill(0);
 function rec(i,q){
  if(i===E.length){
   if(coord.some(n=>n!==E.length-inner.length))return;
   const pairs=E.flatMap((_,i)=>Array.from({length:D},(_,j)=>j).filter(j=>j!==om[i]));
   let s=0;for(let i=0;i<pairs.length;i++)for(let j=i+1;j<pairs.length;j++)if(pairs[i]>pairs[j])s++;
   let a=((-1n)**BigInt(s+(D-1)*E.length*(E.length-1)/2))*q;
   for(let j=0;j<D;j++){
    const I=E.filter((_,k)=>om[k]!==j).map(([a,b])=>inner.map(k=>BigInt(+(a===k)- +(b===k))));
    a*=determinant(I);
   }
   t+=a;return;
  }
  const [a,b]=E[i],w=sub(X[a],X[b]);
  for(let j=0;j<D;j++)if(coord[j]<E.length-inner.length){
   coord[j]++;om[i]=j;rec(i+1,((-1n)**BigInt(j+1))*q*w[j]);coord[j]--;
  }
 } rec(0,1n);return t;
}

const E=[[0,1],[1,3],[0,2],[2,3],[1,2],[3,5]],edge=[[1,4],[4,3]];
let count=0;
for(let k=1;k<=100;k++){
 const X=Array.from({length:6},(_,i)=>[BigInt(((i+2)**3+k*(i+5)**2)%157),BigInt(((i+2)**4+k*(i+2)**4)%199)]);
 const d=arank(X,E,[1,2,3],2),w=determinant([sub(X[1],X[3]),sub(X[4],X[3])]);
 const A=arank(X,[...E,...edge],[1,2,3,4],2);
 if(A!==-d*w)throw Error("double path orientation");
 if(A!==0n)count++;
}
console.log(JSON.stringify({checks:100,nonzero:count}));

```

Second standalone replay:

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

const E=[[0,1],[1,3],[0,2],[2,3],[1,2],[3,5],[1,4],[4,3]],I=[1,2,3,4];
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
 const qcols=[2,0,3].map(j=>inc.map(v=>dot(v,Z.map(row=>row[j]))));
 let full=0;
 for(let [A,B,s]of partitions){
  let t=0;
  for(let i=0;i<4;i++)for(let j=0;j<4;j++)if(i!==j){
   let z=mul(qcols[0][A[i]],qcols[2][A[j]]);
   for(let r=0;r<4;r++)if(r!==i&&r!==j)z=mul(z,qcols[1][A[r]]);
   t=mod(t+z);
  }
  full=mod(full+mul(mul(s,t),B.reduce((u,i)=>mul(u,PE[i]),1)));
 }
 let [a,b,c,d,e,f,g,h]=C,kappa=inv[g+h],width=mul(g,mul(h,kappa));b=mod(b+width);
 const A=mod(a+b+e),B=mod(c+d+e), DD=mod(mul(A,B)-e*e);
 const f1=mul(mod(mul(B,a)+e*c),inv[DD]),f2=mul(mod(mul(A,c)+e*a),inv[DD]);
 const SD=mod(a+c-mul(a,f1)-mul(c,f2)),T=mod(SD+f),s=mul(f,inv[T]);
 const red=mul(kappa,mul(c,mul(d,mul(inv[DD],mul(inv[DD],mul(s,mul(s,mul(s,mul(f1,inv[T])))))))));
 if(full!==red)throw Error("angular leading witness mismatch "+k);
 if(full)count++;
}
console.log(JSON.stringify({cases:100,nonzero:count}));

```
