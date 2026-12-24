# Non-ear three-loop orbit 766/45: nonzero integrated quartic with no degree-two interior

The canonical edges of mask 766 are \(02,03,04,05,12,13,14,23\); fix terminal pair \(45\). The interior degree multiset is \((4,3,3,3)\), so there is no initial degree-two collapse, unlike the earlier 763/35 example. Rename \(x=4,z=1,y=0,A=2,B=3,r=5\) and orient/order the eight edges
\[
(z,A),(A,y),(z,B),(B,y),(A,B),(x,z),(x,y),(y,r)
\]
with grouped complex-coordinate fibre order \(A,B,z,y\). The inner diamond has low distinguished vertices \(z,y\) and internal high vertices \(A,B\). The graph is in the bare pure \((2,0)\) sector; no assertion here for marked or mixed coefficients.

Let the complex separation between \(x,r\) be \(z_{\rm ext}\), write \(X=\overline{z_{\rm ext}}, R^2=z_{\rm ext}\cdot X>0\), and take \(z_{\rm ext}\cdot\nu=0\), \(D_0=[X,\nu]\ne0\). For \(\lambda_A=\beta\nu,\lambda_B=0,\lambda_z=\delta\nu,\lambda_y=\gamma\nu\),
\[
[\beta^2\delta\gamma]\mathcal A=-\frac{D_0^4}{2 R^8}\,K,
\quad
K=\int_{(0,1)^4}\frac{W^2\omega(1-\omega)^3s_2(1-s_2)h(1-h)}{Q_0^4}\,
      ds_1\,ds_2\,d\omega\,dh.
\]
Here \(W^2=s_1(1-s_1)s_2(1-s_2)\), \(p=\omega s_1+(1-\omega)s_2\), and \(Q_0=p(1-p)-(1-h)\omega(1-\omega)(s_1-s_2)^2\). The normalized coefficient is strictly negative, since the positive \(K\) integral is finite (also by prior low/low diamond bounds), so this demonstrates an actual nonzero integrated amplitude in a no-native-degree-two orbit. This same \(K\) occurs in the old two-loop low/low diamond with pendant, but the present graph and inner normal form are different. The [exact diamond current distribution](DIAMOND_CURRENT_DISTRIBUTION.md) evaluates \(K=1/24\); hence the normalized quartic is \(-D_0^4/(48R^8)\).

## Positive reduction and analytical factor \(1/2\)

Use inner conductances \(a_1,b_1,a_2,b_2,c\) in the first five listed edges, inner grounded determinant \(D_D\), and effective terminal conductance \(S\) of the diamond. At fixed positive widths and fixed \(z,y\), integrate \(A,B\) first. The minimally sourced residual diamond angular 1-form is its effective edge angular form multiplied by
\[
-a_2 b_2 D_D^{-2}\,\beta^2[\bar z-\bar y,\nu]^2
\]
up to the fixed convention permutation. This is the same residual angular identity as in the pure low/low diamond with pendant: the two conditional contractions are \(-a_2\beta D_D^{-1}\) and \(b_2\beta D_D^{-1}\) with two exterior transverse brackets. Since the residual 1-form is in the terminal displacement and annihilates its dilation, it is proportional to the usual angular edge form in that displacement. The pure Gaussian adds \(D_D^{-2}\). Writing \(S=\rho Q_0\), the inner weighted scale density is
\[
a_1a_2b_1b_2c\,a_2b_2 D_D^{-4}\,da_1\,db_1\,da_2\,db_2\,dc
 = S^3dS \,\frac{W^2\omega(1-\omega)^3s_2(1-s_2)h(1-h)}
                   {Q_0^4}\,ds_1\,ds_2\,d\omega\,dh .
\]
Thus the inner graph is a shape-4 angular edge with the displayed ratio integral \(K\) and the extra squared displacement factor. We only need this leading-source term; higher source terms cannot feed the specified lowest quartic.

The old outer width on \(x-z\) has shape 2 and the new \(z-y\) width shape 4. At retained width \(T\) on their path, use ratio \(r\) multiplying the harmonic difference \(z-y=r(x-y)\). When the \(z\) position Gaussian is done, the usual degree-two \(z\)-path source factor converts the two old times to \(T^{-4}r^{-2}dT\,dr\) times its linear \(x-y\) angular bracket. The additional squared \(z-y\) bracket in the inner factor is evaluated at the harmonic means for this lowest term and gives \(r^2\), canceling the entire endpoint weight. The remaining \((1-s)^2\) is the squared harmonic terminal drop \(x-y\) relative to \(x-r\). The resulting shape-3 width on \(x-y\) combines with the bare shape-2 width there by beta factor \(1/12\), giving shape 5. The edge to \(r\) has shape 2. Write the combined widths as \(\sigma s,\sigma(1-s)\), so the harmonic \(y\) voltage is \(s\). The radial density \(\sigma^6s^4(1-s)\), Gaussian \(\sigma^{-2}\), final source factor \(\sigma^{-1}\), and the three harmonic \(1-s\) factors leave
\[
\sigma^3s^4(1-s)^4e^{-R^2 \sigma s(1-s)}d\sigma\,ds.
\]
Its integral is \(6/R^8\) and the remaining \(r\) integral is one. Together with \(1/12\) this proves the exact prefactor \(1/2\). All integrations here are of positive position-Gaussian-reduced coefficients modulo the global angular sign. Thus retaining just this source order introduces no unproved cancellations or limit interchanges.

## Sign and independent exact replay

At fixed widths label inner diamond as above, let \(g,h,j\) be the three outer conductances \(x-z,x-y,y-r\), and put \(T=g+S,\ J=h+j+gS/T\). Then \(p_z-p_y=(g/T)(j/J)\). The positive magnitude of the original full angular quartic with \(D_0=1\) is
\[
a_2 b_2 D_D^{-2}(p_z-p_y)^2\,j/(J^2 T).
\]
The only orientation ambiguity of the two angular contractions is a universal sign. The replay computes the full original eight-edge incidence determinant's \(\beta^2\delta\gamma\) coefficient via Cramer means without using the collapse, and compares with the **negative** of the displayed magnitude. A single nonzero exact fixture fixes the universal sign, and 100/100 independent nonzero width fixtures agree modulo 65521. The primitive \((2,0)\) Gaussian fact and positive Schwinger proof are characteristic-zero; the finite field is just an exact corroborating test and sign calibration.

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

const E=[[3,1],[1,4],[3,2],[2,4],[1,2],[0,3],[0,4],[4,5]],I=[1,2,3,4];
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
 const qcols=[3,0,2].map(j=>inc.map(v=>dot(v,Z.map(row=>row[j]))));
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

 let [a,b,c,d,e,g,h,j]=C;
 const A=mod(a+b+e),B=mod(c+d+e), DD=mod(mul(A,B)-e*e);
 const f1=mul(mod(mul(B,a)+e*c),inv[DD]),f2=mul(mod(mul(A,c)+e*a),inv[DD]);
 const SD=mod(a+c-mul(a,f1)-mul(c,f2)),T=mod(SD+g),J=mod(h+j+mul(mul(SD,g),inv[T]));
 const drop=mul(mul(g,inv[T]),mul(j,inv[J]));
 const phi=mul(drop,mul(drop,mul(c,mul(d,mul(inv[DD],inv[DD])))));
 const outer=mul(j,mul(inv[J],mul(inv[J],inv[T])));
 const red=mul(phi,outer);
 if(full!==mod(-red))throw Error("new angle magnitude mismatch "+k);
 
 if(full)count++;

}
console.log(JSON.stringify({cases:100,nonzero:count}));

```
