# Exact nonfactorizing one-loop scalar examples in form dimension three

This is a genuinely coupled six-vertex six-edge, one-loop scalar graph at \((H,T)=(3,0)\). The graph has two length-two paths \(U\to A\to V\) and \(U\to B\to V\) between its internal high vertices, with two pendant terminal edges \(x\to U\) and \(V\to0\). The internal graph remains connected when the two fixed terminals are removed. The oriented time order is \((x,U),(U,A),(A,V),(U,B),(B,V),(V,0)\); fibre order is grouped by coordinate with internal vertex order \(U,V,A,B\). Use the pure closed heat convention and the normalized position Gaussian of [the general scalar theorem](SCALAR_ALL_DIMENSIONS.md). Let \(X=\bar z\), \(R^2=z\cdot\bar z>0\), and \([P,Q,R]\) denote the determinant with those three vectors as rows.

Let \(r_A,r_B\) be the two eliminated path ratios weighting endpoint \(U\) in the harmonic path means, and set
\[
C_U=\lambda_U+r_A\lambda_A+r_B\lambda_B,\qquad
C_V=\lambda_V+(1-r_A)\lambda_A+(1-r_B)\lambda_B.
\]
For outer consecutive path ratios \(s_1,s_2,s_3>0,\ s_1+s_2+s_3=1\), the all-source scalar is
\[
-\frac16 \int_0^1dr_A\,dr_B \int_{s_1,s_3>0,\ s_1+s_3<1} ds_1\,ds_3\,
e^{z\cdot[(s_2+s_3)C_U+s_3 C_V]}
[X,C_U,C_V]\left\{
\frac{[X,\lambda_A,\lambda_B]}{R^4}+
\frac{[s_1 C_U-s_3 C_V,\lambda_A,\lambda_B]}{R^2}
\right\}.
\]
This is a bounded elementary cube/simplex representation. In particular for \(\lambda_A=\alpha\nu,\lambda_B=\beta\mu,\lambda_U=\gamma\nu,\lambda_V=\vartheta\mu\) and \(z\cdot\nu=z\cdot\mu=0\),
\[
[\alpha\beta\gamma\vartheta]\,\mathcal A =
-\frac{[\bar z,\nu,\mu]^2}{12R^4}.
\]
It is generically nonzero, and the chosen sources are for this coefficient only; the preceding formula allows arbitrary independent sources.

## Derivation and sign

Before the Gaussian the time-first angular coefficient on the indicated graph factors as
\[
-[x-U,U-V,V]\ [U-V,A-V,B-V].
\]
To see the algebra, let \(W=U-V,a=A-V,b=B-V\) and contract the two angular 2-forms along each short path into its internal 3-form. The resulting 1-forms on \(W\) are, with the same universal sign for each short path, the contractions of the coordinate volume by \((W,a)\) and \((W,b)\). Their wedge is \([W,a,b]\) times the angular 2-form \(\iota_W\mathrm{vol}\), up to the fixed wedge permutation sign, by the three-dimensional double-cross-product identity. The remaining three-edge path angular determinant is the path determinant in \(D=3\). To fix the overall sign exactly without sign conventions for the intermediate contractions, set \(X=(1,1,1),U=(0,1,1),V=(0,0,1),A=(1,0,1),B=(0,0,2)\) and root \(0\). The only nonzero incidence expansion uses omitted coordinate indices \(0,1,0,1,2,2\) (zero-indexed directions) on the six ordered edges; it gives \(+1\) after the time and fibre reordering. The two determinants on the right without the sign give \(1\) and \(-1\), so the universal sign is negative. The separate replay checks generic fixtures as well.

At fixed endpoints the conditional mean of a short path interior relative to \(V\) is \(r_j W+[t_{j,1}t_{j,2}/T_j]\lambda_j\) where \(T_j=t_{j,1}+t_{j,2}\). Thus the second determinant yields the product of these two scalar source shifts times \([W,\lambda_A,\lambda_B]\). Each short path's raw times, Gaussian and scalar source shift combine to \(T_j^{-4}dt_{j,1}\,dt_{j,2}=T_j^{-3}dT_j\,dr_j\); in its inverse time this is shape 2. Combining the two inverse widths to one on \(U-V\) gives shape 4 and beta normalization \(1/6\).

After this elimination the graph for the outer Gaussian is a three-edge path with effective heat times \(t_1,t_2,t_3\), \(\sigma=t_1+t_2+t_3\), \(s_i=t_i/\sigma\). The outer pure angular path identity gives
\[
[x-U,U-V,V]=(t_1t_2t_3/\sigma)[X,C_U,C_V],\qquad
W=s_2[X+\sigma(s_1C_U-s_3C_V)].
\]
The first relation is the three-edge current identity. For the second, the middle current is the first current plus \(C_U\), and the first current is \(X/\sigma-(s_2+s_3)C_U-s_3 C_V\). The raw effective times have powers \(t_1^{-4}t_2^{-5}t_3^{-4}\). With the grounded determinant factor \((t_1t_2t_3/\sigma)^3\) and the two angular factors, the \(t_2^{-1}\) is canceled by \(s_2=t_2/\sigma\), leaving powers \(\sigma^{-5}\) and \(\sigma^{-4}\) for the harmonic and source pieces. The measure has Jacobian \(\sigma^2\), giving \(\Gamma(2)/R^4\) and \(\Gamma(1)/R^2\). The final simplex has area \(1/2\). No unregulated distributional limit was used.

## Independent exact orientation replay

The script separately assembles all original angular terms from omitted-coordinate choices, the pinned edge incidence determinants, and the correct time/fibre signs, without using the reduced polynomial. It exactly matches the path orientation in dimensions 2–7 (eight nonzero fixtures each) and the coupled square-with-tails determinant in 64/64 nonzero fixtures. Standalone Node final output: `{"path":[[2,8],[3,8],[4,8],[5,8],[6,8],[7,8]],"square":64}`.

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
let path=[],square=[];
for(let D=2;D<=7;D++){
 let E=Array.from({length:D},(_,i)=>[i,i+1]),I=E.slice(1).map(([i])=>i);
 let n=0;for(let k=1;k<=8;k++){
  let X=Array.from({length:D+1},(_,i)=>Array.from({length:D},(_,j)=>BigInt(((i+2)**(j+1)+k*(j+3)**(i+1))%157)));
  let w=E.map(([a,b])=>sub(X[a],X[b])), q=determinant(w);
  const s=(-1n)**BigInt(D*(D+1)/2+(D-1)*D*(D-1)/2);
  if(arank(X,E,I,D)!==s*q)throw Error("path sign");
  if(q!==0n)n++;
 }
 path.push([D,n]);
}
for(let k=1;k<=64;k++){
 const D=3,E=[[0,1],[1,3],[3,2],[1,4],[4,2],[2,5]],I=[1,2,3,4];
 const X=Array.from({length:6},(_,i)=>Array.from({length:D},(_,j)=>BigInt(((i+2)**(j+1)+k*(j+3)**(i+1))%157)));
 let [x,U,V,A,B,y]=X,W=sub(U,V), q=determinant([sub(x,U),W,sub(V,y)])*determinant([W,sub(A,V),sub(B,V)]);
 const full=arank(X,E,I,D);
 if(full!==-q)throw Error("square sign "+[String(full),String(q)]);
 if(q!==0n)square.push(k);
}
console.log(JSON.stringify({path,square:square.length}));

```


## Same coupled graph in type \((2,1)\): exact mixed all-source amplitude

Keep the graph and orientation, now let \(X=(\bar z_1,\bar z_2,u)\) and \(R^2=z\cdot\bar z+u^2\). Use \([P,Q]_h=P_1Q_2-P_2Q_1\) for the two holomorphic-source entries. With the same \(C_U,C_V\), ratios and simplex as before,
\[
\mathcal A =
-\frac{\pi}{32R^2}\int_0^1dr_A\,dr_B\int ds_1\,ds_3\,
e^{z\cdot[(s_2+s_3)C_U+s_3 C_V]}
[\lambda_A,\lambda_B]_h
\left\{u^2\sqrt{s_2}\,[C_U,C_V]_h
      -\frac{[\bar z,C_U+C_V]_h}{2\sqrt{s_2}}\right\}.
\]
The \(s_2^{-1/2}\) endpoint singularity is integrable (or substitute \(s_2=w^2\)); sources are entire. In particular the lowest homogeneous term is cubic, unlike the pure holomorphic quartic leading term. With \(\lambda_A=\alpha\nu,\lambda_B=\beta\mu,\lambda_U=\gamma\nu,\lambda_V=0\),
\[
[\alpha\beta\gamma]\mathcal A=\frac{\pi}{48 R^2}[\nu,\mu]_h[\bar z,\nu]_h.
\]
This is generic and can persist on \(u=0\). The two eliminated path terms have shape \(3/2\), hence their beta factor is \(\Gamma(3/2)^2/\Gamma(3)=\pi/8\), and there are exactly two real omissions giving an overall \(1/4\) in the angular coefficient. The orientation sign is the same minus as in the pure formula. The conditional Gaussians in \(A,B\) are independent given \(U,V\); the coefficient is linear in each of \(A\) and \(B\) separately, so only their shifted means survive conditionally. This leaves \((W_2)_{\rm real}[\lambda_A,\lambda_B]_h\) in the second determinant, where \(W_i\) are the three remaining old path increments.

For clarity, the only new term is an exact real Wick contraction on the outer path. Write \(W_i=\phi_i+\eta_i e_{\rm real}\), where \(\phi_i\) is the Gaussian mean and \(\operatorname{Cov}(\eta_i,\eta_2)=\sigma s_2(\delta_{i2}-s_i)/2\). The real column of \(\phi_i\) is \(s_i u\), and its antiholomorphic column pair is \(s_i A_i\) with
\[
A_i=\bar z+\sigma d_i,\quad
d_1=-(s_2+s_3)C_U-s_3 C_V,\quad
d_2=s_1 C_U-s_3 C_V,\quad
d_3=s_1 C_U+(1-s_3)C_V.
\]
Let \(Q_i\) be the cofactor of row \(i\) in the real column of the three-row determinant. The mean product is \(\sigma^2 s_1s_2^2s_3\,u^2[C_U,C_V]_h\). For the Wick product,
\[
\begin{split}
\sum_i s_i Q_i &=s_1s_2s_3\,\sigma^2[C_U,C_V]_h,\\
Q_2&=-s_1s_3[A_1,A_3]_h
=-s_1s_3\big(\sigma[\bar z,C_U+C_V]_h-\sigma^2s_2[C_U,C_V]_h\big),\\
\sum_i Q_i\,\operatorname{Cov}(\eta_i,\eta_2)&=-\tfrac12\sigma^2 s_1s_2s_3[\bar z,C_U+C_V]_h.
\end{split}
\]
The cancellation of the quadratic source response is exact. After the beta grouping the outer raw powers are \(t_1^{-7/2}t_2^{-4}t_3^{-7/2}\), the Gaussian supplies \((t_1t_2t_3/\sigma)^{5/2}\), and the displayed mean and Wick powers give the two respective \(s_2\) weights after the ratio change. Both radial terms become \(\sigma^{-2}e^{-R^2/\sigma}\) and yield \(1/R^2\). For the cubic coefficient the simplex moment is \(\int_0^1(1-s_2)s_2^{-1/2}ds_2=4/3\).

### Independent mixed Wick replay

This standalone script evaluates the full four-vertex grounded Laplacian directly at integer inverse widths. It expands all original six edge forms by omitted coordinate and applies the full real covariance Wick term, then compares to the collapsed expression. Computation is exact over the ordinary prime field 65521, as a falsification check separate from the analytic identities in the proof. All 64 fixtures test nonzero angle polynomials and agree, with final output `{"positiveWidthControls":64,"nonzero":64}`.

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

const E=[[0,1],[1,3],[3,2],[1,4],[4,2],[2,5]],I=[1,2,3,4],inc=E.map(([a,b])=>I.map(j=>+(j===a)- +(j===b)));
let fixtures=[];
function partitions(i,om,cnt){
 if(i===6){
  const p=E.flatMap((_,j)=>[0,1,2].filter(k=>k!==om[j]));
  let invs=0;for(let a=0;a<p.length;a++)for(let b=a+1;b<p.length;b++)invs+=+(p[a]>p[b]);
  let s=mod((-1)**(invs+om.reduce((a,b)=>a+b+1,0)));
  for(let d=0;d<3;d++)s=mod(s*dt(inc.filter((_,j)=>om[j]!==d)));
  if(s)fixtures.push([om,s]);return;
 }
 for(let k=0;k<3;k++)if(cnt[k]<2){cnt[k]++;partitions(i+1,[...om,k],cnt);cnt[k]--;}
}
partitions(0,[],[0,0,0]);
const dot=(a,b)=>mod(a.reduce((p,w,i)=>p+w*b[i],0)), add=(a,b)=>a.map((w,j)=>mod(w+b[j])),
 mul=(a,b)=>mod(a*b), vec=(a,b)=>a.map(w=>mul(w,b)),d2=(a,b)=>mod(a[0]*b[1]-a[1]*b[0]);
let count=0;
for(let k=1;k<=64;k++){
 let c=Array.from({length:6},(_,i)=>1+(k*(i+3)**3+11*i)%49),t=c.map(a=>inv[a]),L=I.map(()=>I.map(()=>0)),S=I.map(()=>0);
 for(let [e,[a,b]] of E.entries()){
  let i=I.indexOf(a),j=I.indexOf(b);
  if(i>=0){L[i][i]+=c[e];if(b===0)S[i]+=c[e];}
  if(j>=0){L[j][j]+=c[e];if(a===0)S[j]+=c[e];}
  if(i>=0&&j>=0){L[i][j]-=c[e];L[j][i]-=c[e];}
 }
 let D=dt(L);if(!D)throw Error("zero denominator");
 let B=I.map((_,i)=>I.map((_,j)=>mul(mod((-1)**(i+j)*dt(L.filter((_,k)=>k!==j).map(row=>row.filter((_,k)=>k!==i)))),inv[D])));
 const z=[1+k%13,2+k%17],u=3+k%19;
 const la=I.map((_,i)=>[(k*(i+3)**2)%71-24,(k*(i+4)**3)%83-31]);
 const H=B.map((row)=>[0,1].map(j=>dot(row,la.map((a,i)=>a[j]+z[j]*S[i]))));
 const RV=B.map(row=>mul(u,dot(row,S)));
 const Q=inc.map((v,j)=>[...z.map((a,i)=>mod(dot(v,H.map(x=>x[i]))+a*(+(E[j][0]===0)- +(E[j][1]===0)))),
 mod(dot(v,RV)+u*(+(E[j][0]===0)- +(E[j][1]===0)))]);
 const C=inc.map(a=>inc.map(b=>mul(inv[2],dot(a,B.map(row=>dot(row,b))))));
 let full=0;
 for(let [om,s] of fixtures){
  let z=s, R=[];
  for(let i=0;i<6;i++){if(om[i]===2)R.push(i);else z=mul(z,Q[i][om[i]]);}
  let [a,b]=R;
  full=mod(full+mul(mul(z,inv[4]),mod(mul(Q[a][2],Q[b][2])+C[a][b])));
 }
 const T1=mod(t[1]+t[2]),T2=mod(t[3]+t[4]),ca=inv[T1],cb=inv[T2],TM=inv[mod(ca+cb)];
 const sig=mod(t[0]+TM+t[5]),r1=mul(t[2],ca),r2=mul(t[4],cb),sm=t.map(x=>mul(inv[sig],x));
 const [s1,s2,s3]=[sm[0],mul(inv[sig],TM),sm[5]];
 const CU=add(la[0],add(vec(la[2],r1),vec(la[3],r2)));
 const CV=add(la[1],add(vec(la[2],mod(1-r1)),vec(la[3],mod(1-r2))));
 const ka=mul(mul(t[1],t[2]),ca),kb=mul(mul(t[3],t[4]),cb);
 const mean=mul(mul(u*u,s2),d2(CU,CV)), wick=mul(inv[2],d2(z,add(CU,CV)));
 let fact=mul(mul(sig,sig),mul(s1,mul(s2,s3)));
 let red=mod(-mul(mul(mul(ka,kb),inv[4]),mul(mul(fact,d2(la[2],la[3])),mod(mean-wick))));
 if(full!==red)throw Error("mixed Wick mismatch "+k);
 if(full)count++;
}
console.log(JSON.stringify({positiveWidthControls:64,nonzero:count}));

```