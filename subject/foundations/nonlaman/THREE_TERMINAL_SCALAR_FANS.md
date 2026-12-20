# An all-loop positive integrated three-terminal scalar family

This is a bare pure \((2,0)\) family with three fixed terminals \(x,y,r=0\), not a product along those terminals. There is one common integrated vertex \(A\), direct edges \(x\to A,y\to A\), and \(a,b,c\) distinct length-two paths (one new integrated vertex each) on \(x\to A,\ y\to A,\ A\to r\), respectively, with \(a,b\ge0,c\ge1\). Put \(n=a+b+c\). The fibre/interior remains connected after deleting all terminals. The edge order is first the two direct edges in the order stated, then all paths in order of their arms \(x,y,r\), then the two edges in each path in travel direction. Complex-component fibre grouping uses \(A\) followed by the path interior vertices in that order. It has \(n-1\) loops; \(n=1\) is the already evaluated coupled three-terminal tree and \(n\ge2\) is genuinely beyond the tree.

Write \(X=\bar x,\ Y=\bar y\) for the two antiholomorphic terminal separations, and \([P,Q]=P_1Q_2-P_2Q_1\). Require \([X,Y]\ne0\) for the stated positive witness. Choose a common source direction \(\nu\) with \([X,\nu]=[Y,\nu]=1\), possible since \(X,Y\) are linearly independent. Let \(\alpha_j\nu\) be the source on path interior \(j\) and set \(\lambda_A=0\) for the leading witness. Set \(p,q,s=1-p-q\) and
\[
Q=pq\|x-y\|^2+ps\|x-r\|^2+qs\|y-r\|^2 .
\]
The exact coefficient is
\[
[\alpha_1\cdots\alpha_n]\mathcal A
=\epsilon_n\,[X,Y]\frac{\Gamma(n+2)}{(a+1)!(b+1)!(c-1)!}
\int_{p,q>0,\ p+q<1}
 \frac{p^{a+1}q^{b+1}s^n (p+q)^c}{Q^{n+2}}\,dp\,dq,\qquad
\epsilon_n=(-1)^{1+\binom{n+1}{2}}.
\]
The integral is strictly positive and finite for every such terminal geometry, so this is an **actual** nonzero integrated source coefficient. It is not an assertion of an elementary period value for arbitrary terminal separation or loop count, nor does it assert \([X,Y]\ne0\) is necessary for angular rank or for eventual integrated nonzero.

## Exact all-source reduction

For an \(x\)-arm path ratio \(v_j\), let \(v_j\) weight \(x\) and \(1-v_j\) weight \(A\) in its conditional harmonic mean. Analogously \(v_j\) weights \(y\) on \(y\)-arm paths, and weights \(A\) on \(r\)-arm paths (the other endpoint is \(r=0\)). These ratios are each integrated with \(dv_j\in(0,1)\). Let the unrestricted effective source and fixed phase be
\[
C_A=\lambda_A+\sum_{x,y\text{ arms}}(1-v_j)\lambda_j+\sum_{r\text{ arms}}v_j\lambda_j,
\qquad
\eta=\sum_{x\text{ arms}}v_j x\cdot\lambda_j+\sum_{y\text{ arms}}v_j y\cdot\lambda_j .
\]
Put \(M=pX+qY+\theta C_A\). Define the degree at most \(n+1\) polynomial in \(\theta\)
\[
P(\theta)=[X-M,Y-M]
       \prod_{x\text{ arms}}[X-M,\lambda_j]\,
       \prod_{y\text{ arms}}[Y-M,\lambda_j]\,
       \prod_{r\text{ arms}}[M,\lambda_j],
\qquad P_j=[\theta^j]P.
\]
Then the complete all-source amplitude is exactly
\[
\frac{\epsilon_n}{(a+1)!(b+1)!(c-1)!}
\int_{(0,1)^n}d\mathbf v\int_{\triangle}dp\,dq\
 p^{a+1}q^{b+1}s^{c-1}
 e^{\eta+(px+qy)\cdot C_A}
\sum_{j=0}^{n+1}\frac{\Gamma(n+2-j)P_j}{Q^{n+2-j}} .
\]
This formula remains valid at collinear distinct terminal positions, regardless of the vanishing of the displayed leading coefficient. The compact Gaussian-first integral is absolutely convergent by the general multi-terminal theorem. All-source phases retained here matter for higher coefficients.

Derivation: integrate each degree-two path at held width, producing a shape-1 scalar factor with its bracket and endpoint source interactions. Group the parallel widths on the two direct arms together with their original shape-2 bare widths, producing shapes \(a+2,b+2\); the last arm has shape \(c\). The beta grouping constants are \(1/(a+1)!,1/(b+1)!,1/(c-1)!\); their splitting ratios do not enter the angular brackets or effective sources. The bare two-edge determinant on the central fibre is the negative of \([X-\bar A,Y-\bar A]\) when its two time forms are first. The individual collapsed path signs are positive; the grouped fibre reordering contributes \((-1)^{\binom{n+1}2}\) total. Thus the angle sign is \(\epsilon_n\). The central Gaussian has \(\bar A=pX+qY+C_A/\rho\) with \(\rho\) the sum of the three conductances and uses \(\theta=1/\rho\). The radial measure after the central determinant is \(\rho^{n+1}d\rho\), with exponential \(e^{-\rho Q}\); each \(\theta^j\) gives the displayed Gamma factor. At minimal degree every path bracket already contributes one source, so only \(P_0\) and the constant exponential can occur. At harmonic \(M=pX+qY\) the base determinant is \(s[X,Y]\); the chosen transverse brackets are \(s\) on the \(x,y\) arms and \(p+q\) on the \(r\) arm. This yields the stated positive integral.

## Special full configuration versus a special pin tuple

The smallest case \(a=b=0,c=1\) (five vertices; 3 pins and 2 internal) illustrates the distinction. For the pairwise distinct **collinear pinned tuple** \(x=(1,0), y=(2,0), r=0\), choose internal \(A=(0,1), B=(1,1)\). The angle determinant \([X-\bar A,Y-\bar A][\bar A,\bar B]\) is \(-1\). At the different full configuration \(A=(0,1), B=(0,\frac12)\), with the **same** pins, \(v_A=0\), \(v_B=(0,1)\) is an explicit pinned parallel infinitesimal motion (both \(B\)-incident directions vertical). The angular determinant is zero there. All five positions are pairwise distinct. This is a smallest example with three terminals of a *special full configuration* angular drop: connected scalar graphs in \((2,0)\) satisfy \(2m\ge m+3-1\), hence \(m\ge2\). It is **not** a counterexample involving generic motion at fixed special pin geometry; planar pinned Laman excludes that for pairwise distinct pins.

The same collinear pin tuple makes the tree's degree-one integrated source tensor vanish since \([X,Y]=0\), even though generic angular rank persists. With \(\lambda_A=\gamma(0,1),\lambda_B=\beta(0,1)\), the all-source formula gives the positive mixed source coefficient
\[
[\gamma\beta]\mathcal A=\int_{\triangle}\frac{p q(p+2q)}{Q^2}\,dp\,dq>0
\]
for these pins; the two same-direction sources kill the source-source bracket, while \([Y-X,(0,1)]=1\). This is an exact distinction between angular rank, leading integrated tensor, and integrated survival.

## Independent exact orientation replay

This Node script evaluates the original whole angular matrix in 448 nonzero integer configurations, for all arm allocations with \(c\ge1\) and path counts \(n=1,\ldots,6\). It checks the bare two-edge determinant times all path determinants with the stated grouped sign. The rows of tested/nonzero counts are respectively 8, 24, 48, 80, 120, 168; all pass.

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
const sub=(a,b)=>[a[0]-b[0],a[1]-b[1]];
const det2=(a,b)=>a[0]*b[1]-a[1]*b[0];

function ang(X,E,I){
 const M=E.map(([a,b])=>{
  const w=sub(X[a],X[b]),h=I.map(j=>BigInt(+(j===a)- +(j===b)));
  return [...h.map(v=>v*w[1]),...h.map(v=>-v*w[0])];
 });
 return (-1n)**BigInt(E.length*(E.length-1)/2)*determinant(M);
}

let rows=[];
for(let n=1;n<=6;n++){
 let tests=0,good=0;
 for(let a=0;a<n;a++)for(let b=0;b<n-a;b++){
  const c=n-a-b,E=[[0,3],[1,3]], I=[3], paths=[];
  let j=4;
  for(let [u,v,l] of [[0,3,a],[1,3,b],[3,2,c]])for(let h=0;h<l;h++){
   E.push([u,j],[j,v]);I.push(j);paths.push([u,v,j]);j++;
  }
  for(let k=1;k<=8;k++){
   const X=Array.from({length:j},(_,i)=>[BigInt(((i+2)**3+k*(i+5)**2)%157),BigInt(((i+2)**4+k*(i+2)**4)%199)]);X[2]=[0n,0n];
   let exact=(-1n)**BigInt(1+(n+1)*n/2)*det2(sub(X[0],X[3]),sub(X[1],X[3]));
   for(let [u,v,w]of paths)exact*=det2(sub(X[u],X[v]),sub(X[w],X[v]));
   let observed=ang(X,E,I);
   if(exact!==observed)throw Error("three-terminal fan sign identity");
   if(observed)good++;
   tests++;
  }
 }
 rows.push({n,tests,good});
}
console.log(JSON.stringify(rows));

```