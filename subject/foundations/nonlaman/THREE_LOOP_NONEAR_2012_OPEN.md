# Exceptional non-ear orbit 2012/25: a conic determinant, not yet integrated survival

Canonical edges \(03,04,05,13,14,15,23,24\), fixed pair \(25\), internal order \(0,1,3,4\). Adding the fictitious terminal bar \(25\) gives exactly the complete bipartite graph \(K_{3,3}\), with partitions \(\{0,1,2\}\) and \(\{3,4,5\}\). In the family of 15 non-ear simple three-loop terminal strata this is the only one for which an actual nonzero integrated coefficient has not yet been certified. It is generically nonzero in the angular sense and is within the proved compact-convergence theorem. The following structural formula is not a nonvanishing claim.

For pure \((2,0)\) with collinear transverse sources \(\lambda_i\nu\), normalize terminal angular coordinates to \((1,0),(0,0)\); write the internal harmonic and source responses as \((p_i,q_i)\), with \(q=L^{-1}\lambda\). The original canonically oriented time-first angular determinant has the compact conic form
\[
A_{\rm ang}=\det\big[p_i^2-p_i,\ q_i,\ p_i q_i,\ q_i^2\big]_{i=0,1,3,4}.
\]
This is the four unknown coefficients of a conic passing through the two fixed points, evaluated at the four moving points. The sign was checked by exact symbolic equality with the original \(8\times8\) angular matrix, not inferred from vanishing loci alone. It is homogeneous of source degree four at the pure collinear specialization.

Swapping the two root-adjacent interior vertices \(0,1\) induces three edge transpositions with even vertex fibre relabeling, and similarly swapping the two other interiors \(3,4\) induces three edge transpositions. Thus the integrated quartic is antisymmetric separately in the two source pairs. Exchanging the fixed terminals and simultaneously swapping the two interior pairs again induces odd edge order and leaves the external degree-four orientation factor unchanged. Consequently one allowed projection is the difference between separately pair-antisymmetrized source coefficients \((2,1,1,0)\) and \((1,0,2,1)\) (entries in order \(0,1,3,4\)). This projection is numerically promising, but **not pointwise sign-definite**: exact integer Cramer tests on deliberately broad positive width ratios exhibit both signs. Neither rigidity nor moderate-width sampling can certify survival here.

## Certified integrated cancellations in the mixed sector

For the same canonical graph in bare mixed \((1,1)\), the scalar homogeneous source terms of degrees 0, 1 and 2 are **identically zero after full Gaussian-first integration**. The proof uses signed graph symmetries, not individual Schwinger-width pointwise cancellation.

Write \(a,b,c,d\) for the holomorphic sources on internal vertices \(0,1,3,4\). Each independent source swap \(a\leftrightarrow b\) or \(c\leftrightarrow d\) corresponds to a graph symmetry exchanging three pairs of canonical edges, fixing both terminals. Its sign is minus: all bare full forms have even degree two under orientation reversal, the time volume has the edge permutation sign, and the two grouped interior fibre coordinate lists contribute an even net permutation. The Schwinger measure domain and real Wick prescription are invariant. Thus every integrated source polynomial is divisible by \((a-b)(c-d)\), implying degrees 0 and 1 vanish. At degree 2 it must be proportional to \((a-b)(c-d)\).

The vertex involution \((0\,3)(1\,4)(2\,5)\) exchanges the terminals and the two source pairs. The induced edge permutation in the canonical edge order has three transpositions, again giving a minus. Comparing with the same rooted formula after translating the new root to the origin changes the terminal vector to \(-z,-u\), and contributes an entire common source phase. The latter is 1 on \(a+b=c+d=0\); this restriction does not lose the sole possible degree-two tensor. On the other hand the homogeneous degree \(n\) coefficient under terminal reversal has sign \((-1)^n\): in a source-Wick summand with \(t\) explicit angular source factors and \(2k\) centered real factors there are \(8-t-2k\) harmonic position powers, and the source phase contributes \(n-t\) further powers of the terminal separation. The total is \(8+n-2(t+k)\). At degree two this sign is positive, so terminal-swapping makes the quadratic source polynomial antisymmetric under pair exchange. The candidate \((a-b)(c-d)\) is symmetric. Hence it vanishes identically.

For future verification, since all lower degrees vanish the translation phase cannot affect the first possible cubic term either. The same argument at degree 3 shows its unique allowed tensor is a scalar times \((a-b)(c-d)(a+b+c+d)\), symmetric under pair exchange. In particular the cubic vanishes on the zero-total-source subspace. Neither the existence of a nonzero cubic coefficient away from that subspace nor the nonvanishing of a higher term has been proved here. Exact wide-width tests of the equatorial mixed quadratic projection showed both signs before integration, as is compatible with this symmetry cancellation. Mixed fourth-degree one-Wick projected samples likewise did not supply a sign-definite proof.


## Pure quartic normal form and remaining classification

In the pure sector the same two edge-odd internal swaps factor out \((a-b)(c-d)\). There are no terms of degree below four, so terminal exchange gives anti-pair symmetry of the first possible quartic, likewise unaffected by the common source phase from translation. Thus the full integrated pure quartic is confined to the two-dimensional space
\[
(a-b)(c-d)\left[\kappa_1(a^2+b^2-c^2-d^2)+\kappa_2(ab-cd)\right].
\]
At present neither \(\kappa_1\) nor \(\kappa_2\) has an analytic value or a certified nonzero bound. Computing one nonzero would settle **integrated survival in the bare pure sector for this orbit**, not the other coefficient, its period basis, or the mixed sector. Similarly, one nonzero mixed cubic would not settle the pure quartic. It is possible for a pointwise nonzero tensor to disappear upon scale integration, so absence of proof is not evidence of an integrated counterexample or of zero.

More broadly, if one obtains such a witness for 2012/25, what would be complete is **one actual integrated-nonzero witness in each of the 15 pure non-ear three-loop terminal strata** under the present scalar conventions. What remains distinct: (i) integrated zero/survival for the other 43 ear strata beyond generic angular nonvanishing; (ii) integrated zero/survival by type and source specialization in mixed (1,1), not implied by pure results; (iii) the leading nonzero homogeneous degree and values of every coefficient, even for any fixed witnessed graph; (iv) finite closed-value reductions, asymptotic efficiency, marked/composite observables, local cutoff limits and higher form components. The universal theorem settles existence and absolute convergence of Gaussian-first scalar compact formulas, not those separate questions.


## Certified obstruction to a pointwise sign proof for the whole symmetry-projected quartic

This is stronger than a single sampled sign counterexample. For a width assignment, project the quartic coefficient vector by the two edge-odd interior swaps and by the edge-odd terminal pair exchange. A convenient independent pair of coordinates in the remaining two-dimensional coefficient space is
\[
v_1=P_{\rm as}(3010)-P_{\rm as}(1030),\qquad
v_2=P_{\rm as}(2110)-P_{\rm as}(1021),
\]
where \(P_{\rm as}(i_0i_1i_3i_4)\) is the alternating sum over the two independent swaps of the indicated exponent tuple (normalization of the projection is immaterial). The fixed-width numerator in the replay is scaled by \(D^8>0\), which does not change ray directions. Coefficients are obtained from the exact \(8\times8\) incidence determinant, not observed floating signs.

Three explicit positive-width fixtures in canonical edge order are
\[
\begin{array}{l}
(939524097,49392123905,214748364801,49665,584115552257,38913,40961,929),\\
(50331649,3585,100931731457,21,180225,4993,285,22020097),\\
(303105,304942678017,22282241,372737,67108865,311297,5368709121,5121).
\end{array}
\]
All three cyclic two-dimensional determinants of their coefficient vectors are strictly positive integers. The associated signed-minor linear combination of these vectors is exactly the zero vector with all three weights positive. Since any two consecutive vectors are independent, every nonzero linear functional takes both signs among the three fixtures. This proves the entire symmetry-projected quartic space admits **no nontrivial pointwise fixed-sign contraction** across positive widths. Thus the clean all-width sign method that settled six preceding dense cases cannot settle this exceptional orbit at the pure quartic level, even after implementing all graph symmetries. It does not prove integrated zero, nor rule out an integral proof by other changes of variables or a sign certificate in another source sector. The first cubic mixed tensor is still open.

Standalone Node exact certificate (the fixtures may also be fed directly; the seed formula only regenerates their integer widths):

```javascript

const bits=i=>1<<i, pc=a=>a.toString(2).replaceAll("0","").length;
const pair=Array.from({length:6},(_,a)=>Array.from({length:6-a-1},(_,t)=>[a,a+t+1])).flat();
const idx=(a,b)=>a<b?a*(11-a)/2+b-a-1:b*(11-b)/2+a-b-1;
const pms=[];
const gen=x=>x.length===6?pms.push(x):Array.from({length:6},(_,i)=>i).filter(i=>!x.includes(i)).forEach(i=>gen([...x,i]));
gen([]);
const shifts=pms.map(p=>pair.map(([a,b])=>idx(p[a],p[b])));
const es=m=>pair.filter((_,j)=>m>>j&1);
const connected=E=>{let S=new Set([0]),todo=[0];while(todo.length){let x=todo.pop();for(let [a,b] of E){if(b===x)[a,b]=[b,a];if(a===x&&!S.has(b)){S.add(b);todo.push(b);}}}return S.size===6;};
const relabel=(m,s)=>{let a=0;for(let i=0;i<15;i++)if(m>>i&1)a|=bits(s[i]);return a;};
function ears(E,x,z){
 let remain=new Set([0,1,2,3,4,5]), e=[...E],out=[];
 for(let i=0;i<4;i++){
  const a=[...remain].find(j=>j!==x&&j!==z&&e.filter(p=>p.includes(j)).length===2);
  if(a===undefined)return null;
  const [u,v]=e.filter(p=>p.includes(a)).map(p=>p.find(t=>t!==a));
  out.push([u,a,v]);e=e.filter(p=>!p.includes(a));remain.delete(a);
 }
 return e.length===0?out.reverse():null;
}
const cases=[];
for(let m=0;m<32768;m++){
 if(pc(m)!==8)continue;
 const E=es(m);if(!connected(E)||shifts.some(s=>relabel(m,s)<m))continue;
 const aut=shifts.filter(s=>relabel(m,s)===m);
 for(let i=0;i<15;i++){
  if(aut.some(s=>s[i]<i))continue;
  const [x,z]=pair[i], eligible=!(m>>i&1)&&[0,1,2,3,4,5].every(j=>j===x||j===z||E.filter(p=>p.includes(j)).length!==1);
  const ear=eligible?ears(E,x,z):null;
  cases.push({m,E,x,z,eligible,ear});
 }
}
const tail=[...new Set(cases.map(x=>x.m))].length;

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

function overfull(r){
 for(let J=1;J<64;J++){
  let vv=pc(J);if(vv<2)continue;
  let n=r.E.filter(([a,b])=>(J>>a&1)&&(J>>b&1)).length;
  let fixed=(J>>r.x&1)+(J>>r.z&1);
  if(n>2*vv-(fixed===2?4:3))return [J,n,vv,fixed];
 }
 return null;
}


function polyCheck(r,k){
 let I=[0,1,2,3,4,5].filter(j=>j!==r.x&&j!==r.z);
 let c=r.E.map((_,j)=>1n+BigInt(1+((197*(k+j+11)*(k+7*j+9)+k*k*k+k*j*j*j)%97))*2n**BigInt((k*(j+11)**3+((k*j)%97)*131+j*j+k%105)%36));
 let L=I.map(()=>I.map(()=>0n)),s=I.map(()=>0n),v=r.E.map(([a,b])=>I.map(j=>BigInt(+(j===a)- +(j===b))));
 for(let [j,[a,b]]of r.E.entries()){
  let h=I.indexOf(a),l=I.indexOf(b),w=c[j];
  if(h>=0){L[h][h]+=w;if(b===r.x)s[h]+=w;}
  if(l>=0){L[l][l]+=w;if(a===r.x)s[l]+=w;}
  if(h>=0&&l>=0){L[h][l]-=w;L[l][h]-=w;}
 }
 const D=determinant(L);
 const cr=(i,b)=>determinant(L.map((row,j)=>row.map((x,k)=>k===i?b[j]:x)));
 const p=I.map((_,i)=>cr(i,s)),Q=I.map((_,j)=>I.map((_,i)=>cr(i,I.map((_,k)=>BigInt(+(k===j))))));
 const pe=v.map((h,j)=>h.reduce((a,k,i)=>a+k*p[i],0n)+BigInt(+(r.E[j][0]===r.x)- +(r.E[j][1]===r.x))*D);
 const q=v.map(h=>Q.map(col=>h.reduce((a,k,i)=>a+k*col[i],0n)));
 const out=new Map(),bit=[1,5,25,125];
 for(let ks=0;ks<256;ks++)if(pc(ks)===4){
  let A=r.E.map((_,i)=>i).filter(i=>ks>>i&1), B=r.E.map((_,i)=>i).filter(i=>!(ks>>i&1));
  let sg=(-1n)**BigInt(A.reduce((a,b)=>a+b,0))*determinant(A.map(i=>v[i]))*determinant(B.map(i=>v[i]));
  for(let j of B)sg*=pe[j];
  if(!sg)continue;
  let p=new Map([[0,sg]]);
  for(let j of A){
   let n=new Map();
   for(let [i,v]of p)for(let k=0;k<4;k++){let a=i+bit[k];n.set(a,(n.get(a)??0n)+v*q[j][k]);}p=n;
  }
  for(let [i,x]of p)out.set(i,(out.get(i)??0n)+x);
 }
 return out;
}

let r=cases.find(x=>x.m===2012&&x.x===2&&x.z===5);
function proj(P,st){
 let t=st.split('').map(Number),w=0n;
 for(let i=0;i<2;i++)for(let j=0;j<2;j++){
  let a=t.slice();if(i)[a[0],a[1]]=[a[1],a[0]];if(j)[a[2],a[3]]=[a[3],a[2]];
  w+=(-1n)**BigInt(i+j)*(P.get(a.reduce((s,k,h)=>s+k*5**h,0))??0n);
 }
 return w;
}

const K=[4753,2031,3019];
const vectors=K.map(k=>{let P=polyCheck(r,k);return [proj(P,'3010')-proj(P,'1030'),proj(P,'2110')-proj(P,'1021')];});
const d=(u,v)=>u[0]*v[1]-u[1]*v[0];
const coefs=vectors.map((_,i)=>d(vectors[(i+1)%3],vectors[(i+2)%3]));
if(coefs.some(x=>x<=0n))throw Error("not positive span");
const sums=[0,1].map(j=>vectors.reduce((a,v,i)=>a+coefs[i]*v[j],0n));
if(sums.some(x=>x))throw Error("exact cone identity failed");
const widths=K.map(k=>r.E.map((_,j)=>String(1n+BigInt(1+((197*(k+j+11)*(k+7*j+9)+k*k*k+k*j*j*j)%97))*2n**BigInt((k*(j+11)**3+((k*j)%97)*131+j*j+k%105)%36))));
console.log(JSON.stringify({fixtures:K,widths,cyclicSigns:coefs.map(()=>"positive"),identity:sums.map(String)}));

```
