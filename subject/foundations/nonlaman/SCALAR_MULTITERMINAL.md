# Multi-terminal angular contraction and universal bare scalar compact convergence

## Scope and separation of statements

Let \(D=H+T\ge2\), \(k\ge2\) fixed terminals, \(m\) integrated vertices, \(n=m+k\), and a simple connected graph of \(E\) bare edges in the closed heat convention. Select all edge time differentials and project to the scalar position component; the necessary size is \((D-1)E=Dm\) (repository deficit \(D(k-1)-1\)). No marked propagators, point collisions, or lower-time-form observables are included.

1. For **generic fixed terminal positions**, the angular polynomial is nonzero exactly when every induced subset \(U\) of at least two vertices with \(t\) terminals satisfies
\[
(D-1)|E[U]|\le
\begin{cases}
D|U|-(D+1), & t\le1,\\
D(|U|-t), & t\ge2 .
\end{cases}
\]
For a prescribed affinely independent terminal tuple this equivalence also holds, via an affine change from a generic tuple. With more than two terminals a special degenerate tuple is not asserted to satisfy the generic sufficiency statement. Bare loops, raw repeated propagators and edges between pinned terminals are pointwise zero as before.
2. For every **pairwise distinct physical terminal tuple**, even if geometrically nongeneric, the bare scalar Gaussian-first amplitude has compact absolutely convergent projective integrals and is entire in its holomorphic sources. If the subset test fails, the angular coefficient is identically zero; otherwise the convergence proof below applies regardless of additional angular rank loss or later cancellations. No integrated nonvanishing follows merely from this result.

## Terminal clique contraction for the angular test

Use rescaled positions \(P_v=K(\bar z_v,u_v)\) where \(K=\mathrm{diag}(1^H,(1/2)^T)\). The \(D-1\) angular covectors on an edge annihilate exactly the line of the rescaled displacement. As before, this is a parallel-drawing constraint block on the formal \(D-1\) edge copies, not a bar-distance constraint and not repeated naked propagators.

Add the full clique of direction blocks on the \(k\) terminals. For a generic terminal tuple, parallel motions on this clique are just one global translation and one uniform dilation. An elementary verification uses the generic noncollinear triples: in a triangle the three scalar factors on its displaced sides must coincide by the two independent side vectors, and sharing edges propagates this to the clique. For \(k=2\) the single edge already imposes the corresponding relative-velocity line. Select a clique basis of \(Dk-D-1\) formal copies: take \(D-1\) copies on a first terminal pair, then for each further terminal take \(D-1\) copies to the first anchor and one copy to the second. This set is \((D,D+1)\)-sparse directly (a subset with both anchors is bounded by equality, with one anchor it has at most \((D-1)(j-1)\) copies, with neither it has none). By the parallel-rigidity theorem cited in [PINNED_PARALLEL_RIGIDITY.md](PINNED_PARALLEL_RIGIDITY.md) and its sparsity-matroid basis characterization, these blocks span the generic terminal-clique row space. Alternatively all clique rows may be inserted first in the pebble game and greedy rank produces a basis.

The tested augmented copy set is the old edge blocks plus such a terminal basis, with total size \(Dm+Dk-D-1=Dn-D-1\). The displayed induced inequalities imply the augmented copy sparsity: on a set with at least two terminals, the terminal basis contributes at most \(Dt-D-1\), and on a set with at most one it contributes zero. Conversely, necessity of the pinned inequalities is direct: in a vertex subset with no terminal or one terminal the angular velocity equations have translation/dilation or dilation about the fixed terminal as trivial modes, respectively; with \(t\ge2\) there are only \(D(|U|-t)\) internal columns to begin with. Adding the clique only restricts the boundary velocities to the common trivial modes. Subtract those modes, uniquely once two distinct pins are present, and the augmented kernel is trivial modes plus the original pinned kernel. This proves generic sufficiency. The underlying polynomial remains nonzero on the mixed coordinate real slice by Zariski density, and simultaneous affine changes of the prescribed terminal positions preserve angular rank (not generally the Gaussian weight).

## Multi-terminal effective energy has one tree-matroid-type positive support

Orient all edges, let \(B\) be their incidence restricted to internal columns, and \(C=\mathrm{diag}(c_e)\) the inverse heat widths. The grounded matrix is \(L=B^t C B,\ \Psi=\det L>0\). Let \(Y_j\) be the edge vector obtained from the prescribed boundary values in real Cartesian direction \(j\) (zero on internal vertices). The Gaussian residual energy \(\mathcal U\) is the sum of the minima of \((Bv+Y_j)^t C(Bv+Y_j)\) over the internal \(v\). Positivity holds for distinct terminals by connectedness. By the Schur complement and Cauchy–Binet,
\[
\Phi:=\Psi\mathcal U
=\sum_{\substack{F\subset E\\|F|=m+1}}\Big(\prod_{e\in F}c_e\Big)
       \sum_j \det([B,Y_j]_F)^2 .
\]

The support is exactly the forests with \(k-1\) components (including isolated vertices), each meeting a terminal, with exactly one component meeting two terminals and every other component meeting one. An edge cycle always gives row dependence in full incidence, so cannot contribute. A component with no terminal creates an internal-column constant kernel. For a forest without either obstruction, eliminate the internal tree leaves and then take the oriented sum along the unique path between the two terminals in the double-root component: the determinant is, up to sign, the difference of that pair's scalar boundary coordinates. One may justify the leaf reduction even if a leaf is a terminal by first eliminating all off-path internal branches and treating the path itself via telescoping; all other components have one fixed root and unit rooted incidence determinant. Thus the coefficient of this forest is the pair's squared physical separation, strictly positive. Its support does not depend on the actual distinct terminal geometry: it is also exactly the bases of the single rank-\((m+1)\) matrix \([B,Y_{\rm lab}]\), where \(Y_{\rm lab}\) uses any pairwise distinct scalar labels at the terminals. Likewise \(\Psi\) is supported by the full-rank row bases of \(B\), the forests with one terminal per component. In particular a greedy basis in each support simultaneously attains every nested-tail minimum in a width-order sector, despite the sum over physical coordinate directions in \(\Phi\).

## Compact formula and convergence

Let \(\alpha=H+T/2\), \(b=E-m\). Each contributing angular scalar term has exactly \(b\) position factors in every coordinate direction, because each coordinate requires \(m\) differential rows and each edge omits exactly one coordinate. At angular source degree \(t\) and grouped real Wick order \(j\), put \(q=\alpha b-t-j\ge0\); \(q=0\) is identically zero since retaining only source shifts and centered fluctuations puts all terminal position vectors in the angular factor at zero and gives the dilation kernel. Let \(A_{t,j}\) be the angular expectation at that bidegree and \(P_{t,j}=\Psi^E A_{t,j}\) its polynomial numerator. Let \(z_v^{\rm harm}\) be the interior harmonic extension of the prescribed holomorphic terminal positions. The finite sum of compact integrals is
\[
\sum_{t,j:q>0}\Gamma(q)\int_{\rm charts}
 e^{\sum_v z_v^{\rm harm}\cdot\lambda_v}
 \frac{(\prod_e c_e^{\alpha-1})P_{t,j}}{\Psi^{E+\alpha-q}\Phi^q}.
\]
Each chart sets one maximal inverse width to one and integrates the remaining ones over the unit cube. The Gaussian kernel is \(\Psi^{-\alpha}\exp(-\mathcal U)\); at radial scaling \(\rho\) the radial exponent is \(\rho^{q-1}e^{-\rho\mathcal U}\).

For any proper nonempty weak tail \(J\), let \(d\) count terminal-free strong components, and \(\delta=1\) if no strong component contains two terminals, otherwise \(0\). One-root forest minima give \(\operatorname{ord}_J\Psi=d\). The numerator minima give \(\operatorname{ord}_J\Phi=d+\delta\): if a strong component contains two terminals, take a minimal one-root forest and add a strong edge that joins two of its rooted components inside that strong component. If not, every admissible two-root forest has a weak edge on its path between the terminal pair; deleting such an edge yields a one-root forest. Equality is attained in this latter case by adding a weak edge between two components of a minimal one-root forest, which exists by connectedness. In particular \(\operatorname{ord}_J\mathcal U=\delta\).

The \(L_0+\tau L_1\) inverse pole lies on constants of ungrounded strong components just as with two terminals: strong source differences stay bounded and weak ones cost at most \(\tau^{-1}\); centered real differences cost at most \(\tau^{-1/2}\) weakly and are bounded strongly, in moments. For \(\delta=1\) each strong component has constant limiting harmonic coordinates, and its harmonic differences are \(O(\tau)\). Distribute the radial cost \(\tau^{-q}\) by one power per harmonic holomorphic angular factor and half a power per harmonic real one. A contributing incidence determinant for each coordinate needs at least \(d\) retained weak rows by strong grounded incidence rank. Thus the weak angular cost is at most \([|J|+H(|J|-d)]/2\). Including raw width measure and \(\Psi^{-\alpha}\) gives margin at least \(((D-1)|J|-Dd)/2\), as in the two-terminal proof.

For each strong component with at least two terminals, its combinatorial deficit \(D|V'|-(D-1)|E'|\) is at least \(D\) times its number of terminals. A component with one terminal or none contributes at least \(D\), and at least \(D+1\) if nonsingleton. The graphwide deficit in this count is \(Dk\). Summing component deficits proves \((D-1)|J|\ge Dd\), strictly if \(\delta=1\) because some strong component is nonsingleton. In the \(\delta=0\) borderline all terminal-free strong components must be isolated interior vertices, and all terminal-containing components saturate their bounds (with any single-terminal component necessarily a singleton). The strong angular fibre block then fills exactly the grounded-component columns. Each coordinate is retained exactly \(d\) times on the weak rows in the remaining isolated block, so the anisotropic scaling of the holomorphic coordinate weights by \(\tau\) and real weights by \(\sqrt\tau\) scales every contributing weak term by the same total factor. Setting all grounded-component rescaled coordinates to zero kills the resulting angular block by dilation; the true grounded rescaled coordinates are \(O(\sqrt\tau)\) in every finite moment. The difference adds the same strict half-power gain as in the two-terminal theorem. The positive matroid bases above turn these one-tail orders into a simultaneous ordered-sector monomial bound, uniformly on compact source sets. This proves the claimed absolute convergence and entirety without claiming absolute pre-Gaussian convergence.

As a separate observation, the purely real topological scalar position amplitude still vanishes at fixed positive widths when \(H=0\): in \(D=2\) the same fibre-rotation Gaussian Stokes proof works with any number of pins; in \(D\ge3\), the scalar edge count and positive terminal degrees force an internal vertex of degree at most two, giving the same leaf or source-free conditional two-edge zero. None of these observations covers distributional collision terms.


## Exact coupled three-terminal pure-holomorphic tree benchmark

In \((H,T)=(2,0)\), fix three terminals at \(x,y,r=0\) with pairwise nonzero distances. Let the two integrated vertices be \(A,B\) and the ordered edges \((x,A),(y,A),(A,B),(B,r)\). The interior remains connected on deleting all terminals. Group holomorphic fibre coordinates by direction, with internal order \(A,B\). Write \(X=\bar x,Y=\bar y\) and \([u,v]=u_1v_2-u_2v_1\). The original four-edge time-first angular determinant is exactly
\[
[X-\bar A,Y-\bar A]\,[\bar A,\bar B].
\]
This also supplies a direct sign check. Conditionally collapse \(A\to B\to r\); if \(v\in(0,1)\) is the ratio weighting \(A\), it contributes the \([\bar A,\lambda_B]\) bracket, shape-1 conductance on \(A-r\), and source \(C_A=\lambda_A+v\lambda_B\) at \(A\). The other two conductances have shape 2. Write their aggregate as \(\rho\), with fractions \(p,q,s=1-p-q\) on \(x-A,y-A,A-r\), and define
\[
Q=pq\|x-y\|^2+ps\|x-r\|^2+qs\|y-r\|^2,\qquad
U=p[X,\lambda_B]+q[Y,\lambda_B].
\]
Here \(\|\cdot\|\) denotes the physical Hermitian distance. The all-source result, in the stated orientation, is the bounded-source entire integral
\[
\int_0^1dv\int_{p,q>0,\ p+q<1}\!\!
p q\,e^{(px+qy)\cdot C_A}
\left\{\frac{2s[X,Y]U}{Q^3}
 +\frac{s[X,Y][C_A,\lambda_B]+[Y-X,C_A]\,U}{Q^2}
 +\frac{[Y-X,C_A][C_A,\lambda_B]}{Q}\right\}\,dp\,dq .
\]
Indeed the conditional antiholomorphic mean is \(pX+qY+C_A/\rho\), and the two brackets evaluated at that mean are \(s[X,Y]+[Y-X,C_A]/\rho\) and \(U+[C_A,\lambda_B]/\rho\). The scalar raw widths with the one old Gaussian give radial density \(\rho^2p q\), and the three powers are exactly the radial Gamma factors shown. The general multi-terminal theorem proves absolute convergence; directly, near each simplex corner \(Q\) is at least a positive constant times the sum of the other two fractions, while the leading \(p q s\) numerator makes every displayed corner integrable.

If the three distances are all \(L>0\), the first coefficient at \(\lambda_B=\varepsilon\nu\) is exactly
\[
[\varepsilon]\mathcal A=\frac{[X,Y]\big([X,\nu]+[Y,\nu]\big)}{3L^6}.
\]
To compute the positive integral, set \(J=\int_{\triangle}pqs/(pq+ps+qs)^3\,dp\,dq\). Since \(J\) is projective homogeneous of degree \(-3\), the affine chart \(s=1\) gives \(J=\int_0^\infty da\,db\,ab/(ab+a+b)^3\). The \(b\) integral equals \(1/[2(a+1)^2]\) after including its prefactor \(a\), so \(J=1/2\). Symmetry gives each of the \(p\)- and \(q\)-weighted moments exactly \(J/3=1/6\), since \(p+q+s=1\). Thus the \(\Gamma(3)=2\) term gives the stated coefficient. The geometry \(r=0,\ x=(L,0),\ y=(L/2,\sqrt3 L/2)\) and \(\nu=(-1,1)\) gives a concrete nonzero value. It is truly multicomponent at the terminals: both branches meet at the common integrated \(A\), not a product of paths after fixing terminals.

Standalone exact angle replay verifies the old \(4\times4\) determinant and this sign in all 64 nonzero integer configurations:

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

const E=[[0,2],[1,2],[2,3],[3,4]],I=[2,3];
let nz=0;
for(let k=1;k<=64;k++){
 const X=Array.from({length:4},(_,i)=>[BigInt(((i+2)**3+k*(i+5)**2)%157),BigInt(((i+2)**4+k*(i+2)**4)%199)]);X.push([0n,0n]);
 const [x,y,A,B]=X;
 const value=ang(X,E,I),formula=det2(sub(x,A),sub(y,A))*det2(A,B);
 if(value!==formula)throw Error("three-pin angle sign mismatch");
 if(value)nz++;
}
console.log(JSON.stringify({checks:64,nonzero:nz}));

```

## Standalone replay: effective energy support

The following exact integer check uses 96 connected fixtures on 7/8 vertices with 3/4 distinct explicitly collinear pins. It independently builds the augmented Gram determinant and enumerates every row subset of size m+1. All 7,207 expected two-terminal forest rows have determinant-square equal to their pinned pair distance-square, and all 10,937 excluded rows are zero. It also recovers the Gram determinant from the positive forest sum. The exact proof in the text is not a finite-sample inference.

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


const rng=271n;let seed=rng;
function next(n){seed=seed*48271n%2147483647n;return Number(seed%BigInt(n));}
function combinations(n,k){
 let out=[];
 function inner(i,v){if(v.length===k){out.push(v);return;}for(let j=i;j<n-(k-v.length)+1;j++)inner(j+1,[...v,j]);}
 inner(0,[]);return out;
}
let cases=0,goodForests=0,excluded=0;
for(let trial=0;trial<96;trial++){
 const n=trial%2===0?7:8,k=trial%2===0?3:4,m=n-k;
 const edges=[];
 // Connected tree first, then bounded additional edges. Physical terminal tuples are pairwise distinct but collinear.
 const have=new Set();
 function push(a,b){if(a>b)[a,b]=[b,a];let z=a+":"+b;if(a===b||have.has(z))return;have.add(z);edges.push([a,b]);}
 for(let i=1;i<n;i++)push(i,next(i));
 while(edges.length<n+2)push(next(n),next(n));
 const c=edges.map(()=>BigInt(next(31)+1));
 const inc=edges.map(([a,b])=>Array.from({length:m},(_,i)=>BigInt(+(a===i)- +(b===i))));
 const labels=Array.from({length:n},(_,i)=>i<m?0n:BigInt((i-m+1)*(trial%7+1)));
 const y=edges.map(([a,b])=>labels[a]-labels[b]);
 const B=inc.map((r,i)=>[...r,y[i]]);
 const Gram=Array.from({length:m+1},(_,i)=>Array.from({length:m+1},(_,j)=>B.reduce((s,r,h)=>s+c[h]*r[i]*r[j],0n)));
 const Phi=determinant(Gram);
 let sum=0n;
 for(const S of combinations(edges.length,m+1)){
  const Z=S.map(i=>B[i]),direct=determinant(Z);
  const H=Array.from({length:n},(_,i)=>i);
  function rep(i){while(H[i]!==i)i=H[i];return i;}
  let cycle=false;
  for(let i of S){let [a,b]=edges[i].map(rep);if(a===b){cycle=true;break;}H[a]=b;}
  let candidate=0n;
  if(!cycle){
   const groups=new Map();
   for(let i=0;i<n;i++){let p=rep(i);if(!groups.has(p))groups.set(p,[]);if(i>=m)groups.get(p).push(i);}
   if([...groups.values()].every(a=>a.length>0)){
    const tw=[...groups.values()].find(a=>a.length===2);
    if(!tw||[...groups.values()].some(a=>a.length>2))throw Error("unexpected forest pattern");
    candidate=labels[tw[0]]-labels[tw[1]];
   }
  }
  if(direct*direct!==candidate*candidate)throw Error("Cauchy-Binet forest support mismatch");
  if(candidate)goodForests++;else excluded++;
  sum+=candidate*candidate*S.reduce((v,j)=>v*c[j],1n);
 }
 if(sum!==Phi||!Phi)throw Error("effective energy numerator mismatch");
 cases++;
}
console.log(JSON.stringify({cases,goodForests,excluded}));

```

## Standalone replay: clique-contracted fast angular rank

Insert the explicit terminal clique basis into the existing pebble-game rank algorithm, rather than adding all terminal clique copies. Benchmark: 512 exact comparisons with exhaustive induced-subset counting (88 accepted, 424 rejected); fresh positives with (D,k,n)=(3,3,503),(5,5,505),(11,9,509) have pinned ranks 1500,2500,5500, and paired count-balanced triangle-defect cases ranks 1499,2497,5491. The failing set consists of the original two first terminals plus one internal vertex, and deficits 1,3,9 agree with the induced condition. This is combinatorial angular rank, not integrated survival.

```javascript
function rankMulti(n,D,E,k) {
 const out=Array.from({length:n},()=>new Set()),dir=[],p=Array(n).fill(D);
 let moves=0,searched=0,first=null,rejected=0;
 const needed=D+2, l=D+1;
 function more(u,v) {
  const from=Array(n).fill(-2),Q=[u,v];from[u]=from[v]=-1;
  let donor=-1;
  for(let a=0;a<Q.length&&donor<0;a++){
   for(const j of out[Q[a]]){
    const w=dir[j][1];
    if(from[w]!==-2)continue;
    from[w]=j;Q.push(w);
    if(p[w]>0){donor=w;break;}
   }
  }
  searched++;
  if(donor<0)return Q;
  for(let w=donor;from[w]>=0;){
   const j=from[w],z=dir[j][0];
   if(p[w]<=0||!out[z].delete(j))throw Error("invalid reversal");
   p[w]--;p[z]++;dir[j]=[w,z];out[w].add(j);w=z;moves++;
  }
  return null;
 }
 function insert(u,v) {
  while(p[u]+p[v]<needed){
   const R=more(u,v);
   if(R){
    const U=new Set(R),inside=dir.filter(([a,b])=>U.has(a)&&U.has(b)).length;
    if(inside!==D*R.length-l)throw Error("bad tight-block witness");
    if(!first)first={vertices:R.slice().sort((a,b)=>a-b),candidate:[u,v],
                     acceptedInside:inside};
    rejected++;return false;
   }
  }
  const a=(p[u]>0?u:v),b=(a===u?v:u);
  p[a]--;out[a].add(dir.length);dir.push([a,b]);return true;
 }

 const pinBasis=D*k-D-1;
 for(let t=1;t<k;t++){
  for(let i=0;i<D-1;i++)if(!insert(0,t))throw Error("terminal basis failed");
  if(t>=2&&!insert(1,t))throw Error("terminal basis failed");
 }
 for(const [u,v] of E)for(let k=0;k<D-1;k++)insert(u,v);
 if(p.some((v,i)=>v+out[i].size!==D))throw Error("pebble conservation");
 return {genericPinnedRank:dir.length-pinBasis,ambientPinnedColumns:D*(n-k),rejected,moves,searched,first};
}


function brute(n,D,E,k){
 for(let S=1;S<1<<n;S++){
  let z=0,t=0;
  for(let i=0;i<n;i++)if(S>>i&1){z++;t+=+(i<k);}
  if(z<2)continue;
  let e=E.filter(([i,j])=>(S>>i&1)&&(S>>j&1)).length;
  if((D-1)*e>(t<=1?D*z-D-1:D*(z-t)))return false;
 }
 return true;
}
let rng=823n;
const next=m=>{rng=48271n*rng%2147483647n;return Number(rng%BigInt(m));};
let tally=[0,0];
for(let D=2;D<=7;D++)for(let k=3;k<=5;k++)for(let h=k-1;h<=k;h++){
 let n=k+(D-1)*h,e=D*h;if(n>14)continue;
 let A=[];
 for(let i=0;i<n;i++)for(let j=Math.max(k,i+1);j<n;j++)A.push([i,j]);
 for(let z=0;z<32;z++){
  const edges=A.slice();
  for(let j=edges.length-1;j>=1;j--){const a=next(j+1);[edges[a],edges[j]]=[edges[j],edges[a]];}
  const E=edges.slice(0,e), ok=brute(n,D,E,k),rank=rankMulti(n,D,E,k);
  if(ok!==(rank.rejected===0))throw Error("subset test mismatch");
  tally[ok?0:1]++;
 }
}
function fresh(D,k,N){
 let n=k,E=[];
 function path(a,b){let v=a;for(let i=1;i<D;i++){E.push([v,n]);v=n++;}E.push([v,b]);}
 for(let t=1;t<k;t++)path(t-1,t);
 while(n<N){let a=next(n),b=(a+1+next(n-1))%n;path(a,b);}
 return {n,E};
}
let large=[];
for(const [D,k]of [[3,3],[5,5],[11,9]]){
 const {n,E}=fresh(D,k,502);
 const good=rankMulti(n,D,E,k);
 const F=E.slice();F[1]=[k,1];
 const defect=rankMulti(n,D,F,k);
 if(good.rejected||defect.rejected!==D-2)throw Error("large multipin mismatch");
 large.push({D,k,n,good:good.genericPinnedRank,bad:defect.genericPinnedRank,witness:defect.first.vertices});
}
console.log(JSON.stringify({tally,large}));

```