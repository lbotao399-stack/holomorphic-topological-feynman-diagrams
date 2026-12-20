# All-dimensional angular rank and exact cut test for bare two-terminal scalar graphs

This is an executable companion to [the exact parallel-drawing criterion](PINNED_PARALLEL_RIGIDITY.md).

## What is decided

Let \(D=H+T\ge2\), and in the repository's closed heat convention consider the **unintegrated** bare scalar all-edge-\(dt\) position component of a graph with \(m\) internal vertices, two fixed distinct terminals \(x,r\), and \(E\) edges, \((D-1)E=Dm\). For simple connected graphs the decision is exact:

1. If \(xr\) is already an edge, the pinned angular coefficient vanishes identically.
2. Otherwise augment the graph by one fictitious terminal edge \(xr\). Replace every edge of this augmented graph by \(D-1\) **formal constraint copies**, or equivalently assign each edge weight \(D-1\). The original angular coefficient is generically nonzero exactly when every induced vertex subset \(S\) with \(|S|\ge2\) satisfies
\[
w(E^+[S])\le D|S|-(D+1).
\]
Equivalently, test the old graph with bound \(D|S|-D-1\) unless both terminals belong to \(S\), in which case the bound is \(D|S|-2D\).

“Generically nonzero” means the scalar angular polynomial is not identically zero on allowed internal positions with those fixed terminals. It does not imply a nonzero position Gaussian or integrated Schwinger coefficient, nor does this test apply to marked or non-bare propagators.

## Exact theorem and angular-to-parallel identification

Primary references: Walter Whiteley, [*Some Matroids from Discrete Applied Geometry*](https://doi.org/10.1090/conm/197/02540), in *Matroid Theory (Seattle, WA, 1995)*, Contemporary Mathematics 197, AMS (1996), pp. 171–311; \(d\)-parallel graphs theorem **8.2.2**, [author manuscript at printed pp. 43–44](https://www.researchgate.net/profile/Walter-Whiteley/publication/239568905_Some_matroids_from_discrete_applied_geometry/links/0f317534f23e15589f000000/Some-matroids-from-discrete-applied-geometry.pdf#page=43). It gives the bases of the generic parallel-drawing matroid on the \(d-1\) copies of each edge: full cardinality \(d|V|-d-1\) and every nonempty copy-subset bounded by \(d\) times its incident vertex count minus \(d+1\). This is the **parallel/direction** matroid, not the generic bar-and-joint distance-rigidity matroid in higher dimension.

An equivalent direct primary route is Whiteley, [*Rigidity and Scene Analysis*, §60.2.2](https://personal.utdallas.edu/~besp/rigid/Whiteley_Chapter.pdf), **Theorem 60.2.3, p. 1348**. Assign \(D-1\) faces to each augmented edge and give every such face its two endpoint incidences. In any incidence subset, \(|I'|-|F'|\) counts exactly the selected faces whose two incidences were both taken; it is bounded by the induced augmented edge-copy count on the selected vertices. Full equality is \(|I|-|F|=(D-1)(E+1)=D|V|-D-1\). For generic face directions the theorem gives distinct points and a realization unique up to translation and dilation. Taking the \(D-1\) mutually independent generic face normals through each edge, the common intersection of their kernels is exactly the line of that realized edge. Eliminating the face offsets gives precisely the parallel velocity constraints relevant here. The subspace of generic normal choices with an independent block on every edge is open, so it can be imposed along with the theorem's genericity.

For the bridge from either theorem to the heat coefficient, let \(W_v=(\bar z_v,u_v)\in\mathbb C^D\), \(K=\operatorname{diag}(1^H,(1/2)^T)\), and \(P_v=KW_v\). Up to the nonzero heat/time scalar and fixed sign, selecting an edge's \(dt_e\) gives the decomposable angular \((D-1)\)-form with kernel the line of \(K(W_i-W_j)=P_i-P_j\). Choosing any nonzero covector basis of that annihilator gives the same row rank and only rescales its exterior wedge. Thus a fibre motion \(v\) in the angular kernel satisfies \(v_i-v_j\parallel(P_i-P_j)\) on each old edge, with \(v_x=v_r=0\), and vice versa. The angular matrix is square by the scalar count.

For the fictitious bar argument, the augmented system requires \(v_x-v_r=\sigma(P_x-P_r)\). Since the terminal separation is nonzero, \(\sigma\) is unique. Subtract the unique translation plus this uniform dilation to pin both terminal velocities. The residual lies in the old pinned kernel, and every old pinned motion gives such an augmented motion. Hence the augmented kernel is exactly the direct sum of the \(D+1\) trivial parallel modes and the old pinned kernel. In particular full parallel rank is equivalent to pinned angular nonvanishing. If the pinned matrix is invertible, the old unpinned system uniquely extends every pair of terminal velocities to a solution; the fictitious edge then really contributes \(D-1\) independent constraints. This avoids assuming independence of the added edge in advance. If the old graph already contained \(xr\), its own pinned \(D-1\)-form is zero, so no augmentation is needed.

The augmented copy count is exactly \(D|V|-D-1\); a basis if sparse cannot require a strict subcollection of the supplied rows. For any formal copy subset, its endpoints form \(S\) and its cardinality is no more than all induced copies on \(S\). Conversely taking all induced copies realizes the largest possible count on that vertex set (discard isolated vertices if necessary; the bound then only strengthens). Hence the induced tests stated above are equivalent to the theorem's arbitrary copy-subset tests. These copies are **not physical parallel propagators**. Two identical bare edges on the same unordered pair have proportional decomposable angular forms independent of their separate positive times (reversal only changes a fixed sign); their wedge is zero. A bare self-loop also has zero displacement. Multigraphs of the bare type can therefore be rejected immediately if they contain either, without mistaking repeated physical edges for independent formal rows. This argument does not cover edges of different kernel types, marked insertions or form components in which the corresponding angular row is altered.

Whiteley's theorem supplies full rank at some real configuration of the rescaled coordinates \(P\). It transfers to **any prescribed distinct complex terminal pair** by an invertible affine map over \(\mathbb C\), carrying the velocity constraints accordingly; this is a rank argument, not an affine invariance assertion about the heat kernel or its integrals. Consequently the pinned angular determinant is a nonzero polynomial after fixing those terminals. Its allowed interior domain \(W\in\mathbb C^H\times\mathbb R^T\) is Zariski dense in \(\mathbb C^D\): \(\bar z\) ranges freely over complex values and a polynomial vanishing for all real \(u\) is identically zero in those variables, one coordinate at a time. The diagonal \(K\) is invertible and fixed, so it preserves density. Therefore the same nonzero-polynomial conclusion holds for the original heat-coordinate slice with the *actual prescribed fixed terminals*, not just for generic terminal positions in a larger complex space.

## Fast deterministic exact flow certificate

Let \(d_v=\deg_w(v)\) in the **augmented** weighted graph and define \(g_v=d_v-2D\). For a vertex set \(S\), set \(\Phi(S)=w(E^+[S])-D|S|\). The undirected double-counting identity gives
\[
2\Phi(S)=\sum_{v\in S}g_v-w(\delta S).
\]
Build one standard cut network with the original vertices plus source and sink. An undirected edge of weight \(w\) is two opposite directed arcs each of capacity \(w\). Put a source-to-\(v\) arc of capacity \(g_v\) if \(g_v>0\) and a \(v\)-to-sink arc of capacity \(-g_v\) if \(g_v<0\). Then the capacity of the source-side cut \(S\) is exactly \(\sum g_v^+-2\Phi(S)\). To avoid singleton/empty sets, loop over each augmented edge \(uv\), temporarily forcing \(u,v\) on the source side by arcs whose capacity is one plus the sum of all finite original capacities. A genuinely violating subset has an edge, so this examines every possible violation; conversely any returned cut forces a subset with at least two vertices. A minimum cut yielding \(\Phi(S)>-D-1\) produces an explicit exact sparse-obstruction witness and integer excess. Otherwise all the mincuts together prove sparsity. This is at most \(|E^+|\) ordinary integer max flows on \(|V|+2\) nodes and \(O(|V|+|E^+|)\) arcs, rather than \(2^{|V|}\) vertex checks (or expanding into edge copies). The supplied Dinic implementation also checks each capacity, conservation, and flow-versus-cut equality exactly with BigInt.

A scalable fresh benchmark grows a positive sparse graph by adding a new length-\(D\) path between two existing vertices, with \(D-1\) new internal vertices. Start from the fictitious terminal edge alone, and ensure the first added path joins its endpoints. For any induced subset containing at least two old vertices, a partially selected new path has at most as many edges as selected new internal vertices; only a fully included path can have one additional edge, then its \(D(D-1)\) copied edges exactly pay for \(D-1\) new vertices. For zero old vertices, \(j\ge2\) selected new vertices contribute at most \(j-1\) path edges; for one old vertex and \(j\ge1\) they contribute at most \(j\). Each case obeys the required count. Deleting the fictitious edge provides a genuine connected scalar graph with terminal-aware passes. For \(D>2\), replace the second edge of the first path by the edge from its first new vertex directly to the second terminal. This is connected and count-balanced, but creates an augmented terminal triangle violating by \(D-2\) copied rows. That is a compact certificate with no ambient coordinates or finite-field assumptions.

## Standalone Node verification

Run `node verify_pinned_parallel_mincut.js` or use the same self-contained code below.

The script compares the flow test with exhaustive vertex subsets on 680 deterministic small tests (53 positive, 249 terminal-edge zeros, 378 sparsity failures). It separately checks actual bare-repeat rejection and fresh positive/negative benchmarks at \((D,|V|,E)=(3,82,120),(5,102,125),(11,122,132)\). Accepted flow counts are 121, 126, 133. Every controlled negative fails its first test with witness \(\{0,1,2\}\) and surplus 1, 3, 9, respectively. This is an exact combinatorial/angular test, never an integrated-survival claim.

```javascript

function flowCut(n, arcs, S, T) {
 const G=Array.from({length:n},()=>[]),original=[];
 function arc(u,v,c){const i=G[u].length,j=G[v].length,e={v,c,r:j};G[u].push(e);G[v].push({v:u,c:0n,r:i});original.push([u,v,c,e]);}
 for(const [u,v,c]of arcs)if(c>0n)arc(u,v,c);
 let value=0n,maxSend=arcs.reduce((a,e)=>a+e[2],0n);
 for(;;){
  const l=Array(n).fill(-1),Q=[S];l[S]=0;
  for(let i=0;i<Q.length;i++)for(const e of G[Q[i]])if(e.c>0n&&l[e.v]<0){l[e.v]=l[Q[i]]+1;Q.push(e.v);}
  if(l[T]<0){
   const R=l.map(x=>x>=0),balance=Array(n).fill(0n);
   let cut=0n;
   for(const [u,v,c,e] of original){
    const f=c-e.c;if(f<0n||f>c)throw Error("flow violates capacity");
    balance[u]-=f;balance[v]+=f;if(R[u]&&!R[v])cut+=c;
   }
   if(cut!==value||balance.some((x,i)=>x!==(i===S?-value:i===T?value:0n)))throw Error("bad max-flow/mincut certificate");
   return {value,reachable:R};
  }
  const next=Array(n).fill(0);
  function send(u,b){
   if(u===T)return b;
   for(;next[u]<G[u].length;next[u]++){
    const e=G[u][next[u]];
    if(e.c<=0n||l[e.v]!==l[u]+1)continue;
    const f=send(e.v,b<e.c?b:e.c);
    if(f>0n){e.c-=f;G[e.v][e.r].c+=f;return f;}
   }
   return 0n;
  }
  for(;;){let f=send(S,maxSend);if(!f)break;value+=f;}
 }
}
function scalarTest(n,D,edges,x,r) {
 D=BigInt(D); let count=BigInt(edges.length);
 if(x===r||n<3||D<2n||edges.some(([i,j])=>i===j))return {status:"input-or-zero"};
 let key=new Set();
 for(let [u,v]of edges){if(u>v)[u,v]=[v,u];const k=u+":"+v;if(key.has(k))return{status:"repeated-bare-edge",witness:[u,v]};key.add(k);}
 const [p,q]=x<r?[x,r]:[r,x];
 if(key.has(p+":"+q))return{status:"terminal-edge",witness:[p,q]};
 if((D-1n)*count!==D*BigInt(n-2))return{status:"not-scalar-count"};
 const aug=[...edges,[x,r]], C=Array(n).fill(0n), wt=D-1n;
 for(const [u,v]of aug){C[u]+=wt;C[v]+=wt;}
 const S=n,T=n+1,arcs=[];
 for(const [u,v]of aug)arcs.push([u,v,wt],[v,u,wt]);
 let base=0n;
 for(let i=0;i<n;i++){let d=C[i]-2n*D;if(d>=0){base+=d;arcs.push([S,i,d]);}else arcs.push([i,T,-d]);}
 const inf=1n+arcs.reduce((s,x)=>s+x[2],0n);
 let tests=0;
 for(const [u,v]of aug){
  const cut=flowCut(n+2,[...arcs,[S,u,inf],[S,v,inf]],S,T);tests++;
  const phi2=base-cut.value;
  if(phi2>-2n*(D+1n)){
   const W=Array.from({length:n},(_,i)=>i).filter(i=>cut.reachable[i]);
   const s=new Set(W),actual2=2n*(wt*BigInt(aug.filter(([a,b])=>s.has(a)&&s.has(b)).length)-D*BigInt(W.length));
   if(actual2!==phi2)throw Error("invalid mincut witness");
   return{status:"sparsity-obstruction",vertices:W,excess:(phi2/2n+D+1n).toString(),tests};
  }
 }
 return{status:"angular-generic",tests};
}
function brute(n,D,edges,x,r){
 if(edges.some(e=>e.includes(x)&&e.includes(r)))return "terminal-edge";
 const aug=[...edges,[x,r]];
 for(let k=1;k<1<<n;k++){
  let v=0;for(let s=k;s;s&=s-1)v++;
  if(v<2)continue;
  const e=aug.filter(([a,b])=>(k>>a&1)&&(k>>b&1)).length;
  if((D-1)*e>D*v-(D+1))return"sparsity-obstruction";
 }
 return"angular-generic";
}
let rng=9871n;
const rnd=m=>{rng=(48271n*rng)%2147483647n;return Number(rng%BigInt(m));};
let tally={};
for(let D=2;D<=8;D++)for(let k=1;k<=3;k++){
 const n=2+(D-1)*k,e=D*k;if(n>15)continue;
 const pairs=[];for(let u=0;u<n;u++)for(let v=u+1;v<n;v++)pairs.push([u,v]);
 for(let t=0;t<40;t++){
  const P=pairs.slice();
  for(let i=P.length-1;i>0;i--){let j=rnd(i+1);[P[i],P[j]]=[P[j],P[i]];}
  const E=P.slice(0,e),a=rnd(n),b=(a+1+rnd(n-1))%n;
  const g=scalarTest(n,D,E,a,b),ref=brute(n,D,E,a,b);
  if(g.status!==ref)throw Error("exhaustive count mismatch");
  tally[ref]=(tally[ref]??0)+1;
 }
}
function joinedPaths(D,k) {
 let E=[], n=2;
 for(let j=0;j<k;j++){
  let a=0,b=1;
  if(j>0){a=rnd(n);b=(a+1+rnd(n-1))%n;}
  let u=a;for(let l=1;l<D;l++){E.push([u,n]);u=n++;}
  E.push([u,b]);
 }
 return {E,n};
}
let fresh=[];
for(const [D,k]of [[3,40],[5,25],[11,12]]){
 const {E,n}=joinedPaths(D,k);
 let good=scalarTest(n,D,E,0,1);
 const bad=E.slice();bad[1]=[2,1];
 let negative=scalarTest(n,D,bad,0,1);
 if(good.status!=="angular-generic"||negative.status!=="sparsity-obstruction")throw Error("path benchmark mismatch");
 fresh.push({D,n,edges:E.length,good,negative});
}
const repeat=scalarTest(4,3,[[0,2],[0,2],[2,1]],0,1);
if(repeat.status!=="repeated-bare-edge")throw Error("bare multiedge guard");
console.log(JSON.stringify({tally,fresh}));

```

Expected final output:

```text
{"tally":{"angular-generic":53,"terminal-edge":249,"sparsity-obstruction":378},"fresh":[{"D":3,"n":82,"edges":120,"good":{"status":"angular-generic","tests":121},"negative":{"status":"sparsity-obstruction","vertices":[0,1,2],"excess":"1","tests":1}},{"D":5,"n":102,"edges":125,"good":{"status":"angular-generic","tests":126},"negative":{"status":"sparsity-obstruction","vertices":[0,1,2],"excess":"3","tests":1}},{"D":11,"n":122,"edges":132,"good":{"status":"angular-generic","tests":133},"negative":{"status":"sparsity-obstruction","vertices":[0,1,2],"excess":"9","tests":1}}]}
```
