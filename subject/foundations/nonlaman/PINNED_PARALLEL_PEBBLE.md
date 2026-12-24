# Exact pinned angular rank by a pebble game

This is a rank implementation of the two-terminal generic angular criterion in [PINNED_PARALLEL_RIGIDITY.md](PINNED_PARALLEL_RIGIDITY.md), complementary to the decision algorithm in [PINNED_PARALLEL_MINCUT.md](PINNED_PARALLEL_MINCUT.md). It uses Lee and Streinu, [Pebble game algorithms and sparse graphs](https://doi.org/10.1016/j.disc.2007.07.104), with the formal terminal bar contracted. The standalone [replay](pinned_parallel_pebble.js) runs with Node.js. This computes the generic angular matrix rank; it does not decide integrated nonvanishing.

Put \(D\) free pebbles at every vertex and orient each accepted copy away from the endpoint whose pebble it consumes. For a candidate \(uv\), collect \(D+2\) free pebbles on its two endpoints by repeatedly searching from both along directed edge copies. When an outside free pebble is found, reverse the path from the donor back to its root endpoint; the free pebble transfers to that endpoint. If the required total is reached, spend one endpoint pebble and insert the oriented edge. Otherwise take the union of vertices reachable from \(u,v\) in the failed search. It has no outgoing accepted edge, and its only free pebbles are at \(u,v\), at most \(D+1\). The invariant
\[
|E_{\rm acc}[S]|+\operatorname{out}_{\rm acc}(S)+\operatorname{free}(S)=D|S|
\]
makes the reached set tight (it cannot be overfull by previous acceptance). Thus adding the candidate violates sparsity there, and that set is a checkable certificate. Conversely if collection succeeds, any set containing both ends has at least \(D+2\) free pebbles just before insertion, so the new edge cannot make it overfull. This proof addresses formal copies one at a time and permits arbitrary input order.

Insert the \(D-1\) fictitious terminal-edge copies first (they are independent), then the old formal copies. Continue after any rejected copy. By matroid greedy maximality, accepted count equals rank in the augmented restriction. Hence
\[
r_{\rm pinned} = r_{\rm parallel}(E_{\rm copies}\cup F_{\rm terminal})-(D-1).
\]
Equivalently this computes the rank in the terminal-copy contraction. To see the identity without just naming a matroid: the augmented nullspace decomposes as \(D+1\) trivial motions plus the original pinned angular kernel, for any original edge set; subtracting \(D-1\) converts its ambient rank on \(D(m+2)\) coordinates to the pinned rank on \(Dm\) columns. This rank statement is for the generic parallel-constraint matrix. If the old graph is not at scalar degree there need not be a scalar determinant to classify, and physical repeated naked propagators remain immediately zero rather than extra independent output rows.

There are \(O(Dn)\) copied rows on a scalar-tight-sized input. The straightforward search costs \(O(n+Dn)\) per pebble and uses at most \(D+2\) pulls per copy. Thus it is \(O(n^2)\) at fixed dimension, with \(O(Dn)\) storage. The preceding mincut approach is independently exact, does not expand formal copies, and gives full directed-flow/cut certificates. The two implementations have different tradeoffs; no claim of optimal worst-case complexity is needed.

### Fresh rank benchmark

The replay below agrees with the exhaustive subset count on the same 680 small fixtures (53 accepted, 378 sparse-obstruction failures and 249 immediate old-terminal-edge zeros, which are skipped before rank testing). It tests **1,002 vertices** in each of form dimensions 3, 5 and 11, with 1,500, 1,250 and 1,100 bare edges. Positive pinned ranks are exactly 3,000, 5,000, 11,000. Replacing the one edge (rewiring the second edge to create a tight triangle obstruction) gives rank 2,999, 4,997, 10,991, so the defects have nullities exactly 1, 3, 9, not just inferred nontrivial kernels. Each first failed copy reports the induced tight set \(\{0,1,2\}\) with respectively 5,9,21 accepted copies already inside. The benchmarks are computational size certificates and not claims about evaluated amplitudes.

```javascript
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

function pebbleRank(n,D,E,x,r) {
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
 for(let k=0;k<D-1;k++)if(!insert(x,r))throw Error("fake edge not independent");
 for(const [u,v] of E)for(let k=0;k<D-1;k++)insert(u,v);
 if(p.some((v,i)=>v+out[i].size!==D))throw Error("pebble conservation");
 return {genericPinnedRank:dir.length-(D-1),ambientPinnedColumns:D*(n-2),rejected,moves,searched,first};
}

let cross={positive:0,negative:0,terminal:0};
for(let D=2;D<=8;D++)for(let k=1;k<=3;k++){
 const n=2+(D-1)*k,e=D*k;if(n>15)continue;
 const pairs=[];for(let u=0;u<n;u++)for(let v=u+1;v<n;v++)pairs.push([u,v]);
 for(let t=0;t<40;t++){
  const P=pairs.slice();for(let i=P.length-1;i>0;i--){let j=rnd(i+1);[P[i],P[j]]=[P[j],P[i]];}
  const E=P.slice(0,e),a=rnd(n),b=(a+1+rnd(n-1))%n;
  const ref=brute(n,D,E,a,b);
  if(ref==="terminal-edge"){cross.terminal++;continue;}
  const rank=pebbleRank(n,D,E,a,b);
  if((rank.rejected===0)!==(ref==="angular-generic"))throw Error("pebble/exhaustive mismatch");
  if(rank.rejected===0)cross.positive++;else cross.negative++;
 }
}
let scale=[];
for(const [D,k]of [[3,500],[5,250],[11,100]]){
 const {E,n}=joinedPaths(D,k);
 const good=pebbleRank(n,D,E,0,1);
 const bad=E.slice();bad[1]=[2,1];
 const negative=pebbleRank(n,D,bad,0,1);
 if(good.genericPinnedRank!==D*(n-2)||negative.rejected!==D-2)throw Error("large clone benchmark mismatch");
 scale.push({D,n,edges:E.length,good,negative});
}
console.log(JSON.stringify({cross,scale}));

```

### Minimal obstruction certificate: the minimal blocking set and fundamental circuit

The reached set \(R\) on a failed pebble gather is in fact the **unique smallest tight induced set containing the two proposed endpoints**, not just some defect witness. At failure \(R\) has no outgoing accepted edge and all its free pebbles sit on the endpoints; sparsity and its count show that these endpoints hold exactly \(D+1\) free pebbles. In any other tight set \(S\) containing both endpoints the invariant also says \(\mathrm{free}(S)+\mathrm{out}(S)=D+1\); the same endpoint pebbles exhaust the entire allowance, so \(\mathrm{out}(S)=0\). Thus the reachable set from the endpoints cannot leave any such \(S\). Since \(R\) itself is tight, it is their intersection. The accepted formal copies induced on \(R\), with the rejected copy added, form the fundamental circuit: any newly overfull subset must contain the candidate endpoints and was previously tight, hence contains \(R\); deleting any old copy within \(R\) removes every possible new overfull set. This is an exact minimal dependency certificate and gives location/copy indices if the replay is extended to retain them. It still concerns the angular parallel matroid, rather than a period relation after Gaussian and Schwinger integration.
