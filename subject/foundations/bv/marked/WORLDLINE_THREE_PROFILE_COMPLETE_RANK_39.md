# Parameterized rational residue solver and complete eleven-edge profile

## Exact certificate algorithm (arbitrary n,p,J)
Take l=J−1 and the reduced reachable states from the rational three-group Gaussian system. Form their depth levels d=(a+b+c)/2 and edges given by adding an available pair to a receiving state, excluding the fixed-fixed zero coefficient at b=c=0. All conditions below can be decided by exact integer or rational arithmetic.

1. Enumerate finite exceptional precision ratios. For any pair of distinct states in the same or adjacent level, equate their precision slopes (b+c/u)/(1+a). For nonproportional states the sole possible positive solution is u=−Y/X, X=b(1+a')−b'(1+a), Y=c(1+a')−c'(1+a), when X≠0 and this ratio is positive. Same-depth proportionality would force identity; adjacent-depth proportionality would force a primitive cost 1, impossible for two nonconstant precisions. Constant top cannot coincide with a nonconstant slope. Remove duplicate ratios. At all positive u outside this set, the distinct-precision theorem supplies exact order R automatically.
2. For a listed u=U/V in lowest positive terms, put A=1+a, B=Ub+Vc, D=A+(B/U)t at the receiving state. Each edge is defined by a load pair from {1,t,(V/U)t}. Its deck sign character is the symmetric difference of its endpoint slope labels B/(UA), plus √t tag if the pair contains exactly one variable load. Suppress slope zero. Partition the edges in each adjacent block by this character.
3. For every sector form rational rows indexed by its genuine poles, roots of D+x,D+y for its edges, ignoring constant factors. At a selected pole t₀ the residue vector can be divided by the common nonzero deck-radical value. Each edge column may be rescaled by a fixed nonzero constant equal to its pair multiplicity times its load constant square root, divided by π and the square root of the endpoint precision constant factors. The rational entry is minus the number of D+x and D+y factors vanishing there, times t₀^floor(v/2), with an extra denominator 1+σt₀ only when the endpoint slopes both equal σ. Here v is the count of variable loads in that pair. This follows directly from the explicit Gaussian covariance derivative; at a genuine pole endpoint precisions equal −x,y and are nonzero. Common precision-root singularities cannot add a residue: when D=D_new=0 and x+y=0, the remaining logarithmic bracket is −D'(1/x+1/y)=0; a lone inverse square root is regular on the cover after multiplication by dt, and the t=0 mixed factor also has no residue. Thus the row list accounts for every needed residue, even when same-character edges share supports.
4. Within a sector, an edge's coordinate vector is in its residue row span iff deleting that column lowers rank. This is the projection-kernel criterion; the fixed nonzero column scalings do not change it. Mark all such edges isolated. Test directed closure from terminal and reverse directed closure from initial on this subgraph. If each covers the reachable state count R, the existing graded residue reachability/observability proof certifies exact scalar order R (also over finite algebraic covers). If either fails, return unresolved, not a rank drop. The method deliberately does not try higher monodromy operations or combinations acting beyond isolated edges. For u=1 one may independently apply the merged two-profile theorem instead.

There are at most O(R²) candidate ratios, at most 6R edges, and at most two recorded poles per edge. These are finite parameter-dependent counts, with exact rational arithmetic size dependent on inputs. The certificate stage is sufficient, not claimed complete for every exceptional ratio. The executable below is an implementation for ordinary small safe-integer profile inputs; the mathematical algorithm uses arbitrary exact integers. Block and state labels must be delimited, so states with counts ≥10 cannot collide as strings.

## Complete next profile: n=3,p=4,J=4 (m=11)
Here R=39 and there are 129 edges per ratio. Every positive u≠1 has exact order 39; at u=1 the two variable loads in the normalized Gaussian merge, equivalent to tied-group size J=4 and n+p=7 unit times in the earlier physical profile, of exact order 1+4·7/2=15.

The 51 adjacent precision resonance values are:
1/9, 1/8, 1/6, 1/5, 2/9, 1/4, 2/7, 1/3, 3/8, 2/5, 5/12, 4/9, 1/2, 2/3, 3/4, 4/5, 5/6, 6/7, 8/9, 1, 10/9, 9/8, 7/6, 6/5, 5/4, 4/3, 3/2, 16/9, 2, 13/6, 9/4, 12/5, 5/2, 8/3, 3, 10/3, 7/2, 11/3, 4, 9/2, 5, 16/3, 6, 15/2, 8, 9, 10, 11, 12, 14, 16.

Of the 50 nonmerged ratios, 47 isolate every one of the 129 entries. The other three each isolate 127, and both closures still contain all 39 states:
* u=1/3: omitted arrows (1,3,0)→(0,2,0) and (2,0,2)→(1,0,1).
* u=2: omitted arrows (2,0,4)→(1,0,3) and (3,3,0)→(2,2,0).
* u=3: omitted arrows (1,0,3)→(0,0,2) and (2,2,0)→(1,1,0).
At u=1 the isolated-edge algorithm does not resolve the merged state representation and is not used for that rank. All nonlisted positive u satisfy the earlier generic criterion. This is a second full finite-profile result, not an all-rational rank theorem for larger parameter triples.

Reproducible exact BigInt checker (replace text by console.log standalone):
```javascript
const text = (value) => console.log(JSON.stringify(value));

const n=3,p=4,l=3;
const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a;};
const F=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b;}let g=gcd(a,b);return [a/g,b/g];};
const mul=(x,y)=>F(x[0]*y[0],x[1]*y[1]);
const sub=(x,y)=>F(x[0]*y[1]-x[1]*y[0],x[1]*y[1]);
const div=(x,y)=>F(x[0]*y[1],x[1]*y[0]);
const key=x=>x[0]+"/"+x[1];
const Z=F(0), O=F(1);
const levels=[],states=[];
for(let a=0;a<=l;a++)for(let b=0;b<=n;b++)for(let c=0;c<=p;c++)if((b+c||!a)&&!( (a+b+c)%2)){let x=[a,b,c],d=(a+b+c)/2;(levels[d]??=[]).push(x);states.push(x);}
let Us=new Map();
for(let d=0;d<levels.length;d++)for(let x of levels[d])for(let y of [...levels[d],...(levels[d+1]??[])]){let [a,b,c]=x,[e,f,g]=y,X=b*(1+e)-f*(1+a),Y=c*(1+e)-g*(1+a);if(X&&-Y/X>0){let u=F(-Y,X);Us.set(key(u),u);}}
function rank(A){if(!A.length)return 0; A=A.map(r=>r.slice());let j=0,k=A[0].length;for(let c=0;c<k&&j<A.length;c++){let z=j;while(z<A.length&&!A[z][c][0])z++;if(z===A.length)continue;[A[z],A[j]]=[A[j],A[z]];for(let h=j+1;h<A.length;h++)if(A[h][c][0]){let r=div(A[h][c],A[j][c]);for(let i=c;i<k;i++)A[h][i]=sub(A[h][i],mul(r,A[j][i]));}j++;}return j;}
function audit(u){let [U,V]=u,all=[],iso=[],bad=[],sigdup=0,sectorDef=0;
for(let d=0;d<levels.length-1;d++){let groups=new Map();
for(let S of levels[d]){let [a,b,c]=S,A=1+a,B=U*BigInt(b)+V*BigInt(c),sig0=F(B,U*BigInt(A));
for(let i=0;i<3;i++)for(let j=i;j<3;j++){let T=S.slice();T[i]++;T[j]++;
if(T[0]>l||T[1]>n||T[2]>p||(!B&&j===0))continue;
let sig1=F(U*BigInt(T[1])+V*BigInt(T[2]),U*BigInt(1+T[0])),q0=key(sig0),q1=key(sig1),tag=i===0&&j!==0;
let chars=q0===q1?[]:[q0,q1].filter(q=>q!=="0/1");if(tag)chars.push('t');chars.sort();let chi=chars.join(',');
let edge={S:S.join(','),T:T.join(','),poles:new Map(),var2:i>0,repeated:q0===q1?sig0:null};
for(let x of [i,j]){let K=B+[0n,U,V][x];if(!K)continue;let z=F(-U*BigInt(A+(x===0?1:0)),K),k=key(z);let p=edge.poles.get(k)??[z,0];p[1]++;edge.poles.set(k,p);}
(groups.get(chi)??(groups.set(chi,[]),groups.get(chi))).push(edge);all.push(edge);
}}
for(let [chi,E] of groups){let points=new Map();for(let e of E)for(let [k,[z]] of e.poles)points.set(k,z);
let A=[...points].map(([k,z])=>E.map(e=>{if(!e.poles.has(k))return Z;let v=F(-e.poles.get(k)[1]);if(e.var2)v=mul(v,z);if(e.repeated)v=div(v,sub(O,mul(F(-1),mul(e.repeated,z))));return v;}));
let R=rank(A);if(E.length>1)sigdup++;if(R<E.length)sectorDef++;
for(let i=0;i<E.length;i++){if(rank(A.map(row=>row.filter((_,j)=>j!==i)))<R)iso.push(E[i]);else bad.push([d,E[i].T+'→'+E[i].S,chi]);}
}}
function closure(start,rev=false){let S=new Set([start]);let old=-1;while(old!==S.size){old=S.size;for(let e of iso){let [a,b]=rev?[e.S,e.T]:[e.T,e.S];if(S.has(a))S.add(b);}}return S;}
let f=closure([l,n,p].join(",")),r=closure("0,0,0",true);
return {u:key(u),total:all.length,iso:iso.length,bad,sigdup,sectorDef,reachable:f.size,observable:r.size};}
let results=[...Us.values()].sort((x,y)=>Number(x[0])/Number(x[1])-Number(y[0])/Number(y[1])).map(audit);
text({m:n+p+l+1,n,p,J:l+1,rank:states.length,exceptional:results.length,ratios:results.map(q=>q.u),sectors:results.filter(q=>q.sectorDef&&q.u!=="1/1"),outliers:results.filter(q=>q.u!=="1/1"&&(q.reachable<states.length||q.observable<states.length)).map(({u,iso,reachable,observable})=>({u,iso,reachable,observable})),one:results.filter(q=>q.u==="1/1").map(({u,total,iso,reachable,observable})=>({u,total,iso,reachable,observable})),all:results.filter(q=>q.u!=="1/1"&&!q.sectorDef).length});

```
