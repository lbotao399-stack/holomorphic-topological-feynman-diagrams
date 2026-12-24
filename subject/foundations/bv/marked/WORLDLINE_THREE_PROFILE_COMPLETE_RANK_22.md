# Uniform exact residue certificate for the nine-edge three-group profile

Scope: n=2,p=4,J=3 (l=2, m=9), mark one t-edge, all real fixed u>0. This certificate proves **order 22 for every u≠1, and order 10 at u=1**. It does not cover other profiles or claim any numerical arithmetic. At u=1 the two fixed groups merge, and the previously proved two-profile order is 1+3·6/2=10.

The state depths have sizes 1,5,9,6,1 and the adjacent blocks have 60 edges in total. To detect every exception to the generic proof, check pairs within a depth and across adjacent depths for equal nonconstant precision slopes (b+c/u)/(1+a). Each nonproportional equality yields a single rational candidate u=−Y/X where X=b(1+a')−b'(1+a), Y=c(1+a')−c'(1+a). Proportional equality is impossible for distinct states in a single level or in adjacent levels (the latter have coprime odd total type costs and no nonconstant type has cost one). Enumerate only positive rational values. The result is 24 values:
1/6, 1/5, 1/4, 1/3, 1/2, 2/3, 3/4, 5/6, 1, 5/4, 4/3, 3/2, 2, 9/4, 5/2, 3, 7/2, 4, 5, 6, 8, 9, 11, 12.
At every other u all precision roots in an adjacent block are distinct, which is sufficient by the general theorem. This exception enumeration is only about state precision roots, not every physical threshold resonance.

## Uniform rational sector matrix

On each adjacent block, group edges by the symmetric difference of the endpoint precision sign labels, with an extra t tag for a fixed-variable mixed pair. Let D=(1+a)(1+σt), and likewise for D_new, and use the raw sign system. At a genuine pole z of D+x or D+y the logarithmic derivative bracket has residue minus the number of these two factors vanishing there. The endpoint D,D_new are nonzero. Thus for each sector, each pole row can be divided by the common radical value at that pole. Each edge column may also be divided by its nonzero constant pair multiplicity times √[u^(−number of u-load additions)/((1+a)(1+a_new))]/π; column scaling cannot change whether a given coordinate vector is in the row span. The resulting matrix entries are exact rational:
−multiplicity_of_pole × z^floor(v/2), divided by 1+σz only if both endpoint slopes equal σ; v is the number of variable-load additions in that pair.
Indeed an equal endpoint slope cancels its sign bit but leaves an ordinary factor 1+σt in the denominator, and the raw load numerator contributes either 1, √t or t. Additional candidate roots from precision factors yield no residue: a single root is at worst inverse square root and becomes regular after pullback; if both vanish together then x+y=0 and the logarithmic bracket vanishes, canceling the ordinary simple-pole candidate. At t=0 the mixed coefficient behaves at worst t^(-1/2), hence no residue after pullback. These checks justify the finite pole lists used in the checker.

The elementary matrix for a column e can be isolated by linear combination of the projected residue rows iff the row span contains its coordinate line, equivalently rank(M)>rank(M with column e deleted). The checker computes these ranks by exact BigInt fraction arithmetic, then tests directed closure from bottom and reverse closure from top using only isolated edges. If both closures contain all states, the already-proved filtration argument gives full scalar minimal order. It suffices to keep isolated edges, even if a larger set of residue operations would give more.

Results: at 22 of the 24 values above (all except 1 and 3), all 60 edges isolate and both closures contain 22 states. At u=3, 58 isolate and both closures still contain 22 states (the earlier hand certificate identifies the two proportional edges). At u=1 the test does not certify 22 and is not needed; the exact merged order is 10. Thus remainder of u>0, including all irrational values, is covered by the generic criterion, proving the stated uniform result for this one profile.

Exact reproducible ECMAScript checker (output text can be replaced by console.log):
```javascript
const text = (value) => console.log(JSON.stringify(value));

const n=2,p=4,l=2;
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
let edge={S:S.join(''),T:T.join(''),poles:new Map(),var2:i>0,repeated:q0===q1?sig0:null};
for(let x of [i,j]){let K=B+[0n,U,V][x];if(!K)continue;let z=F(-U*BigInt(A+(x===0?1:0)),K),k=key(z);let p=edge.poles.get(k)??[z,0];p[1]++;edge.poles.set(k,p);}
(groups.get(chi)??(groups.set(chi,[]),groups.get(chi))).push(edge);all.push(edge);
}}
for(let [chi,E] of groups){let points=new Map();for(let e of E)for(let [k,[z]] of e.poles)points.set(k,z);
let A=[...points].map(([k,z])=>E.map(e=>{if(!e.poles.has(k))return Z;let v=F(-e.poles.get(k)[1]);if(e.var2)v=mul(v,z);if(e.repeated)v=div(v,sub(O,mul(F(-1),mul(e.repeated,z))));return v;}));
let R=rank(A);if(E.length>1)sigdup++;if(R<E.length)sectorDef++;
for(let i=0;i<E.length;i++){if(rank(A.map(row=>row.filter((_,j)=>j!==i)))<R)iso.push(E[i]);else bad.push([d,E[i].T+'→'+E[i].S,chi]);}
}}
function closure(start,rev=false){let S=new Set([start]);let old=-1;while(old!==S.size){old=S.size;for(let e of iso){let [a,b]=rev?[e.S,e.T]:[e.T,e.S];if(S.has(a))S.add(b);}}return S;}
let f=closure("224"),r=closure("000",true);
return {u:key(u),total:all.length,iso:iso.length,bad,sigdup,sectorDef,reachable:f.size,observable:r.size};}
let results=[...Us.values()].sort((x,y)=>Number(x[0])/Number(x[1])-Number(y[0])/Number(y[1])).map(audit);
text(results.map(({u,total,iso,sigdup,sectorDef,reachable,observable})=>({u,total,iso,sigdup,sectorDef,reachable,observable})));

```
