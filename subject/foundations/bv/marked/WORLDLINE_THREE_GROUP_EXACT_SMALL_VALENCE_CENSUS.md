# Exhaustive small-valence audit of rational three-group crossings

Scope: the three-group marked parallel worldline mass from [the three-group theorem](WORLDLINE_PARALLEL_THREE_HEAT_GROUPS.md), odd m≤9, n,p≥1,J≥1 and fixed real u>0. Cases n=0 or p=0 belong to the already classified two-time family. Swapping the two fixed groups and rescaling all times by u sends (n,p,u,t,x) to (p,n,1/u,t/u,ux), so it suffices to audit u≥1.

For each profile form all (a,b,c) with 0≤a≤n, 0≤b≤p, a+b>0, 1≤c≤J. Every u≥1 at which two nonproportional triples can have equal r is a positive rational root of (ac'−a'c)u=b'c−bc'. Enumerate these pairwise exact ratios and u=1. At each deduplicated u, group triples by exact rational r=(a+b/u)/c, retain minimum D=a+b+c, and group their coefficients by c mod 2 and the squarefree part of u^b c^(D−2)r^(−c). Add rational values with sign from c mod 4. This is exact, since real/imaginary parts and distinct positive square-root classes cannot cancel against one another.

Audit table: m, profiles, resonant profile/slices, all slice knots, coincident knots, nonproportional coincident knots, multiple minimal types, leading cancellations.
3, 1, 1, 2, 1, 1, 1, 0
5, 6, 16, 97, 34, 31, 19, 0
7, 15, 97, 1334, 360, 258, 101, 0
9, 28, 392, 10241, 2353, 1309, 356, 1

Unique leading cancellation (up to the fixed-group exchange) is n=p=3,J=3,u=9,r=1/3 at minimal D=4, types (0,3,1),(1,0,3); its mirror is u=1/9,r=3. The analytic coefficient calculation in the preceding note establishes nonzero next term 135√3 i z²log z/(512π²) in the u=9 chart. Thus every finite candidate knot in this family survives for odd m≤9 (generic cases follow from the general generic theorem, exceptional cases from this exact enumeration and the one next-order calculation). This is not a proof for higher valence.

Exact reproducible ECMAScript auditor (source of the table, replace final text call by console.log in a standalone runtime):
```javascript

const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a}, G=(a,b)=>{while(b)[a,b]=[b,a%b];return a};
const choose=(n,r)=>{let z=1n;for(let j=1;j<=r;j++)z=z*BigInt(n+1-j)/BigInt(j);return z};
const factor=n=>{let x=[];for(let p=2;p*p<=n;p++){let k=0;while(n%p===0){n/=p;k++;}if(k)x.push([p,k]);}if(n>1)x.push([n,1]);return x};
const add=(m,key,a,b)=>{let [c,d]=m.get(key)??[0n,1n];let N=a*d+b*c,D=b*d,F=G(N<0n?-N:N,D);m.set(key,[N/F,D/F]);};
let H={}, examples=[], modes={};
for(let m=3;m<=9;m+=2){const st=H[m]={profiles:0,exceptionalSlices:0,allKnots:0,collidingKnots:0,nonProportionalKnots:0,mixedMinimalKnots:0,cancel:0};
for(let n=1;n<=m-2;n++)for(let p=1;p<=m-1-n;p++){
let l=m-1-n-p;st.profiles++;let S=[];
for(let a=0;a<=n;a++)for(let b=0;b<=p;b++)if(a+b)for(let c=1;c<=l+1;c++)S.push([a,b,c]);
const U=new Map();U.set("1/1",[1,1]);
for(let i=0;i<S.length;i++)for(let j=i+1;j<S.length;j++){
let [a,b,c]=S[i],[A,B,C]=S[j];let D=a*C-A*c,E=B*c-b*C;if(D<0){D=-D;E=-E;}if(D>0&&E>=D){let g=gcd(E,D);U.set((E/g)+"/"+(D/g),[E/g,D/g]);}}
st.exceptionalSlices+=U.size;
for(let [u,v] of U.values()){
let R=new Map();for(let [a,b,c] of S){let P=u*a+v*b,Q=u*c,g=gcd(P,Q),key=(P/g)+"/"+(Q/g);if(!R.has(key))R.set(key,[]);R.get(key).push([a,b,c]);}
st.allKnots+=R.size;
for(let [r,E] of R.entries()){
if(E.length<2)continue;st.collidingKnots++;let p0=E[0];if(E.some(e=>e[0]*p0[2]!==p0[0]*e[2]||e[1]*p0[2]!==p0[1]*e[2]))st.nonProportionalKnots++;
let D=Math.min(...E.map(([a,b,c])=>a+b+c));let M=E.filter(([a,b,c])=>a+b+c===D);
if(M.length<2)continue;st.mixedMinimalKnots++;
let sums=new Map(),[x,y]=r.split("/").map(Number);
for(let [a,b,c] of M){let V={};for(let [z,e] of [[u,b],[v,-b],[c,D-2],[x,-c],[y,c]])for(let [p,k] of factor(z))V[p]=(V[p]??0)+e*k;
let N=choose(l,c-1)*choose(n,a)*choose(p,b)*(c%4<2?1n:-1n),Den=1n,K=[];
for(let p in V){let j=Math.floor(V[p]/2);if(V[p]-2*j)K.push(p);if(j>=0)N*=BigInt(p)**BigInt(j);else Den*=BigInt(p)**BigInt(-j);}
add(sums,(c%2)+":"+K.join(","),N,Den);
}
if([...sums.values()].every(([x])=>x===0n)){st.cancel++;examples.push({n,p,l,u,v,r,D,M});}
}
}
}}
text({H,examples});

```

The audit was independently replayed with the identical exact table and the single reported exception.

## Noncancellation at fixed ratios 2 and 3 for any odd valence

Set U=u in {2,3}, and write the reduced rational U r=P/Q. Every representation has c=Qh and solves U a+b=Ph. At fixed h there is exactly one cheapest choice: a_h=min(n,floor(Ph/U)), b_h=Ph−Ua_h, provided b_h≤p and the c bound holds. All other feasible a give larger D=a+b+c. Even across nonfeasible intermediate h, the unfiltered optimal cost D_h=(P+Q)h−(U−1)a_h increases by at least P+Q−(U−1)ceil(P/U). For U=2 this is always positive; for U=3 it is positive except when P=Q=1. In that special case r=1/3, h=1 is feasible and has D=2 (p≥1), whereas h≥2 gives D≥4. Therefore every actual knot has a unique lowest type and its leading branch cannot cancel; reciprocal exchange includes u=1/2 and u=1/3. No implication about other rational ratios follows.
