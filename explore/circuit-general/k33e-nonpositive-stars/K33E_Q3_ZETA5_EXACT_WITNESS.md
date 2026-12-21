# Explicit repository-only q=3 K3,3+e certificate of the ζ(5) coefficient

Sources, read from branch research/ht-kernel-frontiers-20261220 of lbotao399-stack/holomorphic-topological-feynman-diagrams:
* explore/circuit-general/k33e-nonpositive-stars/README.md and verify.py: exact positive star-to-triangle and parallel reductions, convergent source/reduced edge labels, and exact planar-dual exponent map.
* papers/I_circuits/sections/periods.tex lines 1342–1344: exact analytic seed prism periods in edge order (01,02,12,34,35,45,03,14,25); its relation-tables subsection describes exact rational elimination with convergent identities and wheel/series-parallel boundary values. This packet uses the published-in-repo seeds, not numerical PSLQ, and does not independently rederive those analytic boundary calculations.

Use K3,3+e with edge order (01,03,13,23,04,05,14,15,24,25), pole q=3, and scalar convention ∫ t^α U^(-q) d log t in a positive projective edge chart. Three exact positive graph periods are:
* A: α=(2,1,1,1,2,2,1,1,2,2), gives 1/6+(5/3)ζ(3)−(5/3)ζ(5).
* B: α=(2,1,1,1,2,2,2,2,1,1), gives (5/3)ζ(3)−(5/3)ζ(5).
* C: α=(2,1,1,1,2,1,1,2,2,2), gives −1/6+(1/2)ζ(3).

For all three, eliminate vertex 3. Incident arms each carry power 1, so k=q−(1+1+1)=0 and there is just one positive transformed term. Triangle powers prior to parallel reduction are (2,2,2); the preexisting edge 01 has d=2; the merged edge power is 2+2−3=1 and the rational beta factor B(3−2,3−2)=1. Thus reduced K5−e powers in order (01,02,12,04,05,14,15,24,25) are (1,2,2) concatenated with the last six original powers. Dualize by complement and α→3−α, including the exact vertex relabelings shown in the replay. Prism powers are respectively (1,1,2,1,1,2,1,1,2), (1,1,2,1,1,2,2,1,1), (1,1,2,1,2,1,1,1,2), matching the analytical seed rows above.

The graph B alone is a positive absolutely convergent period with a nonzero formal ζ(5) coefficient −5/3. All ten powers are positive and sum to 15; the exhaustive strict margin min_S(Σ_{e∈S} α_e−3h(S)) over all 1022 nonempty proper subsets is exactly 1 for each original (13 minimizing subsets for B, 16 for A,C). The reduced graphs and prism duals also have margin 1. Positive cotree denominator and positive numerator imply strictly positive integral on any nonempty compact positive projective box. The exact direct algebraic combination isolates the zeta value:
ζ(5)=2A+2C−(13/5)B.
Indeed A−B=1/6 and C=−1/6+ζ(3)/2. The rational coefficient matrix in the three formal channels has determinant 5/36, so this isolation does not rely on assuming numerical independence. The displayed combination is signed: for example after factoring the same projective denominator and B monomial, both positive monomial ratios A/B and C/B tend to zero when t24,t25 tend to zero with the others fixed, so it is not a positive integrand by pointwise summation. Its numerical positivity follows from ζ(5)>0, not monotonicity of the signed graph representation. No irrationality, approximation rate, or positive rational-integral family is established.

Independent tiny exact JavaScript graph replay below (uses only subset counts, graph relabeling, and integer margins; analytic prism values are imported from the exact source rows). It verifies the full dual tree-complement match (75 trees on each side), all three exponent maps, and their strict convergence margins:
```javascript
const text = (value) => console.log(JSON.stringify(value));

const G=[[0,1],[0,3],[1,3],[2,3],[0,4],[0,5],[1,4],[1,5],[2,4],[2,5]],
 E=[[0,1],[0,2],[1,2],...G.slice(4)],
 P=[[0,1],[0,2],[1,2],[3,4],[3,5],[4,5],[0,3],[1,4],[2,5]],
 dual=[6,7,8,0,3,1,4,2,5];
const rows=[
{a:[2,1,1,1,2,2,1,1,2,2],g:[1,1,2,1,1,2,1,1,2],p:[2,0,1]},
{a:[2,1,1,1,2,2,2,2,1,1],g:[1,1,2,1,1,2,2,1,1],p:[0,1,2]},
{a:[2,1,1,1,2,1,1,2,2,2],g:[1,1,2,1,2,1,1,1,2],p:[2,0,1]}
];
function audit(F,a){let out=Infinity,k=0;for(let mask=1;mask<(1<<F.length)-1;mask++){let r=[0,1,2,3,4,5],h=0,s=0;const root=x=>{while(r[x]!==x)x=r[x];return x};for(let j=0;j<F.length;j++)if(mask>>j&1){let [x,y]=F[j].map(root);if(x===y)h++;else r[x]=y;s+=a[j];}if(s-3*h<out){out=s-3*h;k=1}else if(s-3*h===out)k++}return {margin:out,minimizers:k};}
function trees(F){let v=new Set(F.flat()).size,out=[];for(let mask=1;mask<(1<<F.length);mask++){let r=[0,1,2,3,4,5],k=0,h=0;const root=x=>{while(r[x]!==x)x=r[x];return x};for(let j=0;j<F.length;j++)if(mask>>j&1){k++;let [x,y]=F[j].map(root);if(x===y)h++;else r[x]=y;}if(k===v-1&&!h)out.push(mask);}return out;}
const full=(1<<E.length)-1, Et=trees(E),Pt=trees(P);const dualMap=Et.every(mask=>Pt.includes(dual.reduce((a,j,i)=>a+(mask>>i&1?0:1<<j),0)));
const ans=rows.map(({a,g,p})=>{const b=[1,2,2,...a.slice(4)], ekey=x=>x.slice().sort((a,b)=>a-b).join(",");
let m=new Map(E.map((xy,i)=>[ekey(xy.map(x=>x<3?p[x]:x)),3-g[dual[i]]]));
return {a,original:audit(G,a),reduced:audit(E,b),prism:audit(P,g),map:E.every((xy,i)=>m.get(ekey(xy))===b[i]),sum:a.reduce((x,y)=>x+y,0)};});
text({dualMap,Et:Et.length,Pt:Pt.length,ans});

```
