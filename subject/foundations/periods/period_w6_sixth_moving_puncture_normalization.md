# Sixth physical edge W6: simultaneous moving-puncture normalization

Scope: continue the exact full signed W6 order 02→12→23→03→34→04, before any shortcut changing the physical gauge. This gives a uniform rational-letter construction for the sixth endpoint with the **actual fixed fifth boundary**, and a concrete small puncture set on the pinned nondegenerate slice. The sixth integral is not symbolically evaluated; no nonzero weight-four endpoint or numerical claim is made.

## Graph identity making the completed fifth endpoint constant

Let u=t34, v=t04, keeping the other outside resistances fixed and t01=1. Use the established fields with u-derivatives
a=a₀(v)+c(v)u, b=b₀(v)+d(v)u, g=g₀(v)+d(v)u, h=b−g, j=f−g,
c=h+j, ad=gc+hj.
All coefficients are affine in the single physical edge v. At u=v=0 and x=z=0 the four edges x=02,z=23,u=34,v=04 form a zero-resistance cycle; the Kirchhoff polynomial vanishes identically in the remaining variables y,t, since every spanning tree omits at least one of that cycle's edges. The coefficients defining a₀ and b₀ therefore vanish at v=0, and g₀²= b₀ f₀−a₀ d forces g₀(0)=0. Thus
a₀=a_* v, b₀=b_* v, g₀=g_* v, h=h_* v, h_*=b_*−g_*,
j=j₀+j₁v,
where the starred and subscripted coefficients are functions only of the outside resistances not being integrated now. On the generic domain h_*≠0 define
ξ=g/h, η=j/h, κ=g_*/h_*, η∞=j₁/h_*.
The physical lower endpoint u=0 now has ξ=κ **independently of v**; upper u=∞ is ξ=∞. The sixth transformation is the simple Möbius map
v=j₀/[h_*(η−η∞)].
This is an exact change of coordinates, not replacement of the angular/fifth endpoint by a variable-cutoff result. Any degeneracies of the rational coordinates are handled by the original convergent polynomial period or by positive specialization after generic reduction; no uniform sign of every generic outside coefficient is assumed here.

For the pinned nondegenerate slice all remaining edges one except t06=2, exact tree enumeration gives
a=13v+(13+8v)u,
b=20v+(20+12v)u,
g=18v+(20+12v)u,
h=2v, j=13+6v, c=13+8v, d=20+12v.
Therefore κ=9, η∞=3, and the complete sixth physical range v∈(0,∞) is η∈(3,∞) with reversed orientation. All physical ξ intervals are (9,∞) and do not cross the moving or constant finite punctures below.

## Stable rational alphabet after the entire previous endpoint

The fifth u alphabet proved earlier was {u,a,b,f,g,b+g,b−2g} up to constants. In ξ coordinates the punctures and **physical endpoints** are therefore
**0, −1, −η, −η/(1+η), −1/2, 1, κ, ∞.**
Indeed a=(gc+hj)/d, b=g+h, f=g+j, and g/h=ξ. Logarithms of outside scale factors introduced by rescaling these letters can involve h,j,c,d and a₀,b₀,g₀; after v→η these have only the same affine divisors and the endpoint η∞: d=(h/a_*)[g_*+b_*η], c=h(1+η), and h∝(η−η∞)^-1. The square identities and signed numerator reduction in the earlier fourth/fifth steps already ensure there are no hidden variable-dependent radicals.

For the pair of moving punctures their difference is −η²/(1+η). Their differences with each constant c∈{0,−1,−1/2,1,κ} have possible zeros η=−c or η=−c/(1+c), omitting an identically missing denominator when c=−1. Their poles occur at η=−1 or infinity. Consequently a complete conservative sixth alphabet is
**{0, −1, 1, 1/2, −1/2, −κ, −κ/(1+κ), η∞, ∞}.**
This is a generic affine-letter reduction. On the pinned slice it is {0,−1,1,1/2,−1/2,−9,−9/10,3,∞}, no interior physical letter.

## Exact sixth strategy preserving the previous endpoint coproduct

Start with the real complete fifth endpoint, not the variable-cutoff primitive. In the normalized ξ-line its endpoint is always I(κ;letters;∞), defined by common limits of the genuine absolutely convergent combination; the actual forest numerator supplies rational prefactors via the previously verified endpoint operations. For example the **actual G₃,g indecomposable channel** already isolated at v=1 transports as the same fixed-boundary kernel with weight-two input Li₂(−ξ²/[(1+η)ξ+η]) and measure dlog ξ. Its conjugate b-kernel and the remaining signed channels are handled with the same puncture family. The actual coefficients are not replaced by a constant or by their values at v=1.

Apply the standard total differential of an iterated integral with moving letters: omitting each interior letter in turn multiplies the shorter integral by dlog of the ratio of the two neighboring differences (tangential common limits for repeats). The fixed ξ endpoints κ,∞ are included in these differences, so this operation transports the entire endpoint coproduct, not just the leading variable symbol. Every dlog is a rational sum of simple η letters from the finite set above. Therefore each weight-≤3 fifth endpoint function is constructive hyperlog data in η, anchored at e.g. η=19/2 (v=1, the independently tested fifth slice). Multiply by dv/dη and its rational signed coefficients. Reduce higher η poles by integration by parts and append only simple-pole letters. This gives a finite rational/hyperlog endpoint procedure of length at most four for the six-variable slice; common limits at η=3 and ∞ are evaluated after assembling terms. Positivity and fixed-outside polynomial comparison give convergence of the assembled physical slice, not permission to separate divergent endpoint pieces.

To prove a surviving highest weight-sixth symbol one must compute the actual rational η simple residues and coproduct boundary terms of the **complete** fifth expressions. The known nonzero fifth fixed endpoint projection at η=19/2 is not such a proof. No sixth signed coefficients, complete endpoint value, or top-weight claim are made here.

Exact pinned table replay (standalone JavaScript set text=console.log):
```javascript
const E=[[0,1],[0,2],[0,3],[0,4],[0,5],[0,6],[1,2],[2,3],[3,4],[4,5],[5,6],[6,1]],v=[1,2,3,4,5,6],N=E.map(([a,b])=>v.map(x=>Number(a===x)-Number(b===x))),edges=E.map((_,i)=>i);
function trees(){let C=[];for(let m=0;m<4096;m++){let d=Array.from({length:7},(_,j)=>j),cnt=0,root=j=>d[j]===j?j:root(d[j]);for(let j=0;j<12;j++)if(m>>j&1){let [a,b]=E[j],p=root(a),q=root(b);if(p!==q)d[q]=p,cnt++;else {cnt=-10;break;}}if(cnt===6)C.push(m);}return C;}
const vars=[1,6,7,2,8,3];let U=Array(64).fill(0);
for(let m of trees()){let k=vars.reduce((s,e,i)=>s+(!(m>>e&1)?2**i:0),0);U[k]+=m>>5&1?1:2;}
const h=i=>Array.from({length:2},(_,j)=>Array.from({length:2},(_,k)=>U[i+16*j+32*k]));let a=h(8),b=h(10),c=h(12),d=h(14),f=h(9),g=f.map((r,i)=>r.map((x,j)=>(x+b[i][j]-c[i][j])/2));
text({a,b,c,d,f,g,h:b.map((a,i)=>a.map((x,j)=>x-g[i][j])),j:f.map((a,i)=>a.map((x,j)=>x-g[i][j]))});
```

