# Unsplit W6 third Brown step: full signed weight-two cancellation, global weight at most nine

Scope: actual frozen positive W6 coefficient in direct width-three order 02→12→23→03→…, with mark 01 fixed and full signed six-factor numerator F from the [six-factor proof and second endpoint](period_w6_unsplit_second_endpoint_and_third_alphabet.md). The first three integrations over (0,∞) admit a rational-and-logarithm expression over the outside field: the potential weight-two words from the third integration can be removed **globally** by a rational primitive. This sharpens the proven weight bound on the final MZV representation from 10 to 9; it identifies neither a particular MZV nor a nonzero weight-nine component.

## Star support and exact coefficient of the one-log second stage

Write x=t02, y=t12, z=t23. These are **all three physical edges incident to vertex 2**. Every monomial of each of the six actual factors is the complement of a spanning tree (the queried edges were included in the corresponding nonzero incidence determinant). A spanning tree must keep at least one of x,y,z. Hence each factor has total degree at most two in x,y,z and F² has **total degree at most 24** in those three variables. This bound applies to the signed polynomial itself, before taking any coefficient or logarithmic residue.

Write U=A+xB with A=A₀(z)+A₁(z)y and B=B₀(z)+B₁ y. There is no xyz monomial by the same star argument, so B₁ depends only on the outside resistances and is independent of z. A₀,A₁,B₀ are affine in z. By the Dodgson identity Δ=A₁B₀−A₀B₁=Ψ² with Ψ affine in z (orientation sign immaterial after squaring). B₁ is positive on the outside positive domain: deletion of x and y still connects vertex2 through z and admits a spanning tree. Write F²=Σ_(n=0)^10 x^n E_n(y,z). The normalized first integral is exactly
f₁(y,z) = Σ_(n=0)^10 k_n E_n(y,z)/[A(y,z)^(13−n) B(y,z)^(n+1)],
where k_n=(r/11)n!(12−n)!/13!, with r=t04 outside. It has only the two affine y poles and is O(y^-4) at infinity. Consequently the complete second integrated endpoint is
f₂(z)=R(z)+L(z) log K(z),
where R,L are rational over the outside field and K=B₀ A₁/(B₁ A₀). The coefficient L can be computed as **minus the y-residue at the B pole** y₀=−B₀/B₁ (residues sum to zero). This alternate pole choice is crucial: B₁ is z-independent and it eliminates any apparent extra pole at a root of A₁.

## No finite z residue of the actual L; exact third reduction

Shift u=y+B₀(z)/B₁, an affine substitution in y,z. Then B=B₁u and A=−Δ/B₁ + A₁u. Write E_n(y,z)=Σ_j u^j E_(n,j)(z), where **deg_z E_(n,j)≤24−n−j** by the total star-support bound. Taking the coefficient of u^-1 in the n-th term chooses j≤n, with other factors proportional to
E_(n,j)(z) A₁(z)^(n−j) / Δ(z)^(13−j).
Binomial factors and powers of B₁ are outside constants. The numerator degree is at most 24−2j, whereas the denominator degree is 26−2j if Ψ is nonconstant. Its only possible finite pole is the unique zero z* of Ψ, and its decay at infinity is O(z^-2). So its Laurent expansion about z* has **no (z−z*)^-1 term**. The result holds term by term in n,j, not by an untested cancellation between determinant terms or different log letters. If Ψ is a nonzero constant, the summand is polynomial and trivially residue-free. Degenerate outside specializations are taken by the continued expression from the ordinary positive generic case.

Therefore L=V' for a rational function V, constructively obtained by integrating the partial powers (and polynomial part if Ψ constant). The actual third endpoint is
∫ f₂(z) dz = [V(z) log K(z)] + ∫ [R(z)−V(z) K'(z)/K(z)] dz.
The last integrand is rational. Combined endpoint limits at 0 and ∞, as always taken for the full density, yield rational terms and ordinary logs only; the nonconstant Ψ case even has V=O(1/z) chosen by its one-pole Laurent expansion. Thus the first three integrations increase weight at most once, at the second log. Brown's direct unramified vertex-width-three order applies to this same rational unsplit period; the remaining **eight** integrations add at most eight in the filtration, giving **MZV weight ≤9**. This is a sharper weight bound, not a purity claim. It does not rely on applying the bare primitive scalar wheel's weight theorem to the numerator.

## Exact signed fixture coefficient audit

At all outside resistances one except t06=2, Δ=(50+84z)², B₁=84, A₁=52+84z. Set W=84z+50 and U=84y+84z+103. Then A=[−W²+(W+2)U]/84 and B=U. The checker substitutes these directly into all six signed forest factors with integer coefficient scaling, squares their product, and extracts the would-be W^-1 coefficient from the shifted B-residue for each n independently. The shifted F has 195 nonzero signed terms, its square 1188, and all eleven candidate residue contributions vanish exactly. This independently tests the physical numerator data, and the general proof is the star-support argument above rather than the numerical specialization. The earlier second endpoint has a proven nonzero log coefficient, so the weight drop is specifically the absence of a subsequent weight-two word.

Exact integer fixture replay (set text=console.log in standalone JS):
```javascript

const gg=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a};
const F=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b;}let g=gg(a,b);return [a/g,b/g]};
const Z=F(0),O=F(1),B=(x,y)=>x[0]*y[1]<y[0]*x[1],add=(x,y)=>F(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),sub=(x,y)=>F(x[0]*y[1]-y[0]*x[1],x[1]*y[1]),mul=(x,y)=>F(x[0]*y[0],x[1]*y[1]),div=(x,y)=>F(x[0]*y[1],x[1]*y[0]),pow=(x,n)=>F(x[0]**BigInt(n),x[1]**BigInt(n));

const E=[[0,1],[0,2],[0,3],[0,4],[0,5],[0,6],[1,2],[2,3],[3,4],[4,5],[5,6],[6,1]];
const C=Array.from({length:6},(_,i)=>E.map((_,j)=>j===6+i||j===i?1:j===(i+1)%6?-1:0)); // spokes rows from hub around rim and back
const sp=[-16,1,2,3,5,3,2],sm=[-1,0,0,0,1,0,0];
const t=E.map((_,j)=>F(j===5?2:1)); // t06=2, others fixed 1 except x=t02
function det(M){let d=O;for(let i=0;i<M.length;i++){let j=i;while(j<M.length&&!M[j][i][0])j++;if(j===M.length)return Z;if(j!==i){[M[j],M[i]]=[M[i],M[j]];d=mul(d,F(-1));}let q=M[i][i];d=mul(d,q);for(let j=i+1;j<M.length;j++)if(M[j][i][0]){let q1=div(M[j][i],q);for(let k=i+1;k<M.length;k++)M[j][k]=sub(M[j][k],mul(q1,M[i][k]));}}return d;}
function U(x){t[1]=x;return det(C.map(a=>C.map(b=>t.reduce((s,r,k)=>add(s,mul(r,F(a[k]*b[k]))),Z))));}
let AA=U(Z),BB=sub(U(O),AA);
function R(x){t[1]=x;let G=Array.from({length:6},()=>Array(8).fill(Z));
for(let j=0;j<E.length;j++){let [a,b]=E[j],d=div(O,t[j]);for(let[u,l]of [[a,1],[b,-1]])if(u)for(let[v,k]of [[a,1],[b,-1]])if(v)G[u-1][v-1]=add(G[u-1][v-1],mul(d,F(l*k)));}
for(let i=0;i<6;i++){G[i][6]=F(sp[i+1]);G[i][7]=F(sm[i+1]);}
for(let i=0;i<6;i++){let q=G[i][i];for(let k=i;k<8;k++)G[i][k]=div(G[i][k],q);for(let j=0;j<6;j++)if(j!==i){let a=G[j][i];for(let k=i;k<8;k++)G[j][k]=sub(G[j][k],mul(a,G[i][k]));}}
let P=[[Z,Z],...G.map(a=>a.slice(6))], Y=E.map(([i,j],k)=>[0,1].map(s=>div(sub(P[i][s],P[j][s]),t[k])));
return det([0,1].flatMap(s=>C.map(r=>[...r.slice(1).map((c,j)=>mul(F(c),Y[j+1][s])),s?F(r[3]):Z])));
}
function val(th){let x=div(mul(AA,th),mul(BB,sub(O,th)));return div(R(x),sub(O,th));}

const vv=[1,2,3,4,5,6],vvs=E.map(([a,b])=>vv.map(x=>Number(x===a)-Number(x===b))), SP=sp.slice(1),SM=sm.slice(1), idx=E.map((_,j)=>j);
const choose=(A,n)=>n?A.flatMap((a,j)=>choose(A.slice(j+1),n-1).map(B=>[a,...B])):[[]];
function idet(A){let z=0;function d(j,m,p,s){if(j===A.length){z+=p*s;return;}for(let k=0;k<A.length;k++)if(!(m>>k&1)&&A[j][k]){let n=0;for(let q=k+1;q<A.length;q++)n+=m>>q&1;d(j+1,m|(1<<k),p*A[j][k],n%2?-s:s);}}d(0,0,1,1);return z;}

const pairs=[[6,1],[7,2],[10,4],[11,5],[8,9]], b=(n,k)=>{if(k<0||k>n)return 0n;let a=1n;for(let j=1;j<=k;j++)a=a*BigInt(n+1-j)/BigInt(j);return a;};
const facts=[1n];for(let j=1;j<=50;j++)facts.push(facts.at(-1)*BigInt(j));
const key=(x,u,w)=>4096*x+64*u+w;
function addM(R,k,v){if(v)R.set(k,(R.get(k)??0n)+v);}
const Y=[[0,1,0,-53n],[0,1,1,-1n],[1,1,0,1n]].map(([u,_,w,v])=>[u,w,v]), ZS=[[0,0,-50n],[0,1,1n]];
function forest(ef,Q){let R=new Map(),n=6-ef.length;
for(let S of choose(idx.filter(x=>!ef.includes(x)),n)){
 let V=S.map(j=>vvs[j]),a=idet([...V,...ef.map(j=>vvs[j])]);if(!a)continue;let B=a*idet([...V,...Q]);if(!B)continue;
 let T=idx.filter(j=>!S.includes(j)&&!ef.includes(j)),x=Number(T.includes(1)),py=Number(T.includes(6)),pz=Number(T.includes(7)),w=BigInt(B)*(T.includes(5)?2n:1n)*84n**BigInt(2-py-pz);
 for(let [u,y,b] of py?Y:[[0,0,1n]])for(let [_,z,c] of pz?ZS:[[0,0,1n]])addM(R,key(x,u,y+z),w*b*c); }
return [...R].filter(([,z])=>z);}
function mulZ(A,B){let M0=new Map();for(let[k,a]of A)for(let[j,b]of B)addM(M0,j+k,a*b);return [...M0].filter(([,z])=>z);}
let F0=[...pairs.map(ef=>forest(ef,[SP,SM])),forest([3],[SP])].reduce(mulZ),F2=mulZ(F0,F0),tab=new Map(F2),summands=[];
for(let n=0;n<=10;n++){let v=0n;
 for(let j=0;j<=n;j++){let k=n-j,h=25-2*j;
  for(let t=0;t<=k;t++)if(h>=t)v+=b(12-j,n-j)*b(k,t)*2n**BigInt(k-t)*(tab.get(key(n,j,h-t))??0n);
 }
 summands.push(v);
}
let residue=Z;for(let n=0;n<=10;n++)residue=add(residue,F((n%2?-1n:1n)*facts[n]*facts[12-n]*summands[n],11n*facts[13]*84n**BigInt(13+n)));
text({F0:F0.length,F2:F2.length,res:residue.join('/'),summands:summands.map(String)});

```
