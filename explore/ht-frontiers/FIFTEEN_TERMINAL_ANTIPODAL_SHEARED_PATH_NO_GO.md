# Exact N15 three-group no-go extends over t∈[1,2]

Use the same physical odd antipodal height tree, normalized moment map and three-group route of [the restricted-path interval certificate](FIFTEEN_TERMINAL_ANTIPODAL_RESTRICTED_PATH_NO_GO.md): group shapes (1/2,1,11/2), slopes x(13−2t), x(t−1), −x. The new certified domain is the sheared band
1≤t≤2,   38/100+(12/100)(t−1) ≤ x ≤ 43/100+(12/100)(t−1).
The weighted slope sum is exactly zero. At each fixed t in this domain the cubic moment has opposite signs at the two x-boundaries and has strictly negative x derivative throughout the band. The fifth moment is strictly negative throughout the certified band (in particular on its unique cubic tune). The t=1 section [0.38,0.43] is inside the prior certified [0.33,0.43], so uniqueness identifies the old and new root there. The combined two certificates give a unique continuous branch within the selected bands through 0≤t≤2, without any conclusion about other roots outside them.

The cube verification is performed in (t,Y), x=0.38+0.12(t−1)+0.05Y, 0≤Y≤1. The interval evaluator computes x intervals with this affine map; its second dual entry is still the partial derivative with respect to x, not the full t derivative. The initial grid has 128 t boundary cells and 128×8 interior boxes. Using the fixed outward 2^-72 dyadic evaluator from the preceding note, exact receipt:
* boundary visits 128; positive lower margin >1/1000 and negative upper margin <−1/1000;
* interior visits 1300; 69 boxes refined once into four; 1231 leaves; no root-excluded leaves, hence every leaf passed direct K₅ negativity;
* global upper bounds K₃_x<−1/10 and K₅<−1/100000; depth 1, fail 0.
The corresponding readable outward diagnostics were approximately 0.00142424859, −0.00759285924, −0.54640480961, −0.00058533077, respectively; only the exact rational comparisons were used. A separately attempted next t=2→3 band did not pass within its fixed 5000-box cap; it supplies no conclusion and is not part of this checker.

For actual distinct pins, on compact t∈[1/128,2] the group gaps stay positive. Split the two middle paths symmetrically and the eight last-group paths in four opposite pairs, holding the negative direct pin centered. Uniform continuity preserves the K₃ boundary crossings, x monotonicity on the selected bands, and nonzero K₅ on the roots, for sufficiently small fixed rational splitting. The odd physical ℓ and direct chord remain nonzero. Thus the simple-pole/no-leading-log conclusion extends to an actual distinct physical family for this larger bounded path, not all N15 shapes.

## Standalone driver

Run after the dyadic evaluator of [the restricted-path interval certificate](FIFTEEN_TERMINAL_ANTIPODAL_RESTRICTED_PATH_NO_GO.md) and before, or instead of, its previous rectangle driver. No floating arithmetic is required for decisions. A separate cold replay matched the 1231 accepted leaves and all exact margin comparisons.
```js

function sl(X,n,j){let d=X[1]-X[0];return [X[0]+fd(BigInt(j)*d,BigInt(n)),X[0]+cd(BigInt(j+1)*d,BigInt(n))];}
const max=(a,b)=>a>b?a:b,min=(a,b)=>a<b?a:b;
function segment(t0,L,C,W){
 let visits=0,checkedL=0,splits=0,cleared=0,rootBoxes=0,maxDepth=0,failed=[],marginL=100n*S,marginR=-100n*S,Uder=-100n*S,Uk5=-100n*S;
 let T0=[BigInt(t0)*S,BigInt(t0+1)*S];
 function getX(T,Y){return add(add(L,mul(C,sub(T,rat(t0)))),mul(W,Y));}
 function bounds(T,d){
  if(++checkedL>2000)throw "boundary cap";
  let A=data(T,getX(T,Z),3)[0][0],B=data(T,getX(T,O),3)[0][0];
  if(A[0]>0n&&B[1]<0n){marginL=min(marginL,A[0]);marginR=max(marginR,B[1]);return;}
  if(d>=3){failed.push(["end",show(T),show(A),show(B)]);return;}
  bounds(sl(T,2,0),d+1);bounds(sl(T,2,1),d+1);
 }
 for(let i=0;i<128;i++)bounds(sl(T0,128,i),0);
 function cert(T,Y,d){
  if(++visits>5000)throw "cube cap";
  maxDepth=Math.max(maxDepth,d);let K=data(T,getX(T,Y),5);
  let kd=K[0][1][1]<0n;
  if(kd&&(K[0][0][0]>0n||K[0][0][1]<0n)){cleared++;Uder=max(Uder,K[0][1][1]);return;}
  if(kd&&K[1][0][1]<0n){rootBoxes++;Uk5=max(Uk5,K[1][0][1]);Uder=max(Uder,K[0][1][1]);return;}
  if(d>=3){failed.push(["cell",show(T),show(Y),show(K[0][1]),show(K[1][0])]);return;}
  splits++;for(let i=0;i<2;i++)for(let j=0;j<2;j++)cert(sl(T,2,i),sl(Y,2,j),d+1);
 }
 for(let i=0;i<128;i++)for(let j=0;j<8;j++)cert(sl(T0,128,i),sl([0n,S],8,j),0);
 const receipt={t0,visits,cleared,rootBoxes,splits,maxDepth,checkedL,failed,exact:[marginL>rat(1,1000)[1],marginR<rat(-1,1000)[0],Uder<rat(-1,10)[0],Uk5<rat(-1,100000)[0]],bounds:[marginL,marginR,Uder,Uk5].map(x=>Number(x)/Number(S))}; console.log(JSON.stringify(receipt)); if (failed.length || !receipt.exact.every(Boolean) || visits!==1300 || splits!==69 || rootBoxes!==1231 || cleared!==0 || checkedL!==128 || maxDepth!==1) throw Error('exact cover mismatch');
}
segment(1,rat(38,100),rat(12,100),rat(5,100));


```
