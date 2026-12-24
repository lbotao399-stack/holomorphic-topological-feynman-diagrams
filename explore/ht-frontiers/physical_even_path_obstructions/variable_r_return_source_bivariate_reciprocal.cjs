const p=DATA.P, B=DATA.basis, pairs=DATA.diffs;
const norm=x=>((x%p)+p)%p;
function pow(a,n){if(n<0)return pow(pow(a,p-2),-n);let r=1;while(n){if(n%2)r=r*a%p;a=a*a%p;n=Math.floor(n/2)}return r;}
const inv=x=>{if(!x)throw "zero denominator";return pow(x,p-2)};
const frac=Array.from({length:8},(_,i)=>inv(Array.from({length:i},(_,j)=>j+1).reduce((a,b)=>a*b,1)));
function choose(x,k){let a=1;for(let i=0;i<k;i++)a=a*norm(x-i)%p;return a*frac[k]%p;}
function value(f,x){let a=0;for(let i=f.length-1;i>=0;i--)a=(a*x+f[i])%p;return a;}
function interp(ys,shift=0){
 let r=[],prod=[1];
 for(let j=0;j<ys.length;j++){
  const x=j+shift,t=norm(ys[j]-value(r,x))*inv(value(prod,x))%p;
  r.push(0);for(let i=0;i<prod.length;i++)r[i]=norm(r[i]+t*prod[i]);
  prod.push(0);for(let i=prod.length-1;i>=0;i--)prod[i]=norm((i?prod[i-1]:0)-x*prod[i]);
 }
 while(r.length&&!r.at(-1))r.pop();return r;
}
function resultant(A,B){
 let N=14,M=Array.from({length:N},(_,i)=>Array.from({length:N},(_,j)=>{let k=7-j+i%7, f=i<7?A:B;return k>=0&&k<=7?f[k]||0:0;})),d=1;
 for(let i=0;i<N;i++){
  let j=i;while(j<N&&!M[j][i])j++;if(j===N)return 0;
  if(i!==j){[M[i],M[j]]=[M[j],M[i]];d=norm(-d)}
  const v=M[i][i],iv=inv(v);d=d*v%p;
  for(let j=i+1;j<N;j++){const w=M[j][i]*iv%p;for(let k=i;k<N;k++)M[j][k]=norm(M[j][k]-w*M[i][k]);}
 }
 return d;
}
const idx=B.findIndex(([i,j])=>i===0&&j===7);
const lead=pairs.map(x=>x[idx]*frac[7]%p);
function xiPolys(r){
 const coeffs=pairs.map(d=>interp(Array.from({length:8},(_,x)=>B.reduce((s,[i,j],k)=>(s+d[k]*choose(r-1,i)%p*choose(x,j))%p,0))));
 if(coeffs.some((c,i)=>(c[7]||0)!==lead[i]))throw "xi leading coefficient varies";
 return coeffs;
}
function trim(v){while(v.length&&!v.at(-1))v.pop();return v;}
function gcd(a,b){while(b.length){let r=a.slice(),di=inv(b.at(-1));while(r.length>=b.length){let j=r.length-b.length,c=r.at(-1)*di%p;for(let k=0;k<b.length;k++)r[j+k]=norm(r[j+k]-c*b[k]);trim(r)}a=b;b=r}return a;}
const squarefree=f=>f.length>1&&gcd(f,trim(f.slice(1).map((x,i)=>x*(i+1)%p))).length===1;
const X=interp(Array.from({length:50},(_,r)=>resultant(...xiPolys(r))));
let roots=null;
if(X.length){
 for(const r of [50,51,64,9680,p-1])if(value(X,r)!==resultant(...xiPolys(r)))throw "reciprocal resultant heldout disagrees";
 roots=[];for(let r=0;r<p;r++)if(value(X,r)===0)roots.push(r);
}
console.log(JSON.stringify({p,leadXi7:lead,xiProjectiveInfinityEliminated:lead.some(a=>a!==0),actualBothDegree7:lead.every(a=>a!==0),reciprocalResultant:X,reciprocalFieldRoots:roots,reciprocalSquareFree:squarefree(X),sourceResultantSquareFree:squarefree(DATA.resPoly)}));
