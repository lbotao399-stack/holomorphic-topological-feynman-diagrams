
const g=(a,b)=>{while(b){let r=a%b;a=b;b=r;}return a<0n?-a:a;};
const Q=(a,b=1n)=>{let z=g(a,b);return[a/z,b/z];};
const add=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]);
const sub=(a,b)=>add(a,[-b[0],b[1]]);
const mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]);
const div=(a,b)=>Q(a[0]*b[1],a[1]*b[0]);
const lt=(a,b)=>a[0]*b[1]<b[0]*a[1];
const P=(a,k)=>Q(a[0]**k,a[1]**k);
const cuts=[Q(5n,4n),Q(3n,2n),Q(2n),Q(3n)];
const beta=[Q(7991n,1000000n),Q(7668n,1000000n)];
const tail0=[[3324n,2068n,937n,293n],[2761n,1726n,786n,247n]];
const tail=tail0.map(xs=>xs.map(x=>add(Q(x,1000000n),Q(1n,2048n))));
const H=(d,v)=>{
 let r=div(d,v),a2=div(Q(1n),mul(Q(4n),P(r,2n)));
 let den=add(add(add(Q(1n),a2),mul(Q(1n,2n),P(a2,2n))),mul(Q(1n,6n),P(a2,3n)));
 return add(add(sub(Q(1n),mul(Q(3000n,1773n),r)),P(r,2n)),div(mul(Q(5n,34n),r),den));
};
function eff(d,k){
 let h=cuts.map(x=>H(d,x)),v=Q(0n);
 h=h.map(x=>{let hi=lt(Q(1n),x)?Q(1n):x;if(lt(hi,v))hi=v;v=hi;return hi;});
 let y=mul(h[0],beta[k]);h.push(Q(1n));
 for(let j=0;j<4;j++)y=add(y,mul(sub(h[j+1],h[j]),tail[k][j]));
 return mul(y,Q(42552n,5000n)); // two mixed copies times (12/5)*sqrt(pi) ceiling
}

const A=[9343n,10253n,11109n,11915n,12675n,13390n,14064n,14700n,15298n,15862n,16394n,16896n,17369n,17815n,18236n,18633n,19009n,19364n,19700n,20017n,20318n,20603n,20873n,21129n,21373n];
const strict=[];
for(let k=0;k<2;k++)for(let j=k===0?11:8;j<=(k===0?31:22);j++){
 let E=Q(A[j+1-8]*64n,1000000n*BigInt(j+1)), M=eff(Q(BigInt(j),64n),k);
 if(!lt(add(M,Q(1n,1000n)),E))throw Error("intermediate lack of strict gap: "+k+","+j);
 let r=sub(E,M);strict.push(Number(r[0])/Number(r[1]));
}
console.log([A.map(String),Math.min(...strict)]);