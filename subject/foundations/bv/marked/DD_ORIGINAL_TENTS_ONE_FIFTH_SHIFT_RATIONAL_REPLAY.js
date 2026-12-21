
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


const A=[3863n,4490n,5098n,5688n,6259n,6813n,7351n,7872n,8377n,8867n,9343n,9805n,10253n,10687n,11109n,11518n,11915n,12301n,12675n,13038n,13390n,13732n,14064n,14387n,14700n,15003n,15298n,15585n,15862n,16132n,16394n,16649n,16896n,17136n,17369n,17595n,17815n,18028n,18236n,18437n,18633n,18824n,19009n,19189n,19364n,19534n,19700n,19861n,20017n,20170n,20318n,20462n,20603n,20740n,20873n,21003n,21129n,21253n,21373n,21490n];
let out=[];
for(let k=0;k<2;k++)for(let j=6;j<(k===0?65:48);j++){
 let E=mul(Q(24n,25n),Q(A[j+1-6]*128n,1000000n*BigInt(j+1))), M=eff(Q(BigInt(j),128n),k);
 let R=sub(E,M);if(!lt(Q(7n,50000n),R))throw Error("shift slab gap "+k+","+j);out.push(Number(R[0])/Number(R[1]));
}
const ME=mul(Q(5n,24n),add(Q(1n,3n),Q(111n,1600n))),lam=Q(24n,25n);
for(let k=0;k<2;k++){
 const d0=Q(3n,64n),inv=Q(k===0?7991n:7668n,1000000n);
 const narrow=sub(mul(Q(17n,40n),sub(mul(lam,Q(262n,10000n)),mul(Q(2n),inv))),mul(mul(mul(lam,Q(3n,4n)),ME),d0));
 if(!lt(Q(1n,70000n),narrow))throw Error("initial width shifted gap "+k);
 const broad=sub(Q(k===0?940n:1738n,1000000n),mul(Q(18n,296n),Q(k===0?10979n:20273n,1000000n)));
 if(!lt(Q(1n,70000n),mul(mul(lam,Q(5n,48n)),broad)))throw Error("broad shift gap "+k);
}
if(!lt(Q(1n,70000n),mul(Q(5n,48n),Q(7n,50000n))))throw Error("middle physical gap");
console.log(Math.min(...out));
