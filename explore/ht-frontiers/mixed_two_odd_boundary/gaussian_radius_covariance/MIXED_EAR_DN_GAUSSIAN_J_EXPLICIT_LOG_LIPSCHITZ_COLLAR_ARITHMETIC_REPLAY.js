
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
const Q=(n,d=1n)=>{n=BigInt(n);d=BigInt(d);let k=gcd(n,d);return [n/k,d/k]};
const add=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]), sub=(a,b)=>add(a,[-b[0],b[1]]);
const mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>Q(a[0]*b[1],a[1]*b[0]);
const pow=(a,n)=>Q(a[0]**BigInt(n),a[1]**BigInt(n));
const lt=(a,b)=>a[0]*b[1]<b[0]*a[1], o=Q(1),z=Q(0);
function baseLog(x){
 let t=div(sub(x,o),add(x,o)),a=Q(0);
 for(let k=0;k<12;k++)a=add(a,div(mul(Q(2),pow(t,2*k+1)),Q(2*k+1)));
 let tail=div(mul(Q(2),pow(t,25)),mul(Q(25),sub(o,pow(t,2))));
 return [a,add(a,tail)];
}
function Log(x){
 let n=0;while(!lt(x,Q(2))){x=div(x,Q(2));n++;}
 let [l,h]=baseLog(x),[L,H]=baseLog(Q(2));
 return [add(l,mul(Q(n),L)),add(h,mul(Q(n),H))];
}
function slope(s0,cap,positiveLog){
 const s=div(o,s0),[l,u]=Log(s0),err=mul(s,add(Q(205000),mul(Q(3500),u)));
 if(positiveLog ? !lt(err,cap) : !lt(add(cap,err),mul(Q(818,1000),l)))throw Error("slope sign");
}
slope(Q(100000000,2900),Q(1218,1000),false); // s=2.9e-5
slope(Q(100000000,2400),Q(2579,1000),false);
slope(Q(10000000,12),Q(326,1000),true);
slope(Q(1000000,6),Q(1687,1000),true);
const s=Q(13,100000),L=Log(div(o,s))[1],
 V=add(add(mul(mul(Q(828,1000),s),L),mul(Q(1761,1000),s)),mul(pow(s,2),add(Q(102500),mul(Q(1750),add(L,Q(1,2))))));
if(!lt(V,Q(3211,1000000))||!lt(V,Q(3396,1000000)))throw Error("value negative collar");
console.log("four slope guards and value collar PASS", Number(V[0]*1000000000000n/V[1])/1e12);
