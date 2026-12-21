const A=(n,d=1n)=>{n=BigInt(n);d=BigInt(d);let a=n<0n?-n:n,b=d;while(b){let t=a%b;a=b;b=t}return[n/a,d/a]},S=(x,y)=>A(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),N=x=>[-x[0],x[1]],D=(x,y)=>S(x,N(y)),M=(x,y)=>A(x[0]*y[0],x[1]*y[1]),Q=(x,y)=>A(x[0]*y[1],x[1]*y[0]),P=(x,n)=>A(x[0]**BigInt(n),x[1]**BigInt(n)),sum=x=>x.reduce(S,A(0)),fmt=x=>x.join("/"),eq=(a,b)=>D(a,b)[0]===0n,check=x=>{if(!x)throw Error("exact assertion")},parse=s=>{let [a,b]=s.split("/");if(b)return A(a,b);[a,b=""]=s.split(".");return A(BigInt(a+b),10n**BigInt(b.length))};
const L=parse("0.0026847160533471267774828"),B=parse("0.000005189");
for(const [name,d,a,h] of [["relative Legendre angular correlation",27,parse("0.192451"),2688],["axis-t quadrupole",15,parse("0.2582"),2000]]){
check(D(M(A(d),P(a,2)),A(1))[0]>0n);
const margin=D(L,M(A(h),M(B,a)));check(margin[0]>0n);console.log({name,factor:fmt(a),height:h,margin:fmt(margin)});
}