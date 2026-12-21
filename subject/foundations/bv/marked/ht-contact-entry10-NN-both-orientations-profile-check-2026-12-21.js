const A=(n,d=1n)=>{n=BigInt(n);d=BigInt(d);let a=n<0n?-n:n,b=d;while(b){let t=a%b;a=b;b=t}return[n/a,d/a]},S=(x,y)=>A(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),N=x=>[-x[0],x[1]],D=(x,y)=>S(x,N(y)),M=(x,y)=>A(x[0]*y[0],x[1]*y[1]),Q=(x,y)=>A(x[0]*y[1],x[1]*y[0]),P=(x,n)=>A(x[0]**BigInt(n),x[1]**BigInt(n)),sum=x=>x.reduce(S,A(0)),fmt=x=>x.join("/"),eq=(a,b)=>D(a,b)[0]===0n,check=x=>{if(!x)throw Error("exact assertion")},parse=s=>{let [a,b]=s.split("/");if(b)return A(a,b);[a,b=""]=s.split(".");return A(BigInt(a+b),10n**BigInt(b.length))};
const L=parse("0.0026847160533471267774828"),Nlo=parse("6575436943850257363/10000000000000000000000"),E=parse("0.00001700832822806356"),X=D(D(L,Nlo),E);
const ub=[A(7185716600106419n,10n**20n),A(2008230229482376221n,10n**20n)],vb=A(360811622755924251n,10n**20n);
const rawU=A(2015415946082482640n,10n**20n),rawV=A(1002900120780558562n,10n**20n);
const m=(u,v)=>D(X,Q(S(M(ub[1],u),M(vb,v)),A(2)));
const t=[["u.constant / v.monotone",m(A(0),A(1))],["u.TV=.02 / v.monotone",m(A(1,50),A(1))],["both.TV=.16",m(A(16,100),A(16,100))],["raw NN ±.08",D(L,M(A(2,25),S(rawU,rawV)))]];
for(const [name,q] of t){check(q[0]>0n);console.log([name,fmt(q),Number(q[0])/Number(q[1])]);}
console.log(["X",fmt(X)]);
