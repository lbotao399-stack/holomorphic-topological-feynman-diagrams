const text = (value) => console.log(value);
const A=(n,d=1n)=>{n=BigInt(n);d=BigInt(d);let a=n<0n?-n:n,b=d;while(b){let t=a%b;a=b;b=t}return[n/a,d/a]},S=(x,y)=>A(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),N=x=>[-x[0],x[1]],D=(x,y)=>S(x,N(y)),M=(x,y)=>A(x[0]*y[0],x[1]*y[1]),Q=(x,y)=>A(x[0]*y[1],x[1]*y[0]),P=(x,n)=>A(x[0]**BigInt(n),x[1]**BigInt(n)),sum=x=>x.reduce(S,A(0)),fmt=x=>x.join("/"),eq=(a,b)=>D(a,b)[0]===0n,check=x=>{if(!x)throw Error("exact assertion")},parse=s=>{let [a,b]=s.split("/");if(b)return A(a,b);[a,b=""]=s.split(".");return A(BigInt(a+b),10n**BigInt(b.length))};
const L=parse("0.0026847160533471267774828"),p=(...a)=>a.reduce(M);
function constants(R,marker){
const B=A(2),i=A(1,2),b=D(A(1),R),h=Q(i,b),WB=S(h,Q(A(1),P(b,2)));
const v=p(R,B,WB),a=p(B,sum([A(1),M(R,i),M(P(R,2),WB)]));
const oneMinusI=D(A(1),Q(A(1),S(A(2),M(A(2),R))));
const g1=sum([p(P(R,2),B,h),p(B,S(A(1),R),i),M(A(4),oneMinusI)]);
const g2=sum([p(R,B,h),A(2)]),g3=A(1);
const U=M(P(h,2),sum([M(g1,S(A(4),M(v,B))),M(g2,S(A(4),M(a,B))),M(g3,sum([A(8),M(A(4),a),M(A(4),v)]))]));
const DS=S(M(A(4),S(A(1),R)),M(B,S(a,M(R,v)))),DG=S(M(B,S(g1,M(R,g2))),M(A(4),S(A(1),R)));
const V=marker?M(Q(A(1),M(A(2),P(b,4))),S(M(S(A(1),R),DS),M(R,DG))):M(h,sum([A(4),M(v,B),M(g2,B),A(4)]));
return [U,V]
}
function poly(a,b){const out=Array(a.length+b.length-1).fill(0).map(()=>A(0));a.forEach((u,i)=>b.forEach((v,j)=>out[i+j]=S(out[i+j],M(u,v))));return out}
function cost(R,r,m,k,j1,j2){const [u,v]=constants(R,m),d=m?4:5;
const polys=m?[poly([A(0),S(A(2),R),R],[S(A(1),R)]),poly([A(0),S(A(2),R),R],[A(1),R])]:[[A(1),A(1)],[A(0),A(1),A(1)]];
const int=(v,j)=>sum(v.map((a,i)=>Q(a,A(i+j+1))));const C=M(Q(M(u,v),A(32)),Q(D(P(R,d+k),P(r,d+k)),A(d+k)));
return [M(C,int(polys[0],j1)),M(C,int(polys[1],j2))];}
const cases=[[0,0,"0.000950425","2.8"],[2,2,"0.000005189","500"]];
for(const [k,j,cap,h] of cases){const raw=sum([...cost(parse("33/250"),A(0),false,k,j,j),...cost(parse("65/512"),A(0),true,k,j,j)]);const B=parse(cap),amp=parse(h),margin=D(L,M(B,amp));check(D(B,raw)[0]>0n);check(margin[0]>0n);console.log({k,j,absoluteBound:fmt(B),amplitude:fmt(amp),positiveMargin:fmt(margin)});}
