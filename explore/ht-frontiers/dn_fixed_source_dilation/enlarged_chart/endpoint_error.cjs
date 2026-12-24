'use strict';
const G=(x,y)=>y?G(y,x%y):x<0n?-x:x;
function R(a,b=1n){a=BigInt(a);b=BigInt(b);let g=G(a,b)*(b<0n?-1n:1n);return[a/g,b/g];}
const A=(a,b)=>R(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),M=(a,b)=>R(a[0]*b[0],a[1]*b[1]),N=a=>R(-a[0],a[1]),D=(a,b)=>M(a,R(b[1],b[0])),S=(a,b)=>A(a,N(b)),P=(a,k)=>R(a[0]**BigInt(k),a[1]**BigInt(k)),L=(a,b)=>a[0]*b[1]<b[0]*a[1],a0=R(0),a1=R(1),sum=x=>x.reduce(A,a0);
const Fc=n=>{let p=1n;for(let j=2;j<=n;j++)p*=BigInt(j);return p;};
const Cn=(n,k)=>Fc(n)/(Fc(k)*Fc(n-k)),Cat=j=>Cn(2*j,j)/BigInt(j+1),CA=j=>R(4n*Cat(j)+Cat(j+1),5n*4n**BigInt(j));
const Gs=[R(1),R(3,8),R(11,20),R(7,5),R(5)],Ws=[R(1),R(4,5),R(4,3),R(24,7),R(108,7)],Qs=[1,2,5,27,201],ix=[0,1,1,2,2],major=[R(35),R(136),R(328)];
function expL(z,n=100){let s=a1,a=a1;for(let i=1;i<=n;i++){a=M(a,D(z,R(i)));s=A(s,a);}return s;}
let row=[0,0,0,0,1];
for(let r=0;r<=4;r++){
 for(let j=0;j<=r;j++)if(L(R(Fc(2*r)*Cn(r,j)),R(Fc(r)**2n*Fc(2*r-j),Fc(j)**2n*Fc(r-j)**2n)))throw Error('Gamma moments');
 if(BigInt(Qs[r])**2n<Fc(2*r)||r>0&&!L(D(P(R(r),r),expL(R(r),32)),Gs[r]))throw Error('Laplace derivative');
 const n=row.length-1;
 for(let i=0;i<=n;i++){const b=sum(row.slice(0,i+1).map((x,k)=>R(BigInt(x)*Cn(i,k),Cn(n,k))));if(L(Ws[r],b)||L(b,N(Ws[r])))throw Error('radial Bernstein');}
 const y=Array(row.length+1).fill(0);row.forEach((x,k)=>{y[k]+=(k-r)*x;y[k+1]-=k*x});row=y;
}
const U=Array.from({length:5},(_,k)=>sum(Gs.slice(0,k+1).map((g,j)=>M(R(Cn(k,j)),M(g,Ws[k-j])))));
let cov=[a0,a0,a0];for(let k=0;k<=4;k++)cov[ix[k]]=A(cov[ix[k]],M(R(Cn(4,k)*BigInt(Qs[k])),U[4-k]));
if(cov.some((v,i)=>!L(v,major[i]))||!L(CA(30),R(6,1000))||!L(CA(51),R(24,10000))||L(R(3,10),CA(1)))throw Error('Catalan or shape cap');
const z=R(96),u=R(1,65536),r=R(1,1024),den=R(1152n*180n**4n),geom=R(6);
const c=R(3,25),base=R(576),radialTailBound=D(M(R(200,48),A(D(R(577),c),P(D(a1,c),2))),expL(M(c,base)));
function run(t){
 const a=A(a1,P(t,2)),q=D(M(R(2),t),a),p=P(q,2),j0=D(a1,S(a1,p)),
 p4=n=>A(major[0],A(M(major[1],R(n+1)),M(major[2],R((n+1)**2)))),
 gsum=f=>{const y=[f(0),f(2),f(4)];return D(A(M(R(7,10),y[0]),M(R(3,10),sum([M(y[0],j0),M(S(y[1],y[0]),M(p,P(j0,2))),M(A(S(y[2],M(R(2),y[1])),y[0]),M(P(p,2),P(j0,3)))]))),a);},
 integ=k=>D(a1,M(k,expL(M(k,z)))),rate=P(S(a1,t),2);
 if(!L(A(gsum(()=>a1),D(gsum(p4),den)),R(2))||L(M(z,t),R(58))||!L(R(3,25),rate))throw Error('domain bounds');
 const sim=D(M(geom,gsum(p4)),den),count=D(M(geom,M(CA(51),M(P(q,102),j0))),a),
 late=M(geom,A(M(R(6,1000),integ(rate)),integ(A(rate,D(t,R(4)))))),
 early=M(geom,A(R(2,1n<<24n),M(R(2,3),P(u,3)))),
 head=M(R(1046,3),M(P(t,3),P(r,3))),
 radialTail=R(1,10n**20n);
 if(!L(radialTailBound,radialTail))throw Error('radial tail');
 return [sim,count,late,early,head,radialTail];
}
const each=[run(R(400,617)),run(R(8,13))],total=sum(each.flat()),cap=R(11,1000000);
if(!L(total,cap))throw Error('insufficient pad cap');
const f=x=>Number(x[0]*10n**18n/x[1])/1e18;console.log(JSON.stringify({each:each.map(y=>y.map(f)),total:f(total),cap:f(cap)}));