// Rigorous negativity on rho in [1/2,3/2] via dyadic xi cover.
const S=10n**18n,M=20,R0=32,R=31,cover=[[0,8],[1,8],[2,8],[3,8],[2,7],[3,7],[4,7],[5,7],[6,7],[7,7],[4,6],[5,6],[6,6],[7,6],[8,6],[9,6],[10,6],[11,6],[12,6],[13,6],[7,5],[8,5],[9,5],[10,5],[11,5],[12,5],[13,5],[14,5],[15,5],[16,5],[17,5],[18,5],[19,5],[20,5],[21,5],[22,5],[23,5],[24,5],[25,5],[26,5],[27,5],[28,5],[29,5],[30,5],[31,5]];
const abs=x=>x<0n?-x:x,ceil=(a,b)=>(a+b-1n)/b;
const floor=(a,b)=>a>=0n?a/b:-ceil(-a,b);
const out=(n,d)=>[floor(n*S,d),-floor(-n*S,d)];
const q=(u,v)=>9*u*u+60*u*v+400*v*v;
const E=[];
for(let u=0;u<=8*R0;u++)for(let v=-2*R0;v<=2*R0;v++)
 if(u!==v&&(u>0||v>0)&&q(u,v)<=400*R0*R0)
 E.push([q(u+1,v+1),q(u,v+1),q(u-1,v-1),q(u,v-1),q(u,v),u-v].map(BigInt));
let tick=0;
for(const [i,d] of cover){const step=2**(8-d);if(i*step!==tick)throw Error("coverage");tick+=step;}
if(tick!==256)throw Error("coverage end");
function cell(i,d){
 const gd=9n*2n**BigInt(d),na=4n*2n**BigInt(d)+32n*BigInt(i),nb=na+32n, nc=na+nb,dc=2n*gd; // xi endpoints and midpoint
 const La=400n*gd,Lc=400n*dc;
 let u0=0n,l1=0n,u1=0n,Pp=0n,P=0n;
 for(let m=1;m<=M;m++){
  const mm=BigInt(m),j=mm*mm,w=[j,j,j,j,(mm-1n)**2n,(mm+1n)**2n];
  for(const [A,B,C,D,Z,V] of E){
   const es=[A,B,C,D,Z,Z],ll=es.map((q,i)=>q*gd+400n*w[i]*na),hh=es.map((q,i)=>q*gd+400n*w[i]*nb);
   const cc=es.map((q,i)=>q*dc+400n*w[i]*nc);
   const PL=ll.reduce((a,b)=>a*b),PC=cc.reduce((a,b)=>a*b);
   let sn=0n;for(let k=0;k<6;k++)sn+=w[k]*Lc*(PC/cc[k]);
   const np=V*j*j*(C+D-A-B),n0=V*j*(cc[2]*cc[3]-cc[0]*cc[1]);
   u0+=out(Lc**4n*n0,PC)[1];
   const [l,h]=out(Lc**4n*(np*(Lc**2n/400n)*PC-n0*sn),PC**2n);l1+=l;u1+=h;
   Pp+=ceil(abs(np)*La**6n*S,400n*PL);
   const nMax=[abs(V*j*(ll[2]*ll[3]-ll[0]*ll[1])),abs(V*j*(hh[2]*hh[3]-hh[0]*hh[1]))].reduce((a,b)=>a>b?a:b);
   P+=ceil(nMax*La**4n*S,PL);
  }
 }
 const D1=abs(l1)>abs(u1)?abs(l1):abs(u1);
 const D2=ceil(12n*gd*Pp,na)+ceil(42n*gd**2n*P,na**2n);
 const variation=ceil(D1*16n,gd)+ceil(D2*128n,gd**2n);
 const circle=ceil(250n*gd**3n*S,3n*BigInt(M-1)**3n*na**3n);
 const spatial=ceil(650n*BigInt(M*(M+1)*(2*M+1)/6)*S,BigInt(R)**6n);
 const bound=u0+variation+circle+spatial;
 if(bound>=0n)throw Error("nonnegative upper "+i+"/"+d+" "+bound);
 return {i,d,upper:String(bound)};
}
const cells=cover.map(([i,d])=>cell(i,d));
const worst=cells.reduce((a,b)=>BigInt(a.upper)>BigInt(b.upper)?a:b);
const report={rho:["1/2","3/2"],xi:["4/9","4"],M,R0,reps:E.length,scale:String(S),worst,cells};
if(typeof console!=="undefined")console.log(JSON.stringify(report));
