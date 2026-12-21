// Exact positive compact bridges at the skew reversal shape.
const S=10n**19n,abs=x=>x<0n?-x:x,ceil=(a,b)=>(a+b-1n)/b;
const floor=(a,b)=>a>=0n?a/b:-ceil(-a,b);
const out=(n,d)=>[floor(n*S,d),-floor(-n*S,d)];
const q=(u,v)=>9*u*u+60*u*v+400*v*v;
function verify(cover,den,M,R0,ct,st){
 const E=[],D0=BigInt(den)**2n,R=BigInt(R0-1),M2=BigInt(M*(M+1)*(2*M+1)/6);
 for(let u=0;u<=8*R0;u++)for(let v=-2*R0;v<=2*R0;v++)if(u!==v&&(u>0||v>0)&&q(u,v)<=400*R0*R0)
 E.push([q(u+1,v+1),q(u,v+1),q(u-1,v-1),q(u,v-1),q(u,v),u-v].map(BigInt));
 const spatial=ceil(BigInt(st)*M2*S,R**6n);
 function cell(a,b){
  const da=BigInt(b)**2n,db=BigInt(a)**2n,nc=D0*(da+db),dc=2n*da*db,La=400n*da,Lc=400n*dc;
  const Hn=D0*(da-db),Hd=dc;let l0=0n,l1=0n,u1=0n,Pp=0n,P=0n;
  for(let m=1;m<=M;m++){
   const j=BigInt(m*m),w=[j,j,j,j,BigInt((m-1)**2),BigInt((m+1)**2)];
   for(const [A,B,C,D,Z,V] of E){
    const es=[A,B,C,D,Z,Z],ll=es.map((q,i)=>q*da+400n*w[i]*D0),hh=es.map((q,i)=>q*db+400n*w[i]*D0);
    const cc=es.map((q,i)=>q*dc+400n*w[i]*nc);
    const PL=ll.reduce((a,b)=>a*b),PC=cc.reduce((a,b)=>a*b);
    let sn=0n;for(let k=0;k<6;k++)sn+=w[k]*Lc*(PC/cc[k]);
    const np=V*j*j*(C+D-A-B),n0=V*j*(cc[2]*cc[3]-cc[0]*cc[1]);
    l0+=out(Lc**4n*n0,PC)[0];
    const [l,h]=out(Lc**4n*(np*(Lc**2n/400n)*PC-n0*sn),PC**2n);l1+=l;u1+=h;
    Pp+=ceil(abs(np)*La**6n*S,400n*PL);
    const NB=abs(V*j*(hh[2]*hh[3]-hh[0]*hh[1])),NA=abs(V*j*(ll[2]*ll[3]-ll[0]*ll[1]));
    if(NB*da**2n>NA*db**2n)P+=ceil(NB*La**6n*S,(400n*db)**2n*PL);
    else P+=ceil(NA*La**4n*S,PL);
   }
  }
  const D1=abs(l1)>abs(u1)?abs(l1):abs(u1);
  const D2=ceil(12n*da*Pp,D0)+ceil(42n*da**2n*P,D0**2n);
  const variation=ceil(D1*Hn,Hd)+ceil(D2*Hn**2n,2n*Hd**2n);
  const circle=ceil(BigInt(ct)*da**3n*S,3n*BigInt(M-1)**3n*D0**3n);
  const low=l0-variation-circle-spatial;
  if(low<=0n)throw Error("unresolved "+a+"/"+b+" "+low);
  return {range:[a,b],lower:String(low)};
 }
 let edge=cover[0][0];const result=[];
 for(const [a,b] of cover){if(a!==edge||b<=a)throw Error("cover");edge=b;result.push(cell(a,b));}
 return {den,M,R0,reps:E.length,cells:result};
}
const report={scale:String(S),small:verify([[300,306],[306,312],[312,318],[318,325],[325,331],[331,337],[337,343],[343,350],[350,356],[356,362],[362,368],[368,375],[375,381],[381,387],[387,393],[393,400]],1000,16,60,200,600),large:verify([[200,206],[206,212],[212,218],[218,225],[225,231],[231,237],[237,243],[243,250],[250,262],[262,275],[275,287],[287,300]],100,32,32,300,650)};
if(typeof console!=="undefined")console.log(JSON.stringify(report));