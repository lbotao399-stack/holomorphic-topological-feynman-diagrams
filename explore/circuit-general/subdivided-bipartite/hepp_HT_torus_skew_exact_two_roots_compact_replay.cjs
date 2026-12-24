// Rigorous derivative sign of the raw torus lattice function on two certified brackets.
const S=10n**19n, q=(u,v)=>9*u*u+60*u*v+400*v*v;
const abs=x=>x<0n?-x:x,ceil=(a,b)=>(a+b-1n)/b;
const floor=(a,b)=>a>=0n?a/b:-ceil(-a,b);
const out=(n,d)=>[floor(n*S,d),-floor(-n*S,d)];
const R0=40,R=39,E=[];
for(let u=0;u<=8*R0;u++)for(let v=-2*R0;v<=2*R0;v++)
 if(u!==v&&(u!==0||v>0)&&q(u,v)<=400*R0*R0) E.push([q(u+1,v+1),q(u,v+1),q(u-1,v-1),q(u,v-1),q(u,v),u-v].map(BigInt));
function test(ra,rb,M){ // integer numerator for rho endpoints over 1000
 const na=1000000n,da=BigInt(rb)**2n,nb=na,db=BigInt(ra)**2n;
 const nc=na*db+nb*da,dc=2n*da*db; // midpoint xi
 const hnum=nb*da-na*db,hden=2n*da*db;
 const La=400n*da,Lb=400n*db,Lc=400n*dc;
 let l1=0n,h1=0n,l2=0n,h2=0n,Pp=0n,P=0n;
 for(let m=1;m<=M;m++){
  const mm=BigInt(m),j=mm*mm,w=[j,j,j,j,(mm-1n)**2n,(mm+1n)**2n];
  for(const [A,B,C,D,Z,V] of E){
   const es=[A,B,C,D,Z,Z];
   const ds=es.map((q,i)=>q*dc+400n*w[i]*nc);
   const prod=ds.reduce((a,b)=>a*b);
   let s1=0n,s2=0n;
   for(let i=0;i<6;i++){const y=w[i]*Lc*(prod/ds[i]);s1+=y;s2+=y*y}
   const nint=V*j*(ds[2]*ds[3]-ds[0]*ds[1]);
   const slope=V*j*j*(C+D-A-B); // physical N' = slope / 400
   const np=slope*(Lc*Lc/400n);
   let [l,h]=out(Lc**4n*(np*prod-nint*s1),prod**2n);l1+=l;h1+=h;
   [l,h]=out(Lc**4n*(-2n*np*s1*prod+nint*(s1*s1+s2)),prod**3n);l2+=l;h2+=h;
   const aa=es.map((q,i)=>q*da+400n*w[i]*na),bb=es.map((q,i)=>q*db+400n*w[i]*nb);
   const pa=aa.reduce((a,b)=>a*b);
   const N_a=V*j*(aa[2]*aa[3]-aa[0]*aa[1]),N_b=V*j*(bb[2]*bb[3]-bb[0]*bb[1]);
   Pp+=ceil(abs(slope)*La**6n*S,400n*pa);
   P+=ceil(abs(N_a)*La**4n*S,pa)+ceil(abs(N_b)*La**6n*S,Lb**2n*pa);
  }
 }
 const d2=abs(l2)>abs(h2)?abs(l2):abs(h2);
 const third=ceil(126n*da**2n*Pp,na**2n)+ceil(336n*da**3n*P,na**3n);
 const wf=ceil(d2*hnum,hden)+ceil(third*hnum**2n,2n*hden**2n);
 const sumM=BigInt(M*(M+1)*(2*M+1)/6);
 const circle=ceil(200n*BigInt(rb)**6n*S,3n*1000n**6n*BigInt(M-1)**3n);
 const spatial=ceil(600n*sumM*S,BigInt(R)**6n);
 const wt=ceil(5n*da*(circle+spatial),na);
 const low=l1-wf-wt,high=h1+wf+wt;
 if(low<=0n&&high>=0n)throw Error("derivative unresolved");
 return {rho:[ra/1000,rb/1000],M,R0,reps:E.length,scale:String(S),finiteD1:[String(l1),String(h1)],finiteD2:[String(l2),String(h2)],third:String(third),variation:String(wf),tail:String(wt),Dxi:[String(low),String(high)]}
}
const A=[[400,401],[401,402],[402,403],[403,405],[405,407],[407,408],[408,410],[410,412],[412,413],[413,415],[415,417],[417,420],[420,422],[422,425],[425,427],[427,430],[430,432],[432,435],[435,438],[438,441]],B=[[1604,1628],[1628,1653],[1653,1678],[1678,1703],[1703,1727],[1727,1752],[1752,1777],[1777,1802],[1802,1826],[1826,1851],[1851,1876],[1876,1901],[1901,1925],[1925,1950],[1950,1975],[1975,2000]];
function cover(list,from,to,M,sgn){
 let x=from;const out=[];
 for(const [a,b] of list){if(a!==x||b<=a)throw Error("endpoint coverage");x=b;
  const r=test(a,b,M);
  if(sgn>0?BigInt(r.Dxi[0])<=0n:BigInt(r.Dxi[1])>=0n)throw Error("wrong sign");
  out.push(r);
 }
 if(x!==to)throw Error("coverage end");
 return out;
}
const report={lower:cover(A,400,441,12,1),upper:cover(B,1604,2000,32,-1)};

if(typeof console!=="undefined")console.log(JSON.stringify(report));