
const S=10000000000n;
const ceil=(a,b)=>(a+b-1n)/b;
function isqrt(n){if(n<2n)return n;let l=1n,h=1n<<BigInt(Math.ceil(n.toString(2).length/2)+1);while(l+1n<h){let m=(l+h)>>1n;if(m*m<=n)l=m;else h=m;}return l;}

function runC(n0,which,wick){const n=BigInt(n0);let total=0n;
 for(let j=0n;j<n;j++)for(let i=0n;i<n;i++){
  let y=(which===0?0n:n)+j, Y=y+1n, z=i,Z=i+1n;
  let A_num=(2n*n-y)*n*n, A_den=A_num+z*z*y;
  let Aq=ceil(A_num*S*S,A_den), AH=isqrt(Aq); if(AH*AH<Aq)AH++;
  let Q_num=z*z*y,Q_den=(2n*n-y)*n*n+z*z*(2n*y-2n*n);
  let QL=isqrt((Q_num*S*S)/Q_den);
  let b1num,b1den,b2num,b2den,cnum,cden;
  if(wick){
    b1num=Z*Z*Y; b1den=2n*(n*n*n+Z*Z*(2n*Y-n));
    b2num=which===0?n-y:Y-n; b2den=n;
    let yy=which===0?Y:y,T=n*n-Z*Z, qn=T*(which===0?n-yy:yy-n), qd=T*n+2n*Z*Z*yy;
    cnum=24n*(2n*qd*qd-qn*qn); cden=50n*qd*qd;
  }else{
    b1num=(n*n-z*z)*n; b1den=n*n*n+z*z*(2n*y-n);
    let yy=which===0?Y:y;
    b2num=yy*(2n*n-yy)*(which===0?n-y:Y-n); b2den=4n*n*n*n;
    yy=which===0?y:Y;
    let T=n*n-z*z,qn=T*(which===0?n-yy:yy-n), qd=T*n+2n*z*z*yy;
    cnum=16n*qd*qd+9n*qn*qn; cden=25n*qd*qd;
  }
  
let hn=phase(xkey(n,y,z),n,y,z),hd=S;
 total+=ceil(b1num*b2num*A_num*AH*(S-QL)*cnum*hn,b1den*b2den*A_den*S*cden*hd);
 }
 let den=(wick?6n:12n)*S*n*n, num=5n*total;
 return {n:n0,which,wick,sum:String(total),upper_num:String(num),upper_den:String(den),upper:Number(num)/Number(den)};
}
function runBare(n0,which){const n=BigInt(n0);let total=0n;
 for(let j=0n;j<n;j++)for(let i=0n;i<n;i++){
  let y=(which===0?0n:n)+j, Y=y+1n, z=i, Z=z+1n;
  let A_num=(2n*n-y)*n*n, A_den=A_num+z*z*y;
  let Aq=ceil(A_num*S*S,A_den), AH=isqrt(Aq); if(AH*AH<Aq)AH++;
  let Q_num=z*z*y,Q_den=(2n*n-y)*n*n+z*z*(2n*y-2n*n);
  let QL=isqrt((Q_num*S*S)/Q_den);
  let zz=2n*Y<n?Z:z;
  let b1num=Y*n*n, b1den=2n*(n*n*n+zz*zz*(2n*Y-n));
  let b2num=which===0?n-y:Y-n,b2den=n;
  let yy=which===0?y:Y, T=n*n-z*z, qn=T*(which===0?n-yy:yy-n),qd=T*n+2n*z*z*yy;
  
let hn=phase(xkey(n,y,z),n,y,z),hd=S;
 total+=ceil(b1num*b2num*A_num*AH*(S-QL)*(16n*qd*qd+9n*qn*qn)*hn,b1den*b2den*A_den*S*25n*qd*qd*hd);
 }
 let den=12n*S*n*n, num=5n*total;
 return {n:n0,which,sum:String(total),upper_num:String(num),upper_den:String(den),upper:Number(num)/Number(den)};
}
const upRoot=(a,b)=>{let q=ceil(a*S*S,b), z=isqrt(q);return z*z===q?z:z+1n};
const downRoot=(a,b)=>isqrt((a*S*S)/b);
function runMass(n0,which,wick){const n=BigInt(n0);let total=0n;
 for(let j=0n;j<n;j++)for(let i=0n;i<n;i++){
  let y=(which===0?0n:n)+j, Y=y+1n, z=i,Z=i+1n;
  let Q_num=z*z*y,Q_den=(2n*n-y)*n*n+z*z*(2n*y-2n*n);
  let QL=downRoot(Q_num,Q_den);
  let num=(S-QL)*(which===0?n-y:Y-n), den=S*n;
  let pU_num=(n*n-z*z)*n,pU_den=pU_num+2n*z*z*y;
  let pL_num=(n*n-Z*Z)*n,pL_den=pL_num+2n*Z*Z*Y;
  if(2n*Z<=n){
    let g=which===0?Y:y;
    let wnum=g*(2n*n-g),wden=4n*n*n;
    let dh=(2n*y<n?Z:z);
    let dnum=n*n*n+dh*dh*(2n*y-n), dden=n*n*n;
    num*=upRoot(n*n-z*z,n*n)*wnum*upRoot(wnum,wden)*dden*dden;
    den*=S*wden*S*dnum*dnum;
  }else{
    let pp=pL_den-pL_num, gy=2n*n-y;
    num*=upRoot(pU_num,pU_den)*pp*upRoot(pp,pL_den)*n**3n*gy*upRoot(gy,2n*n);
    den*=S*pL_den*S*8n*z**3n*2n*n*S;
  }
  if(wick){num*=4n*(pL_den-pL_num);den*=pL_den;}
  
let hn=phase(xkey(n,y,z),n,y,z),hd=S;
 total+=ceil(num*S*hn,den*hd);
 }
 let den=30n*S*n*n,num=64n*total;
 return {n:n0,which,wick,sum:String(total),upper_num:String(num),upper_den:String(den),upper:Number(num)/Number(den)};
}

function confirm(o,x){if(BigInt(o.upper_num)*1000000n>=x*BigInt(o.upper_den))throw Error("native integer cap");return o;}

const xkey=(n,y,z)=>String(n)+","+String(y)+","+String(z);
const phases=new Map();
function phase(key,n,y,z){
 if(phases.has(key))return phases.get(key);
 let Y=y+1n,Z=z+1n, sl=downRoot(z*z*y,(2n*n-y)*n*n+z*z*(2n*y-2n*n)), su=upRoot(Z*Z*Y,(2n*n-Y)*n*n+Z*Z*(2n*Y-2n*n));
 let total=0n, m=16n;
 for(let i=1n;i<=m;i++){
   let Xl=sl*(m-i)+S*i, Xu=su*(m-i)+S*i;
   let an=i*S*(i*S+(2n*m-i)*sl),ad=(S+sl)*Xl*Xl/S;
   // exact un-divided numerator and denominator for a= u[u+(2-u)s]/((1+s)X²).
   an*=S;ad=(S+sl)*Xl*Xl;
   let cA=ceil(an*upRoot(an,ad),ad);
   let pn=(n*n-z*z)*m*m*S*S,pd=n*n*m*m*S*S-z*z*Xu*Xu;
   let zn=pd-pn;
   let xl=downRoot(zn,pd),rad=downRoot(pn*zn,pd*pd);
   let aj=xl,sa=aj;
   for(let j=0n;j<12n;j++){aj=aj*zn*(2n*j+1n)**2n/(pd*(2n*j+2n)*(2n*j+3n));sa+=aj;}
   let P=S-7n*(sa+rad)/11n;
   // A second independent upper from the convex G chord already proved.
   let Ph=ceil(S*pn*(pd+pn)*(75n*pd-43n*zn),150n*pd**3n);
   if(Ph<P)P=Ph;
   total+=ceil(cA*P,S);
 }
 let out=ceil(total,m);phases.set(key,out);return out;
}

function runK(n0,mode,dn,dd){
 const n=BigInt(n0); let tot=0n;
 function D(j,y){return (n*n-j*j)*(2n*n-y)+j*j*y;}
 for(let z=0n;z<n;z++)for(let y=0n;y<2n*n;y++){
  const Z=z+1n,Y=y+1n;
  let cand=[D(z,y),D(Z,y),D(z,Y),D(Z,Y)], Dlo=cand.reduce((a,b)=>a<b?a:b);
  let triv=ceil((2n*n-y)*S,2n*n);
  if(Dlo===0n){tot+=2n*triv;continue;}
  let Rn=(2n*n-y)*n*n,Rd=Rn+z*z*y,slo=downRoot(z*z*y,D(z,y));
  let RR=upRoot(Rn,Rd),ph=phase(xkey(n,y,z),n,y,z);
  let a=ceil(Y*(2n*n-y)**2n*RR*ph,4n*Dlo*(S+slo));
  let h=a<triv?a:triv,T=n*n-z*z;
let C0=y>n?y-n:n-y,C1=Y>n?Y-n:n-Y,C=C0>C1?C0:C1;
let dNum=T*2n*n,dDen=dNum+4n*z*z*y,d=upRoot(dNum,dDen);
let clo=(Y<=n?n-Y:y>=n?y-n:0n), dlNum=(n*n-Z*Z)*2n*n, dlDen=dlNum+4n*Z*Z*Y; let qs=dlDen===0n?0n:(S*clo*clo*dlNum)/(n*n*dlDen);
let bb=2n*S;
if(y>0n&&2n*n*n*n>T*Y){let rr=upRoot(T*4n*n*n,y*(2n*n*n*n-T*Y));let b0=ceil(5n*rr,16n);if(b0<bb)bb=b0;}
let bBroad=bb<S?bb:S,wBroad=2n*bb<2n*S?2n*bb:2n*S;
let bInv=2n*d<bb?2n*d:bb;
let wInv1=ceil((3n*S-2n*qs)*2n*d,S),wInv2=ceil((3n*S-qs)*bb,S);
let wInv=wInv1<wInv2?wInv1:wInv2;
bInv=ceil(bInv*d*108n*dn,25n*dd*S);wInv=ceil(wInv*d*108n*dn,25n*dd*S);
let ell=ceil(S*Z*Z*2n*n,2n*n*n*n-(n*n-Z*Z)*Y);
let bbx=bInv<bBroad?bInv:bBroad,wwx=wInv<wBroad?wInv:wBroad;
let f=(mode===0)===(y<n)?bbx:ceil(ell*wwx,S);
tot+=ceil(h*C*f,n*S);
 }
 return [5n*tot,12n*n*n*S];
}

function active(n,dn,dd){
 let a=0n;

 function ex(X,Y){if(X>=256n*Y)return 0n;let d=256n*Y;let a=S*(d-X)/d;for(let i=0;i<8;i++)a=a*a/S;return a;}
 function weight(W,D){
  let g=0n,m=32n,U=2n*m;
  for(let j=0n;j<m;j++){let J=j+1n,F=z=>6n*z*U*U-9n*z*z*U+4n*z*z*z;let mass=F(J)-F(j);
   let X=(W*J*dd)**2n,Y=(D*U*dn)**2n;
   g+=mass*ex(X,Y);}
  return 4n*g/(5n*U**3n);
 }
 for(let j=0n;j<n;j++){
  const J=j+1n, B=3n*n*n-J*J, Dn=9n*n*n*B,
    Nn=(3n*n*n+J*J)*B+18n*n**4n;
  let sr=upRoot(Nn,Dn);
  let d=(5n*8n*128n*j*j*B*Dn*S*S)/(48n*13n*231n*n*n*3n*n*n*Nn*sr);
  const Z=39n*n*n, dp=Z+30n*J*n+7n*J*J, dm=Z-30n*j*n+7n*j*j;
  const upP=upRoot(dp,Z),upM=upRoot(dm,Z);
  let r=(5n*128n*j*(n+j)*S*S)/(96n*231n*n*n*upP)
     +(5n*128n*j*(n-J)*S*S)/(96n*231n*n*n*upM);
 // d0=1/2: exponent 7/50*w^2.
 a += d*weight(J,n)/S;
 if(j>0n) a += r*weight(n,j)/S;
 }
 return [a,S*n];
}

function activeInv(n){
 let a=0n;
 const p=(X,Y)=>2n*X>=Y?0n:S*(Y-2n*X)*(Y-X)/(Y*Y);
 for(let j=0n;j<n;j++){
  const J=j+1n, B=3n*n*n-J*J, Dn=9n*n*n*B,
    Nn=(3n*n*n+J*J)*B+18n*n**4n;
  let sr=upRoot(Nn,Dn);
  let d=(5n*8n*128n*j*n*B*Dn*S*S)/(48n*13n*231n*n*n*3n*n*n*Nn*sr);
  const Z=39n*n*n, dp=Z+30n*J*n+7n*J*J, dm=Z-30n*j*n+7n*j*j;
  const upP=upRoot(dp,Z),upM=upRoot(dm,Z);
  let r=(5n*128n*j*j*(n+j)*S*S)/(96n*231n*n*n*n*upP)
     +(5n*128n*j*j*(n-J)*S*S)/(96n*231n*n*n*n*upM);
 if(j>0n)a+=d*p(9n*n,100n*j)/S;
 a+=r*p(9n*J,100n*n)/S;
 }
 return [a,S*n];
}

const cut=100000n,n=1024n;
for(const [lo,hi,lf,uc] of [[15n,17n,1206n,591n],[17n,19n,1329n,651n],[19n,21n,1442n,700n],[21n,23n,1546n,740n]]){
 const [a,ad]=active(n,lo,100n),[m,md]=runK(96,1,hi,100n);
 if(a*cut<=lf*ad||m*cut>=uc*md||lf<=2n*uc)throw Error("middle width");
 console.log([lo,hi,a,ad,m,md].map(String));
}
const [e,ed]=activeInv(n),[a,ad]=active(n,23n,100n),[b,bd]=active(n,38n,100n);
if(e*cut<=1926n*ed||a*cut<=1642n*ad||b*cut<=2167n*bd)throw Error("terminal intervals");
console.log([e,ed,a,ad,b,bd].map(String));