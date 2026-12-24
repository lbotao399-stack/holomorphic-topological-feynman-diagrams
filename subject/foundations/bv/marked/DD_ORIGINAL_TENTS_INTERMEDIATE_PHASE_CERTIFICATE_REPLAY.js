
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
const cBP=confirm(runC(128,0,0),6605n),cBN=confirm(runC(128,1,0),3014n),cWP=confirm(runC(128,0,1),3061n),cWN=confirm(runC(128,1,1),1211n);
const mBP=confirm(runBare(128,0),9768n),mBN=confirm(runBare(128,1),17212n);
const tBP=confirm(runMass(128,0,0),19965n),tBN=confirm(runMass(128,1,0),9800n),tWP=confirm(runMass(128,0,1),9074n),tWN=confirm(runMass(128,1,1),4022n);
const ga=(a,b)=>b?ga(b,a%b):a<0n?-a:a;
const f=(a,b=1n)=>{let d=ga(a,b);return[a/d,b/d];}, add=(a,b)=>f(a[0]*b[1]+a[1]*b[0],a[1]*b[1]),mul=(a,b)=>f(a[0]*b[0],a[1]*b[1]),sub=(a,b)=>add(a,[-b[0],b[1]]),lt=(a,b)=>a[0]*b[1]<b[0]*a[1];
function Fcap(k){let F1=f(1n);for(let j=0n;j<4n;j++)F1=mul(F1,f(2n*(k+j),2n*(k+j)+1n));let p=f(1n),sum=f(1n);for(let j=1n;j<=24n;j++){p=mul(p,f(8n*(2n*j-1n)*(j+3n),9n*j*(2n*j+2n*k+7n)));sum=add(sum,p);}return mul(F1,mul(f(1n,2n),add(f(1n),add(sum,mul(f(8n),p)))));}
if(!lt(Fcap(2n),f(7104n,10000n))||!lt(Fcap(3n),f(7767n,10000n)))throw Error("Beta upper");
let log3=f(0n);for(let j=0n;j<9n;j++)log3=add(log3,f(2n,(2n*j+1n)*2n**(2n*j+1n)));log3=add(log3,f(8n,57n*2n**19n));
let H80=f(0n);for(let i=1n;i<=80n;i++)H80=add(H80,f(1n,i));
if(!lt(f(57n,100n),sub(H80,mul(f(4n),log3))))throw Error("Euler bound");
function moment(n){let p=n+1n;return mul(f(24n,5n),add(sub(f(1n,p*2n**p),f(3n,(p+1n)*2n**(p+1n))),f(2n,(p+2n)*2n**(p+2n))));}
let M2=moment(2n),M4=moment(4n),M6=moment(6n),M8=moment(8n),M10=moment(10n),ML=f(269n,12000n);


function loss(m,b,w,d){
 let MM=add(f(5n,126n),f(2n*m,1000000n));
 let C=add(mul(f(16n,9n),mul(f(7104n,10000n),add(f(5n,48n),f(2n*b,1000000n)))),mul(f(320n,81n),mul(f(7767n,10000n),f(2n*w,1000000n))));
 let atom=sub(MM,mul(f(1n,8n),C));
 if(!lt(f(0n),atom))throw Error("positive comparator");
 const inv=f(d[1],d[0]),scale=(x,k)=>mul(x,f(inv[0]**k,inv[1]**k));
 let v=f(d[0]-d[1],d[0]+d[1]),logd=f(0n);
 for(let j=1n;j<=11n;j+=2n)logd=add(logd,f(2n*v[0]**j,j*v[1]**j));
 let at=f(0n),tail=add(mul(add(f(43n,200n),logd),scale(M2,2n)),scale(ML,2n));
 let fac=1n;
 for(let j=1n;j<=19n;j++){
  fac*=j;let sig=j%2n===1n?1n:-1n;
  at=add(at,scale(mul(f(sig*4n**j,fac),moment(2n*j)),2n*j));
  tail=add(tail,scale(mul(f(sig*4n**j,2n*j*(j+1n)*fac),moment(2n*j+2n)),2n*j+2n));
 }
 return add(mul(atom,at),mul(C,tail));
}
const minusGap=sub(f(5n,126n),f(2n*(6605n+1211n),1000000n)),plusGap=sub(f(5n,126n),f(2n*(3014n+3061n),1000000n));
const fracnum=x=>Number(x[0])/Number(x[1]);

const lm=loss(20273n,9800n,9074n,f(63n,100n));
const lp=loss(10979n,19965n,4022n,f(11n,25n));
if(!lt(lm,sub(minusGap,f(1n,10000n)))||!lt(lp,sub(plusGap,f(1n,10000n)))) throw Error("proof gap");
console.log([fracnum(minusGap),fracnum(lm),fracnum(plusGap),fracnum(lp)]);
