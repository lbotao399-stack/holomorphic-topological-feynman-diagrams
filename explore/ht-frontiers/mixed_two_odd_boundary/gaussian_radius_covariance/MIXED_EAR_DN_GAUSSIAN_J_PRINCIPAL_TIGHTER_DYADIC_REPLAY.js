{
const K=1n<<40n,o=K,z=0n,N=32,NX=16;
const min=(a,b)=>a<b?a:b,max=(a,b)=>a>b?a:b;
function fl(a,b){return a>=0n?a/b:-((-a+b-1n)/b)}
function ce(a,b){return -fl(-a,b)}
const ml=(a,b)=>fl(a*b,K),mh=(a,b)=>ce(a*b,K),dl=(a,b)=>fl(a*K,b),dh=(a,b)=>ce(a*K,b);
function isq(n){if(!n)return 0n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2)),y;while((y=(x+n/x)/2n)<x)x=y;return x}
const sqlo=x=>isq(x*K),sqhi=x=>isq(x*K)+1n;
const fmin=fl(-203n*K,1000n),piL=fl(314159n*K,100000n),piH=ce(314160n*K,100000n);
function FF(t){if(t===null)return [z,z];let h=o+t,n=o-2n*t,lo=ml(ml(h,h),sqlo(h)),hi=mh(mh(h,h),sqhi(h));return n>=0n?[dl(n,hi),dh(n,lo)]:[dl(n,lo),dh(n,hi)]}
function U(p,q,j,x){return ml(ml(o-j,p),o-x)+ml(j,ml(o-q,o-ml(x,p))+ml(q,o-x))}
let L=z,H=z;
for(let i=0;i<N-1;i++){
 let t0=BigInt(i)*K/BigInt(N),t1=BigInt(i+1)*K/BigInt(N),p0=o-ml(t1,t1),p1=o-ml(t0,t0);
 let w0=dl(4n*sqlo(p0),piH)/BigInt(N),w1=ce(dh(4n*sqhi(p1),piL),BigInt(N));
 let a0=min(ml(p0,o-p0),ml(p1,o-p1)),a1=p0<=o/2n&&o/2n<=p1?o/4n:max(ml(p0,o-p0),ml(p1,o-p1));
 for(let qj=0;qj<N;qj++){
  let q0=BigInt(qj*qj)*K/BigInt(N*N),q1=BigInt((qj+1)**2)*K/BigInt(N*N);
  for(let jj=0;jj<N;jj++){
   let j0=BigInt(jj*jj)*K/BigInt(N*N),j1=BigInt((jj+1)**2)*K/BigInt(N*N);
   let W=BigInt((jj+1)**3-jj**3)*K/BigInt(N**4*NX);
   let A0=dl(4n*ml(ml(a0,o-q1),o-j1),q1);
   let A1=q0===0n?null:dh(4n*mh(mh(a1,o-q0),o-j0),q0);
   let E=[];
   for(let k=0;k<=NX;k++){
    let x=BigInt(k)*K/BigInt(NX),m=o,M=z;
    for(let p of [p0,p1])for(let j of [j0,j1]){m=min(m,U(p,q1,j,x));M=max(M,U(p,q0,j,x));}
    E.push([m,M]);
   }
   for(let k=0;k<NX;k++){
    let tl=dl(A0,4n*E[k][1]),tu=A1===null||E[k+1][0]===0n?null:dh(A1,4n*E[k+1][0]);
    let [fl0,fh0]=FF(tl),[fl1,fh1]=FF(tu),l=min(fl0,fl1),h=max(fh0,fh1);
    if(tl<=3n*o/2n&&(tu===null||tu>=3n*o/2n))l=min(l,fmin);
    let G0=dl(2n*o,sqhi(E[k][1])+sqhi(E[k+1][1])),G1=dh(2n*o,sqlo(E[k][0])+sqlo(E[k+1][0]));
    L+=ml(W,ml(l,l>=0n?ml(w0,G0):mh(w1,G1)));
    H+=mh(W,mh(h,h>=0n?mh(w1,G1):ml(w0,G0)));
   }
  }
 }
}
const c0=dl(64n*o,75n*piH),c1=dh(64n*o,75n*piL),om=dh(512n*sqhi(2n*o/BigInt(N)),75n*BigInt(N)*ml(piL,piL));
let lo=ml(L,L>=0n?c0:c1)-ce(203n*om,1000n),hi=mh(H,H>=0n?c1:c0)+om;
if(10000n*hi>=2363n*K||1000n*lo<=111n*K)throw Error("tighter plus");
console.log("plus",String(lo),String(hi),String(K));}
{
const K=1n<<48n,o=K,z=0n,N=32,NX=4,NY=32;
const min=(a,b)=>a<b?a:b,max=(a,b)=>a>b?a:b;
function fl(a,b){return a>=0n?a/b:-((-a+b-1n)/b)}
function ce(a,b){return -fl(-a,b)}
const ml=(a,b)=>fl(a*b,K),mh=(a,b)=>ce(a*b,K),dl=(a,b)=>fl(a*K,b),dh=(a,b)=>ce(a*K,b);
function isq(n){if(!n)return 0n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2)),y;while((y=(x+n/x)/2n)<x)x=y;return x}
const sqlo=x=>isq(x*K),sqhi=x=>isq(x*K)+1n;
const fmin=fl(-203n*K,1000n),piL=fl(314159n*K,100000n),piH=ce(314160n*K,100000n);
function FF(t){if(t===null)return [z,z];let h=o+t,n=o-2n*t,lo=ml(ml(h,h),sqlo(h)),hi=mh(mh(h,h),sqhi(h));return n>=0n?[dl(n,hi),dh(n,lo)]:[dl(n,lo),dh(n,hi)]}
function U(p,q,j,x){return ml(ml(o-j,p),o-x)+ml(j,ml(o-q,o-ml(x,p))+ml(q,o-x))}
function gL(y,a,b){let A=sqhi(o-ml(y,a)),B=sqhi(o-ml(y,b)),P=mh(A,B),num=2n*(a+b-mh(y,mh(a,b)));return num>0n?dl(num,mh(mh(P,o+P),A+B)):z}
function gU(y,a,b){let A=sqlo(o-mh(y,a)),B=sqlo(o-mh(y,b)),P=ml(A,B),num=2n*(a+b-ml(y,ml(a,b)));return dh(num,ml(ml(P,o+P),A+B))}
let Yb=[];
for(let k=1;k<NY;k++){let a=BigInt(k)*K/BigInt(NY),b=BigInt(k+1)*K/BigInt(NY),Y0=o-ml(b,b),Y1=o-ml(a,a),pL=ml(ml(Y0,Y0),sqlo(Y0)),pH=mh(mh(Y1,Y1),sqhi(Y1));Yb.push([Y0,Y1,fl(dl(256n*ml(ml(a,a),pL),5n*piH),BigInt(NY)),ce(dh(256n*mh(mh(b,b),pH),5n*piL),BigInt(NY))]);}
let L=z,H=z;
for(let i=0;i<N;i++){
 let t0=BigInt(i)*K/BigInt(N),t1=BigInt(i+1)*K/BigInt(N),p0=o-ml(t1,t1),p1=o-ml(t0,t0);
 let w0=dl(4n*sqlo(p0),piH)/BigInt(N),w1=ce(dh(4n*sqhi(p1),piL),BigInt(N));
 let a0=min(ml(p0,o-p0),ml(p1,o-p1)),a1=p0<=o/2n&&o/2n<=p1?o/4n:max(ml(p0,o-p0),ml(p1,o-p1));
 for(let qj=0;qj<N;qj++){
  let q0=BigInt(qj*qj)*K/BigInt(N*N),q1=BigInt((qj+1)**2)*K/BigInt(N*N);
  for(let jj=0;jj<N;jj++){
   let j0=BigInt(jj*jj)*K/BigInt(N*N),j1=BigInt((jj+1)**2)*K/BigInt(N*N);
   let W=BigInt((jj+1)**3-jj**3)*K/BigInt(N**4*NX);
   let A0=dl(4n*ml(ml(a0,o-q1),o-j1),q1);
   let A1=q0===0n?null:dh(4n*mh(mh(a1,o-q0),o-j0),q0);
   let E=[];
   for(let k=0;k<=NX;k++){
    let x=BigInt(k)*K/BigInt(NX),m=o,M=z;
    for(let p of [p0,p1])for(let j of [j0,j1]){m=min(m,U(p,q1,j,x));M=max(M,U(p,q0,j,x));}
    E.push([m,M]);
   }
   for(let k=0;k<NX;k++)for(let [Y0,Y1,wy0,wy1] of Yb){
    let ll=E[k+1][0],lh=E[k][0],ul=E[k+1][1],uh=E[k][1];
    let tl=dl(ml(Y0,A0),4n*(o-ml(Y0,ll))),tu=A1===null?null:dh(mh(Y1,A1),4n*(o-mh(Y1,uh)));
    let [fl0,fh0]=FF(tl),[fl1,fh1]=FF(tu),l=min(fl0,fl1),h=max(fh0,fh1);
    if(tl<=3n*o/2n&&(tu===null||tu>=3n*o/2n))l=min(l,fmin);
    let G0=gL(Y0,ll,lh),G1=gU(Y1,ul,uh), wL=ml(w0,wy0),wH=mh(w1,wy1);
    L+=ml(W,ml(l,l>=0n?ml(wL,G0):mh(wH,G1)));
    H+=mh(W,mh(h,h>=0n?mh(wH,G1):ml(wL,G0)));
   }
  }
 }
}
const om=dh(64n*o,5n*BigInt(NY*NY)*piL),omL=ce(203n*om,1000n);
let lo=fl(L,8n)-omL,hi=ce(H,8n)+om;
if(1000n*lo<=46n*K||10000n*hi>=1987n*K)throw Error("directed minus bound "+[String(lo),String(hi),String(K)]);
console.log("minus",String(lo),String(hi),String(K));
}