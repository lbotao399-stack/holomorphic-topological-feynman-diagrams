// Independent fast IEEE guarded replay. Exact interval replay is separate.
function sr(x){const q=Math.sqrt(x);if(x>0&&!(q*q>=x*(1-2**-48)&&q*q<=x*(1+2**-48)))throw Error("sqrt residual guard");return q;}
const piLo=333/106-2**-48,piHi=355/113+2**-48,PAD=2**-38,REL=2**-36;
function Gnt(p,N=18){if(p<=0)return [0,0];if(p>=1)return[1,1];let mode=p>.75,x=mode?1-p:p,s=0,f=1,c=1;for(let j=0;j<N;j++){s+=c*f/(2*j+(mode?1:3));c*= (2*j+1)/(2*j+2);f*=x;}let tail=f/((2*N+(mode?1:3))*(1-x)),root=sr(x);if(mode){let k=sr(p*x);return [Math.max(0,1-2*(root*(s+tail)+k)/piLo-PAD),Math.min(1,1-2*(root*s+k)/piHi+PAD)];}return [Math.max(0,4*x*root*s/piHi-PAD),Math.min(1,4*x*root*(s+tail)/piLo+PAD)];}
const J=8192,G=Array.from({length:J+1},(_,j)=>Gnt(j/J));
const D=(z,y)=>(1-z*z)*(1-y)+z*z*y;
function AA(s,u){if(u===0)return s===0?1:0;if(s===0)return 1;let X=s+(1-s)*u,a=u*(u+(2-u)*s)/((1+s)*X*X);return a*sr(a);}
function PH(s0,s1,z0,z1,m){let L=0,H=0;
 for(let j=0;j<m;j++){let u0=j/m,u1=(j+1)/m,x0=s0+(1-s0)*u0,x1=s1+(1-s1)*u1,t0=1-z1*z1,t1=1-z0*z0;
 let p0=Math.max(0,t0/(t0+z1*z1*(1-x0)*(1+x0))-2**-23);
 let p1=Math.min(1,t1/(t1+z0*z0*(1-x1)*(1+x1))+2**-23);
 L+=Math.max(0,AA(s1,u0)*(1-REL)-PAD)*G[Math.floor(p0*J)][0];
 H+=Math.min(1,AA(s0,u1)*(1+REL)+PAD)*G[Math.ceil(p1*J)][1];
 }return [Math.max(0,L/m-PAD),Math.min(1,H/m+PAD)];}

function shapes(h,y){let z=1-h*h,t=h*h*(2-h*h),Z=z*z,D=t*(1-y)+Z*y,U=D?sr(Z*y/D):0;
 return [D,U,Z*(1-y)/(D*(1+U))];
}

function ray(alo,y0,y1,w0,w1,nb){
 let out=0,c0=1-2*y1,c1=1-2*y0;
 for(let sign of [-1,1])for(let dir of [-1,1]){
  let terms=[sign*c0*w0,sign*c0*w1,sign*c1*w0,sign*c1*w1],b0=1+w0*w0+2*Math.min(...terms)-PAD,b1=1+w1*w1+2*Math.max(...terms)+PAD;
  let l0=(1+dir*(dir<0?w1:w0))**2,l1=(1+dir*(dir<0?w0:w1))**2;
  for(let k=0;k<nb;k++){
   let v=1-((k+1)/nb)**2,V=1-(k/nb)**2;
   let u0=Math.min(v*b0+(1-v)*l0,V*b0+(1-V)*l0)*(1-REL);
   let u1=Math.max(v*b1+(1-v)*l1,V*b1+(1-V)*l1)*(1+REL);
   let Z=Math.max(0,v*alo*w0*w0*(1-REL)-PAD),U=Math.max(u0,Math.min(u1,2*Z));
   out+=2*V**4*U/((U+Z)*sr(U+Z))*(1+REL)+PAD;
  }
 }return out/nb+PAD;
}
function run(n,m,nb,w0,w1){
 let total=0;
 for(let i=0;i<n;i++){
  let y0=i/n,y1=(i+1)/n,y=Math.min(y1,Math.max(y0,3/8)),yy=y*(1-y)**2*sr(y*(1-y));
  for(let j=0;j<n;j++){
   let h0=j/n,h1=(j+1)/n,s00=shapes(h0,y0),s01=shapes(h0,y1),s10=shapes(h1,y0),s11=shapes(h1,y1);
   let d0=Math.min(s00[0]*(1+s00[1]),s01[0]*(1+s01[1]),s10[0]*(1+s10[1]),s11[0]*(1+s11[1]));
   const cap=5/3*(1-y0)*sr(y1)/sr(2-h1*h1);
   let high=cap*(1+REL)+PAD;
   if(d0>0){
    let s0=Math.max(0,s10[1]*(1-REL)-PAD),q0=Math.max(0,s11[2]*(1-REL)-PAD);
    let ph=0;for(let k=1;k<=m;k++){let u=k/m,X=s0+(1-s0)*u,P=Math.min(1,(1+REL)/(1+q0*(1-u)*(1+X))+PAD);ph+=Math.min(1,AA(s0,u)*(1+REL)+PAD)*G[Math.ceil(P*J)][1];}
    let hi=(1+REL)*(5/3)*yy*(ph/m+PAD)/(sr(2-h1*h1)*d0)+PAD;
    high=Math.min(high,hi);
   }
   let z=1-h1*h1,t=h1*h1*(2-h1*h1),am=Math.max(0,4*z*z*y0/t*(1-REL)-PAD);
   total+=high*ray(am,y0,y1,w0,w1,nb)*(1+REL)+PAD;
  }
 }
 const upper=(total/n**2+(n*n+1)*PAD)*4/(5*piLo)*(1+REL);
 const E=(8/189)/sr(1+w1*w1)*(1-REL);
 return {n,m,nb,w0,w1,Pupper:upper,Elower:E,gap:E-2*upper};
}
let z=run(128,48,48,1/4,17/64);console.log(JSON.stringify(z));
if(z.gap<=2**-12){z=run(256,64,64,1/4,17/64);console.log(JSON.stringify(z));}
if(z.gap<=2**-12)throw Error("medium band");
