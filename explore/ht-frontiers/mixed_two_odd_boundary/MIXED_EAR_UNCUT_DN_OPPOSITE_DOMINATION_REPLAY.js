// Independent fast IEEE guarded replay. Exact interval replay is separate.
function sr(x){const q=Math.sqrt(x);if(x>0&&!(q*q>=x*(1-2**-48)&&q*q<=x*(1+2**-48)))throw Error("sqrt residual guard");return q;}
const piLo=333/106-2**-48,piHi=355/113+2**-48,PAD=2**-38,REL=2**-36;
function Gnt(p,N=18){if(p<=0)return [0,0];if(p>=1)return[1,1];let mode=p>.75,x=mode?1-p:p,s=0,f=1,c=1;for(let j=0;j<N;j++){s+=c*f/(2*j+(mode?1:3));c*= (2*j+1)/(2*j+2);f*=x;}let tail=f/((2*N+(mode?1:3))*(1-x)),root=sr(x);if(mode){let k=sr(p*x);return [Math.max(0,1-2*(root*(s+tail)+k)/piLo-PAD),Math.min(1,1-2*(root*s+k)/piHi+PAD)];}return [Math.max(0,4*x*root*s/piHi-PAD),Math.min(1,4*x*root*(s+tail)/piLo+PAD)];}
const J=4096,G=Array.from({length:J+1},(_,j)=>Gnt(j/J));
const D=(z,y)=>(1-z*z)*(1-y)+z*z*y;
function AA(s,u){if(u===0)return s===0?1:0;if(s===0)return 1;let X=s+(1-s)*u,a=u*(u+(2-u)*s)/((1+s)*X*X);return a*sr(a);}
function PH(s0,s1,z0,z1,m){let L=0,H=0;
 for(let j=0;j<m;j++){let u0=j/m,u1=(j+1)/m,x0=s0+(1-s0)*u0,x1=s1+(1-s1)*u1,t0=1-z1*z1,t1=1-z0*z0;
 let p0=Math.max(0,t0/(t0+z1*z1*(1-x0)*(1+x0))-2**-23);
 let p1=Math.min(1,t1/(t1+z0*z0*(1-x1)*(1+x1))+2**-23);
 L+=Math.max(0,AA(s1,u0)*(1-REL)-PAD)*G[Math.floor(p0*J)][0];
 H+=Math.min(1,AA(s0,u1)*(1+REL)+PAD)*G[Math.ceil(p1*J)][1];
 }return [Math.max(0,L/m-PAD),Math.min(1,H/m+PAD)];}

function run(n,m){let zs=Array.from({length:n},(_,i)=>i/n);for(let k=Math.log2(n);k<=24;k++)zs.push(1-2**(-k));let total=0;
 for(let j=0;j+1<zs.length;j++){let z0=zs[j],z1=zs[j+1],t0=1-z1*z1,t1=1-z0*z0;
 for(let i=0;i<n;i++){let y0=i/n,y1=(i+1)/n,Ds=[D(z0,y0),D(z0,y1),D(z1,y0),D(z1,y1)];let D0=Math.min(...Ds)*(1-REL),hi=5/6*(1-y0)/sr(t0)*(1+REL);
 if(D0>0){let s0=Math.max(0,sr(z0*z0*y0/Ds[0])*(1-REL)-PAD),s1=Math.min(1,sr(z1*z1*y1/Ds[3])*(1+REL)+PAD);
 let p1=PH(s0,s1,z0,z1,m)[1];
 hi=Math.min(hi,(1+REL)*5/6*y1*(1-y0)**2*sr(y1*(1-y0)/t0)*p1/(D0*(1+s0))+PAD);}
 const aMin=1+4*z0*z0*y0/t1*(1-REL);
 total+=(hi/aMin*(1+REL)+PAD)*(z1-z0)/n;}}
 const tail=5/6*2**-12+PAD,acc=(zs.length*n+1)*PAD;
 return {n,m,total,tail,acc,upper:total+tail+acc};
}
let r=run(256,64);console.log(JSON.stringify(r));if(r.upper>=19/1000)throw Error("opposite DN absolute bound");
if(129n**2n*64n**2n*16n>=17n*128n**2n*63n**2n)throw Error("uniform radial factor");
const En=8n*128n,Ed=189n*129n,Rn=16n*50n*32n*19n*17n,Rd=5n*157n*35n*1000n*16n;
if((En*Rd-2n*Rn*Ed)*256n<=Ed*Rd)throw Error("physical dominance");
const labels=[];
for(const a of [-1,1])for(const b of [-1,1])for(const g of [-1,1])if(a*b===-1)labels.push([-a*b,a*g,-b*g,a,b,g].map(x=>x===1?"N":"D").join(","));
console.log(JSON.stringify({labels,linearGapLower:"2^-8 per |x0|",finiteB:"2^56 A"}));