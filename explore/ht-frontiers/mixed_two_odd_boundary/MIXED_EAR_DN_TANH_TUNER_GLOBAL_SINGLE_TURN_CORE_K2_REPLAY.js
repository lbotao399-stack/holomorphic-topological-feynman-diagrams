// Portable exact directed fixed-point certificate for pointwise B/x=1.
const P=1,ONE=[1,1],ZERO=[0,0],E=2**-48;
function dn(x){return x-E*(Math.abs(x)+1)}function up(x){return x+E*(Math.abs(x)+1)}
const rat=(a,b=1)=>[dn(a/b),up(a/b)],add=(a,b)=>[dn(a[0]+b[0]),up(a[1]+b[1])],neg=a=>[-a[1],-a[0]],sub=(a,b)=>add(a,neg(b));
function mul(x,y){let a=x[0]*y[0],b=x[0]*y[1],c=x[1]*y[0],d=x[1]*y[1];return [dn(Math.min(a,b,c,d)),up(Math.max(a,b,c,d))]}
const div=(x,y)=>{if(y[0]<=0)throw Error('den');return mul(x,[dn(1/y[1]),up(1/y[0])])};
const bits=new DataView(new ArrayBuffer(8));
function dy(x){bits.setFloat64(0,x);const b=bits.getBigUint64(0),ex=Number((b>>52n)&2047n),ma=b&((1n<<52n)-1n);return [ex===0?ma:ma+(1n<<52n),ex===0?-1074:ex-1075]}
function leSquare(x,y){const [a,p]=dy(x),[b,q]=dy(y),s=2*p-q;return s>=0?(a*a<<BigInt(s))<=b:a*a<=(b<<BigInt(-s))}
function geSquare(x,y){const [a,p]=dy(x),[b,q]=dy(y),s=2*p-q;return s>=0?(a*a<<BigInt(s))>=b:a*a>=(b<<BigInt(-s))}
const sqrt=x=>{let a=Math.max(0,x[0]),b=Math.max(0,x[1]),l=Math.max(0,dn(Math.sqrt(a))),h=up(Math.sqrt(b));if(!leSquare(l,a)||!geSquare(h,b))throw Error('sqrt enclosure');return [l,h]};
const sq=x=>mul(x,x),pow=(x,n)=>n===0?ONE:mul(x,pow(x,n-1));
const min=Math.min,max=Math.max,clip=x=>[Math.max(x[0],0),Math.min(x[1],1)];

const sqr=x=>{let a=x[0],b=x[1];return [a<=0&&b>=0?0:Math.max(0,dn(Math.min(a*a,b*b))),up(Math.max(a*a,b*b))]};
function fsqrt(a,b){let A=Math.max(0,a),B=Math.max(0,b),l=dn(Math.sqrt(A)),h=up(Math.sqrt(B));l=Math.max(0,l);if(l&&!(l*l>2**-900&&l*l*(1+2**-47)<=A)&&!leSquare(l,A))throw Error('sqrt lower');if(!(h*h>2**-900&&h*h*(1-2**-47)>=B)&&!geSquare(h,B))throw Error('sqrt upper');return [l,h]}

const BETA=div(mul(rat(63),[rat(157,50)[0],rat(22,7)[1]]),rat(256));
let L,R,AL,AR,N,Pp,a,q0;
const ctrB=fsqrt(rat(1,7)[0],rat(1,7)[1]),ctrA=rat(3,7),ctrG=rat(1,3);
function vfun(n,c,side){if(n===0)return 0;if(c===0)return n>0?1:-1;let d=add(sqr([n,n]),sqr([c,c])),dd=fsqrt(d[0],d[1]);if(dd[0]<=0)return side?1:-1;let v=div([n,n],dd);return side?Math.min(1,v[1]):Math.max(-1,v[0]);}
function vbox(n,c){return [vfun(n[0],n[0]>=0?c[1]:c[0],0),vfun(n[1],n[1]>=0?c[0]:c[1],1)];}
function H(s,mode){let R=clip(sub(ONE,s)),q=sqr(R),root=fsqrt(R[0],R[1]);return mode===0?mul(sub(mul(rat(5),s),ONE),mul(q,root)):mul(sub(ONE,mul(rat(7),s)),mul(mul(q,R),root));}
function HB(v){return mul(v,pow(clip(sub(ONE,sqr(v))),3));}
function range(x,c,f){let l=f([x[0],x[0]]),r=f([x[1],x[1]]),mn=Math.min(l[0],r[0]),mx=Math.max(l[1],r[1]);for(let p of c)if(x[0]<=p[1]&&x[1]>=p[0]){let t=f(p);mn=Math.min(mn,t[0]);mx=Math.max(mx,t[1]);}return [mn,mx];}
function calc(){let ans=ZERO,fa=rat(3,2),fp=rat(15,2),fm=rat(15),Y=Array.from({length:N},(_,i)=>{let y=clip([rat(i,N)[0],rat(i+1,N)[1]]),w=clip(sub(ONE,sqr(y))),den=mul(pow(w,4),sqrt(w));return [y,sqr(y),pow(y,3),div(mul(rat(2),den),BETA)];});
for(let i=0;i<N-1;i++){
 let da=i*i+(N-i)**2,db=(i+1)**2+(N-i-1)**2,J=[(2*i<=N&&2*(i+1)>=N)?0.5:rat(Math.min(da,db),N*N)[0],rat(Math.max(da,db),N*N)[1]];
 let m=clip([rat(i*i,da)[0],rat((i+1)**2,db)[1]]),c0=rat(i*(N-i),da),c1=rat((i+1)*(N-i-1),db),c=clip([Math.min(c0[0],c1[0]),(2*i<=N&&2*(i+1)>=N)?0.5:Math.max(c0[1],c1[1])]);
 let F=add(q0,mul(a,m)),F2=pow(F,2),F3=pow(F,3),Q2=pow(q0,2),S=add(add(F3,mul(F2,q0)),add(mul(F,Q2),mul(Q2,q0)));
 let A1=div(mul(fa,mul(a,S)),mul(J,sub(ONE,m))),B1=div(mul(fm,mul(a,F3)),mul(J,sub(ONE,m)));
 let B2=i===0?null:div(mul(fp,mul(a,F3)),mul(J,c));
 let pl=add(Pp,m),mi=sub(Pp,m);
 for(let j=0;j<N;j++){
   let [y,y2,y3,w]=Y[j],vp=vbox(mul(y,pl),c),vm=vbox(mul(y,mi),c);
   let x=add(range(sqr(vp),[ctrA],u=>H(u,0)),range(sqr(vm),[ctrA],u=>H(u,0)));
   let term1=mul(mul(rat(2),mul(A1,y3)),x);
   let vlo=[Math.min(vp[0],vm[0]),Math.max(vp[1],vm[1])],y1=range(sqr(vlo),[ctrG],u=>H(u,1)),term2=mul(mul(rat(2),mul(B1,y3)),y1);
   if(B2){let dp=range(vp,[ctrB,neg(ctrB)],HB),dm=range(vm,[ctrB,neg(ctrB)],HB),p2=mul(mul(rat(2),mul(B2,y2)),sub(dp,dm));term2=[Math.max(term2[0],p2[0]),Math.min(term2[1],p2[1])];}
   ans=add(ans,mul(w,add(term1,term2)));
 }
}
let m0=rat((N-1)**2,(N-1)**2+1),tail=sub(ONE,m0),sep=sub(m0,Pp),capH=div(rat(6,5),pow(sep,3)),capP=div(rat(2,5),sqr(sep)),fhi=add(ONE,mul(a,rat(1,2))),err=mul(tail,add(mul(rat(2),mul(capH,pow(fhi,4))),mul(rat(4),mul(a,mul(pow(fhi,3),capP)))));
let p2=sqr(Pp),p3=mul(p2,Pp),base=mul(pow(q0,4),div(add(add(rat(12),mul(rat(63),Pp)),add(mul(rat(110),p2),mul(rat(64),p3))),mul(rat(21),pow(add(ONE,Pp),7))));
return add(base,add(mul(ans,rat(1,N*N)),[-err[1],err[1]]));
}
function cover(rows,left,right,sleft,sright){let s=sleft;for(let z=0;z<rows.length;){const r=rows[z],t=r[3];if(r[2]!==s)throw Error('source lower endpoint');let p=left;do{let v=rows[z];if(v[0]!==p||v[2]!==s||v[3]!==t)throw Error('passive/source cover');p=v[1];z++;}while(z<rows.length&&rows[z][2]===s);if(p!==right)throw Error('passive upper endpoint');s=t;}if(s!==sright)throw Error('source upper endpoint');}
const rows=[[0,200,470,550,256],[200,400,470,550,256],[400,600,470,550,256],[600,800,470,550,256],[800,1000,470,550,256],[1000,1200,470,550,256],[1200,1400,470,550,256],[1400,1600,470,550,256],[1600,1800,470,550,256],[1800,2000,470,550,256],[2000,2200,470,550,256],[2200,2400,470,550,256],[2400,2600,470,550,256],[2600,2800,470,550,256],[2800,3000,470,550,256],[3000,3200,470,550,256],[3200,3400,470,550,256],[3400,3600,470,550,256],[3600,3800,470,550,256],[3800,4000,470,550,256],[4000,4200,470,550,256],[4200,4400,470,550,256],[4400,4600,470,550,256],[4600,4800,470,550,256],[4800,5000,470,550,256],[5000,5200,470,550,256],[5200,5400,470,550,256],[5400,5500,470,550,256],[0,200,550,630,256],[200,400,550,630,256],[400,600,550,630,256],[600,800,550,630,256],[800,1000,550,630,256],[1000,1200,550,630,256],[1200,1400,550,630,256],[1400,1600,550,630,256],[1600,1800,550,630,256],[1800,2000,550,630,256],[2000,2200,550,630,256],[2200,2400,550,630,256],[2400,2600,550,630,256],[2600,2800,550,630,256],[2800,3000,550,630,256],[3000,3200,550,630,256],[3200,3400,550,630,256],[3400,3600,550,630,256],[3600,3800,550,630,256],[3800,4000,550,630,256],[4000,4200,550,630,256],[4200,4400,550,630,256],[4400,4600,550,630,256],[4600,4800,550,630,256],[4800,5000,550,630,256],[5000,5200,550,630,256],[5200,5400,550,630,256],[5400,5500,550,630,256],[0,200,630,710,256],[200,400,630,710,256],[400,600,630,710,256],[600,800,630,710,256],[800,1000,630,710,256],[1000,1200,630,710,256],[1200,1400,630,710,256],[1400,1600,630,710,256],[1600,1800,630,710,256],[1800,2000,630,710,256],[2000,2200,630,710,256],[2200,2400,630,710,256],[2400,2600,630,710,256],[2600,2800,630,710,256],[2800,3000,630,710,256],[3000,3200,630,710,256],[3200,3400,630,710,256],[3400,3600,630,710,256],[3600,3800,630,710,256],[3800,4000,630,710,256],[4000,4200,630,710,256],[4200,4400,630,710,256],[4400,4600,630,710,256],[4600,4800,630,710,256],[4800,5000,630,710,256],[5000,5200,630,710,256],[5200,5400,630,710,256],[5400,5500,630,710,256],[0,200,710,790,256],[200,400,710,790,256],[400,600,710,790,256],[600,800,710,790,256],[800,1000,710,790,256],[1000,1200,710,790,256],[1200,1400,710,790,256],[1400,1600,710,790,256],[1600,1800,710,790,256],[1800,2000,710,790,256],[2000,2200,710,790,256],[2200,2400,710,790,256],[2400,2600,710,790,256],[2600,2800,710,790,256],[2800,3000,710,790,256],[3000,3200,710,790,256],[3200,3400,710,790,256],[3400,3600,710,790,256],[3600,3800,710,790,256],[3800,4000,710,790,256],[4000,4200,710,790,256],[4200,4400,710,790,256],[4400,4600,710,790,256],[4600,4800,710,790,256],[4800,5000,710,790,256],[5000,5200,710,790,256],[5200,5400,710,790,256],[5400,5500,710,790,256],[0,200,790,870,256],[200,400,790,870,256],[400,600,790,870,256],[600,800,790,870,256],[800,1000,790,870,256],[1000,1200,790,870,256],[1200,1400,790,870,256],[1400,1600,790,870,256],[1600,1800,790,870,256],[1800,2000,790,870,256],[2000,2200,790,870,256],[2200,2400,790,870,256],[2400,2600,790,870,256],[2600,2800,790,870,256],[2800,3000,790,870,256],[3000,3200,790,870,256],[3200,3400,790,870,256],[3400,3600,790,870,256],[3600,3800,790,870,256],[3800,4000,790,870,256],[4000,4200,790,870,256],[4200,4400,790,870,256],[4400,4600,790,870,256],[4600,4800,790,870,256],[4800,5000,790,870,256],[5000,5200,790,870,256],[5200,5400,790,870,256],[5400,5500,790,870,256],[0,200,870,900,256],[200,400,870,900,256],[400,600,870,900,256],[600,800,870,900,256],[800,1000,870,900,256],[1000,1200,870,900,256],[1200,1400,870,900,256],[1400,1600,870,900,256],[1600,1800,870,900,256],[1800,2000,870,900,256],[2000,2200,870,900,256],[2200,2400,870,900,256],[2400,2600,870,900,256],[2600,2800,870,900,256],[2800,3000,870,900,256],[3000,3200,870,900,256],[3200,3400,870,900,256],[3400,3600,870,900,256],[3600,3800,870,900,256],[3800,4000,870,900,256],[4000,4200,870,900,256],[4200,4400,870,900,256],[4400,4600,870,900,256],[4600,4800,870,900,256],[4800,5000,870,900,256],[5000,5200,870,900,256],[5200,5400,870,900,256],[5400,5500,870,900,256]];
cover(rows,0,5500,470,900);
let args=process.argv.slice(2);if(process.argv[1]&&/^\d+$/.test(process.argv[1]))args=process.argv.slice(1);
for(const id of args.length?args.map(Number):rows.map((_,i)=>i+1)){let l,u;[L,R,AL,AR,N,l,u]=rows[id-1];Pp=[rat(L,10000)[0],rat(R,10000)[1]];a=[rat(AL,1000)[0],rat(AR,1000)[1]];q0=sub(ONE,mul(rat(1,2),a));const v=calc();if(v[0]<=rat(7,25)[1])throw Error("passive row "+id);console.log(JSON.stringify([id,v]));}
