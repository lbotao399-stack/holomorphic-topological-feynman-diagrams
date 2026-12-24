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

function K1poly(v){return mul(v,sqr(clip(sub(ONE,sqr(v)))))}
function K1dens(v){let r=clip(sub(ONE,sqr(v)));return mul(sqr(r),fsqrt(r[0],r[1]))}
let rt5=fsqrt(rat(1,5)[0],rat(1,5)[1]);
function s2(p){let u=sub(p,ONE),u2=sqr(u),u3=mul(u,u2);
return div(add(add(rat(42),mul(rat(180),u)),add(mul(rat(261),u2),mul(rat(128),u3))),mul(rat(126),pow(p,6)))}
function calc(){let ans=ZERO,f1=add(ONE,mul(a,rat(1,2))),f12=sqr(f1),f13=pow(f1,3),f14=pow(f1,4),Y=Array.from({length:N},(_,i)=>{let y=clip([rat(i,N)[0],rat(i+1,N)[1]]),w=clip(sub(ONE,sqr(y))),den=mul(pow(w,4),sqrt(w));return [y,sqr(y),div(mul(rat(2),den),BETA)];});
for(let i=1;i<N;i++){
 let da=i*i+(N-i)**2,db=(i+1)**2+(N-i-1)**2,J=[(2*i<=N&&2*(i+1)>=N)?0.5:rat(Math.min(da,db),N*N)[0],rat(Math.max(da,db),N*N)[1]];
 let m=clip([rat(i*i,da)[0],rat((i+1)**2,db)[1]]),c0=rat(i*(N-i),da),c1=rat((i+1)*(N-i-1),db),c=clip([Math.min(c0[0],c1[0]),(2*i<=N&&2*(i+1)>=N)?0.5:Math.max(c0[1],c1[1])]),m1=clip(sub(ONE,m));
 let F=add(q0,mul(a,m)),F2=pow(F,2),F3=pow(F,3),S=add(add(F3,mul(F2,f1)),add(mul(F,f12),f13));
 let A1;
 if(i===N-1){let ll=rat(1,N-1);A1=div(mul(rat(3),mul(a,mul(S,[0,ll[1]]))),J);}
 else A1=div(mul(rat(3),mul(a,mul(S,m1))),mul(J,c));
 let B2=div(mul(rat(3),mul(a,F3)),J);
 let pl=add(Pp,m),mi=sub(Pp,m);
 for(let j=0;j<N;j++){
   let [y,y2,w]=Y[j],vp=vbox(mul(y,pl),c),vm=vbox(mul(y,mi),c);
   let x=add(range(vp,[rt5,neg(rt5)],K1poly),range(vm,[rt5,neg(rt5)],K1poly));
   let term1=mul(mul(A1,y2),x);
   let term2=mul(mul(B2,y),sub(range(vm,[ZERO],K1dens),range(vp,[ZERO],K1dens)));
   ans=add(ans,mul(w,add(term1,term2)));
 }
}
let m0=rat(1,1+(N-1)**2),sep=sub(Pp,m0),cap=div(rat(3,10),sqr(sep)),err1=mul(m0,mul(rat(2),mul(cap,pow(f1,4))));
let err2=div(mul(rat(3),mul(a,mul(f13,rat(1,N)))),rat(1,2)); // full y-average <=1 under beta, theta-J >=1/2
let R0=neg(s2(add(ONE,Pp)));
if(R>10000){let plus=s2(Pp);R0=L>=10000?sub(R0,plus):[sub(R0,plus)[0],R0[1]];}
let base=mul(f14,R0),err=add(err1,err2);
return add(base,add(mul(ans,rat(1,N*N)),[-err[1],err[1]]));
}
function cover(rows,left,right,sleft,sright){let s=sleft;for(let z=0;z<rows.length;){const r=rows[z],t=r[3];if(r[2]!==s)throw Error('source lower endpoint');let p=left;do{let v=rows[z];if(v[0]!==p||v[2]!==s||v[3]!==t)throw Error('passive/source cover');p=v[1];z++;}while(z<rows.length&&rows[z][2]===s);if(p!==right)throw Error('passive upper endpoint');s=t;}if(s!==sright)throw Error('source upper endpoint');}
const rows=[[5500,5700,470,550,256],[5700,5900,470,550,256],[5900,6100,470,550,256],[6100,6300,470,550,256],[6300,6500,470,550,256],[6500,6700,470,550,256],[6700,6900,470,550,256],[6900,7100,470,550,256],[7100,7300,470,550,256],[7300,7500,470,550,256],[7500,7700,470,550,256],[7700,7900,470,550,256],[7900,8100,470,550,256],[8100,8300,470,550,256],[8300,8500,470,550,256],[8500,8700,470,550,256],[8700,8900,470,550,256],[8900,9100,470,550,256],[9100,9300,470,550,256],[9300,9500,470,550,256],[9500,9700,470,550,256],[9700,9900,470,550,256],[9900,10000,470,550,256],[5500,5700,550,630,256],[5700,5900,550,630,256],[5900,6100,550,630,256],[6100,6300,550,630,256],[6300,6500,550,630,256],[6500,6700,550,630,256],[6700,6900,550,630,256],[6900,7100,550,630,256],[7100,7300,550,630,256],[7300,7500,550,630,256],[7500,7700,550,630,256],[7700,7900,550,630,256],[7900,8100,550,630,256],[8100,8300,550,630,256],[8300,8500,550,630,256],[8500,8700,550,630,256],[8700,8900,550,630,256],[8900,9100,550,630,256],[9100,9300,550,630,256],[9300,9500,550,630,256],[9500,9700,550,630,256],[9700,9900,550,630,256],[9900,10000,550,630,256],[5500,5700,630,710,256],[5700,5900,630,710,256],[5900,6100,630,710,256],[6100,6300,630,710,256],[6300,6500,630,710,256],[6500,6700,630,710,256],[6700,6900,630,710,256],[6900,7100,630,710,256],[7100,7300,630,710,256],[7300,7500,630,710,256],[7500,7700,630,710,256],[7700,7900,630,710,256],[7900,8100,630,710,256],[8100,8300,630,710,256],[8300,8500,630,710,256],[8500,8700,630,710,256],[8700,8900,630,710,256],[8900,9100,630,710,256],[9100,9300,630,710,256],[9300,9500,630,710,256],[9500,9700,630,710,256],[9700,9900,630,710,256],[9900,10000,630,710,256],[5500,5700,710,790,256],[5700,5900,710,790,256],[5900,6100,710,790,256],[6100,6300,710,790,256],[6300,6500,710,790,256],[6500,6700,710,790,256],[6700,6900,710,790,256],[6900,7100,710,790,256],[7100,7300,710,790,256],[7300,7500,710,790,256],[7500,7700,710,790,256],[7700,7900,710,790,256],[7900,8100,710,790,256],[8100,8300,710,790,256],[8300,8500,710,790,256],[8500,8700,710,790,256],[8700,8900,710,790,256],[8900,9100,710,790,256],[9100,9300,710,790,256],[9300,9500,710,790,256],[9500,9700,710,790,256],[9700,9900,710,790,256],[9900,10000,710,790,256],[5500,5700,790,870,256],[5700,5900,790,870,256],[5900,6100,790,870,256],[6100,6300,790,870,256],[6300,6500,790,870,256],[6500,6700,790,870,256],[6700,6900,790,870,256],[6900,7100,790,870,256],[7100,7300,790,870,256],[7300,7500,790,870,256],[7500,7700,790,870,256],[7700,7900,790,870,256],[7900,8100,790,870,256],[8100,8300,790,870,256],[8300,8500,790,870,256],[8500,8700,790,870,256],[8700,8900,790,870,256],[8900,9100,790,870,256],[9100,9300,790,870,256],[9300,9500,790,870,256],[9500,9700,790,870,256],[9700,9900,790,870,256],[9900,10000,790,870,256],[5500,5700,870,900,256],[5700,5900,870,900,256],[5900,6100,870,900,256],[6100,6300,870,900,256],[6300,6500,870,900,256],[6500,6700,870,900,256],[6700,6900,870,900,256],[6900,7100,870,900,256],[7100,7300,870,900,256],[7300,7500,870,900,256],[7500,7700,870,900,256],[7700,7900,870,900,256],[7900,8100,870,900,256],[8100,8300,870,900,256],[8300,8500,870,900,256],[8500,8700,870,900,256],[8700,8900,870,900,256],[8900,9100,870,900,256],[9100,9300,870,900,256],[9300,9500,870,900,256],[9500,9700,870,900,256],[9700,9900,870,900,256],[9900,10000,870,900,256]];
cover(rows,5500,10000,470,900);
let args=process.argv.slice(2);if(process.argv[1]&&/^\d+$/.test(process.argv[1]))args=process.argv.slice(1);
for(const id of args.length?args.map(Number):rows.map((_,i)=>i+1)){let l,u;[L,R,AL,AR,N,l,u]=rows[id-1];Pp=[rat(L,10000)[0],rat(R,10000)[1]];a=[rat(AL,1000)[0],rat(AR,1000)[1]];q0=sub(ONE,mul(rat(1,2),a));const v=calc();if(v[0]<=rat(2,25)[1])throw Error("passive row "+id);console.log(JSON.stringify([id,v]));}
