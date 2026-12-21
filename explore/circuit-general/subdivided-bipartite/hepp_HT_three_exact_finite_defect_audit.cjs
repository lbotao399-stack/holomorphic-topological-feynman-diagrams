
const mod=101, n=3,DIM=12, MASK=16;
const m=x=>((x%mod)+mod)%mod;
const zero=()=>Array(DIM*DIM).fill(0);
const add=(x,y)=>x.map((z,i)=>m(z+y[i]));
const sc=(x,s)=>x.map(z=>m(z*s));
const prod=(x,y)=>{let z=zero();for(let i=0;i<DIM;i++)for(let k=0;k<DIM;k++)if(x[i*DIM+k])for(let j=0;j<DIM;j++)z[i*DIM+j]+=x[i*DIM+k]*y[k*DIM+j];return z.map(m)};
const E=(i,j,L)=>{let z=zero();for(let k=0;k<n;k++)for(let l=0;l<n;l++)z[(i*n+k)*DIM+j*n+l]=m(L[k*n+l]);return z};
const sign=s=>((s===1||s===2)?-1:1);
const str=x=>m(Array.from({length:DIM},(_,i)=>sign(i/n|0)*x[i*DIM+i]).reduce((a,b)=>a+b,0));
const I3=[1,0,0,0,1,0,0,0,1], diag=(a,b,c)=>[a,0,0,0,b,0,0,0,c], lift=(a)=>Array.from({length:4},(_,i)=>E(i,i,a)).reduce(add);
const mk=(idx,cut,L)=>{let z=zero();for(let a=0;a<4;a++){let k=1<<idx;if(Boolean(a&k)!==cut)continue;let b=a^k;z=add(z,sc(E(b,a,L),idx===1&&(a&1)?-1:1));}return z};
const wedge=(i,L)=>mk(i,false,L), cut=(i,L)=>mk(i,true,L);
const poly=()=>Array.from({length:MASK},zero), unit=()=>{let p=poly();p[0]=lift(I3);return p;}, atom=(i,a)=>{let p=poly();p[i]=a;return p;};
const plus=(x,y)=>x.map((z,i)=>add(z,y[i])), scl=(x,s)=>x.map(z=>sc(z,s));
const pp=(x,y)=>{let z=poly();for(let i=0;i<MASK;i++)if(x[i].some(Boolean))for(let j=0;j<MASK;j++)if(!(i&j)&&y[j].some(Boolean))z[i|j]=add(z[i|j],prod(x[i],y[j]));return z;};
const l=(x,y)=>pp(atom(0,x),y), r=(x,y)=>pp(x,atom(0,y));
const inv=(x)=>{let r=unit(),p=r;for(let j=1;j<=4;j++){p=pp(p,x);r=plus(r,scl(p,(-1)**j));}return r;};
const run=(seed,flat)=>{let rnd=()=>{seed=(1664525*seed+1013904223)>>>0;return (seed>>9)%13;};let random=()=>Array.from({length:9},rnd);
let F=poly(); for(let j=0;j<3;j++)F[1<<j]=lift(random());
const Q=add(wedge(0,diag(1,2,3)),wedge(1,diag(3,1,4)));let P=flat?cut(0,diag(1,51,34)):add(cut(0,random()),cut(1,random()));
if(flat){const Z=prod(cut(0,random()),cut(1,I3));P=add(P,add(prod(Q,Z),sc(prod(Z,Q),-1)));}const K=add(prod(Q,P),prod(P,Q));
const chi=atom(8,wedge(1,I3));let v=chi, z=plus(l(Q,F),scl(r(F,Q),-1));
for(let i=1;i<=3;i++){v=plus(v,scl(z,[0,1,51,17][i]));z=plus(pp(z,F),scl(pp(F,z),-1));}
const T=l(P,v),R=inv(T),S=inv(r(v,P));
let pow=unit(),parts=[];
for(let i=1;i<=4;i++){pow=pp(pow,T);parts.push(m(str(pow[15])*[0,1,50,34,25][i]));}
const defect=str(pp(pp(R,l(add(K,sc(lift(I3),-1)),S)),F)[15]);
const direct=str(pp(R,l(P,plus(plus(l(Q,F),scl(r(F,Q),-1)),plus(pp(v,F),scl(pp(F,v),-1)))))[15]);
let pair=[3,5,6].map(i=>{let x=v.map((z,j)=>j===i?zero():z), p=l(P,x);return m(parts[2]-34*str(pp(pp(p,p),p)[15]));});
return {parts,defect,direct,pair,completed:m(parts.reduce((a,b)=>a+b,0))};};

for(let i=1;i<=7;i++){let a=run(i,true),b=run(i,false);if(a.completed||a.direct||a.defect||b.direct!==b.defect||m(3*b.completed)!==b.direct)throw Error("Ward sign failure");}
let a=run(81,true),b=run(81,false);if(JSON.stringify(a.parts)!==JSON.stringify([0,0,24,77])||JSON.stringify(a.pair)!==JSON.stringify([95,77,54])||b.direct!==3||b.defect!==3)throw Error("receipt mismatch");console.log(JSON.stringify({flat:a,finite:b},null,2));
