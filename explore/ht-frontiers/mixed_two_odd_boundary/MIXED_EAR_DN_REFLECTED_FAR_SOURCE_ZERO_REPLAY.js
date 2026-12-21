const N=+process.argv[2]||2200,M=+process.argv[3]||2200,Z=+process.argv[4]||2400;
if(N<1||M<1||Z<1||N>4096||M>4096||Z>4096)throw Error('unsupported bin count');
const e=5e-13,I=(a,b)=>[a-e,b+e], A=(x,y)=>I(x[0]+y[0],x[1]+y[1]), S=(x,y)=>I(x[0]-y[1],x[1]-y[0]), P=(x,y)=>{const v=[x[0]*y[0],x[0]*y[1],x[1]*y[0],x[1]*y[1]];return I(Math.min(...v),Math.max(...v));}, V=(x,y)=>{if(y[0]<=0)throw Error('den');return P(x,I(1/y[1],1/y[0]));};
const cp=x=>[x,x],pw=(x,n)=>{let v=cp(1);for(let k=0;k<n;k++)v=P(v,x);return v};
function fl(z){return z*z*(12/5+z*z*(-6/5+z*z*(-4/5+z*z*(3/5))))}
function de(r){return r*(315/64+r*(465/32+r*(1275/64+r*(15+r*(6+r)))))/(1+r)**6}
const masses=Array.from({length:Z},(_,k)=>fl((k+1)/Z)-fl(k/Z));
const ends=[];
for(let i=0;i<N;i++){let y0=i/N,y1=(i+1)/N,b0=0,b1=0;for(let j=0;j<Z;j++){b0+=masses[j]*de(y0*j/Z);b1+=masses[j]*de(y1*(j+1)/Z);}
let y2=I(y0*y0,y1*y1);ends.push([y2,P(I(b0-1e-11,b1+1e-11),P(I(2*y0,2*y1),pw(S(cp(1),y2),3)))])}
function panel(b0,b1,diff){let ret=cp(0), bb=I(b0,b1),g=A(cp(1),P(cp(.5),bb));
for(let i=0;i<N;i++){let [ys,weight]=ends[i],rest=S(cp(1),ys),sum=cp(0);
for(let j=0;j<M;j++){let t0=j/M,t1=(j+1)/M, t=I(t0*t0,t1*t1),aux=A(cp(1),t), angular=V(cp(2),aux);
for(let k=0;k<2;k++){if(k===1&&i===0&&j===0) { // corner K=t/(t+y^2) may have any value in [0,1].
}
let m=V(k?cp(1):t,aux);
let K;if(k&&i===0&&j===0)K=[0,1];else if(k)K=I(t0*t0/(t0*t0+((i+1)/N)**2),t1*t1/(t1*t1+(i/N)**2));else K=V(cp(1),A(cp(1),P(ys,t)));
let m0=S(m,cp(.5)),f=A(cp(1),P(bb,m0)),f2=pw(f,2),f3=P(f2,f),g2=pw(g,2),g3=P(g2,g);
let h=A(A(f3,P(f2,g)),A(P(f,g2),g3));
let poly;
if(diff){const dh=A(P(m0,A(P(cp(3),f2),A(P(cp(2),P(f,g)),g2))),P(cp(.5),A(f2,A(P(cp(2),P(f,g)),P(cp(3),g2)))));poly=S(P(cp(4),P(rest,P(f3,m0))),P(ys,A(h,P(bb,dh))));}
else poly=S(P(rest,P(f3,f)),P(ys,P(bb,h)));
sum=A(sum,P(angular,P(K,poly)));}}
ret=A(ret,P(weight,P(cp(1/M),sum)));}
return P(cp(1/N),ret);}

if(process.argv[5]==='slope'){
 for(let j=0;j<20;j++){const b=j/10,res=panel(b,(j+1)/10,true);
 console.log('slope',b,res);if(!(res[1]<-.32))throw Error('no uniform negative slope');}
}else{
 const lower=panel(281/500,281/500,false),upper=panel(567/1000,567/1000,false);
 console.log({lower,upper});if(!(lower[0]>0&&upper[1]<0))throw Error('far zero endpoint not certified');
}
