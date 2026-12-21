
const R=(a,b=1n)=>[BigInt(a),BigInt(b)];
const add=(a,b)=>[a[0]*b[1]+b[0]*a[1],a[1]*b[1]];
const neg=a=>[-a[0],a[1]];
const mul=(a,b)=>[a[0]*b[0],a[1]*b[1]];
const div=(a,b)=>mul(a,[b[1],b[0]]);
const cmp=(a,b)=>a[0]*b[1]-b[0]*a[1];
const pow=(a,n)=>[a[0]**BigInt(n),a[1]**BigInt(n)];
const ch=(n,k)=>{let p=1n;for(let j=0;j<k;j++)p=p*BigInt(n-j)/BigInt(j+1);return R(p);};
const poch=(a,n)=>{let x=R(1);for(let j=0;j<n;j++)x=mul(x,add(a,R(j)));return x;};
const beta=(i,j)=>div(mul(poch(R(5),i),poch(R(3,2),j)),poch(R(13,2),i+j));
const qpow=i=>mul(R(4,5),add(div(poch(R(1,2),i),poch(R(2),i)),div(poch(R(1,2),i+1),poch(R(2),i+1))));
function LM(n,j){let out=R(0);for(let k=0;k<=n;k++)for(let i=0;i<=j;i++)out=add(out,mul(mul(mul(mul(mul(pow(R(4),n),ch(2*n,2*k)),ch(j,i)),beta(2*k+j-i,2*n-2*k+i)),qpow(k)),R(1,2*(n-k+i)+1)));return out;}
const l=[R(84,100),R(143,100),R(310,100)],b=[R(88,100),R(90,100),R(91,100)];
const P=Array.from({length:8},()=>R(0));P[0]=R(-33,26);
for(let n=1;n<=3;n++){
 if(cmp(LM(n,0),l[n-1])<=0n||cmp(div(LM(n,1),LM(n,0)),b[n-1])>=0n)throw Error("active moments");
 let row=mul(div(poch(R(3,2),2*n),poch(R(1),2*n)),l[n-1]);
 for(let j=0;j<=5;j++){let k=n-1+j;P[k]=add(P[k],row);row=mul(row,mul(neg(b[n-1]),R(3+4*n+2*j,2*(j+1))));}
}
for(let i=0;i<=7;i++){let z=R(0);for(let j=0;j<=i;j++)z=add(z,mul(P[j],mul(pow(R(19,100),j),div(ch(i,j),ch(7,j)))));if(cmp(z,R(13,1000))<=0n)throw Error("positive Bernstein");}
function uMoment(j){return mul(R(1,2**(j+1)),add(add(R(1,j+1),R(-3,2*(j+2))),R(1,2*(j+3))));}
function activePoly(s){let out=div(uMoment(2),pow(s,3));for(let j=0;j<P.length;j++)out=add(out,div(mul(P[j],uMoment(4+2*j)),pow(s,5+2*j)));return mul(R(80,2079),out);}

const pa=R(157,50);
const I1=add(mul(R(9,64),pa),R(-1,6)),I2=add(mul(R(85,768),pa),R(-17,144));
// I2/I1 is decreasing in pi; lower pi use 157/50.
const Pimax=R(157,50);
const top=add(mul(R(85,768),Pimax),R(-17,144)),
      bot=add(mul(R(9,64),Pimax),R(-1,6));
if(cmp(div(top,bot),R(21,25))>=0n)throw Error("V mean");
const X0=R(864,1225), rtUpper=R(21,25);
if(cmp(pow(rtUpper,2),X0)<=0n)throw Error("scalar lower-limit root");
let sc=div(mul(R(2),add(R(1),neg(div(R(1),pow(add(R(1),X0),4))))),rtUpper);
for(let j=18;j<=80;j++)sc=add(sc,div(R(4,5),pow(add(R(1),pow(R(j,20),2)),5)));
if(cmp(sc,R(2288,1000))<=0n)throw Error("scalar lower bound");
let C=[R(14,11),R(49,50),R(2,3),R(19,11),R(2048,3465),R(87,100),R(37,20000),R(2288,1000)].reduce(mul,R(1));
if(cmp(C,R(312,100000))<=0n)throw Error("native defect");
let err=div([R(40,2079),R(15,8),R(4),add(R(1,39),mul(R(8,13),R(59,250)))].reduce(mul,R(1)),add(R(1),R(-21,1225)));
if(cmp(err,R(2648,100000))>=0n)throw Error("angular remainder");
if(cmp(add(R(624,100000),neg(mul(R(5296,100000),R(4,35)))),R(1,5500))<=0n)throw Error("strict final bound");
console.log("Actual reciprocal quotient < -v/5500 for 0<v≤4/35.");

for(let i=0;i<=7;i++){let z=R(0);for(let j=0;j<=i;j++)z=add(z,mul(P[j],mul(pow(R(1,64),j),div(ch(i,j),ch(7,j)))));if(cmp(z,R(285,1000))<=0n)throw Error("active fine-range Bernstein");}
if(cmp(mul(R(80,2079),R(285,1000)),R(1096,100000))<=0n)throw Error("active margin");
const a4=R(27,32),root4=R(919,1000);
if(cmp(pow(root4,2),a4)<=0n)throw Error("scalar root at 4");
let S4=div(mul(R(2),add(R(1),neg(div(R(1),pow(add(R(1),a4),4))))),root4);
for(let j=20;j<=80;j++)S4=add(S4,div(R(4,5),pow(add(R(1),pow(R(j,20),2)),5)));
if(cmp(S4,R(2103,1000))<=0n)throw Error("scalar cutoff at 4");
const C4=[R(14,11),R(49,50),R(2,3),R(19,11),R(2048,3465),R(87,100),R(37,20000),R(2103,1000)].reduce(mul,R(1));
if(cmp(C4,R(287,100000))<=0n)throw Error("native defect at 4");
const err4=div([R(40,2079),R(15,8),R(4),add(R(1,39),mul(R(8,13),R(59,250)))].reduce(mul,R(1)),add(R(1),R(-21,256)));
if(cmp(err4,R(2687,100000))>=0n)throw Error("angular remainder at 4");
if(cmp(add(R(574,100000),neg(mul(R(4278,100000),R(1,8)))),R(1,2600))<=0n)throw Error("strict final bound at 4");
console.log("Actual reciprocal quotient < -v/2600 for 0<v≤1/8.");
