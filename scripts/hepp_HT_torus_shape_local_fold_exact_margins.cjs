// Exact dyadic replay of final outward fold margins from signed binary64 coefficients.
// The lattice Taylor replay computes these coefficients; IEEE analytical error is added here.
const coeff=[0.000012708965844271402,-6.439733820255972e-8,0.0006101725840316533,0.00004356371869946044,-0.00003310728363896368,-0.0000023450504483457534,-0.0000032620421060145096,0.000001060057937519792,1.2936647893659142e-7,7.461917651572524e-9,1.4841883093968585e-7,-2.579140086396767e-8,-4.324845758712323e-9,-4.181703425394043e-10,-2.1968513314700965e-11,-5.320504869234734e-9,5.113015278408553e-10,1.1299807213740314e-10,1.4307109238935002e-11,1.2519027348858634e-12,6.174132431701202e-14], S=10n**25n,mass=6n,M=70n,R=109n;
const F=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b);
const U=(a,b)=>-F(-a,b);
const max=(a,b)=>a>b?a:b, abs=x=>x<0n?-x:x;
const V=new DataView(new ArrayBuffer(8));
function dyad(x){V.setFloat64(0,x,false);const b=V.getBigUint64(0,false);
 const e=Number((b>>52n)&2047n),s=(b>>63n)?-1n:1n,n=s*((b&((1n<<52n)-1n))+(e?1n<<52n:0n));
 const pow=e?e-1023-52:-1074;return pow<0?[n,1n<<BigInt(-pow)]:[n<<BigInt(pow),1n];}
const C=[];
for(let d=0,k=0;d<=5;d++)for(let i=0;i<=d;i++,k++){
 const [n,q]=dyad(coeff[k]),b=BigInt((d+1)*(d+2)*(d+3)/6);
 const e=U(S*mass*b,10n**8n*40n**BigInt(d)); C.push({i,j:d-i,lo:F(S*n,q)-e,hi:U(S*n,q)+e});
}
const tail=U(S*200n*421n**6n,3n*500n**6n*(M-1n)**3n)+U(S*600n*(M*(M+1n)*(2n*M+1n)/6n),R**6n);
const fall=(a,k)=>k===0?1:k===1?a:a*(a-1);
function evalp(i,j,x,y){
 const arr=new Map();
 for(const c of C){if(c.i<i||c.j<j)continue;const a=c.i-i,b=c.j-j;
 if((x===0&&a)||(y===0&&b))continue;
 const neg=Boolean(x===-1&&a%2)!==Boolean(y===-1&&b%2),key=(x===null?a:0)+','+(y===null?b:0);
 const n=BigInt(fall(c.i,i)*fall(c.j,j))*25000n**BigInt(i)*100n**BigInt(j),d=3n**BigInt(i+j);
 const l=F((neg?-c.hi:c.lo)*n,d),u=U((neg?-c.lo:c.hi)*n,d);
 const old=arr.get(key)||[0n,0n];arr.set(key,[old[0]+l,old[1]+u]);}
 let [lo,hi]=arr.get('0,0')||[0n,0n],off=0n;
 for(const [k,[l,u]] of arr)if(k!=='0,0')off+=max(abs(l),abs(u));
 const remainder=U(S*11n*mass*84n*BigInt(fall(6,i+j))*25000n**BigInt(i)*100n**BigInt(j),10n*40n**6n*3n**BigInt(i+j));
 const t=i?200n*tail:j===1?U(400n*tail,113n):j===2?U(30n*80n**2n*tail,113n**2n):tail;
 return [lo-off-remainder-t,hi+off+remainder+t];
}
const raw={Tt:evalp(1,0,null,null),Txx:evalp(0,2,null,null),left:evalp(0,1,null,-1),right:evalp(0,1,null,1),lo:evalp(0,0,-1,0),hi:evalp(0,0,1,0),slope:evalp(0,1,1,0)};
const face=raw.hi[0]-U(3n*max(abs(raw.slope[0]),abs(raw.slope[1])),100n);
if(raw.Tt[0]<=0n||raw.Txx[0]<=0n||raw.left[1]>=0n||raw.right[0]<=0n||raw.lo[1]>=0n||face<=0n)throw Error("certificate failed");
let report={scale:String(S),tail:String(tail),intervals:Object.fromEntries(Object.entries(raw).map(([k,v])=>[k,v.map(String)])),hiShapeEntireFaceLower:String(face)};
if(typeof console!=="undefined")console.log(JSON.stringify(report));