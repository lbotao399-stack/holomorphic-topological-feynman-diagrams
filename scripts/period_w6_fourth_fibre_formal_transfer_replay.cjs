const assert=require('node:assert/strict');
const result=(()=>{

const E=[[0,1],[0,2],[0,3],[0,4],[0,5],[0,6],[1,2],[2,3],[3,4],[4,5],[5,6],[6,1]];
const ord=[1,6,7,2,8,3,9,4,10,5,11,0],all=4095,verts=[1,2,3,4,5,6];
let pc=new Uint8Array(4096);for(let i=1;i<4096;i++)pc[i]=pc[i>>1]+(i&1);
const rows=E.map(([a,b])=>verts.map(x=>Number(x===a)-Number(x===b)));
function idet(A){let z=0;function d(j,m,p,s){if(j===A.length){z+=p*s;return;}for(let k=0;k<A.length;k++)if(!(m>>k&1)&&A[j][k]){let n=pc[m>>(k+1)];d(j+1,m|(1<<k),p*A[j][k],n%2?-s:s);}}d(0,0,1,1);return z;}
let det=new Int8Array(4096);for(let k=0;k<=all;k++)if(pc[k]===6)det[k]=idet(rows.filter((_,j)=>k>>j&1));
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);

const names=["g","x","t","v","s","b","y","z","u","w","a","c"];

const P=Array.from({length:5},()=>new Map()), sig=[1,6,7,2];
for(let Q=0;Q<=4095;Q++)if(det[Q]){
 let S=4095-Q,k=sig.reduce((z,e,i)=>z+(S>>e&1)*2**i,0), j=[8,10,12,14,9].indexOf(k);
 if(j>=0){let m=S&~sig.reduce((r,i)=>r+2**i,0);P[j].set(m,(P[j].get(m)||0)+1);}
}
function lin(A,B,C,w){let R=new Map();for(const [X,k]of [[A,w[0]],[B,w[1]],[C,w[2]]])for(const [a,b]of X){let s=(R.get(a)||0)+b*k;if(s)R.set(a,s);else R.delete(a);}return R;}
let [A,B,C,D,F0]=P,G=lin(F0,B,C,[0.5,0.5,-0.5]),H=lin(B,G,G,[1,-1,0]),J=lin(F0,G,G,[1,-1,0]);
let ord0=[8,3,9,4,10,5,11,0];
const cmp=(a,b)=>{for(const n of ord0)if((a>>n&1)!==(b>>n&1))return (a>>n&1)-(b>>n&1);return 0;};
return [A,B,C,D,F0,G,H,J].map(R=>{let [k,c]=[...R].sort(([a],[b])=>cmp(a,b))[0];return [names.filter((_,i)=>k>>i&1).join('*'),c];});


})();
assert.equal(result.length,8);
assert.ok(result.every(x=>x[1]===1));
function quotient(a,b){let s=new Set(a.split('*'));for(const z of b.split('*')){if(s.has(z))s.delete(z);else throw Error('unexpected nonmonomial quotient')} return [...s].join('*');}
for(const [i,j] of [[1,3],[0,7],[0,2],[0,4]])assert.equal(quotient(result[i][0],result[j][0]),'v');
console.log(JSON.stringify({leading:result,allFourRatios:'v'}));
