/* Archive-independent proof of the W5 endpoint order-four numerator zero
 * for every reflection-odd cubic slope and side source.
 * Run with Node.js; no inputs, random checks, or floating-point algebra.
 */

function combinations(xs,k){
 if(!k)return [[]];if(k>xs.length)return [];
 return xs.flatMap((x,i)=>combinations(xs.slice(i+1),k-1).map(z=>[x,...z]));
}
const E=[[0,1],[0,2],[0,3],[0,4],[0,5],[1,2],[2,3],[3,4],[4,5],[5,1]];
const ids=[...E.keys()], ax=2, ix=ids.filter(i=>i!==ax);
function comp(es){
 let l=[0,1,2,3,4,5];for(let e of es){let [u,v]=E[e],p=l[u],q=l[v];if(p===q)return null;l=l.map(h=>h===q?p:h)}
 return l;
}
function basis(h){return new Set(comp(ids.filter(e=>!h.includes(e)))??[]).size===1}
const trees=combinations(ids,5).filter(a=>comp(a)&&new Set(comp(a)).size===1);
const rim=a=>a.filter(e=>e>=5).length;
const cov=(e,f)=>Math.min(...combinations(ids.filter(i=>i!==e&&i!==f),4).filter(p=>basis([...p,e])&&basis([...p,f])).map(rim));
const dirs=[[-5,2,-2,3,-2,4],[0,2,2,0,-2,-2],[0,2,-2,0,2,-2],[0,2,0,0,0,-2]]; // S, diagonal A, orthogonal A, B
function hcost(e,dir){
 return Math.min(...trees.filter(t=>{
 if(!t.includes(e))return false;
 let l=comp(t.filter(j=>j!==e)), k=l[E[e][0]];
 return dirs[dir].reduce((a,v,i)=>a+(l[i]===k?v:0),0)!==0;
 }).map(t=>5-rim(t)));
}

// rail positions in runner cut-state order
const se=[3,4,0,1], re=[7,8,9,5,6];
const covMasks=(e,f)=>combinations(ids.filter(i=>i!==e&&i!==f),4).filter(p=>basis([...p,e])&&basis([...p,f]));
const holMasks=(e,dir)=>trees.filter(t=>{
 if(!t.includes(e))return false;
 let l=comp(t.filter(j=>j!==e)), k=l[E[e][0]];
 return dirs[dir].reduce((a,v,i)=>a+(l[i]===k?v:0),0)!==0;
}).map(t=>ids.filter(e=>!t.includes(e)));
function evaluate(W,dir){
 let sum=x=>x.reduce((S,e)=>S+W[e],0);
 let fc=ids.map(e=>ids.map(f=>Math.max(...covMasks(e,f).map(sum))));
 let fh=dirs.map((_,d)=>ids.map(e=>Math.max(...holMasks(e,d).map(sum))));
 let out=-Infinity;
 for(let A of combinations(ix,4)){
 let H=ix.filter(e=>!A.includes(e));if(!basis([ax,...A])||!basis(H))continue;
 let [a,b,c,d]=A;
 let g=Math.max(fc[a][b]+fc[c][d],fc[a][c]+fc[b][d],fc[a][d]+fc[b][c]);
 let v=Math.max(...combinations(H,3).flatMap(q=>{
 let rem=H.filter(e=>!q.includes(e));return [[0,3],[3,0],[3,3]].map(([a,b])=>q.reduce((s,e)=>s+fh[dir][e],0)+fh[a][rem[0]]+fh[b][rem[1]]);
 }));
 out=Math.max(out,g+v);
 }
 return out;
}
function vec(i,j,s){
 let W=ids.map(e=>0);
 for(let k=i;k<j;k++)W[se[k]]=2*s,W[re[k]]+=s,W[re[k+1]]+=s;
 W[re[i]]++;W[re[j]]++;
 return [W,-13*s*(j-i)]
}


const key=es=>es.reduce((a,e)=>a+(e===ax?0:2**(4*e)),0);
const COL=ids.map(e=>re.map(r=>e>=5?Number(e===r):Number(E[e][1]===E[r][0])-Number(E[e][1]===E[r][1])));
function det(M){if(M.length===1)return M[0][0];return M[0].reduce((s,v,i)=>v?s+(-1)**i*v*det(M.slice(1).map(r=>r.filter((_,j)=>j!==i))):s,0)}
const Cd=new Map;
function cd(e){const k=e.join(",");if(!Cd.has(k))Cd.set(k,det(e.map(i=>COL[i])));return Cd.get(k)}
const HC=dirs.map(src=>ids.map(e=>trees.filter(t=>t.includes(e)).flatMap(t=>{
 const labels=comp(t.filter(j=>j!==e)),k=labels[E[e][0]];
 const c=src.reduce((a,v,i)=>a+(labels[i]===k?v:0),0);return c?[[ids.filter(e=>!t.includes(e)),c]]:[];
})));
const FC=ids.map(e=>ids.map(f=>covMasks(e,f).map(t=>[t,cd([...t,e])*cd([...t,f])])));
const pairs=[[0,2,1],[0,2,-1],[0,4,1],[2,4,1],[2,4,-1],[1,3,1],[1,3,-1]];
function high([i,j,s]){return s===1?i:j}
function lo([i,j,s]){return s===1?j:i}
const queries=[];
for(let [a,b] of combinations(pairs,2)){
 if(high(a)!==high(b)&&lo(a)!==lo(b))continue;
 let [u,i]=vec(...a),[v,j]=vec(...b),V=u.map((x,k)=>x+v[k]);
 queries.push([a,b,V,28-i-j]);
}

function gcd(a,b){for(a=Math.abs(a),b=Math.abs(b);b;)[a,b]=[b,a%b];return a}
function top(terms,V){
 let b=-Infinity,c=new Map;for(const [es,w] of terms){
 const d=es.reduce((s,e)=>s+V[e],0), mon=key(es);
 if(d>b){b=d;c=new Map}
 if(d===b)c.set(mon,(c.get(mon)||0)+w);
 }
 const cs=[...c].filter(x=>x[1]).sort((a,b)=>a[0]-b[0]);
 const g=cs.reduce((a,[_,v])=>gcd(a,v),0)*(cs[0]?.[1]<0?-1:1);
 return [b,g,cs.map(([k,c])=>[k,c/g])];
}

function commonFactors(V){
 let lbl=[0,1,2,3,4,5],out=[];
 for(const w of [...new Set(V)].sort((x,y)=>x-y)){
 const es=ids.filter(e=>V[e]===w);
 const pairs=es.map(e=>E[e].map(v=>lbl[v]));
 function cut(S){
 let l=[0,1,2,3,4,5],rank=0;
 for(let j of S){let [u,v]=pairs[j],x=l[u],y=l[v];if(x===y)continue;l=l.map(z=>z===x?y:z);rank++;}
 return [rank,l];
 }
 const all=pairs.map((_,i)=>i),[r,l]=cut(all);
 const p=new Map;for(let t of combinations(all,r))if(cut(t)[0]===r){
 const k=key(es.filter((_,i)=>!t.includes(i)));p.set(k,(p.get(k)||0)+1);
 }
 lbl=lbl.map(x=>l[x]);
 if(p.size>1)out.push([...p].sort((a,b)=>a[0]-b[0]));
 }
 return out;
}
function dividesMon(k,d){for(let i=0;i<10;i++,k=Math.floor(k/16),d=Math.floor(d/16))if(k%16<d%16)return false;return true}
function divide(P,Q){
 if(!P.length||!Q.length)throw Error("empty polynomials");
 const R=new Map(P),out=[];const [k0,v0]=Q.at(-1);
 while(R.size){
 const k=Math.max(...R.keys()),v=R.get(k);
 if(!dividesMon(k,k0)||v%v0)return null;
 const m=k-k0,c=v/v0;out.push([m,c]);
 for(const [j,b] of Q){
 const r=j+m,next=(R.get(r)||0)-b*c;
 if(!Number.isSafeInteger(next))throw Error('unsafe coefficient in exact polynomial division');
 if(next) R.set(r,next);else R.delete(r);
 }
 }
 return out.reverse();
}
function analyze(V,target,dir,src){
 const fs=commonFactors(V);
 function entry(t){
 let [b,g,p]=top(t,V);const powers=[];
 if(!g)return [b,g,p,fs.map(_=>0)];
 for(const f of fs){let m=0,h;while((h=divide(p,f))){p=h;m++;}powers.push(m);}
 return [b,g,p,powers];
 }
 const termsFor=(e)=>trees.filter(t=>t.includes(e)).flatMap(t=>{const l=comp(t.filter(j=>j!==e)),k=l[E[e][0]],c=src.reduce((a,v,i)=>a+(l[i]===k?v:0),0);return c?[[ids.filter(i=>!t.includes(i)),c]]:[]});
 const fh=src?ids.map(e=>entry(termsFor(e))):HC.map(row=>row.map(entry)),fc=FC.map(row=>row.map(entry));
 let count=0,terms=[];
 for(const A of combinations(ix,4)){
 const H=ix.filter(e=>!A.includes(e));const k=cd([ax,...A])*cd(H)*(-1)**A.flatMap(i=>H.filter(j=>i>j)).length;
 if(!k)continue;
 const [a,b,c,d]=A;
 const pairs=[[fc[a][b],fc[c][d]],[fc[a][c],fc[b][d]],[fc[a][d],fc[b][c]]];
 for(const q of src?[[]]:combinations(H,3)){
 const rem=H.filter(e=>!q.includes(e));
 for(const [a,b] of src?[[0,0]]:[[0,3],[3,0],[3,3]])for(const pair of pairs){
 const blocks=src?[...pair,...H.map(e=>fh[e])]:[...pair,...q.map(e=>fh[dir][e]),fh[a][rem[0]],fh[b][rem[1]]];
 if(blocks.reduce((s,[x])=>s+x,0)!==target)continue;
 let c=-k,fac=fs.map(_=>0),polys=[];
 for(let [_,g,p,pp] of blocks){c*=g;fac=fac.map((x,i)=>x+pp[i]);polys.push(p);}
 if(!Number.isSafeInteger(c))throw Error('unsafe factored coefficient');
 if(c)terms.push([c,fac,polys]);
 }
 }
 }
 if(!terms.length)return {minima:[],termCount:0,factorSizes:[],maxPerTerm:0,terms:[]};
 const minima=fs.map((_,i)=>Math.min(...terms.map(t=>t[1][i])));
 for(const [c,fac,polys] of terms)
 for(const [i,p] of fac.entries())for(let k=minima[i];k<p;k++)polys.push(fs[i]);
 return {minima,termCount:terms.length,factorSizes:fs.map(x=>x.length),maxPerTerm:Math.max(...terms.map(t=>t[2].reduce((p,q)=>p*q.length,1))),terms};
}

function exact(V,t,d,src){
 const {terms,...res}=analyze(V,t,d,src);const total=new Map;
 for(const [c,_,polys] of terms){
 let P=[[0,BigInt(c)]];
 for(const Q of polys.sort((a,b)=>a.length-b.length)){
 const out=new Map;
 for(const [a,p] of P)for(const [b,q] of Q)out.set(a+b,(out.get(a+b)||0n)+p*BigInt(q));
 P=[...out].filter(x=>x[1]);
 }
 for(const [k,c] of P)total.set(k,(total.get(k)||0n)+c);
 }
 return {...res,total:total.size,nz:[...total].filter(x=>x[1]).length};
}

const assert=(b,msg="assertion")=>{if(!b)throw Error(msg)};
const saved=dirs.slice();
dirs[0]=[-5,1,1,1,1,1];for(let d=1;d<4;d++)dirs[d]=[0,1,2,0,-2,-1];
const universalPairs=[];
for(let i=0;i<5;i++)for(let j=i;j<5;j++)for(let s of i===j?[1]:[1,-1]){
 const [V,t]=vec(i,j,s),w=evaluate(V,1)+t;
 assert(w<=14);if(i===j)assert(w<=12);if(w===14)universalPairs.push([i,j,s].join(","));
}
assert(universalPairs.sort().join(";")===pairs.map(p=>p.join(",")).sort().join(";"));
dirs.splice(0,4,...saved);
// Confirm that target degree is a top face even before polarization.
for(let d=0;d<4;d++)dirs[d]=[-5,1,1,1,1,1];
for(const [a,b,V,t] of queries)assert(evaluate(V,1)===t);
dirs.splice(0,4,...saved);
function compositions(n,k){
 if(k===1)return [[n]];
 return Array.from({length:n+1},(_,i)=>compositions(n-i,k-1).map(q=>[i,...q])).flat();
}
const sources=compositions(5,5);
assert(sources.length===126);
for(const [a,b,V,t] of queries){
 let maxTerms=0,maxResidualSize=0;
 for(const q of sources){
 const r=exact(V,t,1,[-5,...q]);
 assert(r.nz===0,JSON.stringify([a,b,q,r]));
 maxTerms=Math.max(maxTerms,r.termCount);
 maxResidualSize=Math.max(maxResidualSize,r.total);
 }
 console.log(JSON.stringify({ladders:[a,b],sources:sources.length,maxTerms,maxResidualSize,nonzero:0}));
}

