const assert=require('node:assert/strict');
const text=()=>{};
const symbol=(()=>{

const sep=',', key=w=>w.join(sep), word=k=>k?k.split(sep):[], M=()=>new Map(), add=(m,k,c)=>{let z=(m.get(k)||0)+c;if(z)m.set(k,z);else m.delete(k);};
function ax(M,A,a=1){for(const[k,c]of A)add(M,k,a*c);return M;}
function app(A,z){let R=M();for(const[k,c]of A)add(R,key([...word(k),z]),c);return R;}
function letters(A,zs){let R=M();for(const[z,c]of zs)ax(R,app(A,z),c);return R;}
const one=new Map([['',1]]);
function sh(A,B){let R=M();function walk(a,b,u,c){if(!a.length||!b.length){add(R,key([...u,...a,...b]),c);return;}walk(a.slice(1),b,[...u,a[0]],c);walk(a,b.slice(1),[...u,b[0]],c);}
 for(const[k,c]of A)for(const[j,d]of B)walk(word(k),word(j),[],c*d);return R;}
const singleton=(w,c=1)=>new Map([[key(w),c]]);
const ePairs=new Map([
 ['0:f',[['0',-1]]],['0:a',[['m1',1],['0',-1]]],['b:f',[['p1',1],['0',-1]]],['b:a',[['0',-1]]],['1:f',[['A',1],['0',-1]]],['1:a',[['B',1],['0',-1]]],
]);
function diffE(a,b){return ePairs.get(a+':'+b)??ePairs.get(b+':'+a)??[];}
function ratio(a,b,c,d,F){let R=M();for(const[z,v]of F(a,b))add(R,z,v);for(const[z,v]of F(c,d))add(R,z,-v);return [...R];}
function qdiff(w,F){let R=[];for(let i=0;i<w.length;i++){let a=w[i],b=w[i+1]??'1',c=w[i-1]??'0';let dr=ratio(b,a,c,a,F);if(dr.length)R.push([w.filter((_,j)=>i!==j),dr]);}return R;}

const cFixed={'0':0,'m1':-1,'1':1}, bFixed={'0':0,m1:-1,p1:1,m1h:-0.5};
function diffKq(a,b){
 if(a===b)return [];if(a!=='1'&&b!=='1')return [['0',1]];
 const z=a==='1'?b:a;return z==='0'?[]:[[({a:'B',b:'m1',f:'A'})[z],1]];
}
function diffEtaK(a,b){
 if(a===b||a==='inf'||b==='inf')return [];
 if(a!=='A'&&a!=='B')[a,b]=[b,a];
 if(a==='A'&&b==='B'||a==='B'&&b==='A')return [['0',2],['m1',-1]];
 if(a==='A'){if(b==='Z')return [['T',1]];const c=cFixed[b];return [[({'0':'0','-1':'p1','1':'m1'})[c],1]];}
 if(a==='B'){if(b==='Z')return [['P',1],['m1',-1]];const c=cFixed[b],x=({'0':'0','1':'m1h'})[c];return x?[[x,1],['m1',-1]]:[['m1',-1]];}
 return [];
}
function diffBetaEta(a,b){
 if(a===b||a==='inf'||b==='inf')return [];
 if(a!=='P'&&a!=='T')[a,b]=[b,a];
 if(a==='P'&&b==='T'||a==='T'&&b==='P')return [['0',2],['m1',-1]];
 if(a==='P'){return [[b,1]];}
 if(a==='T'){let x=({'0':'0','m1':'m1h','m1h':'m1t'})[b];return x?[[x,1],['m1',-1]]:[['m1',-1]];}
 return [];
}
function deQ1(a,b){return diffE(a,b).map(([z,v])=>[z==='A'?'m1':z==='B'?'m1h':z,v]);}
const qCache=M(), kCache=M(), bCache=M(), Kstate=M(), Estate=M(), Qestate=M();
function qBetaSymbol(w){let k=key(w);if(!w.length)return one;if(qCache.has(k))return qCache.get(k);let R=M();for(const[u,d]of qdiff(w,deQ1))ax(R,letters(qBetaSymbol(u),d));qCache.set(k,R);return R;}
function gc(w,F,left,right,recur){
 let R=M();for(let i=0;i<w.length;i++){let a=w[i],b=w[i+1]??right,c=w[i-1]??left,dr=ratio(b,a,c,a,F);if(dr.length)ax(R,letters(recur(w.filter((_,j)=>i!==j)),dr));}return R;
}
function kBetaSymbol(w){let k=key(w);if(!w.length)return one;if(kCache.has(k))return kCache.get(k);let R=gc(w,diffEtaK,'1','inf',kBetaSymbol);kCache.set(k,R);return R;}
function etaBetaSymbol(w){let k=key(w);if(!w.length)return one;if(bCache.has(k))return bCache.get(k);let R=gc(w,diffBetaEta,'P','inf',etaBetaSymbol);bCache.set(k,R);return R;}
function Extend(R,A,d,m){for(const[z,c]of A){let [p,u,v]=z.split('|');for(const[a,b]of d)add(R,p+'|'+u+'|'+key([...word(v),a]),m*c*b);}}
function kEstate(w,r,typ){let k=typ+':'+r+':'+key(w);if(Kstate.has(k))return Kstate.get(k);
 let R=new Map([[r+'|'+key(w)+'|',1]]);
 for(const[u,d]of qdiff(w,diffKq))Extend(R,kEstate(u,r,typ),d,1);
 if(r)Extend(R,kEstate(w,r-1,typ),[['0',typ==='C'?1:-1]],r);
 Kstate.set(k,R);return R;}
function qEstate(w,r,typ){let k=typ+':'+r+':'+key(w);if(Qestate.has(k))return Qestate.get(k);
 let R=new Map([[r+'|'+key(w)+'|',1]]);
 for(const[u,d]of qdiff(w,deQ1))Extend(R,qEstate(u,r,typ),d,1);
 if(r)Extend(R,qEstate(w,r-1,typ),typ==='C'?[['m1',-1]]:[['0',1]],r);
 Qestate.set(k,R);return R;}
function etaEstate(w){let k=key(w);if(Estate.has(k))return Estate.get(k);
 let R=new Map([['0|'+k+'|',1]]);
 for(let i=0;i<w.length;i++){let a=w[i],b=w[i+1]??'inf',c=w[i-1]??'1',dr=ratio(b,a,c,a,diffEtaK);if(dr.length)Extend(R,etaEstate(w.filter((_,j)=>i!==j)),dr,1);}
 Estate.set(k,R);return R;}
function qTerms(i){
 let R=[];
 if(i===1){
   for(const[y,u]of [['b',1],['a',-1]])for(const[x,v]of [['0',1],['a',-1]])for(const[z,s]of [['0',1],['b',-1]])R.push([[y,x,z],0,-u*v*s]);
 } else if(i===3){
   for(const[y,u]of [['b',1],['f',1]])for(const[x,v]of [['0',1],['a',1]])R.push([[y,x,'b'],0,u*v]);
   for(const a of ['0','a']){
     R.push([[a,'b'],1,1]);
     for(const b of ['0','a'])R.push([[a,b,'b'],0,-1]);
   }
   R.push([['b'],2,-0.5]);
 } else {
   // dPhi2=sum log-complement * dlog R - differential log product
   let add2=(ys,xs,s)=>{for(const[y,u]of ys)for(const[x,v]of xs)R.push([[y,x,'0'],0,s*u*v]);};
   add2([['0',1],['a',1],['b',-1],['f',-1]],[['b',-1],['f',-1]],1);
   add2([['a',1],['b',-1]],[['0',1],['b',-1]],1);
   add2([['0',1],['f',-1]],[['f',-1]],-1);
   add2([['b',1],['a',-1]],[['a',-1]],1);
   add2([['b',1],['a',-1]],[['f',1],['a',-1]],-1);
   add2([['f',1],['a',-1]],[['b',1],['a',-1]],-1);
   R.push([['b','0'],1,-1]);
 } return R;
}


function TSymbol(i){
 let raw=M(),out=M(),typ=i===3?'C':'L';
 for(const[w,r,c]of qTerms(i))ax(raw,kEstate(w,r,typ),c);
 for(const [enc,e] of raw){
  let [p,u,v]=enc.split('|');p=+p;
  let Q=qEstate(word(u),p,typ), K=sh(singleton(word(v)),singleton(['Z']));
  for(const [kw,a] of K){
   const F=etaEstate([...word(kw),'B']);
   for(const [x,b]of Q) for(const [y,c]of F){
    let [n,qw,qe]=x.split('|'),[_,kr,ke]=y.split('|');n=+n;
    let SQ=qBetaSymbol(word(qw)),SK=kBetaSymbol(word(kr).map(x=>x==='Z'?'B':x));
    if(n){let Y=one;while(n--)Y=sh(Y,singleton([typ==='C'?'m1':'0'],typ==='C'?-1:1));SQ=sh(SQ,Y);}
    const coef=sh(SQ,SK);
    for(const [ew,d] of sh(singleton(word(qe)),singleton(word(ke)))){
     const SE=etaBetaSymbol([...word(ew),'m1']);
     ax(out,sh(coef,SE),-a*b*c*d*e);
    }
   }
  }
 }
 return out;
}

function dC(a,b){
 if(a===b||a==='inf'||b==='inf')return [];
 if(a!=='Z'&&b!=='Z')return [];
 let z=a==='Z'?b:a,x=({'0':'0','m1h':'p1'})[z];
 return x?[[x,1],['m1',-1]]:[['m1',-1]];
}
const cCache=M();
function cSymbol(w){let k=key(w);if(!w.length)return one;if(cCache.has(k))return cCache.get(k);let R=gc(w,dC,'inf','0',cSymbol);cCache.set(k,R);return R;}
const C=[1,2,3].map(i=>{let R=M();for(const [k,v] of TSymbol(i))ax(R,cSymbol([...word(k),'m1','Z']),v);return R;});
const rows=[...new Set(C.flatMap(a=>[...a.keys()]))].filter(x=>word(x).includes('p1')).map(k=>[k,C.map(a=>a.get(k)||0)]);
text({sizes:C.map(x=>x.size),bad:rows.length,rows:rows.slice(0,26)});
return {k:C.map(a=>[...a]),rows};


})();
const ws=['0,p1,p1,m1,p1,m1,p1,m1','0,p1,m1,0,m1,0,m1,m1','0,p1,m1,p1,0,p1,m1,m1'];
const matrix=ws.map(k=>symbol.rows.find(x=>x[0]===k)?.[1]);
assert.deepEqual(matrix,[[-1,0,1],[0,5,1],[0,-1,0]]);
const [[a0,b,c],[d,e,f],[g,h,i]]=matrix;
const det=a0*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g);
assert.equal(det,-1);
const dodgsons=(()=>{

const E=[[0,1],[0,2],[0,3],[0,4],[0,5],[0,6],[1,2],[2,3],[3,4],[4,5],[5,6],[6,1]];
const ord=[1,6,7,2,8,3,9,4,10,5,11,0],all=4095,verts=[1,2,3,4,5,6];
let pc=new Uint8Array(4096);for(let i=1;i<4096;i++)pc[i]=pc[i>>1]+(i&1);
const rows=E.map(([a,b])=>verts.map(x=>Number(x===a)-Number(x===b)));
function idet(A){let z=0;function d(j,m,p,s){if(j===A.length){z+=p*s;return;}for(let k=0;k<A.length;k++)if(!(m>>k&1)&&A[j][k]){let n=pc[m>>(k+1)];d(j+1,m|(1<<k),p*A[j][k],n%2?-s:s);}}d(0,0,1,1);return z;}
let det=new Int8Array(4096);for(let k=0;k<=all;k++)if(pc[k]===6)det[k]=idet(rows.filter((_,j)=>k>>j&1));
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
function roots(i,weights){
 const pre=ord.slice(0,i),target=ord[i],rest=ord.slice(i),out=rest.reduce((s,j)=>s|(1<<j),0),sets=[];
 for(let s=out;;s=(s-1)&out){sets.push(s);if(!s)break;}
 let R=new Map(),total=0;
 for(let m=0;m<4**i;m++){
  let I=0,J=0;
  for(let n=0;n<i;n++){let z=m>>(2*n)&3;if(z&1)I|=1<<pre[n];if(z&2)J|=1<<pre[n];}
  let l=pc[I];if(l!==pc[J]||6-l<0||6-l>rest.length)continue;
  let a=0,b=0;
  for(const S of sets)if(pc[S]===6-l){
   let s=det[all&~(I|S)]*det[all&~(J|S)];if(!s)continue;
   for(let e of rest)if(S>>e&1){if((pc[I&((1<<e)-1)]+pc[J&((1<<e)-1)])&1)s*=-1;if(e!==target)s*=weights[e];}
   if(S>>target&1)a+=s;else b+=s;
  }
  if(a||b){total++;if(a){let d=gcd(a,b),r=-b/d,t=a/d;if(t<0){r=-r;t=-t;}
    let k=r+'/'+t;if(!R.has(k))R.set(k,{n:1,I,J,a,b});else R.get(k).n++;}}
 }
 return {i,target,total,roots:[...R].sort((a,b)=>parseFloat(a[0])-parseFloat(b[0]))};
}
const ws=E.map((_,j)=>j===5?2:1);
return [roots(7,ws),roots(8,ws),roots(9,ws),roots(10,ws)];


})();
const last=dodgsons[3];
assert.equal(last.total,20868);
assert.deepEqual(last.roots.map(x=>x[0]),['-1/1','0/1']);
console.log(JSON.stringify({matrix,det,penultimateAlphabet:last.roots.map(x=>x[0]),nonzeroDodgsons:last.total}));
