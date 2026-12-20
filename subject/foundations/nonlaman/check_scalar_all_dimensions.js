const text = value => console.log(JSON.stringify(value));

function scan(n,D){
 const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 const ix=(i,j)=>i<j?i*(2*n-1-i)/2+j-i-1:ix(j,i);
 let maps=[];
 function gen(a,used){
  if(a.length===n){maps.push(E.map(([i,j])=>ix(a[i],a[j])));return;}
  for(let i=0;i<n;i++)if(!(used>>i&1))gen([...a,i],used|(1<<i));
 }
 gen([],0);
 const nv=E.length,nEdges=D*(n-2)/(D-1),M=1<<nv,seen=new Uint8Array(M>>>3);
 const d=new Int32Array(n);
 const vmask=Array.from({length:nv},(_,e)=>(1<<E[e][0])|(1<<E[e][1]));
 let topologies=0,orbits=0,localZero=0,rigZero=0,ear=0,cases=[];
 function bit(mask){return 31-Math.clz32(mask&-mask);}
 function pc(mask){let x=0;while(mask){mask&=mask-1;x++;}return x;}
 function earr(m){let s=[];for(;m;m&=m-1)s.push(bit(m));return s;}
 for(let m=(1<<nEdges)-1;m<M;){
  const smallest=m&-m,r=m+smallest,next=((((r^m)>>>2)/smallest)|r);
  if(!(seen[m>>>3]>>(m&7)&1)){
   const s=earr(m);d.fill(0);
   for(const j of s){d[E[j][0]]|=1<<E[j][1];d[E[j][1]]|=1<<E[j][0];}
   let adj=1,q=1;
   while(q){
    let a=bit(q);q&=q-1;let b=d[a]&~adj;adj|=b;q|=b;
   }
   if(adj===(1<<n)-1){
    topologies++;const aut=[];
    for(const map of maps){
     let a=0;for(const b of s)a|=1<<map[b];seen[a>>>3]|=1<<(a&7);
     if(a===m)aut.push(map);
    }
    const vertexSets=[];
    for(let J=1;J<(1<<n);J++){
      const k=pc(J);if(k<2)continue;
      const l=s.filter(e=>(vmask[e]&J)===vmask[e]).length;
      if((D-1)*l>D*k-2*D)vertexSets.push([J,l,k]);
    }
    for(let j=0;j<nv;j++){
     if(aut.some(a=>a[j]<j))continue;orbits++;
     const [x,y]=E[j],pinned=vmask[j];
     const elementary=(m>>j&1)||Array.from({length:n},(_,i)=>i).some(i=>i!==x&&i!==y&&pc(d[i])===1);
     if(elementary)localZero++;
     const over=vertexSets.some(([J,l,k])=>(D-1)*l>D*k-D-1-(D-1)*+((J&pinned)===pinned));
     if(over)rigZero++;
     else{
      cases.push([s,pinned]);let A=Array.from(d),U=((1<<n)-1)&~pinned;
      while(U){
       let B=U,z=-1;
       while(B){let b=bit(B);B&=B-1;if(pc(A[b])===2){z=b;break;}}
       if(z<0)break;U&=~(1<<z);for(let i=0;i<n;i++)A[i]&=~(1<<z);
      }
      if(!U)ear++;
     }
     if(elementary&&!over)throw Error("elementary obstruction escaped rank");
    }
   }
  }
  m=next;
 }
 return {n,D,topologies,orbits,localZero,rigZero,surviving:orbits-rigZero,ear,cases,E,M};
}

for(let [n,D] of [[4,3],[6,3],[5,4],[8,4],[6,5]]){
 let s=scan(n,D);delete s.cases;delete s.E;delete s.M;text(s);
}

const prime=65521;
const mod=x=>((x%prime)+prime)%prime;
const inv=[0,1];
for(let i=2;i<prime;i++)inv[i]=mod(-Math.floor(prime/i)*inv[prime%i]);
function dt(M){
 let A=M.map(r=>r.map(mod)),d=1;
 for(let j=0;j<A.length;j++){
  let k=j;while(k<A.length&&A[k][j]===0)k++;if(k===A.length)return 0;
  if(k!==j){[A[k],A[j]]=[A[j],A[k]];d=mod(-d);}
  d=mod(d*A[j][j]);const z=inv[A[j][j]];
  for(let i=j+1;i<A.length;i++){let r=mod(A[i][j]*z); for(let k=j+1;k<A.length;k++)A[i][k]=mod(A[i][k]-r*A[j][k]);}
 }
 return d;
}

function minors(n,D,E,pinned){
 const inV=Array.from({length:n},(_,i)=>i).filter(i=>!(pinned>>i&1));let good=0;
 for(let k=1;k<=32;k++){
  const X=Array.from({length:n},(_,v)=>Array.from({length:D},(_,j)=>((v+1)**(j+2)*(j+3)+k*(j+7)*(v+2)**(D+2))%701));
  let rows=[];
  for(let [a,b] of E){
   const e=X[a].map((x,j)=>x-X[b][j]);let d=e.findIndex(w=>w!==0);if(d<0){rows=[];break;}
   const I=inV.map(j=>+(j===a)- +(j===b));
   for(let j=0;j<D;j++)if(j!==d)rows.push(I.flatMap(s=>e.map((w,t)=>s*(t===j?e[d]:t===d?-e[j]:0))));
  }
  if(rows.length&&dt(rows))good++;
 }
 return good;
}
for(let [n,D]of [[4,3],[6,3],[5,4],[8,4],[6,5]]){
 let r=scan(n,D),bad=0,witness=0;
 for(let [s,p] of r.cases){if(minors(n,D,s.map(i=>r.E[i]),p))witness++;else bad++;}
 const {topologies,orbits,rigZero,surviving}=r;
 if(bad)throw Error("no witness");
 console.log(JSON.stringify({n,D,topologies,orbits,rigZero,surviving,witness}));
}
