const PRIME=Number(process.argv[2]||1000003);
const lo=Number(process.argv[3]||1), hi=Number(process.argv[4]||lo);
const SKIP=new Set((process.env.SKIP_Z||'').split(',').filter(Boolean).map(Number));
const ZVALUES=Array.from({length:hi-lo+1},(_,i)=>lo+i).filter(z=>!SKIP.has(z));
const FULLCHECK=process.argv[5]==='check';
const OUTPUT=o=>console.log(JSON.stringify(o.Q??o));
// Node-compatible finite-field exact residue interpolation. Pass global P or use default.
const P=typeof PRIME!=="undefined"?PRIME:1000003;
const input={"edges":[[0,4],[0,6],[0,8],[1,2],[1,5],[1,7],[1,9],[2,3],[2,6],[3,5],[4,7],[4,9],[5,6],[5,8],[6,7],[8,9],[3,4]],"C":[[0,0,0,-1,1,0,0,-1,0,-1,0,0,0,0,0,0,0],[1,-1,0,1,0,-1,0,0,1,0,1,0,0,0,0,0,0],[1,-1,0,1,0,0,-1,0,1,0,0,1,0,0,0,0,0],[0,0,0,-1,1,0,0,0,-1,0,0,0,1,0,0,0,0],[0,1,-1,-1,1,0,0,0,-1,0,0,0,0,1,0,0,0],[0,0,0,1,0,-1,0,0,1,0,0,0,0,0,1,0,0],[0,-1,1,1,0,0,-1,0,1,0,0,0,0,0,0,1,0],[-1,1,0,0,0,0,0,1,-1,0,0,0,0,0,0,0,1]],"I":[2,3,6,7,10,12,14,15]};
const mod=x=>{let y=x%P;return y<0?y+P:y};
function pow(a,e){if(e<0)return pow(pow(a,P-2),-e);let t=1;a=mod(a);while(e){if(e%2)t=t*a%P;a=a*a%P;e=Math.floor(e/2);}return t}
const inv=x=>{if(!x)throw 'inverse zero';return pow(x,P-2)};
const C=input.C, edges=input.edges, E=edges.findIndex(([u,v])=>u===0&&v===4), X=edges.findIndex(([u,v])=>u===0&&v===8), Y=edges.findIndex(([u,v])=>u===1&&v===2);
const cc=edges.map((_,j)=>C.map(row=>row[j]));
const isA=v=>[0,1,2,3,8,9].includes(v);
const flow=edges.map(([u,v])=>Number(isA(u))-Number(isA(v)));
const old=[...Array(16).keys()], I2=new Set(input.I);
const fact=[1];for(let i=1;i<80;i++)fact.push(fact[i-1]*i%P);
const Bn=(n,j)=>j<0||j>n?0:fact[n]*inv(fact[j]*fact[n-j]%P)%P;
const choose=Array.from({length:40},(_,i)=>Array.from({length:i+1},(_,j)=>Bn(i,j)));
function bin(a,k){let p=1;for(let i=0;i<k;i++)p=p*mod(a-i)%P;return p*inv(fact[k])%P}
let Z=1; const CHECK=typeof FULLCHECK==='undefined'?true:FULLCHECK; const half=inv(2), nu=19*half%P;
function det(M,withInv=false){
 const n=M.length, W=M.map((r,i)=>withInv?r.map(mod).concat(Array.from({length:n},(_,j)=>Number(i===j))):r.map(mod));
 let d=1;
 for(let j=0;j<n;j++){
  let i=j;while(i<n&&!W[i][j])i++;if(i===n)return withInv?null:0;
  if(i!==j){[W[i],W[j]]=[W[j],W[i]];d=-d}
  const a=W[j][j], ar=inv(a);d=mod(d*a);
  if(withInv)for(let k=j;k<2*n;k++)W[j][k]=W[j][k]*ar%P;
  for(let i=withInv?0:j+1;i<n;i++){
   if(i===j||!W[i][j])continue;
   const t=withInv?W[i][j]:W[i][j]*ar%P;
   for(let k=j;k<(withInv?2*n:n);k++)W[i][k]=mod(W[i][k]-t*W[j][k]);
  }
 }
 return withInv?[d,W.map(r=>r.slice(n))]:d;
}
function M(x,y,b,z=Z,w=1){
 const mat=Array.from({length:8},()=>Array(8).fill(0));
 for(let j=0;j<17;j++){
  const v=cc[j];let t=j===E?b:(I2.has(j)||j===16?1000:1);
  if(j===X)t=1000*x;if(j===Y)t=1000*y;
  if(j===7)t=1000*z;if(j===12)t=1000*w;
  for(let k=0;k<8;k++)if(v[k])for(let i=0;i<8;i++)if(v[i])mat[i][k]=mod(mat[i][k]+t*v[i]*v[k]);
 }
 return mat;
}
function form(A,i,j){
 let s=0;for(let p=0;p<8;p++)if(cc[i][p])for(let q=0;q<8;q++)if(cc[j][q])s+=A[p][q]*cc[i][p]*cc[j][q];return mod(s)
}
function crdet(mask){
 const cols=old.filter(j=>mask&(1<<j));
 return det(C.map(r=>cols.map(j=>r[j])));
}
const minors=[];
for(let mask=0;mask<65536;mask++){
 let m=mask,n=0;while(m){m&=m-1;n++}if(n!==8)continue;
 let A=crdet(mask);if(!A)continue;
 const B=crdet(65535-mask);if(!B)continue;
 let sign=0,prev=0,src=[],mr=[];
 for(let j=0;j<16;j++)if(mask&(1<<j)){prev++;src.push(j)}else{sign+=prev;mr.push(j)}
 minors.push([src,mr,mod((sign%2?-1:1)*A*B),65535-mask]);
}
if(minors.length!==1240)throw 'signed minors';
const mom=Array.from({length:9},(_,k)=>{
 let s=0;for(let j=0;j<=k;j++)s=mod(s+choose[k][j]*pow(1000,k-j)%P*mod(pow(2,j+2)-2)%P*inv((j+1)*(j+2)%P));return s;
});
const ht=new Float64Array(65536), tick=new Int32Array(65536);let epoch=0;
function bsum(x,y,b){
 const U=det(M(x,y,b),true);if(!U)return null;
 const [D,A]=U,K=Array.from({length:16},()=>Array(16).fill(0)),hh=[], vv=[], yy=[];
 const J=form(A,E,E), Q=mod(1-b*J);
 for(let j=0;j<16;j++){
  hh[j]=form(A,j,E);
  vv[j]=j===E?Q:mod(-b*hh[j]);
  yy[j]=j===E?[J,Q]:[mod(flow[j]+hh[j]),mod(-b*hh[j])];
  for(let k=j+1;k<16;k++)K[j][k]=K[k][j]=form(A,j,k);
 }
 const qq=mod(-b*Q);epoch++;
 function haf(mask){
  if(!mask)return 1;if(tick[mask]===epoch)return ht[mask];
  const first=mask&(-mask),i=31-Math.clz32(first),rest=mask^first;let a=0;
  for(let m=rest;m;m&=m-1){const bb=m&(-m),j=31-Math.clz32(bb);a=(a+K[i][j]*haf(rest^bb))%P}
  tick[mask]=epoch;return ht[mask]=a;
 }
 let sum=0,f=Array(9).fill(0);
 for(const [src,mr,d,mark] of minors){
  let H=qq*haf(mark)%P;
  for(let i=0;i<8;i++){
   const m1=mr[i], a=2*vv[m1]%P;
   if(a)for(let j=i+1;j<8;j++){const m2=mr[j];H=(H+a*vv[m2]%P*haf(mark^(1<<m1)^(1<<m2)))%P;}
  }
  if(!H)continue;
  f.fill(0);f[0]=1;let k=0;
  for(const j of src){let [a,c]=yy[j];for(let t=++k;t>=0;t--)f[t]=(a*f[t]+(t?c*f[t-1]:0))%P}
  let ss=0;for(let j=0;j<9;j++)ss=(ss+f[j]*mom[j])%P;
  sum=(sum+H*d%P*ss)%P;
 }
 return sum*pow(D,8)%P*inv(b)%P;
}
function value(c,x){let r=0;for(let i=c.length-1;i>=0;i--)r=(r*x+c[i])%P;return r}
function interp(samples){
 let G=[],prod=[1];
 for(const [x,y] of samples){
  const a=mod(y-value(G,x))*inv(value(prod,x))%P;
  G.push(0);for(let j=0;j<prod.length;j++)G[j]=(G[j]+a*prod[j])%P;
  prod.push(0);for(let j=prod.length-1;j>=0;j--)prod[j]=mod((j?prod[j-1]:0)-x*prod[j]);
 }return G;
}

const pop=new Uint8Array(65536);
for(let j=1;j<65536;j++)pop[j]=pop[j>>1]+(j&1);
const dataH=new Uint32Array(65536*5), seenH=new Uint32Array(65536);let Hepoch=0;
const PARS=[[1,1000],[1,1001],[1,1002],[1,1003],[1,1004],[1,1005],[1,1006],[1,1007],[2,1000],[2,1001],[2,1002],[2,1003],[2,1004],[2,1005],[2,1006],[3,1000],[3,1001],[3,1002],[3,1003],[3,1004],[3,1005],[4,1000],[4,1001],[4,1002],[4,1003],[4,1004],[5,1000],[5,1001],[5,1002],[5,1003],[6,1000],[6,1001],[6,1002],[7,1000],[7,1001],[8,1000],[2,999],[7,999],[8,1003]];
const BASELINE_INDICES=[0,8,15,21,26,30,33,35];
const BASELINES={"1":{"1":[591544,435896,171268,417683,404676,311602,715457,87889],"2":[415282,240111,116985,252249,385666,782111,8640,725206],"3":[980144,650962,186224,254715,295035,845750,870663,945901],"4":[883102,703785,127444,266386,179867,227247,712069,511392],"5":[509198,803188,2890,667091,578661,747349,149526,670216],"6":[990733,690039,94502,817826,671636,773790,537962,78613],"7":[421797,899212,133379,805841,656533,880485,34868,780609],"8":[732297,314916,511516,668466,729180,266272,378996,490899],"9":[518714,79030,533320,628701,191209,466941,319109,176253],"10":[150398,573691,646411,937404,115458,797332,238258,318582],"11":[52045,297250,635459,255878,787494,639608,896627,373240],"12":[434431,50150,355003,306317,636369,510843,58448,270338],"13":[942848,417559,284748,832472,583908,953922,117124,637976],"14":[18574,762828,985924,37666,187534,250408,374717,906735],"15":[918326,137168,505976,469758,659635,727449,168166,550025],"16":[807329,305494,561020,454285,471774,158873,850691,165252],"17":[791401,962828,182285,899349,597602,75538,75946,382448],"18":[729583,471689,934727,196822,888067,608132,719776,268171],"19":[846004,909551,422052,577718,950009,342873,695770,697341],"20":[642221,246602,463917,932366,324034,705665,444627,361265],"21":[562680,949177,956749,843350,864192,304816,869159,529888],"22":[772680,225476,379278,662902,179103,194239,234110,348786],"23":[740345,955823,866090,877922,754523,326372,144701,692167],"24":[244231,609510,104497,342342,646943,210683,88143,884158],"25":[623782,955347,277280,765888,732024,76280,822282,682651],"26":[172963,653947,670294,541149,772519,863475,442832,653917],"27":[530912,158465,361225,666425,171062,805298,467760,814154],"28":[317362,935681,951345,823627,143055,550902,770986,856288],"29":[876568,680957,605022,494558,992809,124061,468587,212512],"30":[207687,114808,89838,399472,565093,601280,87043,866316],"31":[211056,757358,986904,786942,460380,474801,515560,159065],"32":[179480,660943,376283,948503,243801,673595,429874,18050],"33":[738863,936056,594168,912135,599835,384659,193997,832727],"34":[134892,646667,346459,171213,921819,566520,160711,772516],"35":[326500,846337,336587,850702,940996,572219,186228,990642],"36":[579525,530644,440678,530449,793236,403390,351932,815533],"37":[480012,554366,694965,526407,509222,983475,137634,336718],"38":[293145,454150,695048,573972,303546,431921,105768,272611],"39":[725248,928146,361116,601066,429383,402354,899633,389253],"40":[149471,976359,585017,735547,23862,671717,311598,141733],"41":[364823,633975,75018,479958,850383,639722,815868,329125],"42":[845790,587380,398673,495518,58482,94002,604496,868444],"43":[249941,795089,306445,59367,890190,390039,260617,572212],"44":[949122,783660,714998,414194,461999,771261,448223,231835],"45":[191751,342406,94802,362982,659064,227912,381232,681088],"46":[542707,188453,566244,342417,76841,209142,225060,626947],"47":[859272,988275,414778,154368,751536,499307,628745,717884],"48":[823608,974794,181258,666552,624083,642876,304993,817737],"49":[406282,920654,676768,83863,552741,71817,935283,516062],"50":[441264,451893,727788,84764,844702,873656,376217,542840],"51":[71100,888525,173762,261773,339751,970081,961059,186885],"52":[296467,352792,707536,589749,520424,3188,323997,799443],"53":[455234,794089,197476,884639,665096,821348,178331,105977],"54":[278159,132380,998318,553873,510402,694534,437848,112598],"55":[200128,239752,585420,109491,223566,983240,473541,516228],"56":[921001,276630,149237,89032,292877,363426,614670,27777],"57":[673603,445916,214265,775721,134061,398591,943106,710033],"58":[64283,323800,204507,981456,514142,390554,761243,130242],"59":[800229,824768,243470,24597,563909,25982,184227,33785],"60":[133272,303856,385161,750195,122747,590156,969076,702929],"61":[463271,525310,352302,463474,579750,782454,515829,538725],"62":[142193,662695,591841,62712,218752,626298,134939,559044],"63":[976506,998908,336453,34547,115866,50763,654316,282450],"64":[239986,194404,267870,455578,607837,451336,981493,719793],"65":[448401,165269,674639,703826,207861,557768,315024,571502],"66":[388044,66529,462262,156486,913000,284091,465735,323397],"67":[463953,485253,719930,12086,865328,377709,676370,350737],"68":[569060,777259,70814,799560,249205,549075,322118,247834],"69":[280813,992252,580132,386719,176710,545963,870782,920007],"70":[472250,445915,127623,67271,350641,277386,481554,969588],"71":[281818,484308,345159,166151,579669,225499,189685,52743],"72":[383672,17787,626198,16185,993015,145472,70333,323235]},"2":{"1":[463865,121326,878945,556349,432241,423592,291639,733583],"2":[907701,842586,764870,780612,651111,805720,273334,375023],"3":[338807,87748,176912,659856,187062,979906,652757,324754],"4":[886720,757513,606174,152867,590092,229266,19095,506472],"5":[802505,420819,606712,461712,873400,855559,28880,169822],"6":[753889,757850,253565,126332,948033,731332,161718,957263],"7":[996336,679690,251572,236173,878336,724433,796338,613173],"8":[117776,680102,784264,601169,282544,884551,110383,693497],"9":[540407,185224,708220,398130,74765,79152,623507,576546],"10":[556100,390224,830809,526357,163735,651411,215873,871667],"11":[825161,768396,488635,743114,572934,885518,943206,280058],"12":[443048,617888,418117,458326,336944,976186,668256,309957],"13":[13615,426964,919670,6496,139988,8673,743784,517668],"14":[479432,698482,252647,701553,989046,226317,566726,148545],"15":[99780,896241,224977,899893,219768,194646,976154,194396],"16":[753840,455884,802288,296780,917266,814659,591756,945241],"17":[169936,610882,455400,466088,579733,199367,808728,562734],"18":[205732,129709,114864,720549,522797,464387,434578,452150],"19":[608190,605251,964954,399418,492551,753453,685177,815887],"20":[203964,214721,838556,491419,15451,562810,300030,899952],"21":[43241,930481,313557,173149,480446,574359,204547,928615],"22":[281906,723974,730036,399595,375580,1608,178486,617501],"23":[127177,363096,362572,784789,686129,770531,942380,178475],"24":[31804,767257,237307,633101,953171,400162,200632,17366],"25":[547662,533645,815794,140325,701830,733352,590636,366407],"26":[182519,183252,193034,135673,206999,611876,233198,8637],"27":[222158,882112,105095,278939,69350,684998,541022,641484],"28":[486456,768574,800484,231441,951106,733853,256056,760179],"29":[236513,691631,454513,7589,584302,988085,246846,522097],"30":[308876,387332,294594,603287,697489,57134,485367,392062],"31":[208317,171079,575944,967985,650760,495410,140954,371080],"32":[49784,700560,349439,841644,489862,54696,456795,251010],"33":[419175,390517,168296,972441,624939,674336,976095,804196],"34":[393014,635569,103541,41868,876028,880206,97904,543689],"35":[592463,496859,695312,797122,143398,37699,353585,438596],"36":[381977,694349,733070,752334,66839,960869,216468,130758],"37":[669005,631116,189857,113929,938447,76595,151312,371157],"38":[665506,311321,84532,782808,482112,891820,299098,869966],"39":[353173,640844,222625,866480,428783,54003,414690,933394],"40":[332439,477972,793821,766608,593355,578433,867798,687038],"41":[169963,66090,730549,332169,227140,991507,78207,632929],"42":[834727,964622,330556,20252,596392,895937,238788,999403],"43":[971080,252911,565014,720723,546969,64160,700603,865441],"44":[663662,161567,159716,917682,197413,538114,814009,341621],"45":[515602,871441,187901,546932,10018,127057,838420,701115],"46":[84379,491797,806194,314117,22725,260550,335911,791333],"47":[907890,234295,572836,775654,603905,576135,133927,24263],"48":[827096,873325,344690,26366,814954,972993,330287,103571],"49":[287022,710249,926310,323216,387524,270496,710843,116570],"50":[207688,749931,901576,907982,405514,320097,762665,849345],"51":[36027,75597,346994,531751,912854,502541,585525,497757],"52":[678062,773440,156382,950261,792827,946211,294553,809484],"53":[597130,528031,809017,724196,569976,507247,612455,254224],"54":[750277,758706,675057,802405,21719,363661,499222,953681],"55":[148073,798782,639207,59447,880102,495268,516801,745455],"56":[337961,949941,429395,465458,187996,138396,222415,936304],"57":[923106,736455,705112,938035,25036,977917,686626,717922],"58":[855122,166393,572809,677453,327864,195485,354224,747587],"59":[241506,274231,128261,488926,218112,555919,813936,29494],"60":[183413,394762,468077,122943,719820,970165,664373,53024],"61":[185205,867558,619746,803818,391379,579961,631349,618657],"62":[674507,599516,311466,431639,818577,736423,397874,437216],"63":[248685,597197,700143,908356,880347,900685,657049,111304],"64":[908459,478896,730061,760894,684005,50811,759996,214608],"65":[227585,709829,607114,522821,938809,507992,488378,69468],"66":[147862,302272,822004,844700,643175,658930,90202,456008],"67":[941160,580085,665698,990375,301525,242117,150580,778913],"68":[717838,680236,318798,713697,196272,865089,868779,305859],"69":[717534,39381,511574,362331,309549,3410,51192,911929],"70":[662150,731121,903524,39978,411918,717953,127147,259468],"71":[869275,142828,775489,787782,904618,999213,871894,716661],"72":[383947,824451,479188,32827,978395,892007,689491,966433]}};
const Rs=PARS.map(v=>v[0]);
function polyMul8(a,b){
 const c=new Uint32Array(9);
 for(let i=0;i<=8;i++)if(a[i])for(let j=0;j<=8-i;j++)if(b[j])c[i+j]=(c[i+j]+a[i]*b[j])%P;
 return c;
}
const u0=Array.from({length:9},(_,j)=>inv(fact[j+1]));
const exp0=Array.from({length:9},(_,j)=>pow(1000,j)*inv(fact[j])%P);
const momR=Rs.map((r,i)=>{let a=PARS[i][1]===1000?exp0:Array.from({length:9},(_,j)=>pow(PARS[i][1],j)*inv(fact[j])%P);for(let j=0;j<2*r;j++)a=polyMul8(a,u0);return a.map((x,k)=>x*fact[k]%P)});
if(mom.some((x,j)=>x!==momR[0][j]))throw 'r1 moments';
const ffR=Rs.map(r=>{let a=[1];for(let j=0;j<4;j++)a.push(a[j]*mod(-2*(r-j))%P);return a});
function compactPoint(x,y,z,w=1){
 const R=det(M(x,y,0,z,w),true);if(!R)throw 'bad deletion node';
 const [a,A]=R,K=Array.from({length:16},(_,i)=>Array.from({length:16},(_,j)=>form(A,i,j)));
 const J=K[E][E],d=a*J%P;if(!d)throw 'bad contraction node';
 const h0=K.map(v=>v[E]);return {a,d,J,invJ:inv(J),h0,K};
}
function oldData(o,s){
 const Q0=mod(1-s);if(!s||!Q0)throw 'invalid compact node';
 const th=s*o.invJ%P;
 const K=Array.from({length:16},(_,i)=>Array.from({length:16},(_,j)=>mod(o.K[i][j]-th*o.h0[i]%P*o.h0[j])));
 const beta=o.h0.map((h,j)=>j===E?Q0:mod(-th*h));
 const alp=o.h0.map((h,j)=>j===E?Q0*o.J%P:mod(flow[j]+Q0*h));
 return {Q0,th,K,beta,alp};
}
function grouped(o,s,check=false){
 const {Q0,th,K,beta,alp}=oldData(o,s);Hepoch++;
 function H(mask){
  let q=mask*5;if(seenH[mask]===Hepoch)return q;
  seenH[mask]=Hepoch;
  if(!mask){dataH[0]=1;return 0;}
  const p=pop[mask],odd=p&1,m=p>>1;
  const bb=mask&-mask,i=31-Math.clz32(bb),rest=mask^bb;
  const R=H(rest);
  for(let j=0;j<=m;j++)dataH[q+j]=odd?(beta[i]*dataH[R+j])%P:(j?beta[i]*dataH[R+j-1]%P:0);
  for(let rem=rest;rem;rem&=rem-1){
   const bt=rem&-rem,j=31-Math.clz32(bt);
   const base=H(rest^bt),c=K[i][j];if(!c)continue;
   for(let l=0;l<m;l++)dataH[q+l]=(dataH[q+l]+c*dataH[base+l])%P;
  }
  return q;
 }
 const L=Array.from({length:5},()=>Array(9).fill(0));
 const f=Array(9).fill(0);
 for(const [src,,sign,mark] of minors){
  const q=H(mark);
  f.fill(0);f[0]=1;let t=0;
  for(const j of src){
   const a=alp[j],b=beta[j];
   for(let k=++t;k>=0;k--)f[k]=(a*f[k]+(k?b*f[k-1]:0))%P;
  }
  for(let j=0;j<=4;j++){
   const d=sign*dataH[q+j]%P;if(!d)continue;
   for(let k=0;k<=8;k++)L[j][k]=(L[j][k]+d*f[k])%P;
  }
 }
 if(check) for(let j=0;j<=4;j++)for(let k=9-2*j;k<=8;k++)if(L[j][k])throw ['stack cancellation',s,j,k,L[j][k]];
 const pn=[];for(let j=0,h=inv(Q0),iv=inv(th);j<=4;j++,h=h*iv%P)pn.push(h);
 return Rs.map((r,i)=>{
  let v=0;
  for(let j=0;j<=4;j++){
   let a=0;for(let k=0;k<=8;k++)a=(a+L[j][k]*momR[i][k])%P;
   v=(v+a*pn[j]%P*ffR[i][j])%P;
  }return v;
 });
}
function rawCount(o,s,r){
 const {Q0,th,K,beta,alp}=oldData(o,s),mom=momR[r-1],qq=mod(-th),cache=new Map;
 function hh(S,n){
  if(!S){if(n&1)return 0;let a=1;for(let j=n-1;j>=1;j-=2)a=a*j%P*qq%P;return a;}
  const E=S+65536*n;
  if(cache.has(E))return cache.get(E);
  const a=S&-S,i=31-Math.clz32(a),rest=S^a;
  let total=n?n*beta[i]%P*hh(rest,n-1)%P:0;
  for(let ss=rest;ss;ss&=ss-1){const bb=ss&-ss,j=31-Math.clz32(bb);total=(total+K[i][j]*hh(rest^bb,n))%P}
  cache.set(E,total);return total;
 }
 let total=0,f=Array(9).fill(0);
 for(const [src,,s,mask] of minors){
  const h=hh(mask,2*r);if(!h)continue;
  f.fill(0);f[0]=1;let k=0;
  for(const j of src){for(let t=++k;t>=0;t--)f[t]=(alp[j]*f[t]+(t?beta[j]*f[t-1]:0))%P}
  let m=0;for(let j=0;j<=8;j++)m=(m+f[j]*mom[j])%P;
  total=(total+h*s%P*m)%P;
 }
 let den=pow(th,r)*Q0%P;
 for(let j=1;j<2*r;j+=2)den=den*j%P;
 return mod((r%2?-1:1)*total*inv(den));
}
function qR(r){let a=1;for(let j=0;j<=6;j++)a=a*mod(r+3*half+j)%P;return a}

const KCOUNT=PARS.length;
const LEVEL=process.env.CHECK==='1'?1:0;
const PINNED_P2={"1":838560,"2":529895,"3":869270,"4":384744,"5":255409,"6":922681,"7":578323,"8":890394,"9":907662,"10":459088,"11":895935,"12":562801,"13":742895,"14":904979,"15":807123,"16":400710,"17":913026,"18":991750,"19":878942,"20":424093,"21":832746,"22":549019,"23":745235,"24":330988,"25":739792,"26":111864,"27":983846,"28":847902,"29":527636,"30":510106,"31":323371,"32":305046,"33":428052,"34":676372,"35":720426,"36":904873,"37":789528,"38":844300,"39":550646,"40":403915,"41":159792,"42":814500,"43":691295,"44":507906,"45":661462,"46":998760,"47":257422};
const PINNED={"1":102085,"2":283983,"3":361147,"4":563742,"5":315033,"6":468294,"7":666840,"8":825972,"9":816839,"10":197814,"11":474404,"12":285565,"13":699599,"14":823512,"15":21870,"16":867943,"17":844746,"18":505469,"19":975687,"20":523266,"21":944029,"22":587885,"23":156626,"24":990988,"25":158955,"26":507737,"27":41407,"28":211190,"29":138479,"30":376238,"31":369153,"32":52950,"33":848970,"34":432264,"35":27235,"36":908604,"37":17253,"38":793138,"39":93391,"40":444644,"41":559882,"42":603325,"43":524541,"44":18252,"45":703608,"46":50737,"47":62059};
const bpBeta=Rs.slice(0,KCOUNT).map(r=>Array.from({length:7},(_,n)=>{
 let a=fact[n];for(let j=0;j<6-n;j++)a=a*mod(r+3*half+j)%P;
 return a;
}));
const qBeta=Rs.slice(0,KCOUNT).map(r=>qR(r));
function groupedBp(x,y,z,heldCheck=false){
 const AA=det(M(x,y,0,z,1),true);if(!AA)return null;
 const [a,A]=AA,K=Array.from({length:16},(_,i)=>Array.from({length:16},(_,j)=>form(A,i,j)));
 const J=K[E][E],d=a*J%P;if(!d)return null;
 const o={a,d,J,invJ:inv(J),h0:K.map(v=>v[E]),K};
 const pos=Array.from({length:7+(heldCheck?2:0)},(_,j)=>j+2);
 const vals=pos.map(s=>grouped(o,s,heldCheck));
 const res=Array.from({length:KCOUNT},(_,i)=>{
  const p=interp(pos.slice(0,7).map((s,k)=>[s,vals[k][i]]));
  if(heldCheck)for(let k=7;k<pos.length;k++)if(value(p,pos[k])!==vals[k][i])throw ['s degree',z,y,x,i];
  const BB=[];
  for(let n=0;n<=6;n++){
   let b=0;for(let j=0;j<=n;j++)b=(b+p[j]*choose[6-j][n-j])%P;
   BB.push(b*pow(a,11-n)%P*pow(d,n)%P);
  }
  return BB;
 });
 if(heldCheck&&x===1&&y===1&&z===1){
  let R=0;for(let n=0;n<=6;n++)R=(R+res[0][n]*bpBeta[0][n]%P*pow(a,n-11)%P*pow(d,-n-1))%P;
  const known=({1000003:702196,1000033:310011})[P];
  if(known&&R!==mod(-known*qBeta[0]))throw ['b basis normalized anchor',R];
 }
 return res;
}
function quart(z,y){
 const a0=det(M(0,y,0,z)), a1=mod(det(M(1,y,0,z))-a0), d0=mod(det(M(0,y,1,z))-a0), d1=mod(det(M(1,y,1,z))-a0-a1-d0);
 const U=det(M(0,y,0,z),true);if(!U||!d1)return null;
 const ell=a0*form(U[1],X,E)%P;
 if(mod(a1*d0-a0*d1-1000*ell%P*ell)!==0)throw ['minor identity',z,y];
 return [a0,a1,d0,d1,ell];
}
function residueX(z,y,isCheck=false){
 const q=quart(z,y);if(!q)return null;
 const [a0,a1,d0,d1,ell]=q, xs=mod(-d0*inv(d1)),as=mod(a0+a1*xs);
 if(!as||!ell)return null;
 const rr=[];
 for(let x=1;x<40&&rr.length<12+(isCheck?1:0);x++){
  const r=groupedBp(x,y,z,isCheck&&x===1&&y===1);
  if(r)rr.push([x,r])
 }
 if(rr.length<12+(isCheck?1:0))return null;
 const fac=pow(d1,7)*pow(ell,22)%P;
 return Array.from({length:KCOUNT},(_,l)=>{
  let R=0;
  for(let n=0;n<=6;n++){
   const c=interp(rr.slice(0,12).map(([x,z])=>[x,z[l][n]]));
   if(isCheck&&value(c,rr[12][0])!==rr[12][1][l][n])throw ['x degree bound',z,y,l,n];
   let A=0;
   for(let j=0;j<=n;j++){
    let e=0;for(let p=j;p<=11;p++)e=(e+c[p]*choose[p][j]%P*pow(xs,p-j))%P;
    A=(A+e*bin(mod(n-23*half),n-j)%P*pow(a1*inv(as)%P,n-j))%P;
   }
   R=(R+A*pow(as,n-11)%P*pow(d1,-n-1)%P*bpBeta[l][n])%P;
  }
  if(z===1&&y===1&&l===0){
   const known=({1000003:511407,1000033:926309})[P];
   if(known&&R!==mod(-known*qBeta[0]))throw ['r1 exact x anchor',R,mod(-known*qBeta[0])];
  }
  return R*fac%P;
 });
}
function rowZR(z,isCheck=false){
 const q0=quart(z,0),q1=quart(z,1);if(!q0||!q1)return null;
 const le=mod(q1[4]-q0[4]),de=mod(q1[3]-q0[3]);if(!le)return null;
 const ys=mod(-q0[4]*inv(le)),ds=mod(q0[3]+de*ys);if(!ds)return null;
 const UL=ds*le%P;
 const arr=[];
 for(let y=1;y<100&&arr.length<29+(isCheck?2:0);y++){
  const q=residueX(z,y,isCheck);
  if(q)arr.push([y,q])
 }
 if(arr.length<29+(isCheck?2:0))return null;
 const fac=pow(ds,-7)*pow(le,-23)%P;
 const F=Array.from({length:KCOUNT},(_,l)=>{
  const p=interp(arr.slice(0,29).map(([y,v])=>[y,v[l]]));
  if(arr.slice(29).some(([y,v])=>value(p,y)!==v[l]))throw ['y degree bound',z,l];
  let R=0;for(let j=0;j<=22;j++){
   let ej=0;for(let i=j;i<p.length;i++)ej=(ej+p[i]*choose[i][j]%P*pow(ys,i-j))%P;
   R=(R+ej*bin(mod(-13*half),22-j)%P*pow(de*inv(ds)%P,22-j))%P;
  }
  R=R*fac%P;
  if(z===1&&l===0){
   const known=({1000003:520717,1000033:477406})[P];
   if(known&&R!==mod(-known*qBeta[0]))throw ['r1 exact y anchor',R,mod(-known*qBeta[0])];
  }
  return UL*R%P;
 });
 const holds=BASELINES[P===1000003?1:2]?.[z];
 if(holds) for(let i=0;i<8;i++)if(F[BASELINE_INDICES[i]]!==holds[i])throw ['full baseline at xi=1000',P,z,i,F[BASELINE_INDICES[i]],holds[i]];
 if(P===1000033&&PINNED_P2[z]!==undefined&&F[0]!==mod(-PINNED_P2[z]*qBeta[0]))throw ['p2 old full r1 row',z,F[0],mod(-PINNED_P2[z]*qBeta[0])];
 if(P===1000003&&PINNED[z]!==undefined&&F[0]!==mod(-PINNED[z]*qBeta[0]))throw ['complete pinned r1 absolute row',z,F[0],mod(-PINNED[z]*qBeta[0])];
 return {P,z,le,UL,F};
}
for(const z of ZVALUES){
 let now=Date.now(),data=rowZR(z,LEVEL===1);
 if(data){data.ms=Date.now()-now;data.utc=new Date().toISOString();console.log(JSON.stringify(data));}
 else console.log(JSON.stringify({P,z,skip:true}));
}
