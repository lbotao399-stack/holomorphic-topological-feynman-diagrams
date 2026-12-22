# Verified negativity from raw held width 130 on the individual protected ray

For the actual signed A7 coefficient with only raw held width of edge (6,7) varied, A7 is strictly below -20 on the full closed interval [130,200]. The [signed bridge from 191](INDIVIDUAL_PROTECTED_WIDTH_SIGN_FROM_191.md) then gives strict negativity for **every real width at least 130**. The [separate near-zero certificate](INDIVIDUAL_PROTECTED_WIDTH_ZERO_ENDPOINT.md) remains disconnected from this interval. No derivative sign or claim below 130 is added.

Let $v=1000/\theta$ and $F(v)=v^{-5/2}A_7(1000/v)$. The same fully signed curvature numerator and positive sector denominator comparison as in the earlier bridge are used. The only new bound is extending the radial cap to $v=100/13$ in the explicitly positive scalar curvatures, while $v\ge5$ makes the near $v$-dependent logarithmic integral at most its same constant bound. No new signed-coefficient grids are required. The exact bound is $|F''|<22$ on $[5,100/13]$. The gap lengths at consecutive anchors $\theta=200,170,147,130$ are all strictly below 0.93 in $v$.

The $\theta=200$ endpoint is the [same signed anchor](INDIVIDUAL_PROTECTED_WIDTH_SIGN_FROM_191.md). Each new point uses Horner evaluation of the existing exact U layers, with the same pinned order-110 node input. An independent cold replay matched all exact dyadic centers, rational radii, and rational endpoints. Each $F$ anchor upper is strictly below -2.7. End-interpolation plus the exact Green curvature bound on each segment gives the three physical upper bounds approximately -43.62262, -44.91456, and -74.79130; the exact scalar checker verifies strict bounds below -20 for every real width in the covered intervals.

## Pinned replay

The directed script takes affine JSON, signed layer manifest JSON, and order-110 nodes JSON as filenames, followed by raw width (170, 147, or 130), and consumes the standard tagged U stream through standard input. The generated arrays are not embedded. Use the pinned layer reconstruction and prior determinants from the [directed far endpoint](INDIVIDUAL_PROTECTED_WIDTH_SIGNED_FAR_DERIVATIVE.md). The exact scalar script takes the combined receipt below and the previous width-200 receipt as JSON paths.


```json
{
  "exit_code": 0,
  "theta": [
    170,
    147,
    130
  ],
  "assembled_SHA256": [
    "64b5bd2b09b71cd2fbb5b016fd736d25fe44513bd1f62589ed4de04c9941573e",
    "e52858d6e8beac32266fcbfaa0ffa0016d8dc6549851d1fdd427d0e60ddf30d2",
    "4d1b046925d2602ce6278b8d856a236ee8d2a12d2a45d20403eeffdda07015fc"
  ],
  "orientation_negates_physical": true,
  "receipts": [
    {
      "degree": 6,
      "center": "8289763171486579/35184372088832",
      "radius": "301788477527317313279008944477728172421588484093189480428338560729547583463546335183264333983256942927962522543413721818402463689434534292306229020206128948576345434790448801644202213727680708574083698211214236846131182040512695540822909298071367167548183794715198359652008099452543256620372067941954497627343/213045981805745827581870023819276230943858837709130891458404363390263806727802703910772137276807085740836982112142368461311820405126955408229092980713671675481837947151983596520080994525432566203720679419544976273430000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000",
      "lower": "50195601579282352219391713153102202978783307157573065524574661971247944440429690031291739134019924774501925299996144261053173286916487371784066212703915612302779084480027343215986828382033244273509854636546342172457919288823118755014919723468034443727033711358066205284801640347991900547456743379627932058045502372657/213045981805745827581870023819276230943858837709130891458404363390263806727802703910772137276807085740836982112142368461311820405126955408229092980713671675481837947151983596520080994525432566203720679419544976273430000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000",
      "upper": "50195602182859307274026339711120091934239652000750033710953622827925065899524856958384409500548592741015811155921189347880616923721414750653134797316373652715036981632718212796884431670437671728871271784713738594886392981085482836040310805113853039869768046454433794715198359652008099452543256620372067941954497627343/213045981805745827581870023819276230943858837709130891458404363390263806727802703910772137276807085740836982112142368461311820405126955408229092980713671675481837947151983596520080994525432566203720679419544976273430000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000",
      "approx": [
        235.6092386903144,
        235.60924152339746
      ],
      "orders": [
        110,
        110,
        110,
        110
      ]
    },
    {
      "degree": 6,
      "center": "5920963130274789/17592186044416",
      "radius": "111184039795371272107800363018419999744486127026236858329864057744006568481799110236846748422291915215062594102007638542082248921893756722720898433180052933004302079984679355112051470208189034187501726718199347028013872187799486888684122568566646192417554959914114866465377238316671682871457092576689340451484694123/82615131238746728456983194046113316037149241569004649250377740632334787409342537336691108331890341875017267181993470280138721877994868886841225685666461924175549599141148664653772383166716828714570925766893404514846941230000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000",
      "lower": "27805591805159907758591065670224904803212030866858239746494089651359050373638302647650503303991013035132085949914403157884147330030941272805407769265953798796283463974580396578953698648497828755506610748828828643202880154969288828930917751245352228533182527675218477585885133534622761683328317128542907423310659548515305877/82615131238746728456983194046113316037149241569004649250377740632334787409342537336691108331890341875017267181993470280138721877994868886841225685666461924175549599141148664653772383166716828714570925766893404514846941230000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000",
      "upper": "27805592027527987349333609885825630840052030355830493798967806311087165861651439611248723777684509879715916380039591361899424414195439116592921214707750665156389329983184556548312408872600769171884679123832282079601574210997033204529891528613597365666474912510328397414114866465377238316671682871457092576689340451484694123/82615131238746728456983194046113316037149241569004649250377740632334787409342537336691108331890341875017267181993470280138721877994868886841225685666461924175549599141148664653772383166716828714570925766893404514846941230000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000",
      "approx": [
        336.5677859278036,
        336.567788619418
      ],
      "orders": [
        110,
        110,
        110,
        110
      ]
    },
    {
      "degree": 6,
      "center": "3998948228315729/8796093022208",
      "radius": "90416616308253432859490588162512188991335941672805083422959802279156158301600527038836196429820890129626776591030018600660923652128714648520537995931730075902470231943906834192195122922360348537851432771664675587201173188728393802675023621703467534633904689483595682538853354060249768953023576860504563/70390984416653027708195233428348442256193854015124256697094510949404564726412091921951229223603485378514327716646755872011731887283938026750236217034675346339046894835956825388533540602497689530235768605045630000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000",
      "lower": "32001696766549428748785612197774953294395169217402761948602200893855852638032578698410486314516494216960167215543978100902746709134770845647986982682664823275073520966359890176068940756250565874567402851417139090941784779862445643888672997919306212280907465366095310516404317461146645939750231046976423139495437/70390984416653027708195233428348442256193854015124256697094510949404564726412091921951229223603485378514327716646755872011731887283938026750236217034675346339046894835956825388533540602497689530235768605045630000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000",
      "upper": "32001696947382661365292477916756129619419547200074645294212367739775457196344895301611540392188887076601947474797531282962783910456618149905416279723740815138533672771300354063882609140640811719288099927120004634271135954264792021345460603269353455687842534633904689483595682538853354060249768953023576860504563/70390984416653027708195233428348442256193854015124256697094510949404564726412091921951229223603485378514327716646755872011731887283938026750236217034675346339046894835956825388533540602497689530235768605045630000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000",
      "approx": [
        454.6277770051828,
        454.62777957416563
      ],
      "orders": [
        110,
        110,
        110,
        110
      ]
    }
  ]
}
```

### Exact Green scalar

```python
#!/usr/bin/env python3
"""Exact scalar for author-audited rational C caps and signed anchors, no algebra or grid."""
from fractions import Fraction as F
from math import comb,factorial
import json,sys
caps=[('0.005','11'),('0.00054','0.107'),('0.000025','0.00049'),('0.00000059','0.0000094'),('4.9e-8','5.0e-7'),('4.5e-9','1.9e-8'),('2.6e-10','3.1e-10'),('1.4e-11','8.4e-13'),('2.8e-16','6.0e-17')]
caps=[tuple(map(F,c)) for c in caps]
# Rational audit of the extension; no θ1000 anchor needed.
t0=F(1,4);lam=F(1,200)
def exp_lower(z):return sum(F(z)**k/factorial(k) for k in range(61))
def envelope(h):
 assert exp_lower(4)>1+t0/(lam*F(4,3)) and exp_lower(F(7,5))>4
 M=caps[0][0]*4+caps[0][1]*F(7,5)
 for m,(cn,co) in enumerate(caps[1:],1):
  n=max(0,3-m)
  inner=lam**(-m)/F(m*comb(8,m)) if m<=3 else h**(m-3)*lam**(-3)/168
  outer=h**m*F(4**(3-n)-1,3-n)
  M+=cn*inner+co*outer
 return 4*F(8,27)*M,4*F(8,27)*caps[0][0]



from math import isqrt

rnew,r200=(json.load(open(p)) for p in sys.argv[1:])
assert rnew['exit_code']==r200['exit_code']==0 and rnew['theta']==[170,147,130] and rnew['orientation_negates_physical'] and r200['orientation_negates_physical']
def lower_root(q):
 q*=10**14
 return F(isqrt(q.numerator//q.denominator),10**7)
th=[200,170,147,130];vs=[F(1000,t) for t in th]
norm=[]
for theta,R in zip(th,[r200['receipt']]+rnew['receipts']):
 c,rad,lo,hi=[F(R[k]) for k in ('center','radius','lower','upper')]
 assert lo==c-rad and hi==c+rad and lo>0
 norm.append(-lower_root(lo**2*F(theta,1000)**5))
assert all(x<F('-2.7') for x in norm)
cert=[]
for i,(v,w) in enumerate(zip(vs,vs[1:])):
 M,_=envelope(w)
 assert M<F(22)
 Fu=max(norm[i:i+2])+M*(w-v)**2/8
 assert Fu<F('-.37')
 cert.append((Fu,Fu*lower_root(v**5)))
assert max(A for _,A in cert)<F(-20)
print('PASS normalized anchor uppers',list(map(float,norm)))
print('PASS three exact Green bounds (normalized, physical)',[(float(f),float(A)) for f,A in cert])
print('PASS A7<-20 uniformly at all raw widths 130≤theta≤200')
```

### Directed signed replay

```python
#!/usr/bin/env python3
"""One authorized directed n110 in {170,147,130}, exact saved Horner data."""
import resource
resource.setrlimit(resource.RLIMIT_AS,(1536*1024**2,1536*1024**2))
from decimal import Decimal as Dec, localcontext
from pathlib import Path
import numpy as np

from fractions import Fraction as F
import json,hashlib,base64,lzma,sys
from math import comb,prod,isqrt
v=json.load(open(sys.argv[1]))
assert hashlib.sha256(json.dumps(v,sort_keys=True,separators=(',',':')).encode()).hexdigest()=='e0c19f627cfe9cfad3f45506bf401ee4d0518b16a60e3b9ed2d5a092999123e8'
A,D=[[int(v[k][int(f'{i:04b}'[::-1],2)]) for i in range(16)] for k in ('a','d')]
assert min(A+D)>0
def inds(i,s):return tuple(i//s**(3-k)%s for k in range(4))
def idx(x,s):return ((x[0]*s+x[1])*s+x[2])*s+x[3]
def conv(P,n,Q): 
 m=n+1;R=[0]*m**4; o=[idx(inds(i,2),m) for i in range(16)]
 for i,v in enumerate(P):
  if v:
   p=idx(inds(i,n),m)
   for k,w in enumerate(Q):R[p+o[k]]+=v*w
 return R
def envelope(P,deg,aexp,dexp,mult):
 assert aexp+dexp==deg+2
 den=[1];s=1
 for i in range(aexp+dexp):
  den=conv(den,s,A if i<aexp else D);s+=1
 assert min(den)>0 and len(den)==(deg+3)**4
 dims=[deg+1]*4;num=list(map(abs,P));pw=[81,18,1]
 for axis in range(4):
  sd=prod(dims[axis+1:]);f=sd*dims[axis];g=f+2*sd
  out=[0]*(len(num)//f*g)
  for i in range(len(num)//f):
   for j in range(f):
    v=num[i*f+j]
    if v:
     for k,c in enumerate(pw):out[i*g+j+k*sd]+=c*v
  num=out;dims[axis]+=2
 m=max((F(v,w) for v,w in zip(num,den)))
 astar=min(a*9**sum(inds(i,2)) for i,a in enumerate(A))
 return m*abs(mult)/ (9**8*isqrt(astar))




from math import floor
def getlayers():
 for i in range(7):
  assert sys.stdin.readline().strip()==f'U{i}'
  e=[]
  for row in sys.stdin:
   if row.strip()=='END':break
   e.append(row.strip())
  m=manifest[f'U{i}']; xz=base64.b64decode(''.join(e),validate=True);raw=lzma.decompress(xz)
  assert hashlib.sha256(xz).hexdigest()==m['xz_sha256'] and hashlib.sha256(raw).hexdigest()==m['raw_sha256']
  j=json.loads(raw);assert j['theta_power']==i and j['active_degree']==6 and len(j['T'])==2401
  yield list(map(int,j['T']))
manifest=json.load(open(sys.argv[2]))['files']
U=list(getlayers())
def adj(z,k,l):
 bit=1<<(3-k)
 return max(max(F(l*z[i|bit],z[i]),F(z[i],l*z[i|bit])) for i in range(16) if not i&bit)
def loss(r,R):
 e=(r+1/r-2)/4
 return (1+e*(R+1))/(1-e*(R-1))

theta=int(sys.argv[4]);assert theta in (170,147,130);n=110
def rev(i):return int(f'{i:04b}'[::-1],2)
A,D=[[int(v[k][rev(i)])+theta*int(v[k][16+rev(i)]) for i in range(16)] for k in ('a','d')]
P=[sum(t*theta**i for i,t in enumerate(c)) for c in zip(*U)]
C=envelope(P,6,1,7,720*10**28)
L,Rs,Rhos={170:((19,16,16,12),(10,11,11,15),(F(3,2),)*4),147:((17,15,15,11),(9,11,11,14),(F(3,2),)*4),130:((16,14,14,11),(9,10,10,13),(F(3,2),)*4)}[theta]
assert all(adj(Z,k,l)<R for Z in (A,D) for k,(l,R) in enumerate(zip(L,Rs)))
er=F(8,3)*216*C*sum(l*loss(rho,F(R))**9*rho**(-219)/(rho-1) for l,R,rho in zip(L,Rs,Rhos))
e=er+F(4096,2**53-4096)*C*6**4+F(1,10**100)
assert e<F('.0000015')
print('PASS n110 analytic and rounding eligibility',theta,float(C),float(er),float(e))

if len(sys.argv)>5:
 assert sys.argv[5]=='gate';sys.exit(0)
pin='d48369dc9332c43945fb514c6f2d13716ff23c8b600fa23c6ca63622eaededd3'
nb=Path(sys.argv[3]).read_bytes();assert hashlib.sha256(nb).hexdigest()==pin
nodes=json.loads(nb);ns=[110]*4
raw=json.dumps({"A":[str(x) for x in A],"D":[str(x) for x in D],"T":[str(x) for x in P],"theta":str(theta)},sort_keys=True,separators=(',',':')).encode()
print("assembled signed Horner SHA256",hashlib.sha256(raw).hexdigest(),flush=True)
u=F(1,1<<53);rel=2*u
def cfloat(f):
 x=float(f);assert abs(F(x)-f)<=rel*abs(f);return x
def pfloat(q,a0):
 if q==0:return 0.0
 with localcontext() as c:
  c.prec=95
  v=float(Dec(q.numerator)/Dec(q.denominator)/Dec(a0).sqrt())
 assert v*q>0 and (1-rel)**2<=F(v)**2*a0/q**2<=(1+rel)**2
 return v
def axis(t,q,j):
 t=np.moveaxis(t,j,0);r=np.zeros((len(q),)+t.shape[1:],dtype=np.float64)
 ext=(len(q),)+(1,)*(t.ndim-1)
 for b in range(len(t)):r+=q[:,b].reshape(ext)*t[b]
 return np.moveaxis(r,0,j)
def detgrid(data,ratios):
 co=[F(x,data[0])*prod(ell**e for ell,e in zip(L,inds(i,2))) for i,x in enumerate(data)]
 assert min(co)>=1 and max(co)<10**5
 for j,R in enumerate(ratios):
  bit=1<<(3-j)
  assert all(F(1,R)<co[i|bit]/co[i]<R for i in range(16) if not i&bit)
 return np.asarray(list(map(cfloat,co))).reshape((2,)*4)
def calc(P,deg,aexp,dexp,mult):
 rad=e
 assert (deg,aexp,dexp)==(6,1,7) and rad<F('.0000015')
 lin=[];wb=[]
 for n in ns:
  g=nodes[str(n)];assert len(g)==n
  x=np.asarray([r['u'] for r in g]);y=np.asarray([r['v'] for r in g]);w=np.asarray([r['w'] for r in g])
  assert min(x)>1e-7 and min(y)>1e-7 and min(w)>1e-8
  U=[np.ones(n)];V=[np.ones(n)]
  for j in range(deg):U.append(U[-1]*x);V.append(V[-1]*y)
  W=np.stack([U[i]*V[deg-i]*float(comb(deg,i))*w for i in range(deg+1)],axis=0)
  lin.append(np.stack([y,x],axis=1));wb.append(W)
 AA=detgrid(A,Rs);DD=detgrid(D,Rs)
 for k in (3,2,1):AA=axis(AA,lin[k],k);DD=axis(DD,lin[k],k)
 out=np.zeros((deg+1,)*4,dtype=np.float64)
 for k in range(0,ns[0],2):
  a=axis(AA,lin[0][k:k+2],0);d=axis(DD,lin[0][k:k+2],0)
  assert min(a.min(),d.min())>.999 and max(a.max(),d.max())<10**5
  v=np.sqrt(a);v2=v*v
  assert np.all(v>0) and np.all(v2>=a*(1-2**-50)) and np.all(v2<=a*(1+2**-50))
  # explicit repeated multiplies keep 4096-path operation bound straightforward.
  ap=np.ones_like(a);dp=np.ones_like(d)
  for _ in range(aexp):ap*=a
  for _ in range(dexp):dp*=d
  z=1.0/((ap*v)*dp)
  for l in (3,2,1):z=axis(z,wb[l],l)
  out+=axis(z,wb[0][:,k:k+2],0)
 assert np.all(np.isfinite(out)) and np.min(out)>0
 scale=A[0]**aexp*D[0]**dexp
 p=np.asarray([pfloat(F(x*mult*prod(L),scale)*prod(F(ell**e,comb(deg,e)) for ell,e in zip(L,inds(i,deg+1))),A[0])
               for i,x in enumerate(P)])
 assert np.max(np.abs(p))<10.**100 and np.all(np.isfinite(p))
 terms=p*out.ravel()
 while len(terms)>1:
  n=len(terms)//2;z=terms[:2*n:2]+terms[1:2*n:2]
  if len(terms)%2:z=np.append(z,terms[-1])
  terms=z
 center=F(float(terms[0]))
 print(json.dumps(dict(degree=deg,center=str(center),radius=str(rad),lower=str(center-rad),upper=str(center+rad),
                       approx=[float(center-rad),float(center+rad)],orders=ns)), flush=True)
 return center-rad,center+rad


dl,du=calc(P,6,1,7,720*10**28)
print("physical A7",theta,float(-du),float(-dl),flush=True)
print("maxRSS KiB",resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,flush=True)
print("sign",("negative" if dl>0 else ("positive" if du<0 else "unresolved")),flush=True)

assert dl>0 and dl**2*F(theta,1000)**5>F(27,10)**2, 'anchor sign/margin insufficient for bridge; stop'
print('PASS normalized F(v)<−2.7',theta,flush=True)
```
