# First finite real four-terminal phase fold: unique endpoint and exact bracket

For the original four-terminal source family, over `1<b≤6/5` and finite real phase `ξ`, the first **multiple real phase zero** occurs at the unique ratio `b=6/5`. There is exactly one multiple phase at the first time and it is double. The exact time bracket is

```text
8151297/10000000 < T* < 4075649/5000000
```

This is not the first time at which the phase function has any real zero, and it makes no claim about complex phase roots, infinite phase, later folds, or different source data.

## How the finite-phase and parameter exclusions join

1. Start from the [global lower proof](../../certificates/ht-four-terminal-global-to-seven-tenths/README.md) and its successive closed extensions through the [0.81 certificate](FOUR_TERMINAL_DISCRIMINANT_EIGHTY_ONE.md). The closed extension `[0.81,0.815]` uses 48 finite rectangles on the original finite slab, each of 110 refined rational atoms exactly once, with the scaled density and positive-source panels rechecked on both subbands. The 0.815–0.81513 sliver adds 23 finite rectangles over 38 refined atoms, plus the scaled density and source witnesses. Across the four-terminal near-wall seam `b=26/25` the physical positive moving-phase witness uses the original scaled source.
2. Write `G=e^(−ξ) H` for the positive phase gauge of the normalized physical function. At (H=0), stationarity of (G) is equivalent to stationarity of (H). In the scaled and ordinary finite regions the signed-density proof gives strict concavity, excluding a stationary zero when a true positive source exists. In the outer regions the cumulative signed density comparison and phase-tilted inequalities give that `G′` increases then decreases (allowing the always-decreasing case). Its local minima and maxima are therefore ordered and unique when present. The outer actual samples `G(−7)<0<G(+12)` rule out either stationary extremum being zero. That comparison holds up to `b=3000000/2500003`. In the local strip starting at `b=60000/50003`, true `G′` is negative at `−7.35` and positive at `−6.9`, putting the only possible stationary minimum between these phases. A later stationary maximum, if present, stays positive by the `+12` source. The two ratio gates overlap strictly: the corresponding reciprocals are `5/6+1/10^6` and `5/6+1/20000`.
3. On the remaining local ratio strip, `Hξ<0` for `−7.35≤ξ≤−7.15` by an exact larger-domain bound. This traps every remaining multiple zero in `[−7.15,−6.9]`. There `Hξξ>0`, the endpoint values of `Hξ` have opposite signs, `H_k>0` and `H_z<0` with `z=1/b`, `k=t/(1+t)`. Thus the unique stationary phase `χ(z,t)` is analytic and its value `S(z,t)=H(z,t,χ(z,t))` is strictly increasing in `t` and strictly decreasing in `z`. The [endpoint proof](../../certificates/ht-four-terminal-endpoint-fold-8151298/README.md) brackets the unique `S(5/6,t_e)=0` as above. For any (z>5/6) and (t≤t_e) in the sliver, `S(z,t)<S(5/6,t)≤0`; at the endpoint ratio it is strictly negative for (t<t_e). This eliminates all earlier multiple zeros and all other attaining ratios. At the unique remaining phase, `Hξξ>0` makes multiplicity exactly two.

The outer proof uses a genuine signed primitive and separate cumulative masses, not pointwise negativity of each term. For the highest ratio chart the angular pivotal coordinate can be below one half: the denominator enclosure uses the true endpoint minimum and possible stationary maximum, without assuming it is decreasing throughout. The final positive-phase rays use exact exponential support bounds and a growing negative tail beyond the finite checked cells.

Locally at the attaining ratio, let `χ(t)` be the stationary phase and set `y=ξ−χ(t)`. Taylor's integral formula gives `H=S(t)+y²A(t,y)` with `A(t_e,0)=Hξξ/2>0`. The analytic coordinate `y√A(t,y)` shows that *two pre-existing local real roots coalesce and disappear as t increases past t_e*. More precisely, their leading offsets from the double phase are `±√(2H_t/Hξξ) √(t_e−t)`. This orientation follows from `H_t>0`; it is not a creation of two real roots on the later side.

## Portable exact replay

Extract the six Python blocks below. Copy `finite_base.py` from the [0.80 certificate](FOUR_TERMINAL_DISCRIMINANT_EIGHT_TENTHS.md), `regenerate_inputs.py` from the [0.76 certificate](FOUR_TERMINAL_DISCRIMINANT_SEVENTY_SIX.md), and `verify.py` from the [endpoint package](../../certificates/ht-four-terminal-endpoint-fold-8151298/verify.py). Point `WORKERS70` to the five pinned source templates under `certificates/ht-four-terminal-global-to-seven-tenths/workers` in the checkout. The checkers require Python 3, NumPy and SymPy. They regenerate all fits at exact endpoints, not samples.

```sh
set -eu
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python regenerate_inputs.py --out inputs
python make815.py finite_base.py finite815
python make81513.py finite_base.py finite81513
for block in finite815 finite81513; do
  for engine in "$block"/*.py; do python "$engine"; done
done
python source_top.py "$WORKERS70" sources --scaled-base scaled_base.py
for band in 813 815 81513; do
  python "sources/$band/scaled.py" 76
  python "sources/$band/source_early.py" inputs/scaled_raw.json
  python "sources/$band/source_late.py" inputs/scaled_raw.json
  python "sources/$band/beta.py" inputs/scaled_u.json
  python "sources/$band/source12.py" inputs/phase12.json
  python "sources/$band/source18.py" inputs/phase18.json
done
for tag in 813 815 81513_outside; do
  python "sources/negative_$tag.py" inputs/scaled_u.json -7
done
python sources/gprime_81513_local.py inputs/scaled_u.json -147/20
python sources/gprime_81513_local.py inputs/scaled_u.json -69/10
python verify.py
python verify_lower_phase.py
python verify_inner_stationary.py
```

The proof uses the full independent exact runs and the true source-side signs, including the negative `−7` cap and both slope faces. Some regenerated source outputs retain historical mode labels; the printed rational coordinates are the ones checked.

## `make815.py`

```python
from pathlib import Path
import argparse
from hashlib import sha256
from fractions import Fraction as F
from collections import Counter
P=argparse.ArgumentParser()
P.add_argument('base',type=Path)
P.add_argument('output',type=Path,nargs='?')
P.add_argument('--dry',action='store_true',help='compile only; do not execute checkers or write files')
args=P.parse_args()
B=args.base.read_bytes().split(b'\nimport sys\n')[0]
assert sha256(B).hexdigest()=='d6462d3135c857bacf2f4ee5977ac6c22bc19e792155efc634164d01d9527d42'
BASE=B.decode()
MASS="def mass(aa,bb):\n W=lambda x:iw(aa,min(x,bb))\n c=(1-aa)**3\n def term(u,v,n,case):\n  l,h=xL(u,v)\n  if case==0:ML,MH=mu(u,v)\n  elif case==1: ML,MH=[z*W(bb) for z in mu(u,v)]\n  else:raise RuntimeError(case)\n  return (-n)*ML/sq(h)[1] if n<=0 else (-n)*MH/sq(l)[0]\n G=s.fraction(s.cancel((s.Rational(c)-(1-x)**3)*A/3+Cbar))\n return sum(term(u,v,n,0) for u,v,_,n in rat(G,aa,bb,6))+sum(term(u,v,n,1) for u,v,_,n in rat(Af,bb,F(1),6))\n"
PATCH={"ordinary_joint":"s=BASE\ns=s.replace('q0=F(187,252)','q0=F(4,5)').replace(')>q0',')>=q0')\ns=s.replace(' assert min(box(BC', ''' q=(1+1/BH)*TL/(1+TL);n=[F(comb(2*j,j),4**j)**2*q**j for j in range(50)];m0=sum(v*F(2*j+1,2*j+2) for j,v in enumerate(n))/(sum(n)+q**50/(1-q));m0=F((10**6*m0).__floor__(),10**6)\n assert min(box(BC''').replace('AC+F(29,50)*BC','AC+m0*BC')\ni,j=s.index('def mass('),s.index('\\nAC=')\ns=s[:i]+MASS+s[j:]","ordinary_tilt":"s=BASE\ns=s.replace('q0=F(187,252)','q0=F(4,5)').replace(')>q0',')>=q0')\ns=s.replace(' assert min(box(BC', ''' q=(1+1/BH)*TL/(1+TL);n=[F(comb(2*j,j),4**j)**2*q**j for j in range(50)];m0=sum(v*F(2*j+1,2*j+2) for j,v in enumerate(n))/(sum(n)+q**50/(1-q));m0=F((10**6*m0).__floor__(),10**6)\n assert min(box(BC''').replace('AC+F(29,50)*BC','AC+m0*BC')\ni,j=s.index('def mass('),s.index('\\nAC=')\ns=s[:i]+MASS+s[j:]\ns=s.replace('def check(',\"@lru_cache(None)\\ndef ex(x):\\n if x<0:\\n  a,b=ex(-x);return 1/b,1/a\\n z=S=F(1); N=max(32, int(2*x)+8)\\n for j in range(1,N+1):z*=x/j;S+=z\\n return S,S+(z*x/(N+1))/(1-x/(N+2))\\n\\n\\ndef check(\")\ns=s.replace(' P=sum(charge(u,v) for u,v in cells(lo,hi,104))',\" pos=[(sum(charge(u,v) for u,v in cells(a,b,8)),b-hi) for a,b in cells(lo,hi,13)]\\n P=sum(w for w,q in pos)\")\ns=s.replace(\" assert leftOK and rightOK\",\" if not rightOK:\\n  neg=[]\\n  for a,b in [*cells(la,lb,4),*cells(hi,F(1),8)]:\\n   v=mass(a,b)\\n   if v>0:neg.append((v,a-hi))\\n  def lower(a,b):\\n   return sum(w*ex(q*(a if q>=0 else b))[0] for w,q in neg)-sum(w*ex(q*(b if q>=0 else a))[1] for w,q in pos)\\n  SS=F(16)\\n  while SS<=64 and sum(w*ex(q*SS)[0] for w,q in neg if q>=0)<=P:SS*=2\\n  if SS<=64:\\n   todo=[(F(0),SS,0)];acc=[]\\n   while todo:\\n    a,b,n=todo.pop();v=lower(a,b)\\n    if v>0:acc.append(v);continue\\n    if n==9:break\\n    m=(a+b)/2;todo.extend([(a,m,n+1),(m,b,n+1)])\\n   else:\\n    rightOK=True\\n    print('PHASE-TILTED exact',SS,len(acc),(10**12*min(acc)).__floor__(),flush=True)\\n assert leftOK and rightOK\")","regular_C0zero":"s=BASE\ns=s.replace('q0=F(187,252)','q0=F(19,24)').replace(')>q0',')>=q0')\ns=s.replace(' assert min(box(BC', ''' q=(1+1/BH)*TL/(1+TL);n=[F(comb(2*j,j),4**j)**2*q**j for j in range(50)];m0=sum(v*F(2*j+1,2*j+2) for j,v in enumerate(n))/(sum(n)+q**50/(1-q));m0=F((10**6*m0).__floor__(),10**6)\n assert min(box(BC''').replace('AC+F(29,50)*BC','AC+m0*BC')\ni,j=s.index('def mass('),s.index('\\nAC=')\ns=s[:i]+MASS+s[j:]\ns=s.replace('q0=F(19,24)','q0=F(4,5)').replace('F(29,50)','F(59,100)')\nm=\"def origin_upper(x0):\\n q=(1+1/BH)*TL/(1+TL);n=[F(comb(2*j,j),4**j)**2*q**j for j in range(60)]\\n m=sum(v*F(2*j+1,2*j+2) for j,v in enumerate(n))/(sum(n)+q**60/(1-q))\\n assert min(box(BC,0,0)[0].values())>0\\n cont=min(box(AC+F((10**6*m).__floor__(),10**6)*BC,0,0)[0].values())\\n d0=max(0,-cont)*(BH+1)/(96*(BL-TH)*(BL-1))*F(22,7)\\n out=direct_height(x0)\\n print('origin upper', 'C upper', (10**12*d0).__ceil__(), 'D pivot upper',(10**12*out).__ceil__(),flush=True)\\n assert out<0,'origin negative height'\\n cuts=[F(0),F(1,100),F(1,50),F(3,100),F(1,20),F(3,40),F(1,10),x0]\\n return sum((d0 if a==0 else max(0,direct_height(a)))*iw(a,b) for a,b in zip(cuts,cuts[1:]))\\n\\n@lru_cache(None)\\ndef exp_bd(x):\\n if x<0:\\n  a,b=exp_bd(-x);return 1/b,1/a\\n z=S=F(1); N=max(32, int(2*x)+8)\\n for j in range(1,N+1):z*=x/j;S+=z\\n return S,S+(z*x/(N+1))/(1-x/(N+2))\\n\\ndef mixed_exact(seg,P):\\n if not any(c>0 for _,c in seg):return False\\n def rr(s,n):\\n  l=h=0\\n  for U,c in seg:\\n   a,b=exp_bd(c*s);w=U*c**n\\n   l+=w*(a if w>=0 else b);h+=w*(b if w>=0 else a)\\n  return l,h\\n if rr(0,1)[0]>=0:return rr(0,0)[0]>P\\n l,h=F(0),F(1)\\n while h<=32 and rr(h,1)[0]<0:h*=2\\n if h>32:return False\\n for _ in range(10):\\n  s=(l+h)/2;m,M=rr(s,1)\\n  if m>=0:h=s\\n  elif M<=0:l=s\\n  else:break\\n L=rr(l,0)[0]+min(0,rr(l,1)[0])*(h-l)\\n print('MIX CONVEX positive half min lo/hi',l,h,'margin floor',(10**12*(L-P)).__floor__(),flush=True)\\n return L>P\\n@lru_cache(None)\\ndef reg_table():\\n W=(1-x)*L\\n jj=s.factor(-2*bs**3*(t*t-1)/(3*(t-bs))/W.subs(x,0))\\n Ares=s.fraction(s.cancel(A-jj*(x*s.diff(W,x)-W)/(2*x)))\\n Bres=s.fraction(s.cancel(B-jj*W))\\n T=[]\\n for l,h,_,v in rat(Ares,F(1,100),F(1),9):\\n  a,b=xL(l,h);z=v/(sq(a)[0] if v>=0 else sq(b)[1])\\n  z=F(-((-z*S).__floor__()),S)\\n  m,M=mu(l,h);T.append((l,h,z,z*(M if z>=0 else m)))\\n return Bres,T\\n\\n@lru_cache(None)\\ndef direct_height(x0):\\n Bres,T=reg_table()\\n out=0\\n for l,h,u,v in T:\\n  if l>=x0:out+=v\\n  elif h>x0:\\n   m,M=mu(x0,h)\\n   out+=u*(M if u>=0 else m)\\n _,_,_,bb=next(rat(Bres,x0,x0,0))\\n l,h=pden(x0,x0);return out+bb/(l if bb>=0 else h)\\n\\ndef left_direct(a,b,n=12):\\n return sum(max(0,-max(direct_height(u),direct_height(v)))*iw(u,v) for u,v in cells(a,b,n))\\n\"\na=s.index('def check(')\ns=s[:a]+m+s[a:]\na=s.index(' q=(1+1/BH)*TL/(1+TL);n=',s.index('def check('))\nb=s.index(' coeff.cache_clear()',a)\ns=s[:a]+''' x0=F(3,25)\n V,ds=box(Z,F(0),F(1))\n signs=[(min(v for k,v in V.items() if k[0]==i),max(v for k,v in V.items() if k[0]==i)) for i in range(7)]\n assert all(signs[i][0]>0 for i in (0,5,6)) and all(signs[i][1]<0 for i in (1,2,3)),'two-turn guard'\n assert min(box(Z,x0,x0)[0].values())>0,'origin slope'\n'''+s[b:]\ns=s.replace(' lo,hi=map(F,(baseLo,baseHi))',' reg_table.cache_clear();direct_height.cache_clear()\\n C0=origin_upper(x0)\\n assert C0==0,\"C zero charge required\"\\n lo,hi=map(F,(baseLo,baseHi))')\na=s.index(' lm=mass(la,lb);')\ns=s[:a]+\" lm=left_direct(la,lb); rm=mass(hi,F(1))\\n print('geometry exact',lo,hi,la,lb,'margins floors',(10**12*(lm-P-C0)).__floor__(),(10**12*(rm-P)).__floor__(),flush=True)\\n assert lm>P+C0,'cumulative mass'\\n rightOK=rm>P+C0\\n if not rightOK:\\n  left=[]\\n  rest=C0\\n  for a,b in cells(la,lb,5):\\n   w=left_direct(a,b,3); d=min(rest,w);rest-=d;w-=d\\n   if w:left.append((w,a-hi))\\n  assert rest==0\\n  right=[(w,a-hi) for a,b in cells(hi,F(1),8) if (w:=mass(a,b))>0]\\n  rightOK=mixed_exact(left+right,P)\\n  if not rightOK:\\n   # The origin has already been netted against certified later left masses.\\n   terms=left+right\\n   def lower(aa,bb):\\n    L=sum(w*exp_bd(q*(aa if q>=0 else bb))[0] for w,q in terms)\\n    U=sum(w*exp_bd(q*(bb if q>=0 else aa))[1] for w,q in pos)\\n    return L-U\\n   S=F(16)\\n   while S<=64 and sum(w*exp_bd(q*S)[0] for w,q in right if q>=0)<=P:S*=2\\n   if S<=64:\\n    Q=[(F(0),S,0)];marg=[]\\n    while Q:\\n     a,b,d=Q.pop();v=lower(a,b)\\n     if v>0:marg.append(v);continue\\n     if d==10:break\\n     m=(a+b)/2;Q.extend([(m,b,d+1),(a,m,d+1)])\\n    else:\\n     rightOK=True\\n     print('PHASE-TILTED MASS PASS',S,len(marg), (10**12*min(marg)).__floor__(),flush=True)\\n\\n assert rightOK,'positive half mass'\\n return True\\n\"\ns=s.replace(' np,dp=s.Poly(N,x,t,bs),s.Poly(D,x,t,bs)', ''' ss=F(D.subs({x:s.Rational((1+XBASE)/2),t:s.Rational((TL+TH)/2),bs:s.Rational((BL+BH)/2)}));assert ss,'center denominator'\n if ss<0:N,D=-N,-D\n np,dp=s.Poly(N,x,t,bs),s.Poly(D,x,t,bs)''')\ns=s.replace(' P=sum(charge(u,v) for u,v in cells(lo,hi,104))',\" pos=[(sum(charge(u,v) for u,v in cells(a,b,8)),b-hi) for a,b in cells(lo,hi,13)]\\n P=sum(w for w,q in pos)\")","regular_postC":"s=BASE\ns=s.replace('q0=F(187,252)','q0=F(19,24)').replace(')>q0',')>=q0')\ns=s.replace(' assert min(box(BC', ''' q=(1+1/BH)*TL/(1+TL);n=[F(comb(2*j,j),4**j)**2*q**j for j in range(50)];m0=sum(v*F(2*j+1,2*j+2) for j,v in enumerate(n))/(sum(n)+q**50/(1-q));m0=F((10**6*m0).__floor__(),10**6)\n assert min(box(BC''').replace('AC+F(29,50)*BC','AC+m0*BC')\ni,j=s.index('def mass('),s.index('\\nAC=')\ns=s[:i]+MASS+s[j:]\ns=s.replace('q0=F(19,24)','q0=F(4,5)').replace('F(29,50)','F(59,100)')\nm=\"def origin_upper(x0):\\n q=(1+1/BH)*TL/(1+TL);n=[F(comb(2*j,j),4**j)**2*q**j for j in range(60)]\\n m=sum(v*F(2*j+1,2*j+2) for j,v in enumerate(n))/(sum(n)+q**60/(1-q))\\n assert min(box(BC,0,0)[0].values())>0\\n cont=min(box(AC+F((10**6*m).__floor__(),10**6)*BC,0,0)[0].values())\\n d0=max(0,-cont)*(BH+1)/(96*(BL-TH)*(BL-1))*F(22,7)\\n out=direct_height(x0)\\n print('origin upper', 'C upper', (10**12*d0).__ceil__(), 'D pivot upper',(10**12*out).__ceil__(),flush=True)\\n assert out<0,'origin negative height'\\n cuts=[F(0),F(1,100),F(1,50),F(3,100),F(1,20),F(3,40),F(1,10),x0]\\n return sum((d0 if a==0 else max(0,direct_height(a)))*iw(a,b) for a,b in zip(cuts,cuts[1:]))\\n\\n@lru_cache(None)\\ndef exp_bd(x):\\n if x<0:\\n  a,b=exp_bd(-x);return 1/b,1/a\\n z=S=F(1); N=max(32, int(2*x)+8)\\n for j in range(1,N+1):z*=x/j;S+=z\\n return S,S+(z*x/(N+1))/(1-x/(N+2))\\n\\ndef mixed_exact(seg,P):\\n if not any(c>0 for _,c in seg):return False\\n def rr(s,n):\\n  l=h=0\\n  for U,c in seg:\\n   a,b=exp_bd(c*s);w=U*c**n\\n   l+=w*(a if w>=0 else b);h+=w*(b if w>=0 else a)\\n  return l,h\\n if rr(0,1)[0]>=0:return rr(0,0)[0]>P\\n l,h=F(0),F(1)\\n while h<=32 and rr(h,1)[0]<0:h*=2\\n if h>32:return False\\n for _ in range(10):\\n  s=(l+h)/2;m,M=rr(s,1)\\n  if m>=0:h=s\\n  elif M<=0:l=s\\n  else:break\\n L=rr(l,0)[0]+min(0,rr(l,1)[0])*(h-l)\\n print('MIX CONVEX positive half min lo/hi',l,h,'margin floor',(10**12*(L-P)).__floor__(),flush=True)\\n return L>P\\n@lru_cache(None)\\ndef reg_table():\\n W=(1-x)*L\\n jj=s.factor(-2*bs**3*(t*t-1)/(3*(t-bs))/W.subs(x,0))\\n Ares=s.fraction(s.cancel(A-jj*(x*s.diff(W,x)-W)/(2*x)))\\n Bres=s.fraction(s.cancel(B-jj*W))\\n T=[]\\n for l,h,_,v in rat(Ares,F(1,100),F(1),9):\\n  a,b=xL(l,h);z=v/(sq(a)[0] if v>=0 else sq(b)[1])\\n  z=F(-((-z*S).__floor__()),S)\\n  m,M=mu(l,h);T.append((l,h,z,z*(M if z>=0 else m)))\\n return Bres,T\\n\\n@lru_cache(None)\\ndef direct_height(x0):\\n Bres,T=reg_table()\\n out=0\\n for l,h,u,v in T:\\n  if l>=x0:out+=v\\n  elif h>x0:\\n   m,M=mu(x0,h)\\n   out+=u*(M if u>=0 else m)\\n _,_,_,bb=next(rat(Bres,x0,x0,0))\\n l,h=pden(x0,x0);return out+bb/(l if bb>=0 else h)\\n\\ndef left_direct(a,b,n=12):\\n return sum(max(0,-max(direct_height(u),direct_height(v)))*iw(u,v) for u,v in cells(a,b,n))\\n\"\na=s.index('def check(')\ns=s[:a]+m+s[a:]\na=s.index(' q=(1+1/BH)*TL/(1+TL);n=',s.index('def check('))\nb=s.index(' coeff.cache_clear()',a)\ns=s[:a]+''' x0=F(3,25)\n V,ds=box(Z,F(0),F(1))\n signs=[(min(v for k,v in V.items() if k[0]==i),max(v for k,v in V.items() if k[0]==i)) for i in range(7)]\n assert all(signs[i][0]>0 for i in (0,5,6)) and all(signs[i][1]<0 for i in (1,2,3)),'two-turn guard'\n assert min(box(Z,x0,x0)[0].values())>0,'origin slope'\n'''+s[b:]\ns=s.replace(' lo,hi=map(F,(baseLo,baseHi))',' reg_table.cache_clear();direct_height.cache_clear()\\n C0=origin_upper(x0)\\n lo,hi=map(F,(baseLo,baseHi))')\na=s.index(' lm=mass(la,lb);')\ns=s[:a]+\" lm=left_direct(la,lb); rm=mass(hi,F(1))\\n print('geometry exact',lo,hi,la,lb,'margins floors',(10**12*(lm-P-C0)).__floor__(),(10**12*(rm-P)).__floor__(),flush=True)\\n assert lm>P+C0,'cumulative mass'\\n rightOK=rm>P+C0\\n if not rightOK:\\n  left=[]\\n  rest=C0\\n  for a,b in cells(la,lb,5):\\n   w=left_direct(a,b,3); d=min(rest,w);rest-=d;w-=d\\n   if w:left.append((w,a-hi))\\n  assert rest==0\\n  right=[(w,a-hi) for a,b in cells(hi,F(1),8) if (w:=mass(a,b))>0]\\n  rightOK=mixed_exact(left+right,P)\\n  if not rightOK:\\n   # The origin has already been netted against certified later left masses.\\n   terms=left+right\\n   def lower(aa,bb):\\n    L=sum(w*exp_bd(q*(aa if q>=0 else bb))[0] for w,q in terms)\\n    U=sum(w*exp_bd(q*(bb if q>=0 else aa))[1] for w,q in pos)\\n    return L-U\\n   S=F(16)\\n   while S<=64 and sum(w*exp_bd(q*S)[0] for w,q in right if q>=0)<=P:S*=2\\n   if S<=64:\\n    Q=[(F(0),S,0)];marg=[]\\n    while Q:\\n     a,b,d=Q.pop();v=lower(a,b)\\n     if v>0:marg.append(v);continue\\n     if d==10:break\\n     m=(a+b)/2;Q.extend([(m,b,d+1),(a,m,d+1)])\\n    else:\\n     rightOK=True\\n     print('PHASE-TILTED MASS PASS',S,len(marg), (10**12*min(marg)).__floor__(),flush=True)\\n\\n assert rightOK,'positive half mass'\\n return True\\n\"\ns=s.replace(' np,dp=s.Poly(N,x,t,bs),s.Poly(D,x,t,bs)', ''' ss=F(D.subs({x:s.Rational((1+XBASE)/2),t:s.Rational((TL+TH)/2),bs:s.Rational((BL+BH)/2)}));assert ss,'center denominator'\n if ss<0:N,D=-N,-D\n np,dp=s.Poly(N,x,t,bs),s.Poly(D,x,t,bs)''')\ns=s.replace(' P=sum(charge(u,v) for u,v in cells(lo,hi,104))',\" pos=[(sum(charge(u,v) for u,v in cells(a,b,8)),b-hi) for a,b in cells(lo,hi,13)]\\n P=sum(w for w,q in pos)\")","regular_extreme":"s=BASE\ns=s.replace('q0=F(187,252)','q0=F(19,24)').replace(')>q0',')>=q0')\ns=s.replace(' assert min(box(BC', ''' q=(1+1/BH)*TL/(1+TL);n=[F(comb(2*j,j),4**j)**2*q**j for j in range(50)];m0=sum(v*F(2*j+1,2*j+2) for j,v in enumerate(n))/(sum(n)+q**50/(1-q));m0=F((10**6*m0).__floor__(),10**6)\n assert min(box(BC''').replace('AC+F(29,50)*BC','AC+m0*BC')\ni,j=s.index('def mass('),s.index('\\nAC=')\ns=s[:i]+MASS+s[j:]\ns=s.replace('q0=F(19,24)','q0=F(4,5)').replace('F(29,50)','F(59,100)')\nm=\"def origin_upper(x0):\\n q=(1+1/BH)*TL/(1+TL);n=[F(comb(2*j,j),4**j)**2*q**j for j in range(60)]\\n m=sum(v*F(2*j+1,2*j+2) for j,v in enumerate(n))/(sum(n)+q**60/(1-q))\\n assert min(box(BC,0,0)[0].values())>0\\n cont=min(box(AC+F((10**6*m).__floor__(),10**6)*BC,0,0)[0].values())\\n qp=(1+1/BL)*TH/(1+TH);w=sum(F(comb(2*i,i),4**i)**2*qp**i for i in range(50))+qp**50/(1-qp)\\n I0=min(F(22,7),F(22,7)*w/sq(1+cmin)[0])\\n d0=max(0,-cont)*(BH+1)/(96*(BL-TH)*(BL-1))*I0\\n out=direct_height(x0)\\n print('origin upper', 'C upper', (10**12*d0).__ceil__(), 'D pivot upper',(10**12*out).__ceil__(),flush=True)\\n assert out<0,'origin negative height'\\n # Keep the tighter of the old segmented height cap and a derivative enclosure.\\n cuts=[F(0),F(1,100),F(1,50),F(3,100),F(1,20),F(3,40),x0]\\n crude=sum((d0 if a==0 else max(0,direct_height(a)))*iw(a,b) for a,b in zip(cuts,cuts[1:]))\\n def pow_half_antiderivative(x):\\n  v=F(2,3)*x-F(4,5)*x*x+F(2,7)*x*x*x\\n  l,h=sq(x)\\n  return v*l,v*h\\n cap=d0;M=F(0)\\n for a,b,l,h in rat((Z,-den),F(0),x0,6):\\n  Wmax=(1-a)*Lp(a,cmax)\\n  v=max(0,l/sq(Wmax)[1])\\n  ua,ub=sq(a);va,vb=sq(b)\\n  H=cap+2*v*ub\\n  if H>0:\\n   r=min(b,(H/(2*v))**2) if v else b\\n   if r>a:\\n    A0,A1=pow_half_antiderivative(a);B0,B1=pow_half_antiderivative(r)\\n    M+=max(0,H*iw(a,r)-2*v*(B0-A1))\\n  cap=H-2*v*va\\n print('origin charge old/new floors',(10**12*crude).__ceil__(),(10**12*M).__ceil__(),flush=True)\\n return min(crude,M)\\n\\n@lru_cache(None)\\ndef exp_bd(x):\\n if x<0:\\n  a,b=exp_bd(-x);return 1/b,1/a\\n z=S=F(1); N=max(32, int(2*x)+8)\\n for j in range(1,N+1):z*=x/j;S+=z\\n return S,S+(z*x/(N+1))/(1-x/(N+2))\\n\\ndef mixed_exact(seg,P):\\n if not any(c>0 for _,c in seg):return False\\n def rr(s,n):\\n  l=h=0\\n  for U,c in seg:\\n   a,b=exp_bd(c*s);w=U*c**n\\n   l+=w*(a if w>=0 else b);h+=w*(b if w>=0 else a)\\n  return l,h\\n if rr(0,1)[0]>=0:return rr(0,0)[0]>P\\n l,h=F(0),F(1)\\n while h<=32 and rr(h,1)[0]<0:h*=2\\n if h>32:return False\\n for _ in range(10):\\n  s=(l+h)/2;m,M=rr(s,1)\\n  if m>=0:h=s\\n  elif M<=0:l=s\\n  else:break\\n L=rr(l,0)[0]+min(0,rr(l,1)[0])*(h-l)\\n print('MIX CONVEX positive half min lo/hi',l,h,'margin floor',(10**12*(L-P)).__floor__(),flush=True)\\n return L>P\\n@lru_cache(None)\\ndef reg_table():\\n W=(1-x)*L\\n jj=s.factor(-2*bs**3*(t*t-1)/(3*(t-bs))/W.subs(x,0))\\n Ares=s.fraction(s.cancel(A-jj*(x*s.diff(W,x)-W)/(2*x)))\\n Bres=s.fraction(s.cancel(B-jj*W))\\n T=[]\\n for l,h,_,v in rat(Ares,F(1,100),F(1),10):\\n  a,b=xL(l,h);z=v/(sq(a)[0] if v>=0 else sq(b)[1])\\n  z=F(-((-z*S).__floor__()),S)\\n  m,M=mu(l,h);T.append((l,h,z,z*(M if z>=0 else m)))\\n return Bres,T\\n\\n@lru_cache(None)\\ndef direct_height(x0):\\n Bres,T=reg_table()\\n out=0\\n for l,h,u,v in T:\\n  if l>=x0:out+=v\\n  elif h>x0:\\n   m,M=mu(x0,h)\\n   out+=u*(M if u>=0 else m)\\n _,_,_,bb=next(rat(Bres,x0,x0,0))\\n l,h=pden(x0,x0);return out+bb/(l if bb>=0 else h)\\n\\ndef left_direct(a,b,n=24):\\n return sum(max(0,-max(direct_height(u),direct_height(v)))*iw(u,v) for u,v in cells(a,b,n))\\n\"\na=s.index('def check(')\ns=s[:a]+m+s[a:]\na=s.index(' q=(1+1/BH)*TL/(1+TL);n=',s.index('def check('))\nb=s.index(' coeff.cache_clear()',a)\ns=s[:a]+''' x0=F(1,10)\n V,ds=box(Z,F(0),F(1))\n signs=[(min(v for k,v in V.items() if k[0]==i),max(v for k,v in V.items() if k[0]==i)) for i in range(7)]\n assert all(signs[i][0]>0 for i in (0,4,5,6)) and all(signs[i][1]<0 for i in (1,2,3)),'two-turn guard'\n assert min(box(Z,x0,x0)[0].values())>0,'origin slope'\n'''+s[b:]\ns=s.replace(' lo,hi=map(F,(baseLo,baseHi))',' reg_table.cache_clear();direct_height.cache_clear()\\n C0=origin_upper(x0)\\n lo,hi=map(F,(baseLo,baseHi))')\na=s.index(' lm=mass(la,lb);')\ns=s[:a]+\" lm=left_direct(la,lb); rm=mass(hi,F(1))\\n print('geometry exact',lo,hi,la,lb,'margins floors',(10**12*(lm-P-C0)).__floor__(),(10**12*(rm-P)).__floor__(),flush=True)\\n assert lm>P+C0,'cumulative mass'\\n rightOK=rm>P+C0\\n if not rightOK:\\n  left=[]\\n  rest=C0\\n  for a,b in cells(la,lb,5):\\n   w=left_direct(a,b,3); d=min(rest,w);rest-=d;w-=d\\n   if w:left.append((w,a-hi))\\n  assert rest==0\\n  right=[(w,a-hi) for a,b in cells(hi,F(1),8) if (w:=mass(a,b))>0]\\n  rightOK=mixed_exact(left+right,P)\\n  if not rightOK:\\n   # The origin has already been netted against certified later left masses.\\n   terms=left+right\\n   def lower(aa,bb):\\n    L=sum(w*exp_bd(q*(aa if q>=0 else bb))[0] for w,q in terms)\\n    U=sum(w*exp_bd(q*(bb if q>=0 else aa))[1] for w,q in pos)\\n    return L-U\\n   S=F(16)\\n   while S<=64 and sum(w*exp_bd(q*S)[0] for w,q in right if q>=0)<=P:S*=2\\n   if S<=64:\\n    Q=[(F(0),S,0)];marg=[]\\n    while Q:\\n     a,b,d=Q.pop();v=lower(a,b)\\n     if v>0:marg.append(v);continue\\n     if d==10:break\\n     m=(a+b)/2;Q.extend([(m,b,d+1),(a,m,d+1)])\\n    else:\\n     rightOK=True\\n     print('PHASE-TILTED MASS PASS',S,len(marg), (10**12*min(marg)).__floor__(),flush=True)\\n\\n assert rightOK,'positive half mass'\\n return True\\n\"\ns=s.replace(' np,dp=s.Poly(N,x,t,bs),s.Poly(D,x,t,bs)', ''' ss=F(D.subs({x:s.Rational((1+XBASE)/2),t:s.Rational((TL+TH)/2),bs:s.Rational((BL+BH)/2)}));assert ss,'center denominator'\n if ss<0:N,D=-N,-D\n np,dp=s.Poly(N,x,t,bs),s.Poly(D,x,t,bs)''')\ns=s.replace(' P=sum(charge(u,v) for u,v in cells(lo,hi,104))',\" pos=[(sum(charge(u,v) for u,v in cells(a,b,8)),b-hi) for a,b in cells(lo,hi,13)]\\n P=sum(w for w,q in pos)\")\ns=s.replace('def pden(a,b):return sq(b*(1-b)*Lp(b,cmin))[0],sq(a*(1-a)*Lp(a,cmax))[1]',\"def pden(a,b):\\n if a>=F(1,2) or a==b:return sq(b*(1-b)*Lp(b,cmin))[0],sq(a*(1-a)*Lp(a,cmax))[1]\\n def pv(z,c):return z*(1-z)*Lp(z,c)\\n l=min(pv(a,cmin),pv(b,cmin));c=cmax\\n u,v=sq(4+4*c+4*c*c)\\n z0,z1=(2+4*c-v)/(6*c),(2+4*c-u)/(6*c)\\n h=max(pv(a,c),pv(b,c))\\n x0,x1=max(a,z0),min(b,z1)\\n if x0<=x1:h=max(h,x1*(1-x0)*Lp(x0,c))\\n return sq(l)[0],sq(h)[1]\")"}
ROWS=[["low-joint","26/25","209/200","81/100","163/200","233/250","991/1000","21/25","179/200"],["low-joint","209/200","21/20","81/100","163/200","233/250","991/1000","21/25","179/200"],["low-joint","21/20","211/200","81/100","163/200","931/1000","991/1000","21/25","179/200"],["low-joint","211/200","53/50","81/100","163/200","929/1000","991/1000","21/25","179/200"],["low-joint","53/50","213/200","81/100","203/250","459/500","989/1000","21/25","447/500"],["low-joint","213/200","107/100","81/100","203/250","917/1000","989/1000","21/25","447/500"],["low-joint","53/50","213/200","203/250","163/200","917/1000","989/1000","21/25","447/500"],["low-joint","213/200","107/100","203/250","163/200","229/250","989/1000","21/25","447/500"],["low-joint","107/100","43/40","81/100","811/1000","1811/2000","991/1000","21/25","179/200"],["low-joint","43/40","27/25","81/100","811/1000","903/1000","991/1000","21/25","179/200"],["low-joint","107/100","43/40","811/1000","203/250","181/200","991/1000","21/25","179/200"],["low-joint","43/40","27/25","811/1000","203/250","903/1000","991/1000","21/25","179/200"],["low-joint","107/100","43/40","203/250","813/1000","1809/2000","991/1000","21/25","179/200"],["low-joint","43/40","27/25","203/250","813/1000","361/400","991/1000","21/25","179/200"],["low-joint","107/100","43/40","813/1000","163/200","113/125","991/1000","21/25","179/200"],["low-joint","43/40","27/25","813/1000","163/200","1803/2000","991/1000","21/25","179/200"],["low-joint","27/25","217/200","81/100","811/1000","1791/2000","991/1000","21/25","223/250"],["low-joint","217/200","109/100","81/100","811/1000","71/80","991/1000","21/25","1773/2000"],["low-joint","27/25","217/200","811/1000","203/250","179/200","991/1000","21/25","223/250"],["low-joint","217/200","109/100","811/1000","203/250","71/80","991/1000","21/25","1773/2000"],["low-joint","27/25","217/200","203/250","813/1000","179/200","991/1000","21/25","223/250"],["low-joint","217/200","109/100","203/250","813/1000","887/1000","991/1000","21/25","443/500"],["low-joint","27/25","217/200","813/1000","163/200","447/500","991/1000","21/25","223/250"],["low-joint","217/200","109/100","813/1000","163/200","1771/2000","991/1000","21/25","1769/2000"],["low-final-tilt","109/100","219/200","81/100","813/1000","87/100","989/1000","4/5","869/1000"],["low-final-tilt","109/100","219/200","813/1000","163/200","87/100","989/1000","4/5","869/1000"],["low-final-tilt","219/200","11/10","81/100","813/1000","1739/2000","989/1000","4/5","1737/2000"],["low-final-tilt","219/200","11/10","813/1000","163/200","869/1000","989/1000","4/5","217/250"],["high0-tilt","11/10","9/8","81/100","203/250","77/100","191/200","451/1000","187/250"],["high0-tilt","11/10","9/8","203/250","163/200","77/100","191/200","451/1000","187/250"],["high1-tilt","9/8","23/20","81/100","203/250","361/500","191/200","451/1000","721/1000"],["high1-tilt","9/8","23/20","203/250","163/200","143/200","191/200","451/1000","357/500"],["high2-C0zero","23/20","93/80","81/100","13/16","7/10","941/1000","1/8","1/2"],["high2-C0zero","93/80","47/40","81/100","13/16","16/25","941/1000","1/8","1/2"],["high2-C0zero","23/20","93/80","13/16","163/200","69/100","941/1000","1/8","1/2"],["high2-C0zero","93/80","47/40","13/16","163/200","631/1000","941/1000","1/8","1/2"],["high3-postC","47/40","19/16","81/100","13/16","549/1000","93/100","1/8","1/2"],["high3-postC","47/40","19/16","13/16","163/200","133/250","93/100","1/8","1/2"],["high4-postC","19/16","191/160","81/100","813/1000","511/1000","911/1000","101/1000","51/100"],["high4-postC","19/16","191/160","813/1000","163/200","101/200","911/1000","101/1000","63/125"],["high4-postC","191/160","383/320","81/100","813/1000","62/125","911/1000","101/1000","99/200"],["high4-postC","191/160","383/320","813/1000","163/200","489/1000","911/1000","101/1000","61/125"],["high4-postC","383/320","767/640","81/100","813/1000","487/1000","911/1000","101/1000","243/500"],["high4-postC","383/320","767/640","813/1000","163/200","481/1000","911/1000","101/1000","12/25"],["high4-postC","767/640","307/256","81/100","813/1000","483/1000","911/1000","101/1000","241/500"],["high4-postC","307/256","6/5","81/100","813/1000","469/1000","911/1000","101/1000","117/250"],["high4-postC","767/640","307/256","813/1000","163/200","477/1000","911/1000","101/1000","119/250"],["high4-postC","307/256","6/5","813/1000","163/200","58/125","911/1000","101/1000","463/1000"]]
FIG={
 'low-joint':('ordinary_joint','.60','.83',7,'.0005'),
 'low-final-tilt':('ordinary_tilt','.58','.77',8,'.0005'),
 'high0-tilt':('ordinary_tilt','.45','.58',8,'.001'),
 'high1-tilt':('ordinary_tilt','.45','.58',8,'.001'),
 'high2-C0zero':('regular_C0zero','.01','.50',9,'.001'),
 'high3-postC':('regular_postC','.01','.50',9,'.001'),
 'high4-postC':('regular_extreme','0','.455',9,'.001'),
}
required={ 'ordinary_joint':24, 'ordinary_tilt':8, 'regular_C0zero':4, 'regular_postC':2, 'regular_extreme':10 }
assert len(ROWS)==48 and all(len(x)==9 for x in ROWS)
R=[tuple(map(F,r[1:5])) for r in ROWS]
assert len(R)==len(set(R))
xs=sorted({x for a,b,l,h in R for x in (a,b)});ts=sorted({t for a,b,l,h in R for t in (l,h)})
assert [xs[0],xs[-1],ts[0],ts[-1]]==list(map(F,['26/25','6/5','81/100','163/200']))
assert (len(xs)-1,len(ts)-1)==(22,5)
assert all(sum(a<=p<q<=b and l<=u<v<=h for a,b,l,h in R)==1 for p,q in zip(xs,xs[1:]) for u,v in zip(ts,ts[1:]))
assert Counter(FIG[r[0]][0] for r in ROWS)==required
driver="""
def replay(begin,stop):
 assert 0<=begin<stop<=len(ROWS)
 for index,(tag,a,b,l,h,lo,hi,la,lb,xbase,org,depth,step) in enumerate(ROWS[begin:stop],begin):
  print('FIXED',index,tag,a,b,l,h,flush=True)
  assert check(F(a),F(b),F(l),F(h),lo,hi,lb,la,xbase,org,depth,step,1)
  print('PASS FIXED',index,tag,a,b,l,h,flush=True)
 print('FINISHED FIXED',begin,stop,flush=True)
import sys
if len(sys.argv)==1:replay(0,len(ROWS))
else:
 assert len(sys.argv)==3
 replay(int(sys.argv[1]),int(sys.argv[2]))
"""
if not args.dry:
 assert args.output is not None
 args.output.mkdir(exist_ok=False)
for name,patch in PATCH.items():
 ns={'BASE':BASE,'MASS':MASS}
 exec(compile(patch,f'<{name} transform>','exec'),ns)
 checked=ns['s']
 rows=[r+list(FIG[r[0]][1:]) for r in ROWS if FIG[r[0]][0]==name]
 assert len(rows)==required[name]
 out=checked+'\nROWS='+repr(rows)+'\n'+driver
 compile(out,name+'.py','exec')
 digest=sha256(out.encode()).hexdigest()
 if not args.dry:(args.output/(name+'.py')).write_text(out)
 print(name,len(rows),digest,flush=True)
print('COVER exact 48 rows, 110 atoms; '+('compile-only' if args.dry else 'emitted five engines'),flush=True)

```

## `make81513.py`

```python
from pathlib import Path
import argparse
from hashlib import sha256
from fractions import Fraction as F
from collections import Counter
P=argparse.ArgumentParser()
P.add_argument('base',type=Path)
P.add_argument('output',type=Path,nargs='?')
P.add_argument('--dry',action='store_true',help='compile only; do not execute checkers or write files')
args=P.parse_args()
B=args.base.read_bytes().split(b'\nimport sys\n')[0]
assert sha256(B).hexdigest()=='d6462d3135c857bacf2f4ee5977ac6c22bc19e792155efc634164d01d9527d42'
BASE=B.decode()
MASS="def mass(aa,bb):\n W=lambda x:iw(aa,min(x,bb))\n c=(1-aa)**3\n def term(u,v,n,case):\n  l,h=xL(u,v)\n  if case==0:ML,MH=mu(u,v)\n  elif case==1: ML,MH=[z*W(bb) for z in mu(u,v)]\n  else:raise RuntimeError(case)\n  return (-n)*ML/sq(h)[1] if n<=0 else (-n)*MH/sq(l)[0]\n G=s.fraction(s.cancel((s.Rational(c)-(1-x)**3)*A/3+Cbar))\n return sum(term(u,v,n,0) for u,v,_,n in rat(G,aa,bb,6))+sum(term(u,v,n,1) for u,v,_,n in rat(Af,bb,F(1),6))\n"
PATCH={"ordinary_joint":"s=BASE\ns=s.replace('q0=F(187,252)','q0=F(4,5)').replace(')>q0',')>=q0')\ns=s.replace(' assert min(box(BC', ''' q=(1+1/BH)*TL/(1+TL);n=[F(comb(2*j,j),4**j)**2*q**j for j in range(50)];m0=sum(v*F(2*j+1,2*j+2) for j,v in enumerate(n))/(sum(n)+q**50/(1-q));m0=F((10**6*m0).__floor__(),10**6)\n assert min(box(BC''').replace('AC+F(29,50)*BC','AC+m0*BC')\ni,j=s.index('def mass('),s.index('\\nAC=')\ns=s[:i]+MASS+s[j:]","ordinary_tilt":"s=BASE\ns=s.replace('q0=F(187,252)','q0=F(4,5)').replace(')>q0',')>=q0')\ns=s.replace(' assert min(box(BC', ''' q=(1+1/BH)*TL/(1+TL);n=[F(comb(2*j,j),4**j)**2*q**j for j in range(50)];m0=sum(v*F(2*j+1,2*j+2) for j,v in enumerate(n))/(sum(n)+q**50/(1-q));m0=F((10**6*m0).__floor__(),10**6)\n assert min(box(BC''').replace('AC+F(29,50)*BC','AC+m0*BC')\ni,j=s.index('def mass('),s.index('\\nAC=')\ns=s[:i]+MASS+s[j:]\ns=s.replace('def check(',\"@lru_cache(None)\\ndef ex(x):\\n if x<0:\\n  a,b=ex(-x);return 1/b,1/a\\n z=S=F(1); N=max(32, int(2*x)+8)\\n for j in range(1,N+1):z*=x/j;S+=z\\n return S,S+(z*x/(N+1))/(1-x/(N+2))\\n\\n\\ndef check(\")\ns=s.replace(' P=sum(charge(u,v) for u,v in cells(lo,hi,104))',\" pos=[(sum(charge(u,v) for u,v in cells(a,b,8)),b-hi) for a,b in cells(lo,hi,13)]\\n P=sum(w for w,q in pos)\")\ns=s.replace(\" assert leftOK and rightOK\",\" if not rightOK:\\n  neg=[]\\n  for a,b in [*cells(la,lb,4),*cells(hi,F(1),8)]:\\n   v=mass(a,b)\\n   if v>0:neg.append((v,a-hi))\\n  def lower(a,b):\\n   return sum(w*ex(q*(a if q>=0 else b))[0] for w,q in neg)-sum(w*ex(q*(b if q>=0 else a))[1] for w,q in pos)\\n  SS=F(16)\\n  while SS<=64 and sum(w*ex(q*SS)[0] for w,q in neg if q>=0)<=P:SS*=2\\n  if SS<=64:\\n   todo=[(F(0),SS,0)];acc=[]\\n   while todo:\\n    a,b,n=todo.pop();v=lower(a,b)\\n    if v>0:acc.append(v);continue\\n    if n==9:break\\n    m=(a+b)/2;todo.extend([(a,m,n+1),(m,b,n+1)])\\n   else:\\n    rightOK=True\\n    print('PHASE-TILTED exact',SS,len(acc),(10**12*min(acc)).__floor__(),flush=True)\\n assert leftOK and rightOK\")","regular_C0zero":"s=BASE\ns=s.replace('q0=F(187,252)','q0=F(19,24)').replace(')>q0',')>=q0')\ns=s.replace(' assert min(box(BC', ''' q=(1+1/BH)*TL/(1+TL);n=[F(comb(2*j,j),4**j)**2*q**j for j in range(50)];m0=sum(v*F(2*j+1,2*j+2) for j,v in enumerate(n))/(sum(n)+q**50/(1-q));m0=F((10**6*m0).__floor__(),10**6)\n assert min(box(BC''').replace('AC+F(29,50)*BC','AC+m0*BC')\ni,j=s.index('def mass('),s.index('\\nAC=')\ns=s[:i]+MASS+s[j:]\ns=s.replace('q0=F(19,24)','q0=F(4,5)').replace('F(29,50)','F(59,100)')\nm=\"def origin_upper(x0):\\n q=(1+1/BH)*TL/(1+TL);n=[F(comb(2*j,j),4**j)**2*q**j for j in range(60)]\\n m=sum(v*F(2*j+1,2*j+2) for j,v in enumerate(n))/(sum(n)+q**60/(1-q))\\n assert min(box(BC,0,0)[0].values())>0\\n cont=min(box(AC+F((10**6*m).__floor__(),10**6)*BC,0,0)[0].values())\\n d0=max(0,-cont)*(BH+1)/(96*(BL-TH)*(BL-1))*F(22,7)\\n out=direct_height(x0)\\n print('origin upper', 'C upper', (10**12*d0).__ceil__(), 'D pivot upper',(10**12*out).__ceil__(),flush=True)\\n assert out<0,'origin negative height'\\n cuts=[F(0),F(1,100),F(1,50),F(3,100),F(1,20),F(3,40),F(1,10),x0]\\n return sum((d0 if a==0 else max(0,direct_height(a)))*iw(a,b) for a,b in zip(cuts,cuts[1:]))\\n\\n@lru_cache(None)\\ndef exp_bd(x):\\n if x<0:\\n  a,b=exp_bd(-x);return 1/b,1/a\\n z=S=F(1); N=max(32, int(2*x)+8)\\n for j in range(1,N+1):z*=x/j;S+=z\\n return S,S+(z*x/(N+1))/(1-x/(N+2))\\n\\ndef mixed_exact(seg,P):\\n if not any(c>0 for _,c in seg):return False\\n def rr(s,n):\\n  l=h=0\\n  for U,c in seg:\\n   a,b=exp_bd(c*s);w=U*c**n\\n   l+=w*(a if w>=0 else b);h+=w*(b if w>=0 else a)\\n  return l,h\\n if rr(0,1)[0]>=0:return rr(0,0)[0]>P\\n l,h=F(0),F(1)\\n while h<=32 and rr(h,1)[0]<0:h*=2\\n if h>32:return False\\n for _ in range(10):\\n  s=(l+h)/2;m,M=rr(s,1)\\n  if m>=0:h=s\\n  elif M<=0:l=s\\n  else:break\\n L=rr(l,0)[0]+min(0,rr(l,1)[0])*(h-l)\\n print('MIX CONVEX positive half min lo/hi',l,h,'margin floor',(10**12*(L-P)).__floor__(),flush=True)\\n return L>P\\n@lru_cache(None)\\ndef reg_table():\\n W=(1-x)*L\\n jj=s.factor(-2*bs**3*(t*t-1)/(3*(t-bs))/W.subs(x,0))\\n Ares=s.fraction(s.cancel(A-jj*(x*s.diff(W,x)-W)/(2*x)))\\n Bres=s.fraction(s.cancel(B-jj*W))\\n T=[]\\n for l,h,_,v in rat(Ares,F(1,100),F(1),9):\\n  a,b=xL(l,h);z=v/(sq(a)[0] if v>=0 else sq(b)[1])\\n  z=F(-((-z*S).__floor__()),S)\\n  m,M=mu(l,h);T.append((l,h,z,z*(M if z>=0 else m)))\\n return Bres,T\\n\\n@lru_cache(None)\\ndef direct_height(x0):\\n Bres,T=reg_table()\\n out=0\\n for l,h,u,v in T:\\n  if l>=x0:out+=v\\n  elif h>x0:\\n   m,M=mu(x0,h)\\n   out+=u*(M if u>=0 else m)\\n _,_,_,bb=next(rat(Bres,x0,x0,0))\\n l,h=pden(x0,x0);return out+bb/(l if bb>=0 else h)\\n\\ndef left_direct(a,b,n=12):\\n return sum(max(0,-max(direct_height(u),direct_height(v)))*iw(u,v) for u,v in cells(a,b,n))\\n\"\na=s.index('def check(')\ns=s[:a]+m+s[a:]\na=s.index(' q=(1+1/BH)*TL/(1+TL);n=',s.index('def check('))\nb=s.index(' coeff.cache_clear()',a)\ns=s[:a]+''' x0=F(3,25)\n V,ds=box(Z,F(0),F(1))\n signs=[(min(v for k,v in V.items() if k[0]==i),max(v for k,v in V.items() if k[0]==i)) for i in range(7)]\n assert all(signs[i][0]>0 for i in (0,5,6)) and all(signs[i][1]<0 for i in (1,2,3)),'two-turn guard'\n assert min(box(Z,x0,x0)[0].values())>0,'origin slope'\n'''+s[b:]\ns=s.replace(' lo,hi=map(F,(baseLo,baseHi))',' reg_table.cache_clear();direct_height.cache_clear()\\n C0=origin_upper(x0)\\n assert C0==0,\"C zero charge required\"\\n lo,hi=map(F,(baseLo,baseHi))')\na=s.index(' lm=mass(la,lb);')\ns=s[:a]+\" lm=left_direct(la,lb); rm=mass(hi,F(1))\\n print('geometry exact',lo,hi,la,lb,'margins floors',(10**12*(lm-P-C0)).__floor__(),(10**12*(rm-P)).__floor__(),flush=True)\\n assert lm>P+C0,'cumulative mass'\\n rightOK=rm>P+C0\\n if not rightOK:\\n  left=[]\\n  rest=C0\\n  for a,b in cells(la,lb,5):\\n   w=left_direct(a,b,3); d=min(rest,w);rest-=d;w-=d\\n   if w:left.append((w,a-hi))\\n  assert rest==0\\n  right=[(w,a-hi) for a,b in cells(hi,F(1),8) if (w:=mass(a,b))>0]\\n  rightOK=mixed_exact(left+right,P)\\n  if not rightOK:\\n   # The origin has already been netted against certified later left masses.\\n   terms=left+right\\n   def lower(aa,bb):\\n    L=sum(w*exp_bd(q*(aa if q>=0 else bb))[0] for w,q in terms)\\n    U=sum(w*exp_bd(q*(bb if q>=0 else aa))[1] for w,q in pos)\\n    return L-U\\n   S=F(16)\\n   while S<=64 and sum(w*exp_bd(q*S)[0] for w,q in right if q>=0)<=P:S*=2\\n   if S<=64:\\n    Q=[(F(0),S,0)];marg=[]\\n    while Q:\\n     a,b,d=Q.pop();v=lower(a,b)\\n     if v>0:marg.append(v);continue\\n     if d==10:break\\n     m=(a+b)/2;Q.extend([(m,b,d+1),(a,m,d+1)])\\n    else:\\n     rightOK=True\\n     print('PHASE-TILTED MASS PASS',S,len(marg), (10**12*min(marg)).__floor__(),flush=True)\\n\\n assert rightOK,'positive half mass'\\n return True\\n\"\ns=s.replace(' np,dp=s.Poly(N,x,t,bs),s.Poly(D,x,t,bs)', ''' ss=F(D.subs({x:s.Rational((1+XBASE)/2),t:s.Rational((TL+TH)/2),bs:s.Rational((BL+BH)/2)}));assert ss,'center denominator'\n if ss<0:N,D=-N,-D\n np,dp=s.Poly(N,x,t,bs),s.Poly(D,x,t,bs)''')\ns=s.replace(' P=sum(charge(u,v) for u,v in cells(lo,hi,104))',\" pos=[(sum(charge(u,v) for u,v in cells(a,b,8)),b-hi) for a,b in cells(lo,hi,13)]\\n P=sum(w for w,q in pos)\")","regular_postC":"s=BASE\ns=s.replace('q0=F(187,252)','q0=F(19,24)').replace(')>q0',')>=q0')\ns=s.replace(' assert min(box(BC', ''' q=(1+1/BH)*TL/(1+TL);n=[F(comb(2*j,j),4**j)**2*q**j for j in range(50)];m0=sum(v*F(2*j+1,2*j+2) for j,v in enumerate(n))/(sum(n)+q**50/(1-q));m0=F((10**6*m0).__floor__(),10**6)\n assert min(box(BC''').replace('AC+F(29,50)*BC','AC+m0*BC')\ni,j=s.index('def mass('),s.index('\\nAC=')\ns=s[:i]+MASS+s[j:]\ns=s.replace('q0=F(19,24)','q0=F(4,5)').replace('F(29,50)','F(59,100)')\nm=\"def origin_upper(x0):\\n q=(1+1/BH)*TL/(1+TL);n=[F(comb(2*j,j),4**j)**2*q**j for j in range(60)]\\n m=sum(v*F(2*j+1,2*j+2) for j,v in enumerate(n))/(sum(n)+q**60/(1-q))\\n assert min(box(BC,0,0)[0].values())>0\\n cont=min(box(AC+F((10**6*m).__floor__(),10**6)*BC,0,0)[0].values())\\n d0=max(0,-cont)*(BH+1)/(96*(BL-TH)*(BL-1))*F(22,7)\\n out=direct_height(x0)\\n print('origin upper', 'C upper', (10**12*d0).__ceil__(), 'D pivot upper',(10**12*out).__ceil__(),flush=True)\\n assert out<0,'origin negative height'\\n cuts=[F(0),F(1,100),F(1,50),F(3,100),F(1,20),F(3,40),F(1,10),x0]\\n return sum((d0 if a==0 else max(0,direct_height(a)))*iw(a,b) for a,b in zip(cuts,cuts[1:]))\\n\\n@lru_cache(None)\\ndef exp_bd(x):\\n if x<0:\\n  a,b=exp_bd(-x);return 1/b,1/a\\n z=S=F(1); N=max(32, int(2*x)+8)\\n for j in range(1,N+1):z*=x/j;S+=z\\n return S,S+(z*x/(N+1))/(1-x/(N+2))\\n\\ndef mixed_exact(seg,P):\\n if not any(c>0 for _,c in seg):return False\\n def rr(s,n):\\n  l=h=0\\n  for U,c in seg:\\n   a,b=exp_bd(c*s);w=U*c**n\\n   l+=w*(a if w>=0 else b);h+=w*(b if w>=0 else a)\\n  return l,h\\n if rr(0,1)[0]>=0:return rr(0,0)[0]>P\\n l,h=F(0),F(1)\\n while h<=32 and rr(h,1)[0]<0:h*=2\\n if h>32:return False\\n for _ in range(10):\\n  s=(l+h)/2;m,M=rr(s,1)\\n  if m>=0:h=s\\n  elif M<=0:l=s\\n  else:break\\n L=rr(l,0)[0]+min(0,rr(l,1)[0])*(h-l)\\n print('MIX CONVEX positive half min lo/hi',l,h,'margin floor',(10**12*(L-P)).__floor__(),flush=True)\\n return L>P\\n@lru_cache(None)\\ndef reg_table():\\n W=(1-x)*L\\n jj=s.factor(-2*bs**3*(t*t-1)/(3*(t-bs))/W.subs(x,0))\\n Ares=s.fraction(s.cancel(A-jj*(x*s.diff(W,x)-W)/(2*x)))\\n Bres=s.fraction(s.cancel(B-jj*W))\\n T=[]\\n for l,h,_,v in rat(Ares,F(1,100),F(1),9):\\n  a,b=xL(l,h);z=v/(sq(a)[0] if v>=0 else sq(b)[1])\\n  z=F(-((-z*S).__floor__()),S)\\n  m,M=mu(l,h);T.append((l,h,z,z*(M if z>=0 else m)))\\n return Bres,T\\n\\n@lru_cache(None)\\ndef direct_height(x0):\\n Bres,T=reg_table()\\n out=0\\n for l,h,u,v in T:\\n  if l>=x0:out+=v\\n  elif h>x0:\\n   m,M=mu(x0,h)\\n   out+=u*(M if u>=0 else m)\\n _,_,_,bb=next(rat(Bres,x0,x0,0))\\n l,h=pden(x0,x0);return out+bb/(l if bb>=0 else h)\\n\\ndef left_direct(a,b,n=12):\\n return sum(max(0,-max(direct_height(u),direct_height(v)))*iw(u,v) for u,v in cells(a,b,n))\\n\"\na=s.index('def check(')\ns=s[:a]+m+s[a:]\na=s.index(' q=(1+1/BH)*TL/(1+TL);n=',s.index('def check('))\nb=s.index(' coeff.cache_clear()',a)\ns=s[:a]+''' x0=F(3,25)\n V,ds=box(Z,F(0),F(1))\n signs=[(min(v for k,v in V.items() if k[0]==i),max(v for k,v in V.items() if k[0]==i)) for i in range(7)]\n assert all(signs[i][0]>0 for i in (0,5,6)) and all(signs[i][1]<0 for i in (1,2,3)),'two-turn guard'\n assert min(box(Z,x0,x0)[0].values())>0,'origin slope'\n'''+s[b:]\ns=s.replace(' lo,hi=map(F,(baseLo,baseHi))',' reg_table.cache_clear();direct_height.cache_clear()\\n C0=origin_upper(x0)\\n lo,hi=map(F,(baseLo,baseHi))')\na=s.index(' lm=mass(la,lb);')\ns=s[:a]+\" lm=left_direct(la,lb); rm=mass(hi,F(1))\\n print('geometry exact',lo,hi,la,lb,'margins floors',(10**12*(lm-P-C0)).__floor__(),(10**12*(rm-P)).__floor__(),flush=True)\\n assert lm>P+C0,'cumulative mass'\\n rightOK=rm>P+C0\\n if not rightOK:\\n  left=[]\\n  rest=C0\\n  for a,b in cells(la,lb,5):\\n   w=left_direct(a,b,3); d=min(rest,w);rest-=d;w-=d\\n   if w:left.append((w,a-hi))\\n  assert rest==0\\n  right=[(w,a-hi) for a,b in cells(hi,F(1),8) if (w:=mass(a,b))>0]\\n  rightOK=mixed_exact(left+right,P)\\n  if not rightOK:\\n   # The origin has already been netted against certified later left masses.\\n   terms=left+right\\n   def lower(aa,bb):\\n    L=sum(w*exp_bd(q*(aa if q>=0 else bb))[0] for w,q in terms)\\n    U=sum(w*exp_bd(q*(bb if q>=0 else aa))[1] for w,q in pos)\\n    return L-U\\n   S=F(16)\\n   while S<=64 and sum(w*exp_bd(q*S)[0] for w,q in right if q>=0)<=P:S*=2\\n   if S<=64:\\n    Q=[(F(0),S,0)];marg=[]\\n    while Q:\\n     a,b,d=Q.pop();v=lower(a,b)\\n     if v>0:marg.append(v);continue\\n     if d==10:break\\n     m=(a+b)/2;Q.extend([(m,b,d+1),(a,m,d+1)])\\n    else:\\n     rightOK=True\\n     print('PHASE-TILTED MASS PASS',S,len(marg), (10**12*min(marg)).__floor__(),flush=True)\\n\\n assert rightOK,'positive half mass'\\n return True\\n\"\ns=s.replace(' np,dp=s.Poly(N,x,t,bs),s.Poly(D,x,t,bs)', ''' ss=F(D.subs({x:s.Rational((1+XBASE)/2),t:s.Rational((TL+TH)/2),bs:s.Rational((BL+BH)/2)}));assert ss,'center denominator'\n if ss<0:N,D=-N,-D\n np,dp=s.Poly(N,x,t,bs),s.Poly(D,x,t,bs)''')\ns=s.replace(' P=sum(charge(u,v) for u,v in cells(lo,hi,104))',\" pos=[(sum(charge(u,v) for u,v in cells(a,b,8)),b-hi) for a,b in cells(lo,hi,13)]\\n P=sum(w for w,q in pos)\")","regular_extreme":"s=BASE\ns=s.replace('q0=F(187,252)','q0=F(19,24)').replace(')>q0',')>=q0')\ns=s.replace(' assert min(box(BC', ''' q=(1+1/BH)*TL/(1+TL);n=[F(comb(2*j,j),4**j)**2*q**j for j in range(50)];m0=sum(v*F(2*j+1,2*j+2) for j,v in enumerate(n))/(sum(n)+q**50/(1-q));m0=F((10**6*m0).__floor__(),10**6)\n assert min(box(BC''').replace('AC+F(29,50)*BC','AC+m0*BC')\ni,j=s.index('def mass('),s.index('\\nAC=')\ns=s[:i]+MASS+s[j:]\ns=s.replace('q0=F(19,24)','q0=F(4,5)').replace('F(29,50)','F(59,100)')\nm=\"def origin_upper(x0):\\n q=(1+1/BH)*TL/(1+TL);n=[F(comb(2*j,j),4**j)**2*q**j for j in range(60)]\\n m=sum(v*F(2*j+1,2*j+2) for j,v in enumerate(n))/(sum(n)+q**60/(1-q))\\n assert min(box(BC,0,0)[0].values())>0\\n cont=min(box(AC+F((10**6*m).__floor__(),10**6)*BC,0,0)[0].values())\\n qp=(1+1/BL)*TH/(1+TH);w=sum(F(comb(2*i,i),4**i)**2*qp**i for i in range(50))+qp**50/(1-qp)\\n I0=min(F(22,7),F(22,7)*w/sq(1+cmin)[0])\\n d0=max(0,-cont)*(BH+1)/(96*(BL-TH)*(BL-1))*I0\\n out=direct_height(x0)\\n print('origin upper', 'C upper', (10**12*d0).__ceil__(), 'D pivot upper',(10**12*out).__ceil__(),flush=True)\\n assert out<0,'origin negative height'\\n # Keep the tighter of the old segmented height cap and a derivative enclosure.\\n cuts=[F(0),F(1,100),F(1,50),F(3,100),F(1,20),F(3,40),x0]\\n crude=sum((d0 if a==0 else max(0,direct_height(a)))*iw(a,b) for a,b in zip(cuts,cuts[1:]))\\n def pow_half_antiderivative(x):\\n  v=F(2,3)*x-F(4,5)*x*x+F(2,7)*x*x*x\\n  l,h=sq(x)\\n  return v*l,v*h\\n cap=d0;M=F(0)\\n for a,b,l,h in rat((Z,-den),F(0),x0,6):\\n  Wmax=(1-a)*Lp(a,cmax)\\n  v=max(0,l/sq(Wmax)[1])\\n  ua,ub=sq(a);va,vb=sq(b)\\n  H=cap+2*v*ub\\n  if H>0:\\n   r=min(b,(H/(2*v))**2) if v else b\\n   if r>a:\\n    A0,A1=pow_half_antiderivative(a);B0,B1=pow_half_antiderivative(r)\\n    M+=max(0,H*iw(a,r)-2*v*(B0-A1))\\n  cap=H-2*v*va\\n print('origin charge old/new floors',(10**12*crude).__ceil__(),(10**12*M).__ceil__(),flush=True)\\n return min(crude,M)\\n\\n@lru_cache(None)\\ndef exp_bd(x):\\n if x<0:\\n  a,b=exp_bd(-x);return 1/b,1/a\\n z=S=F(1); N=max(32, int(2*x)+8)\\n for j in range(1,N+1):z*=x/j;S+=z\\n return S,S+(z*x/(N+1))/(1-x/(N+2))\\n\\ndef mixed_exact(seg,P):\\n if not any(c>0 for _,c in seg):return False\\n def rr(s,n):\\n  l=h=0\\n  for U,c in seg:\\n   a,b=exp_bd(c*s);w=U*c**n\\n   l+=w*(a if w>=0 else b);h+=w*(b if w>=0 else a)\\n  return l,h\\n if rr(0,1)[0]>=0:return rr(0,0)[0]>P\\n l,h=F(0),F(1)\\n while h<=32 and rr(h,1)[0]<0:h*=2\\n if h>32:return False\\n for _ in range(10):\\n  s=(l+h)/2;m,M=rr(s,1)\\n  if m>=0:h=s\\n  elif M<=0:l=s\\n  else:break\\n L=rr(l,0)[0]+min(0,rr(l,1)[0])*(h-l)\\n print('MIX CONVEX positive half min lo/hi',l,h,'margin floor',(10**12*(L-P)).__floor__(),flush=True)\\n return L>P\\n@lru_cache(None)\\ndef reg_table():\\n W=(1-x)*L\\n jj=s.factor(-2*bs**3*(t*t-1)/(3*(t-bs))/W.subs(x,0))\\n Ares=s.fraction(s.cancel(A-jj*(x*s.diff(W,x)-W)/(2*x)))\\n Bres=s.fraction(s.cancel(B-jj*W))\\n T=[]\\n for l,h,_,v in rat(Ares,F(1,100),F(1),10):\\n  a,b=xL(l,h);z=v/(sq(a)[0] if v>=0 else sq(b)[1])\\n  z=F(-((-z*S).__floor__()),S)\\n  m,M=mu(l,h);T.append((l,h,z,z*(M if z>=0 else m)))\\n return Bres,T\\n\\n@lru_cache(None)\\ndef direct_height(x0):\\n Bres,T=reg_table()\\n out=0\\n for l,h,u,v in T:\\n  if l>=x0:out+=v\\n  elif h>x0:\\n   m,M=mu(x0,h)\\n   out+=u*(M if u>=0 else m)\\n _,_,_,bb=next(rat(Bres,x0,x0,0))\\n l,h=pden(x0,x0);return out+bb/(l if bb>=0 else h)\\n\\ndef left_direct(a,b,n=24):\\n return sum(max(0,-max(direct_height(u),direct_height(v)))*iw(u,v) for u,v in cells(a,b,n))\\n\"\na=s.index('def check(')\ns=s[:a]+m+s[a:]\na=s.index(' q=(1+1/BH)*TL/(1+TL);n=',s.index('def check('))\nb=s.index(' coeff.cache_clear()',a)\ns=s[:a]+''' x0=F(1,10)\n V,ds=box(Z,F(0),F(1))\n signs=[(min(v for k,v in V.items() if k[0]==i),max(v for k,v in V.items() if k[0]==i)) for i in range(7)]\n assert all(signs[i][0]>0 for i in (0,4,5,6)) and all(signs[i][1]<0 for i in (1,2,3)),'two-turn guard'\n assert min(box(Z,x0,x0)[0].values())>0,'origin slope'\n'''+s[b:]\ns=s.replace(' lo,hi=map(F,(baseLo,baseHi))',' reg_table.cache_clear();direct_height.cache_clear()\\n C0=origin_upper(x0)\\n lo,hi=map(F,(baseLo,baseHi))')\na=s.index(' lm=mass(la,lb);')\ns=s[:a]+\" lm=left_direct(la,lb); rm=mass(hi,F(1))\\n print('geometry exact',lo,hi,la,lb,'margins floors',(10**12*(lm-P-C0)).__floor__(),(10**12*(rm-P)).__floor__(),flush=True)\\n assert lm>P+C0,'cumulative mass'\\n rightOK=rm>P+C0\\n if not rightOK:\\n  left=[]\\n  rest=C0\\n  for a,b in cells(la,lb,5):\\n   w=left_direct(a,b,3); d=min(rest,w);rest-=d;w-=d\\n   if w:left.append((w,a-hi))\\n  assert rest==0\\n  right=[(w,a-hi) for a,b in cells(hi,F(1),8) if (w:=mass(a,b))>0]\\n  rightOK=mixed_exact(left+right,P)\\n  if not rightOK:\\n   # The origin has already been netted against certified later left masses.\\n   terms=left+right\\n   def lower(aa,bb):\\n    L=sum(w*exp_bd(q*(aa if q>=0 else bb))[0] for w,q in terms)\\n    U=sum(w*exp_bd(q*(bb if q>=0 else aa))[1] for w,q in pos)\\n    return L-U\\n   S=F(16)\\n   while S<=64 and sum(w*exp_bd(q*S)[0] for w,q in right if q>=0)<=P:S*=2\\n   if S<=64:\\n    Q=[(F(0),S,0)];marg=[]\\n    while Q:\\n     a,b,d=Q.pop();v=lower(a,b)\\n     if v>0:marg.append(v);continue\\n     if d==10:break\\n     m=(a+b)/2;Q.extend([(m,b,d+1),(a,m,d+1)])\\n    else:\\n     rightOK=True\\n     print('PHASE-TILTED MASS PASS',S,len(marg), (10**12*min(marg)).__floor__(),flush=True)\\n\\n assert rightOK,'positive half mass'\\n return True\\n\"\ns=s.replace(' np,dp=s.Poly(N,x,t,bs),s.Poly(D,x,t,bs)', ''' ss=F(D.subs({x:s.Rational((1+XBASE)/2),t:s.Rational((TL+TH)/2),bs:s.Rational((BL+BH)/2)}));assert ss,'center denominator'\n if ss<0:N,D=-N,-D\n np,dp=s.Poly(N,x,t,bs),s.Poly(D,x,t,bs)''')\ns=s.replace(' P=sum(charge(u,v) for u,v in cells(lo,hi,104))',\" pos=[(sum(charge(u,v) for u,v in cells(a,b,8)),b-hi) for a,b in cells(lo,hi,13)]\\n P=sum(w for w,q in pos)\")\ns=s.replace('def pden(a,b):return sq(b*(1-b)*Lp(b,cmin))[0],sq(a*(1-a)*Lp(a,cmax))[1]',\"def pden(a,b):\\n if a>=F(1,2) or a==b:return sq(b*(1-b)*Lp(b,cmin))[0],sq(a*(1-a)*Lp(a,cmax))[1]\\n def pv(z,c):return z*(1-z)*Lp(z,c)\\n l=min(pv(a,cmin),pv(b,cmin));c=cmax\\n u,v=sq(4+4*c+4*c*c)\\n z0,z1=(2+4*c-v)/(6*c),(2+4*c-u)/(6*c)\\n h=max(pv(a,c),pv(b,c))\\n x0,x1=max(a,z0),min(b,z1)\\n if x0<=x1:h=max(h,x1*(1-x0)*Lp(x0,c))\\n return sq(l)[0],sq(h)[1]\")"}
ROWS=[["low-joint","26/25","209/200","163/200","81513/100000","233/250","991/1000","21/25","179/200"],["low-joint","209/200","21/20","163/200","81513/100000","233/250","991/1000","21/25","179/200"],["low-joint","21/20","211/200","163/200","81513/100000","931/1000","991/1000","21/25","179/200"],["low-joint","211/200","53/50","163/200","81513/100000","1859/2000","991/1000","21/25","179/200"],["low-joint","53/50","213/200","163/200","163013/200000","459/500","989/1000","21/25","447/500"],["low-joint","213/200","107/100","163/200","163013/200000","367/400","989/1000","21/25","447/500"],["low-joint","53/50","213/200","163013/200000","81513/100000","917/1000","989/1000","21/25","447/500"],["low-joint","213/200","107/100","163013/200000","81513/100000","917/1000","989/1000","21/25","447/500"],["low-final-tilt","107/100","27/25","163/200","81513/100000","89/100","989/1000","4/5","111/125"],["low-final-tilt","27/25","109/100","163/200","81513/100000","353/400","989/1000","4/5","1763/2000"],["low-final-tilt","109/100","219/200","163/200","81513/100000","87/100","989/1000","4/5","869/1000"],["low-final-tilt","219/200","11/10","163/200","81513/100000","87/100","989/1000","4/5","869/1000"],["high0-tilt","11/10","9/8","163/200","163013/200000","77/100","191/200","451/1000","187/250"],["high0-tilt","11/10","9/8","163013/200000","81513/100000","77/100","191/200","451/1000","187/250"],["high1-tilt","9/8","23/20","163/200","163013/200000","717/1000","191/200","451/1000","179/250"],["high1-tilt","9/8","23/20","163013/200000","81513/100000","717/1000","191/200","451/1000","179/250"],["high2-C0zero","23/20","47/40","163/200","81513/100000","14837/25000","941/1000","1/8","1/2"],["high3-postC","47/40","19/16","163/200","81513/100000","13737/25000","93/100","1/8","1/2"],["high4-postC","19/16","191/160","163/200","81513/100000","10507/20000","911/1000","101/1000","517/1000"],["high4-postC","191/160","383/320","163/200","81513/100000","10267/20000","911/1000","101/1000","10247/20000"],["high4-postC","383/320","767/640","163/200","81513/100000","10147/20000","911/1000","101/1000","10127/20000"],["high4-postC","767/640","307/256","163/200","81513/100000","10107/20000","911/1000","101/1000","10087/20000"],["high4-postC","307/256","6/5","163/200","81513/100000","9907/20000","911/1000","101/1000","9887/20000"]]
FIG={
 'low-joint':('ordinary_joint','.60','.83',8,'.0005'),
 'low-final-tilt':('ordinary_tilt','.58','.77',8,'.0005'),
 'high0-tilt':('ordinary_tilt','.45','.58',8,'.001'),
 'high1-tilt':('ordinary_tilt','.45','.58',8,'.001'),
 'high2-C0zero':('regular_C0zero','.01','.50',9,'.001'),
 'high3-postC':('regular_postC','.01','.50',9,'.001'),
 'high4-postC':('regular_extreme','0','.455',9,'.001'),
}
required={ 'ordinary_joint':8, 'ordinary_tilt':8, 'regular_C0zero':1, 'regular_postC':1, 'regular_extreme':5 }
assert len(ROWS)==23 and all(len(x)==9 for x in ROWS)
R=[tuple(map(F,r[1:5])) for r in ROWS]
assert len(R)==len(set(R))
xs=sorted({x for a,b,l,h in R for x in (a,b)});ts=sorted({t for a,b,l,h in R for t in (l,h)})
assert [xs[0],xs[-1],ts[0],ts[-1]]==list(map(F,['26/25','6/5','163/200','81513/100000']))
assert (len(xs)-1,len(ts)-1)==(19,2)
assert all(sum(a<=p<q<=b and l<=u<v<=h for a,b,l,h in R)==1 for p,q in zip(xs,xs[1:]) for u,v in zip(ts,ts[1:]))
assert Counter(FIG[r[0]][0] for r in ROWS)==required
driver="""
def replay(begin,stop):
 assert 0<=begin<stop<=len(ROWS)
 for index,(tag,a,b,l,h,lo,hi,la,lb,xbase,org,depth,step) in enumerate(ROWS[begin:stop],begin):
  print('FIXED',index,tag,a,b,l,h,flush=True)
  assert check(F(a),F(b),F(l),F(h),lo,hi,lb,la,xbase,org,depth,step,1)
  print('PASS FIXED',index,tag,a,b,l,h,flush=True)
 print('FINISHED FIXED',begin,stop,flush=True)
import sys
if len(sys.argv)==1:replay(0,len(ROWS))
else:
 assert len(sys.argv)==3
 replay(int(sys.argv[1]),int(sys.argv[2]))
"""
if not args.dry:
 assert args.output is not None
 args.output.mkdir(exist_ok=False)
for name,patch in PATCH.items():
 ns={'BASE':BASE,'MASS':MASS}
 exec(compile(patch,f'<{name} transform>','exec'),ns)
 checked=ns['s']
 rows=[r+list(FIG[r[0]][1:]) for r in ROWS if FIG[r[0]][0]==name]
 assert len(rows)==required[name]
 out=checked+'\nROWS='+repr(rows)+'\n'+driver
 compile(out,name+'.py','exec')
 digest=sha256(out.encode()).hexdigest()
 if not args.dry:(args.output/(name+'.py')).write_text(out)
 print(name,len(rows),digest,flush=True)
print('COVER exact 23 rows, 38 atoms; '+('compile-only' if args.dry else 'emitted five engines'),flush=True)

```

## `source_top.py`

```python
from fractions import Fraction as F
from pathlib import Path
from hashlib import sha256
import argparse
P=argparse.ArgumentParser()
P.add_argument('workers70',type=Path)
P.add_argument('output',type=Path,nargs='?')
P.add_argument('--scaled-base',type=Path)
P.add_argument('--dry',action='store_true')
X=P.parse_args()
pins={
 "source_early":"cf210f8bb392a45ce7e59bd504d806a4e2bf630e201e7e94310433cb2708c164",
 "source_late":"f47295ce5ac701559f3b6ca616e54c2e24b9b6b573751306194fd25ea374a900",
 "beta":"e1522559bb76353ada2ef3ee98eaca6098ba8cdc06255dfddc3eaa33ac0a11ed",
 "source12":"02f9f1d66b8fcab7f34a5b2c37f1501f0c90b24295445a3b7857d229ca721eb8",
 "source18":"3de53fe5c14d8c3823814d988a103ca843039e1ae072efc0658c809c7af800e2",
}
S={}
for f,d in pins.items():
 raw=(X.workers70/(f+'.py')).read_bytes()
 assert sha256(raw).hexdigest()==d,f
 S[f]=raw.decode()
scale=None
if X.scaled_base:
 raw=X.scaled_base.read_bytes()
 assert sha256(raw).hexdigest()=="600824fab47ed8fdaf2df8ef0ed9f7299bb2cc23b2072ab6f00bf55c23435744"
 scale=raw.decode()
def rep(s,a,b):
 assert a in s,a
 return s.replace(a,b)
def fs(v):return f'F({v.numerator},{v.denominator})'
def emit(path,s):
 compile(s,path,'exec')
 if not X.dry:
  y=X.output/path
  y.parent.mkdir(parents=True,exist_ok=True)
  y.write_text(s)
 print(path,sha256(s.encode()).hexdigest(),flush=True)
if not X.dry:
 assert X.output is not None
 X.output.mkdir(exist_ok=False)
bands={
 "813":("81/100","1623/2000","813/1000",88,512),
 "815":("813/1000","407/500","163/200",89,1024),
 "81513":("163/200","163013/200000","81513/100000",89,1024),
}
for label,(ls,ms,hs,Q,cap18) in bands.items():
 lo,md,hi=map(F,(ls,ms,hs))
 assert (lo+hi)/2==md
 k0,k1=lo/(1+lo),hi/(1+hi)
 dq=k1-k0;qmax=F(51,26)*k1
 assert qmax<F(Q,100)
 for f in ("source_early","source_late"):
  s=rep(S[f],"F(17,25),F(69,100),F(7,10)",",".join(map(fs,(lo,md,hi))))
  s=rep(s,"F(17,25),F(7,10)",",".join(map(fs,(lo,hi))))
  emit(f'{label}/{f}.py',s)
 s=rep(S['beta'],"for end in (F(7,10),):",f"for end in ({fs(hi)},):")
 s=rep(s,"klo=F(33,83);",f"klo={fs(k0)};")
 s=rep(s,"  om=","  aa=243*F(comb(242,121),4**121)**2;assert aa<F(16,25)\n  om=")
 s=rep(s,"F(2,3)*beta","aa*beta")
 s=rep(s,"E<1",f"E<({cap18} if R==18 else 2)")
 emit(f'{label}/beta.py',s)
 for R,cap in ((12,2),(18,cap18)):
  f=f"source{R}"
  s=rep(S[f],"k0,k1=F(17,42),F(7,17)",f"k0,k1={fs(k0)},{fs(k1)}")
  s=rep(s,"delta==F(5,714) and (1+zh)*k1==F(21,26)<F(81,100)",f"delta=={fs(dq)} and (1+zh)*k1=={fs(qmax)}<F({Q},100)")
  s=rep(s,"F(81,100)",f"F({Q},100)")
  s=rep(s,"assert low>F(1)",f"assert low>F({cap})")
  emit(f'{label}/{f}.py',s)
 if scale is not None:
  emit(f'{label}/scaled.py',rep(scale,"'76':('37/50','19/25')",f"'76':({ls!r},{hs!r})"))
EXTRAS={"negative_813":"from fractions import Fraction as F\nfrom itertools import product\nfrom math import comb,factorial\nfrom functools import lru_cache\nfrom pathlib import Path\nfrom hashlib import sha256\nimport sys,json\np=Path(sys.argv[1]).read_bytes()\nassert sha256(p).hexdigest()=='c181f3112f6b8b165727214f51c9a0273bb06851f09cc71fb8117cb155aeb413'\nU=json.loads(p);UN=sum(F(abs(v),d) for u in U for _,v,d in u);assert UN==65084\nR=int(sys.argv[2]);N,M,D=52,300,16;q0=F(827,1000);qmax=F(84,100)\nnmax=max(ix for u in U for (ix,iz,ik),v,d in u)\nmu=[F(comb(2*j,j),4**j) for j in range(M+nmax+N+1)]\nalpha=[(2*m+1)*mu[m] for m in range(M+1)]\n@lru_cache(None)\ndef a(j,ix,m):\n return R**j*alpha[m]*sum(F(R**n,factorial(n)*(n+j+1))*mu[ix+m+n] for n in range(N+1))\n@lru_cache(None)\ndef b(j,ix,d):\n return sum(a(j,ix,m)*comb(m,d)*q0**(m-d) for m in range(d,M+1))\nP={}\nfor j,u in enumerate(U):\n for (ix,iz,ik),v,d in u:\n  for n in range(D+1):\n   key=(iz,ik,n);P[key]=P.get(key,0)+F(v,d)*b(j,ix,n)\nA=UN*max(1,abs(R)**3)\ntailq=qmax**(M+1)*(F(2*M+3,1)/(1-qmax)+2*qmax/(1-qmax)**2)\ntaile=F(abs(R)**(N+1),factorial(N+1))/(1-qmax)**2\ndef qrem(rad):\n qq=q0+rad; n=D+1\n acc=sum(alpha[m]*comb(m,n)*qq**(m-n) for m in range(n,M+1))\n return acc*rad**n\ndef bern(a,b,l,h):\n z0,z1=1/b,1/a; k0,k1=l/(1+l),h/(1+h)\n ql,qh=(1+z0)*k0,(1+z1)*k1\n assert F(0)<ql<=qh<qmax\n L=[z0,k0,ql-q0]; H=[z1,k1,qh-q0]; DEG=(5,5,D)\n J=P\n for i,deg in enumerate(DEG):\n  CQ=[[sum(F(comb(k,c)*comb(row,c),comb(deg,c))*L[i]**(k-c)*(H[i]-L[i])**c for c in range(min(k,row)+1)) for k in range(deg+1)] for row in range(deg+1)]\n  J={key:sum(J.get(key[:i]+(k,)+key[i+1:],0)*CQ[key[i]][k] for k in range(deg+1)) for key in product(*(range(d+1) for d in DEG))}\n rad=max(abs(ql-q0),abs(qh-q0));err=A*(tailq+taile+(1+taile)*qrem(rad))\n return min(J.values())-err,max(J.values())+err,err\ndef show(alls):\n a,b,l,h=map(F,alls);lo,hi,e=bern(a,b,l,h)\n print('signed floor/upper 1e12',R,a,b,l,h, (10**12*lo).__floor__(),(10**12*hi).__ceil__(),'error ceil',(10**12*e).__ceil__(),flush=True)\n return hi<0\nfor a,b in [('1.175','1.1875'),('1.1875','1.19375'),('1.19375','1.2')]:\n for l,h in [('.81','.8115'),('.8115','.813')]:\n  if show([a,b,l,h]):continue\n  m=(F(a)+F(b))/2\n  assert show([a,str(m),l,h]) and show([str(m),b,l,h]),(a,b,l,h)\n","negative_815":"from fractions import Fraction as F\nfrom itertools import product\nfrom math import comb,factorial\nfrom functools import lru_cache\nfrom pathlib import Path\nfrom hashlib import sha256\nimport sys,json\np=Path(sys.argv[1]).read_bytes()\nassert sha256(p).hexdigest()=='c181f3112f6b8b165727214f51c9a0273bb06851f09cc71fb8117cb155aeb413'\nU=json.loads(p);UN=sum(F(abs(v),d) for u in U for _,v,d in u);assert UN==65084\nR=int(sys.argv[2]);N,M,D=52,300,16;q0=F(827,1000);qmax=F(84,100)\nnmax=max(ix for u in U for (ix,iz,ik),v,d in u)\nmu=[F(comb(2*j,j),4**j) for j in range(M+nmax+N+1)]\nalpha=[(2*m+1)*mu[m] for m in range(M+1)]\n@lru_cache(None)\ndef a(j,ix,m):\n return R**j*alpha[m]*sum(F(R**n,factorial(n)*(n+j+1))*mu[ix+m+n] for n in range(N+1))\n@lru_cache(None)\ndef b(j,ix,d):\n return sum(a(j,ix,m)*comb(m,d)*q0**(m-d) for m in range(d,M+1))\nP={}\nfor j,u in enumerate(U):\n for (ix,iz,ik),v,d in u:\n  for n in range(D+1):\n   key=(iz,ik,n);P[key]=P.get(key,0)+F(v,d)*b(j,ix,n)\nA=UN*max(1,abs(R)**3)\ntailq=qmax**(M+1)*(F(2*M+3,1)/(1-qmax)+2*qmax/(1-qmax)**2)\ntaile=F(abs(R)**(N+1),factorial(N+1))/(1-qmax)**2\ndef qrem(rad):\n qq=q0+rad; n=D+1\n acc=sum(alpha[m]*comb(m,n)*qq**(m-n) for m in range(n,M+1))\n return acc*rad**n\nT={}\nfor (iz,ik,n),v in P.items():\n for m in range(n+1):\n  w=v*comb(n,m)*(-q0)**(n-m)\n  for zz in range(m+1):\n   ij=iz+zz,ik+m;T[ij]=T.get(ij,0)+w*comb(m,zz)\nassert max(max(q) for q in T)<=5+D\ndef bern(a,b,l,h):\n z0,z1=1/b,1/a; k0,k1=l/(1+l),h/(1+h)\n ql,qh=(1+z0)*k0,(1+z1)*k1\n assert F(0)<ql<=qh<qmax\n L=[z0,k0]; H=[z1,k1]; DEG=(5+D,5+D)\n J=T\n for i,deg in enumerate(DEG):\n  CQ=[[sum(F(comb(k,c)*comb(row,c),comb(deg,c))*L[i]**(k-c)*(H[i]-L[i])**c for c in range(min(k,row)+1)) for k in range(deg+1)] for row in range(deg+1)]\n  J={key:sum(J.get(key[:i]+(k,)+key[i+1:],0)*CQ[key[i]][k] for k in range(deg+1)) for key in product(*(range(d+1) for d in DEG))}\n rad=max(abs(ql-q0),abs(qh-q0));err=A*(tailq+taile+(1+taile)*qrem(rad))\n return min(J.values())-err,max(J.values())+err,err\ndef show(alls):\n a,b,l,h=map(F,alls);lo,hi,e=bern(a,b,l,h)\n print('signed floor/upper 1e12',R,a,b,l,h, (10**12*lo).__floor__(),(10**12*hi).__ceil__(),'error ceil',(10**12*e).__ceil__(),flush=True)\n return hi<0\nfrom collections import deque\nQ=deque([(0,F(47,40),F(19,16),F(813,1000),F(163,200)),(0,F(19,16),F(6,5),F(813,1000),F(163,200))])\nNpass=0\nwhile Q:\n d,a,b,l,h=Q.popleft()\n if show([a,b,l,h]):Npass+=1;continue\n assert d<10,(a,b,l,h)\n if d%2==0:\n  m=(a+b)/2;Q.extendleft(reversed([(d+1,a,m,l,h),(d+1,m,b,l,h)]))\n else:\n  m=(l+h)/2;Q.extendleft(reversed([(d+1,a,b,l,m),(d+1,a,b,m,h)]))\nprint('NEGATIVE PHASE EXACT COVER EXIT0',Npass,flush=True)\n","negative_81513_outside":"from fractions import Fraction as F\nfrom itertools import product\nfrom math import comb,factorial\nfrom functools import lru_cache\nfrom pathlib import Path\nfrom hashlib import sha256\nimport sys,json\np=Path(sys.argv[1]).read_bytes()\nassert sha256(p).hexdigest()=='c181f3112f6b8b165727214f51c9a0273bb06851f09cc71fb8117cb155aeb413'\nU=json.loads(p);UN=sum(F(abs(v),d) for u in U for _,v,d in u);assert UN==65084\nR=int(sys.argv[2]);N,M,D=52,300,16;q0=F(827,1000);qmax=F(84,100)\nnmax=max(ix for u in U for (ix,iz,ik),v,d in u)\nmu=[F(comb(2*j,j),4**j) for j in range(M+nmax+N+1)]\nalpha=[(2*m+1)*mu[m] for m in range(M+1)]\n@lru_cache(None)\ndef a(j,ix,m):\n return R**j*alpha[m]*sum(F(R**n,factorial(n)*(n+j+1))*mu[ix+m+n] for n in range(N+1))\n@lru_cache(None)\ndef b(j,ix,d):\n return sum(a(j,ix,m)*comb(m,d)*q0**(m-d) for m in range(d,M+1))\nP={}\nfor j,u in enumerate(U):\n for (ix,iz,ik),v,d in u:\n  for n in range(D+1):\n   key=(iz,ik,n);P[key]=P.get(key,0)+F(v,d)*b(j,ix,n)\nA=UN*max(1,abs(R)**3)\ntailq=qmax**(M+1)*(F(2*M+3,1)/(1-qmax)+2*qmax/(1-qmax)**2)\ntaile=F(abs(R)**(N+1),factorial(N+1))/(1-qmax)**2\ndef qrem(rad):\n qq=q0+rad; n=D+1\n acc=sum(alpha[m]*comb(m,n)*qq**(m-n) for m in range(n,M+1))\n return acc*rad**n\nT={}\nfor (iz,ik,n),v in P.items():\n for m in range(n+1):\n  w=v*comb(n,m)*(-q0)**(n-m)\n  for zz in range(m+1):\n   ij=iz+zz,ik+m;T[ij]=T.get(ij,0)+w*comb(m,zz)\nassert max(max(q) for q in T)<=5+D\ndef bern(a,b,l,h):\n z0,z1=1/b,1/a; k0,k1=l/(1+l),h/(1+h)\n ql,qh=(1+z0)*k0,(1+z1)*k1\n assert F(0)<ql<=qh<qmax\n L=[z0,k0]; H=[z1,k1]; DEG=(5+D,5+D)\n J=T\n for i,deg in enumerate(DEG):\n  CQ=[[sum(F(comb(k,c)*comb(row,c),comb(deg,c))*L[i]**(k-c)*(H[i]-L[i])**c for c in range(min(k,row)+1)) for k in range(deg+1)] for row in range(deg+1)]\n  J={key:sum(J.get(key[:i]+(k,)+key[i+1:],0)*CQ[key[i]][k] for k in range(deg+1)) for key in product(*(range(d+1) for d in DEG))}\n rad=max(abs(ql-q0),abs(qh-q0));err=A*(tailq+taile+(1+taile)*qrem(rad))\n return min(J.values())-err,max(J.values())+err,err\ndef show(alls):\n a,b,l,h=map(F,alls);lo,hi,e=bern(a,b,l,h)\n print('signed floor/upper 1e12',R,a,b,l,h, (10**12*lo).__floor__(),(10**12*hi).__ceil__(),'error ceil',(10**12*e).__ceil__(),flush=True)\n return hi<0\nfrom collections import deque\nQ=deque([(0,F(47,40),F(19,16),F(163,200),F(81513,100000)),(0,F(19,16),F(3000000,2500003),F(163,200),F(81513,100000))])\nNpass=0\nwhile Q:\n d,a,b,l,h=Q.popleft()\n if show([a,b,l,h]):Npass+=1;continue\n assert d<10,(a,b,l,h)\n if d%2==0:\n  m=(a+b)/2;Q.extendleft(reversed([(d+1,a,m,l,h),(d+1,m,b,l,h)]))\n else:\n  m=(l+h)/2;Q.extendleft(reversed([(d+1,a,b,l,m),(d+1,a,b,m,h)]))\nprint('NEGATIVE PHASE EXACT COVER EXIT0',Npass,flush=True)\n","gprime_81513_local":"from fractions import Fraction as F\nfrom itertools import product\nfrom math import comb,factorial\nfrom functools import lru_cache\nfrom pathlib import Path\nfrom hashlib import sha256\nimport sys,json\np=Path(sys.argv[1]).read_bytes()\nassert sha256(p).hexdigest()=='c181f3112f6b8b165727214f51c9a0273bb06851f09cc71fb8117cb155aeb413'\nU=json.loads(p);UN=sum(F(abs(v),d) for u in U for _,v,d in u);assert UN==65084\nR=F(sys.argv[2]);N,M,D=52,300,16;q0=F(823,1000);qmax=F(84,100)\nnmax=max(ix for u in U for (ix,iz,ik),v,d in u)\nmu=[F(comb(2*j,j),4**j) for j in range(M+nmax+N+1)]\nalpha=[(2*m+1)*mu[m] for m in range(M+1)]\n@lru_cache(None)\ndef a(j,ix,m):\n return alpha[m]*sum((((n+j)*R**(n+j-1) if n+j else 0)-R**(n+j))*mu[ix+m+n]/(factorial(n)*(n+j+1)) for n in range(N+1))\n@lru_cache(None)\ndef b(j,ix,d):\n return sum(a(j,ix,m)*comb(m,d)*q0**(m-d) for m in range(d,M+1))\nP={}\nfor j,u in enumerate(U):\n for (ix,iz,ik),v,d in u:\n  for n in range(D+1):\n   key=(iz,ik,n);P[key]=P.get(key,0)+F(v,d)*b(j,ix,n)\nA=UN*max(1,2*abs(R)**3+3*abs(R)**2)\ntailq=qmax**(M+1)*(F(2*M+3,1)/(1-qmax)+2*qmax/(1-qmax)**2)\ntaile=max(abs(R)**(N+1)/factorial(N+1),abs(R)**N/factorial(N))/(1-qmax)**2\ndef qrem(rad):\n qq=q0+rad; n=D+1\n acc=sum(alpha[m]*comb(m,n)*qq**(m-n) for m in range(n,M+1))\n return acc*rad**n\nT={}\nfor (iz,ik,n),v in P.items():\n for m in range(n+1):\n  w=v*comb(n,m)*(-q0)**(n-m)\n  for zz in range(m+1):\n   ij=iz+zz,ik+m;T[ij]=T.get(ij,0)+w*comb(m,zz)\nassert max(max(q) for q in T)<=5+D\ndef bern(a,b,l,h):\n z0,z1=1/b,1/a; k0,k1=l/(1+l),h/(1+h)\n ql,qh=(1+z0)*k0,(1+z1)*k1\n assert F(0)<ql<=qh<qmax\n L=[z0,k0]; H=[z1,k1]; DEG=(5+D,5+D)\n J=T\n for i,deg in enumerate(DEG):\n  CQ=[[sum(F(comb(k,c)*comb(row,c),comb(deg,c))*L[i]**(k-c)*(H[i]-L[i])**c for c in range(min(k,row)+1)) for k in range(deg+1)] for row in range(deg+1)]\n  J={key:sum(J.get(key[:i]+(k,)+key[i+1:],0)*CQ[key[i]][k] for k in range(deg+1)) for key in product(*(range(d+1) for d in DEG))}\n rad=max(abs(ql-q0),abs(qh-q0));err=A*(tailq+taile+(1+taile)*qrem(rad))\n return min(J.values())-err,max(J.values())+err,err\ndef show(alls):\n a,b,l,h=map(F,alls);lo,hi,e=bern(a,b,l,h)\n print('signed floor/upper 1e12',R,a,b,l,h, (10**12*lo).__floor__(),(10**12*hi).__ceil__(),'error ceil',(10**12*e).__ceil__(),flush=True)\n return hi<0\nL,U,E=bern(F(60000,50003),F(6,5),F(163,200),F(81513,100000))\nprint('DIRECTED Gprime combination',R,(10**12*L).__floor__(),(10**12*U).__ceil__(),(10**12*E).__ceil__(),flush=True)\nif R<F(-7):assert U<0\nelse:assert L>0\n"}
for name,s in EXTRAS.items():emit(name+'.py',s)
print('staged source scripts and optional scaled density; numerical workers not run')

```

## `scaled_base.py`

```python
import sympy as s
from sympy.polys.rings import ring
from fractions import Fraction as F
from functools import lru_cache
from math import factorial,comb,isqrt
from itertools import product
r,Tau,bs=s.symbols('r tau b')
K=s.QQ.frac_field(r,Tau,bs); R,y,E=ring('y,E',K)
rr=K.gens[0]; sc=K.convert; b=K.gens[2]; c=1/K.gens[1]; P=1+sc((1+b)/(c-1))*rr; k0=sc((1+b)/2)*(1-rr)
def jet(i,j,sg):
 def mul(z,w):
  return R.from_dict({(a,b):h for (a,b),h in (z*w).items() if a<=i and b<=j})
 def bp(u,p):
  out=R.zero; z=R.one
  for n in range(i+j+1):
   out+=sc(s.binomial(p,n))*z;z=mul(z,u)
  return out
 kap=mul((b*(1+b)+y+E*y)*(1-rr)/(2*b),bp((y-E)/(2*b),-1))-k0
 pol=mul(bp(-y*rr/(c-b),s.Rational(1,2)),bp((-E/(b-1)+E*y*rr/((b-1)*(c-1)))/P,s.Rational(1,2)))
 pol=mul(pol,bp((y-E)/(2*b),s.Rational(-5 if sg=='C' else -3,2)))
 pol=mul(pol,-(b*b-1+E*y)*(1-rr)**2/(2*b)) if sg=='C' else -pol/2
 out=[K.zero]*(i+j+2)
 for l in range(i+j+1):
  h=pol.get((i,j),K.zero)/sc(factorial(l))
  if sg=='C':out[l]+=h
  else:out[l]+=(1+2*l)*h;out[l+1]+=2*k0*h
  pol=mul(pol,kap)
 return out
vs=[K.zero]*5
for i,j,sg,wt in ((0,1,'C',-4*b*b),(1,2,'C',-sc(s.Rational(8,3))*b**4),(0,0,'H',sc(s.Rational(2,3))*b*b)):
 for l,h in enumerate(jet(i,j,sg)):vs[l]+=wt*h
assert vs[-1]==0
x,t=s.symbols('x t')
V=[s.factor(v.as_expr().subs(Tau,t/bs)) for v in vs[:-1]]
L=(bs+bs*t-(bs+1)*t*x)/(bs-t)
p=x*(1-x)*L
vv=[s.factor(s.cancel((1-t)*V[j].subs(r,1-x)*(2/(1+bs))**j*L/x**(j+1))) for j in range(4)]
d=lambda q:s.factor(s.diff(q,x)-q*s.diff(p,x)/(2*p))
A=s.factor(sum((-1)**j*factorial(j)*vv[j] for j in range(4)))
B=s.factor(x*(vv[1]-4*vv[2]+18*vv[3])+x*x*(-d(vv[2])+9*d(vv[3]))+x**3*d(d(vv[3])))
Z,den=s.fraction(s.factor(d(B)-A))
assert s.factor(den-96*(bs-1)*(x-1)**3*((bs+1)*t*x-bs*t-bs)**2)==0

import sys
de,Y=s.symbols('delta Y')
sub={bs:1/(1-de),x:1-de*Y}
Al=s.cancel(de*A.subs(sub,simultaneous=True))
Bl=s.cancel(B.subs(sub,simultaneous=True))
Dl=s.cancel(de*(Z/den).subs(sub,simultaneous=True))
Cbar=s.cancel(Y**2*Bl)
Qexpr=(1-de*Y)*(1+(2-de)*t*de*Y/(1-(1-de)*t))
assert s.cancel((x*L).subs(sub,simultaneous=True)-Qexpr)==0
AC=bs*(bs-1)*(bs*t*t+10*bs*t-7*bs+5*t*t-2*t-7)
BC=-bs**3*t*t-2*bs**3*t-bs**3-12*bs*bs*t*t+10*bs*bs*t+6*bs*bs+15*bs*t*t-18*bs*t+7*bs+10*t*t-14*t
guards=[s.cancel(q.subs(bs,1/(1-de))) for q in (BC,AC+BC/2)]
which=sys.argv[1] if len(sys.argv)>1 else '76'
loT,hiT=map(F,{'74':('18/25','37/50'),'76':('37/50','19/25')}[which])
dmax=F(1,26); ymax=F(5,2)
cmin=(2-dmax)*loT/(1-(1-dmax)*loT)
cmax=2*hiT/(1-hiT)
der=hiT*(1+hiT)/(1-hiT)**2
assert cmin-1-2*cmax*dmax*ymax-dmax*der>1
u,v,w=s.symbols('u v w')
def box(expr,deg):
 Q=s.Poly(expr.subs({Y:s.Rational(ymax)*u,t:s.Rational(loT)+s.Rational(hiT-loT)*v,de:s.Rational(dl)+s.Rational(dh-dl)*w},simultaneous=True),u,v,w)
 a={i:F(z) for i,z in Q.terms()}
 for k,dg in enumerate(deg):
  a={i:sum(a.get(i[:k]+(j,)+i[k+1:],0)*F(comb(i[k],j),comb(dg,j)) for j in range(i[k]+1)) for i in product(*(range(g+1) for g in deg))}
 return a
@lru_cache(None)
def coeff(expr):
 N,D=s.fraction(s.cancel(expr))
 sign=F(D.subs({Y:s.Rational(1),de:s.Rational((dl+dh)/2),t:s.Rational((loT+hiT)/2)}))
 assert sign!=0
 if sign<0:N,D=-N,-D
 a,b=s.Poly(N,Y,t,de),s.Poly(D,Y,t,de)
 dg=tuple(max(0,i,j) for i,j in zip(a.degree_list(),b.degree_list()))
 a,b=box(N,dg),box(D,dg)
 return [[(a[i,j,k],b[i,j,k]) for i in range(dg[0]+1)] for j,k in product(range(dg[1]+1),range(dg[2]+1))]
def cut(seq,p,side):
 out=[seq[0] if side else seq[-1]]
 while len(seq)>1:
  seq=[((1-p)*a+p*c,(1-p)*b+p*d) for (a,b),(c,d) in zip(seq,seq[1:])]
  out.append(seq[0] if side else seq[-1])
 return out if side else out[::-1]
def rng(expr,l,h):
 assert 0<=l<=h<=ymax
 H=h/ymax; L=l/ymax; S=[]
 for C in coeff(expr):
  P=cut(C,H,True); Q=cut(P,L/H,False) if H else P
  assert min(d for n,d in Q)>0
  S.extend(n/d for n,d in Q)
 return min(S),max(S)
def cells(l,h,n):
 return ((l+(h-l)*F(i,n),l+(h-l)*F(i+1,n)) for i in range(n))
def rt(x):
 S=10**14;n=isqrt(x.numerator*S*S//x.denominator)
 return F(n,S),F(n+1,S)
def mu(a,b):
 A,B=rt(a),rt(b)
 return max(0,2*(B[0]-A[1])),2*(B[1]-A[0])
def Qd(Y,d,t):
 c=(2-d)*t/(1-(1-d)*t)
 assert cmin<=c<=cmax
 return (1-d*Y)*(1+c*d*Y)
def qlo(Y):return Qd(Y,dl,loT)
def qhi(Y):return Qd(Y,dh,hiT)
@lru_cache(None)
def primitive():
 tab=[]
 for a,b in cells(F(0),ymax,64):
  _,z=rng(Al,a,b)
  z/=rt(qlo(a))[0] if z>=0 else rt(qhi(b))[1]
  tab.append((a,b,z))
 return tab
def dens(u,v):
 I=F(0)
 for l,h,z in primitive():
  w=min(h,u)
  if l<w:I+=z*mu(l,w)[z>=0]
  l,h=max(l,u),min(h,v)
  if l<h and z>0:I+=z*mu(l,h)[1]
 _,z=rng(Bl,u,v)
 return I+z/(rt(u*qlo(u))[0] if z>=0 else rt(v*qhi(v))[1])
def iw(u,v):return (v**3-u**3)/3
def i1(u,v):return (v**4-u**4)/4
def pos_affine_min(u,v,A,B,C,E):
 K=sorted(set([u,v]+[-a/b for a,b in ((A,B),(C,E),(A-C,B-E)) if b and u<-a/b<v]))
 acc=F(0)
 for l,h in zip(K,K[1:]):
  r=(l+h)/2
  a,b=(A,B) if A+B*r<=C+E*r else (C,E)
  if a+b*r>0:acc+=a*iw(l,h)+b*i1(l,h)
 assert acc>=0
 return acc
def mass(a,b):
 W=lambda s:(b**3-max(a,s)**3)/3
 def signed(l,h,c,p):
  w=W if p else lambda z:F(1)
  if c<=0:return (-c)*w(h)*mu(l,h)[0]/rt(qhi(h))[1]
  return (-c)*w(l)*mu(l,h)[1]/rt(qlo(l))[0]
 i=sum(signed(l,h,rng(Al,l,h)[1],True) for k,m in ((F(0),a),(a,b)) for l,h in cells(k,m,32) if l<h)
 j=sum(signed(l,h,rng(Cbar,l,h)[1],False) for l,h in cells(a,b,32))
 return i+j
cuts=[F(0),F(1,200),F(1,100),F(7,400),F(1,40),F(9,320),F(1,32),F(1,28),F(1,26)]
for idx,(dl,dh) in enumerate(zip(cuts,cuts[1:])):
 coeff.cache_clear();primitive.cache_clear()
 print('BEGIN',dl,dh,loT,hiT,flush=True)
 assert all(rng(q,F(1),F(1))[0]>0 for q in guards)
 @lru_cache(None)
 def point(y):return dens(y,y)
 for a in (F(2,5)-F(j,200) for j in range(11)):
  if rng(-Dl,a,a)[0]>0 and point(a)<0:break
 else:raise AssertionError('left geometry')
 b0=(F(11,10) if idx<2 else F(28,25) if idx in (4,5) else F(57,50))
 for b in (b0+F(j,200) for j in range(27)):
  if rng(Dl,b,b)[0]>0 and point(b)<0:break
 else:raise AssertionError('right geometry')
 def charge(u,v):
  U=dens(u,v)
  if U<=0:return F(0)
  l,h=rng(-Dl,u,v)
  sl=rt(u*qlo(u))[0];sh=rt(v*qhi(v))[1]
  m=l/(sh if l>=0 else sl); M=h/(sl if h>=0 else sh)
  assert m<=M
  return min(U*iw(u,v),pos_affine_min(u,v,point(u)-M*u,M,point(v)-m*v,m))
 P=sum(charge(u,v) for u,v in cells(a,b,32))
 LM=mass(F(8,5),F(11,5)); RM=mass(F(0),a)
 assert LM>P and RM>P
 print('exact pivots and floors',a,b,((LM-P)*10**12).__floor__(),((RM-P)*10**12).__floor__(),flush=True)
 print('PASS: scaled density leaf',dl,dh,loT,hiT,flush=True)
print('COMPLETE STANDALONE SCALED',which,flush=True)

```

## `verify_lower_phase.py`

```python
from pathlib import Path
src=Path('verify.py').read_text().split('def sign(')[0]
sub={
"RR,KK,PP=ring('kk,pp',s.ZZ)":"RR,ZZ,KK,PP=ring('zz,kk,pp',s.ZZ)",
"Z0=F(5,6)":"Z0=F(5,6); Z1=Z0+F(1,240)",
"T0,T1=map(F,['.8150','.8153'])":"T0,T1=map(F,['.81','.8153'])",
"X0,X1=map(F,['-7.15','-6.90'])":"X0,X1=map(F,['-8.00','-7.15'])",
"q0=F(823,1000); xi0=F(-351,50)":"q0=F(823,1000); xi0=F(-151,20)",
"J,N,L,Qcut=12,18,69,820":"J,N,L,Qcut=12,20,69,820",
"dr< F(1,5) and qr<F(1,100)":"dr<=F(9,20) and qr<F(1,40)\nassert sum(dr**n/factorial(n) for n in range(13))+dr**13/factorial(13)/(1-dr/14)<2",
"qlo,qhi=(1+Z0)*k0,(1+Z0)*k1":"qlo,qhi=(1+Z0)*k0,(1+Z1)*k1",
"Uz=[s.Poly(u.as_expr().subs(z,s.Rational(Z0)),x,k) for u in U]":"Uz=[s.Poly(u.as_expr(),x,z,k) for u in U]",
"dq=(11*dn//6)*KK-int(q0*dn)":"dq=dn*(1+ZZ)*KK-int(q0*dn)",
"for (ix,ik),v in u.terms():\n  Poly+=part(ix,j0)*int(v*du)*KK**ik":"for (ix,iz,ik),v in u.terms():\n  Poly+=part(ix,j0)*int(v*du)*ZZ**iz*KK**ik"
}
for a,b in sub.items():
 assert src.count(a)==1,a
 src=src.replace(a,b)
exec(src)
Vz=[s.Poly((1+z)*s.diff(u.as_expr(),z)-k*s.diff(u.as_expr(),k),x,z,k) for u in U]
assert Z1<1 and k1<1 and Z0>0 and max(v.degree(x) for v in Vz)<=nx and max(v.degree(k) for v in Vz)<=5
duV=lcm(*(int(e.q) for v in Vz for e in v.coeffs()))
normV=sum(F(abs(e)) for v in Vz for e in v.coeffs())
PolyV=RR.zero
for j0,v in enumerate(Vz):
 for (ix,iz,ik),e in v.terms():
  PolyV+=part(ix,j0)*int(e*duV)*ZZ**iz*KK**ik
fields.append(duV*KK*Poly.diff(KK)+du*PolyV)
errs.append(duV*(k1*errs[3]+normV/unorm*errs[0]))
def sign(tag,index,sg,zh,a,b,l,h):
 P=fields[index]; bd=((s.Rational(Z0),s.Rational(zh)),(s.Rational(a/(1+a)),s.Rational(b/(1+b))),(s.Rational(l-xi0),s.Rational(h-xi0)))
 deg=tuple(P.degree(g) for g in RR.gens)
 W=np.zeros(tuple(j+1 for j in deg),dtype=object)
 for ex,c in P.items():W[ex]=int(c)
 fac=SC
 for x in sorted(range(3),key=lambda z:bd[z][0]!=bd[z][1]):
  ll,hh=bd[x];T,d=transf(deg[x],ll,hh)
  if ll==hh:T=T[:1]
  W=np.moveaxis(np.tensordot(np.array(T,dtype=object),W,axes=(1,x)),0,x)
  fac*=d
 low=F(min(sg*v for v in W.flat),fac)-errs[index]
 print(tag,'floor·1e-12', (10**12*low).__floor__(),flush=True)
 assert low>0,(tag,low)


zh=Z0+F(1,240)
assert (Z0,zh,T0,T1,X0,X1)==(F(5,6),F(67,80),F('.81'),F('.8153'),F(-8),F('-7.15'))
for l,h in zip((F(-8),F('-7.7'),F('-7.4')),(F('-7.7'),F('-7.4'),F('-7.15'))):
 sign('negative H_xi throughout',1,-1,zh,T0,T1,l,h)
print('EXACT LOWER PHASE STRIP PASS')
```

## `verify_inner_stationary.py`

```python
from pathlib import Path
src=Path('verify.py').read_text().split('def sign(')[0]
sub={
"RR,KK,PP=ring('kk,pp',s.ZZ)":"RR,ZZ,KK,PP=ring('zz,kk,pp',s.ZZ)",
"Z0=F(5,6)":"Z0=F(5,6); Z1=Z0+F(1,12000)",
"qlo,qhi=(1+Z0)*k0,(1+Z0)*k1":"qlo,qhi=(1+Z0)*k0,(1+Z1)*k1",
"Uz=[s.Poly(u.as_expr().subs(z,s.Rational(Z0)),x,k) for u in U]":"Uz=[s.Poly(u.as_expr(),x,z,k) for u in U]",
"dq=(11*dn//6)*KK-int(q0*dn)":"dq=dn*(1+ZZ)*KK-int(q0*dn)",
"for (ix,ik),v in u.terms():\n  Poly+=part(ix,j0)*int(v*du)*KK**ik":"for (ix,iz,ik),v in u.terms():\n  Poly+=part(ix,j0)*int(v*du)*ZZ**iz*KK**ik"
}
for a,b in sub.items():
 assert src.count(a)==1,a
 src=src.replace(a,b)
exec(src)
Vz=[s.Poly((1+z)*s.diff(u.as_expr(),z)-k*s.diff(u.as_expr(),k),x,z,k) for u in U]
assert Z1<1 and k1<1 and Z0>0 and max(v.degree(x) for v in Vz)<=nx and max(v.degree(k) for v in Vz)<=5
duV=lcm(*(int(e.q) for v in Vz for e in v.coeffs()))
normV=sum(F(abs(e)) for v in Vz for e in v.coeffs())
PolyV=RR.zero
for j0,v in enumerate(Vz):
 for (ix,iz,ik),e in v.terms():
  PolyV+=part(ix,j0)*int(e*duV)*ZZ**iz*KK**ik
fields.append(duV*KK*Poly.diff(KK)+du*PolyV)
errs.append(duV*(k1*errs[3]+normV/unorm*errs[0]))
def sign(tag,index,sg,zh,a,b,l,h):
 P=fields[index]; bd=((s.Rational(Z0),s.Rational(zh)),(s.Rational(a/(1+a)),s.Rational(b/(1+b))),(s.Rational(l-xi0),s.Rational(h-xi0)))
 deg=tuple(P.degree(g) for g in RR.gens)
 W=np.zeros(tuple(j+1 for j in deg),dtype=object)
 for ex,c in P.items():W[ex]=int(c)
 fac=SC
 for x in sorted(range(3),key=lambda z:bd[z][0]!=bd[z][1]):
  ll,hh=bd[x];T,d=transf(deg[x],ll,hh)
  if ll==hh:T=T[:1]
  W=np.moveaxis(np.tensordot(np.array(T,dtype=object),W,axes=(1,x)),0,x)
  fac*=d
 low=F(min(sg*v for v in W.flat),fac)-errs[index]
 print(tag,'floor·1e-12', (10**12*low).__floor__(),flush=True)
 assert low>0,(tag,low)
zh=Z0+F(1,20000)
assert (Z0,zh,T0,T1,X0,X1)==(F(5,6),F(50003,60000),F('.8150'),F('.8153'),F('-7.15'),F('-6.90'))
sign('negative H_z combination scaled by duV',4,-1,zh,T0,T1,X0,X1)
sign('negative H_xi at left',1,-1,zh,T0,T1,X0,X0)
sign('positive H_xi at right',1,1,zh,T0,T1,X1,X1)
sign('positive H_xixi',2,1,zh,T0,T1,X0,X1)
sign('positive H_k',3,1,zh,T0,T1,X0,X1)
sign('earlier sample stays negative',0,-1,zh,T0,T0,F(-7),F(-7))
sign('later face stays positive',0,1,zh,T1,T1,X0,X1)
print('EXACT INNER STATIONARY STRIP PASS')
```

