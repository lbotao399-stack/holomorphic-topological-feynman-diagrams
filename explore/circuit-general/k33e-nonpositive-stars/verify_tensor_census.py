from verify_tensor_chain import *
candidates=raw_pairs
def jneg_screen(E,aa,q):
    ww=dict(zip(E,(q-z for z in aa)))
    neg=[(e,-v) for e,v in ww.items() if v<0]
    if not neg:return screen(E,aa,q)
    if any(v>=q for v in ww.values()):return False
    def get(x,y):return ww[tuple(sorted((x,y)))]
    for (x0,y0),m in neg:
      vtx=tuple(sorted({i for e in E for i in e}-{x0,y0}))
      for x,y in [(x0,y0),(y0,x0)]:
        for u,v in [vtx,vtx[::-1]]:
          a,b,b2,c2=get(x,u),get(x,v),get(y,v),get(u,v)
          if not(0<a<q and 0<b<q and a+b>q+m):continue
          ok=True
          for j in range(m+1):
            c=a+b-q-j
            for l1 in range(m-j+1):
              for l2 in range(m-j-l1+1):
                l3=m-j-l1-l2
                a0,b0=b2-l2,c2+c-l3
                if not (0<a0<q and 0<b0<q and a0+b0>q):
                    ok=False;break
              if not ok:break
            if not ok:break
          if ok:return True
    return False

from itertools import permutations
alliso=[]
for r0 in permutations((3,4,5)):
  for z0,z1 in ((0,1),(1,0)):
    d={0:z0,1:z1,2:2,3:r0[0],4:r0[1],5:r0[2]}
    alliso.append([G.index(tuple(sorted((d[i],d[j])))) for i,j in G])

@lru_cache(None)
def by_orbit(a,q):
    passes=[False,False]
    u=tuple(sorted(({tuple(a[i] for i in pp) for pp in alliso})))
    for x in u:
        de=tuple(2*q-sum(x[i] for i in ids) for ids in ((0,1,4,5),(0,2,6,7)))
        ff=candidates(x,q,de)
        if ff:
            passes[0]|=all(screen(A,r,q) for r,s in ff)
            passes[1]|=all(jneg_screen(A,r,q) for r,s in ff)
            if passes==[True,True]:break
    return passes

q=6
n=orig=zero=neg=0
orbs=set();f0={}
for a in powers(10,5*q,q-1):
  b=tuple(q-x for x in a)
  d0,d1=[2*q-sum(a[i] for i in ids) for ids in ((0,1,4,5),(0,2,6,7))]
  if min(d0,d1)<0 or not valid(R,a,q):continue
  n+=1
  bad=sum(b[i]<d0 or b[j]<d1 for i,j in zip((1,4,5),(2,6,7)))
  if bad<=1:
    orig+=1;zero+=1;neg+=1;continue
  c=min(tuple(a[i] for i in pp) for pp in alliso)
  z0,n0=by_orbit(c,q)
  zero+=z0;neg+=n0
  key=(min(d0,d1),max(d0,d1),z0,n0)
  f0[key]=f0.get(key,0)+1
  if not n0 and key not in orbs:
    print('failed example',c,key,flush=True);orbs.add(key)
print(n,orig,zero,neg,sorted(f0.items()),by_orbit.cache_info(),flush=True)
