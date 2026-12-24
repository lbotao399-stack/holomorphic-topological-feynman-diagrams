#!/usr/bin/env python3
"""Full ordinary evaluation of the individual q=5 strict eight-star graph."""
import bz2,hashlib,json,re,subprocess
from concurrent.futures import ThreadPoolExecutor
from collections import Counter
from fractions import Fraction as F
import period_external_hoffman_rank_replay as Q
from period_ordinary_simple_pole_Fourier import master
from period_eight_star_cells_g5 import RAW

def ordinary(rows):
    out=Counter()
    for (i,j,k,l,n,p,q),cs in rows:
        assert (i,j,k,l) in [(-1,0,-1,0),(-1,0,0,-1)]
        for word,c in master(n,p,q,l==-1).items():out[word]+=F(cs)*c
    return {k:v for k,v in out.items() if v}

def download(n,sz):
 u=f'https://www.nikhef.nl/~form/datamine/mzv/complete/mzv{n}.prc.bz2'
 def fetch(a):
  b=min(a+899999,sz-1)
  r=subprocess.check_output(['curl','-fsSL','--max-time','60','--retry','3','-r',f'{a}-{b}',u])
  assert len(r)==b-a+1,(a,b,len(r))
  return r
 with ThreadPoolExecutor(max_workers=6) as T:return b''.join(T.map(fetch,range(0,sz,900000)))

def evaluate():
    rc,mom=("-228519844773103113299736952437157450590319621/11629258451583640819186428457022793976381440000000",{(1, 2, 0): F(-54123717603179107317739, 2555872279898050713600000), (1, 0, 1): F(-3154436555010599497353070299287, 82637229315347745087329280000000), (2, 1, 0): F(-17858771531996632943729, 1865748126800559665664000), (1, 1, 0): F(1483651804070559707791164989138996852707, 1923733216362684886910680665415680000000), (3, 0, 0): F(-693417203, 3598041807360), (2, 0, 0): F(1996597609461179604711080045608888236394979, 18936933806140187922055822353156605952000000), (1, 0, 0): F(2430579456164768444690718674817322392577, 863922650154371466240975224832000000000)})
    rat=F(rc)
    total={w:F(v) for w,v in RAW}
    assert len(total)==len(RAW)
    Q.FILES.update({'mzv14.prc.bz2':'20ccb929dd9f93953153f9da8af8a0c490d1877bc6ce641e6ba2a55393c1b6fd','mzv15.prc.bz2':'737ab40563ec6bcb0e64d7918de69588408c51428600d49a6a0677a355a8c747'})
    T=Q.load()
    with ThreadPoolExecutor(max_workers=2) as executor:
     j16=executor.submit(download,16,1610416);j17=executor.submit(download,17,5046702)
     V=ordinary([(wk,str(c)) for wk,c in total.items() if c])
     assert len(V)==7162 and max(map(sum,V))==17
     print('ordinary word count/digest',len(V),hashlib.sha256(json.dumps([(k,str(v)) for k,v in sorted(V.items())],separators=(',',':')).encode()).hexdigest(),flush=True)
     for n,asset,h in [(16,j16.result(),'f6679fdf99501e55f5c895c9a46f14d384a79d4c1cba82e2d2e276ff51ee0245'),(17,j17.result(),'f494e25799c8fd02503a4b41ae643a9bb2411eb32aac56d13a2a7fff16d7d918')]:
      assert hashlib.sha256(asset).hexdigest()==h
      need={x for v in V if sum(v)==n for x in Q.z(*v)}
      need |= {tuple(1-a for a in x[::-1]) for x in need}
      for m in re.finditer(rb'Fill mzv\d+\(([^)]*)\)\s*=([^;]*);',bz2.decompress(asset)):
       x=tuple(map(int,m[1].split(b',')))
       if x in need:T[x]=Q.parse(m[2].translate(None,b' \n\t\r'+bytes((92,))))
    U={(1,2,0):(12,'B120'),(1,0,1):(11,'B101'),(1,1,0):(10,'B11'),(2,0,0):(12,'B20'),(1,0,0):(8,'P64')}
    values=Q.values()
    E=Q.coords(Q.linear(*[(v,Q.z(*k)) for k,v in V.items()],*[(c,values[U[k][0]][U[k][1]]) for k,c in mom.items() if c and k in U]),T)
    for k,C in { (2,1,0):{(b'z2^3', b'z3', b'z5'): F(-5971968, 1), (b'z2^2', b'z3', b'z7'): F(62705664, 5), (b'z2', b'z3', b'z9'): F(470292480, 1), (b'z11', b'z3'): F(-819878436, 1), (b'z2^7',): F(109335829938176, 875875), (b'z2^3', b'z5z3'): F(15925248, 35), (b'z2', b'z5', b'z7'): F(79626240, 1), (b'z2', b'z9z3'): F(13271040, 1), (b'z3^3', b'z5'): F(8709120, 1), (b'z3', b'z5z3z3'): F(10450944, 1), (b'z5', b'z9'): F(-2301371808, 1), (b'z7^2',): F(-1753781794, 1), (b'z11z3',): F(-354162688, 1), (b'z9z5',): F(287731712, 3), (b'z5z3z3z3',): F(3981312, 1)}, (3,0,0):{(b'z2^8',): F(269919784280037408768, 9008374375), (b'z2^5', b'z3^2'): F(81489494016, 121), (b'z2^4', b'z3', b'z5'): F(67108995072, 11), (b'z2^4', b'z5z3'): F(150995238912, 275), (b'z2^3', b'z3', b'z7'): F(1206613573632, 77), (b'z2^3', b'z5^2'): F(-329267773440, 77), (b'z2^3', b'z7z3'): F(-72668233728, 77), (b'z2^2', b'z3', b'z9'): F(-5581135872, 1), (b'z2^2', b'z5', b'z7'): F(-8761076342784, 55), (b'z2^2', b'z9z3'): F(-21909749760, 1), (b'z11', b'z2', b'z3'): F(-6653326417920, 11), (b'z2', b'z5', b'z9'): F(-33044579389440, 11), (b'z2', b'z7^2'): F(-20239987415040, 11), (b'z11z3', b'z2'): F(-481670737920, 1), (b'z13', b'z3'): F(48803683936608, 55), (b'z11', b'z5'): F(38801088356256, 11), (b'z7', b'z9'): F(409548675170880, 121), (b'z13z3',): F(5988297703680, 11), (b'z11z5',): F(-7669867864320, 121), (b'z2', b'z9z5'): F(1178011607040, 11), (b'z3^3', b'z7'): F(-16311214080, 11), (b'z3^2', b'z5^2'): F(-27962081280, 11), (b'z3^2', b'z7z3'): F(6990520320, 11), (b'z3', b'z7z3z3'): F(31668019200, 11), (b'z3', b'z5z5z3'): F(-183570333696, 55), (b'z5', b'z5z3z3'): F(-43178655744, 11), (b'z7z3z3z3',): F(-115302113280, 11), (b'z5z5z3z3',): F(123666186240, 11), (b'z8z6z1z1',): F(48933642240, 11), (b'z3', b'z5', b'z5z3'): F(585252864, 1)}}.items():
     for mon,v in C.items(): E[mon]=E.get(mon,F(0))+mom[k]*v
    E={k:v for k,v in E.items() if v}
    E[()]=rat
    assert hashlib.sha256(json.dumps([(tuple(x.decode() for x in k),str(v)) for k,v in sorted(E.items())],separators=(',',':')).encode()).hexdigest()=='a27e7fae87424ac7fce6621ca0a73e4165a129f273cc8ef443ef10d959671cac'
    return E

if __name__=="__main__":
    E=evaluate()
    print(E,flush=True)
    print('Scalar coordinate digest',hashlib.sha256(json.dumps([(tuple(x.decode() for x in k),str(v)) for k,v in sorted(E.items())],separators=(',',':')).encode()).hexdigest())

