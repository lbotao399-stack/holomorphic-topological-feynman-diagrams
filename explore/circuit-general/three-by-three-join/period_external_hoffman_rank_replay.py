#!/usr/bin/env python3
"""Exact ordinary BBV-to-Hoffman ranks for the named star-period generators."""
import bz2,re,hashlib,subprocess,sys
from collections import Counter
from fractions import Fraction as F
from period_six_star_logged_ordinary_mzv_replay import parse,mzv,polynomial,coefficients

U='https://www.nikhef.nl/~form/datamine/mzv/complete/'
FILES={'mzvlow.h':'eb5a2bc80b975ff3684eb2136c56a280024e23a65ec18424fec900da41f2fea6','mzv11.prc.bz2':'e04871a5322d8566af5b7ab5ecf4fc1dc2c8c58676f81f7a630b42a9754b4439',
       'mzv12.prc.bz2':'8fe0becf43f842eaf0f6dbecf930f536c25dc80848ccd06dc6c118b8a78c89b5',
       'mzv13.prc.bz2':'2e5ed925b29cb9c5dadf87a7055e57ad8875d49d48c4c491e5374b20f6ad304c'}
def load():
    T={}
    for f,h in FILES.items():
        a=subprocess.check_output(['curl','-fsSL','--max-time','20',U+f])
        digest=hashlib.sha256(a).hexdigest()
        print(f,digest,flush=True)
        if h:assert h==digest
        if f.endswith('.bz2'):a=bz2.decompress(a)
        for m in re.finditer(rb'Fill mzv(\d+)\(([^)]*)\)\s*=([^;]*);',a):
            T[tuple(map(int,m[2].split(b',')))]=parse(m[3].translate(None,b' \n\t\r'+bytes((92,))))
    return T
def z(*n):return mzv(*n)
def P(*v):return polynomial(*(z(x) if isinstance(x,int) else z(*x) for x in v))
def linear(*rows):
    q=Counter()
    for coef,v in rows:
        for w,c in v.items():q[w]+=coef*c
    return {w:c for w,c in q.items() if c}
def values():
    return {
      3:{'z3':z(3)},
      5:{'z5':z(5)},
      6:{'z3^2':P(3,3)},
      7:{'z7':z(7)},
      8:{'z3*z5':P(3,5),'P64':linear((F(-6912,5),z(5,3)),(F(16704,5),z(8)),(-2592,P(3,5)))},
      9:{'z9':z(9),'z3^3':P(3,3,3),'W9':linear((1,z(9)),(F(-144,187),P(3,3,3)))},
      10:{'Omega10':linear((9,P(3,7)),(-10,P(5,5))),
          'B11':linear((F(685152,7),z(10)),(-82296,P(3,7)),(F(13392,7),P(5,5)),(F(-81216,7),z(7,3)))},
      11:{'C11':linear((-517533,z(11)),(F(-27648,7),P(2,2,2,5)),(F(41472,5),P(2,2,7)),(311040,P(2,9)),(6912,z(5,3,3))),
          'B101':linear((F(58084992,5),z(11)),(-7091712,P(2,9)),(F(-4727808,25),P(2,2,7)),(F(3151872,35),P(2,2,2,5)),(F(-19243008,175),P(2,2,2,2,3)),(331776,P(3,(5,3))),(746496,P(3,3,5)),(F(-787968,5),z(5,3,3)))},
      12:{'B20':linear((F(22327727760,691),z(12)),(-20736000,P(2,3,7)),(-7257600,P(2,5,5)),(-6220800,P(2,(7,3))),(414720,P(2,2,3,5)),(-1244160,P(2,2,(5,3))),(F(7464960,7),P(2,2,2,3,3)),(23067360,P(3,9)),(-172800,P(3,3,3,3)),(-13031280,P(5,7)),(2073600,z(6,4,1,1)),(8536320,z(9,3))),
          'B120':linear((F(8740548864,691),z(12)),(-4423680,P(2,3,7)),(-1548288,P(2,5,5)),(-1327104,P(2,(7,3))),(221184,P(4,3,5)),(-663552,P(4,(5,3))),(995328,P(6,3,3)),(1224096,P(3,9)),(-140544,P(3,3,3,3)),(-3818448,P(5,7)),(442368,z(6,4,1,1)),(1511424,z(9,3)))},
      13:{'B111':linear((-1214183520,P(11,2)),(F(386724422412,175),z(13)),(F(-1227270528,7),P(4,9)),(F(141357312,7),P(6,7)),(F(-269402112,5),P(8,5)),(-65774592,P(10,3)),(10222848,P(3,5,5)),(7796736,P(3,(7,3))),(54945216,P(3,3,7)),(F(-73944576,5),P(5,(5,3))),(F(-237769344,175),z(5,5,3)),(F(-35339328,7),z(7,3,3)))}
    }
def hoffman(w):
    if not w:yield ()
    for k in (2,3):
        if w>=k:
            for tail in hoffman(w-k):yield (k,)+tail
def coords(W,T):
    q=Counter()
    for w,c in W.items():
        u=w if w in T else tuple(1-a for a in w[::-1])
        for mon,a in T[u].items():q[mon]+=(-1)**w.count(1)*c*a
    return {w:c for w,c in q.items() if c}
def det2(u,v,p,q):return u.get(p,0)*v.get(q,0)-u.get(q,0)*v.get(p,0)
def main():
    T=load();V=values()
    expected={8:('z3*z5','P64',(b'z3',b'z5'),(b'z5z3',)),
      9:('z9','z3^3',(b'z9',),(b'z3^3',)),
      10:('Omega10','B11',(b'z3',b'z7'),(b'z7z3',)),
      11:('C11','B101',(b'z5z3z3',),(b'z3^2',b'z5')),
      12:('B20','B120',(b'z6z4z1z1',),(b'z9z3',))}
    for n,rows in V.items():
        C={name:coords(v,T) for name,v in rows.items()}
        H=[coords(z(*ns),T) for ns in hoffman(n)]
        for name,u in C.items():
            cc=coefficients(H,u)
            assert any(cc)
            if '--coords' in sys.argv:print(n,name,[str(x) for x in cc])
        if n in expected:
            a,b,p,q=expected[n]
            d=det2(C[a],C[b],p,q)
            assert d=={8:F(-6912,5),9:F(1),10:F(-730944,7),11:F(5159780352),12:F(-642105999360)}[n]
            print(n,a,b,'nonzero exact ordinary-coordinate minor',d,flush=True)
if __name__=='__main__':main()
