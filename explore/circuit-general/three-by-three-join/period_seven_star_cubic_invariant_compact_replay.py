from period_six_star_logged_ordinary_mzv_replay import parse
import bz2,hashlib,re,subprocess,sys
from collections import Counter
from fractions import Fraction as F
URL='https://www.nikhef.nl/~form/datamine/mzv/complete/mzv11.prc.bz2'
raw=open(sys.argv[1],'rb').read() if len(sys.argv)>1 else subprocess.check_output(['curl','-fsSL','--max-time','30','-r','0-6882',URL])
assert len(raw)==6883 and hashlib.sha256(raw).hexdigest()=='e04871a5322d8566af5b7ab5ecf4fc1dc2c8c58676f81f7a630b42a9754b4439'
T={}
for row in re.finditer(rb'Fill mzv11\(([^)]*)\)\s*=([^;]*);',bz2.decompress(raw)):
    w=tuple(map(int,row[1].split(b',')))
    T[w]=row[2].translate(None,b' \n\r\t'+bytes((92,)))
def hoffman(k):
    if k==0:yield ()
    for a in [2,3]:
        if k>=a:
            for w in hoffman(k-a):yield (a,)+w
R=Counter()
c=list(map(F,'40948272479010816/3130084475 -65097679543492608/3130084475 -478543224246386688/15650422375 -13345521425620992/3130084475 10621891584/6125 313286252606521344/15650422375 10495236096/6125 10492084224/6125 10137747456/6125'.split()))
from itertools import chain
for ns,z in zip(hoffman(11),c):
 w=tuple(chain.from_iterable((0,)*(n-1)+(1,) for n in ns))
 d=tuple(1-x for x in w[::-1])
 for mon,k in parse(T[w] if w in T else T[d]).items():
  R[mon]+=z*k
R={b'*'.join(m).decode():c for m,c in sorted(R.items()) if c}
expected={'z11':F(58084992,5),'z2*z9':F(-7091712),'z2^2*z7':F(-4727808,25),'z2^3*z5':F(3151872,35),'z2^4*z3':F(-19243008,175),'z3*z5z3':F(331776),'z3^2*z5':F(746496),'z5z3z3':F(-787968,5)}
assert R==expected
print(list((a,str(c)) for a,c in sorted(R.items())))
