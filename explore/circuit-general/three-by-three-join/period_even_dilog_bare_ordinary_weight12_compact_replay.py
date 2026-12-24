from period_six_star_logged_ordinary_mzv_replay import parse
import bz2,hashlib,re,subprocess,sys
from collections import Counter
from fractions import Fraction as F
URL='https://www.nikhef.nl/~form/datamine/mzv/complete/mzv12.prc.bz2'
raw=open(sys.argv[1],'rb').read() if len(sys.argv)>1 else subprocess.check_output(['curl','-fsSL','--max-time','30','-r','0-20435',URL])
assert len(raw)==20436 and hashlib.sha256(raw).hexdigest()=='8fe0becf43f842eaf0f6dbecf930f536c25dc80848ccd06dc6c118b8a78c89b5'
T={}
for row in re.finditer(rb'Fill mzv12\(([^)]*)\)\s*=([^;]*);',bz2.decompress(raw)):
    w=tuple(map(int,row[1].split(b',')))
    T[w]=row[2].translate(None,b' \n\r\t'+bytes((92,)))
def hoffman(k):
    if k==0:yield ()
    for a in [2,3]:
        if k>=a:
            for w in hoffman(k-a):yield (a,)+w
R=Counter()
c=list(map(F,'297331103442275238150144/1287665594233025 -5774425941181612032/1051155587129 -156033553916051693568/7358089109903 -4712711254341967872/325579164155 -669678372963491033088/36790445549515 -862246286539104946176/36790445549515 -87761989865490573312/7358089109903 -24265953408627002880/7358089109903 -99861017151176598528/7358089109903 -428390730106376666112/36790445549515 -14389723838937655296/7358089109903 0'.split()))
from itertools import chain
for ns,z in zip(hoffman(12),c):
 w=tuple(chain.from_iterable((0,)*(n-1)+(1,) for n in ns))
 d=tuple(1-x for x in w[::-1])
 for mon,k in parse(T[w] if w in T else T[d]).items():
  R[mon]+=z*k
R={b'*'.join(m).decode():c for m,c in sorted(R.items()) if c}
expected={'z2*z3*z7':F(-20736000),'z2*z5^2':F(-7257600),'z2*z7z3':F(-6220800),'z2^2*z3*z5':F(414720),'z2^2*z5z3':F(-1244160),'z2^3*z3^2':F(7464960,7),'z2^6':F(21984224256,13475),'z3*z9':F(23067360),'z3^4':F(-172800),'z5*z7':F(-13031280),'z6z4z1z1':F(2073600),'z9z3':F(8536320)}
assert R==expected
assert parse(T[(0,)*11+(1,)])=={(b'z2^6',):F(44224,875875)}
R['z12']=R.pop('z2^6')*F(875875,44224)
assert R['z12']==F(22327727760,691)
print(list((a,str(c)) for a,c in sorted(R.items())))
