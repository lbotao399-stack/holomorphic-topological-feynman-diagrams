#!/usr/bin/env python3
"""Published P_{6,4} ordinary-MZV control of the unlogged contour method."""
import bz2,hashlib,re,subprocess,sys
from fractions import Fraction as F
from period_even_dilog_bare_euler_word_replay import exact_bare_words
from period_six_star_logged_ordinary_mzv_replay import flatten,hvector,mzv,polynomial,coefficients

URL='https://www.nikhef.nl/~form/datamine/alternating/rational/alldepth/alt8.prc.bz2'
raw=open(sys.argv[1],'rb').read() if len(sys.argv)>1 else subprocess.check_output(['curl','-fsSL','--max-time','20','-r','0-191116',URL])
assert hashlib.sha256(raw).hexdigest()=='7340a639ac8cb8b63dee0ab9c08095dda5ae55bed6923e0303877aa938f3680b'
tab={}
for m in re.finditer(rb'Fill alt8\(([^)]*)\)\s*=([^;]*);',bz2.decompress(raw)):
    v=m[2].translate(None,b' \t\r\n')
    tab[tuple(map(int,m[1].split(b',')))]=None if v==b'0' else v
assert len(tab)==2916
R=exact_bare_words(4)
checks=[mzv(5,3),mzv(8),polynomial(mzv(3),mzv(5)),polynomial(mzv(2),mzv(3),mzv(3))]
out=coefficients([hvector(w,tab) for w in checks],hvector(flatten(R),tab))
assert out==[F(-6912,5),F(16704,5),F(-2592),F(0)]
print('Exactly recovers Schnetz P_{6,4} in descending convention:',out)
