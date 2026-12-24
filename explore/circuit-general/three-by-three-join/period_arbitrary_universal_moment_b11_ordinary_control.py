#!/usr/bin/env python3
"""Independent ordinary-coordinate check of generic B11 with the full invariant."""
import sys
from period_arbitrary_universal_moment_euler_replay import CASES,words
from period_six_star_logged_euler_word_replay import exact_euler_words
from period_six_star_logged_ordinary_mzv_replay import load_table,download,hvector,flatten

m,Q,R=CASES['B11']
tab=load_table(open(sys.argv[1],'rb').read() if len(sys.argv)>1 else download())
X=hvector(flatten(words(m,Q,R)),tab)
Y=hvector(flatten(words(m,Q)),tab)
Z=hvector(flatten(exact_euler_words()),tab)
assert X==Y==Z
print('Generic B11 full invariant and sparse Reynolds representative both match the independent logged ordinary coordinate vector exactly.',len(X))
