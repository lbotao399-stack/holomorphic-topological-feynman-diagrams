from itertools import product
from fractions import Fraction
# Directed edges: 01,02,03,12,13,23,r0; fixed root index 4.
E=((0,1),(0,2),(0,3),(1,2),(1,3),(2,3),(4,0))
req=[(-1)**(1+sum(t==v for t,h in E)) for v in range(4)]
bits=list(product((1,-1),repeat=3))
labels=[]
for A,B,C in bits:
    chi=(-A*B,A*C,-B*C,A,B,C,1)
    for v in range(4):
        inc=[chi[i] for i,e in enumerate(E) if v in e]
        assert __import__('math').prod(inc)==req[v]
    labels.append(chi)
assert len({tuple(x) for x in labels})==8
W=[[__import__('math').prod(z if s==-1 else 1 for z,s in zip(chord,signs)) for signs in bits] for chord in bits]
for i in range(8):
    for j in range(8):
        assert sum(W[k][i]*W[k][j] for k in range(8))==8*(i==j)
# Original 01 reflection gauge-switches site 1; 12 and 13 become negative.
orig=[-1,1,1,1,1,1,1]; vertex=[1,-1,1,1,1]
sw=[z*vertex[t]*vertex[h] for z,(t,h) in zip(orig,E)]
assert sw==[1,1,1,-1,-1,1,1]
print('Eight compatible labels, exact Walsh orthogonality, and nonzero channel gauge label verified.')
