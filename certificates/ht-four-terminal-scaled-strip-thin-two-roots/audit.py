import sys
from pathlib import Path
from fractions import Fraction as F
s=Path(sys.argv[1]).read_text().splitlines()
assert len(s)==6 and s[-2:]==['PASS: outer scaled thin two heights and both mass comparisons','EXIT 0 TEE 0']
assert s[0].startswith('left height_upper ') and s[1].startswith('right height_upper ')
L=F(s[0].split()[-1]); R=F(s[1].split()[-1])
a,P,b,LM,c,D=s[2].split(); e,RM,f,E=s[3].split()
assert (a,b,c,e,f)==('P_upper','LM_lower','LM_margin','R_lower','RM_margin')
P,LM,D,RM,E=map(F,(P,LM,D,RM,E))
assert D==LM-P and E==RM-P and L<0 and R<0 and min(D,E)>0
for n,x,k in [('left height',L,-135872),('right height',R,-11393),('P',P,12818),('LM margin',D,189941),('RM margin',E,33795)]:
 assert F(k,10**6)<x<F(k+1,10**6)
 print(n,k,k+1)
assert F(49,100)<=F(51,104)<=F(79079,160040)<=F(1,2)
assert F(4,7)*F(1,26)==F(2,91)
print('PASS exact outer receipt and moving-source containment.')
