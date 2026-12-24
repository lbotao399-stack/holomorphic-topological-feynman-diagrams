from fractions import Fraction as F
from pathlib import Path
import runpy
src=runpy.run_path(str(Path(__file__).resolve().parent/'ht_mixed_K5_directional_rational_gram_20261222.py'))
P,D,E,scl,sub,mul,cn=(src[k] for k in ('P','D','E','scl','sub','mul','cn'))
fun=lambda x:mul(sub(cn(1),x),mul(x,x))
X=scl(sub(D,P),F(1,2))
Y=scl(sub(fun(D),fun(P)),F(1,2))
a,b,c=E(mul(X,X)),E(mul(X,Y)),E(mul(Y,Y))
det=a*c-b*b
assert det>0
R=F(3)
U=-F(11,48*31)/R**5
V=F(203,7150*127)/R**7
alpha=(c*U-b*V)/det
beta=(-b*U+a*V)/det
assert a*alpha+b*beta==U and b*alpha+c*beta==V
bound=abs(alpha)*F(1,4)+abs(beta)*F(1,16)
assert bound<F(1,2)
print('joint Gram',a,b,c,'R',R)
print('alpha,beta',alpha,beta,'sup bound',bound)
