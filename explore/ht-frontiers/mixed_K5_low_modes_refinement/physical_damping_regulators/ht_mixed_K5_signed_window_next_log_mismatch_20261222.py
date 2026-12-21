from fractions import Fraction as F
ball=F(28,11)/30
assert ball==F(14,165)
assert F(1,6)*F(2,3)*ball/4==F(7,2970)
a=F(21,32)
mu6=-a*a/6
assert -6*mu6==F(441,1024)!=1
print('retained signed-native/Abel delta log factor = 441/1024')

from fractions import Fraction as F
assert (F(2,3)/F(21,40))==F(80,63)>1
print('minimum radius for a purely enhancing profile exceeds 80/63')
