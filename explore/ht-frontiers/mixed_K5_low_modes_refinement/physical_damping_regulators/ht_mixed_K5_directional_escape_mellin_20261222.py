from fractions import Fraction as F
var=F(28,11)/20-F(1,9)
assert var==F(8,495)
slope=-F(1,45)*F(4,5)*var/2
assert slope==-F(16,111375)
lam=-F(1815,128)
assert -F(4,675)+lam*slope==-F(7,1800)
print('directional perturbation matches first mixed logarithm exactly')
